#include "EulerLuSgsSteady.hpp"

#include "EulerLimiterArguments.hpp"

#include "cfd/mesh/Mesh.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <ostream>
#include <utility>

namespace cfd::verification::lusgs
{
namespace
{
using Clock = std::chrono::steady_clock;
using Boundary = EulerBoundaryConditionType;

Clock::time_point tick(const bool timings)
{
    return timings ? Clock::now() : Clock::time_point{};
}

void accumulate_time(double &seconds, const Clock::time_point start)
{
    if (start != Clock::time_point{})
        seconds += std::chrono::duration<double>(Clock::now() - start).count();
}

Vector values(const ConservativeState &u)
{
    return {u.density, u.momentum_x, u.momentum_r, u.total_energy_density};
}
} // namespace

SteadyMethod parse_steady_method(const std::string_view text)
{
    if (text == "forward-euler")
        return SteadyMethod::ForwardEuler;
    if (text == "scalar-lusgs")
        return SteadyMethod::Scalar;
    if (text == "block-lusgs")
        return SteadyMethod::BlockCoupled;
    throw std::invalid_argument("Unknown experimental steady method.");
}

std::string_view steady_method_name(const SteadyMethod method)
{
    switch (method)
    {
    case SteadyMethod::ForwardEuler:
        return "forward-euler";
    case SteadyMethod::Scalar:
        return "scalar-lusgs";
    case SteadyMethod::BlockCoupled:
        return "block-lusgs";
    }
    throw std::invalid_argument("Unknown experimental steady method.");
}

FluxExperimentOptions parse_flux_experiment(const std::span<char *const> switches)
{
    FluxExperimentOptions selected;
    if (switches.size() % 2 != 0)
        throw std::invalid_argument("Each steady flux switch requires a value.");
    for (Index i = 0; i < switches.size(); i += 2)
    {
        const std::string_view key{switches[i]}, value{switches[i + 1]};
        if (key == "--profile-interior-flux" && (value == "on" || value == "off"))
            selected.profile_interior = value == "on";
        else if (!parse_euler_flux_option(key, value, selected.flux, true, true, true))
            throw std::invalid_argument("Unknown steady flux switch: " + std::string{key});
    }
    selected.describe = !switches.empty();
    (void)select_euler_flux(selected.flux);
    return selected;
}

void report_flux_selection(std::ostream &out, const EulerFluxOptions &flux)
{
    const auto primary{[method = flux.method] {
        switch (method)
        {
        case EulerNumericalFlux::Rusanov:
            return "rusanov";
        case EulerNumericalFlux::Hllc:
            return "hllc";
        case EulerNumericalFlux::Hlle:
            return "hlle";
        case EulerNumericalFlux::Slau2:
            return "slau2";
        case EulerNumericalFlux::AusmPlusUp:
            return "ausm-plus-up";
        }
        throw std::invalid_argument("Unknown steady numerical flux.");
    }()};
    const auto fallback{flux.fallback == EulerHllcFallback::Hlle      ? "hlle"
                        : flux.fallback == EulerHllcFallback::Rusanov ? "rusanov"
                                                                      : "reject"};
    out << "steady_flux," << primary << ',' << fallback << '\n';
    if (const auto &ausm{flux.ausm_plus_up})
        out << "steady_ausm_plus_up," << ausm->reference_mach << ',' << ausm->pressure_diffusion << ','
            << ausm->velocity_diffusion << '\n';
}

SteadyDirection::SteadyDirection(const AxisymmetricGeometry &geometry, const EulerBoundaryConditions &boundaries,
                                 const CaloricallyPerfectGas gas, const SteadyMethod method, const bool collect_timings)
    : geometry_(geometry), gas_(gas), collect_timings_(collect_timings)
{
    if (method == SteadyMethod::Scalar)
    {
        scalar_.emplace(geometry, boundaries, gas, collect_timings);
        return;
    }
    if (method != SteadyMethod::BlockCoupled)
        throw std::invalid_argument("Unknown LU-SGS diagonal kind.");
    const auto &mesh{geometry.mesh()};
    evaluated_.resize(mesh.cell_count());
    work_.resize(mesh.cell_count());
    blocks_.resize(mesh.cell_count());
    faces_.reserve(mesh.face_count());
    std::vector<CouplingIndex> topology;
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto surface{geometry_.get().face_area_vectors()[face]};
        const double area{std::hypot(surface.x, surface.y)};
        if (area == 0)
            continue;
        const auto [i, j]{mesh.face_adjacencies()[face]};
        const auto meridional{mesh.face_area_vectors()[face]};
        const double length{mesh.face_lengths()[face]};
        const auto boundary{j == invalid_index ? boundaries.condition(mesh.face_boundary_ids()[face]).type()
                                               : Boundary::Axis};
        faces_.push_back({i, j, {meridional.x / length, meridional.y / length}, area, boundary});
        if (j != invalid_index)
        {
            topology.push_back({i, j});
            topology.push_back({j, i});
        }
    }
    sweeps_.emplace(mesh.cell_count(), topology, DiagonalKind::BlockMatrix);
}

void SteadyDirection::prepare(const ConservativeField &field, const ConservativeField &rhs,
                              const std::span<const double> steps)
{
    double speed_scale{};
    for (Index i = 0; i < field.size(); ++i)
    {
        auto &q{evaluated_[i]};
        q = gas_.evaluate(field.state(i));
        speed_scale = std::max({speed_scale, q.thermodynamics.sound_speed, std::abs(q.primitive.velocity_x),
                                std::abs(q.primitive.velocity_r)});
    }
    scales_ = Vector{1., speed_scale, speed_scale, speed_scale * speed_scale};
    if (!scales_.allFinite() || !(scales_.minCoeff() > 0) || !scales_.cwiseInverse().allFinite())
        throw std::runtime_error("Nonrepresentable LU-SGS conservative variable scales.");
    for (Index i = 0; i < field.size(); ++i)
    {
        const double mass{geometry_.get().cell_volumes()[i] / steps[i]};
        if (!std::isfinite(mass) || !(mass > 0))
            throw std::runtime_error("Nonrepresentable LU-SGS pseudo-time diagonal.");
        blocks_[i] = mass * Block::Identity() -
                     pressure_source_jacobian(pressure_gradient(evaluated_[i].primitive, gas_.gamma()),
                                              geometry_.get().cell_radial_source_coefficients()[i]);
        work_[i] = values(rhs.state(i)).cwiseQuotient(scales_);
        if (!work_[i].allFinite())
            throw std::runtime_error("Nonfinite scaled right-hand side in LU-SGS.");
    }
    assemble_faces(field);
    const Vector inverse{scales_.cwiseInverse()};
    const auto inv{inverse.asDiagonal()};
    const auto scale{scales_.asDiagonal()};
    for (auto &diag : blocks_)
        diag = (inv * diag * scale).eval();
}

void SteadyDirection::assemble_faces(const ConservativeField &field)
{
    const Vector inverse{scales_.cwiseInverse()};
    const auto inv{inverse.asDiagonal()};
    const auto scale{scales_.asDiagonal()};
    if (!sweeps_)
        throw std::logic_error("Missing initialized LU-SGS sweep storage.");
    auto &sweeps{*sweeps_};
    Index next_coupling{};
    for (const auto &face : faces_)
    {
        const auto [i, j, normal, area, boundary]{face};
        const auto &left{evaluated_[i]};
        const auto q_i{field.state(i)};
        if (j != invalid_index)
        {
            const auto &right{evaluated_[j]};
            const double lambda{std::max(spectral_bound(left, normal), spectral_bound(right, normal))};
            const auto flux{frozen_rusanov(normal_flux_jacobian(q_i, left.primitive, normal, gas_.gamma()),
                                           normal_flux_jacobian(field.state(j), right.primitive, normal, gas_.gamma()),
                                           lambda)};
            const auto entries{implicit_face_blocks(flux, area)};
            sweeps.set_coupling(next_coupling++, inv * entries.owner_neighbor * scale);
            sweeps.set_coupling(next_coupling++, inv * entries.neighbor_owner * scale);
            blocks_[i] += entries.owner_owner;
            blocks_[j] += entries.neighbor_neighbor;
        }
        else if (boundary == Boundary::SlipWall)
        {
            if (wall_is_tangent(left, normal))
                blocks_[i] += area * tangent_slip_wall_jacobian(left, normal, gas_.gamma());
            else
                ++statistics_.omitted_wall_blocks;
        }
        else if (boundary == Boundary::Transmissive || boundary == Boundary::SupersonicOutlet)
            blocks_[i] += area * normal_flux_jacobian(q_i, left.primitive, normal, gas_.gamma());
        // Farfield and the other characteristic traces enter the raw residual and mass matrix only.
    }
}

void SteadyDirection::solve()
{
    if (!sweeps_)
        throw std::logic_error("Missing initialized LU-SGS sweep storage.");
    auto &sweeps{*sweeps_};
    const auto factorization{tick(collect_timings_)};
    const double rcond{sweeps.factor_blocks(blocks_)};
    statistics_.minimum_block_rcond = std::min(statistics_.minimum_block_rcond, rcond);
    if (rcond <= 128 * std::numeric_limits<double>::epsilon())
        throw std::runtime_error("LU-SGS scaled block diagonal is too ill-conditioned.");
    accumulate_time(statistics_.factorization_seconds, factorization);
    const auto forward{tick(collect_timings_)};
    sweeps.forward(work_);
    accumulate_time(statistics_.forward_seconds, forward);
    const auto backward{tick(collect_timings_)};
    sweeps.backward(work_);
    accumulate_time(statistics_.backward_seconds, backward);
}

void SteadyDirection::compute(const ConservativeField &field, const ConservativeField &rhs,
                              const std::span<const double> steps, const std::span<std::array<double, 4>> increment)
{
    const auto n{geometry_.get().cell_volumes().size()};
    if (field.size() != n || rhs.size() != n || steps.size() != n || increment.size() != n)
        throw std::invalid_argument("Incorrect LU-SGS workspace cardinality.");

    try
    {
        if (scalar_)
        {
            scalar_->compute(field, rhs, steps, increment);
            const auto &timings{scalar_->timings()};
            statistics_.preparation_seconds = timings.preparation_seconds;
            statistics_.factorization_seconds = timings.factorization_seconds;
            statistics_.forward_seconds = timings.forward_seconds;
            statistics_.backward_seconds = timings.backward_seconds;
            return;
        }
        const auto start{tick(collect_timings_)};
        prepare(field, rhs, steps);
        accumulate_time(statistics_.preparation_seconds, start);
        solve();
        for (Index i = 0; i < n; ++i)
        {
            const Vector delta{work_[i].cwiseProduct(scales_)};
            if (!delta.allFinite())
                throw std::runtime_error("Nonfinite conservative update from steady direction.");
            increment[i] = {delta[0], delta[1], delta[2], delta[3]};
        }
    }
    catch (const std::invalid_argument &error)
    {
        ++statistics_.failed_directions;
        throw std::runtime_error(error.what());
    }
    catch (const std::runtime_error &)
    {
        ++statistics_.failed_directions;
        throw;
    }
}

Index SteadyDirection::memory_bytes() const noexcept
{
    if (scalar_)
        return scalar_->memory_bytes();
    return faces_.capacity() * sizeof(Face) + evaluated_.capacity() * sizeof(EvaluatedGasState) +
           blocks_.capacity() * sizeof(Block) + work_.capacity() * sizeof(Vector) +
           (sweeps_ ? sweeps_->memory_bytes() : 0);
}

SteadyExperiment::SteadyExperiment(const BorrowedMesh mesh, const ConservativeField &initial,
                                   const CaloricallyPerfectGas gas, const EulerBoundaryConditions &boundaries,
                                   const EulerLocalSteadyOptions options,
                                   const std::span<const EulerIntegralQuantities> sources, const SteadyMethod method,
                                   const bool profile_interior)
    : solver_(
          mesh, initial, gas, boundaries,
          [&] {
              if (method == SteadyMethod::BlockCoupled && options.flux.method != EulerNumericalFlux::Rusanov)
                  throw std::invalid_argument("Block LU-SGS requires Rusanov in the steady flux experiments.");
              if (const auto &ausm{options.flux.ausm_plus_up};
                  ausm && (ausm->pressure_diffusion != EulerAusmPlusUpOptions{}.pressure_diffusion ||
                           ausm->velocity_diffusion != EulerAusmPlusUpOptions{}.velocity_diffusion))
                  throw std::invalid_argument("Stationary AUSM+-up uses Liou's reference diffusion coefficients.");
              auto configured{options};
              if (method == SteadyMethod::Scalar)
                  configured.method = EulerLocalSteadyMethod::ScalarLUSGS;
              return configured;
          }(),
          {}, sources,
          [this, method]() -> std::optional<AxisymmetricEulerSteadySolver::ExperimentalDirection> {
              using Direction = AxisymmetricEulerSteadySolver::ExperimentalDirection;
              if (method == SteadyMethod::Scalar)
                  return std::nullopt;
              if (method == SteadyMethod::ForwardEuler)
                  return Direction{};
              return Direction{[this](const ConservativeField &accepted, const detail::EulerSpatialAssembly &assembly,
                                      const std::span<const double> steps,
                                      const std::span<std::array<double, 4>> output) {
                  direction_.value().compute(accepted, assembly.residual(), steps, output);
              }};
          }(),
          method == SteadyMethod::BlockCoupled ? 8.0 : 64.0, true, profile_interior)
{
    if (method == SteadyMethod::BlockCoupled)
        direction_.emplace(solver_.geometry(), boundaries, gas, method, options.collect_timings);
}

void SteadyExperiment::set_reconstruction_adjustment(detail::EulerGradientAdjustment adjustment)
{
    if (!solver_.experimental_direction_ || *solver_.experimental_direction_ || solver_.start_ ||
        solver_.spatial_residual_ready_ || solver_.diagnostics().status != EulerLocalSteadyStatus::Running)
        throw std::logic_error("A steady reconstruction adjustment requires an unstarted ForwardEuler experiment.");
    solver_.spatial_.set_verification_gradient_adjustment(std::move(adjustment));
}

DirectionStatistics SteadyExperiment::statistics() const noexcept
{
    if (const auto history = solver_.scalar_lusgs_history())
    {
        const auto timings{solver_.scalar_lusgs_timings().value_or(EulerScalarLuSgsTimings{})};
        return {timings.preparation_seconds,
                timings.factorization_seconds,
                timings.forward_seconds,
                timings.backward_seconds,
                1.0,
                0,
                history->failed_directions};
    }
    return direction_ ? direction_->statistics() : DirectionStatistics{};
}

void SteadyExperiment::report_fallback(std::ostream &out) const
{
    if (!has_raw_residual() || solver_.options_.flux.fallback == EulerHllcFallback::Reject)
        return;
    for (const auto &point : raw_assembly().hllc_fallback_points())
    {
        out << "hllc_fallback," << solver_.diagnostics().iteration << ',' << point.face << ',' << point.point << ','
            << static_cast<unsigned>(point.reason);
        if (point.flux == EulerNumericalFlux::Hlle)
            out << ",hlle";
        out << '\n';
    }
}

void SteadyExperiment::report_flux_cost(std::ostream &out) const
{
    if (solver_.profile_interior_flux_)
        out << "interior_flux_cost," << solver_.interior_flux_seconds_ << '\n';
    if (const auto &hllc = solver_.diagnostics().hllc)
    {
        const auto &alternate{solver_.alternate_assembly_};
        const auto memory{solver_.spatial_.assembly().fallback_workspace_bytes() +
                          (alternate ? alternate->fallback_workspace_bytes() : 0)};
        out << "hllc_model_rejections," << hllc->model_rejections << '\n';
        out << "hllc_fallback_workspace," << memory << '\n';
        if (solver_.options_.flux.fallback == EulerHllcFallback::Hlle)
        {
            out << "hllc_accepted_fallback";
            for (const auto count : hllc->fallback.count)
                out << ',' << count;
            out << '\n';
        }
    }
}

const detail::EulerSpatialAssembly &SteadyExperiment::raw_assembly() const
{
    if (!solver_.spatial_residual_ready_)
        throw std::logic_error("The experimental steady residual has not been assembled.");
    return solver_.accepted_assembly();
}

const ConservativeField &SteadyExperiment::raw_residual() const
{
    return raw_assembly().residual();
}

Index SteadyExperiment::memory_bytes() const noexcept
{
    if (solver_.scalar_lusgs_history())
        return solver_.scalar_lusgs_workspace_bytes();
    return (direction_ ? direction_->memory_bytes() : 0) +
           solver_.implicit_increment_.capacity() * sizeof(std::array<double, 4>) +
           solver_.proposed_steps_.capacity() * sizeof(double);
}
} // namespace cfd::verification::lusgs
