#include "NavierStokesTime.hpp"

#include "../detail/EulerFiniteValue.hpp"
#include "cfd/geometry/AxisymmetricReconstructionGeometry.hpp"
#include "cfd/mesh/Mesh.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace cfd::detail
{
namespace
{
using Clock = std::chrono::steady_clock;

std::vector<double> conductance(const AxisymmetricGeometry &geo, const bool momentum,
                                const WallNormalGradient wall_rule)
{
    const auto &mesh{geo.mesh()};
    const AxisymmetricReconstructionGeometry moments(geo);
    const auto centers{moments.volume_centers()};
    const auto volumes{geo.cell_volumes()};
    std::vector<long double> sums(mesh.cell_count());
    const bool projected{wall_rule == WallNormalGradient::ProjectedOwner};
    const long double wall_factor{wall_rule == WallNormalGradient::PolynomialMoments ? 4.0L : projected ? 2.0L : 1.0L};
    for (Index f = 0; f < mesh.face_count(); ++f)
    {
        const auto area_vector{geo.face_area_vectors()[f]};
        const double area{std::hypot(area_vector.x, area_vector.y)};
        if (area == 0)
            continue;
        const auto a{mesh.face_adjacencies()[f]};
        const auto p{centers[a.owner]};
        const auto q{a.is_boundary() ? mesh.face_centers()[f] : centers[a.neighbor]};
        const auto distance{((static_cast<long double>(q.x) - p.x) * area_vector.x +
                             (static_cast<long double>(q.y) - p.y) * area_vector.y) /
                            area};
        if (!(distance > 0) || !std::isfinite(distance))
            throw std::invalid_argument("Explicit viscous advance requires positive projected cell/face spacing.");
        const long double obliquity{projected ? std::max(1.0L, std::hypot(static_cast<long double>(q.x) - p.x,
                                                                          static_cast<long double>(q.y) - p.y) /
                                                                   distance)
                                              : 1.0L};
        const long double gamma{obliquity * area / distance};
        sums[a.owner] += (a.is_boundary() ? wall_factor : 1) * gamma;
        if (!a.is_boundary())
            sums[a.neighbor] += gamma;
    }
    std::vector<double> result(sums.size());
    for (Index c = 0; c < result.size(); ++c)
    {
        // The extra radial scale covers hoop terms on the first ring without
        // evaluating any pointwise expression at r=0.
        const long double hoop{
            momentum ? static_cast<long double>(geo.cell_radial_source_coefficients()[c]) / centers[c].y : 0.0L};
        result[c] = finite_value((sums[c] + hoop) / volumes[c]);
    }
    return result;
}

double elapsed(const Clock::time_point start)
{
    return std::chrono::duration<double>(Clock::now() - start).count();
}
} // namespace

NavierStokesTime::NavierStokesTime(const AxisymmetricEulerSpatialOperator &euler, ConstantMolecularTransport transport,
                                   ViscousWallConfiguration walls, const double cfl, const bool timings,
                                   IntegratedTimeSource source, const ViscousTemperatureContract temperature_contract)
    : viscous_(euler.geometry(), transport, walls, temperature_contract),
      conductance_(conductance(euler.geometry(), transport.dynamic_viscosity() > 0, walls.normal_gradient)),
      dynamic_scale_(std::max(4.0L / 3 * transport.dynamic_viscosity(),
                              transport.thermal_conductivity() > 0
                                  ? static_cast<long double>(transport.thermal_conductivity()) /
                                        euler.gas().specific_heat_capacities().at_constant_volume
                                  : 0.0L)),
      cfl_(cfl), collect_timings_(timings), source_(std::move(source)),
      source_buffer_(source_ ? euler.mesh().cell_count() : 0)
{
    viscous_.require_compatible_walls(euler.boundaries());
}

std::span<const EulerIntegralQuantities> NavierStokesTime::sources(const double time)
{
    if (source_)
    {
        std::ranges::fill(source_buffer_, EulerIntegralQuantities{});
        source_(time, source_buffer_);
        source_rate_ = sum_additional_sources(source_buffer_);
    }
    return source_buffer_;
}

void NavierStokesTime::add(const AxisymmetricEulerSpatialOperator &euler, const ConservativeField &field,
                           EulerSpatialAssembly &assembly, const bool alternate)
{
    auto start{collect_timings_ ? Clock::now() : Clock::time_point{}};
    ViscousAssemblyTimings split{};
    viscous_.assemble_conservative(field, euler.gas(), {{}, {}, assembly.open_traces()},
                                   collect_timings_ ? &split : nullptr);
    ++timings_.viscous_assemblies;
    const auto &viscous{viscous_.residual()};
    const auto hoops{viscous_.hoop_sources()};
    long double hoop{};
    double density{std::numeric_limits<double>::infinity()};
    for (Index c = 0; c < field.size(); ++c)
    {
        density = std::min(density, field.state(c).density);
        hoop += hoops[c];
        const auto a{assembly.residual_.state(c)}, b{viscous.state(c)};
        assembly.residual_.set_state(
            c, {a.density, finite_value(static_cast<long double>(a.momentum_x) + b.momentum_x),
                finite_value(static_cast<long double>(a.momentum_r) + b.momentum_r),
                finite_value(static_cast<long double>(a.total_energy_density) + b.total_energy_density)});
    }
    auto &slot{slots_.at(alternate)};
    slot.rates = {assembly.boundary_outflow(), source_rate_, viscous_.boundary_flux(), finite_value(hoop)};
    if (collect_timings_)
    {
        timings_.viscous_seconds += elapsed(start);
        timings_.decoding_seconds += split.decoding;
        timings_.gradient_seconds += split.fitting;
        start = Clock::now();
    }

    const long double diffusivity{static_cast<long double>(dynamic_scale_) / density};
    const auto volumes{euler.geometry().cell_volumes()};
    const auto waves{assembly.wave_sums()};
    long double convective{}, diffusive{}, combined{};
    for (Index c = 0; c < volumes.size(); ++c)
    {
        const long double lambda_c{static_cast<long double>(waves[c]) / volumes[c]};
        if (!(lambda_c > 0) || !std::isfinite(lambda_c))
            throw std::runtime_error("Navier-Stokes cell has no finite positive convective wave scale.");
        const long double lambda_d{diffusivity * conductance_[c]};
        convective = std::max(convective, lambda_c);
        diffusive = std::max(diffusive, lambda_d);
        combined = std::max(combined, lambda_c + lambda_d);
    }
    if (!std::isfinite(combined) || !(combined > 0))
        throw std::runtime_error("Navier-Stokes combined step scale is not representable.");
    const auto diffusive_dt{diffusive > 0 ? cfl_ / diffusive : std::numeric_limits<long double>::infinity()};
    // Empirical step estimate. The local conductance does not bound the full WLS stencil.
    constexpr long double combined_margin{0.85L};
    slot.limit = {finite_value(combined_margin * cfl_ / combined), finite_value(cfl_ / convective),
                  diffusive_dt > std::numeric_limits<double>::max() ? std::numeric_limits<double>::infinity()
                                                                    : static_cast<double>(diffusive_dt)};
    if (collect_timings_)
        timings_.step_limit_seconds += elapsed(start);
}

void NavierStokesTime::rejected(const NavierStokesRejection reason)
{
    ++diagnostics_.rejected.at(static_cast<std::size_t>(reason));
}

void validate_transport_diagnostics(const NavierStokesTimeDiagnostics &saved, const AxisymmetricEulerResult &accepted,
                                    const bool active_transport)
{
    if (!active_transport)
    {
        if (saved != NavierStokesTimeDiagnostics{})
            throw std::invalid_argument("Navier-Stokes restart: zero transport must have empty transport diagnostics.");
        return;
    }
    auto remaining{accepted.rejected_steps};
    for (const auto count : saved.rejected)
    {
        if (count > remaining)
            throw std::invalid_argument("Navier-Stokes restart: inconsistent rejection counts.");
        remaining -= count;
    }
    if (remaining != 0)
        throw std::invalid_argument("Navier-Stokes restart: inconsistent rejection counts.");
    const auto &last{saved.last_step};
    const auto &flux{last.viscous_boundary};
    (void)sum_additional_sources(std::span{&last.convective_outflow, 1});
    for (const auto v : {flux.traction.x, flux.traction.y, flux.work, flux.heat_out, last.hoop_source})
        if (!std::isfinite(v))
            throw std::invalid_argument("Navier-Stokes restart: nonfinite accepted transport rates.");
    if (last.additional_source != EulerIntegralQuantities{} ||
        (accepted.accepted_steps == 0 && last != NavierStokesStageRates{}))
        throw std::invalid_argument("Navier-Stokes restart: inconsistent accepted transport rates.");
}

void NavierStokesTime::restore_diagnostics(const NavierStokesTimeDiagnostics &saved,
                                           const AxisymmetricEulerResult &accepted)
{
    validate_transport_diagnostics(saved, accepted, true);
    diagnostics_ = saved;
}

std::size_t NavierStokesTime::workspace_bytes() const noexcept
{
    return sizeof(*this) + viscous_.workspace_bytes() + conductance_.capacity() * sizeof(double) +
           source_buffer_.capacity() * sizeof(EulerIntegralQuantities);
}

} // namespace cfd::detail

namespace cfd
{
AxisymmetricNavierStokesSolver::AxisymmetricNavierStokesSolver(
    BorrowedMesh mesh, const ConservativeField &initial, CaloricallyPerfectGas gas, EulerBoundaryConditions convective,
    ConstantMolecularTransport transport, ViscousWallConfiguration walls, AxisymmetricEulerOptions options,
    IntegratedTimeSource source)
    : solver_(mesh, initial, gas, std::move(convective), std::move(options)), transport_(transport),
      wall_rule_(walls.normal_gradient)
{
    prepare_transport(walls, std::move(source));
}

AxisymmetricNavierStokesSolver::AxisymmetricNavierStokesSolver(const NavierStokesSetup &setup,
                                                               ConservativeField initial)
    : solver_(AxisymmetricEulerSolver::AdoptField{}, setup.mesh, std::move(initial), setup.gas, setup.convective.get(),
              setup.options.get()),
      transport_(setup.transport), wall_rule_(setup.walls.normal_gradient),
      temperature_contract_(setup.temperature_contract)
{
    prepare_transport(setup.walls, {});
}

AxisymmetricNavierStokesSolver::AxisymmetricNavierStokesSolver(const NavierStokesSetup &setup,
                                                               NavierStokesRestartState restart)
    : AxisymmetricNavierStokesSolver(setup, std::move(restart.accepted.conservative))
{
    if (temperature_contract_ != ViscousTemperatureContract::PositiveTrace)
        throw std::invalid_argument("Navier-Stokes restart requires the historical viscous temperature contract.");
    solver_.restore_restart_diagnostics(restart.accepted);
    if (solver_.navier_stokes_)
        solver_.navier_stokes_->restore_diagnostics(restart.transport, solver_.diagnostics());
    else
        detail::validate_transport_diagnostics(restart.transport, solver_.diagnostics(), false);
}

void AxisymmetricNavierStokesSolver::prepare_transport(const ViscousWallConfiguration walls,
                                                       IntegratedTimeSource source)
{
    if (transport_.dynamic_viscosity() == 0 && transport_.thermal_conductivity() == 0)
    {
        if (temperature_contract_ != ViscousTemperatureContract::PositiveTrace)
            throw std::invalid_argument("An experimental viscous contract requires active transport.");
        if (source)
            throw std::invalid_argument("The zero-transport control follows the historical autonomous Euler path.");
        inactive_walls_.assign(walls.patches.begin(), walls.patches.end());
        return;
    }
    if (solver_.options_.flux.method != EulerNumericalFlux::Rusanov)
        throw std::invalid_argument("Active explicit Navier-Stokes transport currently requires Rusanov.");
    solver_.navier_stokes_ = std::make_unique<detail::NavierStokesTime>(
        solver_.spatial_, transport_, walls, solver_.options_.cfl, solver_.options_.collect_timings, std::move(source),
        temperature_contract_);
    if (!solver_.alternate_assembly_)
        solver_.alternate_assembly_.emplace(state().size());
    if (solver_.navier_stokes_->has_open_boundaries())
    {
        solver_.spatial_.prepare_open_traces();
        solver_.spatial_.prepare_open_traces(*solver_.alternate_assembly_);
    }
}

NavierStokesSetup AxisymmetricNavierStokesSolver::setup() const &
{
    const auto patches{solver_.navier_stokes_ ? solver_.navier_stokes_->wall_patches()
                                              : std::span<const ViscousWallPatch>{inactive_walls_}};
    return {solver_.spatial_.mesh(), solver_.spatial_.gas(), solver_.spatial_.boundaries(), transport_,
            {patches, wall_rule_},   solver_.options_,       temperature_contract_};
}

bool AxisymmetricNavierStokesSolver::has_integrated_source() const noexcept
{
    return solver_.navier_stokes_ && solver_.navier_stokes_->has_source();
}

NavierStokesStepLimit AxisymmetricNavierStokesSolver::evaluate_step_limit()
{
    const auto dt{solver_.evaluate_cfl().time_step};
    return solver_.navier_stokes_ ? solver_.navier_stokes_->limit(solver_.accepted_in_alternate_assembly_)
                                  : NavierStokesStepLimit{dt, dt, std::numeric_limits<double>::infinity()};
}

const ConservativeField &AxisymmetricNavierStokesSolver::evaluate_integrated_rate()
{
    solver_.prepare_spatial_residual();
    return solver_.accepted_assembly().residual();
}

NavierStokesTimeDiagnostics AxisymmetricNavierStokesSolver::transport_diagnostics() const noexcept
{
    return solver_.navier_stokes_ ? solver_.navier_stokes_->diagnostics() : NavierStokesTimeDiagnostics{};
}

NavierStokesTimings AxisymmetricNavierStokesSolver::transport_timings() const noexcept
{
    return solver_.navier_stokes_ ? solver_.navier_stokes_->timings() : NavierStokesTimings{};
}

std::size_t AxisymmetricNavierStokesSolver::transport_workspace_bytes() const noexcept
{
    if (!solver_.navier_stokes_)
        return 0;
    const auto &alternate{solver_.alternate_assembly_};
    return solver_.navier_stokes_->workspace_bytes() + solver_.spatial_.assembly().open_trace_storage_bytes() +
           (alternate ? alternate->open_trace_storage_bytes() : 0);
}
} // namespace cfd
