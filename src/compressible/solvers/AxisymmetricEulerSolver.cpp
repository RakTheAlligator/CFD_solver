#include "cfd/compressible/solvers/AxisymmetricEulerSolver.hpp"

#include "../detail/EulerFiniteValue.hpp"
#include "NavierStokesTime.hpp"
#include "cfd/compressible/boundary/EulerCharacteristicBoundaryFlux.hpp"
#include "cfd/mesh/Mesh.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace cfd
{
namespace
{
using Clock = std::chrono::steady_clock;

using detail::finite_value;

void validate_options(const AxisymmetricEulerOptions &options)
{
    if (!std::isfinite(options.cfl) || !(options.cfl > 0.0) || options.cfl > 1.0 ||
        options.maximum_step_attempts == 0 || options.maximum_steps == 0 || options.maximum_rejected_steps == 0)
        throw std::invalid_argument("Euler requires 0 < CFL <= 1 and positive step/attempt limits.");
    if (options.time_integrator != EulerTimeIntegrator::ForwardEuler &&
        options.time_integrator != EulerTimeIntegrator::SspRk2)
        throw std::invalid_argument("Unknown Euler time integrator.");
    if (const auto error{euler_boundary_reconstruction_error(options)}; !error.empty())
        throw std::invalid_argument(std::string{error});
}

double cfl_step(const std::span<const double> volumes, const std::span<const double> wave_sums, const double cfl)
{
    long double dt{std::numeric_limits<long double>::infinity()};
    for (Index cell = 0; cell < volumes.size(); ++cell)
    {
        if (!(wave_sums[cell] > 0.0))
            throw std::runtime_error("Euler cell has no finite positive wave scale.");
        dt = std::min(dt, static_cast<long double>(cfl) * volumes[cell] / wave_sums[cell]);
    }
    return finite_value(dt);
}

std::string invalid_candidate(const Index cell, const std::array<long double, 4> &value, const double dt,
                              const std::string &reason)
{
    std::ostringstream message;
    message.precision(17);
    message << "Euler inadmissible candidate: cell=" << cell << ", dt=" << dt << ", U=[" << value[0] << ", " << value[1]
            << ", " << value[2] << ", " << value[3] << "]: " << reason;
    return message.str();
}

ConservativeState checked_candidate(const std::array<long double, 4> &values, const CaloricallyPerfectGas &gas)
{
    const ConservativeState value{finite_value(values[0]), finite_value(values[1]), finite_value(values[2]),
                                  finite_value(values[3])};
    (void)gas.evaluate(value);
    return value;
}

bool advance_candidate(const ConservativeField &base, const ConservativeField &residual,
                       const AxisymmetricGeometry &geometry, const CaloricallyPerfectGas &gas, const double dt,
                       ConservativeField &candidate, std::string &failure,
                       const ConservativeField *average_with = nullptr, const bool check_euler_update = false)
{
    for (Index cell = 0; cell < base.size(); ++cell)
    {
        const auto old{base.state(cell)}, rate{residual.state(cell)};
        const long double scale{static_cast<long double>(dt) / geometry.cell_volumes()[cell]};
        std::array<long double, 4> attempted{
            old.density + scale * rate.density, old.momentum_x + scale * rate.momentum_x,
            old.momentum_r + scale * rate.momentum_r, old.total_energy_density + scale * rate.total_energy_density};
        try
        {
            if (average_with != nullptr)
            {
                if (check_euler_update)
                    (void)checked_candidate(attempted, gas);
                const auto u{average_with->state(cell)};
                attempted = {std::midpoint(static_cast<long double>(u.density), attempted[0]),
                             std::midpoint(static_cast<long double>(u.momentum_x), attempted[1]),
                             std::midpoint(static_cast<long double>(u.momentum_r), attempted[2]),
                             std::midpoint(static_cast<long double>(u.total_energy_density), attempted[3])};
            }
            candidate.set_state(cell, checked_candidate(attempted, gas));
        }
        catch (const std::runtime_error &error)
        {
            failure = invalid_candidate(cell, attempted, dt, error.what());
            return false;
        }
    }
    return true;
}

struct StepRates
{
    EulerIntegralQuantities outflow;
    double radial_source{};
};

StepRates midpoint_rates(const StepRates &rates, const detail::EulerSpatialAssembly &second)
{
    const auto &a{rates.outflow};
    const auto &b{second.boundary_outflow()};
    return {{std::midpoint(a.mass, b.mass), std::midpoint(a.momentum_x, b.momentum_x),
             std::midpoint(a.momentum_r, b.momentum_r), std::midpoint(a.energy, b.energy)},
            std::midpoint(rates.radial_source, second.radial_source())};
}

EulerIntegralQuantities midpoint(const EulerIntegralQuantities a, const EulerIntegralQuantities b)
{
    return {std::midpoint(a.mass, b.mass), std::midpoint(a.momentum_x, b.momentum_x),
            std::midpoint(a.momentum_r, b.momentum_r), std::midpoint(a.energy, b.energy)};
}

NavierStokesStageRates midpoint(const NavierStokesStageRates a, const NavierStokesStageRates b)
{
    return {midpoint(a.convective_outflow, b.convective_outflow),
            midpoint(a.additional_source, b.additional_source),
            {{std::midpoint(a.viscous_boundary.traction.x, b.viscous_boundary.traction.x),
              std::midpoint(a.viscous_boundary.traction.y, b.viscous_boundary.traction.y)},
             std::midpoint(a.viscous_boundary.work, b.viscous_boundary.work),
             std::midpoint(a.viscous_boundary.heat_out, b.viscous_boundary.heat_out)},
            std::midpoint(a.hoop_source, b.hoop_source)};
}

void add_viscous_outflow(EulerIntegralQuantities &outflow, const ViscousNormalFlux &viscous)
{
    outflow.momentum_x = finite_value(static_cast<long double>(outflow.momentum_x) - viscous.traction.x);
    outflow.momentum_r = finite_value(static_cast<long double>(outflow.momentum_r) - viscous.traction.y);
    outflow.energy = finite_value(static_cast<long double>(outflow.energy) - viscous.work + viscous.heat_out);
}

EulerIntegralQuantities balance_error(const EulerIntegralQuantities &before, const EulerIntegralQuantities &after,
                                      const EulerIntegralQuantities &outflow, const double radial_source,
                                      const EulerIntegralQuantities &extra, const double dt)
{
    const long double step{dt};
    return {finite_value(static_cast<long double>(after.mass) - before.mass +
                         step * (static_cast<long double>(outflow.mass) - extra.mass)),
            finite_value(static_cast<long double>(after.momentum_x) - before.momentum_x +
                         step * (static_cast<long double>(outflow.momentum_x) - extra.momentum_x)),
            finite_value(static_cast<long double>(after.momentum_r) - before.momentum_r +
                         step * (static_cast<long double>(outflow.momentum_r) - radial_source - extra.momentum_r)),
            finite_value(static_cast<long double>(after.energy) - before.energy +
                         step * (static_cast<long double>(outflow.energy) - extra.energy))};
}

bool candidate_boundaries_compatible(const detail::AxisymmetricEulerSpatialOperator &spatial,
                                     const ConservativeField &candidate, const double dt, std::string &failure)
{
    const auto &mesh{spatial.mesh()};
    for (const Index face : spatial.characteristic_faces())
    {
        try
        {
            spatial.validate_boundary_state(mesh, candidate, face);
        }
        catch (const EulerCharacteristicCompatibilityError &error)
        {
            std::ostringstream message;
            message.precision(17);
            message << "Euler incompatible candidate BC: face=" << face
                    << ", cell=" << mesh.face_adjacencies()[face].owner << ", group=" << mesh.face_boundary_ids()[face]
                    << ", dt=" << dt << ": " << error.what();
            failure = message.str();
            return false;
        }
    }
    return true;
}

} // namespace

std::string_view euler_boundary_reconstruction_error(const AxisymmetricEulerOptions &options) noexcept
{
    const auto &wall{options.boundary_reconstruction};
    switch (wall.type)
    {
    case EulerBoundaryReconstruction::None:
        return wall.patches.empty() ? "" : "Boundary reconstruction patches require MeanVariance.";
    case EulerBoundaryReconstruction::MeanVariance:
        if (wall.patches.empty())
            return "MeanVariance requires a nonempty explicit SlipWall patch selection.";
        if (options.spatial_mode != EulerSpatialDiscretization::PolynomialParity ||
            options.time_integrator != EulerTimeIntegrator::SspRk2 ||
            options.positivity != EulerPositivity::ConservativeContraction)
            return "MeanVariance requires AxisParity, SSP-RK2 and positivity Contraction.";
        if ((options.flux.method != EulerNumericalFlux::Rusanov && options.flux.method != EulerNumericalFlux::Slau2) ||
            options.flux.fallback != EulerHllcFallback::Reject)
            return "MeanVariance requires Rusanov or SLAU2 with Reject fallback.";
        if (options.limiter.method != ReconstructionLimiter::None &&
            (options.limiter.method != ReconstructionLimiter::NishikawaR3 ||
             options.limiter.bounds != EulerLimiterBounds::VertexNeighbors ||
             options.flux.method != EulerNumericalFlux::Rusanov || wall.patches.size() != 1))
            return "MeanVariance with a slope limiter requires Rusanov, NishikawaR3, Vertex bounds and one cylindrical "
                   "patch.";
        return {};
    }
    return "Unknown Euler boundary reconstruction.";
}

AxisymmetricEulerSolver::AxisymmetricEulerSolver(BorrowedMesh mesh_ref, const ConservativeField &initial_state,
                                                 CaloricallyPerfectGas gas, EulerBoundaryConditions boundary_conditions,
                                                 AxisymmetricEulerOptions options,
                                                 const std::span<const EulerIntegralQuantities> additional_cell_sources)
    : AxisymmetricEulerSolver(AdoptField{}, mesh_ref, ConservativeField{initial_state}, gas,
                              std::move(boundary_conditions), std::move(options), additional_cell_sources)
{
}

AxisymmetricEulerSolver::AxisymmetricEulerSolver(AdoptField, BorrowedMesh mesh_ref, ConservativeField initial_state,
                                                 CaloricallyPerfectGas gas, EulerBoundaryConditions boundary_conditions,
                                                 AxisymmetricEulerOptions options,
                                                 const std::span<const EulerIntegralQuantities> additional_cell_sources)
    : spatial_(mesh_ref, gas, std::move(boundary_conditions), options.spatial_mode, EulerStencilExtent::Automatic,
               options.limiter, options.positivity, options.flux, options.collect_hllc_fallback_points,
               options.boundary_reconstruction),
      options_(options), states_{std::move(initial_state), ConservativeField{mesh_ref.get().cell_count()}}
{
    validate_options(options_);
    if (options_.time_integrator == EulerTimeIntegrator::SspRk2)
        first_stage_.emplace(state().size());
    if (!options_.uses_legacy_discretization())
        alternate_assembly_.emplace(state().size());
    if (!additional_cell_sources.empty())
    {
        if (additional_cell_sources.size() != mesh_ref.get().cell_count())
            throw std::invalid_argument("Euler additional sources must match Mesh cells.");
        additional_source_rate_ = detail::sum_additional_sources(additional_cell_sources);
        additional_cell_sources_.assign(additional_cell_sources.begin(), additional_cell_sources.end());
    }
    const auto summary{spatial_.summarize(state())};
    result_.minimum_density = summary.minimum_density;
    result_.maximum_density = summary.maximum_density;
    result_.minimum_pressure = summary.minimum_pressure;
    result_.maximum_pressure = summary.maximum_pressure;
    result_.integrals = summary.integrals;
    result_.cfl = options_.cfl;
}

AxisymmetricEulerSolver::AxisymmetricEulerSolver(AxisymmetricEulerSolver &&) noexcept = default;
AxisymmetricEulerSolver::~AxisymmetricEulerSolver() = default;

AxisymmetricEulerRestartState AxisymmetricEulerSolver::restart_state() const
{
    return {ConservativeField{state()},
            result_,
            fallback_points_,
            first_stage_fallback_count_,
            additional_cell_sources_.size(),
            options_.flux,
            options_.boundary_reconstruction};
}

AxisymmetricEulerSolver::AxisymmetricEulerSolver(BorrowedMesh mesh_ref, const AxisymmetricEulerRestartState &restart,
                                                 CaloricallyPerfectGas gas, EulerBoundaryConditions conditions,
                                                 AxisymmetricEulerOptions options,
                                                 const std::span<const EulerIntegralQuantities> additional_cell_sources)
    : AxisymmetricEulerSolver(mesh_ref, restart.conservative, gas, std::move(conditions), options,
                              additional_cell_sources)
{
    restore_restart_diagnostics(restart);
}

void AxisymmetricEulerSolver::restore_restart_diagnostics(const AxisymmetricEulerRestartState &restart)
{
    const auto &options{options_};
    if (restart.flux != options.flux)
        throw std::invalid_argument("Euler restart has incompatible flux or fallback policy or flux parameters.");
    if (restart.boundary_reconstruction != options.boundary_reconstruction)
        throw std::invalid_argument("Euler restart has incompatible boundary reconstruction or selected patches.");
    const auto &d{restart.diagnostics};
    for (const double value :
         {d.time, d.time_step, d.cfl, d.radial_pressure_source_rate, d.boundary_outflow_rate.mass,
          d.boundary_outflow_rate.momentum_x, d.boundary_outflow_rate.momentum_r, d.boundary_outflow_rate.energy,
          d.balance_error.mass, d.balance_error.momentum_x, d.balance_error.momentum_r, d.balance_error.energy})
        if (!std::isfinite(value))
            throw std::invalid_argument("Euler restart diagnostics must be finite.");
    if (d.time < 0 || d.time_step < 0 || d.time_step > d.time || d.cfl != options.cfl ||
        (d.accepted_steps == 0 ? (d.time != 0 || d.time_step != 0) : !(d.time > 0 && d.time_step > 0)) ||
        d.accepted_steps > options.maximum_steps || d.rejected_steps > options.maximum_rejected_steps ||
        d.integrals != result_.integrals || d.minimum_density != result_.minimum_density ||
        d.maximum_density != result_.maximum_density || d.minimum_pressure != result_.minimum_pressure ||
        d.maximum_pressure != result_.maximum_pressure ||
        restart.additional_source_count != additional_cell_sources_.size() ||
        !(d.positivity.minimum_coefficient >= 0 && d.positivity.minimum_coefficient <= 1) ||
        ((options.positivity == EulerPositivity::None || d.accepted_steps == 0) &&
         d.positivity != EulerPositivityDiagnostics{}) ||
        ((options.flux.fallback == EulerHllcFallback::Reject || d.accepted_steps == 0) &&
         d.hllc_fallback != EulerHllcDiagnostics{}))
        throw std::invalid_argument("Euler restart has inconsistent times, counters or accepted-state diagnostics.");
    const bool hlle_fallback{options.flux.fallback == EulerHllcFallback::Hlle};
    if (hlle_fallback && (d.hllc_fallback.count[0] != 0 || d.hllc_fallback.count[3] != 0))
        throw std::invalid_argument("Euler restart contains ineligible HLLE fallback reasons.");
    if (d.accepted_steps == 0 && (d.boundary_outflow_rate != EulerIntegralQuantities{} ||
                                  d.radial_pressure_source_rate != 0 || d.balance_error != EulerIntegralQuantities{}))
        throw std::invalid_argument("Euler restart initial state cannot contain accepted-step rates or defects.");
    if (restart.first_stage_fallback_count > restart.fallback_points.size() ||
        (options.time_integrator == EulerTimeIntegrator::ForwardEuler &&
         restart.first_stage_fallback_count != restart.fallback_points.size()) ||
        (!options.collect_hllc_fallback_points && !restart.fallback_points.empty()))
        throw std::invalid_argument("Euler restart has inconsistent fallback stages or collection.");
    EulerHllcDiagnostics counts;
    const Index point_count{options.spatial_mode == EulerSpatialDiscretization::Constant ||
                                    options.spatial_mode == EulerSpatialDiscretization::LinearSurfaceCenter
                                ? 1U
                                : 2U};
    const auto &mesh{spatial_.mesh()};
    for (Index i = 0; i < restart.fallback_points.size(); ++i)
    {
        const auto &point{restart.fallback_points.at(i)};
        const auto reason{static_cast<Index>(point.reason)};
        if (point.face >= mesh.face_count() || mesh.face_adjacencies()[point.face].is_boundary() ||
            point.point >= point_count || reason == 0 || reason > counts.count.size() ||
            point.flux != (hlle_fallback ? EulerNumericalFlux::Hlle : EulerNumericalFlux::Rusanov))
            throw std::invalid_argument("Euler restart has an invalid fallback point.");
        if (i != 0 && i != restart.first_stage_fallback_count)
        {
            const auto &previous{restart.fallback_points.at(i - 1)};
            if (point.face < previous.face || (point.face == previous.face && point.point <= previous.point))
                throw std::invalid_argument("Euler restart fallback points must be ordered within each stage.");
        }
        ++counts.count.at(reason - 1);
    }
    if (options.collect_hllc_fallback_points && counts != d.hllc_fallback)
        throw std::invalid_argument("Euler restart fallback locations disagree with the accepted counters.");
    fallback_points_ = restart.fallback_points;
    first_stage_fallback_count_ = restart.first_stage_fallback_count;
    result_ = d;
}

const detail::EulerSpatialAssembly &AxisymmetricEulerSolver::accepted_assembly() const
{
    if (!accepted_in_alternate_assembly_)
        return spatial_.assembly();
    if (!alternate_assembly_.has_value())
        throw std::logic_error("Missing accepted Euler assembly workspace.");
    return *alternate_assembly_;
}

const detail::EulerSpatialAssembly *AxisymmetricEulerSolver::assemble_candidate(const ConservativeField &field,
                                                                                const double time, const char *context,
                                                                                std::string &failure,
                                                                                NavierStokesRejection &reason)
{
    if (!alternate_assembly_.has_value())
        throw std::logic_error("Missing candidate Euler assembly workspace.");
    auto &alternate{*alternate_assembly_};
    double *boundary_seconds{options_.collect_timings ? &timings_.boundary_flux_seconds : nullptr};
    double *reconstruction_seconds{options_.collect_timings ? &timings_.reconstruction_seconds : nullptr};
    double *limiting_seconds{options_.collect_timings ? &timings_.limiting_seconds : nullptr};
    double *positivity_seconds{options_.collect_timings ? &timings_.positivity_seconds : nullptr};
    const auto start{options_.collect_timings ? Clock::now() : Clock::time_point{}};
    const auto sources{navier_stokes_ ? navier_stokes_->sources(time)
                                      : std::span<const EulerIntegralQuantities>{additional_cell_sources_}};
    detail::EulerSpatialAssembly *assembled{};
    reason = NavierStokesRejection::Assembly;
    try
    {
        if (accepted_in_alternate_assembly_)
        {
            spatial_.assemble(field, boundary_seconds, sources, reconstruction_seconds, limiting_seconds,
                              positivity_seconds);
            assembled = &spatial_.assembly_;
        }
        else
        {
            spatial_.assemble_into(field, alternate, boundary_seconds, sources, reconstruction_seconds,
                                   limiting_seconds, positivity_seconds);
            assembled = &alternate;
        }
        if (navier_stokes_)
            navier_stokes_->add(spatial_, field, *assembled, !accepted_in_alternate_assembly_);
    }
    catch (const EulerStateAdmissibilityError &error)
    {
        assembled = nullptr;
        failure = std::string{context} + ": " + error.what();
    }
    catch (const ViscousTemperatureError &error)
    {
        assembled = nullptr;
        reason = NavierStokesRejection::Temperature;
        failure = std::string{context} + ": " + error.what();
    }
    catch (const EulerPositivityReferenceError &error)
    {
        assembled = nullptr;
        failure = std::string{context} + ": " + error.what();
    }
    catch (const EulerHllcModelError &error)
    {
        assembled = nullptr;
        failure = std::string{context} + ": " + error.what();
    }
    catch (const EulerHlleModelError &error)
    {
        assembled = nullptr;
        failure = std::string{context} + ": " + error.what();
    }
    catch (const EulerSlau2ModelError &error)
    {
        assembled = nullptr;
        failure = std::string{context} + ": " + error.what();
    }
    catch (const EulerAusmPlusUpModelError &error)
    {
        assembled = nullptr;
        failure = std::string{context} + ": " + error.what();
    }
    catch (const EulerBoundaryCompatibilityError &error)
    {
        assembled = nullptr;
        failure = std::string{context} + ": " + error.what();
    }
    if (options_.collect_timings)
        timings_.assembly_seconds += std::chrono::duration<double>(Clock::now() - start).count();
    return assembled;
}

void AxisymmetricEulerSolver::prepare_spatial_residual()
{
    static_cast<void>(spatial_.mesh());
    if (!spatial_residual_ready_)
    {
        const auto start{options_.collect_timings ? Clock::now() : Clock::time_point{}};
        const auto sources{navier_stokes_ ? navier_stokes_->sources(result_.time)
                                          : std::span<const EulerIntegralQuantities>{additional_cell_sources_}};
        spatial_.assemble(state(), options_.collect_timings ? &timings_.boundary_flux_seconds : nullptr, sources,
                          options_.collect_timings ? &timings_.reconstruction_seconds : nullptr,
                          options_.collect_timings ? &timings_.limiting_seconds : nullptr,
                          options_.collect_timings ? &timings_.positivity_seconds : nullptr);
        if (navier_stokes_)
            navier_stokes_->add(spatial_, state(), spatial_.assembly_, false);
        spatial_residual_ready_ = true;
        if (options_.collect_timings)
            timings_.assembly_seconds += std::chrono::duration<double>(Clock::now() - start).count();
    }
}

double AxisymmetricEulerSolver::prepare_time_step()
{
    prepare_spatial_residual();
    if (navier_stokes_)
        return navier_stokes_->limit(accepted_in_alternate_assembly_).combined;
    if (assembled_time_step_)
        return *assembled_time_step_;
    const auto start{options_.collect_timings ? Clock::now() : Clock::time_point{}};
    assembled_time_step_ = cfl_step(geometry().cell_volumes(), accepted_assembly().wave_sums(), options_.cfl);
    if (options_.collect_timings)
        timings_.assembly_seconds += std::chrono::duration<double>(Clock::now() - start).count();
    return *assembled_time_step_;
}

EulerCflEvaluation AxisymmetricEulerSolver::evaluate_cfl()
{
    return {prepare_time_step(), accepted_assembly().wave_sums()};
}

EulerResidualEvaluation AxisymmetricEulerSolver::evaluate_steady_residual()
{
    prepare_spatial_residual();
    return accepted_assembly().summarize_residual();
}

std::span<const detail::EulerHllcFallbackPoint> AxisymmetricEulerSolver::hllc_fallback_points(const Index stage) const
{
    const std::span<const detail::EulerHllcFallbackPoint> points{fallback_points_};
    if (stage == 0)
        return points.first(first_stage_fallback_count_);
    if (stage == 1)
        return points.subspan(first_stage_fallback_count_);
    throw std::invalid_argument("Expected Euler stage 0 or 1.");
}

const AxisymmetricEulerResult &AxisymmetricEulerSolver::step(const double final_time)
{
    if (!std::isfinite(final_time) || final_time < result_.time)
        throw std::invalid_argument("Euler final time must be finite and not earlier than current time.");
    if (final_time == result_.time)
        return result_;
    if (result_.accepted_steps >= options_.maximum_steps)
        throw std::runtime_error("Euler maximum accepted-step count reached.");
    if (result_.rejected_steps >= options_.maximum_rejected_steps)
        throw std::runtime_error("Euler maximum rejected-step count reached.");
    const double remaining{final_time - result_.time};
    const double limit{prepare_time_step()};
    // Leave room for the modest change of the active transport bound between RK stages.
    constexpr double transport_rk_stage_margin{0.95};
    const double proposal{navier_stokes_ && first_stage_ ? transport_rk_stage_margin * limit : limit};
    double dt{std::min(proposal, remaining)};
    const auto update_start{options_.collect_timings ? Clock::now() : Clock::time_point{}};
    const double assembly_before_trials{timings_.assembly_seconds};
    auto &candidate{states_.at(1 - current_)};
    const auto &accepted{accepted_assembly()};
    const auto first_points{accepted.hllc_fallback_points()};
    const bool check_trial_assembly{alternate_assembly_.has_value()};
    std::string failure;
    for (Index attempt = 0; attempt < options_.maximum_step_attempts; ++attempt)
    {
        if (!(dt > 0.0) || !std::isfinite(dt) || !(result_.time + dt > result_.time))
            throw std::runtime_error("Euler time step cannot advance physical time. " + failure);
        const double trial_time{dt == remaining ? final_time : result_.time + dt};
        const bool trial_slot{!accepted_in_alternate_assembly_};
        NavierStokesRejection rejection{NavierStokesRejection::CellState};
        auto ns_rates{navier_stokes_ ? navier_stokes_->rates(accepted_in_alternate_assembly_)
                                     : NavierStokesStageRates{}};
        StepRates rates{accepted.boundary_outflow(), accepted.radial_source()};
        auto positivity{accepted.positivity()};
        auto hllc_fallback{accepted.hllc_fallback()};
        trial_fallback_points_.assign(first_points.begin(), first_points.end());
        bool admissible{};
        if (first_stage_.has_value())
        {
            auto &stage{*first_stage_};
            if (!advance_candidate(state(), accepted.residual(), geometry(), spatial_.gas(), dt, stage, failure))
                failure.insert(0, "SSP-RK2 first stage: ");
            else if (const auto *second{
                         assemble_candidate(stage, trial_time, "SSP-RK2 second-stage assembly", failure, rejection)})
            {
                const auto bound{
                    navier_stokes_ ? navier_stokes_->limit(trial_slot)
                                   : NavierStokesStepLimit{
                                         cfl_step(geometry().cell_volumes(), second->wave_sums(), options_.cfl), 0, 0}};
                if (dt > bound.combined)
                {
                    rejection = dt > bound.convective  ? NavierStokesRejection::ConvectiveStep
                                : dt > bound.diffusive ? NavierStokesRejection::DiffusiveStep
                                                       : NavierStokesRejection::CombinedStep;
                    failure = "SSP-RK2 second-stage CFL bound exceeded.";
                }
                else
                {
                    rejection = NavierStokesRejection::CellState;
                    admissible = advance_candidate(
                        stage, second->residual(), geometry(), spatial_.gas(), dt, candidate, failure, &state(),
                        navier_stokes_ || options_.positivity == EulerPositivity::ConservativeContraction);
                    if (admissible)
                    {
                        rates = midpoint_rates(rates, *second);
                        if (navier_stokes_)
                            ns_rates = midpoint(ns_rates, navier_stokes_->rates(trial_slot));
                        positivity.accumulate(second->positivity());
                        hllc_fallback.accumulate(second->hllc_fallback());
                        const auto points{second->hllc_fallback_points()};
                        trial_fallback_points_.insert(trial_fallback_points_.end(), points.begin(), points.end());
                    }
                    else
                        failure.insert(0, "SSP-RK2 second-stage update: ");
                }
            }
        }
        else
            admissible =
                advance_candidate(state(), accepted.residual(), geometry(), spatial_.gas(), dt, candidate, failure);
        if (admissible)
            admissible = check_trial_assembly
                             ? assemble_candidate(candidate, trial_time, "Euler candidate-state assembly", failure,
                                                  rejection) != nullptr
                             : candidate_boundaries_compatible(spatial_, candidate, dt, failure);
        if (admissible)
        {
            const auto summary{spatial_.summarize(candidate)};
            AxisymmetricEulerResult next;
            next.integrals = summary.integrals;
            next.minimum_density = summary.minimum_density;
            next.maximum_density = summary.maximum_density;
            next.minimum_pressure = summary.minimum_pressure;
            next.maximum_pressure = summary.maximum_pressure;
            next.time = trial_time;
            next.time_step = dt;
            next.cfl = options_.cfl;
            next.accepted_steps = result_.accepted_steps + 1;
            next.rejected_steps = result_.rejected_steps;
            next.boundary_outflow_rate = rates.outflow;
            next.radial_pressure_source_rate = rates.radial_source;
            if (navier_stokes_)
            {
                add_viscous_outflow(next.boundary_outflow_rate, ns_rates.viscous_boundary);
                next.balance_error =
                    balance_error(result_.integrals, next.integrals, next.boundary_outflow_rate,
                                  finite_value(static_cast<long double>(rates.radial_source) + ns_rates.hoop_source),
                                  ns_rates.additional_source, dt);
            }
            else
                next.balance_error = balance_error(result_.integrals, next.integrals, rates.outflow,
                                                   rates.radial_source, additional_source_rate_, dt);
            next.positivity = positivity;
            next.hllc_fallback = hllc_fallback;
            current_ = 1 - current_;
            result_ = next;
            if (navier_stokes_)
                navier_stokes_->accepted(ns_rates);
            fallback_points_.swap(trial_fallback_points_);
            first_stage_fallback_count_ = first_points.size();
            if (check_trial_assembly)
                accepted_in_alternate_assembly_ = !accepted_in_alternate_assembly_;
            spatial_residual_ready_ = check_trial_assembly;
            assembled_time_step_.reset();
            if (options_.collect_timings)
                timings_.time_update_seconds +=
                    std::max(0.0, std::chrono::duration<double>(Clock::now() - update_start).count() -
                                      (timings_.assembly_seconds - assembly_before_trials));
            return result_;
        }
        ++result_.rejected_steps;
        if (navier_stokes_)
            navier_stokes_->rejected(rejection);
        if (result_.rejected_steps >= options_.maximum_rejected_steps)
            throw std::runtime_error("Euler maximum rejected-step count reached. " + failure);
        dt *= 0.5;
    }
    throw std::runtime_error("Euler exhausted time-step attempts. " + failure);
}

const AxisymmetricEulerResult &AxisymmetricEulerSolver::advance_to(const double final_time)
{
    // step() also validates a target equal to or earlier than the current time.
    step(final_time);
    while (result_.time < final_time)
        step(final_time);
    return result_;
}

} // namespace cfd
