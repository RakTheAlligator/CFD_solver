#include "cfd/compressible/AxisymmetricEulerSolver.hpp"

#include "EulerFiniteValue.hpp"
#include "cfd/compressible/EulerCharacteristicBoundaryFlux.hpp"
#include "cfd/mesh/Mesh.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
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

EulerIntegralQuantities sum_additional_sources(const std::span<const EulerIntegralQuantities> sources)
{
    long double mass{}, mx{}, mr{}, energy{};
    for (const auto &source : sources)
    {
        if (!std::isfinite(source.mass) || !std::isfinite(source.momentum_x) || !std::isfinite(source.momentum_r) ||
            !std::isfinite(source.energy))
            throw std::invalid_argument("Euler additional source rates must be finite.");
        mass += source.mass;
        mx += source.momentum_x;
        mr += source.momentum_r;
        energy += source.energy;
    }
    return {finite_value(mass), finite_value(mx), finite_value(mr), finite_value(energy)};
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

AxisymmetricEulerSolver::AxisymmetricEulerSolver(BorrowedMesh mesh_ref, const ConservativeField &initial_state,
                                                 CaloricallyPerfectGas gas, EulerBoundaryConditions boundary_conditions,
                                                 AxisymmetricEulerOptions options,
                                                 const std::span<const EulerIntegralQuantities> additional_cell_sources)
    : spatial_(mesh_ref, gas, std::move(boundary_conditions)), options_(options),
      states_{ConservativeField{initial_state}, ConservativeField{mesh_ref.get().cell_count()}}
{
    validate_options(options_);
    if (!additional_cell_sources.empty())
    {
        if (additional_cell_sources.size() != mesh_ref.get().cell_count())
            throw std::invalid_argument("Euler additional sources must match Mesh cells.");
        additional_source_rate_ = sum_additional_sources(additional_cell_sources);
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

AxisymmetricEulerRestartState AxisymmetricEulerSolver::restart_state() const
{
    if (!additional_cell_sources_.empty())
        throw std::logic_error("Euler restart does not store additional cell sources.");
    return {ConservativeField{state()}, result_};
}

AxisymmetricEulerSolver::AxisymmetricEulerSolver(BorrowedMesh mesh_ref, const AxisymmetricEulerRestartState &restart,
                                                 CaloricallyPerfectGas gas, EulerBoundaryConditions conditions,
                                                 AxisymmetricEulerOptions options)
    : AxisymmetricEulerSolver(mesh_ref, restart.conservative, gas, std::move(conditions), options)
{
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
        d.maximum_pressure != result_.maximum_pressure)
        throw std::invalid_argument("Euler restart has inconsistent times, counters or accepted-state diagnostics.");
    if (d.accepted_steps == 0 && (d.boundary_outflow_rate != EulerIntegralQuantities{} ||
                                  d.radial_pressure_source_rate != 0 || d.balance_error != EulerIntegralQuantities{}))
        throw std::invalid_argument("Euler restart initial state cannot contain accepted-step rates or defects.");
    result_ = d;
}

void AxisymmetricEulerSolver::prepare_spatial_residual()
{
    static_cast<void>(spatial_.mesh());
    if (!spatial_residual_ready_)
    {
        const auto start{options_.collect_timings ? Clock::now() : Clock::time_point{}};
        spatial_.assemble(state(), options_.collect_timings ? &timings_.boundary_flux_seconds : nullptr,
                          additional_cell_sources_);
        spatial_residual_ready_ = true;
        if (options_.collect_timings)
            timings_.assembly_seconds += std::chrono::duration<double>(Clock::now() - start).count();
    }
}

double AxisymmetricEulerSolver::prepare_time_step()
{
    prepare_spatial_residual();
    if (assembled_time_step_)
        return *assembled_time_step_;
    const auto start{options_.collect_timings ? Clock::now() : Clock::time_point{}};
    long double dt{std::numeric_limits<long double>::infinity()};
    for (Index cell = 0; cell < state().size(); ++cell)
    {
        if (!(spatial_.wave_sums()[cell] > 0.0))
            throw std::runtime_error("Euler cell has no finite positive wave scale.");
        dt = std::min(dt, static_cast<long double>(options_.cfl) * geometry().cell_volumes()[cell] /
                              spatial_.wave_sums()[cell]);
    }
    assembled_time_step_ = finite_value(dt);
    if (options_.collect_timings)
        timings_.assembly_seconds += std::chrono::duration<double>(Clock::now() - start).count();
    return *assembled_time_step_;
}

EulerCflEvaluation AxisymmetricEulerSolver::evaluate_cfl()
{
    return {prepare_time_step(), spatial_.wave_sums()};
}

EulerResidualEvaluation AxisymmetricEulerSolver::evaluate_steady_residual()
{
    prepare_spatial_residual();
    return spatial_.summarize_residual();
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
    double dt{std::min(prepare_time_step(), remaining)};
    const auto update_start{options_.collect_timings ? Clock::now() : Clock::time_point{}};
    auto &candidate{states_.at(1 - current_)};
    std::string failure;
    for (Index attempt = 0; attempt < options_.maximum_step_attempts; ++attempt)
    {
        if (!(dt > 0.0) || !std::isfinite(dt) || !(result_.time + dt > result_.time))
            throw std::runtime_error("Euler time step cannot advance physical time. " + failure);
        bool admissible{true};
        for (Index cell = 0; cell < state().size(); ++cell)
        {
            const auto old{state().state(cell)}, rate{spatial_.residual().state(cell)};
            const long double scale{static_cast<long double>(dt) / geometry().cell_volumes()[cell]};
            const std::array<long double, 4> attempted{
                old.density + scale * rate.density, old.momentum_x + scale * rate.momentum_x,
                old.momentum_r + scale * rate.momentum_r, old.total_energy_density + scale * rate.total_energy_density};
            ConservativeState value{};
            try
            {
                value = {finite_value(attempted[0]), finite_value(attempted[1]), finite_value(attempted[2]),
                         finite_value(attempted[3])};
                (void)spatial_.gas().evaluate(value);
            }
            catch (const std::runtime_error &error)
            {
                failure = invalid_candidate(cell, attempted, dt, error.what());
                admissible = false;
                break;
            }
            candidate.set_state(cell, value);
        }
        if (admissible && candidate_boundaries_compatible(spatial_, candidate, dt, failure))
        {
            const auto summary{spatial_.summarize(candidate)};
            AxisymmetricEulerResult next;
            next.integrals = summary.integrals;
            next.minimum_density = summary.minimum_density;
            next.maximum_density = summary.maximum_density;
            next.minimum_pressure = summary.minimum_pressure;
            next.maximum_pressure = summary.maximum_pressure;
            next.time = dt == remaining ? final_time : result_.time + dt;
            next.time_step = dt;
            next.cfl = options_.cfl;
            next.accepted_steps = result_.accepted_steps + 1;
            next.rejected_steps = result_.rejected_steps;
            next.boundary_outflow_rate = spatial_.boundary_outflow();
            next.radial_pressure_source_rate = spatial_.radial_source();
            next.balance_error = balance_error(result_.integrals, next.integrals, spatial_.boundary_outflow(),
                                               spatial_.radial_source(), additional_source_rate_, dt);
            current_ = 1 - current_;
            result_ = next;
            spatial_residual_ready_ = false;
            assembled_time_step_.reset();
            if (options_.collect_timings)
                timings_.time_update_seconds += std::chrono::duration<double>(Clock::now() - update_start).count();
            return result_;
        }
        ++result_.rejected_steps;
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
