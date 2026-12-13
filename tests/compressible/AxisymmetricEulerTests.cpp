#include "../support/TestUtils.hpp"
#include "cfd/compressible/boundary/EulerCharacteristicBoundaryFlux.hpp"
#include "cfd/compressible/solvers/AxisymmetricEulerSolver.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "compressible/support/EulerTube.hpp"

#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <type_traits>

namespace
{
using cfd::test::require;
using cfd::test::require_near;
using cfd::test::require_throws_with_message;
using Type = cfd::EulerBoundaryConditionType;
const cfd::CaloricallyPerfectGas gas{1.4, 1.0};
constexpr double tolerance{2.0e-12};
static_assert(!std::is_copy_constructible_v<cfd::AxisymmetricEulerSolver>);
static_assert(std::is_nothrow_move_constructible_v<cfd::AxisymmetricEulerSolver>);

void require_balance(const cfd::AxisymmetricEulerResult &result)
{
    require_near(result.balance_error.mass, 0.0, tolerance, "Mass balance defect.");
    require_near(result.balance_error.momentum_x, 0.0, tolerance, "Axial momentum balance defect.");
    require_near(result.balance_error.momentum_r, 0.0, tolerance, "Radial balance must include pressure source.");
    require_near(result.balance_error.energy, 0.0, tolerance, "Energy balance defect.");
}

void require_uniform(const cfd::ConservativeField &field, const cfd::ConservativeState expected)
{
    for (cfd::Index cell = 0; cell < field.size(); ++cell)
    {
        const auto actual{field.state(cell)};
        require_near(actual.density, expected.density, tolerance, "Uniform density changed.");
        require_near(actual.momentum_x, expected.momentum_x, tolerance, "Uniform axial momentum changed.");
        require_near(actual.momentum_r, expected.momentum_r, tolerance, "Spurious radial momentum.");
        require_near(actual.total_energy_density, expected.total_energy_density, tolerance, "Uniform energy changed.");
    }
}

void test_additional_sources_and_retry()
{
    const auto built{cfd::build_mesh(cfd::verification::make_euler_tube(1, 1))};
    const auto bc{cfd::verification::euler_tube_conditions()};
    const auto initial{gas.to_conservative({1, 0, 0, 1})};
    const cfd::ConservativeField field{1, initial};
    constexpr double volume{std::numbers::pi};
    const cfd::EulerIntegralQuantities rate{-24 * volume, .5 * volume, -.25 * volume, .75 * volume};
    std::array sources{rate};
    cfd::AxisymmetricEulerSolver trial{built.mesh, field, gas, bc, {.cfl = 1, .maximum_step_attempts = 2}, sources};
    sources[0] = {};
    require(trial.additional_source_rate() == rate, "Solver must own the fixed integrated rates.");
    const auto residual{trial.evaluate_steady_residual()};
    const std::array expected{std::abs(rate.mass), std::abs(rate.momentum_x), std::abs(rate.momentum_r),
                              std::abs(rate.energy)};
    for (cfd::Index n = 0; n < expected.size(); ++n)
        require_near(residual.absolute_residual[n], expected[n], tolerance, "Additional rate missing from residual.");

    constexpr double dt{1.0 / 32};
    const auto &accepted{trial.step(2 * dt)};
    require(accepted.time == dt && accepted.time_step == dt && accepted.rejected_steps == 1,
            "Source-driven EOS failure must retry with a halved step.");
    require_uniform(trial.state(), {1 - 24 * dt, .5 * dt, -.25 * dt, initial.total_energy_density + .75 * dt});
    require_balance(accepted);
    sources[0] = rate;
    const auto snapshot{trial.restart_state()};
    require_throws_with_message<std::invalid_argument>(
        [&] { const cfd::AxisymmetricEulerSolver unforced{built.mesh, snapshot, gas, bc, {.cfl = 1}}; }, "inconsistent",
        "A forced state cannot be resumed without its source rates.");
    cfd::AxisymmetricEulerSolver rejected{built.mesh, field, gas, bc, {.cfl = 1, .maximum_step_attempts = 1}, sources};
    const auto before{rejected.diagnostics()};
    require_throws_with_message<std::runtime_error>([&] { (void)rejected.step(2 * dt); }, "exhausted",
                                                    "Negative density on a forced step must be rejected.");
    auto afterward{rejected.diagnostics()};
    require(afterward.rejected_steps == 1, "Rejected count must be recorded.");
    afterward.rejected_steps = 0;
    require(afterward == before, "A rejected forced step changed accepted diagnostics.");
    require_uniform(rejected.state(), initial);

    const std::array wrong_size{rate, rate};
    require_throws_with_message<std::invalid_argument>(
        [&] { const cfd::AxisymmetricEulerSolver bad{built.mesh, field, gas, bc, {}, wrong_size}; }, "match Mesh cells",
        "Additional source cardinality must be checked.");
    sources[0].energy = std::numeric_limits<double>::quiet_NaN();
    require_throws_with_message<std::invalid_argument>(
        [&] { const cfd::AxisymmetricEulerSolver bad{built.mesh, field, gas, bc, {}, sources}; }, "finite",
        "Nonfinite additional source must be rejected.");
}

void test_zero_additional_sources()
{
    const auto built{cfd::build_mesh(cfd::verification::make_euler_tube(3, 2))};
    const auto bc{cfd::verification::euler_tube_conditions()};
    cfd::ConservativeField initial{6};
    for (cfd::Index cell = 0; cell < initial.size(); ++cell)
        initial.set_state(cell, gas.to_conservative({1 + .02 * cell, .1, .01, 1 + .01 * cell}));
    const std::array<cfd::EulerIntegralQuantities, 6> zeros{};
    cfd::AxisymmetricEulerSolver baseline{built.mesh, initial, gas, bc};
    cfd::AxisymmetricEulerSolver with_zeros{built.mesh, initial, gas, bc, {}, zeros};
    for (const double time : {1.0 / 128, 1.0 / 64, 1.0 / 32})
    {
        require(baseline.step(time) == with_zeros.step(time), "Zero forcing changed accepted diagnostics.");
        for (cfd::Index cell = 0; cell < initial.size(); ++cell)
        {
            const auto [rho, mx, mr, energy]{baseline.state().state(cell)};
            const auto other{with_zeros.state().state(cell)};
            require(rho == other.density && mx == other.momentum_x && mr == other.momentum_r &&
                        energy == other.total_energy_density,
                    "Zero forcing changed the accepted field.");
        }
    }
}

void test_uniform_rest_and_axial_flow()
{
    for (const auto type : {cfd::verification::EulerTubeCells::Quad, cfd::verification::EulerTubeCells::Triangle,
                            cfd::verification::EulerTubeCells::Mixed})
    {
        const auto built{cfd::build_mesh(cfd::verification::make_euler_tube(3, 2, type))};
        for (const double ux : {0.0, 0.7})
        {
            const auto initial{gas.to_conservative({1.0, ux, 0.0, 2.0})};
            const cfd::ConservativeField field{built.mesh.cell_count(), initial};
            cfd::AxisymmetricEulerSolver solver{built.mesh, field, gas, cfd::verification::euler_tube_conditions()};
            while (solver.diagnostics().time < 0.2)
            {
                require_balance(solver.step(0.2));
                require_uniform(solver.state(), initial);
            }
            require(solver.diagnostics().accepted_steps > 1, "Uniform test must exercise several steps.");
            require(solver.diagnostics().rejected_steps == 0, "Uniform flow should not reject steps.");
            require_near(solver.diagnostics().integrals.mass, std::numbers::pi, tolerance, "Wrong cylinder mass.");
        }
    }
}

void test_pressure_source_cfl_axis_and_final_time()
{
    const auto built{cfd::build_mesh(cfd::verification::make_euler_tube(1, 1))};
    const cfd::ConservativeField field{1, gas.to_conservative({1.0, 0.0, 0.0, 1.0})};
    cfd::AxisymmetricEulerSolver solver{built.mesh, field, gas, cfd::verification::euler_tube_conditions()};
    // Cylinder: V=pi, axial areas=pi each, radial wall=2*pi, axis=0.
    // Sum(A*lambda)=4*pi*sqrt(1.4); dt=CFL/(4*sqrt(1.4)).
    const double dt{0.2 / (4.0 * std::sqrt(1.4))};
    const auto first{solver.step(1.0)};
    require_near(first.time_step, dt, tolerance, "Incorrect analytical cylinder CFL step.");
    require_near(first.boundary_outflow_rate.momentum_r, 2.0 * std::numbers::pi, tolerance,
                 "Incorrect wall pressure flux.");
    require_near(first.radial_pressure_source_rate, 2.0 * std::numbers::pi, tolerance,
                 "Incorrect geometric pressure source.");
    require(first.boundary_outflow_rate.mass == 0.0 && first.boundary_outflow_rate.energy == 0.0,
            "Rest/axis must have exactly zero mass and energy outflow.");
    require_balance(first);
    const auto final{solver.advance_to(0.123)};
    require(final.time == 0.123 && final.time_step > 0.0, "Final time must be reached without overshooting.");
    require(solver.step(0.123).accepted_steps == final.accepted_steps, "Already reached target must be a no-op.");
    require_throws_with_message<std::invalid_argument>([&] { solver.step(0.1); }, "final time",
                                                       "Past target accepted.");
}

void test_internal_face_conservation_and_closed_walls()
{
    const auto built{cfd::build_mesh(cfd::verification::make_euler_tube(2, 1))};
    cfd::ConservativeField field{2, gas.to_conservative({1.0, 0.0, 0.0, 1.0})};
    field.set_state(1, gas.to_conservative({2.0, 0.0, 0.0, 1.0}));
    cfd::AxisymmetricEulerSolver solver{
        built.mesh, field, gas, {4, {Type::Axis, Type::SlipWall, Type::SlipWall, Type::SlipWall}}};
    const auto initial{solver.diagnostics().integrals};
    const auto first{solver.step(0.001)};
    // Independent 1D Rusanov mass flux: -sqrt(1.4)*(2-1)/2, area/volume=2.
    const double increment{0.001 * std::sqrt(1.4)};
    require_near(solver.state().density()[0], 1.0 + increment, tolerance, "Owner face sign or area incorrect.");
    require_near(solver.state().density()[1], 2.0 - increment, tolerance, "Neighbor flux must be opposite.");
    require_balance(first);
    while (solver.diagnostics().time < 0.1)
    {
        const auto &result{solver.step(0.1)};
        require_balance(result);
        require(result.boundary_outflow_rate.mass == 0.0 && result.boundary_outflow_rate.energy == 0.0,
                "Slip walls must have zero mass/energy flux.");
        require_near(result.integrals.mass, initial.mass, tolerance, "Closed-tube mass changed.");
        require_near(result.integrals.energy, initial.energy, tolerance, "Closed-tube energy changed.");
    }
}

void test_cfl_diagnostic_uses_current_cached_assembly()
{
    const auto built{cfd::build_mesh(cfd::verification::make_euler_tube(1, 1))};
    const cfd::ConservativeField field{1, gas.to_conservative({1.0, 0.0, 0.0, 1.0})};
    cfd::AxisymmetricEulerSolver solver{built.mesh, field, gas, cfd::verification::euler_tube_conditions()};
    const auto before{solver.diagnostics()};
    const auto proposal{solver.evaluate_cfl()};
    require(proposal.cell_wave_sums.size() == 1, "CFL diagnostic cardinality.");
    // Independently known cylinder: V=pi, sum(A*lambda)=4*pi*sqrt(1.4).
    require_near(proposal.cell_wave_sums[0], 4 * std::numbers::pi * std::sqrt(1.4), tolerance,
                 "CFL diagnostic must use actual face wave sums.");
    require_near(proposal.time_step, 0.2 / (4 * std::sqrt(1.4)), tolerance, "CFL proposal incorrect.");
    require(solver.diagnostics() == before, "CFL diagnostic must not change accepted diagnostics.");
    require(solver.evaluate_cfl().cell_wave_sums.data() == proposal.cell_wave_sums.data(),
            "Repeated diagnostic must reuse persistent assembly storage.");
    const double proposed{proposal.time_step};
    require(solver.step(1.0).time_step == proposed, "Step must consume the same CFL assembly.");
    require_balance(solver.diagnostics());

    // Nonuniform density evolves: compare a fresh proposal after invalidation
    // with an unobserved solver. Diagnostic calls must not change the trajectory.
    const auto pair{cfd::build_mesh(cfd::verification::make_euler_tube(2, 1))};
    cfd::ConservativeField nonuniform{2, gas.to_conservative({1.0, 0.0, 0.0, 1.0})};
    nonuniform.set_state(1, gas.to_conservative({2.0, 0.0, 0.0, 1.0}));
    const cfd::EulerBoundaryConditions walls{4, {Type::Axis, Type::SlipWall, Type::SlipWall, Type::SlipWall}};
    cfd::AxisymmetricEulerSolver observed{pair.mesh, nonuniform, gas, walls};
    cfd::AxisymmetricEulerSolver control{pair.mesh, nonuniform, gas, walls};
    for (int step = 0; step < 3; ++step)
    {
        const double next{observed.evaluate_cfl().time_step};
        observed.step(1.0);
        control.step(1.0);
        require(observed.diagnostics().time_step == next, "Stale CFL proposal after accepted step.");
        require(observed.diagnostics() == control.diagnostics(), "CFL observation changed trajectory.");
        for (cfd::Index cell = 0; cell < nonuniform.size(); ++cell)
        {
            const auto a{observed.state().state(cell)}, b{control.state().state(cell)};
            require(a.density == b.density && a.momentum_x == b.momentum_x && a.momentum_r == b.momentum_r &&
                        a.total_energy_density == b.total_energy_density,
                    "CFL observation changed fields.");
        }
    }
}

void test_oblique_slip_walls_are_impermeable()
{
    cfd::RawMeshData raw;
    raw.nodes = {{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}};
    raw.cell_types = {cfd::CellType::Triangle};
    raw.cell_nodes = {0, 1, 2};
    raw.cell_node_offsets = {0, 3};
    raw.boundary_groups = {{0, "axis"}, {1, "wall"}};
    raw.boundary_edges = {{{0, 1}, 0}, {{1, 2}, 1}, {{2, 0}, 1}};
    const auto built{cfd::build_mesh(std::move(raw))};
    const cfd::ConservativeField initial{1, gas.to_conservative({1.0, 0.6, 0.4, 1.0})};
    cfd::AxisymmetricEulerSolver solver{built.mesh, initial, gas, {2, {Type::Axis, Type::SlipWall}}};
    const auto integrals{solver.diagnostics().integrals};
    while (solver.diagnostics().time < 0.1)
    {
        const auto result{solver.step(0.1)};
        require(result.boundary_outflow_rate.mass == 0.0 && result.boundary_outflow_rate.energy == 0.0,
                "Oblique reflected walls must be exactly impermeable.");
        require_near(result.integrals.mass, integrals.mass, tolerance, "Oblique wall leaked mass.");
        require_near(result.integrals.energy, integrals.energy, tolerance, "Oblique wall leaked energy.");
        require_balance(result);
    }
}

void test_input_and_boundary_validation()
{
    const auto built{cfd::build_mesh(cfd::verification::make_euler_tube(1, 1))};
    const cfd::ConservativeField field{1, gas.to_conservative({1.0, 0.0, 0.0, 1.0})};
    require_throws_with_message<std::invalid_argument>([] { const cfd::EulerBoundaryConditions bc{1, {}}; }, "count",
                                                       "Missing BC accepted.");
    require_throws_with_message<std::invalid_argument>(
        [] {
            const auto unsupported{std::bit_cast<Type>(std::uint8_t{255})};
            const cfd::EulerBoundaryConditions bc{1, {unsupported}};
        },
        "Unsupported", "Unknown BC accepted.");
    for (const auto conditions : {std::array{Type::SlipWall, Type::SlipWall, Type::SlipWall, Type::SlipWall},
                                  std::array{Type::Axis, Type::Axis, Type::SlipWall, Type::SlipWall}})
    {
        require_throws_with_message<std::invalid_argument>(
            [&] {
                const cfd::AxisymmetricEulerSolver invalid{
                    built.mesh, field, gas, {4, {conditions.begin(), conditions.end()}}};
            },
            "Axis BC", "Inconsistent axis boundary accepted.");
    }
    require_throws_with_message<std::invalid_argument>(
        [&] { const cfd::AxisymmetricEulerSolver invalid{built.mesh, field, gas, {1, {Type::SlipWall}}}; }, "boundary",
        "Wrong Mesh BC cardinality accepted.");
    require_throws_with_message<std::invalid_argument>(
        [&] {
            const cfd::AxisymmetricEulerSolver invalid{built.mesh, cfd::ConservativeField{2}, gas,
                                                       cfd::verification::euler_tube_conditions()};
        },
        "cardinality", "Wrong initial cardinality accepted.");
    for (const double cfl :
         {0.0, -1.0, 1.1, std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()})
    {
        require_throws_with_message<std::invalid_argument>(
            [&] {
                const cfd::AxisymmetricEulerSolver invalid{
                    built.mesh, field, gas, cfd::verification::euler_tube_conditions(), {.cfl = cfl}};
            },
            "CFL", "Invalid CFL accepted.");
    }
    for (const auto &options :
         {cfd::AxisymmetricEulerOptions{.maximum_step_attempts = 0}, cfd::AxisymmetricEulerOptions{.maximum_steps = 0},
          cfd::AxisymmetricEulerOptions{.maximum_rejected_steps = 0}})
        require_throws_with_message<std::invalid_argument>(
            [&] {
                const cfd::AxisymmetricEulerSolver invalid{built.mesh, field, gas,
                                                           cfd::verification::euler_tube_conditions(), options};
            },
            "limits", "Invalid step/attempt count accepted.");
    for (const cfd::ConservativeState bad :
         {cfd::ConservativeState{}, cfd::ConservativeState{1.0, 2.0, 0.0, 1.0},
          cfd::ConservativeState{1.0, 0.0, 0.0, std::numeric_limits<double>::infinity()}})
        require_throws_with_message<std::runtime_error>(
            [&] {
                const cfd::AxisymmetricEulerSolver invalid{built.mesh, cfd::ConservativeField{1, bad}, gas,
                                                           cfd::verification::euler_tube_conditions()};
            },
            "Perfect gas", "Invalid initial gas state accepted.");
    cfd::AxisymmetricEulerSolver limited{
        built.mesh, field, gas, cfd::verification::euler_tube_conditions(), {.maximum_steps = 1}};
    limited.step(1.0);
    require_throws_with_message<std::runtime_error>([&] { limited.step(1.0); }, "maximum", "Step limit ignored.");
    require_throws_with_message<std::invalid_argument>([&] { limited.step(std::numeric_limits<double>::quiet_NaN()); },
                                                       "final time", "Non-finite target accepted.");
}

void test_candidate_backtracking_is_global_and_transactional()
{
    const auto built{cfd::build_mesh(cfd::verification::make_euler_tube(1, 1))};
    // Fast radial outflow next to the axis: the explicit geometric source and
    // energy update make the face-CFL candidate inadmissible, without clipping.
    const auto initial{gas.to_conservative({1.0, 0.0, 10.0, 0.001})};
    const cfd::ConservativeField field{1, initial};
    const cfd::EulerBoundaryConditions bc{4, {Type::Axis, Type::Transmissive, Type::Transmissive, Type::Transmissive}};
    cfd::AxisymmetricEulerSolver rejected{built.mesh, field, gas, bc, {.cfl = 1.0, .maximum_step_attempts = 1}};
    require_throws_with_message<std::runtime_error>(
        [&] { rejected.step(1.0); }, "cell=0, dt=", "Exhausted candidate attempts must identify cell and dt.");
    require(rejected.diagnostics().time == 0.0 && rejected.diagnostics().accepted_steps == 0 &&
                rejected.diagnostics().rejected_steps == 1,
            "Failed step changed time or counters incorrectly.");
    require_uniform(rejected.state(), initial);
    cfd::AxisymmetricEulerSolver capped{built.mesh, field, gas, bc, {.cfl = 1.0, .maximum_rejected_steps = 1}};
    for (int call = 0; call < 2; ++call)
    {
        require_throws_with_message<std::runtime_error>(
            [&] { capped.step(1.0); }, "maximum rejected-step",
            "The cumulative rejection budget must be enforced within step.");
        require(capped.diagnostics().rejected_steps == 1 && capped.diagnostics().accepted_steps == 0 &&
                    capped.diagnostics().time == 0,
                "No candidate past the rejection budget may be tested.");
        require_uniform(capped.state(), initial);
    }
    cfd::AxisymmetricEulerSolver retried{built.mesh, field, gas, bc, {.cfl = 1.0}};
    const auto first{retried.step(1.0)};
    const double sound{std::sqrt(1.4 * 0.001)};
    require(first.rejected_steps == 1 && first.accepted_steps == 1, "Expected one global step reduction.");
    require_near(first.time_step, 0.5 / (20.0 + 4.0 * sound), tolerance, "Retry must halve the global CFL step.");
    require(first.minimum_density > 0.0 && first.minimum_pressure > 0.0, "Accepted retry must be admissible.");
    require_balance(first);
    require_uniform(field, initial);
}

void test_state_buffers_alternate_without_copying()
{
    const auto built{cfd::build_mesh(cfd::verification::make_euler_tube(1, 1))};
    const cfd::ConservativeField field{1, gas.to_conservative({1.0, 0.0, 0.0, 1.0})};
    cfd::AxisymmetricEulerSolver solver{built.mesh, field, gas, cfd::verification::euler_tube_conditions()};
    const auto *first{solver.state().density().data()};
    solver.step(1.0);
    const auto *second{solver.state().density().data()};
    require(first != second, "An accepted step must switch buffers.");
    solver.step(1.0);
    require(solver.state().density().data() == first, "Second step must reuse the original buffer.");
    solver.step(1.0);
    require(solver.state().density().data() == second, "Third step must reuse candidate storage.");
}

void test_flux_errors_are_not_hidden_by_backtracking()
{
    const auto built{cfd::build_mesh(cfd::verification::make_euler_tube(1, 1))};
    // Finite admissible state, but (rhoE+p)*ux cannot be represented as double.
    const auto value{gas.to_conservative({1.0, 1.0e110, 0.0, 1.0e215})};
    const cfd::ConservativeField initial{1, value};
    cfd::AxisymmetricEulerSolver solver{built.mesh, initial, gas, cfd::verification::euler_tube_conditions()};
    require_throws_with_message<std::runtime_error>([&] { solver.step(1.0); }, "Euler flux",
                                                    "A flux failure must propagate without time-step retries.");
    require(solver.diagnostics().time == 0.0 && solver.diagnostics().accepted_steps == 0 &&
                solver.diagnostics().rejected_steps == 0,
            "Flux failure was treated as a candidate rejection.");
    require_uniform(solver.state(), value);
}

void test_characteristic_candidate_rejection()
{
    const auto built{cfd::build_mesh(cfd::verification::make_euler_tube(1, 1))};
    const cfd::CaloricallyPerfectGas model{2, 1};
    const auto initial_value{model.to_conservative({1, .5, 0, 2})};
    const cfd::ConservativeField initial{1, initial_value};
    const auto inlet{cfd::EulerBoundaryCondition::total_conditions_inlet(2, 25.0 / 16, {1, 0})};
    const cfd::EulerBoundaryConditions bc{4, {Type::Axis, Type::SlipWall, inlet, Type::SlipWall}};
    cfd::AxisymmetricEulerOptions options{.cfl = 1, .maximum_step_attempts = 3};
    cfd::AxisymmetricEulerSolver exhausted{built.mesh, initial, model, bc, options};
    const auto cfl{exhausted.evaluate_cfl()};
    const auto residual{exhausted.evaluate_steady_residual()};
    const auto before{exhausted.diagnostics()};
    require_throws_with_message<std::runtime_error>([&] { exhausted.step(1); }, "stagnation bound",
                                                    "An EOS-admissible incompatible trial was accepted.");
    const auto saved{exhausted.restart_state()};
    const auto &failed{saved.diagnostics};
    require_uniform(saved.conservative, initial_value);
    require(failed.rejected_steps == 3 && failed.accepted_steps == 0 && failed.time == before.time &&
                failed.time_step == before.time_step && failed.integrals == before.integrals &&
                failed.balance_error == before.balance_error &&
                failed.radial_pressure_source_rate == before.radial_pressure_source_rate &&
                failed.boundary_outflow_rate == before.boundary_outflow_rate,
            "Rejected trials must preserve accepted diagnostics except the rejection counter.");
    require(exhausted.evaluate_cfl().time_step == cfl.time_step &&
                exhausted.evaluate_steady_residual().absolute_residual == residual.absolute_residual,
            "Rejected trials changed accepted-state assembly or the cached CFL.");

    // Restart the last accepted state and clip to the independently known admissible fourth trial.
    const double p_wall{2 + (3 + std::sqrt(265.0)) / 16};
    const double dt{.125 / (2.5 + std::sqrt(2 * p_wall) + 4)};
    cfd::AxisymmetricEulerSolver restarted{built.mesh, saved, model, bc, options};
    const auto resumed{restarted.step(dt)};
    options.maximum_step_attempts = 4;
    cfd::AxisymmetricEulerSolver retry{built.mesh, initial, model, bc, options};
    const auto accepted{retry.step(1)};
    require(accepted.accepted_steps == 1 && accepted.rejected_steps == 3 && resumed.rejected_steps == 3,
            "Expected three rejections before the fourth trial.");
    require_near(accepted.time, dt, tolerance, "Wrong physical time after retry.");
    require_balance(accepted);
    require_balance(resumed);
    const double q{(2 * std::sqrt(13.0) - 7) / 6}, temperature{25.0 / 16 - q * q / 4};
    const double pressure{2 * std::pow(temperature / (25.0 / 16), 2)}, rho{pressure / temperature};
    require_uniform(retry.state(), {1 + dt * rho * q, .5 + dt * (rho * q * q + pressure - p_wall), 0,
                                    2.125 + dt * (2 * pressure + .5 * rho * q * q) * q});
    require_uniform(restarted.state(), retry.state().state(0));
    require(retry.evaluate_cfl().time_step != cfl.time_step &&
                retry.evaluate_steady_residual().absolute_residual != residual.absolute_residual,
            "Acceptance did not invalidate the old spatial and CFL caches.");

    const auto wrong{cfd::EulerBoundaryCondition::total_conditions_inlet(2, 2, {-1, 0})};
    cfd::AxisymmetricEulerSolver bad{
        built.mesh, initial, model, {4, {Type::Axis, Type::SlipWall, wrong, Type::SlipWall}}};
    require_throws_with_message<std::runtime_error>([&] { bad.step(1); }, "direction",
                                                    "Invalid inlet orientation must propagate.");
    require(bad.diagnostics().rejected_steps == 0 && bad.diagnostics().time == 0,
            "Configuration failure must not be counted as a rejection.");
}

void test_receding_slip_wall_has_positive_pressure()
{
    const auto built{cfd::build_mesh(cfd::verification::make_euler_tube(1, 1))};
    const double ux{0.8 * std::sqrt(1.4)};
    const cfd::ConservativeField initial{1, gas.to_conservative({1.0, ux, 0.0, 1.0})};
    // Left wall normal=(-1,0): un=-0.8*a. Other non-axis faces extrapolate.
    cfd::AxisymmetricEulerSolver solver{
        built.mesh, initial, gas, {4, {Type::Axis, Type::Transmissive, Type::SlipWall, Type::Transmissive}}};
    const auto result{solver.step(1.0e-6)};
    // Right momentum outflow=(rho*ux^2+p)*pi; left outflow=-p_wall*pi.
    const double wall_pressure{1.0 + ux * ux - result.boundary_outflow_rate.momentum_x / std::numbers::pi};
    require(wall_pressure > 0.0, "Receding admissible flow produced negative wall pressure.");
    // Isentropic expansion to un_wall=0 gives p_wall/p=(1-0.2*0.8)^7.
    require_near(wall_pressure, 0.29509034655744, tolerance, "Wall pressure must satisfy the normal Riemann problem.");
    require_balance(result);
}

} // namespace

int main()
{
    int failures{};
    failures +=
        cfd::test::run_test("Euler additional sources, conservation and retry", test_additional_sources_and_retry);
    failures += cfd::test::run_test("Euler zero additional sources preserve evolution", test_zero_additional_sources);
    failures +=
        cfd::test::run_test("Euler uniform rest and axial flow TRI/QUAD/mixed", test_uniform_rest_and_axial_flow);
    failures +=
        cfd::test::run_test("Euler source, axis, CFL and final time", test_pressure_source_cfl_axis_and_final_time);
    failures += cfd::test::run_test("Euler internal faces and closed-wall conservation",
                                    test_internal_face_conservation_and_closed_walls);
    failures += cfd::test::run_test("Euler current-state cached CFL diagnostic",
                                    test_cfl_diagnostic_uses_current_cached_assembly);
    failures += cfd::test::run_test("Euler input and BC validation", test_input_and_boundary_validation);
    failures += cfd::test::run_test("Euler oblique slip-wall impermeability", test_oblique_slip_walls_are_impermeable);
    failures += cfd::test::run_test("Euler candidate rejection and global retry",
                                    test_candidate_backtracking_is_global_and_transactional);
    failures +=
        cfd::test::run_test("Euler persistent alternating buffers", test_state_buffers_alternate_without_copying);
    failures += cfd::test::run_test("Euler unrecoverable flux error", test_flux_errors_are_not_hidden_by_backtracking);
    failures +=
        cfd::test::run_test("Euler characteristic candidate rejection", test_characteristic_candidate_rejection);
    failures += cfd::test::run_test("Euler receding slip-wall pressure", test_receding_slip_wall_has_positive_pressure);
    return cfd::test::finish_tests(failures, "axisymmetric Euler");
}
