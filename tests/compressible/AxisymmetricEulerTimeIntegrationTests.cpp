#include "../support/TestUtils.hpp"
#include "cfd/compressible/solvers/AxisymmetricEulerSolver.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "compressible/support/EulerTube.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

namespace
{

using namespace cfd;
using namespace cfd::verification;
using cfd::test::require;
using cfd::test::require_near;
using cfd::test::require_throws_with_message;
using BC = EulerBoundaryConditionType;
using Vector = std::array<double, 4>;
constexpr double gamma{1.4}, tolerance{2e-12};
constexpr auto rk2{EulerTimeIntegrator::SspRk2};
constexpr auto linear{EulerSpatialDiscretization::Linear};
const CaloricallyPerfectGas gas{gamma, 1};

Vector values(const ConservativeState &u)
{
    return {u.density, u.momentum_x, u.momentum_r, u.total_energy_density};
}

Vector values(const EulerIntegralQuantities &q)
{
    return {q.mass, q.momentum_x, q.momentum_r, q.energy};
}

void check_vector(const Vector &actual, const Vector &expected, const char *description)
{
    for (Index n = 0; n < actual.size(); ++n)
        require_near(actual[n], expected[n], tolerance, description);
}

void check_same_field(const ConservativeField &a, const ConservativeField &b)
{
    require(a.size() == b.size(), "Field cardinality mismatch");
    for (Index cell = 0; cell < a.size(); ++cell)
        require(values(a.state(cell)) == values(b.state(cell)), "Expected a bit-identical conservative state");
}

void check_retry(const AxisymmetricEulerSolver &retry, const AxisymmetricEulerSolver &control, const Index rejections)
{
    check_same_field(retry.state(), control.state());
    auto actual{retry.diagnostics()};
    require(actual.rejected_steps == rejections, "Unexpected number of time-step rejections");
    actual.rejected_steps = control.diagnostics().rejected_steps;
    require(actual == control.diagnostics(), "Rejected stage changed the accepted diagnostics");
}

void test_independent_stage_weights()
{
    auto raw{make_euler_tube(1, 1)};
    for (auto &point : raw.nodes)
        point.y += 1;
    const auto built{build_mesh(std::move(raw))};
    const EulerBoundaryConditions boundaries{4,
                                             {BC::Transmissive, BC::Transmissive, BC::Transmissive, BC::Transmissive}};
    const ConservativeState u{1, .2, .3, 3};
    const ConservativeField initial{1, u};
    constexpr double dt{1.0 / 32}, area_coefficient{2 * std::numbers::pi}, volume{3 * std::numbers::pi};
    constexpr EulerIntegralQuantities source{.21, -.13, .32, .47};
    const std::array sources{source};
    AxisymmetricEulerSolver solver{built.mesh, initial, gas, boundaries, {.cfl = .7, .time_integrator = rk2}, sources};

    // On this annular cell, the two axial fluxes cancel and the radial
    // difference of face areas is 2*pi. All traces are transmissive.
    const auto pressure = [](const Vector &q) {
        return (gamma - 1) * (q[3] - .5 * (q[1] * q[1] + q[2] * q[2]) / q[0]);
    };
    const auto outflow = [&](const Vector &q) {
        const auto p{pressure(q)}, ur{q[2] / q[0]};
        return Vector{area_coefficient * q[2], area_coefficient * q[1] * ur, area_coefficient * (q[2] * ur + p),
                      area_coefficient * (q[3] + p) * ur};
    };
    const auto residual = [&](const Vector &q) {
        auto rate{values(source)};
        const auto flux{outflow(q)};
        rate[2] += area_coefficient * pressure(q);
        for (Index n = 0; n < rate.size(); ++n)
            rate[n] -= flux[n];
        return rate;
    };
    const auto start{values(u)};
    const auto k0{residual(start)};
    auto stage{start};
    for (Index n = 0; n < stage.size(); ++n)
        stage[n] += dt * k0[n] / volume;
    const auto k1{residual(stage)};
    auto expected{start};
    auto mean_face_flux{outflow(start)};
    const auto second_face_flux{outflow(stage)};
    for (Index n = 0; n < stage.size(); ++n)
    {
        expected[n] += dt * (k0[n] + k1[n]) / (2 * volume);
        mean_face_flux[n] = .5 * (mean_face_flux[n] + second_face_flux[n]);
    }

    const auto accepted{solver.step(dt)};
    require(accepted.time == dt && accepted.time_step == dt && accepted.accepted_steps == 1 &&
                accepted.rejected_steps == 0,
            "An internal SSP-RK2 stage changed the physical step count");
    check_vector(values(solver.state().state(0)), expected, "Independent SSP-RK2 update");
    check_vector(values(accepted.boundary_outflow_rate), mean_face_flux, "Stage-weighted boundary outflow");
    check_vector(values(accepted.balance_error), {}, "Independent conservative balance");
    require_near(accepted.radial_pressure_source_rate, area_coefficient * .5 * (pressure(start) + pressure(stage)),
                 tolerance, "Stage-weighted pressure source");
    const auto instantaneous{solver.evaluate_steady_residual()};
    auto final_residual{residual(expected)};
    for (double &v : final_residual)
        v = std::abs(v);
    check_vector(instantaneous.absolute_residual, final_residual, "Instantaneous accepted-state residual");
    require(solver.diagnostics() == accepted, "Instantaneous diagnostic modified the last accepted step");
}

void test_uniform_source_and_restart_contracts()
{
    const auto built{build_mesh(make_euler_tube(4, 4))};
    const auto initial_value{gas.to_conservative({1, .4, 0, 1})};
    const ConservativeField field{built.mesh.cell_count(), initial_value};
    const std::vector<EulerIntegralQuantities> zeros(field.size());
    const auto bc{euler_tube_conditions()};
    for (const auto time : {EulerTimeIntegrator::ForwardEuler, rk2})
    {
        for (const auto space : {EulerSpatialDiscretization::Constant, linear})
        {
            const AxisymmetricEulerOptions options{.time_integrator = time, .spatial_mode = space};
            AxisymmetricEulerSolver plain{built.mesh, field, gas, bc, options};
            AxisymmetricEulerSolver forced{built.mesh, field, gas, bc, options, zeros};
            const auto update{plain.step(.01)};
            require(forced.step(.01) == update, "Explicit zero source changed the accepted step");
            check_same_field(plain.state(), forced.state());
            for (Index cell = 0; cell < field.size(); ++cell)
                check_vector(values(plain.state().state(cell)), values(initial_value), "Uniform state preservation");
            check_vector(values(update.balance_error), {}, "Uniform conservative balance");
            const auto snapshot{forced.restart_state()};
            require_throws_with_message<std::invalid_argument>(
                [&] { (void)AxisymmetricEulerSolver{built.mesh, snapshot, gas, bc, options}; }, "inconsistent",
                "Restart must require the original source cardinality, including explicit zero sources.");
            require(forced.diagnostics() == update, "A failed restoration cannot change accepted diagnostics.");
            check_same_field(forced.state(), plain.state());

            AxisymmetricEulerSolver resumed{built.mesh, snapshot, gas, bc, options, zeros};
            require(resumed.diagnostics() == update, "Restart must restore accepted time and diagnostics.");
            check_same_field(resumed.state(), forced.state());
            require(resumed.step(.02) == forced.step(.02), "Continuation must reproduce the next accepted step.");
            check_same_field(resumed.state(), forced.state());
        }
    }
}

void test_rejection_at_both_stages()
{
    const auto built{build_mesh(make_euler_tube(1, 1))};
    const ConservativeField initial{1, {1, 0, 0, 2.5}};
    const auto bc{euler_tube_conditions()};
    const std::array drain{EulerIntegralQuantities{-20 * std::numbers::pi, 0, 0, 0}};
    AxisymmetricEulerSolver first{
        built.mesh, initial, gas, bc, {.cfl = 1, .maximum_step_attempts = 1, .time_integrator = rk2}, drain};
    auto unadvanced{first.diagnostics()};
    require_throws_with_message<std::runtime_error>([&] { first.step(.0625); }, "SSP-RK2 first stage",
                                                    "Negative first-stage density was accepted.");
    unadvanced.rejected_steps = 1;
    require(first.diagnostics() == unadvanced, "First-stage rejection changed accepted diagnostics");
    check_same_field(first.state(), initial);

    // Homogeneous heating increases the sound speed between U^n and U^1.
    const std::array heating{EulerIntegralQuantities{0, 0, 0, 8 * std::numbers::pi}};
    const AxisymmetricEulerOptions once{.cfl = .5, .maximum_step_attempts = 1, .time_integrator = rk2};
    AxisymmetricEulerSolver second{built.mesh, initial, gas, bc, once, heating};
    constexpr double initial_dt{.015625};
    const auto before{second.step(initial_dt)};
    const ConservativeField before_field{second.state()};
    const auto cached{second.evaluate_cfl()};
    const auto old_wave{cached.cell_wave_sums.front()};
    const auto old_residual{second.evaluate_steady_residual()};
    const auto target{before.time + 1}; // The attempt is selected by CFL, not target rounding.
    require_throws_with_message<std::runtime_error>([&] { second.step(target); }, "second-stage CFL",
                                                    "The stage must use its own wave speeds.");
    auto afterward{second.diagnostics()};
    require(afterward.rejected_steps == before.rejected_steps + 1, "Second-stage rejection count");
    afterward.rejected_steps = before.rejected_steps;
    require(afterward == before, "Second-stage rejection changed a previously accepted step");
    check_same_field(second.state(), before_field);
    require(cached.cell_wave_sums.front() == old_wave &&
                second.evaluate_cfl().cell_wave_sums.data() == cached.cell_wave_sums.data() &&
                second.evaluate_cfl().time_step == cached.time_step &&
                second.evaluate_steady_residual().absolute_residual == old_residual.absolute_residual,
            "Rejected stages must not overwrite previously accepted spatial diagnostics");

    const AxisymmetricEulerOptions retry_options{.cfl = .5, .maximum_step_attempts = 3, .time_integrator = rk2};
    AxisymmetricEulerSolver retry{built.mesh, initial, gas, bc, retry_options, heating};
    AxisymmetricEulerSolver control{built.mesh, initial, gas, bc, retry_options, heating};
    const auto first_bound{control.evaluate_cfl().time_step};
    retry.step(target);
    control.step(first_bound / 2);
    require_near(retry.diagnostics().time_step, first_bound / 2, tolerance, "Retry must halve the step");
    check_retry(retry, control, 1);
}

void test_hlle_transaction_and_fallback_ledger()
{
    const auto built{build_mesh(make_euler_tube(4, 2))};
    const auto &mesh{built.mesh};
    const auto bc{euler_tube_conditions()};
    ConservativeField field{mesh.cell_count()};
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        const double u{mesh.cell_centers()[cell].x < .5 ? -2.5 : 2.5};
        field.set_state(cell, gas.to_conservative({1, u, 0, .4}));
    }
    const AxisymmetricEulerOptions fallback_options{.time_integrator = rk2,
                                                    .flux = {EulerNumericalFlux::Hllc, EulerHllcFallback::Hlle},
                                                    .collect_hllc_fallback_points = true};
    AxisymmetricEulerSolver rescued{mesh, field, gas, bc, fallback_options};
    const auto &accepted{rescued.step(1e-4)};
    require(accepted.accepted_steps == 1 && accepted.rejected_steps == 0 &&
                accepted.hllc_fallback.count == std::array<Index, 4>{0, 4, 0, 0},
            "Both RK stages count the two swept diaphragm faces once");
    for (const auto stage : {0U, 1U})
    {
        const auto points{rescued.hllc_fallback_points(stage)};
        require(points.size() == 2, "Fallback provenance tracks accepted RK stages individually");
        for (const auto &point : points)
            require(point.point == 0 && point.flux == EulerNumericalFlux::Hlle &&
                        point.reason == EulerHllcFailure::StarPressure &&
                        !mesh.face_adjacencies()[point.face].is_boundary() &&
                        std::abs(mesh.face_centers()[point.face].x - .5) < tolerance,
                    "Only the interior diaphragm uses HLLE for the rejected model pressure");
    }
    check_vector(values(accepted.balance_error), {}, "Shared fallback flux cancels in the conservative balance");
    const auto saved{rescued.restart_state()};
    AxisymmetricEulerSolver restored{mesh, saved, gas, bc, fallback_options};
    require(restored.restart_state().fallback_points == saved.fallback_points && restored.diagnostics() == accepted,
            "The exact restart retains the accepted HLLE fallback records");
    auto invalid{saved};
    invalid.fallback_points.front().flux = EulerNumericalFlux::Rusanov;
    require_throws_with_message<std::invalid_argument>(
        [&] { (void)AxisymmetricEulerSolver{mesh, invalid, gas, bc, fallback_options}; }, "invalid fallback point",
        "Restoration must not substitute a different rescue flux");

    const auto trial_mesh{build_mesh(make_euler_tube(3, 1))};
    const ConservativeField rest{3, gas.to_conservative({1e300, 0, 0, 1e300})};
    const std::array sources{EulerIntegralQuantities{}, EulerIntegralQuantities{0, 1e304, 0, 1e307},
                             EulerIntegralQuantities{}};
    const AxisymmetricEulerOptions hlle{
        .cfl = 1, .maximum_step_attempts = 1, .time_integrator = rk2, .flux = {EulerNumericalFlux::Hlle}};
    AxisymmetricEulerSolver solver{trial_mesh.mesh, rest, gas, bc, hlle, sources};
    auto before{solver.diagnostics()};
    const double cached_dt{solver.evaluate_cfl().time_step};
    require(cached_dt > .0625, "The trial is capped before the initial CFL limit");
    require_throws_with_message<std::runtime_error>([&] { (void)solver.step(.0625); }, "second-stage assembly",
                                                    "An unrepresentable trial flux must reject the entire step");
    ++before.rejected_steps;
    require(solver.diagnostics() == before && solver.evaluate_cfl().time_step == cached_dt,
            "HLLE trial failure preserves time, diagnostics and the accepted wave bound");
    check_same_field(solver.state(), rest);
    (void)solver.step(1e-6);
    require(solver.diagnostics().accepted_steps == 1 && solver.diagnostics().rejected_steps == 1,
            "The same admissible initial state can advance at a reduced step");
}

void test_stage_boundary_rejection()
{
    const auto built{build_mesh(make_euler_tube(1, 1))};
    const PrimitiveState inflow{1, 2, 0, 1};
    const ConservativeField initial{1, gas.to_conservative(inflow)};
    const EulerBoundaryConditions bc{
        4, {BC::Axis, BC::SlipWall, EulerBoundaryCondition::supersonic_inlet(inflow), BC::SupersonicOutlet}};
    constexpr double dt{.0625};
    // The full first-stage trial becomes subsonic at the outlet while
    // retaining positive density and pressure.
    const std::array decelerate{EulerIntegralQuantities{0, -16.8 * std::numbers::pi, 0, 0}};
    AxisymmetricEulerSolver once{
        built.mesh, initial, gas, bc, {.cfl = 1, .maximum_step_attempts = 1, .time_integrator = rk2}, decelerate};
    require_throws_with_message<std::runtime_error>([&] { once.step(dt); }, "SSP-RK2 second-stage assembly",
                                                    "Stage-specific characteristic outlet incompatibility.");
    check_same_field(once.state(), initial);
    require(once.diagnostics().accepted_steps == 0 && once.diagnostics().rejected_steps == 1,
            "An incompatible boundary stage must reject the entire step.");
}

void test_reconstructed_trial_and_initial_failure()
{
    const auto built{build_mesh(make_euler_tube(4, 4))};
    const auto &mesh{built.mesh};
    const ConservativeField initial{mesh.cell_count(), {1, 0, 0, 2.5}};
    constexpr double dt{.015625};
    const auto bc{euler_tube_conditions()};
    ConservativeField invalid{initial};
    const AxisymmetricGeometry geometry{mesh};
    std::vector<EulerIntegralQuantities> drain(initial.size());
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        if (mesh.cell_centers()[cell].x < .25)
        {
            invalid.density()[cell] = .05; // Admissible mean, inadmissible reconstruction.
            drain[cell].mass = -.95 * geometry.cell_volumes()[cell] / dt;
        }
    }
    const AxisymmetricEulerOptions options{.cfl = 1, .time_integrator = rk2, .spatial_mode = linear};
    AxisymmetricEulerSolver bad{mesh, invalid, gas, bc, options};
    require_throws_with_message<EulerStateAdmissibilityError>([&] { bad.step(dt); }, "pressure-source quadrature",
                                                              "Inadmissible starting reconstruction must propagate.");
    require(bad.diagnostics().rejected_steps == 0, "Reducing dt cannot repair the accepted reconstruction.");
    check_same_field(bad.state(), invalid);

    AxisymmetricEulerSolver retry{mesh, initial, gas, bc, options, drain};
    AxisymmetricEulerSolver control{mesh, initial, gas, bc, options, drain};
    retry.step(dt);
    control.step(dt / 2);
    check_retry(retry, control, 1);
    check_vector(values(retry.diagnostics().balance_error), {}, "Conservative reconstructed retry");
}

} // namespace

int main()
{
    using cfd::test::run_test;
    const int coefficients{
        run_test("Independent SSP-RK2 stages and flux/source weights", test_independent_stage_weights)};
    const int contracts{
        run_test("Uniform flow, zero sources and restart contracts", test_uniform_source_and_restart_contracts)};
    const int retry{run_test("SSP-RK2 transactional first- and second-stage rejection", test_rejection_at_both_stages)};
    const int boundary{run_test("SSP-RK2 characteristic stage rejection", test_stage_boundary_rejection)};
    const int reconstruction{
        run_test("Retry candidate reconstruction only", test_reconstructed_trial_and_initial_failure)};
    const int hlle{
        run_test("HLLE transaction and accepted fallback provenance", test_hlle_transaction_and_fallback_ledger)};
    return cfd::test::finish_tests(coefficients + contracts + retry + boundary + reconstruction + hlle,
                                   "Euler time integration");
}
