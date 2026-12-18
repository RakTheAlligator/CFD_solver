#include "../support/TestUtils.hpp"
#include "cfd/compressible/solvers/AxisymmetricNavierStokesSolver.hpp"
#include "compressible/support/ViscousWallCases.hpp"

namespace
{
using namespace cfd;
using namespace cfd::verification;
using cfd::test::require;
using cfd::test::require_near;
using cfd::test::require_throws;
const std::array<ViscousWallPatch, 4> insulation{ViscousAxis{}, NoSlipWall{}, NoSlipWall{}, NoSlipWall{}};

ConservativeField uniform(const Mesh &mesh)
{
    ConservativeField field(mesh.cell_count());
    for (Index c = 0; c < field.size(); ++c)
        field.set_state(c, {1, 0, 0, 6});
    return field;
}

void same_field(const ConservativeField &a, const ConservativeField &b)
{
    for (Index c = 0; c < a.size(); ++c)
    {
        const auto x{a.state(c)}, y{b.state(c)};
        require(x.density == y.density && x.momentum_x == y.momentum_x && x.momentum_r == y.momentum_r &&
                    x.total_energy_density == y.total_energy_density,
                "Exact equality of the conservative fields.");
    }
}

void rest_and_off()
{
    const auto mesh{physical::make_mesh(5, {EulerTubeCells::Quad})};
    const auto initial{uniform(mesh)};
    for (const auto time : {EulerTimeIntegrator::ForwardEuler, EulerTimeIntegrator::SspRk2})
    {
        AxisymmetricEulerOptions options;
        options.time_integrator = time;
        AxisymmetricEulerSolver euler(mesh, initial, {1.5, 1}, wall::convective(true), options);
        AxisymmetricNavierStokesSolver off(mesh, initial, {1.5, 1}, wall::convective(true), {0, 0}, {insulation},
                                           options);
        const auto limit{off.evaluate_step_limit()};
        require(limit.combined == euler.evaluate_cfl().time_step && std::isinf(limit.diffusive) &&
                    off.transport_workspace_bytes() == 0,
                "Zero transport follows the Euler path.");
        for (Index n = 0; n < 4; ++n)
        {
            require(off.step(0.5) == euler.step(0.5), "Historical Euler diagnostics match exactly.");
            same_field(euler.state(), off.state());
        }
        for (const auto &patches : {insulation, wall::patches(wall::Profile::Rest, true)})
        {
            AxisymmetricNavierStokesSolver fluid(mesh, initial, {1.5, 1}, wall::convective(true), {.2, .5}, {patches},
                                                 options);
            const auto dt{fluid.evaluate_step_limit()};
            require(dt.combined < dt.convective && dt.combined < dt.diffusive, "Combined bound uses both scales.");
            const auto result{fluid.advance_to(.035)};
            require(result.accepted_steps > 2 && result.rejected_steps == 0, "Several accepted rest steps.");
            require_near(result.integrals.energy, 6 * std::numbers::pi, 3e-13, "Fixed closed equilibrium energy.");
            for (Index c = 0; c < mesh.cell_count(); ++c)
            {
                const auto u{fluid.state().state(c)};
                require_near(std::hypot(u.momentum_x, u.momentum_r), 0, 2e-14, "Uniform fluid stays at rest.");
            }
        }
    }
}

void stage_times()
{
    const auto mesh{physical::make_mesh(4, {EulerTubeCells::Quad})};
    const AxisymmetricGeometry geo(mesh);
    const auto initial{uniform(mesh)};
    std::array<double, 5> times{};
    Index calls{};
    const auto source = [&](double clock, std::span<EulerIntegralQuantities> out) {
        times.at(calls++) = clock;
        for (Index c = 0; c < out.size(); ++c)
            out[c].energy = 2 * clock * geo.cell_volumes()[c];
    };
    AxisymmetricEulerOptions options;
    options.time_integrator = EulerTimeIntegrator::SspRk2;
    AxisymmetricNavierStokesSolver solver(mesh, initial, {1.5, 1}, wall::convective(true), {.1, .2}, {insulation},
                                          options, source);
    constexpr double dt{1e-3};
    (void)solver.evaluate_step_limit();
    (void)solver.step(dt);
    (void)solver.step(2 * dt);
    require(calls == 5 && times == std::array{0.0, dt, dt, 2 * dt, 2 * dt}, "Stage times and final assembly reuse.");
    require(solver.transport_timings().viscous_assemblies == 5, "Diffusion recalculated for each evaluated state.");
    require_near(solver.diagnostics().integrals.energy, std::numbers::pi * (6 + 4 * dt * dt), 3e-14,
                 "Uniform time-dependent source with exact trapezoid integration.");
    require_near(solver.transport_diagnostics().last_step.additional_source.energy, 3 * dt * std::numbers::pi, 1e-14,
                 "Stage-weighted integrated source.");
    require_near(solver.diagnostics().balance_error.energy, 0, 2e-14, "Stage-weighted energy balance.");
}

void rejected_attempts()
{
    const auto mesh{physical::make_mesh(4, {EulerTubeCells::Quad})};
    const auto initial{uniform(mesh)};
    const AxisymmetricGeometry geo(mesh);
    AxisymmetricEulerOptions options;
    options.time_integrator = EulerTimeIntegrator::SspRk2;
    options.maximum_step_attempts = 1;
    constexpr double end{.001};
    const auto sink_rate = [&](double t, std::span<EulerIntegralQuantities> out) {
        if (t >= end)
            for (Index c = 0; c < out.size(); ++c)
                out[c].energy = -8000 * geo.cell_volumes()[c];
    };
    AxisymmetricNavierStokesSolver sink(mesh, initial, {1.5, 1}, wall::convective(true), {.01, .01}, {insulation},
                                        options, sink_rate);
    const auto start{sink.diagnostics()};
    require_throws<std::runtime_error>([&] { (void)sink.step(end); }, "Reject inadmissible isolated RK Euler substep.");
    same_field(sink.state(), initial);
    auto after{sink.diagnostics()};
    require(after.rejected_steps == 1, "Failed attempt counted.");
    after.rejected_steps = start.rejected_steps;
    require(after == start && sink.transport_diagnostics().last_step.additional_source.energy == 0,
            "Rejected RK substep preserves accepted state, time, source and balances.");
    require(sink.transport_diagnostics().rejected.at(static_cast<Index>(NavierStokesRejection::CellState)) == 1,
            "Candidate-state rejection reason.");

    const ConstantMolecularTransport active{3, 5};
    AxisymmetricNavierStokesSolver base(mesh, initial, {1.5, 1}, wall::convective(true), active, {insulation}, options);
    const double trial{.98 * base.evaluate_step_limit().combined};
    const auto forced = [&](double, std::span<EulerIntegralQuantities> out) {
        for (Index c = 0; c < out.size(); ++c)
        {
            const double mass{-.7 / trial * geo.cell_volumes()[c]};
            out[c] = {mass, 0, 0, 6 * mass};
        }
    };
    AxisymmetricNavierStokesSolver reject(mesh, initial, {1.5, 1}, wall::convective(true), active, {insulation},
                                          options, forced);
    require_throws<std::runtime_error>([&] { (void)reject.step(trial); },
                                       "Reject excessive second-stage diffusive step.");
    same_field(reject.state(), initial);
    require(reject.transport_diagnostics().rejected.at(static_cast<Index>(NavierStokesRejection::DiffusiveStep)) == 1,
            "Second-stage diffusion rejection recorded.");
    require(reject.diagnostics().time == 0 && reject.diagnostics().accepted_steps == 0, "No accepted time advance.");
    options.maximum_step_attempts = 4;
    AxisymmetricNavierStokesSolver retry(mesh, initial, {1.5, 1}, wall::convective(true), active, {insulation}, options,
                                         forced);
    const auto accepted{retry.step(trial)};
    require(accepted.rejected_steps > 0 && accepted.accepted_steps == 1 && accepted.time < trial,
            "Retry starts from the original field with a smaller global step.");
    require_near(accepted.integrals.mass, std::numbers::pi * (1 - accepted.time * .7 / trial), 2e-14,
                 "Only the accepted source contributes after a diffusivity rejection.");
}

void diffusion_scaling()
{
    for (const Index n : {4U, 8U})
    {
        const auto mesh{physical::make_mesh(n, {EulerTubeCells::Quad})};
        const auto initial{uniform(mesh)};
        AxisymmetricNavierStokesSolver a(mesh, initial, {1.5, 1}, wall::convective(true), {0, .4}, {insulation});
        AxisymmetricNavierStokesSolver b(mesh, initial, {1.5, 1}, wall::convective(true), {0, .8}, {insulation});
        require_near(a.evaluate_step_limit().diffusive / b.evaluate_step_limit().diffusive, 2, 1e-13,
                     "Fourier time scale varies inversely with k.");
        AxisymmetricNavierStokesSolver c(mesh, initial, {1.5, 1}, wall::convective(true), {.3, 0}, {insulation});
        AxisymmetricNavierStokesSolver d(mesh, initial, {1.5, 1}, wall::convective(true), {.6, 0}, {insulation});
        require_near(c.evaluate_step_limit().diffusive / d.evaluate_step_limit().diffusive, 2, 1e-13,
                     "Viscous time scale varies inversely with mu.");
    }
}
} // namespace

int main()
{
    int failures{};
    failures += cfd::test::run_test("uniform and exact zero transport", rest_and_off);
    failures += cfd::test::run_test("stage times, reuse and source ledger", stage_times);
    failures += cfd::test::run_test("transactional rejection and retry", rejected_attempts);
    failures += cfd::test::run_test("convective-diffusive scales", diffusion_scaling);
    return cfd::test::finish_tests(failures, "explicit axisymmetric Navier-Stokes");
}
