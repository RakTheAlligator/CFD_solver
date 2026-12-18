#include "cfd/configuration/CompressibleCase.hpp"
#include "cfd/io/NavierStokesCheckpoint.hpp"

#include <chrono>
#include <iostream>

namespace
{
using namespace cfd;
using namespace cfd::configuration;
using Clock = std::chrono::steady_clock;

void euler_witness(const std::filesystem::path &file, const EulerCase &c, const EulerCheckpointModel &model,
                   const bool hot_cold)
{
    const auto &s{c.settings()};
    ConservativeField field{model.mesh.get().cell_count(), model.gas.to_conservative(s.initialization.uniform)};
    if (hot_cold)
        for (Index cell = 0; cell < field.size(); ++cell)
        {
            const double temp{model.mesh.get().cell_centers()[cell].x < .5 ? 3343.5658 : 300};
            field.set_state(cell, model.gas.to_conservative({1000 / (temp * model.gas.gas_constant()), 0, 0, 1000}));
        }
    const auto &options{std::get<TransientCaseOptions>(s.solver)};
    AxisymmetricEulerSolver solver{model.mesh, field, model.gas, model.boundaries, options.solver};
    const EulerCheckpointHistory history{.initial = solver.diagnostics().integrals};
    if (hot_cold)
        write_euler_checkpoint(file, EulerTransientCheckpointConfiguration{model, options.solver},
                               EulerTransientCheckpoint{solver.restart_state(), {}, history});
    else
    {
        const EulerSteadyOptions steady;
        const EulerSteadyMonitor monitor{solver, steady};
        write_euler_checkpoint(file, {model.mesh, model.gas, model.boundaries, options.solver, steady, "Case import"},
                               EulerCheckpoint{solver.restart_state(), monitor.restart_state(), history});
    }
}

void direct(const std::filesystem::path &case_dir, const std::filesystem::path &file)
{
    const auto c{read_compressible_case(case_dir)};
    const auto &s{c.settings()};
    const auto &ns{std::get<LaminarNavierStokesModel>(c.physics())};
    const auto &options{std::get<TransientCaseOptions>(s.solver)};
    const auto start{Clock::now()};
    const auto mesh{build_euler_case_mesh(s.mesh, s.uniform_tensor).mesh};
    const auto bcs{resolve_euler_boundaries(mesh, s.boundaries)};
    const auto walls{c.resolve_viscous_patches(mesh)};
    const NavierStokesSetup setup{mesh, s.gas, bcs, ns.transport, {walls, ns.wall_normal_gradient}, options.solver};
    AxisymmetricNavierStokesSolver solver{
        setup, ConservativeField{mesh.cell_count(), s.gas.to_conservative(s.initialization.uniform)}};
    NavierStokesCheckpointHistory history{.initial = solver.diagnostics().integrals};
    (void)solver.evaluate_step_limit();
    const auto prepared{Clock::now()};
    while (solver.diagnostics().time < options.final_time)
    {
        solver.step(options.final_time);
        history.record_step(solver);
    }
    const auto stepped{Clock::now()};
    write_navier_stokes_checkpoint(file, solver, {options.final_time}, history);
    const auto saved{Clock::now()};
    const auto seconds = [](const Clock::duration t) { return std::chrono::duration<double>(t).count(); };
    std::cout << seconds(prepared - start) << ',' << seconds(stepped - prepared) << ',' << seconds(saved - stepped)
              << '\n';
}
} // namespace

int main(int argc, char **argv)
try
{
    if (argc != 4)
        return 2;
    const std::span args{argv, static_cast<std::size_t>(argc)};
    const std::string_view mode{args[1]};
    if (mode == "direct")
        direct(args[2], args[3]);
    else if (mode == "legacy" || mode == "hot-cold")
    {
        const auto c{read_euler_case(args[2])};
        const auto &s{c.settings()};
        const auto mesh{build_euler_case_mesh(s.mesh, s.uniform_tensor).mesh};
        const auto boundaries{resolve_euler_boundaries(mesh, s.boundaries)};
        euler_witness(args[3], c, {mesh, s.gas, boundaries}, mode == "hot-cold");
    }
    else
        return 2;
    return 0;
}
catch (const std::exception &error)
{
    std::cerr << error.what() << '\n';
    return 1;
}
