#include "app/NavierStokesSteadyCase.hpp"

namespace cfd::app
{
namespace
{
using namespace case_output;

void final_diagnostics(const std::filesystem::path &directory, const Mesh &mesh,
                       AxisymmetricSteadyViscousSolver &solver, const SteadyViscousDiagnostics &accepted)
{
    auto residual{csv(directory, "final-residual.csv", "cell,iteration,rhoRate,rhoUxRate,rhoUrRate,rhoERate")};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        residual << cell << ',' << accepted.iterations;
        for (const auto value : solver.normalized_rate(cell))
            residual << ',' << value;
        residual << '\n';
    }
    auto balance{
        csv(directory, "balances.csv", "quantity,iteration,integratedRate,boundaryAndSourceRate,closureError")};
    constexpr std::array names{"mass", "axialMomentum", "radialMomentum", "energy"};
    for (Index k = 0; k < names.size(); ++k)
        balance << names.at(k) << ',' << accepted.iterations << ',' << accepted.integrated_rate.at(k) << ','
                << accepted.boundary_and_source_rate.at(k) << ','
                << accepted.integrated_rate.at(k) - accepted.boundary_and_source_rate.at(k) << '\n';
    const bool open{solver.has_open_boundaries()};
    std::vector<EulerIntegralQuantities> convection(open ? mesh.face_count() : 0);
    const auto faces{solver.accepted_face_fluxes(convection)};
    if (open)
    {
        auto ledger{csv(directory, "boundary-fluxes.csv",
                        "patch,cell,iteration,mass,momentumX,momentumR,energy,tx,tr,work,heat")};
        for (Index face = 0; face < mesh.face_count(); ++face)
        {
            const auto adjacent{mesh.face_adjacencies()[face]};
            if (!adjacent.is_boundary())
                continue;
            const auto &inviscid{convection.at(face)};
            const auto &viscous{faces[face]};
            ledger << mesh.boundary_groups()[mesh.face_boundary_ids()[face]].name << ',' << adjacent.owner << ','
                   << accepted.iterations << ',' << inviscid.mass << ',' << inviscid.momentum_x << ','
                   << inviscid.momentum_r << ',' << inviscid.energy << ',' << viscous.traction.x << ','
                   << viscous.traction.y << ',' << viscous.work << ',' << viscous.heat_out << '\n';
        }
    }
    std::vector<long double> by_patch(mesh.boundary_groups().size());
    for (Index face = 0; face < mesh.face_count(); ++face)
        if (mesh.face_adjacencies()[face].is_boundary())
            by_patch.at(mesh.face_boundary_ids()[face]) += faces[face].heat_out;
    auto heat{csv(directory, "wall-heat.csv", "patch,iteration,outwardHeatRate")};
    for (const auto &patch : mesh.boundary_groups())
        heat << patch.name << ',' << accepted.iterations << ',' << by_patch.at(patch.id) << '\n';
}
} // namespace

case_output::Outcome run_steady_navier_stokes_case(const std::filesystem::path &directory,
                                                   AxisymmetricSteadyViscousSolver &solver, const Mesh &mesh,
                                                   const CaloricallyPerfectGas &gas,
                                                   const configuration::SteadyViscousCaseOptions &options,
                                                   const configuration::OutputOptions &output)
{
    using namespace case_output;
    const auto cap{output.stop_after == 0 ? options.maximum_iterations
                                          : std::min(options.maximum_iterations, output.stop_after)};
    const bool closed{!solver.has_open_boundaries()};
    auto log{csv(directory, "residuals.csv",
                 closed ? "iteration,rejected,maxVolumeRate,balanceClosure,relativeMassDrift"
                        : "iteration,rejected,maxVolumeRate,balanceClosure,relativeMassChange")};
    const auto sample = [&](const SteadyViscousDiagnostics &d) {
        log << d.iterations << ',' << d.rejected << ',' << d.maximum_rate << ',' << d.closure_error << ','
            << d.relative_mass_drift << '\n';
    };
    auto d{solver.diagnostics()};
    sample(d);
    if (output.write_fields && output.field_every != 0)
        fields(directory, mesh, solver.state(), "initial", &gas);
    auto last_sample{d.iterations};
    std::string failure;
    while (d.iterations < cap && d.maximum_rate > options.tolerance)
    {
        try
        {
            solver.advance(options.tolerance, d.iterations + 1);
        }
        catch (const std::runtime_error &error)
        {
            failure = error.what();
            break;
        }
        d = solver.diagnostics();
        if (scheduled(d.iterations, options.monitor_every))
        {
            sample(d);
            last_sample = d.iterations;
        }
        if (output.write_fields && scheduled(d.iterations, output.field_every))
            fields(directory, mesh, solver.state(), std::to_string(d.iterations), &gas);
    }
    d = solver.diagnostics();
    if (closed && failure.empty() && !(d.relative_mass_drift < 2e-13L))
        failure = "The accepted stationary state exceeds the relative mass drift tolerance.";
    if (last_sample != d.iterations || !failure.empty())
        sample(d);
    final_diagnostics(directory, mesh, solver, d);
    if (output.write_fields)
        fields(directory, mesh, solver.state(), "final", &gas);
    if (!failure.empty())
        return {"FAILED", d.iterations, d.rejected, {}, std::move(failure)};
    if (d.maximum_rate <= options.tolerance)
        return {"CONVERGED", d.iterations, d.rejected};
    return {"ITERATION_LIMIT", d.iterations, d.rejected, {}, "Stationary iteration cap reached before convergence."};
}

} // namespace cfd::app
