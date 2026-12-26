#include "app/NavierStokesCase.hpp"

#include <chrono>
#include <cmath>

namespace cfd::app
{
namespace fs = std::filesystem;
using namespace configuration;
using namespace case_output;

namespace
{
using Clock = std::chrono::steady_clock;

double elapsed(const Clock::time_point start)
{
    return std::chrono::duration<double>(Clock::now() - start).count();
}

NavierStokesContinuation initialize(const EulerCaseSettings &settings, const LaminarNavierStokesModel &physics,
                                    const NavierStokesSetup &setup, const NavierStokesStepTargets targets)
{
    const auto &initial{settings.initialization};
    switch (initial.method)
    {
    case StartMethod::Restart:
        return restart_navier_stokes(initial.checkpoint, setup, targets);
    case StartMethod::InitializeFrom: {
        if (!physics.field_import)
            throw std::logic_error("The resolved Navier-Stokes field import has no source model.");
        const auto &import{*physics.field_import};
        if (import.source == CheckpointSourceModel::Euler)
        {
            const auto source{resolve_euler_boundaries(setup.mesh.get(), import.euler_boundaries)};
            return initialize_navier_stokes_from_euler(initial.checkpoint, setup, source);
        }
        return initialize_navier_stokes(initial.checkpoint, setup);
    }
    case StartMethod::Uniform: {
        AxisymmetricNavierStokesSolver solver{
            setup, ConservativeField{setup.mesh.get().cell_count(), setup.gas.to_conservative(initial.uniform)}};
        const NavierStokesCheckpointHistory history{.initial = solver.diagnostics().integrals};
        return {std::move(solver), history};
    }
    }
    throw std::logic_error("Unknown Navier-Stokes initialization.");
}

struct Snapshot
{
    double time;
    std::string name;
};

void collection(const fs::path &directory, const std::span<const Snapshot> snapshots)
{
    write_text(directory / "solution.pvd", [&](auto &out) {
        out << "<?xml version=\"1.0\"?>\n<VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
               "  <Collection>\n";
        for (const auto &snap : snapshots)
            out << "    <DataSet timestep=\"" << snap.time << "\" group=\"\" part=\"0\" file=\"fields/" << snap.name
                << ".vtu\"/>\n";
        out << "  </Collection>\n</VTKFile>\n";
    });
}

void write_balance(const fs::path &run, const NavierStokesCheckpointHistory &history, const AxisymmetricEulerResult &d)
{
    auto out{csv(run, "balances.csv", "quantity,initial,final,integrated_outflow,integrated_source,closure_error")};
    const auto initial{components(history.initial)}, final{components(d.integrals)};
    constexpr std::array<std::string_view, 4> names{"mass", "axialMomentum", "radialMomentum", "energy"};
    const std::array source{0.L, 0.L, history.integrated_radial_source, 0.L};
    for (std::size_t k = 0; k < names.size(); ++k)
    {
        const long double first{initial.at(k)}, last{final.at(k)};
        const auto outflow{history.integrated_outflow.at(k)}, forcing{source.at(k)};
        out << names.at(k) << ',' << first << ',' << last << ',' << outflow << ',' << forcing << ','
            << last - first + outflow - forcing << '\n';
    }
}

void sample(std::ostream &out, AxisymmetricNavierStokesSolver &solver)
{
    const auto &d{solver.diagnostics()};
    const auto limit{solver.evaluate_step_limit()};
    const auto transport{solver.transport_diagnostics()};
    const auto &v{transport.last_step};
    out << d.accepted_steps << ',' << d.time << ',' << d.time_step << ',' << d.rejected_steps << ','
        << d.minimum_density << ',' << d.minimum_pressure << ',' << limit.combined << ',' << limit.convective << ',';
    if (std::isfinite(limit.diffusive))
        out << limit.diffusive;
    out << ',' << v.viscous_boundary.traction.x << ',' << v.viscous_boundary.traction.y << ','
        << v.viscous_boundary.work << ',' << v.viscous_boundary.heat_out << ',' << v.hoop_source;
    for (const auto count : transport.rejected)
        out << ',' << count;
    for (const auto norm : solver.evaluate_residual().absolute_residual)
        out << ',' << norm;
    out << '\n';
}
} // namespace

NavierStokesCaseRun prepare_navier_stokes_case(const CompressibleCase &configuration,
                                               const LaminarNavierStokesModel &physics,
                                               const EulerCheckpointModel &model)
{
    const auto start{Clock::now()};
    const auto &settings{configuration.settings()};
    const auto &options{std::get<TransientCaseOptions>(settings.solver)};
    const auto walls{configuration.resolve_viscous_patches(model.mesh.get())};
    const NavierStokesSetup setup{model.mesh,
                                  model.gas,
                                  model.boundaries,
                                  physics.transport,
                                  {walls, physics.wall_normal_gradient},
                                  options.solver,
                                  physics.temperature_contract};
    auto continuation{initialize(settings, physics, setup, {options.final_time})};
    const auto construction{elapsed(start)};
    const auto assembly_start{Clock::now()};
    const auto limit{continuation.solver.evaluate_step_limit()};
    const auto assembly{elapsed(assembly_start)};
    const auto &d{continuation.solver.diagnostics()};
    const NavierStokesPreparationReport prepared{d.time,
                                                 d.minimum_density,
                                                 d.minimum_pressure,
                                                 d.accepted_steps,
                                                 d.rejected_steps,
                                                 limit.combined,
                                                 limit.convective,
                                                 std::isfinite(limit.diffusive) ? std::optional{limit.diffusive}
                                                                                : std::nullopt};
    return {std::move(continuation), prepared, construction, assembly};
}

Outcome run_navier_stokes_case(const fs::path &directory, NavierStokesCaseRun &run, const EulerCaseSettings &settings)
{
    auto &[solver, history]{run.continuation};
    const auto &options{std::get<TransientCaseOptions>(settings.solver)};
    const auto &output{settings.output};
    const NavierStokesStepTargets targets{options.final_time};
    const auto start{solver.diagnostics().accepted_steps};
    const auto setup{solver.setup()};
    const auto &mesh{setup.mesh.get()};
    const bool profiling{options.solver.collect_timings};
    std::vector<Snapshot> snapshots;
    double step_seconds{}, checkpoint_seconds{}, export_seconds{};
    const auto save = [&](const std::string &name) {
        const auto begin{profiling ? Clock::now() : Clock::time_point{}};
        write_navier_stokes_checkpoint(checkpoint(directory, name), solver, targets, history);
        if (profiling)
            checkpoint_seconds += elapsed(begin);
    };
    const auto export_field = [&](const std::string &name) {
        const auto begin{profiling ? Clock::now() : Clock::time_point{}};
        fields(directory, mesh, solver.state(), name, &setup.gas);
        const auto time{solver.diagnostics().time};
        if (!snapshots.empty() && snapshots.back().time == time)
            snapshots.back().name = name;
        else
            snapshots.push_back({time, name});
        if (profiling)
            export_seconds += elapsed(begin);
    };
    auto log{csv(directory, "residuals.csv",
                 "step,time,dt,rejected,rho_min,p_min,dt_combined,dt_convective,dt_diffusive,"
                 "traction_x,traction_r,wall_work,heat_out,hoop_source,"
                 "cell_rejections,temperature_rejections,assembly_rejections,convective_rejections,"
                 "diffusive_rejections,combined_rejections,"
                 "L1_integrated_rho,L1_integrated_rhoUx,L1_integrated_rhoUr,L1_integrated_rhoE")};
    sample(log, solver);
    if (output.write_fields && output.field_every != 0)
        export_field("initial");

    const auto &d{solver.diagnostics()};
    std::string failure;
    auto last_sample{d.accepted_steps};
    auto before_rejection{d.rejected_steps};
    while (d.time < options.final_time && d.accepted_steps < options.solver.maximum_steps &&
           d.rejected_steps < options.solver.maximum_rejected_steps &&
           (output.stop_after == 0 || d.accepted_steps - start < output.stop_after))
    {
        before_rejection = d.rejected_steps;
        const auto begin{profiling ? Clock::now() : Clock::time_point{}};
        try
        {
            solver.step(targets.next_target(d.time));
        }
        catch (const std::runtime_error &error)
        {
            if (profiling)
                step_seconds += elapsed(begin);
            failure = error.what();
            break;
        }
        if (profiling)
            step_seconds += elapsed(begin);
        history.record_step(solver);
        if (scheduled(d.accepted_steps, options.monitor_every))
        {
            sample(log, solver);
            last_sample = d.accepted_steps;
        }
        if (output.write_fields && d.time < options.final_time && scheduled(d.accepted_steps, output.field_every))
            export_field(std::to_string(d.accepted_steps));
        if (scheduled(d.accepted_steps, output.checkpoint_every))
            save(std::to_string(d.accepted_steps));
    }
    if (last_sample != d.accepted_steps || (d.rejected_steps != before_rejection && !failure.empty()))
        sample(log, solver);
    log.close();
    write_balance(directory, history, d);
    if (output.write_fields)
    {
        export_field("final");
        const auto begin{profiling ? Clock::now() : Clock::time_point{}};
        collection(directory, snapshots);
        if (profiling)
            export_seconds += elapsed(begin);
    }
    if (output.final_checkpoint)
        save("final");
    if (profiling)
    {
        const auto transport{solver.transport_timings()};
        const auto &engine{solver.time_engine_timings()};
        auto timings{csv(directory, "timings.csv", "stage,seconds")};
        timings << "scenario_setup," << run.construction_seconds << "\ninitial_step_limit,"
                << run.initial_assembly_seconds << "\nstep_calls," << step_seconds << "\ncheckpoint,"
                << checkpoint_seconds << "\nexport," << export_seconds << "\nengine_assembly,"
                << engine.assembly_seconds << "\nviscous_assembly," << transport.viscous_seconds << '\n';
    }
    const std::string_view status{d.time == options.final_time                                ? "COMPLETED"
                                  : d.rejected_steps >= options.solver.maximum_rejected_steps ? "REJECTION_LIMIT"
                                  : !failure.empty()
                                      ? (d.rejected_steps > before_rejection ? "STEP_REJECTED" : "FAILED")
                                  : d.accepted_steps >= options.solver.maximum_steps ? "STEP_LIMIT"
                                                                                     : "PAUSED"};
    return {status, d.accepted_steps, d.rejected_steps, d.time, std::move(failure)};
}

} // namespace cfd::app
