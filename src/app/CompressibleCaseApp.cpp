#include "app/CompressibleCaseApp.hpp"
#include "app/CompressibleRunOutput.hpp"
#include "app/NavierStokesCase.hpp"
#include "app/NavierStokesSteadyCase.hpp"
#include "app/SimpleRunOutput.hpp"
#include "cfd/configuration/CompressibleCase.hpp"
#include "cfd/io/EulerCheckpoint.hpp"
#include "cfd/mesh/Mesh.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "configuration/EulerCaseReport.hpp"
#include "io/EulerCheckpointFormat.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <memory>
#include <set>
#include <sstream>
#include <type_traits>
#include <utility>

namespace
{
namespace fs = std::filesystem;
using namespace cfd;
using namespace cfd::configuration;
using namespace cfd::app::case_output;
using cfd::app::CompressibleApplication;
using Clock = std::chrono::steady_clock;

struct AppPreparationTimings
{
    CaseReadTimings input;
    double mesh_seconds{};
};

struct CaseView
{
    std::reference_wrapper<const EulerCaseSettings> settings;
    std::reference_wrapper<const fs::path> directory;
    std::span<const Parameter> parameters;
    std::span<const InputDocument> inputs;
    bool laminar{};
};

CaseView view(const EulerCase &c)
{
    return {c.settings(), c.directory(), c.parameters(), c.inputs()};
}

CaseView view(const CompressibleCase &c)
{
    return {c.settings(), c.directory(), c.parameters(), c.inputs(),
            std::holds_alternative<LaminarNavierStokesModel>(c.physics())};
}

enum class Action : std::uint8_t
{
    Run,
    DryRun,
    Prepare,
    Catalogue
};

struct Arguments
{
    fs::path directory, archive, output;
    Action action{Action::Run};
    ParameterView view{ParameterView::All};
    bool json{};
};

constexpr std::string_view usage =
    "Usage: cfd_euler_case --case DIR [--dry-run | --print-config | --prepare] [--active | --modified]\n"
    "       cfd_euler_case --case DIR [--output ROOT]\n"
    "       cfd_euler_case --case DIR --dry-run|--prepare [--archive NEW_DIR] [--json]\n"
    "       cfd_euler_case --list-options [--json]\n";

Arguments arguments(const std::span<char *> args)
{
    Arguments result;
    std::set<std::string_view> seen;
    const auto select = [&](const Action action) {
        if (result.action != Action::Run)
            throw std::invalid_argument("Select one action.");
        result.action = action;
    };
    for (std::size_t i = 1; i < args.size(); ++i)
    {
        const std::string_view token{args[i]};
        if (!seen.insert(token).second)
            throw std::invalid_argument("Duplicate option: " + std::string{token});
        const auto path = [&]() -> fs::path {
            ++i;
            if (i == args.size() || std::string_view{args[i]}.empty() || std::string_view{args[i]}.starts_with("--"))
                throw std::invalid_argument("Missing path for " + std::string{token});
            return args[i];
        };
        if (token == "--case")
            result.directory = path();
        else if (token == "--output")
            result.output = path();
        else if (token == "--archive")
            result.archive = path();
        else if (token == "--dry-run" || token == "--print-config")
            select(Action::DryRun);
        else if (token == "--prepare")
            select(Action::Prepare);
        else if (token == "--list-options")
            select(Action::Catalogue);
        else if (token == "--json")
            result.json = true;
        else if (token == "--active" || token == "--modified")
        {
            if (result.view != ParameterView::All)
                throw std::invalid_argument("Select one parameter view.");
            result.view = token == "--active" ? ParameterView::Active : ParameterView::Modified;
        }
        else
            throw std::invalid_argument("Unknown option: " + std::string{token});
    }
    if ((result.action == Action::Catalogue) != result.directory.empty())
        throw std::invalid_argument("Select a case or the standalone catalogue.");
    if ((!result.output.empty() && result.action != Action::Run) ||
        (!result.archive.empty() && (result.action == Action::Run || result.action == Action::Catalogue)) ||
        (result.json && (result.action == Action::Run || result.view != ParameterView::All)) ||
        (result.view != ParameterView::All && result.action == Action::Catalogue))
        throw std::invalid_argument("Output and parameter view options are incompatible with this action.");
    return result;
}

PreparedMeshReport mesh_report(const Mesh &mesh, const EulerBoundaryConditions &boundaries)
{
    namespace format = cfd::detail::euler_checkpoint;
    std::ostringstream identity;
    identity.imbue(std::locale::classic());
    identity << "fnv1a64:" << std::hex << std::setfill('0') << std::setw(16)
             << format::checksum(format::mesh_text(mesh, boundaries));
    return {mesh.node_count(), mesh.cell_count(), mesh.face_count(), compute_mesh_statistics(mesh), identity.str()};
}

std::string case_name(const CaseView &c)
{
    return c.directory.get().filename().string();
}

void archive_configuration(const fs::path &directory, const CaseView &c, const PreparedMeshReport *report)
{
    const auto root{directory / "configuration"};
    fs::create_directory(root);
    for (const auto &document : c.inputs)
    {
        const auto path{root / "input" / document.relative_path};
        fs::create_directories(path.parent_path());
        write_text(path, [&](auto &out) { out << document.source; });
    }
    write_text(root / "resolvedConfig.json",
               [&](auto &out) { write_euler_config_json(out, c.parameters, case_name(c), report); });
    write_text(directory / "summary.txt", [&](auto &out) {
        write_case_summary(out, c.parameters, case_name(c), c.laminar, report, ParameterView::All);
    });
}

void write_fallback_metadata(std::ostream &out, const EulerHllcDiagnostics &fallback,
                             const std::optional<Index> evaluations)
{
    const auto &counts{fallback.count};
    if (auto successful{evaluations}; successful)
    {
        for (const auto count : counts)
        {
            if (count > *successful)
                throw std::logic_error("Accepted HLLC fallback count exceeds the number of evaluations.");
            *successful -= count;
        }
        out << ",\"hllcEvaluations\":" << *evaluations << ",\"hllcSuccessful\":" << *successful
            << ",\"hllcFallbacks\":" << *evaluations - *successful;
    }
    out << ",\"hllcFallbackWaveFan\":" << counts[0] << ",\"hllcFallbackStarPressure\":" << counts[1]
        << ",\"hllcFallbackStarState\":" << counts[2] << ",\"hllcFallbackRepresentation\":" << counts[3];
}

void metadata(const fs::path &run, const CaseView &c, const Outcome &result,
              const AxisymmetricEulerSteadySolver *steady = nullptr)
{
    write_text(run / "metadata.json", [&](auto &out) {
        out << "{\"status\":";
        write_json_string(out, result.status);
        out << ",\"accepted\":" << result.accepted << ",\"rejected\":" << result.rejected << ",\"physicalTime\":";
        if (result.time)
            out << *result.time;
        else
            out << "null";
        out << ",\"reason\":";
        write_json_string(out, result.reason);
        const auto *local = std::get_if<EulerLocalSteadyOptions>(&c.settings.get().solver);
        const bool sparse{std::holds_alternative<SteadyViscousCaseOptions>(c.settings.get().solver)};
        if (sparse)
            out << ",\"pseudoTimeMethod\":\"SteadyImplicitSparse\",\"pseudoTimeQualification\":\"Experimental\""
                   ",\"progressAxis\":\"AcceptedStationaryIteration\"";
        if (local && local->method == EulerLocalSteadyMethod::ScalarLUSGS)
        {
            out << ",\"pseudoTimeMethod\":";
            write_json_string(out, to_string(local->method));
            out << ",\"pseudoTimeQualification\":\"Experimental\"";
            if (steady != nullptr)
                if (const auto scalar_history = steady->scalar_lusgs_history())
                    out << ",\"spatialAssemblies\":" << scalar_history->assemblies
                        << ",\"failedDirections\":" << scalar_history->failed_directions;
        }
        const auto *transient{std::get_if<TransientCaseOptions>(&c.settings.get().solver)};
        if (transient && transient->solver.boundary_reconstruction.type == EulerBoundaryReconstruction::MeanVariance)
        {
            out << ",\"boundaryReconstruction\":{\"type\":\"MeanVariance\",\"formulation\":";
            write_json_string(out, euler_mean_variance_identity);
            out << ",\"qualification\":\"Experimental\",\"patches\":[";
            bool first{true};
            for (const auto &patch : transient->solver.boundary_reconstruction.patches)
            {
                if (!std::exchange(first, false))
                    out << ',';
                write_json_string(out, patch);
            }
            out << "]}";
        }
        const auto flux{local ? local->flux : (transient ? transient->solver.flux : EulerFluxOptions{})};
        const auto resolved_choice = [&](const std::string_view key) -> const std::string & {
            const auto parameters{c.parameters};
            const auto parameter{std::ranges::find(parameters, key, &Parameter::key)};
            if (parameter == parameters.end())
                throw std::logic_error("Missing resolved Euler option: " + std::string{key});
            return std::get<std::string>(parameter->value);
        };
        if (c.laminar)
        {
            out << ",\"physicalModel\":\"NavierStokesLaminar\",\"modelQualification\":\"Experimental\""
                   ",\"checkpointFormat\":";
            write_json_string(out, resolved_choice("checkpoint/format"));
            out << ",\"thermalEvaluation\":";
            write_json_string(out, resolved_choice("viscous/temperatureEvaluation"));
            out << ",\"initialization\":";
            write_json_string(out, resolved_choice("initialization/type"));
            const auto &start{c.settings.get().initialization};
            if (start.method != StartMethod::Uniform)
            {
                out << ",\"sourceCheckpoint\":";
                write_json_string(out, start.checkpoint.string());
            }
            if (start.method == StartMethod::InitializeFrom)
            {
                out << ",\"sourceModel\":";
                write_json_string(out, resolved_choice("initialization/sourceModel"));
            }
        }
        out << ",\"flux\":";
        write_json_string(out, resolved_choice("convection/flux"));
        out << ",\"fluxQualification\":";
        write_json_string(out, flux.method == EulerNumericalFlux::Rusanov ? "Reference" : "Experimental");
        if (flux.method == EulerNumericalFlux::Slau2 || flux.method == EulerNumericalFlux::AusmPlusUp)
        {
            out << ",\"fluxFallbackPolicy\":";
            write_json_string(out, resolved_choice("convection/fallback"));
            if (const auto &context{flux.ausm_plus_up})
                out << ",\"fluxReferenceMach\":" << context->reference_mach;
            if (steady != nullptr && steady->diagnostics().failure != EulerLocalSteadyFailure::None)
            {
                out << ",\"failureKind\":";
                write_json_string(out, to_string(steady->diagnostics().failure));
            }
        }
        if (flux.method == EulerNumericalFlux::Hllc)
        {
            out << ",\"hllcFallbackPolicy\":";
            write_json_string(out, resolved_choice("convection/fallback"));
            if (flux.fallback == EulerHllcFallback::Hlle)
                out << ",\"hllcFallbackQualification\":\"Experimental\"";
            if (steady != nullptr)
                if (const auto &hllc = steady->diagnostics().hllc)
                {
                    write_fallback_metadata(out, hllc->fallback, hllc->evaluations);
                    out << ",\"hllcModelRejections\":" << hllc->model_rejections
                        << ",\"spatialAssemblies\":" << hllc->assemblies;
                }
            if (result.transient_fallback)
            {
                out << ",\"hllcCounterScope\":\"AcceptedAdvancingStages\"";
                write_fallback_metadata(out, *result.transient_fallback, result.transient_hllc_evaluations);
            }
        }
        out << "}\n";
    });
}

int show(const Arguments &args, const CaseView &c, const PreparedMeshReport *report)
{
    if (args.json)
        write_euler_config_json(std::cout, c.parameters, case_name(c), report);
    else
        write_case_summary(std::cout, c.parameters, case_name(c), c.laminar, report, args.view);
    if (!args.archive.empty())
    {
        if (!fs::create_directory(args.archive))
            throw std::runtime_error("Configuration archive path must be a new directory.");
        archive_configuration(args.archive, c, report);
        Outcome outcome{report ? "PREPARED" : "VALIDATED"};
        if (report != nullptr && report->navier_stokes)
        {
            const auto &p{*report->navier_stokes};
            outcome = {"PREPARED", p.accepted, p.rejected, p.time};
        }
        metadata(args.archive, c, outcome);
    }
    return 0;
}

ConservativeField initial_field(const Initialization &initialization, const EulerCheckpointModel &model)
{
    if (initialization.method == StartMethod::InitializeFrom)
        return read_euler_initial_field(initialization.checkpoint, model);
    if (initialization.method != StartMethod::Uniform)
        throw std::logic_error("An exact restart requires its owning checkpoint state.");
    return ConservativeField{model.mesh.get().cell_count(), model.gas.to_conservative(initialization.uniform)};
}

void accumulate(EulerCheckpointHistory &history, const AxisymmetricEulerResult &d)
{
    const auto outward{components(d.boundary_outflow_rate)};
    const long double dt{d.time_step};
    for (Index k = 0; k < outward.size(); ++k)
    {
        history.integrated_boundary.at(k) += dt * outward.at(k);
        history.balance_scales.at(k) += std::abs(dt * outward.at(k));
    }
    history.integrated_source += dt * d.radial_pressure_source_rate;
    history.balance_scales[2] += std::abs(dt * d.radial_pressure_source_rate);
    for (const double error : components(d.balance_error))
        history.maximum_step_error = std::max(history.maximum_step_error, std::abs(error));
    history.cumulative_positivity.accumulate(d.positivity);
    history.cumulative_hllc_fallback.accumulate(d.hllc_fallback);
}

void write_balance(const fs::path &run, const EulerCheckpointHistory &history, const AxisymmetricEulerResult &d)
{
    auto out{csv(run, "balances.csv", "equation,initial,final,integratedBoundary,integratedGeometricSource,defect")};
    const auto initial{components(history.initial)}, final{components(d.integrals)};
    constexpr std::array<std::string_view, 4> names{"rho", "rhoUx", "rhoUr", "rhoE"};
    for (Index k = 0; k < initial.size(); ++k)
    {
        const auto source{k == 2 ? history.integrated_source : 0.L};
        const auto boundary{history.integrated_boundary.at(k)};
        const auto defect{static_cast<long double>(final.at(k)) - initial.at(k) + boundary - source};
        out << names.at(k) << ',' << initial.at(k) << ',' << final.at(k) << ',' << boundary << ',' << source << ','
            << defect << '\n';
    }
    out.close();
}

void write_timings(const fs::path &run, const AxisymmetricEulerTimings &timings,
                   const std::optional<double> smoothing_seconds, const std::optional<EulerScalarLuSgsTimings> &scalar)
{
    const auto folder{run / "performance"};
    fs::create_directory(folder);
    write_text(folder / "timings.csv", [&](auto &out) {
        out << "assembly_seconds,boundary_flux_seconds,time_update_seconds,reconstruction_seconds,limiting_seconds,"
               "positivity_seconds";
        if (smoothing_seconds)
            out << ",residual_smoothing_seconds";
        if (scalar)
            out << ",lusgs_preparation_seconds,lusgs_factorization_seconds,lusgs_forward_seconds,lusgs_backward_"
                   "seconds";
        out << '\n'
            << timings.assembly_seconds << ',' << timings.boundary_flux_seconds << ',' << timings.time_update_seconds
            << ',' << timings.reconstruction_seconds << ',' << timings.limiting_seconds << ','
            << timings.positivity_seconds;
        if (smoothing_seconds)
            out << ',' << *smoothing_seconds;
        if (scalar)
            out << ',' << scalar->preparation_seconds << ',' << scalar->factorization_seconds << ','
                << scalar->forward_seconds << ',' << scalar->backward_seconds;
        out << '\n';
    });
}

std::string time_context(const double final_time)
{
    std::ostringstream context;
    context.imbue(std::locale::classic());
    context << "Euler file case; physical target " << std::setprecision(std::numeric_limits<double>::max_digits10)
            << final_time;
    return context.str();
}

Outcome transient_run(const fs::path &run, AxisymmetricEulerSolver &solver,
                      const EulerTransientCheckpointConfiguration &config, EulerCheckpointHistory &history,
                      const TransientCaseOptions &options, const OutputOptions &output)
{
    const auto &mesh{config.model.mesh.get()};
    const auto save = [&](const std::string &name) {
        write_euler_checkpoint(checkpoint(run, name), config, {solver.restart_state(), {}, history});
    };
    auto log{csv(run, "residuals.csv",
                 "step,time,dt,rejected,rho_min,p_min,L1_integrated_rho,L1_integrated_rhoUx,L1_integrated_rhoUr,L1_"
                 "integrated_rhoE")};
    const auto sample = [&] {
        const auto residual{solver.evaluate_steady_residual()};
        const auto &d{solver.diagnostics()};
        log << d.accepted_steps << ',' << d.time << ',' << d.time_step << ',' << d.rejected_steps << ','
            << d.minimum_density << ',' << d.minimum_pressure;
        for (const auto value : residual.absolute_residual)
            log << ',' << value;
        log << '\n';
    };
    const auto start{solver.diagnostics().accepted_steps};
    std::string failure;
    try
    {
        sample();
        while (solver.diagnostics().time < options.final_time &&
               solver.diagnostics().accepted_steps < options.solver.maximum_steps &&
               (output.stop_after == 0 || solver.diagnostics().accepted_steps - start < output.stop_after))
        {
            const auto &d{solver.step(options.final_time)};
            accumulate(history, d);
            if (scheduled(d.accepted_steps, options.monitor_every) || d.time == options.final_time)
                sample();
            if (output.write_fields && scheduled(d.accepted_steps, output.field_every))
                fields(run, mesh, solver.state(), std::to_string(d.accepted_steps));
            if (scheduled(d.accepted_steps, output.checkpoint_every))
                save(std::to_string(d.accepted_steps));
        }
    }
    catch (const std::runtime_error &error)
    {
        failure = error.what();
    }
    log.close();
    const auto &d{solver.diagnostics()};
    write_balance(run, history, d);
    if (output.write_fields)
        fields(run, mesh, solver.state(), "final");
    if (output.final_checkpoint)
        save("final");
    const std::string_view status{!failure.empty()                                   ? "FAILED"
                                  : d.time == options.final_time                     ? "COMPLETED"
                                  : d.accepted_steps == options.solver.maximum_steps ? "STEP_LIMIT"
                                                                                     : "PAUSED"};
    Outcome outcome{status, d.accepted_steps, d.rejected_steps, d.time, std::move(failure)};
    if (options.solver.flux.method == EulerNumericalFlux::Hllc)
    {
        const Index points{solver.interior_flux_point_count()};
        const Index stages{options.solver.time_integrator == EulerTimeIntegrator::SspRk2 ? 2U : 1U};
        if (d.accepted_steps <= std::numeric_limits<Index>::max() / stages / std::max(Index{1}, points))
            outcome.transient_hllc_evaluations = d.accepted_steps * stages * points;
        outcome.transient_fallback = history.cumulative_hllc_fallback;
    }
    return outcome;
}

Outcome steady_run(const fs::path &run, AxisymmetricEulerSteadySolver &solver,
                   const EulerLocalCheckpointConfiguration &config, const OutputOptions &output,
                   const bool previous_observation)
{
    const auto &mesh{config.model.mesh.get()};
    const auto save = [&](const std::string &name) {
        write_euler_checkpoint(checkpoint(run, name), config, solver.restart_state());
    };
    auto log{csv(run, "residuals.csv",
                 "iteration,rejected,rho_min,p_min,L1_normalized_rho,L1_normalized_rhoUx,L1_normalized_rhoUr,L1_"
                 "normalized_rhoE,max_normalized_rho,max_normalized_rhoUx,max_normalized_rhoUr,max_normalized_rhoE")};
    const auto sample = [&](const EulerLocalSteadyResult &d) {
        log << d.observation_iteration << ',' << d.rejected_attempts << ',' << d.minimum_density << ','
            << d.minimum_pressure;
        for (const auto value : d.normalized_residual)
            log << ',' << value;
        for (const auto value : d.maximum_cell_residual)
            log << ',' << value;
        log << '\n';
    };
    const auto start{solver.diagnostics().iteration};
    if (!previous_observation && solver.diagnostics().status == EulerLocalSteadyStatus::Running)
        sample(solver.observe());
    auto observation{solver.diagnostics().observation_iteration};
    while (solver.diagnostics().status == EulerLocalSteadyStatus::Running &&
           (output.stop_after == 0 || solver.diagnostics().iteration - start < output.stop_after))
    {
        const auto previous{solver.diagnostics().iteration};
        const auto &d{solver.iterate()};
        if (observation != d.observation_iteration)
        {
            sample(d);
            observation = d.observation_iteration;
        }
        if (d.iteration > previous)
        {
            if (output.write_fields && scheduled(d.iteration, output.field_every))
                fields(run, mesh, solver.state(), std::to_string(d.iteration));
            if (scheduled(d.iteration, output.checkpoint_every))
                save(std::to_string(d.iteration));
        }
    }
    log.close();
    const auto &d{solver.diagnostics()};
    auto balances{csv(run, "balances.csv", "observationIteration,rho,rhoUx,rhoUr,rhoE")};
    balances << d.observation_iteration;
    for (const auto q : d.stationary_balance)
        balances << ',' << q;
    balances << '\n';
    balances.close();
    if (output.write_fields)
        fields(run, mesh, solver.state(), "final");
    if (output.final_checkpoint)
        save("final");
    return {d.status == EulerLocalSteadyStatus::Running ? "PAUSED" : to_string(d.status),
            d.iteration,
            d.rejected_attempts,
            {},
            solver.failure_message()};
}

template <class Solver, class Execute>
int execute_case(const Arguments &args, const CaseView &c, const PreparedMeshReport &report, Solver &solver,
                 const bool timings, Execute execute, const AppPreparationTimings *const preparation = nullptr)
{
    const auto root{args.output.empty() ? c.directory.get() / (c.laminar ? "results/navier-stokes" : "results/euler")
                                        : fs::absolute(args.output)};
    const auto run{app::create_simple_run_directory(root)};
    write_case_summary(std::cout, c.parameters, case_name(c), c.laminar, &report, ParameterView::Active);
    std::cout << "Run directory     " << run.string() << '\n';
    Outcome running{"RUNNING"};
    if (report.navier_stokes)
    {
        const auto &p{*report.navier_stokes};
        running = {"RUNNING", p.accepted, p.rejected, p.time};
    }
    metadata(run, c, running);
    Outcome outcome;
    const auto steady = [&]() -> const AxisymmetricEulerSteadySolver * {
        if constexpr (std::is_same_v<Solver, AxisymmetricEulerSteadySolver>)
            return &solver;
        else
            return nullptr;
    }();
    try
    {
        const auto archive_start{preparation ? Clock::now() : Clock::time_point{}};
        archive_configuration(run, c, &report);
        if (preparation)
        {
            const auto archive_seconds{std::chrono::duration<double>(Clock::now() - archive_start).count()};
            auto profile{csv(run, "application-timings.csv", "stage,seconds")};
            profile << "read_and_parse_dictionaries," << preparation->input.dictionary_seconds
                    << "\nresolve_and_validate," << preparation->input.resolution_seconds << "\nmesh_and_binding,"
                    << preparation->mesh_seconds << "\narchive_configuration," << archive_seconds << '\n';
        }
        outcome = execute(run);
        if constexpr (std::is_same_v<Solver, AxisymmetricEulerSolver> ||
                      std::is_same_v<Solver, AxisymmetricEulerSteadySolver>)
        {
            if (timings)
            {
                std::optional<double> smoothing;
                std::optional<EulerScalarLuSgsTimings> scalar;
                if constexpr (std::is_same_v<Solver, AxisymmetricEulerSteadySolver>)
                {
                    smoothing = solver.residual_smoothing_seconds();
                    scalar = solver.scalar_lusgs_timings();
                }
                write_timings(run, solver.timings(), smoothing, scalar);
            }
        }
        if (outcome.status == "CONVERGED")
        {
            // Commit the status before publishing this converged result.
            metadata(run, c, outcome, steady);
            app::publish_simple_run(root, run);
        }
        else
            metadata(run, c, outcome, steady);
    }
    catch (const std::exception &error)
    {
        const auto &last{solver.diagnostics()};
        if constexpr (std::is_same_v<Solver, AxisymmetricEulerSteadySolver>)
            outcome = {"FAILED", last.iteration, last.rejected_attempts, {}, error.what()};
        else if constexpr (std::is_same_v<Solver, AxisymmetricSteadyViscousSolver>)
            outcome = {"FAILED", last.iterations, last.rejected, {}, error.what()};
        else
            outcome = {"FAILED", last.accepted_steps, last.rejected_steps, last.time, error.what()};
        metadata(run, c, outcome, steady);
        throw;
    }
    std::cout << "Status            " << outcome.status << '\n';
    if (!outcome.reason.empty())
        std::cerr << outcome.reason << '\n';
    return outcome.status == "CONVERGED" || outcome.status == "COMPLETED" || outcome.status == "PAUSED" ? 0 : 2;
}

int prepare_transient(const Arguments &args, const CaseView &c, const PreparedMeshReport &report,
                      const EulerCheckpointModel &model, const TransientCaseOptions &options)
{
    const auto &s{c.settings.get()};
    const auto context{time_context(options.final_time)};
    const EulerTransientCheckpointConfiguration config{model, options.solver, {}, {}, context};
    EulerCheckpointHistory history;
    const auto make_solver = [&]() {
        if (s.initialization.method == StartMethod::Restart)
        {
            auto restored{read_euler_checkpoint(s.initialization.checkpoint, config)};
            if (!restored.history || restored.solver.diagnostics.time > options.final_time)
                throw std::invalid_argument(
                    "The continued transient run requires its original time target and balance history.");
            history = std::move(*restored.history);
            return AxisymmetricEulerSolver{model.mesh, restored.solver, model.gas, model.boundaries, options.solver};
        }
        AxisymmetricEulerSolver solver{model.mesh, initial_field(s.initialization, model), model.gas, model.boundaries,
                                       options.solver};
        history.initial = solver.diagnostics().integrals;
        return solver;
    };
    auto solver{make_solver()};
    if (args.action == Action::Prepare)
    {
        (void)solver.evaluate_steady_residual();
        return show(args, c, &report);
    }
    return execute_case(args, c, report, solver, options.solver.collect_timings, [&](const fs::path &run) {
        return transient_run(run, solver, config, history, options, s.output);
    });
}

int prepare_steady(const Arguments &args, const CaseView &c, const PreparedMeshReport &report,
                   const EulerCheckpointModel &model, const EulerLocalSteadyOptions &options)
{
    const auto &s{c.settings.get()};
    const EulerLocalCheckpointConfiguration config{model, options, {}, {}, "Euler file case; steady"};
    bool previous_observation{};
    const auto make_solver = [&] {
        if (s.initialization.method == StartMethod::Restart)
        {
            const auto restored{read_euler_checkpoint(s.initialization.checkpoint, config)};
            previous_observation = restored.monitor.observed;
            return std::make_unique<AxisymmetricEulerSteadySolver>(model.mesh, restored, model.gas, model.boundaries,
                                                                   options);
        }
        return std::make_unique<AxisymmetricEulerSteadySolver>(model.mesh, initial_field(s.initialization, model),
                                                               model.gas, model.boundaries, options);
    };
    const auto solver{make_solver()};
    if (args.action == Action::Prepare)
    {
        if (solver->observe().status == EulerLocalSteadyStatus::NumericalFailure)
            throw std::runtime_error(solver->failure_message());
        return show(args, c, &report);
    }
    return execute_case(args, c, report, *solver, options.collect_timings, [&](const fs::path &run) {
        return steady_run(run, *solver, config, s.output, previous_observation);
    });
}

int run_case(const Arguments &args, const CaseView &c, const CompressibleCase *common = nullptr,
             const CaseReadTimings &input = {})
{
    if (args.action == Action::DryRun)
        return show(args, c, nullptr);
    const auto mesh_start{c.laminar ? Clock::now() : Clock::time_point{}};
    const auto &s{c.settings.get()};
    const auto built{s.annulus ? build_annular_case_mesh(*s.annulus) : build_euler_case_mesh(s.mesh, s.uniform_tensor)};
    const auto boundaries{resolve_euler_boundaries(built.mesh, s.boundaries)};
    auto report{mesh_report(built.mesh, boundaries)};
    const EulerCheckpointModel model{built.mesh, s.gas, boundaries};
    if (common)
        if (const auto *physics{std::get_if<LaminarNavierStokesModel>(&common->physics())})
        {
            if (const auto *options{std::get_if<SteadyViscousCaseOptions>(&s.solver)})
            {
                const auto walls{common->resolve_viscous_patches(built.mesh)};
                const ConservativeField initial{built.mesh.cell_count(),
                                                s.gas.to_conservative(s.initialization.uniform)};
                AxisymmetricSteadyViscousSolver solver{built.mesh,         initial, s.gas, boundaries,
                                                       physics->transport, walls};
                if (args.action == Action::Prepare)
                    return show(args, c, &report);
                return execute_case(args, c, report, solver, false, [&](const fs::path &directory) {
                    return app::run_steady_navier_stokes_case(directory, solver, built.mesh, s.gas, *options, s.output);
                });
            }
            const AppPreparationTimings timing{input, std::chrono::duration<double>(Clock::now() - mesh_start).count()};
            auto prepared{app::prepare_navier_stokes_case(*common, *physics, model)};
            report.navier_stokes = prepared.prepared;
            if (args.action == Action::Prepare)
                return show(args, c, &report);
            const bool timings{std::get<TransientCaseOptions>(c.settings.get().solver).solver.collect_timings};
            return execute_case(
                args, c, report, prepared.continuation.solver, false,
                [&](const fs::path &directory) {
                    return app::run_navier_stokes_case(directory, prepared, c.settings.get());
                },
                timings ? &timing : nullptr);
        }
    return std::visit(
        [&](const auto &solver) -> int {
            if constexpr (std::is_same_v<std::remove_cvref_t<decltype(solver)>, TransientCaseOptions>)
                return prepare_transient(args, c, report, model, solver);
            else if constexpr (std::is_same_v<std::remove_cvref_t<decltype(solver)>, EulerLocalSteadyOptions>)
                return prepare_steady(args, c, report, model, solver);
            else
                throw std::logic_error("The experimental stationary solver requires a laminar case.");
        },
        c.settings.get().solver);
}

void print_catalogue(const CompressibleApplication application, const bool json)
{
    const auto euler{euler_case_catalogue()};
    if (application == CompressibleApplication::Euler)
    {
        if (json)
            write_euler_config_json(std::cout, euler, {}, nullptr, true);
        else
            print_euler_parameters(std::cout, euler, true);
        return;
    }
    const auto laminar{navier_stokes_case_catalogue()};
    if (json)
    {
        std::cout << "{\"schemaVersion\":1,\"kind\":\"compressibleCatalogue\",\"defaultModel\":\"Euler\","
                     "\"models\":{\"Euler\":";
        write_euler_config_json(std::cout, euler, {}, nullptr, true);
        std::cout << ",\"NavierStokesLaminar\":";
        write_euler_config_json(std::cout, laminar, {}, nullptr, true);
        std::cout << "}}\n";
    }
    else
    {
        std::cout << "Euler (default)\n";
        print_euler_parameters(std::cout, euler, true);
        std::cout << "\nNavierStokesLaminar (experimental)\n";
        print_euler_parameters(std::cout, laminar, true);
    }
}
} // namespace

int cfd::app::compressible_case_main(const std::span<char *> argv, const CompressibleApplication application)
{
    try
    {
        if (argv.size() == 2 && std::string_view{argv.back()} == "--help")
        {
            if (application == CompressibleApplication::Euler)
                std::cout << usage;
            else
            {
                std::string common_usage{usage};
                constexpr std::string_view historical{"cfd_euler_case"}, common{"cfd_compressible_case"};
                for (std::size_t offset{}; (offset = common_usage.find(historical, offset)) != std::string::npos;
                     offset += common.size())
                    common_usage.replace(offset, historical.size(), common);
                std::cout << common_usage;
            }
            return 0;
        }
        const auto args{arguments(argv)};
        if (args.action == Action::Catalogue)
        {
            print_catalogue(application, args.json);
            return 0;
        }
        if (application == CompressibleApplication::Euler)
        {
            const auto config{read_euler_case(args.directory)};
            return run_case(args, view(config));
        }
        CaseReadTimings timings;
        const auto config{read_compressible_case(args.directory, CompressibleCaseUse::Case, &timings)};
        return run_case(args, view(config), &config, timings);
    }
    catch (const std::exception &error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
