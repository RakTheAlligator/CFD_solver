#include "../support/TestUtils.hpp"
#include "cfd/configuration/CompressibleCase.hpp"
#include "cfd/io/NavierStokesCheckpoint.hpp"
#include "compressible/support/EulerBoundaryWave.hpp"
#include "compressible/support/NavierStokesOpenCases.hpp"

#include <algorithm>
#include <bit>
#include <cstdlib>

namespace
{
using namespace cfd;
using namespace cfd::test;
using namespace cfd::verification;
namespace fs = std::filesystem;
using Time = EulerTimeIntegrator;
using BC = EulerBoundaryConditionType;
using Thermal = ViscousTemperatureContract;

class Directory
{
  public:
    Directory()
    {
        auto name{(fs::temp_directory_path() / "cfd-ns-checkpoint.XXXXXX").string()};
        if (mkdtemp(name.data()) == nullptr)
            throw std::runtime_error("Unable to create an isolated checkpoint test directory.");
        path = std::move(name);
    }

    ~Directory()
    {
        std::error_code error;
        fs::remove_all(path, error);
    }

    Directory(const Directory &) = delete;
    Directory &operator=(const Directory &) = delete;
    Directory(Directory &&) = delete;
    Directory &operator=(Directory &&) = delete;

    fs::path path;
};

std::array<std::uint64_t, 4> bits(const ConservativeState &u)
{
    return {std::bit_cast<std::uint64_t>(u.density), std::bit_cast<std::uint64_t>(u.momentum_x),
            std::bit_cast<std::uint64_t>(u.momentum_r), std::bit_cast<std::uint64_t>(u.total_energy_density)};
}

void same_field(const ConservativeField &a, const ConservativeField &b)
{
    require(a.size() == b.size(), "Field shape must match.");
    for (Index cell = 0; cell < a.size(); ++cell)
        require(bits(a.state(cell)) == bits(b.state(cell)), "Field and residual components must be bit-identical.");
}

ConservativeField sample(const Mesh &mesh, const CaloricallyPerfectGas &gas)
{
    ConservativeField field(mesh.cell_count());
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto p{mesh.cell_centers()[cell]};
        field.set_state(cell, gas.to_conservative({1 + .02 * p.x, .28 + .07 * p.y, .03 * p.y, 3.1 + .1 * p.x}));
    }
    return field;
}

void same_dynamics(AxisymmetricNavierStokesSolver &a, AxisymmetricNavierStokesSolver &b)
{
    same_field(a.state(), b.state());
    require(a.diagnostics() == b.diagnostics(), "Accepted diagnostics, counters and ledgers must match.");
    require(a.transport_diagnostics() == b.transport_diagnostics(),
            "Viscous stage rates and rejection counts must match.");
    const auto left{a.evaluate_step_limit()}, right{b.evaluate_step_limit()};
    require(left.combined == right.combined && left.convective == right.convective && left.diffusive == right.diffusive,
            "The assembled step estimate must be reproducible.");
    same_field(a.evaluate_integrated_rate(), b.evaluate_integrated_rate());
}

void advance(NavierStokesContinuation &run, const NavierStokesStepTargets targets)
{
    (void)run.solver.step(targets.next_target(run.solver.diagnostics().time));
    run.history.record_step(run.solver);
}

void check_ledger(const NavierStokesContinuation &run)
{
    const auto &start{run.history.initial};
    const auto &end{run.solver.diagnostics().integrals};
    const std::array initial{start.mass, start.momentum_x, start.momentum_r, start.energy};
    const std::array final{end.mass, end.momentum_x, end.momentum_r, end.energy};
    // Signed inventory, outflow and radial-source totals must close to roundoff on these small cases.
    const std::array source{0.L, 0.L, run.history.integrated_radial_source, 0.L};
    for (std::size_t component = 0; component < source.size(); ++component)
    {
        const long double old{initial.at(component)}, now{final.at(component)};
        const auto flux{run.history.integrated_outflow.at(component)}, volume_source{source.at(component)};
        const auto scale{std::abs(old) + std::abs(now) + std::abs(flux) + std::abs(volume_source)};
        require(std::abs(now - old + flux - volume_source) <= 5e-13L * scale,
                "The cumulative boundary and radial-source rates must close the inventory balance.");
    }
}

void round_trip(const NavierStokesSetup &setup, const ConservativeField &initial, const double end)
{
    const Directory dir;
    const auto checkpoint{dir.path / "pause.chk"};
    const auto expected{dir.path / "continuous.chk"}, actual{dir.path / "restored.chk"};
    const std::array stops{end * .31, end * .67};
    const NavierStokesStepTargets targets{end, stops};
    NavierStokesContinuation linear{AxisymmetricNavierStokesSolver{setup, ConservativeField{initial}}, {}};
    linear.history.initial = linear.solver.diagnostics().integrals;
    // Keep an independent resumed trajectory. Re-create it at several accepted boundaries.
    auto restart = [&](const NavierStokesContinuation &run) {
        write_navier_stokes_checkpoint(checkpoint, run.solver, targets, run.history,
                                       EulerCheckpointPublication::Replace);
        return restart_navier_stokes(checkpoint, setup, targets);
    };
    std::optional<NavierStokesContinuation> resumed{restart(linear)};
    same_dynamics(linear.solver, resumed->solver);
    bool interrupted_after_first{}, interrupted_after_stop{};
    while (linear.solver.diagnostics().time < end)
    {
        advance(linear, targets);
        advance(*resumed, targets);
        same_dynamics(linear.solver, resumed->solver);
        require(linear.history == resumed->history, "The cumulative balance history must be exact.");
        const auto &d{linear.solver.diagnostics()};
        if ((!interrupted_after_first && d.accepted_steps == 1) || (!interrupted_after_stop && d.time == stops.front()))
        {
            auto next{restart(*resumed)};
            same_dynamics(resumed->solver, next.solver);
            interrupted_after_first |= d.accepted_steps == 1;
            interrupted_after_stop |= d.time == stops.front();
            resumed.emplace(std::move(next));
        }
    }
    write_navier_stokes_checkpoint(actual, resumed->solver, targets, resumed->history);
    write_navier_stokes_checkpoint(expected, linear.solver, targets, linear.history);
    require(interrupted_after_first && interrupted_after_stop, "The matrix must include two noninitial interruptions.");
    require(read_text_file(expected) == read_text_file(actual), "The final checkpoint bytes must match.");
    check_ledger(*resumed);
    std::cout << "steps=" << linear.solver.diagnostics().accepted_steps
              << " rejections=" << linear.solver.diagnostics().rejected_steps
              << " checkpoint_bytes=" << fs::file_size(expected) << '\n';
}

void test_case_binding()
{
    using namespace cfd::configuration;
    const auto configuration{read_compressible_case(CFD_NS_CHECKPOINT_CASE)};
    const auto &settings{configuration.settings()};
    const auto &physics{std::get<LaminarNavierStokesModel>(configuration.physics())};
    const auto &time{std::get<TransientCaseOptions>(settings.solver)};
    const auto mesh{build_euler_case_mesh(settings.mesh, settings.uniform_tensor).mesh};
    const auto bcs{resolve_euler_boundaries(mesh, settings.boundaries)};
    const auto patches{configuration.resolve_viscous_patches(mesh)};
    const NavierStokesSetup setup{
        mesh, settings.gas, bcs, physics.transport, {patches, physics.wall_normal_gradient}, time.solver};
    round_trip(setup, sample(mesh, settings.gas), .0003);
}

void test_restart_matrix()
{
    const auto tube{physical::make_mesh(6, {})};
    const auto annulus{physical::make_mesh(6, {.inner_radius = .2})};
    const auto open{open_ns::mapped(6, EulerTubeCells::Mixed)};
    const std::array<ViscousWallPatch, 4> insulated{ViscousAxis{}, NoSlipWall{}, NoSlipWall{}, NoSlipWall{}};
    const std::array<ViscousWallPatch, 4> heated{NoSlipWall{}, NoSlipWall{IsothermalWall{3.2}}, NoSlipWall{},
                                                 NoSlipWall{}};
    const auto tube_bc{wall::convective(true)}, annulus_bc{wall::convective(false)},
        open_bc{open_ns::ends(.55, true, false)};
    const CaloricallyPerfectGas gas{1.5, 1};
    const AxisymmetricEulerOptions euler{.cfl = .35, .time_integrator = Time::ForwardEuler};
    const AxisymmetricEulerOptions rk{.cfl = .35, .time_integrator = Time::SspRk2};
    round_trip({tube, gas, tube_bc, {.025, 0}, {insulated}, euler}, sample(tube, gas), .2);
    round_trip({annulus, gas, annulus_bc, {0, .04}, {heated}, rk}, sample(annulus, gas), .2);
    round_trip({open, gas, open_bc, {.025, .04}, {open_ns::curved_duct, WallNormalGradient::ProjectedOwner}, rk},
               sample(open, gas), .2);
    round_trip({tube, gas, tube_bc, {0, 0}, {insulated}, rk}, sample(tube, gas), .2);
    round_trip({tube, gas, tube_bc, {.025, 0}, {insulated}, euler, Thermal::ConstantTransport}, sample(tube, gas), .2);
    round_trip({annulus, gas, annulus_bc, {0, .04}, {heated}, rk, Thermal::ConstantTransport}, sample(annulus, gas),
               .2);
    round_trip({open,
                gas,
                open_bc,
                {.025, .04},
                {open_ns::curved_duct, WallNormalGradient::ProjectedOwner},
                rk,
                Thermal::ConstantTransport},
               sample(open, gas), .2);
}

void test_recovered_retry()
{
    const Directory dir;
    const auto mesh{physical::make_mesh(4, {})};
    const auto bc{wall::convective(true)};
    const std::array<ViscousWallPatch, 4> walls{ViscousAxis{}, NoSlipWall{}, NoSlipWall{}, NoSlipWall{}};
    const AxisymmetricEulerOptions options{.cfl = 1, .time_integrator = Time::SspRk2};
    const NavierStokesSetup setup{mesh,   {1.5, 1}, bc, {1e-8, 1e-8}, {walls, WallNormalGradient::ProjectedOwner},
                                  options};
    const ConservativeField initial{mesh.cell_count(), setup.gas.to_conservative({1, .5, 0, .001})};
    NavierStokesContinuation continuous{AxisymmetricNavierStokesSolver{setup, ConservativeField{initial}}, {}};
    continuous.history.initial = continuous.solver.diagnostics().integrals;
    const NavierStokesStepTargets targets{.1};
    advance(continuous, targets);
    require(continuous.solver.diagnostics().rejected_steps > 0 &&
                continuous.solver.transport_diagnostics().rejected.at(
                    static_cast<Index>(NavierStokesRejection::Temperature)) > 0,
            "The cold start must recover from a rejected thermal reconstruction.");
    const auto path{dir.path / "retry.chk"};
    write_navier_stokes_checkpoint(path, continuous.solver, targets, continuous.history);
    auto resumed{restart_navier_stokes(path, setup, targets)};
    same_dynamics(continuous.solver, resumed.solver);
    advance(continuous, targets);
    advance(resumed, targets);
    same_dynamics(continuous.solver, resumed.solver);
    require(continuous.history == resumed.history, "The recovered rejection ledger must survive a restart.");
    write_navier_stokes_checkpoint(dir.path / "complete.chk", continuous.solver, targets, continuous.history);
    write_navier_stokes_checkpoint(dir.path / "resumed.chk", resumed.solver, targets, resumed.history);
    require(read_text_file(dir.path / "complete.chk") == read_text_file(dir.path / "resumed.chk"),
            "The continued rejection case must have byte-identical checkpoints.");
}

ConservativeField save_euler(const fs::path &path, const bool legacy, const NavierStokesSetup &source,
                             const ConservativeField &initial, const bool advance_source = false)
{
    AxisymmetricEulerSolver euler{source.mesh, initial, source.gas, source.convective.get(), source.options.get()};
    EulerCheckpointHistory history{.initial = euler.diagnostics().integrals};
    if (advance_source)
    {
        (void)euler.step(.001);
        const auto &d{euler.diagnostics()};
        const auto &flux{d.boundary_outflow_rate};
        history.integrated_boundary = {d.time_step * flux.mass, d.time_step * flux.momentum_x,
                                       d.time_step * flux.momentum_r, d.time_step * flux.energy};
        history.integrated_source = d.time_step * d.radial_pressure_source_rate;
        require(d.accepted_steps == 1 && d.time > 0, "The import fixture must contain an accepted Euler step.");
    }
    if (legacy)
    {
        const EulerSteadyOptions options;
        EulerSteadyMonitor monitor{euler, options};
        write_euler_checkpoint(path,
                               EulerCheckpointConfiguration{source.mesh, source.gas, source.convective,
                                                            source.options.get(), options, "NS import"},
                               EulerCheckpoint{euler.restart_state(), monitor.restart_state(), history});
    }
    else
        write_euler_checkpoint(
            path,
            EulerTransientCheckpointConfiguration{{source.mesh, source.gas, source.convective}, source.options.get()},
            EulerTransientCheckpoint{euler.restart_state(), {}, history});
    return euler.state();
}

void compare_initialization(NavierStokesContinuation actual, const NavierStokesSetup &destination,
                            const ConservativeField &initial)
{
    same_field(actual.solver.state(), initial);
    require(actual.solver.diagnostics().time == 0 && actual.solver.diagnostics().accepted_steps == 0 &&
                actual.solver.diagnostics().rejected_steps == 0 && actual.history.through_step == 0 &&
                actual.history.integrated_outflow == std::array<long double, 4>{} &&
                actual.history.integrated_radial_source == 0 &&
                actual.history.initial == actual.solver.diagnostics().integrals,
            "Initialization starts a new physical time and a fresh conservation ledger.");
    AxisymmetricNavierStokesSolver expected{destination, ConservativeField{initial}};
    same_dynamics(expected, actual.solver);
    (void)expected.step(.0004);
    (void)actual.solver.step(.0004);
    same_dynamics(expected, actual.solver);
}

void test_initialize()
{
    const Directory dir;
    const auto mesh{physical::make_mesh(6, {})};
    const auto bc{wall::convective(true)};
    const auto original_bc{open_ns::ends(.55, false, false)};
    const CaloricallyPerfectGas gas{1.5, 1};
    const AxisymmetricEulerOptions forward, rk{.time_integrator = Time::SspRk2};
    const std::array<ViscousWallPatch, 4> patches{ViscousAxis{}, NoSlipWall{IsothermalWall{3.2}}, NoSlipWall{},
                                                  NoSlipWall{}};
    const auto initial{sample(mesh, gas)};
    const NavierStokesSetup source{mesh, gas, original_bc, {0, 0}, {patches}, forward};
    const NavierStokesSetup fe{mesh, gas, bc, {.01, .024}, {patches}, forward};
    const NavierStokesSetup ssp{mesh, gas, bc, {.01, .024}, {patches}, rk, Thermal::ConstantTransport};
    for (const bool legacy : {true, false})
    {
        const auto file{dir.path / (legacy ? "legacy.chk" : "transient.chk")};
        const auto accepted{save_euler(file, legacy, source, initial, true)};
        compare_initialization(initialize_navier_stokes_from_euler(file, ssp, original_bc), ssp, accepted);
        require_throws_with_message<std::runtime_error>(
            [&] { (void)initialize_navier_stokes_from_euler(file, ssp, bc); }, "identity",
            "The Euler source convective conditions must be authenticated even when the new wall differs.");
        auto wrong_gas{ssp};
        wrong_gas.gas = {1.4, 1};
        require_throws_with_message<std::runtime_error>(
            [&] { (void)initialize_navier_stokes_from_euler(file, wrong_gas, original_bc); }, "identity",
            "Euler field import must reject a different equation of state.");
        require_throws_with_message<std::runtime_error>([&] { (void)restart_navier_stokes(file, ssp, {.1}); },
                                                        "invalid magic",
                                                        "An Euler checkpoint cannot be used as an NS exact restart.");
    }
    for (const bool to_rk : {true, false})
    {
        const auto old{to_rk ? fe : ssp};
        auto destination{to_rk ? ssp : fe};
        const AxisymmetricEulerOptions updated{.cfl = .21,
                                               .time_integrator = destination.options.get().time_integrator};
        destination.options = updated;
        NavierStokesContinuation accepted{AxisymmetricNavierStokesSolver{old, ConservativeField{initial}}, {}};
        accepted.history.initial = accepted.solver.diagnostics().integrals;
        advance(accepted, {.01});
        const auto file{dir.path / (to_rk ? "fe.chk" : "rk.chk")};
        write_navier_stokes_checkpoint(file, accepted.solver, {.01}, accepted.history);
        compare_initialization(initialize_navier_stokes(file, destination), destination, accepted.solver.state());
    }
}

void test_preparation_failure()
{
    const Directory dir;
    const auto mesh{build_mesh(make_euler_tube(12, 4)).mesh};
    const CaloricallyPerfectGas gas{1.177, 414.2};
    const auto bc{wall::convective(true)};
    const AxisymmetricEulerOptions options;
    const std::array<ViscousWallPatch, 4> patches{ViscousAxis{}, NoSlipWall{}, NoSlipWall{}, NoSlipWall{}};
    ConservativeField field{mesh.cell_count()};
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        const double temperature{mesh.cell_centers()[cell].x < .5 ? 3343.5658 : 300};
        field.set_state(cell, gas.to_conservative({1000 / (gas.gas_constant() * temperature), 0, 0, 1000}));
    }
    const auto file{dir.path / "cold-hot.chk"};
    const NavierStokesSetup target{mesh,   gas, bc, {1.0637e-4, .3888}, {patches, WallNormalGradient::ProjectedOwner},
                                   options};
    (void)save_euler(file, false, target, field);
    const auto before{read_text_file(file)};
    require_throws<ViscousTemperatureError>([&] { (void)initialize_navier_stokes_from_euler(file, target, bc); },
                                            "An inadmissible reconstructed temperature must fail preparation.");
    require(before == read_text_file(file), "The source checkpoint must stay intact.");
    auto relaxed{target};
    relaxed.temperature_contract = Thermal::ConstantTransport;
    auto accepted{initialize_navier_stokes_from_euler(file, relaxed, bc)};
    same_field(accepted.solver.state(), field);

    const auto ns{dir.path / "thermal-v2.chk"};
    const NavierStokesStepTargets targets{.0005};
    write_navier_stokes_checkpoint(ns, accepted.solver, targets, accepted.history);
    const auto ns_before{read_text_file(ns)};
    auto resumed{restart_navier_stokes(ns, relaxed, targets)};
    same_dynamics(resumed.solver, accepted.solver);
    require_throws<ViscousTemperatureError>([&] { (void)initialize_navier_stokes(ns, target); },
                                            "Importing a field must apply the destination thermal policy.");
    require(read_text_file(ns) == ns_before, "The rejected field import must preserve the file.");
    while (accepted.solver.diagnostics().time < targets.final_time)
    {
        advance(accepted, targets);
        advance(resumed, targets);
        same_dynamics(accepted.solver, resumed.solver);
    }
    require(accepted.history == resumed.history, "The hot-cold restart must preserve the ledger.");
    check_ledger(resumed);
}

void test_incompatible_identity()
{
    const Directory dir;
    const auto mesh{physical::make_mesh(6, {})};
    const auto other_mesh{physical::make_mesh(7, {})};
    auto raw{make_euler_tube(6, 6)};
    for (Index corner = 0; corner < 4; ++corner)
        std::swap(raw.cell_nodes.at(corner), raw.cell_nodes.at(corner + 4));
    const auto reordered{build_mesh(std::move(raw)).mesh};
    const auto bc{wall::convective(true)};
    const std::array<ViscousWallPatch, 4> walls{ViscousAxis{}, NoSlipWall{IsothermalWall{3.1}}, NoSlipWall{},
                                                NoSlipWall{}};
    const AxisymmetricEulerOptions options;
    const NavierStokesSetup setup{mesh, {1.5, 1}, bc, {.01, .02}, {walls}, options};
    const NavierStokesStepTargets targets{.2};
    AxisymmetricNavierStokesSolver running{setup, sample(mesh, setup.gas)};
    const NavierStokesCheckpointHistory initial{.initial = running.diagnostics().integrals};
    const auto file{dir.path / "original.chk"};
    write_navier_stokes_checkpoint(file, running, targets, initial);
    const auto original{read_text_file(file)};
    const auto refuse = [&](const NavierStokesSetup &candidate, const std::string_view reason) {
        require_throws_with_message<std::exception>([&] { (void)restart_navier_stokes(file, candidate, targets); },
                                                    reason, "Incompatible NS restart must fail.");
    };
    auto changed{setup};
    changed.mesh = other_mesh;
    refuse(changed, "ordered mesh");
    changed.mesh = reordered;
    refuse(changed, "ordered mesh");
    require_throws_with_message<std::runtime_error>([&] { (void)initialize_navier_stokes(file, changed); },
                                                    "ordered mesh", "Initialization must reject reordered cells.");
    changed = setup;
    changed.gas = {1.4, 1};
    refuse(changed, "gas gamma");
    require_throws_with_message<std::runtime_error>([&] { (void)initialize_navier_stokes(file, changed); }, "gas gamma",
                                                    "NS initialization must reject incompatible gas.");
    require_throws_with_message<std::runtime_error>([&] { (void)initialize_navier_stokes_from_euler(file, setup, bc); },
                                                    "invalid magic",
                                                    "NS payloads cannot be reclassified as Euler fields.");
    changed = setup;
    changed.transport = {.015, .02};
    refuse(changed, "dynamic viscosity");
    require_throws_with_message<std::runtime_error>([&] { (void)initialize_navier_stokes(file, changed); },
                                                    "dynamic viscosity",
                                                    "NS initialization requires identical transport.");
    changed.transport = {.01, .025};
    refuse(changed, "thermal conductivity");
    changed.transport = {0, 0};
    refuse(changed, "dynamic viscosity");
    changed = setup;
    auto adjusted_walls{walls};
    adjusted_walls.at(1) = NoSlipWall{IsothermalWall{3.2}};
    changed.walls.patches = adjusted_walls;
    refuse(changed, "temperature on patch wall");
    adjusted_walls.at(1) = NoSlipWall{AdiabaticWall{}};
    refuse(changed, "temperature on patch wall");
    adjusted_walls.at(1) = ViscousOpenBoundary::Farfield;
    refuse(changed, "require the projected owner");
    changed = setup;
    changed.walls.normal_gradient = WallNormalGradient::OneCell;
    refuse(changed, "wall-normal gradient");
    const auto restored_with_different_gradient{initialize_navier_stokes(file, changed)};
    same_field(restored_with_different_gradient.solver.state(), running.state());
    changed = setup;
    auto adjusted{options};
    changed.options = adjusted;
    adjusted.flux = {EulerNumericalFlux::Hlle};
    refuse(changed, "Rusanov");
    adjusted = options;
    adjusted.time_integrator = Time::SspRk2;
    refuse(changed, "time integrator");
    adjusted = options;
    adjusted.cfl = .7;
    refuse(changed, "CFL");
    adjusted = options;
    adjusted.maximum_step_attempts = 2;
    refuse(changed, "retry limits");
    adjusted = options;
    adjusted.maximum_steps = 17;
    refuse(changed, "accepted-step limit");
    const auto open_mesh{open_ns::mapped(6, EulerTubeCells::Mixed)};
    const auto open_bc{open_ns::ends(.55, true, false)}, changed_open_bc{open_ns::ends(.65, true, false)};
    NavierStokesSetup open{
        open_mesh, setup.gas, open_bc, setup.transport, {open_ns::curved_duct, WallNormalGradient::ProjectedOwner},
        options};
    AxisymmetricNavierStokesSolver open_run{open, sample(open_mesh, open.gas)};
    const auto open_file{dir.path / "open.chk"};
    write_navier_stokes_checkpoint(open_file, open_run, targets, {.initial = open_run.diagnostics().integrals});
    open.convective = changed_open_bc;
    require_throws_with_message<std::runtime_error>([&] { (void)restart_navier_stokes(open_file, open, targets); },
                                                    "convective boundary identity",
                                                    "Changing only open boundary data must prevent exact restart.");
    const auto targets_error = [&](const NavierStokesStepTargets other) {
        require_throws_with_message<std::runtime_error>(
            [&] { (void)restart_navier_stokes(file, setup, other); }, "physical stop schedule",
            "A stop forcing a different dt is part of the restart identity.");
    };
    const std::array stops{.01};
    targets_error({.2, stops});
    targets_error({.12});
    require_throws_with_message<std::runtime_error>(
        [&] { (void)read_euler_initial_field(file, {mesh, setup.gas, bc}); }, "invalid magic",
        "Euler must refuse the distinct NS format.");
    require(read_text_file(file) == original, "All rejected reads must preserve the checkpoint.");
}

void write_bytes(const fs::path &path, const std::string_view text)
{
    std::ofstream out{path, std::ios::binary};
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.write(text.data(), static_cast<std::streamsize>(text.size()));
}

std::string with_checksum(std::string payload)
{
    std::uint64_t hash{14695981039346656037ULL};
    for (const unsigned char byte : payload)
        hash = (hash ^ byte) * 1099511628211ULL;
    return payload + "FNV1A64 " + std::to_string(hash) + '\n';
}

void test_file_robustness()
{
    const Directory dir;
    const auto mesh{physical::make_mesh(4, {})};
    const auto bc{wall::convective(true)};
    const std::array<ViscousWallPatch, 4> walls{ViscousAxis{}, NoSlipWall{}, NoSlipWall{}, NoSlipWall{}};
    const AxisymmetricEulerOptions options;
    const NavierStokesSetup setup{mesh, {1.5, 1}, bc, {.01, .02}, {walls}, options};
    AxisymmetricNavierStokesSolver solver{setup, sample(mesh, setup.gas)};
    const NavierStokesCheckpointHistory history{.initial = solver.diagnostics().integrals};
    const NavierStokesStepTargets targets{.1};
    const auto good{dir.path / "good.chk"}, bad{dir.path / "bad.chk"};
    write_navier_stokes_checkpoint(good, solver, targets, history);
    const auto original{read_text_file(good)};
    require_throws<std::runtime_error>([&] { write_navier_stokes_checkpoint(good, solver, targets, history); },
                                       "The default publisher must refuse replacement.");
    require_throws<std::filesystem::filesystem_error>(
        [&] { write_navier_stokes_checkpoint(dir.path / "absent" / "new.chk", solver, targets, history); },
        "Failed publication must report an unavailable parent.");
    const auto link{dir.path / "symlink.chk"};
    fs::create_symlink(good, link);
    require_throws<std::runtime_error>(
        [&] { write_navier_stokes_checkpoint(link, solver, targets, history, EulerCheckpointPublication::Replace); },
        "A symlink cannot be an explicit replacement destination.");
    write_navier_stokes_checkpoint(good, solver, targets, history, EulerCheckpointPublication::Replace);
    require(read_text_file(good) == original && fs::is_symlink(link),
            "Failed writes must preserve prior bytes and links.");

    const auto footer{original.rfind("FNV1A64 ")};
    const auto body{original.substr(0, footer)};
    const auto check_bad = [&](const std::string_view payload, const std::string_view diagnostic) {
        write_bytes(bad, payload);
        require_throws_with_message<std::exception>([&] { (void)restart_navier_stokes(bad, setup, targets); },
                                                    diagnostic, "Invalid checkpoint must be rejected.");
    };
    const auto mutate = [&](const std::string_view old, const std::string_view replacement,
                            const std::string_view reason) {
        auto changed{body};
        const auto position{changed.find(old)};
        require(position != std::string::npos, "Malformed-file fixture must locate its record.");
        changed.replace(position, old.size(), replacement);
        check_bad(with_checksum(changed), reason);
    };
    check_bad(body, "missing integrity footer");
    check_bad(original + "unexpected", "checksum mismatch");
    check_bad(with_checksum(body + "unexpected\n"), "unexpected trailing data");
    check_bad(with_checksum(body.substr(0, body.find("LEDGER"))), "expected section LEDGER");
    mutate("CFD_NAVIER_STOKES_CHECKPOINT 1", "CFD_NAVIER_STOKES_CHECKPOINT 19", "unknown version");
    mutate("CFD_NAVIER_STOKES_CHECKPOINT 1", "CFD_NAVIER_STOKES_CHECKPOINT 2", "expected section THERMAL_EVALUATION");
    mutate("LAMINAR_AXISYMMETRIC_CONSTANT_RUSANOV_NS6B", "UNKNOWN", "incompatible physical model");
    const auto block_begin{body.find('\n') + 1};
    const auto block_end{body.find('\n', block_begin)};
    auto invalid_length{body};
    invalid_length.replace(block_begin, block_end - block_begin, "-1");
    check_bad(with_checksum(invalid_length), "invalid metadata length");
    mutate("\nFIELD \n16 ", "\nFIELD \n18446744073709551615 ", "field cardinality");
    mutate("\nFIELD \n16 ", "\nFIELD \n17 ", "field cardinality");
    constexpr std::string_view field_header{"\nFIELD \n16 \n"};
    const auto header{body.find(field_header)};
    require(header != std::string::npos, "Malformed-file fixture must locate its field.");
    const auto field_begin{header + field_header.size()};
    require(field_begin < body.size(), "Must locate the first density.");
    const auto length{body.find(' ', field_begin) - field_begin};
    auto negative{body};
    negative.replace(field_begin, length, "-1");
    check_bad(with_checksum(negative), "density");
    negative.replace(field_begin, 2, "NaN");
    check_bad(with_checksum(negative), "scalar");
    {
        std::ofstream giant{bad, std::ios::binary};
        giant.seekp(std::streamoff{2} * 1024 * 1024);
        giant.put('x');
    }
    require_throws_with_message<std::runtime_error>([&] { (void)restart_navier_stokes(bad, setup, targets); },
                                                    "implausible file size", "A huge file is rejected.");
    AxisymmetricNavierStokesSolver callback{mesh,
                                            sample(mesh, setup.gas),
                                            setup.gas,
                                            bc,
                                            setup.transport,
                                            setup.walls,
                                            options,
                                            [](double, std::span<EulerIntegralQuantities>) {}};
    require_throws_with_message<std::invalid_argument>(
        [&] { write_navier_stokes_checkpoint(bad, callback, targets, history, EulerCheckpointPublication::Replace); },
        "source callback", "Opaque source callbacks have no exact identity.");

    auto relaxed{setup};
    relaxed.temperature_contract = Thermal::ConstantTransport;
    const auto v2{dir.path / "v2.chk"};
    const AxisymmetricNavierStokesSolver pilot{relaxed, sample(mesh, setup.gas)};
    write_navier_stokes_checkpoint(v2, pilot, targets, history);
    constexpr std::string_view thermal_record{"THERMAL_EVALUATION ConstantTransport "};
    const auto v2_text{read_text_file(v2)};
    const auto thermal_position{v2_text.find(thermal_record)};
    require(v2_text.starts_with("CFD_NAVIER_STOKES_CHECKPOINT 2 ") && thermal_position != std::string::npos,
            "Version 2 must explicitly identify the thermal evaluation policy.");
    for (const std::string_view value : {"PositiveTrace", "Unrecognized"})
    {
        auto invalid{v2_text.substr(0, v2_text.rfind("FNV1A64 "))};
        invalid.replace(thermal_position, thermal_record.size(), "THERMAL_EVALUATION " + std::string{value} + ' ');
        write_bytes(bad, with_checksum(std::move(invalid)));
        require_throws_with_message<std::runtime_error>([&] { (void)initialize_navier_stokes(bad, setup); },
                                                        "invalid version 2 thermal evaluation",
                                                        "Field import must authenticate the donor's thermal identity.");
    }
}
} // namespace

int main()
{
    const int failures{run_test("Resolved case setup and exact continuation", test_case_binding) +
                       run_test("Tube, annulus, open boundary and transport matrix", test_restart_matrix) +
                       run_test("Euler v1/v2 and NS initialization into fresh histories", test_initialize) +
                       run_test("Initial thermal reconstruction rejection", test_preparation_failure) +
                       run_test("Exact continuation after recovered rejection", test_recovered_retry) +
                       run_test("Incompatible checkpoint identities", test_incompatible_identity) +
                       run_test("Malformed payloads and atomic publication", test_file_robustness)};
    return finish_tests(failures, "Navier-Stokes continuation");
}
