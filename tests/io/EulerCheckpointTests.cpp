#include "../support/TestUtils.hpp"
#include "cfd/io/EulerCheckpoint.hpp"
#include "compressible/support/EulerBoundaryWave.hpp"

#include <bit>
#include <chrono>
#include <fstream>
#include <sstream>

namespace
{
using cfd::test::require;
using cfd::test::require_throws;
using cfd::test::require_throws_with_message;

struct Directory
{
    std::filesystem::path path{
        std::filesystem::temp_directory_path() /
        ("cfd-euler-restart-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()))};

    Directory()
    {
        std::filesystem::create_directory(path);
    }

    ~Directory()
    {
        std::error_code error;
        std::filesystem::remove_all(path, error);
    }

    Directory(const Directory &) = delete;
    Directory &operator=(const Directory &) = delete;
    Directory(Directory &&) = delete;
    Directory &operator=(Directory &&) = delete;
};

std::string read_bytes(const std::filesystem::path &path)
{
    std::ifstream in{path, std::ios::binary};
    return {std::istreambuf_iterator<char>{in}, std::istreambuf_iterator<char>{}};
}

cfd::EulerSteadyOptions monitor_options()
{
    return {.residual_tolerance = 1e-14,
            .field_change_tolerance = 1e-14,
            .check_interval = 7,
            .minimum_steps = 100,
            .maximum_steps = 1000,
            .maximum_time = 1};
}

void advance(cfd::AxisymmetricEulerSolver &solver, cfd::EulerSteadyMonitor &monitor,
             cfd::EulerCheckpointHistory &history, cfd::Index count)
{
    for (cfd::Index step = 0; step < count; ++step)
    {
        const double target{
            history.next_output < history.output_times.size() ? history.output_times[history.next_output] : 1.0};
        const auto &d{solver.step(target)};
        const std::array rates{d.boundary_outflow_rate.mass, d.boundary_outflow_rate.momentum_x,
                               d.boundary_outflow_rate.momentum_r, d.boundary_outflow_rate.energy};
        for (cfd::Index k = 0; k < 4; ++k)
        {
            history.integrated_boundary.at(k) += static_cast<long double>(d.time_step) * rates.at(k);
            history.balance_scales.at(k) += static_cast<long double>(d.time_step) * std::abs(rates.at(k));
        }
        history.integrated_source += static_cast<long double>(d.time_step) * d.radial_pressure_source_rate;
        history.balance_scales.at(2) += static_cast<long double>(d.time_step) * std::abs(d.radial_pressure_source_rate);
        if (monitor.needs_observation())
            (void)monitor.observe();
        if (history.next_output < history.output_times.size() && d.time == target)
            ++history.next_output;
    }
}

void equal_fields(const cfd::ConservativeField &a, const cfd::ConservativeField &b)
{
    require(a.size() == b.size(), "Equal field cardinalities.");
    for (cfd::Index c = 0; c < a.size(); ++c)
    {
        const auto x{a.state(c)}, y{b.state(c)};
        const std::array left{x.density, x.momentum_x, x.momentum_r, x.total_energy_density};
        const std::array right{y.density, y.momentum_x, y.momentum_r, y.total_energy_density};
        for (cfd::Index k = 0; k < 4; ++k)
            require(std::bit_cast<std::uint64_t>(left.at(k)) == std::bit_cast<std::uint64_t>(right.at(k)),
                    "Conservative values must match bit for bit, including signed zero.");
    }
}

void write_checked_payload(const std::filesystem::path &path, const std::string &payload)
{
    std::uint64_t hash{14695981039346656037ULL};
    for (const unsigned char byte : payload)
    {
        hash ^= byte;
        hash *= 1099511628211ULL;
    }
    std::ofstream out{path};
    out << payload << "FNV1A64 " << hash << '\n';
}

void test_continuous_and_checkpointed_are_identical()
{
    Directory directory;
    const auto built{cfd::verification::build_boundary_wave_mesh(6, 3, 1, .1)};
    const cfd::CaloricallyPerfectGas gas{1.4, 1};
    const auto initial{cfd::verification::boundary_wave_initial(built.mesh, {})};
    const auto bc{cfd::verification::boundary_wave_conditions({}, false, true)};
    const auto options{monitor_options()};
    const cfd::AxisymmetricEulerOptions solver_options{.cfl = .2, .maximum_steps = 1000};
    const cfd::EulerCheckpointConfiguration config{built.mesh,     gas,     bc,
                                                   solver_options, options, "synthetic normal pulse"};
    cfd::AxisymmetricEulerSolver continuous{built.mesh, initial, gas, bc, solver_options};
    cfd::AxisymmetricEulerSolver interrupted{built.mesh, initial, gas, bc, solver_options};
    cfd::EulerSteadyMonitor a{continuous, options}, b{interrupted, options};
    (void)a.observe();
    (void)b.observe();
    cfd::EulerCheckpointHistory ha{.initial = continuous.diagnostics().integrals, .output_times = {.001, .02, .04}};
    auto hb{ha};
    advance(continuous, a, ha, 100);
    advance(interrupted, b, hb, 50);
    require(b.restart_state().last.temporal.accepted_steps == 49,
            "Checkpoint must preserve a non-current monitor observation.");
    const cfd::EulerCheckpoint checkpoint{interrupted.restart_state(), b.restart_state(), hb};
    const auto path{directory.path / "state with spaces.chk"};
    cfd::write_euler_checkpoint(path, config, checkpoint);
    const auto loaded{cfd::read_euler_checkpoint(path, config)};
    const auto legacy_seed{cfd::read_euler_initial_field(path, {built.mesh, gas, bc})};
    equal_fields(legacy_seed, interrupted.state());
    const cfd::EulerTransientCheckpointConfiguration version_two{{built.mesh, gas, bc}, solver_options, options};
    require_throws_with_message<std::runtime_error>([&] { (void)cfd::read_euler_checkpoint(path, version_two); },
                                                    "version 1",
                                                    "Exact restart of a v1 file must use the historical reader.");
    auto experimental{config};
    experimental.solver.time_integrator = cfd::EulerTimeIntegrator::SspRk2;
    require_throws_with_message<std::invalid_argument>([&] { (void)cfd::read_euler_checkpoint(path, experimental); },
                                                       "forward Euler",
                                                       "Experimental checkpoint read must fail explicitly.");
    experimental.solver.time_integrator = cfd::EulerTimeIntegrator::ForwardEuler;
    experimental.solver.spatial_mode = cfd::EulerSpatialDiscretization::Linear;
    const auto experimental_path{directory.path / "experimental.chk"};
    require_throws_with_message<std::invalid_argument>(
        [&] { cfd::write_euler_checkpoint(experimental_path, experimental, checkpoint); }, "constant reconstruction",
        "Experimental checkpoint write must fail explicitly.");
    experimental.solver.spatial_mode = cfd::EulerSpatialDiscretization::Constant;
    experimental.solver.limiter.method = cfd::ReconstructionLimiter::NishikawaR3;
    require_throws_with_message<std::invalid_argument>(
        [&] { cfd::write_euler_checkpoint(experimental_path, experimental, checkpoint); }, "no limiter",
        "A limiter option must not enter the checkpoint format.");
    experimental.solver.limiter.method = cfd::ReconstructionLimiter::None;
    experimental.solver.positivity = cfd::EulerPositivity::ConservativeContraction;
    require_throws_with_message<std::invalid_argument>(
        [&] { cfd::write_euler_checkpoint(experimental_path, experimental, checkpoint); }, "no positivity contraction",
        "A positivity option must not enter the checkpoint format.");
    experimental.solver.positivity = cfd::EulerPositivity::None;
    experimental.solver.flux.method = cfd::EulerNumericalFlux::Hllc;
    require_throws_with_message<std::invalid_argument>(
        [&] { cfd::write_euler_checkpoint(experimental_path, experimental, checkpoint); }, "Rusanov flux",
        "HLLC cannot be written in the historical checkpoint format.");
    require_throws_with_message<std::invalid_argument>([&] { (void)cfd::read_euler_checkpoint(path, experimental); },
                                                       "Rusanov flux", "HLLC cannot resume a Rusanov checkpoint.");
    require(!std::filesystem::exists(experimental_path), "Rejected checkpoint created a file.");
    equal_fields(loaded.solver.conservative, interrupted.state());
    require(loaded.history.integrated_boundary == hb.integrated_boundary &&
                loaded.history.integrated_source == hb.integrated_source,
            "Extended-precision cumulative ledger must round-trip exactly.");
    cfd::AxisymmetricEulerSolver resumed{built.mesh, loaded.solver, gas, bc, solver_options};
    cfd::EulerSteadyMonitor c{resumed, options, loaded.monitor};
    auto hc{loaded.history};
    advance(resumed, c, hc, 50);
    equal_fields(continuous.state(), resumed.state());
    require(continuous.diagnostics() == resumed.diagnostics(), "All accepted-step diagnostics must be identical.");
    require(ha.integrated_boundary == hc.integrated_boundary && ha.integrated_source == hc.integrated_source &&
                ha.balance_scales == hc.balance_scales && ha.next_output == hc.next_output,
            "Ledger and schedule must be identical.");
    const auto ma{a.restart_state()}, mc{c.restart_state()};
    equal_fields(ma.previous, mc.previous);
    require(ma.last.temporal == mc.last.temporal && ma.last.normalized_residual == mc.last.normalized_residual &&
                ma.last.field_change == mc.last.field_change && ma.stable_checks == mc.stable_checks &&
                ma.last.status == mc.last.status,
            "Actual monitor history, residuals and status must be identical.");
    require(continuous.evaluate_steady_residual().absolute_residual ==
                resumed.evaluate_steady_residual().absolute_residual,
            "Recomputed current residual must match.");
    for (cfd::Index cell = 0; cell < initial.size(); ++cell)
        require(gas.evaluate(continuous.state().state(cell)).primitive.pressure ==
                    gas.evaluate(resumed.state().state(cell)).primitive.pressure,
                "Primitive pressure must match.");
    require_throws<std::runtime_error>([&] { cfd::write_euler_checkpoint(path, config, checkpoint); },
                                       "Never overwrite a checkpoint.");
    const auto bytes{cfd::test::read_text_file(path)};
    auto unknown_version{bytes.substr(0, bytes.rfind("FNV1A64 "))};
    unknown_version.replace(0, unknown_version.find('\n'), "CFD_EULER_CHECKPOINT 99");
    write_checked_payload(directory.path / "version.chk", unknown_version);
    require_throws_with_message<std::runtime_error>(
        [&] { (void)cfd::read_euler_checkpoint(directory.path / "version.chk", config); }, "unknown version",
        "Version rejection must not just be a checksum failure.");
    auto bad_field{bytes.substr(0, bytes.rfind("FNV1A64 "))};
    std::istringstream positions{bad_field};
    std::string magic;
    unsigned version{};
    std::size_t metadata_size{};
    positions >> magic >> version >> metadata_size;
    positions.get();
    positions.seekg(static_cast<std::streamoff>(metadata_size), std::ios::cur);
    std::string line;
    for (int row = 0; row < 5; ++row)
        std::getline(positions, line);
    const auto count_position{static_cast<std::size_t>(positions.tellg())};
    std::getline(positions, line);
    bad_field.replace(count_position, line.size(), "1");
    write_checked_payload(directory.path / "count.chk", bad_field);
    require_throws_with_message<std::runtime_error>(
        [&] { (void)cfd::read_euler_checkpoint(directory.path / "count.chk", config); }, "cardinality",
        "Field cardinality must be checked before reads.");
    for (const auto &bad :
         {bytes.substr(0, bytes.size() / 2), bytes + "unexpected", std::string{"CFD_EULER_CHECKPOINT 99\n"}})
    {
        const auto corrupt{directory.path / "corrupt.chk"};
        {
            std::ofstream stream{corrupt};
            stream << bad;
        }
        require_throws<std::runtime_error>([&] { (void)cfd::read_euler_checkpoint(corrupt, config); },
                                           "Truncation/version/trailing content.");
    }
    auto corrupt{bytes};
    char &byte{corrupt.at(corrupt.size() / 2)};
    byte = static_cast<char>(static_cast<unsigned char>(byte) ^ 1U);
    const auto corrupt_path{directory.path / "bitflip.chk"};
    {
        std::ofstream stream{corrupt_path};
        stream << corrupt;
    }
    require_throws_with_message<std::runtime_error>([&] { (void)cfd::read_euler_checkpoint(corrupt_path, config); },
                                                    "checksum", "Bit corruption.");
    const auto other_mesh{cfd::verification::build_boundary_wave_mesh(6, 3, 1.01, .1)};
    auto incompatible{config};
    incompatible.solver.cfl = .1;
    require_throws<std::runtime_error>([&] { (void)cfd::read_euler_checkpoint(path, incompatible); }, "Wrong CFL.");
    incompatible = config; // Reference wrappers retain borrowed ownership without rebinding the underlying objects.
    incompatible.monitor.residual_tolerance *= 2;
    require_throws<std::runtime_error>([&] { (void)cfd::read_euler_checkpoint(path, incompatible); },
                                       "Wrong monitor tolerance.");
    require_throws<std::runtime_error>(
        [&] {
            (void)cfd::read_euler_checkpoint(
                path, {other_mesh.mesh, gas, bc, solver_options, options, "synthetic normal pulse"});
        },
        "Wrong mesh with same cell count.");
    auto reordered_raw{cfd::verification::make_euler_tube(6, 3)};
    for (auto &node : reordered_raw.nodes)
        node.y *= .1;
    const std::span<cfd::Index> nodes{reordered_raw.cell_nodes};
    std::ranges::swap_ranges(nodes.first(4), nodes.subspan(4, 4));
    const auto reordered{cfd::build_mesh(std::move(reordered_raw))};
    require_throws<std::runtime_error>(
        [&] {
            (void)cfd::read_euler_checkpoint(
                path, {reordered.mesh, gas, bc, solver_options, options, "synthetic normal pulse"});
        },
        "Changed cell ordering.");
    require_throws<std::runtime_error>(
        [&] {
            (void)cfd::read_euler_checkpoint(
                path, {built.mesh, gas, bc, solver_options, options, "different physical assumptions"});
        },
        "Physical assumptions mismatch.");
    require_throws<std::runtime_error>(
        [&] {
            (void)cfd::read_euler_checkpoint(
                path, {built.mesh, {1.41, 1}, bc, solver_options, options, "synthetic normal pulse"});
        },
        "Wrong EOS.");
    const auto other_bc{cfd::verification::euler_tube_conditions()};
    require_throws<std::runtime_error>(
        [&] {
            (void)cfd::read_euler_checkpoint(
                path, {built.mesh, gas, other_bc, solver_options, options, "synthetic normal pulse"});
        },
        "Wrong boundary conditions.");
    require_throws<std::filesystem::filesystem_error>(
        [&] { (void)cfd::read_euler_checkpoint(directory.path / "missing", config); }, "Missing path.");
    auto invalid{loaded};
    invalid.solver.conservative.density()[0] = -1;
    require_throws<std::runtime_error>(
        [&] { cfd::write_euler_checkpoint(directory.path / "inadmissible.chk", config, invalid); },
        "Invalid state cannot be published.");
    invalid.solver.conservative.density()[0] = std::numeric_limits<double>::quiet_NaN();
    require_throws<std::runtime_error>(
        [&] { cfd::write_euler_checkpoint(directory.path / "nonfinite.chk", config, invalid); },
        "Nonfinite checkpoint cannot be published.");
    auto false_convergence{loaded};
    false_convergence.monitor.stable_checks = options.consecutive_checks;
    false_convergence.monitor.last.status = cfd::EulerSteadyStatus::Converged;
    require_throws<std::invalid_argument>(
        [&] { cfd::write_euler_checkpoint(directory.path / "false-converged.chk", config, false_convergence); },
        "Convergence history must agree with the retained residuals.");
    require_throws<std::filesystem::filesystem_error>(
        [&] { cfd::write_euler_checkpoint(directory.path / "missing-parent" / "state.chk", config, loaded); },
        "Missing output parent.");
}

void test_terminal_and_initial_monitor_states()
{
    const auto built{cfd::verification::build_boundary_wave_mesh(2, 1, 1, .1)};
    const cfd::CaloricallyPerfectGas gas{1.4, 1};
    const auto bc{cfd::verification::euler_tube_conditions()};
    const cfd::ConservativeField field{2, gas.to_conservative({1, 0, 0, 1})};
    const cfd::AxisymmetricEulerOptions opt{.maximum_steps = 1};
    cfd::AxisymmetricEulerSolver solver{built.mesh, field, gas, bc, opt};
    cfd::EulerSteadyOptions mon{.minimum_steps = 1, .maximum_steps = 1, .maximum_time = 1};
    cfd::EulerSteadyMonitor monitor{solver, mon};
    const auto virgin{monitor.restart_state()};
    cfd::EulerSteadyMonitor restored_initial{solver, mon, virgin};
    require(restored_initial.observe().status == cfd::EulerSteadyStatus::Running,
            "No invented initial convergence checks.");
    (void)monitor.observe();
    solver.step(1);
    (void)monitor.observe();
    cfd::AxisymmetricEulerSolver terminal{built.mesh, solver.restart_state(), gas, bc, opt};
    cfd::EulerSteadyMonitor restored{terminal, mon, monitor.restart_state()};
    require(restored.restart_state().last.status == cfd::EulerSteadyStatus::StepLimit, "Terminal status is preserved.");
    require_throws<std::runtime_error>([&] { terminal.step(1); },
                                       "A terminal step budget cannot be bypassed by restart.");
}

void test_rejections_tiny_states_and_converged_history()
{
    Directory directory;
    const auto built{cfd::verification::build_boundary_wave_mesh(1, 1, 1, 1)};
    const cfd::CaloricallyPerfectGas gas{1.4, 1};
    using Type = cfd::EulerBoundaryConditionType;
    const cfd::EulerBoundaryConditions bc{4, {Type::Axis, Type::Transmissive, Type::Transmissive, Type::Transmissive}};
    const cfd::AxisymmetricEulerOptions opt{.cfl = 1, .maximum_steps = 1000};
    const auto mon{monitor_options()};
    cfd::AxisymmetricEulerSolver solver{built.mesh, cfd::ConservativeField{1, gas.to_conservative({1, 0, 10, .001})},
                                        gas, bc, opt};
    cfd::EulerSteadyMonitor monitor{solver, mon};
    (void)monitor.observe();
    cfd::EulerCheckpointHistory h{.initial = solver.diagnostics().integrals};
    advance(solver, monitor, h, 1);
    require(solver.diagnostics().rejected_steps == 1, "Exercise an actual rejected candidate before checkpoint.");
    const cfd::EulerCheckpointConfiguration config{built.mesh, gas, bc, opt, mon, "radial retry"};
    cfd::write_euler_checkpoint(directory.path / "retry.chk", config,
                                {solver.restart_state(), monitor.restart_state(), h});
    const auto checkpoint{cfd::read_euler_checkpoint(directory.path / "retry.chk", config)};
    cfd::AxisymmetricEulerSolver resumed{built.mesh, checkpoint.solver, gas, bc, opt};
    require(resumed.diagnostics().rejected_steps == 1, "Rejection counts must not reset on restart.");
    solver.step(1);
    resumed.step(1);
    equal_fields(solver.state(), resumed.state());
    require(solver.diagnostics() == resumed.diagnostics(), "Retry continuation must be exact.");
    const cfd::AxisymmetricEulerOptions quiet_opt{};
    const cfd::ConservativeField tiny{1, {1e-200, -0.0, 0.0, 1e-200}};
    cfd::AxisymmetricEulerSolver small{built.mesh, tiny, gas, bc, quiet_opt};
    cfd::EulerSteadyMonitor small_monitor{small, mon};
    const cfd::EulerCheckpointConfiguration small_config{built.mesh, gas, bc, quiet_opt, mon, "tiny exact values"};
    cfd::write_euler_checkpoint(
        directory.path / "tiny.chk", small_config,
        {small.restart_state(), small_monitor.restart_state(), {.initial = small.diagnostics().integrals}});
    equal_fields(cfd::read_euler_checkpoint(directory.path / "tiny.chk", small_config).solver.conservative, tiny);
    cfd::EulerSteadyOptions steady{
        .check_interval = 1, .minimum_steps = 1, .maximum_steps = 10, .consecutive_checks = 1, .maximum_time = 1};
    cfd::AxisymmetricEulerSolver rest{built.mesh, cfd::ConservativeField{1, gas.to_conservative({1, 0, 0, 1})}, gas, bc,
                                      quiet_opt};
    cfd::EulerSteadyMonitor observer{rest, steady};
    (void)observer.observe();
    cfd::EulerCheckpointHistory hs{.initial = rest.diagnostics().integrals};
    advance(rest, observer, hs, 1);
    require(observer.restart_state().last.status == cfd::EulerSteadyStatus::Converged,
            "Synthetic resting state must converge.");
    const cfd::EulerCheckpointConfiguration steady_config{built.mesh, gas, bc, quiet_opt, steady, "steady terminal"};
    cfd::write_euler_checkpoint(directory.path / "steady.chk", steady_config,
                                {rest.restart_state(), observer.restart_state(), hs});
    const auto loaded{cfd::read_euler_checkpoint(directory.path / "steady.chk", steady_config)};
    cfd::AxisymmetricEulerSolver terminal{built.mesh, loaded.solver, gas, bc, quiet_opt};
    cfd::EulerSteadyMonitor terminal_monitor{terminal, steady, loaded.monitor};
    require(terminal_monitor.restart_state().last.status == cfd::EulerSteadyStatus::Converged &&
                terminal_monitor.restart_state().stable_checks == 1,
            "Restart preserves a genuinely converged terminal history.");
}

void compare_local(const cfd::AxisymmetricEulerSteadySolver &a, const cfd::AxisymmetricEulerSteadySolver &b)
{
    equal_fields(a.state(), b.state());
    const auto left{a.restart_state()}, right{b.restart_state()};
    equal_fields(left.previous_observation, right.previous_observation);
    require(left.diagnostics == right.diagnostics && left.monitor == right.monitor &&
                left.local_steps == right.local_steps && left.regions == right.regions &&
                left.failure_message == right.failure_message && left.residual_smoothing == right.residual_smoothing &&
                left.method == right.method && left.scalar_lusgs == right.scalar_lusgs && left.flux == right.flux,
            "The complete accepted and observed local histories must match.");
}

void test_local_resume()
{
    using namespace cfd;
    Directory directory;
    const auto built{build_mesh(verification::make_euler_tube(4, 4))};
    const CaloricallyPerfectGas gas{1.4, 1};
    const auto bc{verification::euler_tube_conditions()};
    const EulerCheckpointModel model{built.mesh, gas, bc};
    const ConservativeField uniform{built.mesh.cell_count(), gas.to_conservative({1, .3, 0, 1})};
    std::vector<Index> regions(uniform.size());
    for (Index cell = 0; cell < regions.size(); ++cell)
        regions.at(cell) = cell % 2 == 0 ? 11 : 29;
    for (const auto &[mode, flux] :
         {std::pair{EulerSpatialDiscretization::Constant, EulerNumericalFlux::Rusanov},
          std::pair{EulerSpatialDiscretization::Linear, EulerNumericalFlux::Rusanov},
          std::pair{EulerSpatialDiscretization::PolynomialParity, EulerNumericalFlux::Rusanov},
          std::pair{EulerSpatialDiscretization::Constant, EulerNumericalFlux::Hlle},
          std::pair{EulerSpatialDiscretization::PolynomialParity, EulerNumericalFlux::Hlle},
          std::pair{EulerSpatialDiscretization::Constant, EulerNumericalFlux::Slau2},
          std::pair{EulerSpatialDiscretization::PolynomialParity, EulerNumericalFlux::Slau2},
          std::pair{EulerSpatialDiscretization::Constant, EulerNumericalFlux::AusmPlusUp},
          std::pair{EulerSpatialDiscretization::PolynomialParity, EulerNumericalFlux::AusmPlusUp}})
    {
        EulerLocalSteadyOptions options{.maximum_iterations = 30,
                                        .check_interval = 3,
                                        .minimum_iterations = 1,
                                        .consecutive_checks = 4,
                                        .spatial_mode = mode,
                                        .flux = {flux}};
        const bool ausm{flux == EulerNumericalFlux::AusmPlusUp};
        if (ausm)
            options.flux.ausm_plus_up.emplace(EulerAusmPlusUpOptions{.4});
        if (mode == EulerSpatialDiscretization::PolynomialParity)
        {
            options.limiter.method = ReconstructionLimiter::NishikawaR3;
            options.positivity = EulerPositivity::ConservativeContraction;
        }
        const EulerLocalCheckpointConfiguration configuration{model, options, regions};
        AxisymmetricEulerSteadySolver continuous{built.mesh, uniform, gas, bc, options, regions};
        const auto label{std::to_string(static_cast<unsigned>(mode)) + "-" +
                         std::to_string(static_cast<unsigned>(flux))};
        const auto initial_file{directory.path / (label + "-initial.chk")};
        write_euler_checkpoint(initial_file, configuration, continuous.restart_state());
        const auto initial_state{read_euler_checkpoint(initial_file, configuration)};
        require(!initial_state.monitor.observed, "A virgin checkpoint must not synthesize a check.");
        for (Index k = 0; k < 11; ++k)
            continuous.iterate();
        require(continuous.restart_state().monitor.stable_checks == 3 &&
                    continuous.diagnostics().observation_iteration == 9,
                "The split must precede the final check and retain a stale observation.");
        const auto path{directory.path / (label + "-steady.chk")};
        write_euler_checkpoint(path, configuration, continuous.restart_state());
        auto resumed_configuration{configuration};
        resumed_configuration.solver.maximum_wall_seconds *= 2;
        resumed_configuration.solver.collect_timings = true;
        const auto snapshot{read_euler_checkpoint(path, resumed_configuration)};
        AxisymmetricEulerSteadySolver resumed{built.mesh, snapshot, gas, bc, resumed_configuration.solver, regions};
        compare_local(continuous, resumed);
        continuous.iterate();
        resumed.iterate();
        compare_local(continuous, resumed);
        require(resumed.diagnostics().status == EulerLocalSteadyStatus::Converged &&
                    resumed.diagnostics().iteration == 12,
                "Restored convergence must occur at the same confirmation.");
        write_euler_checkpoint(path, configuration, resumed.restart_state(), EulerCheckpointPublication::Replace);
        const auto complete{directory.path / (label + "-full.chk")};
        write_euler_checkpoint(complete, configuration, continuous.restart_state());
        require(read_bytes(path) == read_bytes(complete), "Local split and uninterrupted checkpoint bytes must match.");
        const auto terminal_state{read_euler_checkpoint(path, configuration)};
        AxisymmetricEulerSteadySolver terminal{built.mesh, terminal_state, gas, bc, options, regions};
        require(terminal.iterate().iteration == 12 &&
                    terminal.diagnostics().status == EulerLocalSteadyStatus::Converged,
                "A saved terminal state remains terminal.");
        if (mode == EulerSpatialDiscretization::Constant)
        {
            auto new_options{options};
            new_options.spatial_mode = EulerSpatialDiscretization::PolynomialParity;
            const auto field_seed{read_euler_initial_field(path, model)};
            AxisymmetricEulerSteadySolver seeded{built.mesh, field_seed, gas, bc, new_options, regions};
            equal_fields(resumed.state(), seeded.state());
            require(seeded.diagnostics().iteration == 0 && !seeded.restart_state().monitor.observed,
                    "An explicit seed starts a new convergence history.");
        }
        if ((flux == EulerNumericalFlux::Slau2 || ausm) && mode == EulerSpatialDiscretization::PolynomialParity)
        {
            const auto check_seed = [&](const auto &from, const ConservativeField &means,
                                        const EulerLocalSteadyOptions &next) {
                AxisymmetricEulerSteadySolver initialized{
                    built.mesh, read_euler_initial_field(from, model), gas, bc, next, regions};
                AxisymmetricEulerSteadySolver fresh{built.mesh, means, gas, bc, next, regions};
                compare_local(initialized, fresh);
                (void)initialized.iterate();
                (void)fresh.iterate();
                compare_local(initialized, fresh);
            };
            for (const auto historical : {EulerNumericalFlux::Rusanov, EulerNumericalFlux::Hllc,
                                          EulerNumericalFlux::Hlle, EulerNumericalFlux::Slau2})
            {
                if (historical == flux)
                    continue;
                auto other{configuration};
                other.solver.flux = {historical};
                const auto historical_path{
                    directory.path / (label + "-" + std::to_string(static_cast<unsigned>(historical)) + "-seed.chk")};
                AxisymmetricEulerSteadySolver origin{built.mesh, uniform, gas, bc, other.solver, regions};
                (void)origin.iterate();
                write_euler_checkpoint(historical_path, other, origin.restart_state());
                require_throws_with_message<std::runtime_error>([&] { (void)read_euler_checkpoint(path, other); },
                                                                "incompatible numerical",
                                                                "The alternative flux has a different identity");
                require_throws_with_message<std::runtime_error>(
                    [&] { (void)read_euler_checkpoint(historical_path, configuration); }, "incompatible numerical",
                    "Resume between different fluxes must fail");
                check_seed(path, resumed.state(), other.solver);
                check_seed(historical_path, origin.state(), options);
            }
            const auto reject = [&](const EulerLocalSteadyOptions &changed) {
                const EulerLocalCheckpointConfiguration incompatible{model, changed, regions};
                require_throws_with_message<std::runtime_error>(
                    [&] { (void)read_euler_checkpoint(path, incompatible); }, "incompatible numerical",
                    "Local restart requires the same discretization and pseudo-time identity");
            };
            auto changed{options};
            changed.positivity = EulerPositivity::None;
            reject(changed);
            changed = options;
            changed.limiter.method = ReconstructionLimiter::None;
            reject(changed);
            changed = options;
            changed.spatial_mode = EulerSpatialDiscretization::Linear;
            reject(changed);
            changed = options;
            changed.cfl *= .5;
            reject(changed);
            if (ausm)
            {
                changed = options;
                changed.flux.ausm_plus_up->reference_mach *= .5;
                reject(changed);
                require_throws<std::invalid_argument>(
                    [&] { (void)AxisymmetricEulerSteadySolver{built.mesh, snapshot, gas, bc, changed, regions}; },
                    "In-memory local restart also fixes the reference Mach");
                check_seed(path, resumed.state(), changed);
            }
        }
    }

    auto nonuniform{uniform};
    nonuniform.density().front() = 1.2;
    const EulerLocalSteadyOptions plateau{.cfl = 1e-20,
                                          .maximum_iterations = 20,
                                          .check_interval = 1,
                                          .minimum_iterations = 1,
                                          .stagnation_checks = 2,
                                          .stagnation_windows = 2,
                                          .spatial_mode = EulerSpatialDiscretization::PolynomialParity};
    const std::vector<EulerIntegralQuantities> sources{uniform.size(), {1e-4, -2e-4, 3e-4, 4e-4}};
    const EulerLocalCheckpointConfiguration configuration{model, plateau, regions, sources, "stagnation check"};
    AxisymmetricEulerSteadySolver continuous{built.mesh, nonuniform, gas, bc, plateau, regions, sources};
    for (Index k = 0; k < 3; ++k)
        continuous.iterate();
    const auto path{directory.path / "stagnation.chk"};
    const auto middle{continuous.restart_state()};
    require(middle.monitor.have_reference_window && middle.monitor.window_checks == 1,
            "The snapshot must interrupt a partially accumulated stagnation window.");
    write_euler_checkpoint(path, configuration, middle);
    const auto result{read_euler_checkpoint(path, configuration)};
    AxisymmetricEulerSteadySolver resumed{built.mesh, result, gas, bc, plateau, regions, sources};
    compare_local(continuous, resumed);
    for (Index k = 3; k < 6; ++k)
    {
        continuous.iterate();
        resumed.iterate();
        compare_local(continuous, resumed);
    }
    require(resumed.diagnostics().status == EulerLocalSteadyStatus::Stagnated && resumed.diagnostics().iteration == 6,
            "The restored residual references must select the same stagnant iteration.");
}

void test_local_scalar_lusgs_resume()
{
    using namespace cfd;
    Directory directory;
    const auto built{build_mesh(verification::make_euler_tube(4, 4))};
    const CaloricallyPerfectGas gas{1.4, 1};
    const auto bc{verification::euler_tube_conditions()};
    const EulerCheckpointModel model{built.mesh, gas, bc};
    ConservativeField field{built.mesh.cell_count(), gas.to_conservative({1, .3, 0, 1})};
    field.density().front() = 1.05;
    const EulerLocalSteadyOptions options{.cfl = 2,
                                          .maximum_iterations = 12,
                                          .check_interval = 3,
                                          .minimum_iterations = 12,
                                          .spatial_mode = EulerSpatialDiscretization::PolynomialParity,
                                          .positivity = EulerPositivity::ConservativeContraction,
                                          .method = EulerLocalSteadyMethod::ScalarLUSGS};
    const EulerLocalCheckpointConfiguration configuration{model, options};
    AxisymmetricEulerSteadySolver continuous{built.mesh, field, gas, bc, options};
    const auto virgin_path{directory.path / "virgin.chk"};
    write_euler_checkpoint(virgin_path, configuration, continuous.restart_state());
    const AxisymmetricEulerSteadySolver virgin{built.mesh, read_euler_checkpoint(virgin_path, configuration), gas, bc,
                                               options};
    compare_local(continuous, virgin);
    for (Index step = 0; step < 5; ++step)
        continuous.iterate();
    const auto snapshot{continuous.restart_state()};
    require(snapshot.diagnostics.iteration == 5 && snapshot.diagnostics.observation_iteration == 3 &&
                snapshot.scalar_lusgs && snapshot.scalar_lusgs->assemblies == 6 &&
                snapshot.scalar_lusgs->accepted_assembly_ready,
            "Scalar continuation saves the accepted assembly identity between monitor observations.");
    const auto path{directory.path / "scalar.chk"};
    write_euler_checkpoint(path, configuration, snapshot);
    const auto bytes{read_bytes(path)};
    require(bytes.starts_with("CFD_EULER_CHECKPOINT 2\nLOCAL_STEADY_SCALAR_LUSGS\n") &&
                bytes.find("ScalarLUSGS-RusanovFrozen-1") != std::string::npos,
            "Scalar continuation uses a distinct kind and frozen Jacobian identity.");
    AxisymmetricEulerSteadySolver resumed{built.mesh, read_euler_checkpoint(path, configuration), gas, bc, options};
    compare_local(continuous, resumed);
    while (continuous.diagnostics().status == EulerLocalSteadyStatus::Running)
    {
        continuous.iterate();
        resumed.iterate();
        compare_local(continuous, resumed);
    }
    require(resumed.diagnostics().iteration == options.maximum_iterations, "Both trajectories reach the same limit.");
    const auto full_path{directory.path / "full.chk"}, resumed_path{directory.path / "resumed.chk"};
    write_euler_checkpoint(full_path, configuration, continuous.restart_state());
    write_euler_checkpoint(resumed_path, configuration, resumed.restart_state());
    require(read_bytes(full_path) == read_bytes(resumed_path), "Split and uninterrupted checkpoint bytes must match.");

    auto incompatible{configuration};
    incompatible.solver.cfl = 4;
    require_throws_with_message<std::runtime_error>([&] { (void)read_euler_checkpoint(path, incompatible); },
                                                    "incompatible numerical", "Scalar CFL is part of exact restart.");
    require_throws_with_message<std::invalid_argument>(
        [&] { (void)AxisymmetricEulerSteadySolver{built.mesh, snapshot, gas, bc, incompatible.solver}; },
        "pseudo-time settings", "In-memory scalar continuation also protects the CFL.");
    incompatible = configuration;
    incompatible.solver.maximum_step_attempts += 1;
    require_throws_with_message<std::runtime_error>([&] { (void)read_euler_checkpoint(path, incompatible); },
                                                    "incompatible numerical", "Scalar retry limits are fixed.");
    auto invalid_history{snapshot};
    invalid_history.scalar_lusgs =
        EulerScalarLuSgsContinuation{.assemblies = 6,
                                     .pseudo_time = {options.cfl, options.maximum_iterations,
                                                     options.maximum_step_attempts, options.maximum_rejected_attempts}};
    require_throws_with_message<std::invalid_argument>(
        [&] { (void)AxisymmetricEulerSteadySolver{built.mesh, invalid_history, gas, bc, options}; },
        "incompatible ScalarLUSGS history", "An accepted scalar update requires logical cache availability.");

    auto explicit_configuration{configuration};
    explicit_configuration.solver.cfl = .5;
    explicit_configuration.solver.method = EulerLocalSteadyMethod::ForwardEulerLocal;
    AxisymmetricEulerSteadySolver explicit_solver{built.mesh, field, gas, bc, explicit_configuration.solver};
    explicit_solver.iterate();
    const auto explicit_path{directory.path / "explicit.chk"};
    write_euler_checkpoint(explicit_path, explicit_configuration, explicit_solver.restart_state());
    require_throws_with_message<std::runtime_error>([&] { (void)read_euler_checkpoint(path, explicit_configuration); },
                                                    "incompatible solver kind",
                                                    "Explicit exact reader rejects scalar.");
    require_throws_with_message<std::runtime_error>([&] { (void)read_euler_checkpoint(explicit_path, configuration); },
                                                    "incompatible solver kind",
                                                    "Scalar exact reader rejects explicit.");
    const AxisymmetricEulerSteadySolver seeded_scalar{built.mesh, read_euler_initial_field(explicit_path, model), gas,
                                                      bc, options};
    const AxisymmetricEulerSteadySolver seeded_explicit{built.mesh, read_euler_initial_field(path, model), gas, bc,
                                                        explicit_configuration.solver};
    equal_fields(seeded_scalar.state(), explicit_solver.state());
    equal_fields(seeded_explicit.state(), snapshot.conservative);
    compare_local(seeded_scalar, AxisymmetricEulerSteadySolver{built.mesh, explicit_solver.state(), gas, bc, options});
    require(
        !seeded_explicit.restart_state().monitor.observed && seeded_explicit.diagnostics().iteration == 0 &&
            seeded_explicit.scalar_lusgs_workspace_bytes() == 0,
        "Switching methods through field initialization creates fresh history and no implicit storage for explicit.");
    require(read_bytes(path) == bytes, "Reading and rejecting a checkpoint must preserve its source file.");
}

void test_local_hllc_resume()
{
    using namespace cfd;
    Directory directory;
    const auto built{build_mesh(verification::make_euler_tube(4, 2))};
    const CaloricallyPerfectGas gas{1.4, 1};
    const auto bc{verification::euler_tube_conditions()};
    const EulerCheckpointModel model{built.mesh, gas, bc};
    ConservativeField field{built.mesh.cell_count(), gas.to_conservative({1, 0, 0, .4})};
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        const double speed{built.mesh.cell_centers()[cell].x < .5 ? -2.5 : 2.5};
        field.set_state(cell, gas.to_conservative({1, speed, 0, .4}));
    }
    const EulerLocalSteadyOptions options{.cfl = 1e-4,
                                          .maximum_iterations = 9,
                                          .check_interval = 3,
                                          .minimum_iterations = 9,
                                          .flux = {EulerNumericalFlux::Hllc, EulerHllcFallback::Rusanov}};
    const EulerLocalCheckpointConfiguration configuration{model, options};
    AxisymmetricEulerSteadySolver continuous{built.mesh, field, gas, bc, options};
    const auto first{continuous.iterate()};
    require(first.hllc && first.hllc->fallback.count == std::array<Index, 4>{0, 2, 0, 0},
            "Both diaphragm faces use the StarPressure fallback in the accepted update");
    for (Index step = 1; step < 5; ++step)
        continuous.iterate();
    const auto saved{continuous.restart_state()};
    require(saved.diagnostics.iteration == 5 && saved.diagnostics.observation_iteration == 3,
            "HLLC split occurs between observations");
    const auto path{directory.path / "hllc.chk"};
    write_euler_checkpoint(path, configuration, saved);
    const auto bytes{read_bytes(path)};
    require(bytes.starts_with("CFD_EULER_CHECKPOINT 2\nLOCAL_STEADY\n"), "HLLC reuses the v2 local solver kind");
    AxisymmetricEulerSteadySolver resumed{built.mesh, read_euler_checkpoint(path, configuration), gas, bc, options};
    compare_local(continuous, resumed);
    for (Index step = 5; step < options.maximum_iterations; ++step)
    {
        continuous.iterate();
        resumed.iterate();
        compare_local(continuous, resumed);
    }
    const auto complete{directory.path / "complete.chk"}, replay{directory.path / "replay.chk"};
    write_euler_checkpoint(complete, configuration, continuous.restart_state());
    write_euler_checkpoint(replay, configuration, resumed.restart_state());
    require(read_bytes(complete) == read_bytes(replay), "HLLC reproduction includes counter and monitor bytes");

    auto strict{configuration};
    strict.solver.flux.fallback = EulerHllcFallback::Reject;
    auto rusanov{configuration};
    rusanov.solver.flux = {};
    for (const auto *incompatible : {&strict, &rusanov})
    {
        require_throws_with_message<std::runtime_error>([&] { (void)read_euler_checkpoint(path, *incompatible); },
                                                        "incompatible numerical", "HLLC file identity mismatch");
        require_throws_with_message<std::invalid_argument>(
            [&] { const AxisymmetricEulerSteadySolver invalid{built.mesh, saved, gas, bc, incompatible->solver}; },
            "incompatible flux", "HLLC in-memory identity mismatch");
    }
    require(read_bytes(path) == bytes, "Refusing an exact continuation preserves the source file");

    AxisymmetricEulerSteadySolver plain{built.mesh, field, gas, bc, rusanov.solver};
    plain.iterate();
    const auto plain_path{directory.path / "rusanov.chk"};
    write_euler_checkpoint(plain_path, rusanov, plain.restart_state());

    AxisymmetricEulerSteadySolver seeded_hllc{built.mesh, read_euler_initial_field(plain_path, model), gas, bc,
                                              options};
    AxisymmetricEulerSteadySolver fresh_hllc{built.mesh, plain.state(), gas, bc, options};
    AxisymmetricEulerSteadySolver seeded_rusanov{built.mesh, read_euler_initial_field(path, model), gas, bc,
                                                 rusanov.solver};
    AxisymmetricEulerSteadySolver fresh_rusanov{built.mesh, saved.conservative, gas, bc, rusanov.solver};
    require(seeded_hllc.diagnostics().iteration == 0 && seeded_rusanov.diagnostics().iteration == 0,
            "Initialization starts from zero iterations in both directions");
    compare_local(seeded_hllc, fresh_hllc);
    compare_local(seeded_rusanov, fresh_rusanov);
    (void)seeded_hllc.observe();
    (void)fresh_hllc.observe();
    (void)seeded_rusanov.observe();
    (void)fresh_rusanov.observe();
    compare_local(seeded_hllc, fresh_hllc);
    compare_local(seeded_rusanov, fresh_rusanov);
}

void test_local_irs_resume()
{
    using namespace cfd;
    Directory directory;
    const auto built{build_mesh(verification::make_euler_tube(4, 4))};
    const CaloricallyPerfectGas gas{1.4, 1};
    const auto bc{verification::euler_tube_conditions()};
    const EulerCheckpointModel model{built.mesh, gas, bc};
    ConservativeField field{built.mesh.cell_count(), gas.to_conservative({1, .3, 0, 1})};
    field.density().front() = 1.05;
    EulerLocalSteadyOptions options{.maximum_iterations = 12,
                                    .check_interval = 3,
                                    .spatial_mode = EulerSpatialDiscretization::PolynomialParity,
                                    .positivity = EulerPositivity::ConservativeContraction,
                                    .residual_smoothing = {EulerResidualSmoothing::ImplicitJacobi, .25, 2}};
    options.minimum_iterations = options.maximum_iterations;
    const EulerLocalCheckpointConfiguration configuration{model, options};
    AxisymmetricEulerSteadySolver continuous{built.mesh, field, gas, bc, options};
    for (Index step = 0; step < 5; ++step)
        continuous.iterate();
    require(continuous.diagnostics().iteration == 5 && continuous.diagnostics().observation_iteration == 3,
            "IRS checkpoint split must be between two observations.");
    const auto snapshot{continuous.restart_state()};
    const auto path{directory.path / "irs.chk"};
    write_euler_checkpoint(path, configuration, snapshot);
    const auto bytes{read_bytes(path)};
    require(bytes.starts_with("CFD_EULER_CHECKPOINT 2\nLOCAL_STEADY\n") &&
                bytes.find("IRS-Jacobi-1") != std::string::npos,
            "IRS must have explicit identity in the v2 numerical block.");
    const auto decoded{read_euler_checkpoint(path, configuration)};
    AxisymmetricEulerSteadySolver resumed{built.mesh, decoded, gas, bc, options};
    compare_local(continuous, resumed);
    while (continuous.diagnostics().status == EulerLocalSteadyStatus::Running)
    {
        continuous.iterate();
        resumed.iterate();
        compare_local(continuous, resumed);
    }
    require(resumed.diagnostics().iteration == options.maximum_iterations, "IRS replay must reach the same limit.");

    for (const auto change :
         {EulerResidualSmoothingOptions{}, EulerResidualSmoothingOptions{EulerResidualSmoothing::ImplicitJacobi, .5, 2},
          EulerResidualSmoothingOptions{EulerResidualSmoothing::ImplicitJacobi, .25, 4}})
    {
        auto incompatible{configuration};
        incompatible.solver.residual_smoothing = change;
        require_throws_with_message<std::runtime_error>([&] { (void)read_euler_checkpoint(path, incompatible); },
                                                        "incompatible numerical", "IRS file identity mismatch.");
        require_throws_with_message<std::invalid_argument>(
            [&] { const AxisymmetricEulerSteadySolver invalid{built.mesh, snapshot, gas, bc, incompatible.solver}; },
            "incompatible residual smoothing", "IRS in-memory identity mismatch.");
    }
    require(read_bytes(path) == bytes, "An incompatible exact restart must preserve its source file.");

    auto off{configuration};
    off.solver.residual_smoothing = {};
    const auto plain_path{directory.path / "plain.chk"};
    const AxisymmetricEulerSteadySolver plain{built.mesh, field, gas, bc, off.solver};
    write_euler_checkpoint(plain_path, off, plain.restart_state());
    require(read_bytes(plain_path).find("IRS-Jacobi-1") == std::string::npos, "Historical v2 identity has no IRS tag.");
    require_throws_with_message<std::runtime_error>([&] { (void)read_euler_checkpoint(plain_path, configuration); },
                                                    "incompatible numerical", "IRS cannot resume an unfiltered solve.");
    const AxisymmetricEulerSteadySolver seeded_on{built.mesh, read_euler_initial_field(plain_path, model), gas, bc,
                                                  options};
    const AxisymmetricEulerSteadySolver seeded_off{built.mesh, read_euler_initial_field(path, model), gas, bc,
                                                   off.solver};
    equal_fields(seeded_on.state(), field);
    equal_fields(seeded_off.state(), snapshot.conservative);
    require(!seeded_on.restart_state().monitor.observed && !seeded_off.restart_state().monitor.observed &&
                seeded_on.diagnostics().iteration == 0 && seeded_off.diagnostics().iteration == 0,
            "Initialization in either direction must start a fresh monitor.");
}

void test_transient_experimental_resume()
{
    using namespace cfd;
    Directory directory;
    const auto built{build_mesh(verification::make_euler_tube(6, 4))};
    const CaloricallyPerfectGas gas{1.4, 1};
    const auto bc{verification::euler_tube_conditions()};
    const EulerCheckpointModel model{built.mesh, gas, bc};
    const auto &mesh{built.mesh};
    using Flux = EulerNumericalFlux;
    using Fallback = EulerHllcFallback;
    using Time = EulerTimeIntegrator;
    const EulerFluxOptions ausm{Flux::AusmPlusUp, Fallback::Reject, EulerAusmPlusUpOptions{.4}};
    const std::array cases{std::pair{EulerFluxOptions{Flux::Rusanov}, Time::SspRk2},
                           std::pair{EulerFluxOptions{Flux::Hllc, Fallback::Rusanov}, Time::SspRk2},
                           std::pair{EulerFluxOptions{Flux::Hlle}, Time::ForwardEuler},
                           std::pair{EulerFluxOptions{Flux::Hlle}, Time::SspRk2},
                           std::pair{EulerFluxOptions{Flux::Slau2}, Time::ForwardEuler},
                           std::pair{EulerFluxOptions{Flux::Slau2}, Time::SspRk2},
                           std::pair{ausm, Time::ForwardEuler},
                           std::pair{ausm, Time::SspRk2},
                           std::pair{EulerFluxOptions{Flux::Hllc, Fallback::Hlle}, Time::SspRk2}};
    for (const auto &[flux, time] : cases)
    {
        const bool hllc{flux.method == Flux::Hllc};
        ConservativeField field{mesh.cell_count()};
        for (Index cell = 0; cell < field.size(); ++cell)
        {
            const auto x{mesh.cell_centers()[cell].x};
            auto state{PrimitiveState{1 + .1 * x, .2, 0, 1}};
            if (hllc)
                state = x < .5                            ? PrimitiveState{1, -2.5, 0, .4}
                        : flux.fallback == Fallback::Hlle ? PrimitiveState{.7, 1.9, 0, .3}
                                                          : PrimitiveState{1, 2.5, 0, .4};
            field.set_state(cell, gas.to_conservative(state));
        }
        AxisymmetricEulerOptions options{.maximum_steps = 30,
                                         .time_integrator = time,
                                         .spatial_mode = EulerSpatialDiscretization::PolynomialParity,
                                         .positivity = EulerPositivity::ConservativeContraction,
                                         .flux = flux,
                                         .collect_hllc_fallback_points = hllc};
        options.limiter.method = ReconstructionLimiter::NishikawaR3;
        const std::vector<EulerIntegralQuantities> forcing{hllc ? 0U : field.size(), {1e-6, -2e-6, 3e-6, 4e-6}};
        const EulerSteadyOptions monitor_options{
            .check_interval = 2, .minimum_steps = 10, .maximum_steps = 30, .maximum_time = .02};
        const EulerTransientCheckpointConfiguration config{model, options, monitor_options, forcing,
                                                           "paired transient"};
        AxisymmetricEulerSolver continuous{mesh, field, gas, bc, options, forcing};
        EulerSteadyMonitor observer{continuous, monitor_options};
        (void)observer.observe();
        constexpr double dt{.0001};
        EulerCheckpointHistory history{.initial = continuous.diagnostics().integrals, .output_times = {3 * dt, 6 * dt}};
        const auto run_step = [=](AxisymmetricEulerSolver &solver, EulerSteadyMonitor &monitor,
                                  EulerCheckpointHistory &h, const Index k) {
            const auto &d{solver.step(static_cast<double>(k) * dt)};
            const auto rate{solver.additional_source_rate()};
            const std::array rates{d.boundary_outflow_rate.mass, d.boundary_outflow_rate.momentum_x,
                                   d.boundary_outflow_rate.momentum_r, d.boundary_outflow_rate.energy};
            const std::array added{rate.mass, rate.momentum_x, rate.momentum_r, rate.energy};
            for (Index eq = 0; eq < rates.size(); ++eq)
            {
                h.integrated_boundary.at(eq) += static_cast<long double>(d.time_step) * rates.at(eq);
                h.integrated_additional.at(eq) += static_cast<long double>(d.time_step) * added.at(eq);
            }
            h.integrated_source += static_cast<long double>(d.time_step) * d.radial_pressure_source_rate;
            h.cumulative_positivity.accumulate(d.positivity);
            h.cumulative_hllc_fallback.accumulate(d.hllc_fallback);
            if (h.next_output < h.output_times.size() && h.output_times.at(h.next_output) == d.time)
                ++h.next_output;
            if (monitor.needs_observation())
                (void)monitor.observe();
        };
        for (Index k = 1; k <= 3; ++k)
            run_step(continuous, observer, history, k);
        require(!hllc || (!continuous.hllc_fallback_points(0).empty() && !continuous.hllc_fallback_points(1).empty()),
                "The HLLC fixture must actually exercise both fallback stages.");
        const auto label{std::to_string(static_cast<unsigned>(flux.method)) + "-" +
                         std::to_string(static_cast<unsigned>(flux.fallback)) + "-" +
                         std::to_string(static_cast<unsigned>(time))};
        const auto path{directory.path / (label + ".chk")};
        write_euler_checkpoint(path, config, {continuous.restart_state(), observer.restart_state(), history});
        if (flux.method == Flux::Rusanov)
        {
            auto unqualified{config};
            unqualified.solver.limiter.method = ReconstructionLimiter::Venkatakrishnan;
            const auto rejected{directory.path / "experimental-venkat.chk"};
            require_throws_with_message<std::invalid_argument>(
                [&] {
                    write_euler_checkpoint(rejected, unqualified,
                                           {continuous.restart_state(), observer.restart_state(), history});
                },
                "experimental Venkatakrishnan", "The verification-only limiter must not create v2 checkpoints.");
            require(!std::filesystem::exists(rejected), "An unsupported limiter published a checkpoint.");
        }

        if (flux.method == Flux::Rusanov)
        {
            auto invalid{observer.restart_state()};
            auto previous{invalid.previous.state(0)};
            previous.total_energy_density = 0;
            invalid.previous.set_state(0, previous);
            require_throws<std::runtime_error>(
                [&] {
                    write_euler_checkpoint(path, config, {continuous.restart_state(), invalid, history},
                                           EulerCheckpointPublication::Replace);
                },
                "Reject an inadmissible previous observation before replacing the checkpoint.");
        }
        const auto snapshot{read_euler_checkpoint(path, config)};
        if (!snapshot.monitor || !snapshot.history)
            throw std::runtime_error("Campaign data must survive.");
        require(snapshot.solver.diagnostics == continuous.diagnostics() && *snapshot.history == history &&
                    snapshot.solver.fallback_points == continuous.restart_state().fallback_points,
                "The accepted transient diagnostics and ledger must survive.");
        AxisymmetricEulerSolver restarted{mesh, snapshot.solver, gas, bc, options, forcing};
        EulerSteadyMonitor resumed{restarted, monitor_options, snapshot.monitor.value()};
        auto resumed_history{snapshot.history.value()};
        for (Index k = 4; k <= 8; ++k)
        {
            run_step(continuous, observer, history, k);
            run_step(restarted, resumed, resumed_history, k);
            equal_fields(continuous.state(), restarted.state());
            require(continuous.diagnostics() == restarted.diagnostics() &&
                        continuous.restart_state().fallback_points == restarted.restart_state().fallback_points &&
                        resumed_history == history,
                    "Physical history must remain identical after replay.");
            const auto a{observer.restart_state()}, b{resumed.restart_state()};
            equal_fields(a.previous, b.previous);
            require(a.last.temporal == b.last.temporal &&
                        a.last.current.absolute_residual == b.last.current.absolute_residual &&
                        a.last.normalized_residual == b.last.normalized_residual &&
                        a.last.field_change == b.last.field_change &&
                        a.last.current.mass_flow_in == b.last.current.mass_flow_in &&
                        a.last.current.mass_flow_out == b.last.current.mass_flow_out &&
                        a.last.mass_flow_change == b.last.mass_flow_change &&
                        a.last.mass_flow_relative_imbalance == b.last.mass_flow_relative_imbalance &&
                        a.last.status == b.last.status && a.observed == b.observed &&
                        a.stable_checks == b.stable_checks,
                    "The transient observable and its convergence history must also match.");
        }
        const auto full_path{directory.path / (label + "-full.chk")};
        const auto resumed_path{directory.path / (label + "-resumed.chk")};
        write_euler_checkpoint(full_path, config, {continuous.restart_state(), observer.restart_state(), history});
        write_euler_checkpoint(resumed_path, config,
                               {restarted.restart_state(), resumed.restart_state(), resumed_history});
        require(read_bytes(full_path) == read_bytes(resumed_path),
                "Transient split and uninterrupted checkpoint bytes must match.");
        if (flux.method == Flux::Slau2 || flux.method == Flux::AusmPlusUp)
        {
            const auto reject = [&](const AxisymmetricEulerOptions &changed) {
                auto incompatible{config};
                incompatible.solver = changed;
                require_throws_with_message<std::runtime_error>(
                    [&] { (void)read_euler_checkpoint(path, incompatible); }, "incompatible numerical",
                    "The checkpoint fixes the transient numerical identity");
            };
            const auto check_seed = [&](const auto &from, const ConservativeField &means,
                                        const AxisymmetricEulerOptions &next) {
                AxisymmetricEulerSolver initialized{mesh,   read_euler_initial_field(from, model), gas, bc, next,
                                                    forcing};
                AxisymmetricEulerSolver fresh{mesh, means, gas, bc, next, forcing};
                equal_fields(initialized.state(), fresh.state());
                require(initialized.diagnostics().accepted_steps == 0 && initialized.diagnostics().time == 0 &&
                            initialized.evaluate_steady_residual().absolute_residual ==
                                fresh.evaluate_steady_residual().absolute_residual,
                        "Initialization from another flux only transfers the means");
            };
            auto changed{options};
            changed.positivity = EulerPositivity::None;
            reject(changed);
            changed = options;
            changed.limiter.method = ReconstructionLimiter::None;
            reject(changed);
            changed = options;
            changed.spatial_mode = EulerSpatialDiscretization::Linear;
            reject(changed);
            changed = options;
            changed.time_integrator = time == Time::ForwardEuler ? Time::SspRk2 : Time::ForwardEuler;
            reject(changed);
            changed = options;
            changed.cfl *= .5;
            reject(changed);
            if (flux.method == Flux::AusmPlusUp)
            {
                changed = options;
                changed.flux.ausm_plus_up->reference_mach *= .5;
                reject(changed);
                require_throws<std::invalid_argument>(
                    [&] { (void)AxisymmetricEulerSolver{mesh, snapshot.solver, gas, bc, changed, forcing}; },
                    "In-memory transient restart also fixes the reference Mach");
                check_seed(path, snapshot.solver.conservative, changed);
                changed = options;
                changed.flux.ausm_plus_up->pressure_diffusion *= .5;
                reject(changed);
                changed = options;
                changed.flux.ausm_plus_up->velocity_diffusion *= .5;
                reject(changed);
                require(read_bytes(path).find("AUSMPlusUp-Liou-1") != std::string::npos,
                        "The checkpoint carries the AUSM+-up formulation tag");
            }
            for (const auto historical : {Flux::Rusanov, Flux::Hllc, Flux::Hlle, Flux::Slau2})
            {
                if (historical == flux.method)
                    continue;
                changed = options;
                changed.flux = {historical};
                reject(changed);
                auto other{config};
                other.solver = changed;
                other.monitor.reset();
                const auto historical_path{
                    directory.path / (label + "-seed-" + std::to_string(static_cast<unsigned>(historical)) + ".chk")};
                AxisymmetricEulerSolver origin{mesh, field, gas, bc, changed, forcing};
                (void)origin.step(dt);
                write_euler_checkpoint(historical_path, other, {origin.restart_state()});
                require_throws_with_message<std::runtime_error>(
                    [&] { (void)read_euler_checkpoint(historical_path, config); }, "incompatible numerical",
                    "Resume between different fluxes must fail");
                check_seed(path, snapshot.solver.conservative, changed);
                check_seed(historical_path, origin.state(), options);
            }
        }
        if (flux.fallback == Fallback::Hlle)
        {
            auto incompatible{config};
            incompatible.solver.flux.fallback = Fallback::Rusanov;
            require_throws_with_message<std::runtime_error>(
                [&] { (void)read_euler_checkpoint(path, incompatible); }, "incompatible numerical settings",
                "Exact continuation cannot change the active HLLC fallback");
            const auto imported{read_euler_initial_field(path, model)};
            AxisymmetricEulerSolver seeded{mesh, imported, gas, bc, incompatible.solver};
            AxisymmetricEulerSolver fresh{mesh, snapshot.solver.conservative, gas, bc, incompatible.solver};
            require(seeded.diagnostics().accepted_steps == 0 && seeded.evaluate_steady_residual().absolute_residual ==
                                                                    fresh.evaluate_steady_residual().absolute_residual,
                    "Initialization reassembles using the new fallback policy");
        }
    }
}

void test_transient_restart_and_initialization()
{
    using namespace cfd;
    Directory directory;
    const auto built{build_mesh(verification::make_euler_tube(4, 4))};
    const auto &mesh{built.mesh};
    const CaloricallyPerfectGas gas{1.4, 1};
    const auto bc{verification::euler_tube_conditions()};
    const EulerCheckpointModel model{mesh, gas, bc};
    ConservativeField field{mesh.cell_count()};
    for (Index cell = 0; cell < field.size(); ++cell)
        field.set_state(cell, gas.to_conservative({1 + .1 * mesh.cell_centers()[cell].x, .2, 0, 1}));
    const AxisymmetricEulerOptions controls{.spatial_mode = EulerSpatialDiscretization::Linear,
                                            .limiter = {.method = ReconstructionLimiter::NishikawaR3}};
    const EulerTransientCheckpointConfiguration config{model, controls};
    AxisymmetricEulerSolver continuous{mesh, field, gas, bc, controls};
    const auto accepted{continuous.step(.001)};
    const auto saved{continuous.restart_state()};
    const auto path{directory.path / "transient.chk"};
    write_euler_checkpoint(path, config, {saved});
    const auto bytes{read_bytes(path)};

    const auto reject = [&](const AxisymmetricEulerOptions changed) {
        require_throws_with_message<std::runtime_error>(
            [&] { (void)read_euler_checkpoint(path, EulerTransientCheckpointConfiguration{model, changed}); },
            "incompatible numerical settings", "Exact file restart must preserve its numerical settings.");
    };
    auto changed{controls};
    changed.time_integrator = EulerTimeIntegrator::SspRk2;
    reject(changed);
    changed = controls;
    changed.limiter.method = ReconstructionLimiter::None;
    reject(changed);
    changed = controls;
    changed.spatial_mode = EulerSpatialDiscretization::PolynomialParity;
    reject(changed);
    changed = controls;
    changed.flux.method = EulerNumericalFlux::Slau2;
    reject(changed);
    for (const auto flux : {EulerFluxOptions{EulerNumericalFlux::Hlle},
                            EulerFluxOptions{EulerNumericalFlux::Hllc, EulerHllcFallback::Hlle}})
    {
        changed = controls;
        changed.flux = flux;
        const EulerTransientCheckpointConfiguration experimental{model, changed};
        reject(changed);
        require_throws_with_message<std::invalid_argument>(
            [&] { write_euler_checkpoint(path, experimental, {saved}, EulerCheckpointPublication::Replace); },
            "incompatible flux or fallback policy", "An exact write cannot relabel a saved trajectory.");
        const AxisymmetricEulerSolver hlle_seed{mesh, read_euler_initial_field(path, model), gas, bc, changed};
        equal_fields(hlle_seed.state(), saved.conservative);
    }
    const EulerCheckpointConfiguration legacy{mesh, gas, bc, {}, {}, {}};
    require_throws_with_message<std::runtime_error>([&] { (void)read_euler_checkpoint(path, legacy); },
                                                    "unknown version", "The v1 reader must reject a v2 file.");
    require(read_bytes(path) == bytes, "Rejected exact reads must preserve the checkpoint bytes.");

    changed = {.time_integrator = EulerTimeIntegrator::SspRk2};
    const auto seed{read_euler_initial_field(path, model)};
    AxisymmetricEulerSolver initialized{mesh, seed, gas, bc, changed};
    equal_fields(initialized.state(), saved.conservative);
    const auto &start{initialized.diagnostics()};
    require(start.time == 0 && start.time_step == 0 && start.accepted_steps == 0 && start.rejected_steps == 0,
            "Initializing with new methods must start a new time history.");

    const auto restored{read_euler_checkpoint(path, config)};
    AxisymmetricEulerSolver resumed{mesh, restored.solver, gas, bc, controls};
    equal_fields(resumed.state(), saved.conservative);
    require(resumed.diagnostics() == accepted, "Exact continuation must keep the original diagnostics.");
    require(resumed.step(.002) == continuous.step(.002), "The v2 restart must reproduce the next Forward Euler step.");
    equal_fields(resumed.state(), continuous.state());
}

void test_flux_failure_checkpoint(const cfd::EulerFluxOptions flux, const cfd::EulerLocalSteadyFailure failure)
{
    using namespace cfd;
    Directory directory;
    auto tube{verification::make_euler_tube(3, 1)};
    for (auto &point : tube.nodes)
        point.y *= .1;
    const auto built{build_mesh(std::move(tube))};
    const auto &mesh{built.mesh};
    const auto bc{verification::euler_tube_conditions()};
    const CaloricallyPerfectGas gas{1.4, 287};
    const EulerCheckpointModel model{mesh, gas, bc};
    const ConservativeField rest{mesh.cell_count(), gas.to_conservative({1e300, 0, 0, 1e300})};
    EulerLocalSteadyOptions options{.cfl = .5, .maximum_step_attempts = 1, .flux = flux};
    AxisymmetricEulerSolver spectrum{mesh, rest, gas, bc, {.flux = options.flux}};
    const double scale{spectrum.evaluate_cfl().cell_wave_sums[1] / options.cfl};
    const std::array sources{EulerIntegralQuantities{}, EulerIntegralQuantities{0, scale * 6e302, 0, scale * 6e305},
                             EulerIntegralQuantities{}};
    const EulerLocalCheckpointConfiguration configuration{model, options, {}, sources};
    AxisymmetricEulerSteadySolver original{mesh, rest, gas, bc, options, {}, sources};
    const auto failed{original.iterate()};
    require(failed.status == EulerLocalSteadyStatus::NumericalFailure && failed.iteration == 0 &&
                failed.rejected_attempts == 1 && failed.failure == failure,
            "An actual flux model failure must leave the accepted state and a terminal diagnostic");
    const auto path{directory.path / "failed.chk"};
    write_euler_checkpoint(path, configuration, original.restart_state());
    AxisymmetricEulerSteadySolver restored{mesh,   read_euler_checkpoint(path, configuration), gas, bc, options, {},
                                           sources};
    require(restored.iterate() == failed, "A restored model failure stays terminal");
    equal_fields(restored.state(), rest);
    compare_local(original, restored);

    if (flux.method == EulerNumericalFlux::AusmPlusUp)
    {
        options.maximum_step_attempts = 8;
        const EulerLocalCheckpointConfiguration retry_config{model, options, {}, sources};
        AxisymmetricEulerSteadySolver continuous{mesh, rest, gas, bc, options, {}, sources};
        const auto accepted{continuous.iterate()};
        require(accepted.iteration == 1 && accepted.rejected_attempts > 0 && accepted.step_scale < 1,
                "The resumed run must have a rejected candidate in its history");
        const auto split{directory.path / "split.chk"};
        write_euler_checkpoint(split, retry_config, continuous.restart_state());
        AxisymmetricEulerSteadySolver resumed{mesh,   read_euler_checkpoint(split, retry_config), gas, bc, options, {},
                                              sources};
        compare_local(continuous, resumed);
        (void)continuous.iterate();
        (void)resumed.iterate();
        compare_local(continuous, resumed);
        const auto full{directory.path / "full.chk"}, replay{directory.path / "replay.chk"};
        write_euler_checkpoint(full, retry_config, continuous.restart_state());
        write_euler_checkpoint(replay, retry_config, resumed.restart_state());
        require(read_bytes(full) == read_bytes(replay), "Recovered and resumed AUSM+-up checkpoint bytes must match.");
    }
}

std::size_t next_line(const std::string &text, const std::size_t start)
{
    const auto end{text.find('\n', start)};
    require(end != std::string::npos, "Malformed test payload.");
    return end + 1;
}

void test_continuation_io_failures()
{
    using namespace cfd;
    Directory directory;
    const auto built{build_mesh(verification::make_euler_tube(4, 4))};
    const auto other{build_mesh(verification::make_euler_tube(8, 2))};
    const CaloricallyPerfectGas gas{1.4, 1};
    const auto bc{verification::euler_tube_conditions()};
    const EulerCheckpointModel model{built.mesh, gas, bc};
    const ConservativeField initial{built.mesh.cell_count(), gas.to_conservative({1., .3, 0., 1.})};
    const std::vector<EulerIntegralQuantities> sources{initial.size(), {1e-5, 0, 0, 0}};
    const EulerLocalSteadyOptions options{.spatial_mode = EulerSpatialDiscretization::PolynomialParity};
    const EulerLocalCheckpointConfiguration config{model, options, {}, sources, "different context guards"};
    AxisymmetricEulerSteadySolver solver{built.mesh, initial, gas, bc, options, {}, sources};
    solver.iterate();
    const auto good{directory.path / "latest.chk"};
    const auto state{solver.restart_state()};
    write_euler_checkpoint(good, config, state);
    const auto bytes{read_bytes(good)};
    require_throws<std::runtime_error>([&] { write_euler_checkpoint(good, config, state); },
                                       "Default publication must preserve an existing file.");
    const auto staging{std::filesystem::path{good.string() + ".pending"}};
    std::filesystem::create_directory(staging);
    require_throws<std::runtime_error>(
        [&] { write_euler_checkpoint(good, config, state, EulerCheckpointPublication::Replace); },
        "Failed staging must preserve the latest checkpoint.");
    require(read_bytes(good) == bytes, "Failed atomic publication damaged previous bytes.");
    auto invalid{state};
    invalid.monitor.window_checks = options.stagnation_checks;
    require_throws<std::invalid_argument>(
        [&] { write_euler_checkpoint(good, config, invalid, EulerCheckpointPublication::Replace); },
        "Reject corrupt monitor counters before writing.");
    invalid.monitor = state.monitor;
    invalid.diagnostics.status = static_cast<EulerLocalSteadyStatus>(255);
    require_throws<std::invalid_argument>(
        [&] { write_euler_checkpoint(good, config, invalid, EulerCheckpointPublication::Replace); },
        "Reject an invalid terminal status before writing.");
    require(read_bytes(good) == bytes, "Invalid replacement damaged previous bytes.");
    require_throws<std::filesystem::filesystem_error>(
        [&] { write_euler_checkpoint(directory.path / "absent" / "state.chk", config, state); },
        "An unavailable output directory must fail explicitly.");
    require_throws<std::runtime_error>([&] { (void)read_euler_checkpoint(directory.path / "absent.chk", config); },
                                       "A missing input must fail explicitly.");

    auto changed{config};
    changed.solver.cfl *= 2;
    require_throws_with_message<std::runtime_error>([&] { (void)read_euler_checkpoint(good, changed); },
                                                    "incompatible numerical", "Reject changed CFL.");
    changed = config;
    std::vector<EulerIntegralQuantities> different{sources};
    different.front().momentum_r = 1e-6;
    changed.additional_cell_sources = different;
    require_throws_with_message<std::runtime_error>([&] { (void)read_euler_checkpoint(good, changed); },
                                                    "incompatible numerical", "Reject changed integrated forcing.");
    const EulerCheckpointModel wrong_mesh{other.mesh, gas, bc};
    require_throws_with_message<std::runtime_error>([&] { (void)read_euler_initial_field(good, wrong_mesh); },
                                                    "incompatible", "Reject a changed mesh even with the same cells.");

    const auto broken{directory.path / "broken.chk"};
    const auto payload{bytes.substr(0, bytes.rfind("FNV1A64 "))};
    const auto write_raw = [&](const std::string_view text) {
        std::ofstream out{broken, std::ios::binary};
        out << text;
    };
    write_raw(bytes.substr(0, bytes.size() - 13));
    require_throws<std::runtime_error>([&] { (void)read_euler_checkpoint(broken, config); }, "Reject truncated files.");
    auto edit{bytes};
    edit.at(0) = 'X';
    write_raw(edit);
    require_throws_with_message<std::runtime_error>([&] { (void)read_euler_checkpoint(broken, config); }, "checksum",
                                                    "Reject corruption.");
    edit = payload;
    edit.at(edit.find('\n') - 1) = '9';
    write_checked_payload(broken, edit);
    require_throws_with_message<std::runtime_error>([&] { (void)read_euler_checkpoint(broken, config); },
                                                    "unknown version", "Reject even when the new checksum matches.");

    auto block{next_line(payload, next_line(payload, 0))};
    for (int k = 0; k < 2; ++k)
    {
        const auto start{next_line(payload, block)};
        block = start + std::stoul(payload.substr(block, start - block));
    }
    const auto first_value{next_line(payload, block)};
    edit = payload;
    edit.replace(block, first_value - block, "18446744073709551616000\n");
    write_checked_payload(broken, edit);
    require_throws_with_message<std::runtime_error>([&] { (void)read_euler_checkpoint(broken, config); },
                                                    "invalid scalar", "Reject overflowing lengths before allocation.");
    for (const auto replacement : {"nan", "-1"})
    {
        edit = payload;
        edit.replace(first_value, payload.find(' ', first_value) - first_value, replacement);
        write_checked_payload(broken, edit);
        require_throws<std::runtime_error>([&] { (void)read_euler_initial_field(broken, model); },
                                           "The seed reader must reject nonfinite/inadmissible means.");
        require_throws<std::runtime_error>([&] { (void)read_euler_checkpoint(broken, config); },
                                           "The restart reader must reject nonfinite/inadmissible means.");
    }
}
} // namespace

int main()
{
    int failures{};
    failures += cfd::test::run_test("exact 100 vs 50+checkpoint+50, integrity and compatibility",
                                    test_continuous_and_checkpointed_are_identical);
    failures += cfd::test::run_test("initial and terminal restart history", test_terminal_and_initial_monitor_states);
    failures += cfd::test::run_test("rejections, tiny values and converged history",
                                    test_rejections_tiny_states_and_converged_history);
    failures += cfd::test::run_test("version 2 local decisions and stagnation history", test_local_resume);
    failures += cfd::test::run_test("version 2 Scalar LU-SGS continuation", test_local_scalar_lusgs_resume);
    failures +=
        cfd::test::run_test("version 2 stationary HLLC continuation and initialization", test_local_hllc_resume);
    failures += cfd::test::run_test("version 2 IRS continuation and initialization", test_local_irs_resume);
    failures +=
        cfd::test::run_test("version 2 reconstructed transient flux continuation", test_transient_experimental_resume);
    failures += cfd::test::run_test("version 2 Forward Euler continuation and explicit initialization",
                                    test_transient_restart_and_initialization);
    failures += cfd::test::run_test("version 2 SLAU2 terminal failure retains the accepted state", [] {
        test_flux_failure_checkpoint({cfd::EulerNumericalFlux::Slau2}, cfd::EulerLocalSteadyFailure::Slau2Model);
    });
    failures += cfd::test::run_test("version 2 AUSM+-up terminal failures and recoverable rejects", [] {
        test_flux_failure_checkpoint(
            {cfd::EulerNumericalFlux::AusmPlusUp, cfd::EulerHllcFallback::Reject, cfd::EulerAusmPlusUpOptions{.4}},
            cfd::EulerLocalSteadyFailure::AusmPlusUpModel);
    });
    failures +=
        cfd::test::run_test("version 2 malformed inputs and transactional output", test_continuation_io_failures);
    return cfd::test::finish_tests(failures, "Euler checkpoint");
}
