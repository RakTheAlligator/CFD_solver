#include "support/EulerCDVDiagnostics.hpp"
#include "support/EulerCDVReference.hpp"
#include "support/EulerLuSgsSteady.hpp"

#include <algorithm>
#include <charconv>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <optional>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <vector>

namespace
{
using namespace cfd;
using namespace cfd::verification;
using namespace cfd::verification::cdv;
using namespace cfd::verification::lusgs;
using Clock = std::chrono::steady_clock;

template <typename Number> Number parse_number(const std::string_view text)
{
    Number value{};
    const auto [end, error]{std::from_chars(text.data(), text.data() + text.size(), value)};
    if (error != std::errc{} || end != text.data() + text.size() || !std::isfinite(value))
        throw std::invalid_argument("Expected a finite number.");
    return value;
}

double elapsed(const Clock::time_point start)
{
    return std::chrono::duration<double>(Clock::now() - start).count();
}

template <typename Range> void emit(const Range &values)
{
    for (const auto value : values)
        std::cout << ',' << value;
}

void emit_flow(const double x, const Flow &q)
{
    std::cout << "reference," << x << ',' << q.mach << ',' << q.pressure << ',' << q.temperature << ',' << q.density
              << ',' << q.velocity << ',' << q.total_pressure << ',' << area(x) * q.density * q.velocity << '\n';
}

void emit_reference(const Reference &reference, const std::span<char *const> positions)
{
    std::cout << "reference_mdot," << reference.mass_flow() << '\n';
    const auto &shock{reference.shock()};
    if (shock)
        std::cout << "shock," << shock->x << ',' << shock->upstream.mach << ',' << shock->downstream.mach << ','
                  << shock->upstream.pressure << ',' << shock->downstream.pressure << ','
                  << shock->downstream.total_pressure << '\n';
    if (!positions.empty())
    {
        for (const auto *position : positions)
        {
            const double x{parse_number<double>(position)};
            emit_flow(x, reference.at(x));
        }
        return;
    }
    constexpr Index intervals{200};
    for (Index i = 0; i <= intervals; ++i)
    {
        const double x{axial_node(i, intervals)};
        if (shock && i > 0 && axial_node(i - 1, intervals) < shock->x && shock->x <= x)
        {
            emit_flow(shock->x, shock->upstream);
            emit_flow(shock->x, shock->downstream);
        }
        emit_flow(x, reference.at(x));
    }
}

void emit_mesh(const Mesh &mesh)
{
    const AxisymmetricGeometry geometry{mesh};
    for (Index i = 0; i < mesh.nodes().size(); ++i)
    {
        const auto [x, r]{mesh.nodes()[i]};
        std::cout << "node," << i << ',' << x << ',' << r << '\n';
    }
    const auto offsets{mesh.cell_node_offsets()};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        std::cout << "mesh_cell," << cell << ',' << geometry.cell_volumes()[cell];
        emit(mesh.cell_nodes().subspan(offsets[cell], offsets[cell + 1] - offsets[cell]));
        std::cout << '\n';
    }
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto &f{mesh.faces()[face]};
        const auto a{mesh.face_adjacencies()[face]};
        const auto s{geometry.face_area_vectors()[face]};
        std::cout << "mesh_face," << face << ',' << f.node_ids[0] << ',' << f.node_ids[1] << ',' << a.owner << ','
                  << a.neighbor << ',' << mesh.face_boundary_ids()[face] << ',' << s.x << ',' << s.y << '\n';
    }
}

void emit_history(const EulerLocalSteadyResult &r, const double seconds)
{
    std::cout << "history," << r.observation_iteration << ',' << seconds;
    emit(r.maximum_cell_residual);
    emit(r.normalized_residual);
    emit(r.stationary_balance);
    std::cout << ',' << r.mass_flow_in << ',' << r.mass_flow_out << ',' << r.flow_change << '\n';
}

ConservativeField import_means(const Mesh &mesh, const Index nx, const char *path)
{
    std::ifstream input{path};
    if (!input)
        throw std::invalid_argument("Unable to read archived CDV CSV.");
    const AxisymmetricGeometry geometry{mesh};
    ConservativeField field{mesh.cell_count()};
    std::vector<bool> seen(mesh.cell_count());
    Index count{};
    for (std::string line; std::getline(input, line);)
    {
        if (!line.starts_with("cell,"))
            continue;
        std::vector<std::string> columns;
        std::istringstream row{line};
        for (std::string value; std::getline(row, value, ',');)
            columns.push_back(value);
        const auto id{parse_number<Index>(columns.at(1))};
        if (id >= mesh.cell_count() || seen[id] || parse_number<Index>(columns.at(2)) != id % nx ||
            parse_number<Index>(columns.at(3)) != id / nx)
            throw std::invalid_argument("Archived CDV cell numbering does not match.");
        const auto [x, r]{mesh.cell_centers()[id]};
        if (parse_number<double>(columns.at(4)) != x || parse_number<double>(columns.at(5)) != r ||
            parse_number<double>(columns.at(6)) != geometry.cell_volumes()[id])
            throw std::invalid_argument("Archived CDV mesh centers and volumes must match exactly.");
        field.set_state(id, {parse_number<double>(columns.at(7)), parse_number<double>(columns.at(8)),
                             parse_number<double>(columns.at(9)), parse_number<double>(columns.at(10))});
        seen[id] = true;
        ++count;
    }
    if (input.bad() || count != mesh.cell_count())
        throw std::invalid_argument("Archived CDV field is incomplete.");
    return field;
}

int solve(const std::span<char *const> args)
{
    if (args.size() < 8)
        throw std::invalid_argument(
            "Usage: cfd_axisymmetric_euler_cdv solve 89|16|75 NX NR A|B|C|D CFL uniform|quasi1d STEPS WALL [strict] "
            "[--flux rusanov|hllc|hlle|slau2|ausm-plus-up] [--ausm-reference-mach M] "
            "[--hllc-fallback reject|rusanov|hlle] [--profile-interior-flux on|off] "
            "[--limiter none|nishikawa-r3] [--seed-csv FILE]");
    const auto regime{parse_regime(args[0])};
    const auto nx{parse_number<Index>(args[1])}, nr{parse_number<Index>(args[2])};
    const std::string_view method{args[3]}, initialization{args[5]};
    const bool parity{method == "C" || method == "D"};
    if (!parity && method != "A" && method != "B")
        throw std::invalid_argument("Expected scheme A, B, C or D.");
    if (initialization != "uniform" && initialization != "quasi1d")
        throw std::invalid_argument("Expected uniform or quasi1d initialization.");
    const bool strict{args.size() > 8 && std::string_view{args[8]} == "strict"};
    const auto switches{args.subspan(strict ? 9 : 8)};
    if (switches.size() % 2 != 0)
        throw std::invalid_argument("Each CDV switch requires a value.");
    std::optional<ReconstructionLimiter> limiter;
    const char *seed{};
    std::vector<char *> flux_switches;
    for (Index i = 0; i < switches.size(); i += 2)
    {
        const std::string_view key{switches[i]}, value{switches[i + 1]};
        if (key == "--seed-csv")
        {
            if (seed != nullptr)
                throw std::invalid_argument("Duplicate --seed-csv.");
            seed = switches[i + 1];
        }
        else if (key == "--limiter")
        {
            if (!parity || limiter)
                throw std::invalid_argument("A CDV limiter may be specified once and requires AxisParity.");
            if (value == "none")
                limiter = ReconstructionLimiter::None;
            else if (value == "nishikawa-r3")
                limiter = ReconstructionLimiter::NishikawaR3;
            else
                throw std::invalid_argument("Expected none or nishikawa-r3 for --limiter.");
        }
        else
        {
            flux_switches.push_back(switches[i]);
            flux_switches.push_back(switches[i + 1]);
        }
    }
    if (seed != nullptr && initialization != "quasi1d")
        throw std::invalid_argument("An archived CDV seed uses the quasi1d positional form.");
    const auto comparison{parse_flux_experiment(flux_switches)};
    const auto cfl{parse_number<double>(args[4])}, wall{parse_number<double>(args[7])};
    const auto steps{parse_number<Index>(args[6])};
    constexpr Index cadence{25};
    const auto built{build_mesh(make_mesh(nx, nr))};
    const auto &mesh{built.mesh};
    const Reference reference{regime};
    const auto initial{seed != nullptr ? import_means(mesh, nx, seed)
                                       : initial_field(nx, nr, reference, initialization == "uniform")};
    const auto boundary{boundaries(regime, strict)};
    const CaloricallyPerfectGas gas{heat_capacity_ratio, gas_constant};
    EulerLocalSteadyOptions options{.cfl = cfl,
                                    .maximum_iterations = steps,
                                    .check_interval = cadence,
                                    .minimum_iterations = cadence,
                                    .maximum_wall_seconds = wall,
                                    .reference_density = p0 / (gas_constant * t0),
                                    .reference_velocity = std::sqrt(heat_capacity_ratio * gas_constant * t0),
                                    .reference_length = length,
                                    .residual_tolerance = 2.e-6,
                                    .field_change_tolerance = 2.e-6,
                                    .flow_change_tolerance = 2.e-6,
                                    .balance_tolerance = 2.e-6,
                                    .collect_timings = true,
                                    .flux = comparison.flux};
    if (parity)
    {
        options.spatial_mode = detail::EulerSpatialMode::PolynomialParity;
        options.limiter = {.method = limiter.value_or(ReconstructionLimiter::NishikawaR3),
                           .regularization = .5,
                           .bounds = EulerLimiterBounds::VertexNeighbors};
        options.positivity = EulerPositivity::ConservativeContraction;
    }
    std::cout << "case," << args[0] << ',' << nx << ',' << nr << ',' << method << ',' << cfl << ','
              << (seed != nullptr ? "archived_means" : initialization) << ',' << (strict ? "supersonic" : "pressure")
              << ',' << reference.mass_flow() << '\n';
    if (comparison.describe)
        report_flux_selection(std::cout, options.flux);
    if (seed != nullptr || limiter)
        std::cout << "cdv_controls," << (seed != nullptr ? seed : "-") << ','
                  << (options.limiter.method == ReconstructionLimiter::None ? "none" : "nishikawa-r3") << '\n';
    // Store precisely the initial means, including each shock-cut axial strip.
    for (Index i = 0; i < nx; ++i)
    {
        const auto q{initial.state(i)};
        std::cout << "initial," << i << ',' << q.density << ',' << q.momentum_x << ',' << q.momentum_r << ','
                  << q.total_energy_density << '\n';
    }
    const auto update{method == "B" || method == "D" ? SteadyMethod::Scalar : SteadyMethod::ForwardEuler};
    SteadyExperiment experiment{mesh, initial, gas, boundary, options, {}, update, comparison.profile_interior};
    auto &solver{experiment.solver()};
    auto start{Clock::now()};
    const auto &begin{solver.observe()};
    double seconds{elapsed(start)};
    if (!experiment.has_raw_residual())
    {
        const bool boundary_failure{begin.failure == EulerLocalSteadyFailure::Boundary};
        std::cout << (boundary_failure ? "initial_boundary_failure," : "initial_failure,") << solver.failure_message()
                  << '\n';
        return boundary_failure ? 3 : 2;
    }
    emit_history(begin, seconds);
    experiment.report_fallback(std::cout);

    Index last_observation{};
    double alpha{1}, minimum_density{solver.diagnostics().minimum_density},
        minimum_pressure{solver.diagnostics().minimum_pressure};
    while (solver.diagnostics().status == EulerLocalSteadyStatus::Running)
    {
        start = Clock::now();
        const auto previous_iteration{solver.diagnostics().iteration};
        const auto &r{solver.iterate()};
        seconds += elapsed(start);
        if (r.iteration != previous_iteration)
            experiment.report_fallback(std::cout);
        alpha = std::min(alpha, r.step_scale);
        minimum_density = std::min(minimum_density, r.minimum_density);
        minimum_pressure = std::min(minimum_pressure, r.minimum_pressure);
        if (r.observation_iteration != last_observation)
        {
            emit_history(r, seconds);
            last_observation = r.observation_iteration;
        }
    }
    const auto &r{solver.observe()};
    if (r.observation_iteration != last_observation)
        emit_history(r, seconds);
    const auto lim{r.positivity};
    const auto t{experiment.statistics()};
    std::cout << "result," << to_string(r.status) << ',' << r.iteration << ',' << seconds << ','
              << experiment.assemblies() << ',' << r.rejected_attempts << ',' << t.failed_directions << ',' << alpha
              << ',' << minimum_density << ',' << minimum_pressure << ',' << lim.corrected_cells << ','
              << lim.minimum_coefficient << ',' << lim.invalid_face_traces << ',' << lim.invalid_source_traces << ','
              << solver.timings().assembly_seconds << ',' << t.preparation_seconds << ',' << t.factorization_seconds
              << ',' << t.forward_seconds << ',' << t.backward_seconds << ',' << to_string(r.failure) << '\n';
    if (!solver.failure_message().empty())
        std::cerr << solver.failure_message() << '\n';
    experiment.report_flux_cost(std::cout);
    if (comparison.describe)
    {
        const auto &timings{solver.timings()};
        std::cout << "spatial_cost," << timings.reconstruction_seconds << ',' << timings.limiting_seconds << ','
                  << timings.positivity_seconds << ',' << timings.boundary_flux_seconds << '\n';
        std::cout << "update_workspace," << experiment.memory_bytes() << '\n';
    }
    report_field(mesh, solver.state(), boundary, options, nx, nr, comparison.describe);
    return 0;
}
} // namespace

int main(const int argc, char **argv)
{
    try
    {
        if (argc < 2)
            throw std::invalid_argument("Expected reference, mesh or solve.");
        const std::span<char *const> args{argv, static_cast<std::size_t>(argc)};
        const std::string_view command{args[1]};
        std::cout << std::scientific << std::setprecision(17);
        if (command == "reference" && args.size() >= 3)
            emit_reference(Reference{parse_regime(args[2])}, args.subspan(3));
        else if (command == "mesh" && args.size() == 4)
        {
            const auto built{build_mesh(make_mesh(parse_number<Index>(args[2]), parse_number<Index>(args[3])))};
            emit_mesh(built.mesh);
        }
        else if (command == "solve")
            return solve(args.subspan(2));
        else
            throw std::invalid_argument("Expected reference RATIO [X_m...], mesh NX NR or solve.");
    }
    catch (const std::exception &error)
    {
        std::cerr << error.what() << '\n';
        return 2;
    }
}
