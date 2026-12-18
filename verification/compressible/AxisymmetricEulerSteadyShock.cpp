#include "support/EulerLuSgsSteady.hpp"
#include "support/EulerTube.hpp"

#include "cfd/compressible/boundary/EulerCharacteristicBoundaryFlux.hpp"
#include "cfd/compressible/boundary/EulerSlipWallFlux.hpp"
#include "cfd/compressible/limiters/detail/AxisymmetricEulerLimiter.hpp"
#include "cfd/compressible/positivity/detail/AxisymmetricEulerPositivity.hpp"
#include "cfd/compressible/reconstruction/detail/AxisymmetricEulerQuadrature.hpp"
#include "cfd/mesh/MeshBuilder.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <optional>
#include <span>
#include <stdexcept>
#include <string_view>
#include <system_error>
#include <vector>

namespace
{
using namespace cfd;
using namespace cfd::detail;
using namespace cfd::verification;
using namespace cfd::verification::lusgs;
using Clock = std::chrono::steady_clock;
constexpr double gamma{1.4};
constexpr Index check_interval{25};

template <typename Number> Number positive_number(const std::string_view text)
{
    Number value{};
    const auto [end, error]{std::from_chars(text.data(), text.data() + text.size(), value)};
    if (error != std::errc{} || end != text.data() + text.size() || !(value > 0) || !std::isfinite(value))
        throw std::invalid_argument("Expected a finite positive number.");
    return value;
}

EulerTubeCells topology(const std::string_view name)
{
    if (name == "quad")
        return EulerTubeCells::Quad;
    if (name == "tri")
        return EulerTubeCells::Triangle;
    if (name == "hybrid")
        return EulerTubeCells::AxialHybrid;
    throw std::invalid_argument("Expected quad, tri or hybrid.");
}

struct Jump
{
    PrimitiveState left, right;
};

Jump normal_shock(const double mach)
{
    const double m2{mach * mach};
    const double pressure{1 / (gamma * m2)};
    const double compression{(gamma + 1) * m2 / ((gamma - 1) * m2 + 2)};
    return {{1, 1, 0, pressure},
            {compression, 1 / compression, 0, pressure * (1 + 2 * gamma * (m2 - 1) / (gamma + 1))}};
}

auto analytical_flux(const PrimitiveState &q)
{
    const long double rho{q.density}, u{q.velocity_x}, p{q.pressure};
    return std::array{rho * u, rho * u * u + p, rho * u * (gamma * p / ((gamma - 1) * rho) + u * u / 2)};
}

// Green's theorem gives the radial first moment of a polygon. Its
// volume of revolution is this moment times 2 pi.
long double radial_moment(const std::span<const Point2> vertices)
{
    long double integral{};
    for (Index i = 0; i < vertices.size(); ++i)
    {
        const auto [x1, r1]{vertices[i]};
        const auto [x2, r2]{vertices[(i + 1) % vertices.size()]};
        integral -= (static_cast<long double>(x2) - x1) *
                    (static_cast<long double>(r1) * r1 + static_cast<long double>(r1) * r2 +
                     static_cast<long double>(r2) * r2) /
                    6;
    }
    return std::abs(integral);
}

long double upstream_fraction(const std::span<const Point2> vertices, const long double cut)
{
    std::array<Point2, 8> upstream{};
    Index count{};
    for (Index i = 0; i < vertices.size(); ++i)
    {
        const auto a{vertices[i]}, b{vertices[(i + 1) % vertices.size()]};
        const bool inside_a{a.x <= cut}, inside_b{b.x <= cut};
        if (inside_a)
            upstream.at(count++) = a;
        if (inside_a != inside_b)
        {
            const long double t{(cut - a.x) / (static_cast<long double>(b.x) - a.x)};
            upstream.at(count++) = {static_cast<double>(cut), static_cast<double>(a.y + t * (b.y - a.y))};
        }
    }
    return radial_moment(std::span{upstream}.first(count)) / radial_moment(vertices);
}

ConservativeField initial_field(const Mesh &mesh, const AxisymmetricGeometry &geometry, const Jump &jump,
                                const CaloricallyPerfectGas &gas, const long double phase, const long double half_width)
{
    const auto a{gas.to_conservative(jump.left)}, b{gas.to_conservative(jump.right)};
    ConservativeField field{mesh.cell_count()};
    long double total_density{}, total_energy{};
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        const auto offsets{mesh.cell_node_offsets()};
        const auto nodes{mesh.cell_nodes().subspan(offsets[cell], offsets[cell + 1] - offsets[cell])};
        std::array<Point2, 4> corners{};
        for (Index j = 0; j < nodes.size(); ++j)
            corners.at(j) = mesh.nodes()[nodes[j]];
        const auto polygon{std::span{corners}.first(nodes.size())};
        const auto middle{upstream_fraction(polygon, phase)};
        const auto fraction{half_width == 0 ? middle
                                            : (upstream_fraction(polygon, phase - half_width) + 2 * middle +
                                               upstream_fraction(polygon, phase + half_width)) /
                                                  4};
        if (!(fraction >= -1e-14L && fraction <= 1 + 1e-14L))
            throw std::runtime_error("Shock reference has an invalid upstream volume fraction.");
        const double left{static_cast<double>(fraction)};
        field.set_state(cell, {std::lerp(b.density, a.density, left), std::lerp(b.momentum_x, a.momentum_x, left), 0,
                               std::lerp(b.total_energy_density, a.total_energy_density, left)});
        const auto volume{static_cast<long double>(geometry.cell_volumes()[cell])};
        total_density += volume * field.density()[cell];
        total_energy += volume * field.total_energy_density()[cell];
    }
    const auto inventory = [phase](const long double upstream, const long double downstream) {
        return std::numbers::pi_v<long double> * std::lerp(downstream, upstream, phase);
    };
    const auto mass{inventory(a.density, b.density)}, energy{inventory(a.total_energy_density, b.total_energy_density)};
    if (std::abs(total_density - mass) > 1e-13L * mass || std::abs(total_energy - energy) > 1e-13L * energy)
        throw std::runtime_error("Cell integration does not reproduce the analytic mass and energy inventories.");
    return field;
}

struct Minimum
{
    double density{std::numeric_limits<double>::infinity()}, pressure{density};
    Index count{};

    void sample(const ConservativeState &u, const CaloricallyPerfectGas &gas)
    {
        const auto q{gas.evaluate(u).primitive};
        density = std::min(density, q.density);
        pressure = std::min(pressure, q.pressure);
        ++count;
    }

    void emit(const Index step, const std::string_view name) const
    {
        if (count > 0)
            std::cout << "traces," << step << ',' << name << ',' << count << ',' << density << ',' << pressure << '\n';
    }
};

struct Snapshot
{
    Index step;
    ConservativeField state;
};

void audit(const Mesh &mesh, const AxisymmetricGeometry &geometry, const EulerBoundaryConditions &boundaries,
           const EulerLocalSteadyOptions &options, const CaloricallyPerfectGas &gas,
           const std::vector<Snapshot> &snapshots)
{
    const bool parity{options.spatial_mode == EulerSpatialMode::PolynomialParity};
    AxisymmetricEulerSpatialOperator op{mesh,
                                        gas,
                                        boundaries,
                                        options.spatial_mode,
                                        EulerStencilExtent::Automatic,
                                        options.limiter,
                                        options.positivity,
                                        options.flux};
    EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};
    const AxisymmetricEulerQuadrature rule{geometry,
                                           parity ? EulerFaceRule::GaussTwoPoint : EulerFaceRule::SurfaceCenter};
    std::optional<AxisymmetricEulerReconstruction> fit;
    std::optional<AxisymmetricEulerLimiter> limiter;
    std::vector<ConservativeGradient> gradients(parity ? mesh.cell_count() : 0);
    std::vector<EulerLimiterCell> factors(gradients.size());
    if (parity)
    {
        fit.emplace(geometry, EulerAxisReconstruction::PolynomialParity);
        limiter.emplace(geometry, *fit, rule, options.limiter);
    }
    for (const auto &[step, field] : snapshots)
    {
        op.assemble_traced(field, trace);
        if (fit && limiter)
        {
            fit->compute_gradients(field, gradients);
            limiter->apply(field, gradients, factors);
            const auto positivity{AxisymmetricEulerPositivity::apply(mesh, *fit, rule, field, gradients)};
            if (positivity != op.assembly().positivity())
                throw std::runtime_error("Diagnostic reconstruction disagrees with assembled positivity diagnostics.");
        }
        const auto value_at = [&](const Index cell, const Point2 p) {
            return fit ? fit->evaluate(cell, field.state(cell), gradients[cell], p) : field.state(cell);
        };
        Minimum face_points, source_points, open_boundary;
        Index outlet_supersonic{}, walls{};
        double minimum_wall_pressure{std::numeric_limits<double>::infinity()};
        std::array<long double, 4> boundary{}, raw{};
        long double source{};
        for (Index face = 0; face < mesh.face_count(); ++face)
        {
            const auto adjacency{mesh.face_adjacencies()[face]};
            const auto area{geometry.face_area_vectors()[face]};
            if (area.x == 0 && area.y == 0)
                continue;
            const auto meridional{mesh.face_area_vectors()[face]};
            const double length{mesh.face_lengths()[face]};
            const Vector2 normal{meridional.x / length, meridional.y / length};
            for (const auto &[point, weight] : rule.face_points(face))
            {
                (void)weight;
                const auto inside{value_at(adjacency.owner, point)};
                face_points.sample(inside, gas);
                if (!adjacency.is_boundary())
                    face_points.sample(value_at(adjacency.neighbor, point), gas);
                else
                {
                    const auto &condition{boundaries.condition(mesh.face_boundary_ids()[face])};
                    if (condition.type() == EulerBoundaryConditionType::SlipWall)
                    {
                        const auto wall{compute_euler_slip_wall_flux(inside, normal, gas)};
                        minimum_wall_pressure = std::min(minimum_wall_pressure, wall.wall_pressure);
                        ++walls;
                    }
                    else
                    {
                        const auto closure{compute_euler_characteristic_boundary_flux(inside, normal, condition, gas)};
                        open_boundary.sample(closure.boundary_state, gas);
                        if (condition.type() == EulerBoundaryConditionType::PressureOutlet && closure.normal_mach >= 1)
                            ++outlet_supersonic;
                    }
                }
            }
            if (adjacency.is_boundary())
            {
                const auto &flux{trace.face_fluxes()[face]};
                boundary[0] += flux.mass;
                boundary[1] += flux.momentum_x;
                boundary[2] += flux.momentum_r;
                boundary[3] += flux.energy;
            }
        }
        for (Index cell = 0; cell < field.size(); ++cell)
        {
            if (fit)
                for (const auto &point : rule.source_points(cell))
                    source_points.sample(value_at(cell, point.point), gas);
            else
                source_points.sample(field.state(cell), gas);
            const auto [x, r]{mesh.cell_centers()[cell]};
            const auto u{field.state(cell)}, defect{op.residual().state(cell)};
            const auto evaluation{gas.evaluate(u)};
            const auto &q{evaluation.primitive};
            const double a{evaluation.thermodynamics.sound_speed};
            source += trace.cell_radial_sources()[cell];
            raw[0] += defect.density;
            raw[1] += defect.momentum_x;
            raw[2] += defect.momentum_r;
            raw[3] += defect.total_energy_density;
            const auto phi{fit ? factors[cell].coefficient : std::array{1., 1., 1., 1.}};
            std::cout << "cell," << step << ',' << cell << ',' << x << ',' << r << ',' << geometry.cell_volumes()[cell]
                      << ',' << q.density << ',' << q.velocity_x << ',' << q.velocity_r << ',' << q.pressure << ','
                      << std::hypot(q.velocity_x, q.velocity_r) / a << ',' << q.pressure / q.density << ','
                      << u.total_energy_density;
            for (const auto coefficient : phi)
                std::cout << ',' << coefficient;
            std::cout << '\n';
        }
        face_points.emit(step, "face");
        source_points.emit(step, "source");
        open_boundary.emit(step, "open");
        std::cout << "boundary," << step << ',' << outlet_supersonic << ',' << walls << ',' << minimum_wall_pressure;
        for (Index k = 0; k < raw.size(); ++k)
            std::cout << ',' << raw[k] + boundary[k] - (k == 2 ? source : 0);
        std::cout << '\n';
    }
}

template <typename T> void emit_array(const T &array)
{
    for (const auto value : array)
        std::cout << ',' << value;
}

void emit_history(const EulerLocalSteadyResult &r, const double seconds)
{
    std::cout << "history," << r.iteration << ',' << seconds;
    emit_array(r.maximum_cell_residual);
    emit_array(r.normalized_residual);
    emit_array(r.stationary_balance);
    emit_array(r.maximum_cell_change);
    std::cout << ',' << r.mass_flow_in << ',' << r.mass_flow_out << ',' << r.flow_change << '\n';
}

void run(const double mach, const EulerTubeCells shape, const Index nx, const Index nr, const std::string_view scheme,
         const double cfl, const std::string_view initialization, const Index steps, const double wall,
         const FluxExperimentOptions &comparison)
{
    const bool parity{scheme == "C" || scheme == "D" || scheme == "E"};
    if (!parity && scheme != "A" && scheme != "B")
        throw std::invalid_argument("Expected scheme A, B, C, D or E.");
    if (initialization != "jump" && initialization != "diffuse")
        throw std::invalid_argument("Expected jump or diffuse.");
    if (nx < 4 || nx > 400 || nr < 2 || nr > 40 || steps < check_interval)
        throw std::invalid_argument("Expected 4 <= nx <= 400, 2 <= nr <= 40 and at least 25 steps.");

    const CaloricallyPerfectGas gas{gamma, 1};
    const auto data{normal_shock(mach)};
    const auto flux_left{analytical_flux(data.left)}, flux_right{analytical_flux(data.right)};
    for (Index k = 0; k < flux_left.size(); ++k)
        if (std::abs(flux_left[k] - flux_right[k]) > 1.e-14L * std::abs(flux_left[k]))
            throw std::runtime_error("Invalid normal-shock jump conditions.");

    const auto built{build_mesh(make_euler_tube(nx, nr, shape))};
    const auto &mesh{built.mesh};
    const long double h{1.0L / nx}, phase{.5L + h / 4};
    const AxisymmetricGeometry geometry{mesh};
    const auto initial{initial_field(mesh, geometry, data, gas, phase, initialization == "jump" ? 0 : h)};
    const EulerBoundaryConditions boundaries{4,
                                             {EulerBoundaryConditionType::Axis, EulerBoundaryConditionType::SlipWall,
                                              EulerBoundaryCondition::supersonic_inlet(data.left),
                                              EulerBoundaryCondition::pressure_outlet(data.right.pressure)}};
    EulerLocalSteadyOptions options{.cfl = cfl,
                                    .maximum_iterations = steps,
                                    .check_interval = check_interval,
                                    .minimum_iterations = check_interval,
                                    .maximum_wall_seconds = wall,
                                    .residual_tolerance = 2.e-6,
                                    .field_change_tolerance = 2.e-6,
                                    .flow_change_tolerance = 2.e-6,
                                    .balance_tolerance = 2.e-6,
                                    .collect_timings = true,
                                    .flux = comparison.flux};
    if (parity)
    {
        options.spatial_mode = EulerSpatialMode::PolynomialParity;
        options.limiter = {.method = scheme == "E" ? ReconstructionLimiter::Venkatakrishnan
                                                   : ReconstructionLimiter::NishikawaR3,
                           .regularization = .5,
                           .bounds = EulerLimiterBounds::VertexNeighbors};
        options.positivity = EulerPositivity::ConservativeContraction;
    }
    const auto method{scheme == "A" || scheme == "C" || scheme == "E" ? SteadyMethod::ForwardEuler
                                                                      : SteadyMethod::Scalar};
    std::cout << "case," << mach << ',' << scheme << ',' << cfl << ',' << nx << ',' << nr << ',' << mesh.cell_count()
              << ',' << phase << ',' << initialization << '\n';
    if (comparison.describe)
        report_flux_selection(std::cout, options.flux);
    for (const auto &q : {data.left, data.right})
    {
        const auto a{std::sqrt(gamma * q.pressure / q.density)};
        std::cout << "reference," << q.density << ',' << q.velocity_x << ',' << q.pressure << ',' << q.velocity_x / a
                  << ',' << q.pressure / q.density;
        emit_array(analytical_flux(q));
        std::cout << '\n';
    }
    SteadyExperiment experiment{mesh, initial, gas, boundaries, options, {}, method, comparison.profile_interior};
    auto &solver{experiment.solver()};
    auto start{Clock::now()};
    solver.observe();
    double seconds{std::chrono::duration<double>(Clock::now() - start).count()};
    emit_history(solver.diagnostics(), seconds);
    experiment.report_fallback(std::cout);

    std::vector<Snapshot> snapshots;
    snapshots.push_back({0, initial});
    Index last_observation{};
    double alpha{1}, minimum_density{solver.diagnostics().minimum_density},
        minimum_pressure{solver.diagnostics().minimum_pressure};
    while (solver.diagnostics().status == EulerLocalSteadyStatus::Running)
    {
        start = Clock::now();
        const auto previous_iteration{solver.diagnostics().iteration};
        const auto &r{solver.iterate()};
        seconds += std::chrono::duration<double>(Clock::now() - start).count();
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
        constexpr std::array<Index, 4> starts{0, 100, 1000, 3000};
        const bool audit_window{std::ranges::any_of(
            starts, [&](const Index first) { return r.iteration >= first && r.iteration <= first + 5; })};
        if (r.iteration != snapshots.back().step &&
            (audit_window || r.iteration == 25 || r.iteration == 300 || r.status != EulerLocalSteadyStatus::Running))
            snapshots.push_back({r.iteration, solver.state()});
    }
    const auto &r{solver.diagnostics()};
    const auto t{experiment.statistics()};
    std::cout << "result," << to_string(r.status) << ',' << r.iteration << ',' << seconds << ','
              << experiment.assemblies() << ',' << r.rejected_attempts << ',' << t.failed_directions << ',' << alpha
              << ',' << minimum_density << ',' << minimum_pressure << ',' << r.positivity.corrected_cells << ','
              << r.positivity.minimum_coefficient << ',' << r.positivity.invalid_face_traces << ','
              << r.positivity.invalid_source_traces << ',' << r.positivity.root_searches << ','
              << solver.timings().assembly_seconds << ',' << t.preparation_seconds << ',' << t.factorization_seconds
              << ',' << t.forward_seconds << ',' << t.backward_seconds << ',' << experiment.candidate_seconds() << ','
              << to_string(r.failure) << '\n';
    if (!solver.failure_message().empty())
        std::cerr << solver.failure_message() << '\n';
    experiment.report_flux_cost(std::cout);
    if (comparison.describe)
        std::cout << "update_workspace," << experiment.memory_bytes() << '\n';
    if (experiment.has_raw_residual())
        audit(mesh, geometry, boundaries, options, gas, snapshots);
}
} // namespace

int main(const int argc, char **argv)
{
    try
    {
        if (argc < 10)
            throw std::invalid_argument(
                "Usage: cfd_axisymmetric_euler_steady_shock MACH TOPOLOGY NX NR A|B|C|D|E CFL jump|diffuse STEPS WALL "
                "[--flux rusanov|hllc|hlle|slau2|ausm-plus-up] [--ausm-reference-mach M] "
                "[--hllc-fallback reject|rusanov|hlle] [--profile-interior-flux "
                "on|off]");
        const auto mach{positive_number<double>(argv[1])};
        if (mach != 2 && mach != 6)
            throw std::invalid_argument("Expected Mach 2 or 6.");
        std::cout << std::scientific << std::setprecision(16);
        run(mach, topology(argv[2]), positive_number<Index>(argv[3]), positive_number<Index>(argv[4]), argv[5],
            positive_number<double>(argv[6]), argv[7], positive_number<Index>(argv[8]),
            positive_number<double>(argv[9]),
            parse_flux_experiment(std::span<char *const>{argv, static_cast<std::size_t>(argc)}.subspan(10)));
    }
    catch (const std::exception &error)
    {
        std::cerr << error.what() << '\n';
        return 2;
    }
}
