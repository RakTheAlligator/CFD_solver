#include "cfd/compressible/fluxes/EulerFlux.hpp"
#include "cfd/compressible/limiters/detail/AxisymmetricEulerLimiter.hpp"
#include "cfd/compressible/positivity/detail/AxisymmetricEulerPositivity.hpp"
#include "cfd/compressible/reconstruction/detail/AxisymmetricEulerQuadrature.hpp"
#include "cfd/compressible/solvers/AxisymmetricEulerSolver.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "support/EulerLimiterArguments.hpp"
#include "support/RadialExpansionStudy.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

namespace
{
using namespace cfd;
using namespace cfd::detail;
using namespace cfd::verification;
using Clock = std::chrono::steady_clock;
constexpr double gamma{1.4};
const CaloricallyPerfectGas gas{gamma, 1};

struct Problem
{
    PrimitiveState left, right;
    double end{}, dt_per_cell{};
};

Problem problem(const std::string_view name)
{
    if (name == "sod")
        return {{1, 0, 0, 1}, {.125, 0, 0, .1}, .05, .01};
    if (name == "lax")
        return {{.445, .698, 0, 3.528}, {.5, 0, 0, .571}, .05, .01};
    if (name == "double" || name == "double-seeded")
        return {{1, -2.5, 0, .4}, {1, 2.5, 0, .4}, .05, .01};
    if (name == "double-near-vacuum")
        return {{1, -3.70, 0, .4}, {1, 3.70, 0, .4}, .05, .01};
    if (name == "double-asymmetric")
        return {{1, -2.5, 0, .4}, {.7, 1.9, 0, .3}, .05, .01};
    if (name == "transonic")
        return {{1, .75, 0, 1}, {.125, 0, 0, .1}, .05, .01};
    if (name == "contact")
        return {{1, .5, 0, 1}, {.125, .5, 0, 1}, .05, .01};
    if (name == "pressure" || name == "pressure-seeded")
        return {{1, 0, 0, 1000}, {1, 0, 0, .01}, .004, .0015};
    if (name == "standing-shock" || name == "standing-shock-seeded")
    {
        constexpr double mach{6}, m2{mach * mach};
        constexpr double p{1. / (gamma * m2)};
        constexpr double compression{(gamma + 1.) * m2 / ((gamma - 1.) * m2 + 2.)};
        constexpr double pressure_ratio{1. + 2. * gamma / (gamma + 1.) * (m2 - 1.)};
        return {{1., 1., 0., p}, {compression, 1. / compression, 0., p * pressure_ratio}, .24, .04};
    }
    if (name == "radial")
        return {{}, {}, .03, .003};
    throw std::invalid_argument("Unknown Euler discontinuity fixture.");
}

EulerTubeCells topology(const std::string_view name)
{
    if (name == "quad")
        return EulerTubeCells::Quad;
    if (name == "tri")
        return EulerTubeCells::Triangle;
    if (name == "tri-reversed")
        return EulerTubeCells::TriangleReversed;
    if (name == "hybrid")
        return EulerTubeCells::AxialHybrid;
    throw std::invalid_argument("Unknown Euler discontinuity mesh.");
}

Index positive_index(const std::string_view text)
{
    Index value{};
    const auto parsed{std::from_chars(text.data(), text.data() + text.size(), value)};
    if (parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size() || value == 0)
        throw std::invalid_argument("Expected a positive integer.");
    return value;
}

AxisymmetricEulerOptions scheme(const std::string_view name)
{
    AxisymmetricEulerOptions options{
        .maximum_step_attempts = 12, .maximum_steps = 6000, .collect_timings = true, .maximum_rejected_steps = 1200};
    if (name == "A")
        return options;
    if (name != "B" && name != "C" && name != "D" && name != "E")
        throw std::invalid_argument("Expected A, B, C, D or E.");
    options.time_integrator = EulerTimeIntegrator::SspRk2;
    if (name == "B")
        return options;
    options.spatial_mode = EulerSpatialDiscretization::PolynomialParity;
    options.positivity = EulerPositivity::ConservativeContraction;
    if (name == "D")
        options.limiter.method = ReconstructionLimiter::NishikawaR3;
    if (name == "E")
        options.limiter.method = ReconstructionLimiter::Venkatakrishnan;
    return options;
}

auto components(const EulerIntegralQuantities &q)
{
    return std::array{q.mass, q.momentum_x, q.momentum_r, q.energy};
}

double seconds(const Clock::time_point start)
{
    return std::chrono::duration<double>(Clock::now() - start).count();
}

struct TraceAudit
{
    Index bad_faces{}, bad_sources{};
    bool basic_reference_available{true};
};

TraceAudit audit_points(const Mesh &mesh, const AxisymmetricEulerReconstruction &fit,
                        const AxisymmetricEulerQuadrature &rule, const Index cell, const ConservativeState mean,
                        const ConservativeGradient &slope)
{
    TraceAudit result;
    const auto admissible = [&](const Point2 p, const ConservativeGradient &gradient) {
        try
        {
            (void)gas.evaluate(fit.evaluate(cell, mean, gradient, p));
            return true;
        }
        catch (const EulerStateAdmissibilityError &)
        {
            return false;
        }
    };
    const auto sample = [&](const Point2 p, Index &count) {
        if (!admissible(p, slope))
            ++count;
        result.basic_reference_available = result.basic_reference_available && admissible(p, {});
    };
    const auto offsets{mesh.cell_node_offsets()};
    for (const auto f : mesh.cell_faces().subspan(offsets[cell], offsets[cell + 1] - offsets[cell]))
        for (const auto &p : rule.face_points(f))
            sample(p.point, result.bad_faces);
    for (const auto &p : rule.source_points(cell))
        sample(p.point, result.bad_sources);
    return result;
}

void axial_mass_viscosity(const Mesh &mesh, const AxisymmetricEulerReconstruction &fit,
                          const AxisymmetricEulerQuadrature &rule, const ConservativeField &state,
                          const std::span<const ConservativeGradient> slopes, const double time)
{
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto adjacency{mesh.face_adjacencies()[face]};
        const auto area{mesh.face_area_vectors()[face]};
        if (adjacency.is_boundary() || area.y != 0)
            continue;
        const auto [left, right]{adjacency};
        const Vector2 normal{std::copysign(1., area.x), 0};
        const auto ul{state.state(left)}, ur{state.state(right)};
        const auto constant{-.5 * compute_rusanov_flux(ul, ur, normal, gas).maximum_wave_speed *
                            (ur.density - ul.density)};
        long double signed_viscous_flux{}, physical_area{};
        for (const auto &sample : rule.face_points(face))
        {
            const auto a{fit.evaluate(left, ul, slopes[left], sample.point)};
            const auto b{fit.evaluate(right, ur, slopes[right], sample.point)};
            const auto speed{compute_rusanov_flux(a, b, normal, gas).maximum_wave_speed};
            signed_viscous_flux -= .5L * sample.weight * speed * (b.density - a.density);
            physical_area += sample.weight;
        }
        std::cout << "mass_viscosity," << time << ',' << mesh.face_centers()[face].x << ',' << physical_area << ','
                  << signed_viscous_flux / physical_area << ',' << constant << '\n';
    }
}

void snapshot(const AxisymmetricEulerSolver &solver, const Mesh &mesh, const AxisymmetricEulerOptions &options)
{
    const auto &state{solver.state()};
    const auto offsets{mesh.cell_node_offsets()};
    const auto time{solver.diagnostics().time};
    for (Index cell = 0; cell < state.size(); ++cell)
    {
        const auto center{mesh.cell_centers()[cell]};
        const auto u{state.state(cell)};
        std::cout << "cell," << time << ',' << cell << ',' << center.x << ',' << center.y << ','
                  << solver.geometry().cell_volumes()[cell] << ',' << u.density << ',' << u.momentum_x << ','
                  << u.momentum_r << ',' << u.total_energy_density;
        for (const auto node : mesh.cell_nodes().subspan(offsets[cell], offsets[cell + 1] - offsets[cell]))
            std::cout << ',' << mesh.nodes()[node].x << ',' << mesh.nodes()[node].y;
        std::cout << '\n';
    }
    if (options.positivity == EulerPositivity::None)
        return;

    // Sample the current accepted polynomial using the production fit and R3.
    // The dry diagnostic is outside the advancing-stage timings.
    const AxisymmetricEulerReconstruction fit{solver.geometry(), EulerAxisReconstruction::PolynomialParity};
    const AxisymmetricEulerQuadrature rule{solver.geometry(), EulerFaceRule::GaussTwoPoint};
    std::vector<ConservativeGradient> slopes(state.size());
    std::vector<EulerLimiterCell> limiter_data(state.size());
    fit.compute_gradients(state, slopes);
    if (options.limiter.method != ReconstructionLimiter::None)
    {
        const AxisymmetricEulerLimiter limiter{solver.geometry(), fit, rule, options.limiter};
        limiter.apply(state, slopes, limiter_data);
    }
    Index corrected{}, redistributed{};
    for (Index cell = 0; cell < state.size(); ++cell)
    {
        const auto flags{audit_points(mesh, fit, rule, cell, state.state(cell), slopes[cell])};
        const auto factors{options.limiter.method == ReconstructionLimiter::None ? std::array{1., 1., 1., 1.}
                                                                                 : limiter_data[cell].coefficient};
        const bool repair{flags.bad_faces + flags.bad_sources > 0};
        corrected += static_cast<Index>(repair);
        redistributed += static_cast<Index>(repair && !flags.basic_reference_available);
        std::cout << "trace," << time << ',' << cell;
        for (const auto factor : factors)
            std::cout << ',' << factor;
        std::cout << ',' << flags.bad_faces << ',' << flags.bad_sources << ','
                  << (repair ? (flags.basic_reference_available ? 1 : 2) : 0) << '\n';
    }
    const auto check{AxisymmetricEulerPositivity::apply(mesh, fit, rule, state, slopes)};
    if (corrected != check.corrected_cells)
        throw std::runtime_error("Independent trace audit disagrees with positivity repair count.");
    std::cout << "snapshot_positivity," << time << ',' << corrected << ',' << redistributed << ','
              << check.invalid_face_traces << ',' << check.invalid_source_traces << ',' << check.root_searches << ','
              << check.minimum_coefficient << '\n';
    if (options.flux.method == EulerNumericalFlux::Rusanov)
        axial_mass_viscosity(mesh, fit, rule, state, slopes, time);
}

void advance(AxisymmetricEulerSolver &solver, const Mesh &mesh, const AxisymmetricEulerOptions &options,
             const double end, const double cap, const bool matched_snapshots)
{
    const auto inventory{components(solver.diagnostics().integrals)};
    std::array<long double, 4> integrated_rates{}, maximum_defect{};
    EulerPositivityDiagnostics repairs;
    EulerHllcDiagnostics fallback;
    double min_dt{std::numeric_limits<double>::infinity()}, max_dt{}, min_rho{solver.diagnostics().minimum_density},
        min_pressure{solver.diagnostics().minimum_pressure};
    Index below_cap{}, next_snapshot{};
    double wall{};
    std::cout << "columns,step,time,dt,rejected_total,min_rho,min_pressure,corrected_cells,invalid_faces,invalid_"
                 "sources,roots,min_theta\n";
    const std::array triggers{0., end / 4, end / 2, end};
    snapshot(solver, mesh, options);
    ++next_snapshot;
    while (solver.diagnostics().time < end)
    {
        const auto start{Clock::now()};
        const double limit{matched_snapshots ? triggers.at(next_snapshot) : end};
        const double target{std::min(limit, solver.diagnostics().time + cap)};
        const auto &step{solver.step(target)};
        wall += seconds(start);
        const auto dt{step.time_step};
        below_cap += static_cast<Index>(step.time < target);
        min_dt = std::min(min_dt, dt);
        max_dt = std::max(max_dt, dt);
        min_rho = std::min(min_rho, step.minimum_density);
        min_pressure = std::min(min_pressure, step.minimum_pressure);
        const auto outflow{components(step.boundary_outflow_rate)}, error{components(step.balance_error)};
        for (Index k = 0; k < error.size(); ++k)
        {
            integrated_rates[k] += static_cast<long double>(dt) * outflow[k];
            maximum_defect[k] = std::max(maximum_defect[k], static_cast<long double>(std::abs(error[k])));
        }
        integrated_rates[2] -= static_cast<long double>(dt) * step.radial_pressure_source_rate;
        const auto &p{step.positivity};
        repairs.accumulate(p);
        fallback.accumulate(step.hllc_fallback);
        std::cout << "step," << step.time << ',' << dt << ',' << step.rejected_steps << ',' << step.minimum_density
                  << ',' << step.minimum_pressure << ',' << p.corrected_cells << ',' << p.invalid_face_traces << ','
                  << p.invalid_source_traces << ',' << p.root_searches << ',' << p.minimum_coefficient << '\n';
        if (options.collect_hllc_fallback_points)
            for (const auto stage : std::array<Index, 2>{0, 1})
                for (const auto &point : solver.hllc_fallback_points(stage))
                {
                    const auto adjacent{mesh.face_adjacencies()[point.face]};
                    std::cout << "fallback_point," << step.time << ',' << stage << ',' << point.face << ','
                              << point.point << ',' << static_cast<int>(point.reason) << ',' << adjacent.owner << ','
                              << adjacent.neighbor;
                    if (point.flux == EulerNumericalFlux::Hlle)
                        std::cout << ",hlle";
                    std::cout << '\n';
                }
        if (step.time >= triggers.at(next_snapshot))
        {
            snapshot(solver, mesh, options);
            ++next_snapshot;
        }
    }
    const auto &result{solver.diagnostics()};
    const auto final{components(result.integrals)};
    const auto interior_faces{
        std::ranges::count_if(mesh.face_adjacencies(), [](const auto &face) { return !face.is_boundary(); })};
    const Index points_per_face{options.spatial_mode == EulerSpatialDiscretization::Constant ? 1U : 2U};
    const Index stages{options.time_integrator == EulerTimeIntegrator::ForwardEuler ? 1U : 2U};
    std::cout << "accepted_interior_flux_evaluations,"
              << static_cast<Index>(interior_faces) * points_per_face * stages * result.accepted_steps << '\n';
    std::cout << "run," << result.time << ',' << result.accepted_steps << ',' << result.rejected_steps << ',' << min_dt
              << ',' << max_dt << ',' << below_cap << ',' << min_rho << ',' << min_pressure << ',' << wall << '\n';
    const auto &t{solver.timings()};
    std::cout << "cost," << t.assembly_seconds << ',' << t.reconstruction_seconds << ',' << t.limiting_seconds << ','
              << t.positivity_seconds << ',' << t.boundary_flux_seconds << ',' << t.time_update_seconds << '\n';
    std::cout << "repair," << repairs.corrected_cells << ',' << repairs.invalid_face_traces << ','
              << repairs.invalid_source_traces << ',' << repairs.root_searches << ',' << repairs.minimum_coefficient
              << '\n';
    if (options.flux.method == EulerNumericalFlux::Hllc)
    {
        std::cout << "hllc_fallback";
        for (const auto count : fallback.count)
            std::cout << ',' << count;
        std::cout << '\n';
    }
    for (Index k = 0; k < final.size(); ++k)
        std::cout << "balance," << k << ',' << maximum_defect[k] << ','
                  << (static_cast<long double>(final[k]) - inventory[k] + integrated_rates[k]) << '\n';
}
} // namespace

int main(const int argc, char **argv)
{
    try
    {
        const std::span<char *> args{argv, static_cast<Index>(argc)};
        if (positional_euler_arguments(args).size() != 7 || args.size() % 2 == 0)
            throw std::invalid_argument(
                "Usage: cfd_axisymmetric_euler_discontinuities fixture A|B|C|D|E nx nr topology cap_divisor "
                "[--flux rusanov|hllc|hlle|slau2|ausm-plus-up] [--ausm-reference-mach M] [--ausm-kp Kp] [--ausm-ku Ku] "
                "[--hllc-fallback reject|rusanov|hlle] [--snapshots matched]");
        const auto start{Clock::now()};
        const std::string_view name{args[1]};
        const auto data{problem(name)};
        auto options{scheme(args[2])};
        const bool standing{name == "standing-shock" || name == "standing-shock-seeded"};
        bool matched_snapshots{standing};
        for (Index i = 7; i < args.size(); i += 2)
            if (std::string_view{args[i]} == "--snapshots" && std::string_view{args[i + 1]} == "matched")
                matched_snapshots = true;
            else if (!parse_euler_flux_option(args[i], args[i + 1], options.flux, true, true, true))
                throw std::invalid_argument("Unknown discontinuity study option.");
        (void)select_euler_flux(options.flux);
        options.collect_hllc_fallback_points = options.flux.fallback != EulerHllcFallback::Reject;
        const auto nx{positive_index(args[3])}, nr{positive_index(args[4])}, divisor{positive_index(args[6])};
        const auto shape{topology(args[5])};
        if (nx > 400 || nr > 40 || divisor > 4 || ((standing || name == "radial") && shape != EulerTubeCells::Quad))
            throw std::invalid_argument("Study mesh, topology or step subdivision outside the supported range.");
        const bool radial{name == "radial"};
        const auto built{build_mesh(make_euler_tube(nx, nr, shape))};
        const auto &mesh{built.mesh};
        ConservativeField field{radial ? radial_initial_field({nx, nr}, RadialExpansionExact{})
                                       : ConservativeField{mesh.cell_count()}};
        if (!radial)
        {
            const auto left{gas.to_conservative(data.left)}, right{gas.to_conservative(data.right)};
            for (Index cell = 0; cell < field.size(); ++cell)
                field.set_state(cell, mesh.cell_centers()[cell].x < .5 ? left : right);
            if (nx % 2 != 0)
                throw std::invalid_argument("Axial fixtures require the diaphragm at a mesh interface.");
            if (name == "pressure-seeded")
            {
                if (shape != EulerTubeCells::Quad)
                    throw std::invalid_argument("The controlled shock perturbation requires rectangular QUAD cells.");
                // Regular radial velocity in the first low-pressure column only.
                const AxisymmetricGeometry geometry{mesh};
                const AxisymmetricReconstructionGeometry moments{geometry};
                for (Index cell = 0; cell < field.size(); ++cell)
                    if (const auto [x, r]{moments.volume_centers()[cell]};
                        x > .5 && x < .5 + 1. / static_cast<double>(nx))
                    {
                        auto seed{data.right};
                        seed.velocity_r = 1.e-6 * r;
                        field.set_state(cell, gas.to_conservative(seed));
                    }
            }
            if (name == "standing-shock-seeded" || name == "double-seeded")
                for (Index cell = 0; cell < field.size(); ++cell)
                    if (const auto [x, r]{mesh.cell_centers()[cell]}; x > .5 && x < .5 + 1. / static_cast<double>(nx))
                    {
                        auto seed{data.right};
                        if (standing)
                        {
                            // A short-wave transverse pressure mode in the first downstream column.
                            seed.pressure *= 1. + 1.e-6 * std::cos(std::numbers::pi * static_cast<double>(nr - 1) * r);
                        }
                        else
                        {
                            // A regular radial velocity in the first column to the right of the seam.
                            seed.velocity_r = 1.e-6 * std::sqrt(gas.gamma() * seed.pressure / seed.density) *
                                              std::sin(2 * std::numbers::pi * r);
                        }
                        field.set_state(cell, gas.to_conservative(seed));
                    }
        }
        const auto boundary_conditions = [&] {
            if (standing)
                return EulerBoundaryConditions{4,
                                               {EulerBoundaryConditionType::Axis, EulerBoundaryConditionType::SlipWall,
                                                EulerBoundaryCondition::supersonic_inlet(data.left),
                                                EulerBoundaryCondition::pressure_outlet(data.right.pressure)}};
            return radial ? radial_conditions() : euler_tube_conditions();
        };
        AxisymmetricEulerSolver solver{mesh, field, gas, boundary_conditions(), options};
        const double cap{data.dt_per_cell / static_cast<double>(divisor) / static_cast<double>(radial ? nr : nx)};
        std::cout << std::scientific << std::setprecision(17);
        std::cout << "case," << name << ',' << args[2] << ',' << nx << ',' << nr << ',' << args[5] << ',' << divisor
                  << ',' << mesh.cell_count() << ',' << mesh.face_count() << ',' << data.end << ',' << options.cfl
                  << ',' << cap << ',' << seconds(start) << '\n';
        if (options.flux.method == EulerNumericalFlux::Hllc)
        {
            const auto fallback{options.flux.fallback};
            std::cout << "flux,hllc,"
                      << (fallback == EulerHllcFallback::Hlle      ? "hlle"
                          : fallback == EulerHllcFallback::Rusanov ? "rusanov"
                                                                   : "reject")
                      << '\n';
        }
        else if (options.flux.method == EulerNumericalFlux::Hlle)
            std::cout << "flux,hlle,reject\n";
        else if (options.flux.method == EulerNumericalFlux::Slau2)
            std::cout << "flux,slau2,reject\n";
        else if (options.flux.ausm_plus_up)
        {
            const auto &ausm{*options.flux.ausm_plus_up};
            std::cout << "flux,ausm-plus-up,reject\n"
                      << "ausm-plus-up," << ausm.reference_mach << ',' << ausm.pressure_diffusion << ','
                      << ausm.velocity_diffusion << '\n';
        }
        try
        {
            advance(solver, mesh, options, data.end, cap, matched_snapshots);
        }
        catch (const std::exception &error)
        {
            const auto &d{solver.diagnostics()};
            std::cout << "failed," << d.time << ',' << d.accepted_steps << ',' << d.rejected_steps << '\n';
            throw;
        }
    }
    catch (const std::exception &error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
