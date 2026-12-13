#include "../support/TestUtils.hpp"
#include "cfd/compressible/solvers/AxisymmetricEulerSolver.hpp"
#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"
#include "common/AxisymmetricCellQuadrature.hpp"
#include "common/VerificationStatistics.hpp"
#include "common/VolumeErrorNorms.hpp"
#include "compressible/support/RadialExpansionStudy.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <locale>
#include <numbers>
#include <span>
#include <vector>

namespace
{
using namespace cfd;
using namespace cfd::verification;
using cfd::test::require;
using cfd::test::require_near;
using Clock = std::chrono::steady_clock;

constexpr double gamma{1.4};
constexpr double tolerance{2e-12};
constexpr std::array radial_sizes{4U, 8U, 16U, 32U, 64U};

std::array<double, 4> components(const ConservativeState &u)
{
    return {u.density, u.momentum_x, u.momentum_r, u.total_energy_density};
}

void test_polygon_projection()
{
    const auto moments = [](long double x, long double r) {
        return std::array{x, r, r * r, std::pow(x, 8) * std::pow(r, 7)};
    };
    constexpr std::array rectangle{Point2{0, 0}, Point2{2, 0}, Point2{2, 1}, Point2{0, 1}};
    const auto rect{integrate_axisymmetric_cell<4>(rectangle, moments)};
    require_near(rect.area, 2, tolerance, "Rectangle meridional area");
    require_near(rect.volume, 2 * std::numbers::pi, tolerance, "Cylinder volume");
    require_near(rect.meridional[1] / rect.area, .5, tolerance, "Rectangle meridional mean r");
    require_near(rect.meridional[2] / rect.area, 1.0 / 3, tolerance, "Rectangle meridional mean r squared");
    require_near(rect.volume_average()[1], 2.0 / 3, tolerance, "Cylinder volume mean r");
    require_near(rect.volume_average()[2], .5, tolerance, "Cylinder volume mean r squared");
    const auto at_centroid{moments(1, .5)};
    require_near(at_centroid[2], .25, 0, "Point r squared at rectangle centroid");

    constexpr std::array triangle{Point2{0, 0}, Point2{1, 0}, Point2{0, 1}};
    const auto tri{integrate_axisymmetric_cell<4>(triangle, moments)};
    require_near(tri.area, .5, tolerance, "Triangle meridional area");
    require_near(tri.volume, std::numbers::pi / 3, tolerance, "Cone volume");
    require_near(tri.volume_average()[0], .25, tolerance, "Cone axial centroid");
    require_near(tri.volume_average()[1], .5, tolerance, "Cone volume mean r");
    // On x+r<=1, the unweighted monomial integral is a! b!/(a+b+2)!.
    const long double exact_high{2 * std::numbers::pi_v<long double> * std::tgamma(9.0L) * std::tgamma(9.0L) /
                                 std::tgamma(19.0L)};
    require_near(tri.revolved[3] / exact_high, 1, tolerance, "Weighted degree-15 simplex monomial");

    constexpr std::array trapezoid{Point2{0, 0}, Point2{1, 0}, Point2{1, 2}, Point2{0, 1}};
    const auto trap{integrate_axisymmetric_cell<4>(trapezoid, moments)};
    require_near(trap.area, 1.5, tolerance, "Trapezoid meridional area");
    require_near(trap.volume, 7 * std::numbers::pi / 3, tolerance, "Trapezoid volume from axial integration");
    require_near(trap.volume_average()[0], 17.0 / 28, tolerance, "Trapezoid volume mean x");
    require_near(trap.volume_average()[1], 15.0 / 14, tolerance, "Trapezoid volume mean r");

    const RadialExpansionExact exact;
    for (const auto bounds : {std::array{0., .2}, std::array{.2, .7}, std::array{1., 1.000001}})
    {
        const auto [ri, ro]{bounds};
        const std::array annulus{Point2{0, ri}, Point2{1, ri}, Point2{1, ro}, Point2{0, ro}};
        const auto reference{exact.cell_average(ri, ro, .25)};
        const auto integral{integrate_axisymmetric_cell<4>(annulus, [&](long double, long double r) {
            const auto u{exact.point_state(static_cast<double>(r), .25)};
            return std::array<long double, 4>{u.density, u.momentum_x, u.momentum_r, u.total_energy_density};
        })};
        const auto expected{components(reference)};
        const auto actual{integral.volume_average()};
        for (Index n = 0; n < expected.size(); ++n)
            require_near(actual[n], expected[n], tolerance, "Annular conservative average from closed moments");
    }
}

void test_pressure_source_defect()
{
    constexpr Index nx{2};
    constexpr double beta{.75};
    std::cout << "pressure nr axis_source axis_total away_source away_total\n";
    for (const Index nr : radial_sizes)
    {
        const RadialGrid grid{.nx = nx, .nr = nr};
        const auto built{build_radial_grid(grid)};
        const auto &mesh{built.mesh};
        const double h{1.0 / nr};
        ConservativeField exact{mesh.cell_count()};
        for (Index cell = 0; cell < exact.size(); ++cell)
        {
            const auto integral{integrate_axisymmetric_cell<1>(
                mesh, cell, [](long double, long double r) { return std::array{1 + beta * r * r}; })};
            exact.set_state(cell, {1, 0, 0, static_cast<double>(integral.volume_average()[0] / (gamma - 1))});
        }
        detail::AxisymmetricEulerSpatialOperator op{mesh, {gamma, 1.0}, radial_conditions()};
        op.assemble(exact);
        const double integrated_source{2 * std::numbers::pi * (1 + beta * (1.0 / 3 + h * h / 6))};
        require_near(op.radial_source(), integrated_source, tolerance, "Integrated nonuniform pressure source");
        std::cout << "pressure " << nr;
        for (const Index row : {Index{0}, nr / 2})
        {
            const Index cell{row * nx};
            const double ri{row * h}, ro{ri + h}, m{(ri + ro) / 2};
            const double volume{radial_cell_volume(grid, cell)};
            // Centered pressure fluxes from the closed annular p averages of adjacent cells.
            // At the axis the inner contribution vanishes regardless of its pressure.
            const double outward_rate{
                (ro * (1 + beta * (ro * ro + h * h / 2)) - ri * (1 + beta * (ri * ri + h * h / 2))) / (m * h)};
            const double residual{op.residual().state(cell).momentum_r / volume};
            const double recovered_source{residual + outward_rate};
            const double continuous_source{(1 + beta * (m * m + h * h / 12)) / m};
            const double source_defect{recovered_source - continuous_source};
            const double exact_rate{-2 * beta * (m + h * h / (12 * m))};
            const double total_defect{residual - exact_rate};
            require_near(op.geometry().cell_volumes()[cell], volume, tolerance, "Independent annulus volume");
            require_near(source_defect, beta * h * h / (6 * m), tolerance, "Nonuniform radial pressure source defect");
            require_near(total_defect, -beta * h * h / (3 * m), tolerance, "Combined pressure/source defect");
            if (row == 0)
                require_near(source_defect / h, beta / 3, tolerance, "Axis source defect divided by h");
            std::cout << ' ' << source_defect << ' ' << total_defect;
        }
        std::cout << '\n';
    }
}

void test_radial_rusanov_defect()
{
    constexpr Index nx{2};
    constexpr double time{.25};
    const RadialExpansionExact exact;
    const auto [rho, p, b]{exact.values(time)};
    const double limit{(8.0 / 9) * rho * b * std::sqrt(gamma * p / rho)};
    std::cout << "radial nr alpha dissipation prediction centered_defect total_defect\n";
    double previous_gap{};
    for (const Index nr : radial_sizes)
    {
        const RadialGrid grid{.nx = nx, .nr = nr};
        const auto built{build_radial_grid(grid)};
        const auto &mesh{built.mesh};
        const double h{1.0 / nr};
        ConservativeField field{mesh.cell_count()};
        for (Index cell = 0; cell < field.size(); ++cell)
        {
            const auto bounds{radial_bounds(grid, cell)};
            field.set_state(cell, exact.cell_average(bounds[0], bounds[1], time));
        }
        detail::AxisymmetricEulerSpatialOperator op{mesh, {gamma, 1.0}, radial_conditions()};
        op.assemble(field);
        // Integral of r^2 divided by integral of r on [0,h] and [h,2h].
        const double mu_left{2 * h / 3}, mu_right{14 * h / 9};
        // EOS of each exact conservative average includes its within-cell kinetic variance.
        const double p_left{exact.projected_pressure(0, h, time)};
        const double p_right{exact.projected_pressure(h, 2 * h, time)};
        const double u_left{b * mu_left}, u_right{b * mu_right};
        const auto averaged_pressure = [](const ConservativeState &u) {
            return (gamma - 1) * (u.total_energy_density - u.momentum_r * u.momentum_r / (2 * u.density));
        };
        require_near(p_left, averaged_pressure(field.state(0)), tolerance, "Left annulus pressure from its moments");
        require_near(p_right, averaged_pressure(field.state(nx)), tolerance, "Right annulus pressure from its moments");
        const double alpha{
            std::max(u_left + std::sqrt(gamma * p_left / rho), u_right + std::sqrt(gamma * p_right / rho))};
        const double centered{(p_left - p_right - rho * (u_left * u_left + u_right * u_right)) / h};
        const double exact_rate{-3 * rho * b * b * mu_left};
        const double total{op.residual().state(0).momentum_r / radial_cell_volume(grid, 0)};
        const double dissipation{total - centered};
        const double predicted{(8.0 / 9) * alpha * rho * b};
        const double centered_defect{centered - exact_rate};
        require_near(centered_defect / h, -(gamma + 69) * rho * b * b / 81, tolerance,
                     "Centered flux and geometric source defect divided by h");
        require_near((field.state(nx).momentum_r - field.state(0).momentum_r) / h, (8.0 / 9) * rho * b, tolerance,
                     "Projected momentum jump");
        require_near(dissipation, predicted, tolerance, "Axis Rusanov dissipation from the production residual");
        const double gap{std::abs(dissipation - limit)};
        require(gap > 0 && (nr == radial_sizes.front() || gap < previous_gap),
                "Axis dissipation did not approach its limit.");
        previous_gap = gap;
        std::cout << "radial " << nr << ' ' << alpha << ' ' << dissipation << ' ' << predicted << ' ' << centered_defect
                  << ' ' << total - exact_rate << '\n';
    }
    std::cout << "radial_limit " << limit << '\n';
}

constexpr double wave_speed{.5};
constexpr long double wave_center{.375L}, wave_half_width{.125L};
constexpr long double wave_amplitude{.05L}, wave_radial_amplitude{.2L};
constexpr double final_time{.125};
constexpr std::array<Index, 4> time_steps{64, 128, 256, 512};

ConservativeField project_entropy_wave(const Mesh &mesh, const double time, std::span<double> volumes)
{
    ConservativeField field{mesh.cell_count()};
    long double mass{}, volume{};
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        // At t=0 and t=T the support endpoints are cell faces on this fixture.
        const auto integral{integrate_axisymmetric_cell<4>(mesh, cell, [time](long double x, long double r) {
            const long double z{(x - wave_center - wave_speed * time) / wave_half_width};
            const long double bump{std::abs(z) < 1 ? std::pow(1 - z * z, 6) : 0};
            const long double rho{1 + wave_amplitude * (1 + wave_radial_amplitude * r * r) * bump};
            return std::array{rho, wave_speed * rho, 0.0L, 1.0L / (gamma - 1) + .5L * wave_speed * wave_speed * rho};
        })};
        const auto u{integral.volume_average()};
        field.set_state(cell, {static_cast<double>(u[0]), static_cast<double>(u[1]), static_cast<double>(u[2]),
                               static_cast<double>(u[3])});
        volumes[cell] = static_cast<double>(integral.volume);
        mass += integral.revolved[0];
        volume += integral.volume;
    }
    // Integration by parts gives I_n=(2n)/(2n+1)*I_{n-1}, I_0=2.
    long double bump_integral{2};
    for (int n = 1; n <= 6; ++n)
        bump_integral *= (2.0L * n) / (2 * n + 1);
    require_near(volume, std::numbers::pi, tolerance, "Analytic tube volume");
    const long double radial_average{1 + wave_radial_amplitude / 2};
    require_near(mass / volume, 1 + wave_amplitude * radial_average * wave_half_width * bump_integral, tolerance,
                 "Analytic entropy-wave mass");
    return field;
}

auto norms(std::span<const double> volumes, const ConservativeField &a, const ConservativeField &b)
{
    VolumeErrorAccumulator<4> errors;
    for (Index cell = 0; cell < a.size(); ++cell)
    {
        const auto u{components(a.state(cell))}, v{components(b.state(cell))};
        errors.add(volumes[cell], {u[0] - v[0], u[1] - v[1], u[2] - v[2], u[3] - v[3]});
    }
    return errors.finish();
}

void print_norms(const char *label, const double dt, const std::array<VolumeErrorNorms, 4> &values)
{
    for (Index n = 0; n < values.size(); ++n)
        std::cout << label << ' ' << dt << ' ' << n << ' ' << values[n].l1 << ' ' << values[n].rms << ' '
                  << values[n].linf << '\n';
}

void test_fixed_mesh_time_order(const EulerTimeIntegrator integrator, const EulerSpatialDiscretization spatial_mode)
{
    constexpr Index nx{32}, nr{8};
    const auto prepare_start{Clock::now()};
    const auto deadline{prepare_start + std::chrono::seconds{30}};
    const auto built{build_mesh(make_euler_tube(nx, nr))};
    const auto &mesh{built.mesh};
    std::array<double, nx * nr> volumes{};
    const auto initial{project_entropy_wave(mesh, 0, volumes)};
    const auto exact{project_entropy_wave(mesh, final_time, volumes)};
    using Type = EulerBoundaryConditionType;
    const auto farfield{EulerBoundaryCondition::farfield({1, wave_speed, 0, 1})};
    const EulerBoundaryConditions bc{4, {Type::Axis, Type::SlipWall, farfield, farfield}};
    std::vector<ConservativeField> solutions;
    solutions.reserve(time_steps.size());
    const auto solve_start{Clock::now()};
    for (Index level = 0; level < time_steps.size(); ++level)
    {
        const Index count{time_steps[level]};
        const double dt{final_time / count};
        AxisymmetricEulerSolver solver{mesh,
                                       initial,
                                       {gamma, 1.0},
                                       bc,
                                       {.cfl = .4,
                                        .maximum_step_attempts = 1,
                                        .maximum_steps = count,
                                        .maximum_rejected_steps = 1,
                                        .time_integrator = integrator,
                                        .spatial_mode = spatial_mode}};
        for (Index step = 1; step <= count; ++step)
        {
            require(Clock::now() < deadline, "Entropy wave exceeded its fixed 30-second budget.");
            const double target{step * dt};
            const auto &d{solver.step(target)};
            require(d.time == target && d.time_step == dt && d.accepted_steps == step && d.rejected_steps == 0,
                    "Entropy wave did not accept exactly the requested fixed step.");
        }
        require(solver.diagnostics().time == final_time, "Entropy solutions must share the final time.");
        solutions.emplace_back(solver.state());
    }
    const auto report_start{Clock::now()};
    const bool rk2{integrator == EulerTimeIntegrator::SspRk2};
    std::cout << "entropy_scheme " << (rk2 ? "ssprk2" : "forward_euler") << ' '
              << (spatial_mode == EulerSpatialDiscretization::Constant ? "constant" : "linear") << '\n';
    std::cout << "temporal kind dt component l1 rms linf (0=rho 1=rhou 2=rhov 3=energy)\n";
    std::array<double, 4> previous{};
    for (Index level = 0; level < time_steps.size(); ++level)
    {
        const double dt{final_time / time_steps[level]};
        const auto error{norms(volumes, solutions[level], exact)};
        print_norms("exact_error", dt, error);
        require(error[2].linf < tolerance, "Entropy wave generated radial momentum.");
        if (rk2)
        {
            for (Index cell = 0; cell < initial.size(); ++cell)
            {
                const auto u{solutions[level].state(cell)};
                require_near(u.momentum_x, wave_speed * u.density, tolerance, "Entropy axial momentum relation.");
                require_near(u.total_energy_density, 1 / (gamma - 1) + .5 * wave_speed * wave_speed * u.density,
                             tolerance, "Entropy energy relation.");
            }
        }
        if (level + 1 == time_steps.size())
            break;
        const auto delta{norms(volumes, solutions[level], solutions[level + 1])};
        print_norms("step_difference", dt, delta);
        require(delta[2].linf < tolerance, "Time refinement changed invariant radial momentum.");
        for (const Index n : {Index{0}, Index{1}, Index{3}})
        {
            if (rk2 && n != 0)
                continue; // Only density is independent in this entropy mode.
            require(delta[n].rms > 1e-12, "Time differences are below the interpretation floor.");
            if (level > 0)
            {
                const auto p{observed_order(previous[n], delta[n].rms, 2 * dt, dt)};
                if (!p)
                    cfd::test::fail("Time order is not representable.");
                std::cout << "time_order " << dt << ' ' << n << ' ' << *p << '\n';
                const double expected{rk2 ? 2.0 : 1.0};
                require(std::abs(*p - expected) <= .2, "Observed entropy-wave time order is inconsistent.");
            }
            previous[n] = delta[n].rms;
        }
    }
    const auto end{Clock::now()};
    std::cout << "entropy_seconds prepare " << std::chrono::duration<double>(solve_start - prepare_start).count()
              << " advance " << std::chrono::duration<double>(report_start - solve_start).count() << " report "
              << std::chrono::duration<double>(end - report_start).count() << '\n';
}

} // namespace

int main()
{
    std::cout.imbue(std::locale::classic());
    std::cout << std::scientific << std::setprecision(10);
    int failures{};
    failures +=
        cfd::test::run_test("independent polygon integrals and conservative projection", test_polygon_projection);
    failures +=
        cfd::test::run_test("nonuniform pressure source near and away from the axis", test_pressure_source_defect);
    failures += cfd::test::run_test("first-ring Rusanov dissipation", test_radial_rusanov_defect);
    failures += cfd::test::run_test("fixed-mesh Euler time convergence", [] {
        test_fixed_mesh_time_order(EulerTimeIntegrator::ForwardEuler, EulerSpatialDiscretization::Constant);
    });
    failures += cfd::test::run_test("fixed-mesh SSP-RK2 time convergence with constant reconstruction", [] {
        test_fixed_mesh_time_order(EulerTimeIntegrator::SspRk2, EulerSpatialDiscretization::Constant);
    });
    failures += cfd::test::run_test("fixed-mesh SSP-RK2 time convergence with linear reconstruction", [] {
        test_fixed_mesh_time_order(EulerTimeIntegrator::SspRk2, EulerSpatialDiscretization::Linear);
    });
    return cfd::test::finish_tests(failures, "axisymmetric Euler verification");
}
