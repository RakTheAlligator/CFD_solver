#include "../support/TestUtils.hpp"
#include "cfd/compressible/positivity/detail/AxisymmetricEulerPositivity.hpp"
#include "cfd/compressible/reconstruction/detail/AxisymmetricEulerQuadrature.hpp"
#include "cfd/compressible/solvers/AxisymmetricEulerSolver.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "common/AxisymmetricCellQuadrature.hpp"
#include "compressible/support/EulerTube.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace
{

using namespace cfd;
using namespace cfd::detail;
using namespace cfd::verification;
using cfd::test::require;
using cfd::test::require_near;
using cfd::test::require_throws;
using cfd::test::require_throws_with_message;
const CaloricallyPerfectGas gas{1.4, 1};
constexpr double tolerance{4e-13};
constexpr auto active{EulerPositivity::ConservativeContraction};
using Values = std::array<long double, 4>;

Values components(const ConservativeState &u)
{
    return {u.density, u.momentum_x, u.momentum_r, u.total_energy_density};
}

void check_polynomial(const AxisymmetricEulerReconstruction &fit, const AxisymmetricEulerQuadrature &rule,
                      const Mesh &mesh, const Index cell, const ConservativeState mean,
                      const ConservativeGradient &coefficients, const bool parity, const double scale = 1)
{
    const auto at = [&](Point2 p) { return fit.evaluate(cell, mean, coefficients, p); };
    const auto offsets{mesh.cell_node_offsets()};
    for (const auto f : mesh.cell_faces().subspan(offsets[cell], offsets[cell + 1] - offsets[cell]))
        for (const auto &point : rule.face_points(f))
            (void)gas.evaluate(at(point.point));
    for (const auto &point : rule.source_points(cell))
        (void)gas.evaluate(at(point.point));
    const auto average{integrate_axisymmetric_cell<4>(mesh, cell, [&](long double x, long double r) {
                           return components(at({static_cast<double>(x), static_cast<double>(r)}));
                       }).volume_average()};
    const auto expected{components(mean)};
    for (Index k = 0; k < average.size(); ++k)
        require_near(static_cast<double>(average[k] / scale), static_cast<double>(expected[k] / scale), tolerance,
                     "Contraction preserves volume means");
    if (parity)
    {
        const Point2 p{mesh.cell_centers()[cell].x, 0};
        const auto dr{fit.point_gradient(cell, mean, coefficients, p).dr};
        require(at(p).momentum_r == 0 && dr.density == 0 && dr.momentum_x == 0 && dr.total_energy_density == 0,
                "Contraction must respect polynomial axis parity");
    }
}

void linear_roots()
{
    const auto built{build_mesh(make_euler_tube(4, 4))};
    const auto &mesh{built.mesh};
    const AxisymmetricGeometry geometry{mesh};
    const AxisymmetricEulerReconstruction fit{geometry};
    const AxisymmetricEulerQuadrature rule{geometry, EulerFaceRule::GaussTwoPoint};
    constexpr Index cell{5};
    const double margin{std::sqrt(std::sqrt(std::numeric_limits<double>::epsilon()))};
    for (const double scale : {1e-200, 1., 1e200})
    {
        const ConservativeState mean{scale, 0, 0, 2.5 * scale};
        const ConservativeField field{mesh.cell_count(), mean};
        std::vector<ConservativeGradient> slopes(field.size());
        slopes[cell].dx.density = 16 * scale;
        const auto density{AxisymmetricEulerPositivity::apply(mesh, fit, rule, field, slopes)};
        require(density.corrected_cells == 1 && density.invalid_face_traces > 0 && density.invalid_source_traces > 0,
                "Density violation must be detected in both point families");
        require_near(density.minimum_coefficient, (1 - margin) / 2, tolerance,
                     "Density root follows from the affine face excursion");
        check_polynomial(fit, rule, mesh, cell, mean, slopes[cell], false, scale);

        slopes[cell] = {.dx = {0, 32 * scale, 0, 0}};
        const auto energy{AxisymmetricEulerPositivity::apply(mesh, fit, rule, field, slopes)};
        require(energy.corrected_cells == 1 && energy.root_searches > 0,
                "Positive density with negative internal energy must be corrected");
        require_near(energy.minimum_coefficient, std::sqrt(5 * (1 - margin)) / 4, tolerance,
                     "Pressure root follows from an independently derived quadratic");
        check_polynomial(fit, rule, mesh, cell, mean, slopes[cell], false, scale);
    }

    const ConservativeField field{mesh.cell_count(), {1, 0, 0, 2.5}};
    std::vector<ConservativeGradient> slopes(field.size());
    slopes[cell].dx.density = 1e300;
    const auto very_small{AxisymmetricEulerPositivity::apply(mesh, fit, rule, field, slopes)};
    require_near(very_small.minimum_coefficient / 8e-300, 1 - margin, tolerance,
                 "A very small admissible coefficient must keep its significant bits");
    slopes[cell].dx.density = std::nextafter(8., 9.);
    const auto near_one{AxisymmetricEulerPositivity::apply(mesh, fit, rule, field, slopes)};
    require_near(near_one.minimum_coefficient, 1 - margin, tolerance, "A root near one stays close to one");
}

void inactive_and_invalid_inputs()
{
    for (const auto topology : {EulerTubeCells::Quad, EulerTubeCells::TriangleReversed, EulerTubeCells::AxialHybrid})
    {
        const auto built{build_mesh(make_euler_tube(6, 4, topology))};
        const auto &mesh{built.mesh};
        const AxisymmetricGeometry geometry{mesh};
        const AxisymmetricEulerReconstruction fit{geometry, EulerAxisReconstruction::PolynomialParity};
        const AxisymmetricEulerQuadrature rule{geometry, EulerFaceRule::GaussTwoPoint};
        const auto cold_energy{std::nextafter(.5, 1.)};
        ConservativeField field{mesh.cell_count(), {1, 1, 0, cold_energy}};
        std::vector<ConservativeGradient> slopes(field.size());
        fit.compute_gradients(field, slopes);
        const auto diagnostics{AxisymmetricEulerPositivity::apply(mesh, fit, rule, field, slopes)};
        require(diagnostics == EulerPositivityDiagnostics{}, "Cold admissible uniform flow needs no margin or root");
        check_polynomial(fit, rule, mesh, 0, field.state(0), slopes.front(), true);

        for (Index cell = 0; cell < field.size(); ++cell)
        {
            const auto x{fit.geometry().volume_centers()[cell].x};
            field.set_state(cell, {1, .2, 0, 1 + x * 1e4});
        }
        fit.compute_gradients(field, slopes);
        const auto before{slopes};
        require(AxisymmetricEulerPositivity::apply(mesh, fit, rule, field, slopes) == EulerPositivityDiagnostics{},
                "Admissible reconstructed variation at a large pressure ratio needs no search");
        for (Index cell = 0; cell < field.size(); ++cell)
            require(components(before[cell].dx) == components(slopes[cell].dx) &&
                        components(before[cell].dr) == components(slopes[cell].dr),
                    "Admissible coefficients are unchanged");

        slopes.front().dx.momentum_x = std::numeric_limits<double>::quiet_NaN();
        require_throws<std::invalid_argument>(
            [&] { (void)AxisymmetricEulerPositivity::apply(mesh, fit, rule, field, slopes); },
            "Nonfinite gradient is a caller error");
        field.density().front() = std::numeric_limits<double>::infinity();
        require_throws<EulerStateAdmissibilityError>(
            [&] { (void)AxisymmetricEulerPositivity::apply(mesh, fit, rule, field, slopes); },
            "An invalid mean cannot be corrected by reshaping the polynomial");
    }
}

void parity_reference()
{
    const auto built{build_mesh(make_euler_tube(4, 4, EulerTubeCells::Triangle))};
    const auto &mesh{built.mesh};
    const AxisymmetricGeometry geometry{mesh};
    const AxisymmetricEulerReconstruction fit{geometry, EulerAxisReconstruction::PolynomialParity};
    const AxisymmetricEulerQuadrature rule{geometry, EulerFaceRule::GaussTwoPoint};
    ConservativeField field{mesh.cell_count(), {1, 0, 0, .1}};
    std::vector<ConservativeGradient> slopes(field.size());
    // On the first triangle, the exact volume mean of s*(1-3*s^2/4)
    // with s=r/h is 0.35. Its peak at s=2/3 is seen by a source point
    // while all two-point face abscissae are off that maximum.
    constexpr Point2 top{.25, .25};
    const ConservativeGradient unit{.dr = {.momentum_r = 1}};
    const auto prepare = [&](const double energy) {
        const ConservativeState mean{1, 0, .35, energy};
        field.set_state(0, mean);
        const double anchor{fit.evaluate(0, mean, {}, top).momentum_r};
        const double basis{fit.evaluate(0, {}, unit, top).momentum_r};
        slopes.front().dr.momentum_r = (.25 - anchor) / basis;
        slopes.front().dr.total_energy_density = 0;
        return mean;
    };
    const auto safe{prepare(.1)};
    require(AxisymmetricEulerPositivity::apply(mesh, fit, rule, field, slopes) == EulerPositivityDiagnostics{},
            "Admissible input is preserved even if the basic reference has negative pressure");
    check_polynomial(fit, rule, mesh, 0, safe, slopes.front(), true);

    const auto repairable{prepare(.5 * .43 * .43)};
    const auto repaired{AxisymmetricEulerPositivity::apply(mesh, fit, rule, field, slopes)};
    require(repaired.corrected_cells == 1 && repaired.invalid_face_traces == 0 && repaired.invalid_source_traces == 1 &&
                slopes.front().dr.total_energy_density > 0,
            "An interior source point requires the conservative redistributed-energy parity reference");
    check_polynomial(fit, rule, mesh, 0, repairable, slopes.front(), true);

    (void)prepare(.066);
    require_throws_with_message<EulerPositivityReferenceError>(
        [&] { (void)AxisymmetricEulerPositivity::apply(mesh, fit, rule, field, slopes); }, "parity reference",
        "An admissible mean need not give an admissible parity reference");
}

void transactional_sources()
{
    const auto built{build_mesh(make_euler_tube(4, 4))};
    const auto &mesh{built.mesh};
    const AxisymmetricGeometry geometry{mesh};
    const ConservativeField initial{mesh.cell_count(), {1, 0, 0, 2.5}};
    const AxisymmetricEulerOptions options{.cfl = .5,
                                           .maximum_step_attempts = 1,
                                           .time_integrator = EulerTimeIntegrator::SspRk2,
                                           .spatial_mode = EulerSpatialDiscretization::PolynomialParity,
                                           .positivity = active};
    constexpr double dt{1. / 64};
    for (const bool first : {true, false})
    {
        std::vector<EulerIntegralQuantities> sources(initial.size());
        for (Index cell = 0; cell < sources.size(); ++cell)
        {
            const double volume{geometry.cell_volumes()[cell]};
            if (first)
                sources[cell].momentum_r =
                    3. * volume / dt; // Leaves energy unchanged but makes internal energy negative.
            else
                sources[cell].energy = -1.5 * volume / dt; // E^1=1, E^2=-.5, and their SSP average with E^n is 1.
        }
        AxisymmetricEulerSolver solver{mesh, initial, gas, euler_tube_conditions(), options, sources};
        auto expected{solver.diagnostics()};
        require_throws_with_message<std::runtime_error>([&] { solver.step(dt); },
                                                        first ? "first stage" : "second-stage update",
                                                        "An inadmissible Euler stage must reject SSP-RK2");
        ++expected.rejected_steps;
        require(solver.diagnostics() == expected, "A rejected stage must preserve accepted diagnostics and time");
        for (Index cell = 0; cell < initial.size(); ++cell)
            require(components(solver.state().state(cell)) == components(initial.state(cell)),
                    "Rejected stage cannot change any accepted mean");
        if (!first)
        {
            auto retry_options{options};
            retry_options.maximum_step_attempts = 2;
            AxisymmetricEulerSolver retry{mesh, initial, gas, euler_tube_conditions(), retry_options, sources};
            const auto &result{retry.step(dt)};
            require(result.time_step == dt / 2 && result.rejected_steps == 1, "The whole step must be halved once");
            require_near(result.balance_error.energy, 0, tolerance, "Recovered step preserves the energy balance");
        }
    }
}

void boundary_and_forward_euler()
{
    const auto built{build_mesh(make_euler_tube(6, 4, EulerTubeCells::AxialHybrid))};
    const auto &mesh{built.mesh};
    const auto mean{gas.to_conservative({1, .25, 0, 1})};
    const ConservativeField field{mesh.cell_count(), mean};
    const AxisymmetricEulerOptions options{.spatial_mode = EulerSpatialDiscretization::Linear, .positivity = active};
    AxisymmetricEulerSolver solver{mesh, field, gas, euler_tube_conditions(), options};
    const auto &result{solver.step(.001)};
    require(result.time == .001 && result.positivity == EulerPositivityDiagnostics{},
            "Forward Euler must preserve an admissible uniform hybrid reconstruction");
    for (Index cell = 0; cell < field.size(); ++cell)
        require_near(solver.state().momentum_r()[cell], 0, tolerance, "Uniform flow balances the radial source");

    using Boundary = EulerBoundaryConditionType;
    const EulerBoundaryConditions incompatible{
        4, {Boundary::Axis, Boundary::SlipWall, Boundary::Transmissive, Boundary::SupersonicOutlet}};
    AxisymmetricEulerSolver bad{mesh, field, gas, incompatible, options};
    const auto before{bad.diagnostics()};
    require_throws<EulerBoundaryCompatibilityError>([&] { (void)bad.step(.001); },
                                                    "Positive interior traces cannot fix an invalid outlet regime");
    require(bad.diagnostics() == before, "An incompatible accepted boundary takes no trial steps");
}

} // namespace

int main()
{
    using cfd::test::run_test;
    const int roots{run_test("Independent density and pressure roots", linear_roots)};
    const int inactive{run_test("Admissible, cold and nonfinite states", inactive_and_invalid_inputs)};
    const int parity{run_test("Parity reference and source-only positivity violation", parity_reference)};
    const int stages{run_test("Conservative rejection of Euler stages with sources", transactional_sources)};
    const int boundary{run_test("Independent Forward Euler and boundary contracts", boundary_and_forward_euler)};
    return cfd::test::finish_tests(roots + inactive + parity + stages + boundary, "Euler positivity");
}
