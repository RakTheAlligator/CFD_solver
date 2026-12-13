#include "../support/TestUtils.hpp"
#include "cfd/compressible/limiters/detail/AxisymmetricEulerLimiter.hpp"
#include "cfd/compressible/reconstruction/detail/AxisymmetricEulerQuadrature.hpp"
#include "cfd/compressible/solvers/AxisymmetricEulerSolver.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "common/AxisymmetricCellQuadrature.hpp"
#include "compressible/support/EulerTube.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace
{
using namespace cfd;
using namespace cfd::detail;
using namespace cfd::verification;
using cfd::test::require;
using cfd::test::require_near;
using cfd::test::require_throws;
constexpr double tolerance{2e-12};
constexpr EulerReconstructionLimiterOptions strict{.method = ReconstructionLimiter::NishikawaR3, .regularization = 0};
constexpr EulerReconstructionLimiterOptions regularized{.method = ReconstructionLimiter::NishikawaR3};
using Values = std::array<long double, 4>;

Values values(const ConservativeState &u)
{
    return {u.density, u.momentum_x, u.momentum_r, u.total_energy_density};
}

ConservativeState state(const Values &u)
{
    return {static_cast<double>(u[0]), static_cast<double>(u[1]), static_cast<double>(u[2]), static_cast<double>(u[3])};
}

RawMeshData distorted(const EulerTubeCells cells, const bool parity)
{
    auto input{make_euler_tube(8, 4, cells)};
    for (auto &point : input.nodes)
    {
        const auto [x, r]{point};
        point = {x + .12 * r + .02 * x * r, (parity ? 0. : .25) + r * (1 + .14 * x)};
    }
    return input;
}

enum class Profile : std::uint8_t
{
    Affine,
    Extremum,
    Jump
};

Values profile(const Profile shape, const bool parity, const long double x, const long double r)
{
    const long double radial{parity ? r * r : r};
    if (shape == Profile::Jump)
    {
        const bool right{x >= .5};
        return {right ? 2.L : .8L, right ? .2L : -.1L, (parity ? r : 1.L) * (right ? .44L : .08L), right ? 8.L : 3.L};
    }
    const auto q{shape == Profile::Affine ? x : (x - .5L) * (x - .5L)};
    return {1 + .1L * q + .2L * radial, .3L + .15L * q, (parity ? r : 1.L) * (.02L + .07L * q + .1L * radial),
            4 + .11L * q + .16L * radial};
}

void check_reconstruction(const Mesh &mesh, const bool parity, const Profile shape, const EulerLimiterBounds policy)
{
    const AxisymmetricGeometry geometry{mesh};
    const AxisymmetricEulerReconstruction fit{geometry, parity ? EulerAxisReconstruction::PolynomialParity
                                                               : EulerAxisReconstruction::Unconstrained};
    const AxisymmetricEulerQuadrature rule{geometry, EulerFaceRule::GaussTwoPoint};
    auto options{strict};
    options.bounds = policy;
    const AxisymmetricEulerLimiter limiter{geometry, fit, rule, options};
    const CaloricallyPerfectGas gas{1.4, 1};
    ConservativeField field{mesh.cell_count()};
    std::vector<ConservativeGradient> gradients(field.size());
    std::vector<EulerLimiterCell> diagnostics(field.size());
    for (Index cell = 0; cell < field.size(); ++cell)
        field.set_state(cell, state(integrate_axisymmetric_cell<4>(mesh, cell, [&](long double x, long double r) {
                                        return profile(shape, parity, x, r);
                                    }).volume_average()));
    fit.compute_gradients(field, gradients);
    const auto unlimited{gradients};
    limiter.apply(field, gradients, diagnostics);
    bool contracted{};
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        const auto evaluate = [&](Point2 p) { return fit.evaluate(cell, field.state(cell), gradients[cell], p); };
        const auto &bounds{diagnostics[cell]};
        const auto reference{values(field.state(cell))};
        const auto retained{integrate_axisymmetric_cell<4>(mesh, cell, [&](const long double x, const long double r) {
                                return values(evaluate({static_cast<double>(x), static_cast<double>(r)}));
                            }).volume_average()};
        for (Index k = 0; k < retained.size(); ++k)
        {
            require_near(static_cast<double>(retained[k]), static_cast<double>(reference[k]), tolerance,
                         "R3 must preserve the physical conservative volume mean");
            const auto theta{bounds.coefficient[k]};
            require(std::isfinite(theta) && theta >= 0 && theta <= 1, "R3 coefficients must be finite and bounded");
            contracted |= theta < .999;
        }
        if (parity)
        {
            const Point2 p{mesh.cell_centers()[cell].x, 0};
            const auto slope{fit.point_gradient(cell, field.state(cell), gradients[cell], p)};
            require(evaluate(p).momentum_r == 0 && slope.dr.density == 0 && slope.dr.momentum_x == 0 &&
                        slope.dr.total_energy_density == 0,
                    "Limiting must preserve the axis parity of the basis");
        }
        const auto check_point = [&](const Point2 p) {
            const auto u{evaluate(p)};
            (void)gas.evaluate(u); // This fixture remains admissible at all sampled points.
            auto sampled{values(u)};
            if (parity)
                sampled[2] /= p.y;
            for (Index k = 0; k < sampled.size(); ++k)
                require(sampled[k] >= bounds.lower[k] - tolerance && sampled[k] <= bounds.upper[k] + tolerance,
                        "Unregularized R3 must satisfy the envelope in its own coordinates");
            if (shape == Profile::Affine)
            {
                const auto exact{profile(shape, parity, p.x, p.y)};
                const auto initial{values(fit.evaluate(cell, field.state(cell), unlimited[cell], p))};
                for (Index k = 0; k < exact.size(); ++k)
                    require_near(static_cast<double>(initial[k]), static_cast<double>(exact[k]), tolerance,
                                 "The underlying basis must reproduce the affine or parity field");
            }
        };
        const auto offsets{mesh.cell_node_offsets()};
        for (const auto face : mesh.cell_faces().subspan(offsets[cell], offsets[cell + 1] - offsets[cell]))
            for (const auto &point : rule.face_points(face))
                check_point(point.point);
        for (const auto &point : rule.source_points(cell))
            check_point(point.point);
    }
    require(contracted, "The profile must exercise attenuation somewhere on the distorted mesh");
}

void polynomial_contract()
{
    for (const auto topology : {EulerTubeCells::Quad, EulerTubeCells::Triangle, EulerTubeCells::TriangleReversed,
                                EulerTubeCells::AxialHybrid})
        for (const bool parity : {false, true})
        {
            const auto built{build_mesh(distorted(topology, parity))};
            for (const auto policy : {EulerLimiterBounds::FaceNeighbors, EulerLimiterBounds::ReconstructionStencil,
                                      EulerLimiterBounds::VertexNeighbors})
                for (const auto shape : {Profile::Affine, Profile::Extremum, Profile::Jump})
                    check_reconstruction(built.mesh, parity, shape, policy);
        }
}

void diagonal_bounds()
{
    const auto built{build_mesh(make_euler_tube(8, 8))};
    const auto &mesh{built.mesh};
    const AxisymmetricGeometry geometry{mesh};
    const AxisymmetricEulerReconstruction fit{geometry};
    const AxisymmetricEulerQuadrature rule{geometry, EulerFaceRule::GaussTwoPoint};
    ConservativeField field{mesh.cell_count()};
    std::vector<ConservativeGradient> gradients(field.size());
    std::vector<EulerLimiterCell> diagnostics(field.size());
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        const auto center{fit.geometry().volume_centers()[cell]};
        field.set_state(cell, {1 + center.x + center.y, 0, 0, 5});
    }

    auto options{strict};
    for (const auto policy : {EulerLimiterBounds::FaceNeighbors, EulerLimiterBounds::ReconstructionStencil,
                              EulerLimiterBounds::VertexNeighbors})
    {
        options.bounds = policy;
        const AxisymmetricEulerLimiter limiter{geometry, fit, rule, options};
        fit.compute_gradients(field, gradients);
        limiter.apply(field, gradients, diagnostics);
        constexpr Index interior{36};
        const auto &r{diagnostics[interior]};
        const auto &face{r.face_ratios[0]}, &source{r.source_ratios[0]};
        require(face.count[0] == 0 && face.count[2] > 0 && source.count[2] > 0,
                "Both point families see sufficient support for some affine slopes");
        if (policy == EulerLimiterBounds::VertexNeighbors)
            require(face.count[2] == 8 && source.count[2] == 4 && r.coefficient[0] == 1,
                    "Real diagonal neighbors saturate the interior affine slopes");
        else
            require(face.count[1] > 0 && r.coefficient[0] < .95,
                    "Face-only support contracts the exact diagonal gradient");
        require(diagnostics.front().face_ratios[0].count[0] > 0 && diagnostics.front().coefficient[0] == 0,
                "The unilateral axis corner has no support for the negative affine excursion");
    }
}

void affine_saturation_and_units()
{
    const auto built{build_mesh(make_euler_tube(8, 4))};
    const auto &mesh{built.mesh};
    const AxisymmetricGeometry geometry{mesh};
    const AxisymmetricEulerReconstruction fit{geometry, EulerAxisReconstruction::PolynomialParity};
    const AxisymmetricEulerQuadrature rule{geometry, EulerFaceRule::GaussTwoPoint};
    const AxisymmetricEulerLimiter limiter{geometry, fit, rule, strict};
    ConservativeField field{mesh.cell_count()};
    std::vector<ConservativeGradient> gradients(field.size());
    std::vector<EulerLimiterCell> diagnostics(field.size());
    for (Index cell = 0; cell < field.size(); ++cell)
        field.set_state(cell, {1 + mesh.cell_centers()[cell].x, .3, 0, 4});
    fit.compute_gradients(field, gradients);
    limiter.apply(field, gradients, diagnostics);
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        const auto x{mesh.cell_centers()[cell].x};
        if (x > .125 && x < .875)
            require_near(diagnostics[cell].coefficient[0], 1, tolerance,
                         "Symmetric axial support saturates for affine density");
    }

    auto scaled_input{make_euler_tube(8, 4)};
    constexpr double length{.5}, density{1024}, speed{.125};
    for (auto &point : scaled_input.nodes)
        point = {length * point.x, length * point.y};
    const auto scaled_built{build_mesh(std::move(scaled_input))};
    const AxisymmetricGeometry scaled_geometry{scaled_built.mesh};
    const AxisymmetricEulerReconstruction scaled_fit{scaled_geometry, EulerAxisReconstruction::PolynomialParity};
    const AxisymmetricEulerQuadrature scaled_rule{scaled_geometry, EulerFaceRule::GaussTwoPoint};
    const AxisymmetricEulerLimiter original{geometry, fit, rule, regularized};
    const AxisymmetricEulerLimiter converted{scaled_geometry,
                                             scaled_fit,
                                             scaled_rule,
                                             {.method = ReconstructionLimiter::NishikawaR3,
                                              .reference_length = length,
                                              .reference_density = density,
                                              .reference_speed = speed}};
    ConservativeField dimensional{field.size()};
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        const auto u{profile(Profile::Extremum, true, fit.geometry().volume_centers()[cell].x,
                             fit.geometry().volume_centers()[cell].y)};
        field.set_state(cell, state(u));
        dimensional.set_state(cell, state({density * u[0], density * speed * u[1], density * speed * u[2],
                                           density * speed * speed * u[3]}));
    }
    fit.compute_gradients(field, gradients);
    original.apply(field, gradients, diagnostics);
    std::vector<EulerLimiterCell> scaled_diagnostics(field.size());
    scaled_fit.compute_gradients(dimensional, gradients);
    converted.apply(dimensional, gradients, scaled_diagnostics);
    for (Index cell = 0; cell < field.size(); ++cell)
        for (Index k = 0; k < diagnostics[cell].coefficient.size(); ++k)
            require_near(scaled_diagnostics[cell].coefficient[k], diagnostics[cell].coefficient[k], tolerance,
                         "Physical length, density and speed scales must cancel in the limiter");
}

void uniform_and_balance()
{
    const auto built{build_mesh(make_euler_tube(8, 4, EulerTubeCells::AxialHybrid))};
    const auto &mesh{built.mesh};
    const CaloricallyPerfectGas gas{1.4, 1};
    ConservativeField field{mesh.cell_count(), gas.to_conservative({1, .35, 0, 1})};
    for (const auto mode : {EulerSpatialMode::Linear, EulerSpatialMode::PolynomialParity})
    {
        const AxisymmetricEulerSpatialOperator standard{mesh, gas, euler_tube_conditions(), mode};
        AxisymmetricEulerSpatialOperator limited{
            mesh, gas, euler_tube_conditions(), mode, EulerStencilExtent::Automatic, regularized};
        const AxisymmetricEulerQuadrature quadrature{standard.geometry(), EulerFaceRule::GaussTwoPoint};
        const AxisymmetricEulerReconstruction fit{standard.geometry(), mode == EulerSpatialMode::PolynomialParity
                                                                           ? EulerAxisReconstruction::PolynomialParity
                                                                           : EulerAxisReconstruction::Unconstrained};
        const AxisymmetricEulerLimiter limiter{standard.geometry(), fit, quadrature, regularized};
        std::vector<ConservativeGradient> gradients(field.size());
        std::vector<EulerLimiterCell> diagnostics(field.size());
        fit.compute_gradients(field, gradients);
        limiter.apply(field, gradients, diagnostics);
        for (const auto &cell : diagnostics)
            require(cell.coefficient == std::array{1., 1., 1., 1.}, "Uniform fields must be left unchanged");

        EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};
        limited.assemble_traced(field, trace);
        for (Index cell = 0; cell < field.size(); ++cell)
            for (const auto q : values(limited.residual().state(cell)))
                require(std::abs(q) / limited.geometry().cell_volumes()[cell] < tolerance, "Uniform balance");
    }

    for (Index cell = 0; cell < field.size(); ++cell)
        field.set_state(cell, gas.to_conservative(mesh.cell_centers()[cell].x < .5 ? PrimitiveState{1, 0, 0, 1}
                                                                                   : PrimitiveState{.125, 0, 0, .1}));
    AxisymmetricEulerSolver solver{mesh,
                                   field,
                                   gas,
                                   euler_tube_conditions(),
                                   {.time_integrator = EulerTimeIntegrator::SspRk2,
                                    .spatial_mode = EulerSpatialDiscretization::PolynomialParity,
                                    .limiter = regularized}};
    const auto &accepted{solver.step(1. / 4096)};
    const auto &d{accepted.balance_error};
    for (const auto value : {d.mass, d.momentum_x, d.momentum_r, d.energy})
        require(std::abs(value) < tolerance, "Limited SSP-RK2 must preserve the physical balance");
    require(accepted.accepted_steps == 1 && accepted.rejected_steps == 0, "Sod startup admissibility");
}

void incompatible_options()
{
    const auto built{build_mesh(make_euler_tube(4, 4))};
    const auto &mesh{built.mesh};
    const CaloricallyPerfectGas gas{1.4, 1};
    for (const auto mode : {EulerSpatialMode::Constant, EulerSpatialMode::LinearRegularAxis})
        require_throws<std::invalid_argument>(
            [&] {
                (void)AxisymmetricEulerSpatialOperator{
                    mesh, gas, euler_tube_conditions(), mode, EulerStencilExtent::Automatic, regularized};
            },
            "An incompatible reconstruction must reject R3 explicitly");
    auto options{regularized};
    options.reference_length = 0;
    require_throws<std::invalid_argument>(
        [&] {
            (void)AxisymmetricEulerSpatialOperator{
                mesh, gas, euler_tube_conditions(), EulerSpatialMode::Linear, EulerStencilExtent::Automatic, options};
        },
        "Zero reference length is invalid");
    options = regularized;
    options.method = static_cast<ReconstructionLimiter>(255);
    require_throws<std::invalid_argument>(
        [&] {
            (void)AxisymmetricEulerSpatialOperator{
                mesh, gas, euler_tube_conditions(), EulerSpatialMode::Linear, EulerStencilExtent::Automatic, options};
        },
        "Unknown limiter");
}

void test_limited_restart()
{
    const auto built{build_mesh(make_euler_tube(4, 4))};
    const auto &mesh{built.mesh};
    const CaloricallyPerfectGas gas{1.4, 1};
    const auto bc{euler_tube_conditions()};
    const AxisymmetricEulerOptions options{.spatial_mode = EulerSpatialDiscretization::Linear, .limiter = regularized};
    ConservativeField field{mesh.cell_count()};
    for (Index cell = 0; cell < field.size(); ++cell)
        field.set_state(cell, gas.to_conservative({1 + .1 * mesh.cell_centers()[cell].x, .2, 0, 1}));

    AxisymmetricEulerSolver continuous{mesh, field, gas, bc, options};
    const auto accepted{continuous.step(.001)};
    const auto snapshot{continuous.restart_state()};
    AxisymmetricEulerSolver resumed{mesh, snapshot, gas, bc, options};
    require(resumed.diagnostics() == accepted, "R3 restart must preserve accepted diagnostics.");
    for (Index cell = 0; cell < field.size(); ++cell)
        require(values(resumed.state().state(cell)) == values(continuous.state().state(cell)),
                "R3 restart must restore the accepted field.");

    require(resumed.step(.002) == continuous.step(.002), "R3 continuation must reproduce the next accepted step.");
    for (Index cell = 0; cell < field.size(); ++cell)
        require(values(resumed.state().state(cell)) == values(continuous.state().state(cell)),
                "R3 continuation must reproduce the conservative field.");
}
} // namespace

int main()
{
    using cfd::test::finish_tests;
    using cfd::test::run_test;
    const auto polynomial{run_test("R3 quadrature envelopes, conservative means and parity", polynomial_contract)};
    const auto diagonals{run_test("R3 diagonal bounds and one-sided corner", diagonal_bounds)};
    const auto units{run_test("R3 affine saturation and reference units", affine_saturation_and_units)};
    const auto balance{run_test("R3 uniform balance and conservative SSP-RK2 startup", uniform_and_balance)};
    const auto contracts{run_test("R3 configuration contracts", incompatible_options)};
    const auto restart{run_test("R3 accepted-state continuation", test_limited_restart)};
    return finish_tests(polynomial + diagonals + units + balance + contracts + restart, "Axisymmetric Euler limiter");
}
