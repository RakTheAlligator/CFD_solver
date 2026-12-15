#include "support/EulerGeometricWallCases.hpp"

#include <Eigen/LU>

#include <iomanip>

namespace
{
using namespace cfd;
using namespace cfd::detail;
using namespace cfd::verification;
using namespace cfd::verification::all_mach;

void test_uniform(const WallShape shape, const EulerTubeCells element)
{
    const auto built{wall_mesh(6, 6, shape, element)};
    const auto &mesh{built.mesh};
    GeometricWallExperiment run{mesh, wall_boundaries(), WallFit::Geometric};
    const ConservativeField rest{mesh.cell_count(), wall_gas.to_conservative({1, 0, 0, .7})};
    run.assemble(rest);
    const auto fit{prepare_geometric_wall_fit(run.op)};
    const auto &op{run.op};
    long double maximum{};
    for (Index cell = 0; cell < rest.size(); ++cell)
        maximum = std::max(maximum, maximum_absolute(values(op.residual().state(cell))));
    require_wall(maximum < 2e-13L, "The adjusted fit lost uniform flux-source balance.");
    const auto wall{values(op.boundary_outflow())};
    require_wall(wall[0] == 0 && wall[3] == 0, "SlipWall transferred mass or energy.");
    auto expected{wall};
    expected[2] -= op.radial_source();
    require_wall(maximum_absolute(subtract(sum_rates(op.residual()),
                                           {-expected[0], -expected[1], -expected[2], -expected[3]})) < 2e-13L,
                 "Uniform integrated flux and source ledger did not close.");
    std::cout << "uniform," << static_cast<int>(shape) << ',' << static_cast<int>(element) << ',' << fit.cells() << ','
              << fit.corner_cells() << ',' << fit.minimum_rcond() << ',' << maximum << '\n';
}

void test_polynomial(const WallShape shape, const EulerTubeCells element, const BoundaryId face_group)
{
    const auto built{wall_mesh(6, 6, shape, element)};
    const auto &mesh{built.mesh};
    const auto exact = [&](const long double x, const long double r) -> Values {
        if (face_group == 2)
            return {1, .2L * x, .1L * r * (1 + x + r * r), 2 + x / 5 + r * r / 7};
        if (shape == WallShape::Cone)
            return {1, .15L * x, .15L * r, 2 + x / 5 + r * r / 7};
        return {1, .3L, .2L * r * (1 - r * r), 2 + x / 5 + r * r / 7};
    };
    const auto means{wall_means(mesh, exact)};
    GeometricWallExperiment run{mesh, wall_boundaries(face_group), WallFit::Geometric};
    run.assemble(means);
    const auto &fit{*run.op.reconstruction()};
    const auto gradients{run.op.reconstructed_gradients()};
    const AxisymmetricEulerQuadrature rule{run.op.geometry(), EulerFaceRule::GaussTwoPoint};
    long double reproduction{}, means_error{}, trace_error{}, source_samples{};
    for (Index cell = 0; cell < means.size(); ++cell)
    {
        const auto mean{means.state(cell)};
        const auto &g{gradients[cell]};
        const auto points{rule.source_points(cell)};
        for (const auto &point : points)
        {
            const auto v{fit.evaluate(cell, mean, g, point.point)};
            static_cast<void>(wall_gas.evaluate(v));
            source_samples =
                std::max(source_samples, std::abs(static_cast<long double>(wall_gas.evaluate(v).primitive.velocity_r)));
        }
        const auto reconstructed{
            integrate_axisymmetric_cell<4>(mesh, cell, [&](const long double x, const long double r) {
                const auto q{values(fit.evaluate(cell, mean, g, {static_cast<double>(x), static_cast<double>(r)}))};
                reproduction = std::max(reproduction, maximum_absolute(subtract(q, exact(x, r))));
                return q;
            })};
        means_error = std::max(means_error, maximum_absolute(subtract(reconstructed.volume_average(), values(mean))));
        const auto axis{fit.evaluate(cell, mean, g, {fit.geometry().volume_centers()[cell].x, 0})};
        require_wall(axis.momentum_r == 0, "Reconstruction has nonzero radial trace at the axis.");
    }
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        if (!slip_face(run.op, face))
            continue;
        const auto cell{mesh.face_adjacencies()[face].owner};
        const auto n{normal_at(mesh, face)};
        for (const auto &point : rule.face_points(face))
        {
            const auto q{fit.evaluate(cell, means.state(cell), gradients[cell], point.point)};
            trace_error =
                std::max(trace_error, std::abs(static_cast<long double>(q.momentum_x * n.x + q.momentum_r * n.y)));
        }
    }
    require_wall(std::max({reproduction, means_error, trace_error}) < 2e-13L,
                 "Compatible polynomial, its means or its wall trace was changed.");
    require_wall(run.op.assembly().positivity().corrected_cells == 0, "Compatible polynomial unexpectedly contracted.");
    std::cout << "polynomial," << static_cast<int>(shape) << ',' << static_cast<int>(element) << ',' << face_group
              << ',' << reproduction << ',' << means_error << ',' << trace_error << ',' << source_samples << '\n';
}

void test_ranks(const WallShape shape)
{
    const auto built{wall_mesh(6, 6, shape)};
    const auto &mesh{built.mesh};
    GeometricWallExperiment run{mesh, wall_boundaries(), WallFit::Geometric};
    Index corners{};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto offsets{mesh.cell_node_offsets()};
        const auto geometry{wall_fit_geometry(*run.op.reconstruction(), cell)};
        Eigen::Matrix<double, 8, 6> equations;
        Index count{};
        for (const auto face : mesh.cell_faces().subspan(offsets[cell], offsets[cell + 1] - offsets[cell]))
        {
            if (!slip_face(run.op, face))
                continue;
            const auto [i, j]{mesh.faces()[face].node_ids};
            const auto n{normal_at(mesh, face)};
            const auto rows{wall_face_rows(geometry, mesh.nodes()[i], mesh.nodes()[j], n)};
            const auto reversed{wall_face_rows(geometry, mesh.nodes()[i], mesh.nodes()[j], {-n.x, -n.y})};
            for (Index k = 0; k < rows.rows.size(); ++k)
            {
                require_wall((rows.rows.at(k) + reversed.rows.at(k)).norm() == 0 && rows.length == reversed.length,
                             "Normal reversal changed the quadratic wall objective.");
                equations.row(static_cast<Eigen::Index>(count)) = rows.rows.at(k).transpose();
                ++count;
            }
        }
        if (count != 8)
            continue;
        ++corners;
        const Eigen::FullPivLU<Eigen::Matrix<double, 8, 4>> local{equations.leftCols<4>()};
        const Eigen::FullPivLU<Eigen::Matrix<double, 8, 6>> augmented{equations};
        const double defect{(equations.leftCols<4>() * local.solve(-equations.rightCols<2>().rowwise().sum()) +
                             equations.rightCols<2>().rowwise().sum())
                                .norm()};
        require_wall(local.rank() == 4 && (shape != WallShape::Tube || augmented.rank() == 4),
                     "Unexpected exact corner system rank.");
        if (shape == WallShape::Skew)
            require_wall(augmented.rank() > local.rank() && defect > 1e-3,
                         "Skew corner should fail an exact constraint.");
        std::cout << "corner-rank," << static_cast<int>(shape) << ',' << cell << ',' << local.rank() << ','
                  << augmented.rank() << ',' << defect << '\n';
    }
    require_wall(corners == 2, "The rank fixture must exercise both wall corners.");
}

void test_surface_moments()
{
    const auto built{wall_mesh(6, 6, WallShape::Cone)};
    const auto &mesh{built.mesh};
    GeometricWallExperiment run{mesh, wall_boundaries(), WallFit::Geometric};
    double error{};
    for (Index f = 0; f < mesh.face_count(); ++f)
    {
        if (!slip_face(run.op, f))
            continue;
        const auto [i, j]{mesh.faces()[f].node_ids};
        const auto a{mesh.nodes()[i]}, b{mesh.nodes()[j]};
        const auto n{normal_at(mesh, f)};
        const auto cell{mesh.face_adjacencies()[f].owner};
        const auto fit{wall_fit_geometry(*run.op.reconstruction(), cell)};
        const auto samples{wall_face_rows(fit, a, b, n)};
        const WallTraceRow coefficient{.27, .32, .35 * fit.volume_center.y, .26 * fit.volume_center.y, -.04, .09};
        double first{}, second{};
        for (Index k = 0; k < samples.rows.size(); ++k)
        {
            const auto v{samples.rows.at(k).dot(coefficient)};
            first += samples.fractions.at(k) * v;
            second += samples.fractions.at(k) * v * v;
        }
        const ConservativeState mean{1, coefficient[4], coefficient[5], 2};
        const ConservativeGradient g{{0, .27, .35, 0}, {0, .32, .26, 0}};
        long double direct{}, variance{};
        for (Index k = 0; k < axisymmetric_quadrature::nodes.size(); ++k)
        {
            const auto t{(1 + axisymmetric_quadrature::nodes.at(k)) / 2};
            const Point2 p{
                static_cast<double>(std::lerp(static_cast<long double>(a.x), static_cast<long double>(b.x), t)),
                static_cast<double>(std::lerp(static_cast<long double>(a.y), static_cast<long double>(b.y), t))};
            const auto q{run.op.reconstruction()->evaluate(cell, mean, g, p)};
            const auto exact{q.momentum_x * n.x + q.momentum_r * n.y};
            const long double weight{axisymmetric_quadrature::weights.at(k) * p.y / (a.y + b.y)};
            direct += weight * exact;
            variance += weight * (exact - first) * (exact - first);
        }
        error = std::max({error, static_cast<double>(std::abs(direct - first)),
                          static_cast<double>(std::abs(variance + direct * direct - second))});
    }
    require_wall(error < 2e-13, "Independent quadrature disagrees with wall trace moments.");
    std::cout << "wall-moments," << error << '\n';
}

void test_aligned(const WallShape shape, const bool limited)
{
    constexpr Index nx{32}, nr{4};
    const auto built{wall_mesh(nx, nr, shape)};
    const auto &mesh{built.mesh};
    // The geometric fit also enables the outer cylindrical wall.
    const auto means{wall_means(mesh, [](const long double x, const long double) -> Values {
        const long double m{.01L * std::sin(32 * std::numbers::pi_v<long double> * x)};
        return {1, m, 0, (thermal_pressure + .01L * x) / (all_mach::gamma - 1) + m * m / 2};
    })};
    const EulerReconstructionLimiterOptions limiter{.method = limited ? ReconstructionLimiter::NishikawaR3
                                                                      : ReconstructionLimiter::None};
    GeometricWallExperiment run{mesh,
                                wall_boundaries(),
                                WallFit::Geometric,
                                EulerNumericalFlux::Slau2,
                                EulerPositivity::ConservativeContraction,
                                limiter};
    GeometricWallExperiment axial{
        mesh,   wall_boundaries(), WallFit::Axial, EulerNumericalFlux::Slau2, EulerPositivity::ConservativeContraction,
        limiter};
    run.assemble(means);
    axial.assemble(means);
    const auto g{run.op.reconstructed_gradients()}, a{axial.op.reconstructed_gradients()};
    double radial{}, axial_spread{}, agreement{}, residual{};
    for (Index cell = 0; cell < means.size(); ++cell)
    {
        radial = std::max(radial, std::abs(g[cell].dr.momentum_x));
        axial_spread = std::max(axial_spread, std::abs(g[cell].dx.momentum_x - g[cell % nx].dx.momentum_x));
        agreement = std::max(agreement, std::max(std::abs(g[cell].dx.momentum_x - a[cell].dx.momentum_x),
                                                 std::abs(g[cell].dr.momentum_x - a[cell].dr.momentum_x)));
        residual = std::max(
            residual, std::abs(run.op.residual().state(cell).momentum_r / run.op.geometry().cell_volumes()[cell]));
    }
    require_wall(radial < 2e-13 && agreement < 2e-13, "Geometric wall fit differs from the aligned axial formulation.");
    const bool graded{shape == WallShape::Graded};
    require_wall(graded ? axial_spread > 1e-5 && residual > 1e-10 : axial_spread < 2e-13 && residual < 2e-12,
                 "Equal or unequal ring-width invariance control failed.");
    std::cout << "aligned," << graded << ',' << limited << ',' << radial << ',' << axial_spread << ',' << agreement
              << ',' << residual << ',' << run.op.assembly().positivity().corrected_cells << '\n';
}

void test_integrated_scope()
{
    const EulerBoundaryReconstructionOptions selected{EulerBoundaryReconstruction::MeanVariance,
                                                      {"left", "right", "wall"}};
    for (const double scale : {1e-3, 1., 1e3})
    {
        auto raw{make_euler_tube(6, 6)};
        for (auto &point : raw.nodes)
        {
            point.x *= scale;
            point.y *= scale;
        }
        const auto built{build_mesh(std::move(raw))};
        const auto faces{qualified_wall_faces(built.mesh, wall_boundaries(), selected, false)};
        require_wall(faces.size() == 18,
                     "The three qualified wall patches must cover each selected face exactly once.");
    }
    const auto rejected = [&](const Mesh &mesh) {
        try
        {
            static_cast<void>(qualified_wall_faces(mesh, wall_boundaries(), selected, false));
        }
        catch (const std::invalid_argument &error)
        {
            return std::string_view{error.what()}.find("uniform tensor-product QUAD") != std::string_view::npos;
        }
        return false;
    };
    for (const auto shape : {WallShape::Cone, WallShape::Skew, WallShape::Graded})
        require_wall(rejected(wall_mesh(6, 6, shape).mesh), "An unqualified wall mesh passed preparation.");
    require_wall(rejected(wall_mesh(6, 6, WallShape::Tube, EulerTubeCells::Triangle).mesh),
                 "Triangle wall geometry is outside the integrated scope.");
    const auto open{wall_mesh(6, 6)};
    const EulerBoundaryReconstructionOptions cylinder{EulerBoundaryReconstruction::MeanVariance, {"wall"}};
    require_wall(qualified_wall_faces(open.mesh, euler_tube_conditions(), cylinder, true).size() == 6,
                 "The R3 cylindrical patch must cover all its faces.");
}

void test_active_contraction()
{
    const auto built{wall_mesh(8, 8)};
    const auto &mesh{built.mesh};
    const ConservativeField field{mesh.cell_count(), {1, .8, 0, .43}};
    GeometricWallExperiment run{mesh, wall_boundaries(), WallFit::Geometric};
    std::vector<ConservativeGradient> before(field.size());
    run.op.reconstruction()->compute_gradients(field, before);
    run.adjustment(field, before);
    run.assemble(field);
    const auto corrected{run.op.assembly().positivity().corrected_cells};
    require_wall(corrected > 0, "The geometric stress control did not trigger contraction.");
    const auto coeffs{run.op.reconstructed_gradients()};
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        const auto v{field.state(cell)};
        const auto recovered{integrate_axisymmetric_cell<4>(mesh, cell, [&](const long double x, const long double r) {
            return values(run.op.reconstruction()->evaluate(cell, v, coeffs[cell],
                                                            {static_cast<double>(x), static_cast<double>(r)}));
        })};
        require_wall(maximum_absolute(subtract(values(v), recovered.volume_average())) < 2e-13,
                     "Active contraction changed a cell mean.");
        require_wall(run.op.reconstruction()->evaluate(cell, v, coeffs[cell], {0, 0}).momentum_r == 0,
                     "Active contraction changed the axis trace.");
    }
    const AxisymmetricEulerQuadrature rule{run.op.geometry(), EulerFaceRule::GaussTwoPoint};
    double pre{}, post{};
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        if (!slip_face(run.op, face))
            continue;
        const auto n{normal_at(mesh, face)};
        const auto c{mesh.face_adjacencies()[face].owner};
        for (const auto &point : rule.face_points(face))
        {
            const auto prior{run.op.reconstruction()->evaluate(c, field.state(c), before[c], point.point)};
            const auto after{run.op.reconstruction()->evaluate(c, field.state(c), coeffs[c], point.point)};
            pre = std::max(pre, std::abs(n.x * prior.momentum_x + n.y * prior.momentum_r));
            post = std::max(post, std::abs(n.x * after.momentum_x + n.y * after.momentum_r));
        }
    }
    require_wall(std::abs(post - pre) > 1e-3, "Contracted stress case should change the reconstructed wall trace.");
    std::cout << "contraction," << corrected << ',' << pre << ',' << post << '\n';
}
} // namespace

int main()
try
{
    std::cout << std::scientific << std::setprecision(17);
    for (const auto item : {EulerTubeCells::Quad, EulerTubeCells::Triangle, EulerTubeCells::AxialHybrid})
    {
        for (const auto shape : {WallShape::Tube, WallShape::Cone, WallShape::Skew})
            test_uniform(shape, item);
        test_polynomial(WallShape::Tube, item, 1);
        test_polynomial(WallShape::Tube, item, 2);
        test_polynomial(WallShape::Cone, item, 1);
    }
    test_ranks(WallShape::Tube);
    test_ranks(WallShape::Skew);
    test_surface_moments();
    test_aligned(WallShape::Tube, false);
    test_aligned(WallShape::Graded, false);
    test_aligned(WallShape::Tube, true);
    test_integrated_scope();
    test_active_contraction();
}
catch (const std::exception &error)
{
    std::cerr << error.what() << '\n';
    return 1;
}
