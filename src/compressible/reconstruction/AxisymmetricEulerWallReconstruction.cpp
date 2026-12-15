#include "cfd/compressible/reconstruction/detail/AxisymmetricEulerWallReconstruction.hpp"

#include "cfd/mesh/Mesh.hpp"

#include <Eigen/Cholesky>
#include <Eigen/Eigenvalues>

#include <algorithm>
#include <cmath>
#include <limits>

namespace cfd::detail
{
WallFaceRows wall_face_rows(const WallFitGeometry &fit, const Point2 a, const Point2 b, const Vector2 n)
{
    // Four-point Gauss is exact through degree seven. Squaring the cubic
    // odd trace and weighting with r reaches that degree on a straight face.
    constexpr std::array nodes{-.8611363115940525752, -.3399810435848562648, .3399810435848562648,
                               .8611363115940525752};
    constexpr std::array weights{.3478548451374538574, .6521451548625461426, .6521451548625461426,
                                 .3478548451374538574};
    constexpr double inverse_sqrt_twelve{.28867513459481288225};
    const double radius_sum{a.y + b.y};
    const double d{(a.x - fit.volume_center.x) * n.x + (a.y - fit.volume_center.y) * n.y};
    const double length{std::hypot(d, std::hypot(b.x - a.x, b.y - a.y) * inverse_sqrt_twelve)};
    if (!(radius_sum > 0) || !(length > 0) || !std::isfinite(radius_sum) || !std::isfinite(1 / length))
        throw std::invalid_argument("Unrepresentable geometric wall moments.");
    WallFaceRows result{.rows = {}, .fractions = {}, .length = length};
    for (Index k = 0; k < nodes.size(); ++k)
    {
        const double t{(1 + nodes.at(k)) / 2};
        const Point2 point{std::lerp(a.x, b.x, t), std::lerp(a.y, b.y, t)};
        result.rows.at(k) = fit.trace(point, n);
        result.fractions.at(k) = weights.at(k) * point.y / radius_sum;
    }
    return result;
}

std::vector<Index> qualified_wall_faces(const Mesh &mesh, const EulerBoundaryConditions &boundaries,
                                        const EulerBoundaryReconstructionOptions &options, const bool limited)
{
    const auto rejected = [] {
        return std::invalid_argument("MeanVariance requires a uniform tensor-product QUAD tube touching r=0 "
                                     "with axial end planes and a positive-radius cylindrical wall.");
    };
    if (mesh.nodes().empty() ||
        std::ranges::any_of(mesh.cell_types(), [](const auto type) { return type != CellType::Quadrilateral; }))
        throw rejected();
    const auto [left, right]{std::ranges::minmax_element(mesh.nodes(), {}, &Point2::x)};
    const auto [bottom, top]{std::ranges::minmax_element(mesh.nodes(), {}, &Point2::y)};
    const double extent_x{right->x - left->x}, radius{top->y};
    if (!(extent_x > 0) || !(radius > 0) || bottom->y != 0)
        throw rejected();
    const auto near = [](const double a, const double b, const double scale) {
        return std::abs(a - b) <= 256 * std::numeric_limits<double>::epsilon() * scale;
    };
    std::vector<bool> selected_groups(boundaries.size()), seen_groups(boundaries.size());
    for (const auto &name : options.patches)
    {
        const auto group{std::ranges::find(mesh.boundary_groups(), name, &BoundaryGroup::name)};
        if (group == mesh.boundary_groups().end() || boundaries[group->id] != EulerBoundaryConditionType::SlipWall)
            throw std::invalid_argument("MeanVariance patch '" + name + "' must name an existing SlipWall patch.");
        selected_groups.at(group->id) = true;
    }
    double step_x{}, step_r{};
    std::array<long double, 4> side_lengths{};
    std::vector<Index> faces;
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto [i, j]{mesh.faces()[face].node_ids};
        const auto a{mesh.nodes()[i]}, b{mesh.nodes()[j]};
        const double x{std::abs(a.x - b.x)}, r{std::abs(a.y - b.y)};
        const bool horizontal{near(r, 0, x)}, vertical{near(x, 0, r)};
        if (horizontal == vertical)
            throw rejected();
        double &step{horizontal ? step_x : step_r};
        const double length{horizontal ? x : r};
        const double extent{horizontal ? extent_x : radius};
        if (step == 0)
            step = length;
        if (!near(length, step, extent))
            throw rejected();
        if (!mesh.face_adjacencies()[face].is_boundary())
            continue;
        const auto group{mesh.face_boundary_ids()[face]};
        const auto bc{boundaries[group]};
        if (vertical)
        {
            const bool at_left{near(a.x, left->x, extent_x)}, at_right{near(a.x, right->x, extent_x)};
            if (!(at_left || at_right))
                throw rejected();
            if (limited && bc != EulerBoundaryConditionType::Transmissive)
                throw std::invalid_argument(
                    "MeanVariance with R3 requires Transmissive axial ends and a cylindrical patch.");
            if (bc != EulerBoundaryConditionType::SlipWall && bc != EulerBoundaryConditionType::Transmissive)
                throw std::invalid_argument("MeanVariance requires SlipWall or Transmissive at both axial ends.");
            side_lengths.at(at_left ? 0 : 1) += length;
        }
        else if (a.y == 0 && b.y == 0 && bc == EulerBoundaryConditionType::Axis)
            side_lengths[2] += length;
        else if (near(a.y, radius, radius) && bc == EulerBoundaryConditionType::SlipWall)
            side_lengths[3] += length;
        else
            throw rejected();
        if (selected_groups.at(group))
        {
            seen_groups.at(group) = true;
            faces.push_back(face);
        }
    }
    if (step_x == 0 || step_r == 0 || step_x > .5 * extent_x || step_r > .5 * radius ||
        !near(static_cast<double>(side_lengths[0]), radius, radius) ||
        !near(static_cast<double>(side_lengths[1]), radius, radius) ||
        !near(static_cast<double>(side_lengths[2]), extent_x, extent_x) ||
        !near(static_cast<double>(side_lengths[3]), extent_x, extent_x))
        throw rejected();
    if (faces.empty() || seen_groups != selected_groups)
        throw std::invalid_argument("MeanVariance requires a nonempty selection of patches with actual wall faces.");
    return faces;
}

PreparedGeometricWallFit::PreparedGeometricWallFit(const Mesh &mesh,
                                                   const AxisymmetricEulerReconstruction &reconstruction,
                                                   const std::span<const Index> selected)
    : cell_count_(mesh.cell_count())
{
    if (reconstruction.geometry().volume_centers().size() != cell_count_)
        throw std::invalid_argument("MeanVariance geometry and fit cardinalities differ.");
    using Entry = std::pair<Index, Index>;
    std::vector<Entry> faces;
    faces.reserve(selected.size());
    for (const auto face : selected)
    {
        if (face >= mesh.face_count() || !mesh.face_adjacencies()[face].is_boundary())
            throw std::invalid_argument("MeanVariance requires selected boundary face IDs.");
        faces.emplace_back(mesh.face_adjacencies()[face].owner, face);
    }
    std::ranges::sort(faces);
    if (std::ranges::adjacent_find(faces) != faces.end())
        throw std::invalid_argument("MeanVariance does not accept duplicate face IDs.");
    const std::span<const Entry> ordered{faces};
    auto first{ordered.begin()};
    while (first != ordered.end())
    {
        const Index cell{first->first};
        const auto next{std::ranges::find_if(first, ordered.end(), [cell](const Entry &e) { return e.first != cell; })};
        const WallFitGeometry fit{wall_fit_geometry(reconstruction, cell)};
        Eigen::Matrix4d normal{Eigen::Matrix4d::Zero()};
        normal.topLeftCorner<2, 2>() << fit.even.xx, fit.even.xr, fit.even.xr, fit.even.rr;
        normal.bottomRightCorner<2, 2>() << fit.odd.xx, fit.odd.xr, fit.odd.xr, fit.odd.rr;
        Eigen::Matrix<double, 4, 6> rhs;
        rhs.leftCols<4>() = normal;
        rhs.rightCols<2>().setZero();
        bool axial{}, radial{};
        for (const auto &[owner, face] : std::span<const Entry>{first, next})
        {
            const auto [i, j]{mesh.faces()[face].node_ids};
            const auto area{mesh.face_area_vectors()[face]};
            const double size{mesh.face_lengths()[face]};
            axial = axial || area.x != 0;
            radial = radial || area.y != 0;
            const auto samples{wall_face_rows(fit, mesh.nodes()[i], mesh.nodes()[j], {area.x / size, area.y / size})};
            // E(row*row^T) is the sum of the mean outer product and
            // covariance. Accumulate that second moment directly.
            for (Index k = 0; k < samples.rows.size(); ++k)
            {
                const WallTraceRow z{samples.rows.at(k) / samples.length};
                const auto factor{samples.fractions.at(k) * z.head<4>()};
                normal.noalias() += factor * z.head<4>().transpose();
                rhs.rightCols<2>().noalias() -= factor * z.tail<2>().transpose();
            }
        }
        if (!normal.allFinite() || !rhs.allFinite())
            throw std::invalid_argument("Nonfinite geometric wall system.");
        const Eigen::SelfAdjointEigenSolver<Eigen::Matrix4d> spectrum{normal, Eigen::EigenvaluesOnly};
        if (spectrum.info() != Eigen::Success)
            throw std::invalid_argument("Could not check the geometric wall system condition.");
        const double rcond{spectrum.eigenvalues().minCoeff() / spectrum.eigenvalues().maxCoeff()};
        if (!(rcond > 1e-8))
            throw std::invalid_argument("Ill-conditioned geometric wall system in cell " + std::to_string(cell));
        minimum_rcond_ = std::min(minimum_rcond_, rcond);
        const Eigen::LLT<Eigen::Matrix4d> cholesky{normal};
        if (cholesky.info() != Eigen::Success)
            throw std::invalid_argument("Failed to factor the positive definite geometric wall system.");
        Map map{cell, axial, radial, cholesky.solve(rhs)};
        // Return to the storage units of the historical reconstruction.
        map.coefficients.middleCols<2>(2) *= fit.volume_center.y;
        map.coefficients.bottomRows<2>() /= fit.volume_center.y;
        if (!map.coefficients.allFinite())
            throw std::invalid_argument("Unrepresentable geometric wall coefficient map.");
        maps_.push_back(map);
        if (next - first > 1)
            ++corner_cells_;
        first = next;
    }
}

void PreparedGeometricWallFit::apply(const ConservativeField &means, const std::span<ConservativeGradient> slopes) const
{
    if (means.size() != cell_count_ || slopes.size() != cell_count_)
        throw std::invalid_argument("Geometric wall fit needs matching means and coefficients.");
    const auto mx{means.momentum_x()}, mr{means.momentum_r()};
    for (const auto &map : maps_)
    {
        auto &g{slopes[map.cell]};
        const WallTraceRow input{g.dx.momentum_x, g.dr.momentum_x, g.dx.momentum_r,
                                 g.dr.momentum_r, mx[map.cell],    mr[map.cell]};
        const Eigen::Vector4d result{map.coefficients * input};
        if (map.axial)
        {
            g.dx.momentum_x = result.x();
            g.dr.momentum_x = result.y();
        }
        if (map.radial)
        {
            g.dx.momentum_r = result.z();
            g.dr.momentum_r = result.w();
        }
    }
}
} // namespace cfd::detail
