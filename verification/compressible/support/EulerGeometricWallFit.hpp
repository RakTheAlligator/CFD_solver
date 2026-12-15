#pragma once

#include "EulerAxialWallFit.hpp"

#include <Eigen/Cholesky>
#include <Eigen/Eigenvalues>

namespace cfd::verification::all_mach
{
using WallTraceRow = Eigen::Matrix<double, 6, 1>;

struct WallFitGeometry
{
    EulerParityFit even, odd;
    Point2 volume_center;

    /// The four slope unknowns are (g_xx, g_xr, r_bar*g_rx, r_bar*g_rr).
    /// The last two columns multiply the physical cell means.
    [[nodiscard]] WallTraceRow trace(const Point2 p, const Vector2 n) const
    {
        const double r2{p.y * p.y}, nr{n.y * p.y / volume_center.y};
        return {n.x * (p.x - even.center.x),
                n.x * (r2 - even.center.y) / even.radial_scale,
                nr * (p.x - odd.center.x),
                nr * (r2 - odd.center.y) / odd.radial_scale,
                n.x,
                nr};
    }
};

inline WallFitGeometry wall_fit_geometry(const AxisymmetricEulerReconstruction &fit, const Index cell)
{
    return {fit.even_parity_fit(cell), fit.odd_parity_fit(cell), fit.geometry().volume_centers()[cell]};
}

inline bool slip_face(const detail::AxisymmetricEulerSpatialOperator &op, const Index face)
{
    const auto &mesh{op.mesh()};
    return mesh.face_adjacencies()[face].is_boundary() && op.face_areas()[face] > 0 &&
           op.boundaries()[mesh.face_boundary_ids()[face]] == Boundary::SlipWall;
}

struct WallFaceRows
{
    std::array<WallTraceRow, 4> rows;
    std::array<double, 4> fractions;
    double length{};
};

inline WallFaceRows wall_face_rows(const WallFitGeometry &fit, const Point2 a, const Point2 b, const Vector2 n)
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

/// Coupled mean-square and variance penalty, with one preparation per mesh.
/// The application uses one contiguous list of fixed maps for wall cells.
class PreparedGeometricWallFit
{
  public:
    explicit PreparedGeometricWallFit(const detail::AxisymmetricEulerSpatialOperator &op)
        : cell_count_(op.mesh().cell_count())
    {
        const auto *reconstruction{op.reconstruction()};
        if (!reconstruction)
            throw std::invalid_argument("The geometric wall fit requires polynomial parity.");
        const auto &mesh{op.mesh()};
        using Entry = std::pair<Index, Index>;
        std::vector<Entry> faces;
        for (Index face = 0; face < mesh.face_count(); ++face)
            if (slip_face(op, face))
                faces.emplace_back(mesh.face_adjacencies()[face].owner, face);
        std::ranges::sort(faces);
        const std::span<const Entry> ordered{faces};
        auto first{ordered.begin()};
        while (first != ordered.end())
        {
            const Index cell{first->first};
            const auto next{
                std::ranges::find_if(first, ordered.end(), [cell](const Entry &e) { return e.first != cell; })};
            const WallFitGeometry fit{wall_fit_geometry(*reconstruction, cell)};
            Eigen::Matrix4d normal{Eigen::Matrix4d::Zero()};
            normal.topLeftCorner<2, 2>() << fit.even.xx, fit.even.xr, fit.even.xr, fit.even.rr;
            normal.bottomRightCorner<2, 2>() << fit.odd.xx, fit.odd.xr, fit.odd.xr, fit.odd.rr;
            Eigen::Matrix<double, 4, 6> rhs;
            rhs.leftCols<4>() = normal;
            rhs.rightCols<2>().setZero();
            for (const auto &[owner, face] : std::span<const Entry>{first, next})
            {
                const auto [i, j]{mesh.faces()[face].node_ids};
                const auto area{mesh.face_area_vectors()[face]};
                const double size{std::hypot(area.x, area.y)};
                const auto samples{
                    wall_face_rows(fit, mesh.nodes()[i], mesh.nodes()[j], {area.x / size, area.y / size})};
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
            Map map{cell, cholesky.solve(rhs)};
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

    void apply(const ConservativeField &means, const std::span<ConservativeGradient> slopes) const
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
            g.dx.momentum_x = result.x();
            g.dr.momentum_x = result.y();
            g.dx.momentum_r = result.z();
            g.dr.momentum_r = result.w();
        }
    }

    [[nodiscard]] std::size_t cells() const noexcept
    {
        return maps_.size();
    }

    [[nodiscard]] std::size_t corner_cells() const noexcept
    {
        return corner_cells_;
    }

    [[nodiscard]] std::size_t bytes() const noexcept
    {
        return maps_.capacity() * sizeof(Map);
    }

    [[nodiscard]] double minimum_rcond() const noexcept
    {
        return minimum_rcond_;
    }

  private:
    struct Map
    {
        Index cell;
        Eigen::Matrix<double, 4, 6, Eigen::RowMajor> coefficients;
    };

    Index cell_count_, corner_cells_{};
    double minimum_rcond_{1};
    std::vector<Map> maps_;
};
} // namespace cfd::verification::all_mach
