#pragma once

#include "EulerLowMachBoundarySamples.hpp"
#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"

#include <array>
#include <cstddef>

namespace cfd::verification::all_mach
{
enum class AxialFit : std::uint8_t
{
    Historical,
    Reflected,
    Soft,
    Exact,
    SurfaceMean,
    MeanVariance
};

inline constexpr std::array axial_fits{AxialFit::Historical, AxialFit::Reflected, AxialFit::Soft, AxialFit::Exact};
inline constexpr std::array qualification_fits{AxialFit::Historical, AxialFit::Soft, AxialFit::SurfaceMean,
                                               AxialFit::MeanVariance};

inline std::string_view fit_name(const AxialFit fit)
{
    switch (fit)
    {
    case AxialFit::Historical:
        return "historical";
    case AxialFit::Reflected:
        return "reflected";
    case AxialFit::Soft:
        return "soft";
    case AxialFit::Exact:
        return "exact";
    case AxialFit::SurfaceMean:
        return "surface-mean";
    case AxialFit::MeanVariance:
        return "mean-variance";
    }
    throw std::invalid_argument("Unknown axial wall fit.");
}

struct FitNormal
{
    double xx{}, xr{}, rr{};

    void add(const Vector2 row, const double fraction)
    {
        xx += fraction * row.x * row.x;
        xr += fraction * row.x * row.y;
        rr += fraction * row.y * row.y;
    }

    [[nodiscard]] double determinant() const
    {
        return xx * rr - xr * xr;
    }

    [[nodiscard]] double rcond() const
    {
        const double largest{.5 * (xx + rr + std::hypot(xx - rr, 2 * xr))};
        return determinant() / (largest * largest);
    }

    [[nodiscard]] Vector2 solve(const Vector2 rhs) const
    {
        const double det{determinant()};
        return {(rr * rhs.x - xr * rhs.y) / det, (xx * rhs.y - xr * rhs.x) / det};
    }
};

inline bool axial_wall(const detail::AxisymmetricEulerSpatialOperator &op, const Index face)
{
    const auto &mesh{op.mesh()};
    return mesh.face_adjacencies()[face].is_boundary() && op.face_areas()[face] > 0 &&
           mesh.face_area_vectors()[face].y == 0 &&
           op.boundaries()[mesh.face_boundary_ids()[face]] == Boundary::SlipWall;
}

/// A verification-only update to the anchored axial momentum coefficients.
/// Each map is derived at setup from the existing real-cell normal matrix.
class PreparedAxialWallFit
{
  public:
    PreparedAxialWallFit(const detail::AxisymmetricEulerSpatialOperator &op, const AxialFit mode)
        : cell_count_(op.mesh().cell_count())
    {
        if (mode == AxialFit::Historical)
            return;
        const auto *fit{op.reconstruction()};
        if (!fit)
            throw std::invalid_argument("An axial wall fit requires parity reconstruction.");
        const auto &mesh{op.mesh()};
        const AxisymmetricEulerQuadrature quadrature{op.geometry(), EulerFaceRule::GaussTwoPoint};
        std::vector<bool> used(mesh.cell_count());
        for (Index face = 0; face < mesh.face_count(); ++face)
        {
            if (!axial_wall(op, face))
                continue;
            const auto cell{mesh.face_adjacencies()[face].owner};
            if (used.at(cell))
                throw std::invalid_argument("Multiple axial wall faces on one cell require a compatibility check.");
            used.at(cell) = true;
            const auto fit_geometry{fit->even_parity_fit(cell)};
            const auto points{quadrature.face_points(face)};
            if (points.size() != 2)
                throw std::logic_error("The axial wall fit expects two face points.");
            const double dx{points.front().point.x - fit_geometry.center.x};
            if (dx == 0 || !std::isfinite(1 / dx))
                throw std::invalid_argument("The volume center must be separated from its axial wall.");
            const FitNormal historical{fit_geometry.xx, fit_geometry.xr, fit_geometry.rr};
            FitNormal wall{};
            Vector2 mean_rhs{};
            const auto add_row = [&](const Vector2 distance, const double magnitude, const double fraction) {
                const double length{std::hypot(distance.x, distance.y)};
                const Vector2 row{distance.x / length, distance.y / length};
                wall.add(row, fraction);
                mean_rhs.x -= fraction * row.x * magnitude / length;
                mean_rhs.y -= fraction * row.y * magnitude / length;
            };
            if (mode == AxialFit::Reflected)
                add_row({2 * dx, 0}, 2, 1);
            else if (mode == AxialFit::SurfaceMean || mode == AxialFit::MeanVariance)
            {
                const auto [first, second]{mesh.faces()[face].node_ids};
                const double a{mesh.nodes()[first].y}, b{mesh.nodes()[second].y};
                // Under the surface measure, r^2 is uniform between the squared radii.
                const double mean{(.5 * (a * a + b * b) - fit_geometry.center.y) / fit_geometry.radial_scale};
                if (mode == AxialFit::SurfaceMean)
                    add_row({dx, mean}, 1, 1);
                else
                {
                    constexpr double inverse_sqrt_twelve{.28867513459481288225};
                    const double width{std::abs(b - a)};
                    // Common length from the axial separation and the planar tangent RMS.
                    const double length{std::hypot(dx, width * inverse_sqrt_twelve)};
                    const Vector2 row{dx / length, mean / length};
                    const double deviation{width * (a + b) * inverse_sqrt_twelve / fit_geometry.radial_scale};
                    wall.add(row, 1);
                    wall.add({0, deviation / length}, 1);
                    mean_rhs = {-row.x / length, -row.y / length};
                }
            }
            else
                for (const auto [point, weight] : points)
                    add_row({dx, (point.y * point.y - fit_geometry.center.y) / fit_geometry.radial_scale}, 1,
                            weight / op.face_areas()[face]);

            if (mode == AxialFit::Exact)
            {
                check_condition(wall);
                // The two wall rows have equal x and distinct r^2.
                maps_.push_back({cell, {}, {}, {-1 / dx, 0}});
            }
            else
            {
                const FitNormal augmented{historical.xx + wall.xx, historical.xr + wall.xr, historical.rr + wall.rr};
                check_condition(augmented);
                maps_.push_back({cell, augmented.solve({historical.xx, historical.xr}),
                                 augmented.solve({historical.xr, historical.rr}), augmented.solve(mean_rhs)});
            }
        }
    }

    void apply(const ConservativeField &means, const std::span<ConservativeGradient> slopes) const
    {
        if (slopes.size() != cell_count_ || means.size() != cell_count_)
            throw std::invalid_argument("Axial wall fit requires matching means and coefficients.");
        const auto momentum{means.momentum_x()};
        for (const auto &map : maps_)
        {
            auto &g{slopes[map.cell]};
            const double x{g.dx.momentum_x}, r{g.dr.momentum_x}, mean{momentum[map.cell]};
            g.dx.momentum_x = map.x.x * x + map.r.x * r + map.mean.x * mean;
            g.dr.momentum_x = map.x.y * x + map.r.y * r + map.mean.y * mean;
        }
    }

    [[nodiscard]] std::size_t cells() const noexcept
    {
        return maps_.size();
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
        Index cell{};
        Vector2 x{}, r{}, mean{};
    };

    void check_condition(const FitNormal &matrix)
    {
        const double ratio{matrix.rcond()};
        if (!(ratio > 1e-8) || !std::isfinite(ratio))
            throw std::invalid_argument("Axial wall fit is rank deficient or poorly conditioned.");
        minimum_rcond_ = std::min(minimum_rcond_, ratio);
    }

    Index cell_count_{};
    double minimum_rcond_{1};
    std::vector<Map> maps_;
};
} // namespace cfd::verification::all_mach
