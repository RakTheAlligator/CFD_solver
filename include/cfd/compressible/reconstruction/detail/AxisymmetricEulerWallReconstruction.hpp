#pragma once

#include "cfd/compressible/boundary/EulerBoundaryConditions.hpp"
#include "cfd/compressible/reconstruction/AxisymmetricEulerReconstruction.hpp"
#include "cfd/compressible/reconstruction/EulerBoundaryReconstruction.hpp"

#include <Eigen/Core>

#include <array>

namespace cfd
{
class Mesh;
}

namespace cfd::detail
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

struct WallFaceRows
{
    std::array<WallTraceRow, 4> rows;
    std::array<double, 4> fractions{};
    double length{};
};

[[nodiscard]] WallFaceRows wall_face_rows(const WallFitGeometry &fit, Point2 a, Point2 b, Vector2 n);

/// Resolve explicit patches on the qualified uniformly spaced axis-touching QUAD tube.
[[nodiscard]] std::vector<Index> qualified_wall_faces(const Mesh &mesh, const EulerBoundaryConditions &boundaries,
                                                      const EulerBoundaryReconstructionOptions &options, bool limited);

/// Coupled mean-square and variance penalty, with one preparation per mesh.
/// The application uses one contiguous list of fixed maps for wall cells.
class PreparedGeometricWallFit
{
  public:
    /// Selected face IDs must denote distinct positive-area boundary faces of reconstruction's mesh.
    PreparedGeometricWallFit(const Mesh &mesh, const AxisymmetricEulerReconstruction &reconstruction,
                             std::span<const Index> selected);

    void apply(const ConservativeField &means, std::span<ConservativeGradient> slopes) const;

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
        bool axial{}, radial{};
        Eigen::Matrix<double, 4, 6, Eigen::RowMajor> coefficients;
    };

    Index cell_count_, corner_cells_{};
    double minimum_rcond_{1};
    std::vector<Map> maps_;
};
} // namespace cfd::detail
