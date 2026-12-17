#pragma once

#include "cfd/math/Point2.hpp"
#include "cfd/mesh/Types.hpp"

#include <optional>
#include <span>
#include <vector>

namespace cfd
{

class AxisymmetricGeometry;
class Mesh;

struct AxisymmetricParityCenters
{
    Point2 even; ///< (mean x, mean r^2) under dV.
    Point2 odd;  ///< (mean x, mean r^2) under r*dV.
};

/// Exact polynomial moments for straight TRI/QUAD cells.
/// @pre cell is a valid Mesh ID, even_x is the volume barycenter's axial coordinate.
[[nodiscard]] AxisymmetricParityCenters axisymmetric_parity_centers(const Mesh &mesh, Index cell, double even_x);

/// Owned first moments for a fixed mesh, indexed by its original cell and face IDs.
///
/// The planar centers remain in Mesh. The zeroth source moment is
/// AxisymmetricGeometry::cell_radial_source_coefficients(); its first moment
/// about any point p is that coefficient times (Mesh::cell_centers()[c] - p).
class AxisymmetricReconstructionGeometry
{
  public:
    /// Computes the moments of validated straight-sided triangles, convex quadrilaterals and faces.
    /// Throws std::runtime_error if a cell moment cannot be represented.
    explicit AxisymmetricReconstructionGeometry(const AxisymmetricGeometry &geometry);

    /// Full-revolution surface centroid of one straight meridional edge.
    /// @pre The endpoints are finite, distinct and have nonnegative radii.
    [[nodiscard]] static std::optional<Point2> surface_center(Point2 a, Point2 b) noexcept;

    /// Cell barycenters for dV = 2*pi*r dA.
    [[nodiscard]] std::span<const Point2> volume_centers() const noexcept
    {
        return volume_centers_;
    }

    /// Face barycenters for dS = 2*pi*r ds. An axis face has no surface barycenter.
    [[nodiscard]] std::span<const std::optional<Point2>> surface_centers() const noexcept
    {
        return surface_centers_;
    }

    [[nodiscard]] std::size_t volume_storage_bytes() const noexcept
    {
        return volume_centers_.capacity() * sizeof(Point2);
    }

    [[nodiscard]] std::size_t surface_storage_bytes() const noexcept
    {
        return surface_centers_.capacity() * sizeof(std::optional<Point2>);
    }

  private:
    std::vector<Point2> volume_centers_;
    std::vector<std::optional<Point2>> surface_centers_;
};

} // namespace cfd
