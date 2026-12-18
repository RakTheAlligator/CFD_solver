#pragma once

#include "cfd/math/Point2.hpp"
#include "cfd/mesh/Types.hpp"

#include <array>
#include <cstdint>
#include <span>
#include <vector>

namespace cfd
{
class AxisymmetricGeometry;

namespace detail
{

enum class EulerFaceRule : std::uint8_t
{
    GaussTwoPoint,
    SurfaceCenter
};

struct WeightedEulerPoint
{
    Point2 point{};
    double weight{};
};

/// Geometry-only rules for reconstructed Euler flux and pressure-source integration.
class AxisymmetricEulerQuadrature
{
  public:
    AxisymmetricEulerQuadrature(const AxisymmetricGeometry &geometry, EulerFaceRule rule);

    [[nodiscard]] Index cell_count() const noexcept
    {
        return source_offsets_.size() - 1;
    }

    [[nodiscard]] Index face_count() const noexcept
    {
        return face_points_.size();
    }

    [[nodiscard]] Index points_per_face() const noexcept
    {
        return points_per_face_;
    }

    /// Full-revolution measure 2*pi*r ds; empty for an axis face.
    /// @pre face is a valid Mesh face ID.
    [[nodiscard]] std::span<const WeightedEulerPoint> face_points(Index face) const noexcept;

    /// Meridional source measure 2*pi dA; degree two on either cell topology.
    /// @pre cell is a valid Mesh cell ID.
    [[nodiscard]] std::span<const WeightedEulerPoint> source_points(Index cell) const noexcept;

    [[nodiscard]] std::size_t storage_bytes() const noexcept
    {
        return face_points_.capacity() * sizeof(std::array<WeightedEulerPoint, 2>) +
               source_offsets_.capacity() * sizeof(Index) + source_points_.capacity() * sizeof(WeightedEulerPoint);
    }

  private:
    std::vector<std::array<WeightedEulerPoint, 2>> face_points_;
    std::vector<Index> source_offsets_;
    std::vector<WeightedEulerPoint> source_points_;
    Index points_per_face_{};
};

} // namespace detail
} // namespace cfd
