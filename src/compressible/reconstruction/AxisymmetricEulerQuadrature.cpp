#include "cfd/compressible/reconstruction/detail/AxisymmetricEulerQuadrature.hpp"

#include "../detail/EulerFiniteValue.hpp"
#include "cfd/geometry/AxisymmetricGeometry.hpp"
#include "cfd/geometry/AxisymmetricReconstructionGeometry.hpp"
#include "cfd/mesh/Mesh.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string>

namespace cfd::detail
{
namespace
{

Point2 interpolate(const Point2 a, const Point2 b, const double s)
{
    return {std::lerp(a.x, b.x, s), std::lerp(a.y, b.y, s)};
}

bool append_rectangular_source(std::vector<WeightedEulerPoint> &points, const Mesh &mesh,
                               const std::span<const Index> nodes, const double gauss_offset)
{
    const auto a{mesh.nodes()[nodes[0]]}, b{mesh.nodes()[nodes[1]]}, c{mesh.nodes()[nodes[2]]},
        d{mesh.nodes()[nodes[3]]};
    // Product bounds in x and r give source abscissae shared by both radial faces.
    const bool axial_first{a.y == b.y && c.y == d.y && a.x == d.x && b.x == c.x};
    const bool radial_first{a.x == b.x && c.x == d.x && a.y == d.y && b.y == c.y};
    if (!axial_first && !radial_first)
        return false;
    const auto [x_min, x_max]{std::minmax(a.x, c.x)};
    const auto [r_min, r_max]{std::minmax(a.y, c.y)};
    const auto dx{static_cast<long double>(x_max) - x_min}, dr{static_cast<long double>(r_max) - r_min};
    const double weight{finite_value(std::numbers::pi_v<long double> * dx * dr / 2)};
    if (!(weight > 0))
        throw std::runtime_error("Euler rectangular pressure-source quadrature has zero weight.");
    for (const double s : {.5 - gauss_offset, .5 + gauss_offset})
        for (const double t : {.5 - gauss_offset, .5 + gauss_offset})
            points.push_back({{std::lerp(x_min, x_max, s), std::lerp(r_min, r_max, t)}, weight});
    return true;
}

void append_source_triangle(std::vector<WeightedEulerPoint> &points, const Point2 a, const Point2 b, const Point2 c,
                            const Index cell)
{
    const long double ax{static_cast<long double>(b.x) - a.x}, ar{static_cast<long double>(b.y) - a.y};
    const long double bx{static_cast<long double>(c.x) - a.x}, br{static_cast<long double>(c.y) - a.y};
    const double weight{finite_value(std::numbers::pi_v<long double> * std::abs(ax * br - ar * bx) / 3)};
    if (!(weight > 0))
        throw std::runtime_error("Euler pressure-source quadrature has zero weight in cell " + std::to_string(cell) +
                                 ".");

    // At each permutation of (2/3,1/6,1/6), interpolate toward one vertex.
    points.push_back({interpolate(interpolate(b, c, .5), a, 2.0 / 3), weight});
    points.push_back({interpolate(interpolate(a, c, .5), b, 2.0 / 3), weight});
    points.push_back({interpolate(interpolate(a, b, .5), c, 2.0 / 3), weight});
}

} // namespace

AxisymmetricEulerQuadrature::AxisymmetricEulerQuadrature(const AxisymmetricGeometry &geometry, const EulerFaceRule rule)
    : points_per_face_(rule == EulerFaceRule::GaussTwoPoint ? 2 : 1)
{
    const auto &mesh{geometry.mesh()};
    const double gauss_offset{.5 / std::sqrt(3.0)};
    face_points_.resize(mesh.face_count());
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto n{mesh.faces()[face].node_ids};
        const auto a{mesh.nodes()[n[0]]}, b{mesh.nodes()[n[1]]};
        const auto area_vector{geometry.face_area_vectors()[face]};
        const double area{std::hypot(area_vector.x, area_vector.y)};
        if (rule == EulerFaceRule::SurfaceCenter)
        {
            if (const auto center{AxisymmetricReconstructionGeometry::surface_center(a, b)}; center.has_value())
                face_points_[face][0] = {*center, area};
            continue;
        }
        const long double sum_r{static_cast<long double>(a.y) + b.y};
        if (sum_r == 0)
            continue;
        const auto low{interpolate(a, b, .5 - gauss_offset)}, high{interpolate(a, b, .5 + gauss_offset)};
        // The first weight is A_f*r(s_low)/(r_a+r_b). The complement is
        // the other physical Gauss weight and preserves the integrated area.
        const double left_weight{finite_value(area * (low.y / sum_r))};
        const double right_weight{area - left_weight};
        if (!(left_weight > 0) || !(right_weight > 0))
            throw std::runtime_error("Euler face quadrature has a nonpositive weight on face " + std::to_string(face) +
                                     ".");
        face_points_[face] = {{{low, left_weight}, {high, right_weight}}};
    }

    source_offsets_.reserve(mesh.cell_count() + 1);
    source_offsets_.push_back(0);
    source_points_.reserve(3 * (mesh.cell_nodes().size() - 2 * mesh.cell_count()));
    const auto offsets{mesh.cell_node_offsets()};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto nodes{mesh.cell_nodes().subspan(offsets[cell], offsets[cell + 1] - offsets[cell])};
        const bool product{rule == EulerFaceRule::GaussTwoPoint && nodes.size() == 4 &&
                           append_rectangular_source(source_points_, mesh, nodes, gauss_offset)};
        if (!product)
        {
            const auto a{mesh.nodes()[nodes.front()]};
            for (Index i = 1; i + 1 < nodes.size(); ++i)
                append_source_triangle(source_points_, a, mesh.nodes()[nodes[i]], mesh.nodes()[nodes[i + 1]], cell);
        }
        source_offsets_.push_back(source_points_.size());
    }
}

std::span<const WeightedEulerPoint> AxisymmetricEulerQuadrature::face_points(const Index face) const noexcept
{
    const auto &points{face_points_[face]};
    return std::span{points}.first(points.front().weight > 0 ? points_per_face_ : 0);
}

std::span<const WeightedEulerPoint> AxisymmetricEulerQuadrature::source_points(const Index cell) const noexcept
{
    return std::span{source_points_}.subspan(source_offsets_[cell], source_offsets_[cell + 1] - source_offsets_[cell]);
}

} // namespace cfd::detail
