#include "cfd/geometry/AxisymmetricReconstructionGeometry.hpp"

#include "cfd/geometry/AxisymmetricGeometry.hpp"
#include "cfd/mesh/Mesh.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

namespace cfd
{
namespace
{

Point2 volume_center(const Mesh &mesh, const Index cell)
{
    const auto offsets{mesh.cell_node_offsets()};
    const auto ids{mesh.cell_nodes().subspan(offsets[cell], offsets[cell + 1] - offsets[cell])};
    const Point2 origin{mesh.nodes()[ids.front()]};
    const long double origin_x{origin.x}, origin_r{origin.y};
    long double weight{}, mx{}, mr{};
    for (Index i = 1; i + 1 < ids.size(); ++i)
    {
        const auto a{mesh.nodes()[ids[i]]}, b{mesh.nodes()[ids[i + 1]]};
        const long double ax{a.x - origin_x}, ar{a.y - origin_r}, bx{b.x - origin_x}, br{b.y - origin_r};
        const long double twice_area{std::abs(ax * br - ar * bx)};
        const long double sum_r{origin_r + a.y + b.y};
        // E[lambda_i^2] = 1/6 and E[lambda_i lambda_j] = 1/12 on a triangle.
        // Accumulate offsets from origin; the common pi/3 factor cancels.
        weight += twice_area * sum_r;
        mx += twice_area * ((sum_r + a.y) * ax + (sum_r + b.y) * bx) / 4;
        mr += twice_area * ((sum_r + a.y) * ar + (sum_r + b.y) * br) / 4;
    }
    if (!(weight > 0) || !std::isfinite(weight))
        throw std::runtime_error("Invalid volume weight for axisymmetric reconstruction in cell " +
                                 std::to_string(cell) + ".");
    const Point2 center{static_cast<double>(origin_x + mx / weight), static_cast<double>(origin_r + mr / weight)};
    if (!std::isfinite(center.x) || !(center.y > 0) || !std::isfinite(center.y))
        throw std::runtime_error("Invalid volume center for axisymmetric reconstruction in cell " +
                                 std::to_string(cell) + ".");
    return center;
}

} // namespace

AxisymmetricParityCenters axisymmetric_parity_centers(const Mesh &mesh, const Index cell, const double even_x)
{
    const auto offsets{mesh.cell_node_offsets()};
    const auto ids{mesh.cell_nodes().subspan(offsets[cell], offsets[cell + 1] - offsets[cell])};
    const auto a{mesh.nodes()[ids.front()]};
    // Product Gauss-3 under the triangle Duffy map integrates degree four
    // radial moments exactly, including the linear Jacobian.
    constexpr long double d{0.387298334620741688517926539978L};
    constexpr std::array points{.5L - d, .5L, .5L + d}, weights{5.L / 18, 4.L / 9, 5.L / 18};
    long double m1{}, m2{}, m3{}, m4{}, x2{};
    for (Index i = 1; i + 1 < ids.size(); ++i)
    {
        const auto b{mesh.nodes()[ids[i]]}, c{mesh.nodes()[ids[i + 1]]};
        const long double bx{static_cast<long double>(b.x) - a.x}, br{static_cast<long double>(b.y) - a.y};
        const long double cx{static_cast<long double>(c.x) - a.x}, cr{static_cast<long double>(c.y) - a.y};
        const auto jac{std::abs(bx * cr - br * cx)};
        for (Index q = 0; q < points.size(); ++q)
            for (Index k = 0; k < points.size(); ++k)
            {
                const auto t{(1 - points[q]) * points[k]};
                const auto r{a.y + points[q] * br + t * cr};
                const auto x{points[q] * bx + t * cx};
                const auto w1{weights[q] * weights[k] * (1 - points[q]) * jac * r};
                const auto w2{w1 * r};
                m1 += w1;
                m2 += w2;
                m3 += w2 * r;
                m4 += w2 * r * r;
                x2 += w2 * x;
            }
    }
    if (!(m1 > 0) || !(m2 > 0))
        throw std::runtime_error("Invalid parity moment measure in cell " + std::to_string(cell) + ".");
    const AxisymmetricParityCenters centers{{even_x, static_cast<double>(m3 / m1)},
                                            {static_cast<double>(a.x + x2 / m2), static_cast<double>(m4 / m2)}};
    if (!std::isfinite(centers.odd.x) || !(centers.even.y > 0) || !(centers.odd.y > 0) ||
        !std::isfinite(centers.even.y) || !std::isfinite(centers.odd.y))
        throw std::runtime_error("Invalid parity moments in cell " + std::to_string(cell) + ".");
    return centers;
}

AxisymmetricReconstructionGeometry::AxisymmetricReconstructionGeometry(const AxisymmetricGeometry &geometry)
{
    const auto &mesh{geometry.mesh()};
    volume_centers_.reserve(mesh.cell_count());
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
        volume_centers_.push_back(volume_center(mesh, cell));

    surface_centers_.reserve(mesh.face_count());
    for (const auto &face : mesh.faces())
    {
        const auto a{mesh.nodes()[face.node_ids[0]]}, b{mesh.nodes()[face.node_ids[1]]};
        surface_centers_.push_back(surface_center(a, b));
    }
}

std::optional<Point2> AxisymmetricReconstructionGeometry::surface_center(const Point2 a, const Point2 b) noexcept
{
    if (a.y == 0 && b.y == 0)
        return std::nullopt;
    const auto s{static_cast<double>((a.y + 2.0L * b.y) / (3.0L * (a.y + static_cast<long double>(b.y))))};
    return Point2{std::lerp(a.x, b.x, s), std::lerp(a.y, b.y, s)};
}

} // namespace cfd
