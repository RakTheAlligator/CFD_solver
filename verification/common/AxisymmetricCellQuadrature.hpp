#pragma once

#include "cfd/math/Point2.hpp"
#include "cfd/mesh/Mesh.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <span>
#include <stdexcept>

namespace cfd::verification
{

namespace axisymmetric_quadrature
{
inline constexpr std::array nodes{
    -0.96816023950762608984L, -0.83603110732663579430L, -0.61337143270059039731L, -0.32425342340380892904L, 0.0L,
    0.32425342340380892904L,  0.61337143270059039731L,  0.83603110732663579430L,  0.96816023950762608984L};
inline constexpr std::array weights{0.08127438836157441197L, 0.18064816069485740406L, 0.26061069640293546232L,
                                    0.31234707704000284007L, 0.33023935500125976316L, 0.31234707704000284007L,
                                    0.26061069640293546232L, 0.18064816069485740406L, 0.08127438836157441197L};
} // namespace axisymmetric_quadrature

template <std::size_t Components> struct AxisymmetricCellIntegrals
{
    long double area{}, volume{};
    std::array<long double, Components> meridional{}, revolved{};

    [[nodiscard]] std::array<long double, Components> volume_average() const
    {
        auto average{revolved};
        for (auto &value : average)
            value /= volume;
        return average;
    }
};

/// Integrate over a straight-sided triangle or convex quadrilateral from its ordered vertices.
/// The two returned integrals use dx dr and 2 pi r dx dr, respectively.
/// A fan of triangles and product Gauss-Legendre on the Duffy map integrate
/// polynomials of total degree up to 15 exactly with either measure (in exact arithmetic).
template <std::size_t Components, typename Field>
AxisymmetricCellIntegrals<Components> integrate_axisymmetric_cell(const std::span<const Point2> vertices,
                                                                  const Field &field)
{
    if (vertices.size() < 3 || vertices.size() > 4)
        throw std::invalid_argument("Axisymmetric quadrature requires three or four ordered vertices.");
    for (const auto point : vertices)
        if (!std::isfinite(point.x) || !std::isfinite(point.y) || point.y < 0)
            throw std::invalid_argument("Axisymmetric quadrature requires finite vertices at r >= 0.");
    using axisymmetric_quadrature::nodes;
    using axisymmetric_quadrature::weights;
    AxisymmetricCellIntegrals<Components> integral;
    const auto origin{vertices.front()};
    for (std::size_t k = 1; k + 1 < vertices.size(); ++k)
    {
        const long double ax{vertices[k].x - static_cast<long double>(origin.x)};
        const long double ar{vertices[k].y - static_cast<long double>(origin.y)};
        const long double bx{vertices[k + 1].x - static_cast<long double>(origin.x)};
        const long double br{vertices[k + 1].y - static_cast<long double>(origin.y)};
        const long double determinant{std::abs(ax * br - ar * bx)};
        if (!(determinant > 0) || !std::isfinite(determinant))
            throw std::invalid_argument("Axisymmetric quadrature requires nondegenerate triangles.");
        for (std::size_t i = 0; i < nodes.size(); ++i)
        {
            const long double s{(1 + nodes[i]) / 2};
            for (std::size_t j = 0; j < nodes.size(); ++j)
            {
                const long double t{(1 - s) * (1 + nodes[j]) / 2};
                const long double x{origin.x + s * ax + t * bx};
                const long double r{origin.y + s * ar + t * br};
                const long double d_area{weights[i] * weights[j] * determinant * (1 - s) / 4};
                const long double d_volume{2 * std::numbers::pi_v<long double> * r * d_area};
                const std::array<long double, Components> values{field(x, r)};
                integral.area += d_area;
                integral.volume += d_volume;
                for (std::size_t n = 0; n < Components; ++n)
                {
                    if (!std::isfinite(values[n]))
                        throw std::invalid_argument("Axisymmetric quadrature requires finite field values.");
                    integral.meridional[n] += d_area * values[n];
                    integral.revolved[n] += d_volume * values[n];
                }
            }
        }
    }
    if (!std::isfinite(integral.area) || !std::isfinite(integral.volume) || !(integral.volume > 0))
        throw std::runtime_error("Axisymmetric quadrature produced an invalid area or volume.");
    for (std::size_t n = 0; n < Components; ++n)
        if (!std::isfinite(integral.meridional[n]) || !std::isfinite(integral.revolved[n]))
            throw std::runtime_error("Axisymmetric quadrature produced a nonfinite field integral.");
    return integral;
}

/// Read only polygon connectivity and vertices. Production measures are not used.
/// The cell index must belong to mesh.
template <std::size_t Components, typename Field>
AxisymmetricCellIntegrals<Components> integrate_axisymmetric_cell(const Mesh &mesh, const Index cell,
                                                                  const Field &field)
{
    const auto offsets{mesh.cell_node_offsets()};
    const auto nodes{mesh.cell_nodes().subspan(offsets[cell], offsets[cell + 1] - offsets[cell])};
    std::array<Point2, 4> vertices{};
    for (std::size_t n = 0; n < nodes.size(); ++n)
        vertices.at(n) = mesh.nodes()[nodes[n]];
    return integrate_axisymmetric_cell<Components>(std::span{vertices}.first(nodes.size()), field);
}

} // namespace cfd::verification
