#pragma once

#include "ViscousSpatialCases.hpp"

namespace cfd::verification::viscous_wall_plateau
{

using viscous_spatial::exact;
using viscous_spatial::exact_flux;
using viscous_spatial::Grid;

inline constexpr long double revolution{2 * std::numbers::pi_v<long double>};

/// Nine-point reference with optional uniform panel subdivision. Signed limits
/// also support a surface displaced inward from its discrete chord.
template <std::size_t Size, class Function>
std::array<long double, Size> integrate(const long double a, const long double b, const Index panels,
                                        const Function &evaluate)
{
    std::array<long double, Size> result{};
    const auto width{(b - a) / panels};
    for (Index panel = 0; panel < panels; ++panel)
    {
        const auto middle{a + (panel + .5L) * width};
        for (Index j = 0; j < axisymmetric_quadrature::nodes.size(); ++j)
        {
            const auto coordinate{middle + .5L * width * axisymmetric_quadrature::nodes.at(j)};
            const auto weight{.5L * width * axisymmetric_quadrature::weights.at(j)};
            const auto value{evaluate(coordinate)};
            for (std::size_t k = 0; k < Size; ++k)
                result.at(k) += weight * value.at(k);
        }
    }
    return result;
}

struct WallIntegral
{
    long double area{}, heat_out{}, work{};
};

inline WallIntegral chord(const Grid &grid, const Point2 a, const Point2 b, const Vector2 n, const Index panels)
{
    const long double length{std::hypot(b.x - a.x, b.y - a.y)};
    const auto v{integrate<3>(0, 1, panels, [&](const long double t) {
        const Point2 p{static_cast<double>(std::lerp(static_cast<long double>(a.x), static_cast<long double>(b.x), t)),
                       static_cast<double>(std::lerp(static_cast<long double>(a.y), static_cast<long double>(b.y), t))};
        const auto flux{exact_flux(exact(grid, p).sample, n)};
        const auto weight{revolution * p.y * length};
        return std::array{weight, weight * flux.heat_out, weight * flux.work};
    })};
    return {v[0], v[1], v[2]};
}

struct CurvedWall
{
    double radius, slope;
};

inline CurvedWall curved_wall(const Grid &grid, const double x, const bool outer)
{
    const auto r{viscous_spatial::wall_radius(grid, x, outer)};
    return {r, 16 * grid.curvature * x * (1 - x) * (1 - 2 * x) / r};
}

/// Integrals over the physical arc and over the signed cap between arc and
/// chord. The cell's other three faces stay straight and unchanged.
struct ArcIntegral
{
    WallIntegral wall;
    long double cap_volume{}, cap_energy{};
};

inline ArcIntegral arc(const Grid &grid, Point2 a, Point2 b, const bool outer, const Index panels)
{
    if (a.x > b.x)
        std::swap(a, b);
    const long double sign{outer ? 1.L : -1.L};
    const auto v{integrate<5>(a.x, b.x, panels, [&](const long double x) {
        const auto [r, slope]{curved_wall(grid, static_cast<double>(x), outer)};
        const double scale{std::hypot(1., slope)};
        const Vector2 normal{static_cast<double>(-sign) * slope / scale, static_cast<double>(sign) / scale};
        const auto f{exact_flux(exact(grid, {static_cast<double>(x), r}).sample, normal)};
        const auto weight{revolution * r * scale};
        const auto chord_radius{
            std::lerp(static_cast<long double>(a.y), static_cast<long double>(b.y), (x - a.x) / (b.x - a.x))};
        const auto cap{integrate<2>(chord_radius, r, panels, [&](const long double radius) {
            const auto p{exact(grid, {static_cast<double>(x), static_cast<double>(radius)})};
            const auto rate{viscous::viscous_rate(p, viscous_spatial::viscosity, viscous_spatial::conductivity)};
            const auto w{sign * revolution * radius};
            return std::array{w, w * rate.total_energy_density};
        })};
        return std::array{weight, weight * f.heat_out, weight * f.work, cap[0], cap[1]};
    })};
    return {{v[0], v[1], v[2]}, v[3], v[4]};
}

/// A single experimental change to the isothermal heat flux. Use the first
/// two cells in a logical QUAD column and retain the owner tangential slope.
class QuadraticNormalFit
{
  public:
    QuadraticNormalFit(const Mesh &mesh, const Index owner, const Point2 a, const Point2 b, const Vector2 n)
        : cells_{owner, inward_cell(mesh, owner, a, b)}, origin_(a), normal_(n), tangent_{-n.y, n.x}
    {
        for (Index j = 0; j < cells_.size(); ++j)
        {
            const auto v{
                integrate_axisymmetric_cell<3>(mesh, cells_.at(j), [&](const long double x, const long double r) {
                    const long double dx{x - origin_.x}, dr{r - origin_.y};
                    const long double inward{-dx * normal_.x - dr * normal_.y};
                    return std::array{inward, inward * inward, dx * tangent_.x + dr * tangent_.y};
                }).volume_average()};
            averages_.at(j) = v;
        }
        const auto first{averages_.front()}, second{averages_.back()};
        const auto determinant{first[0] * second[1] - first[1] * second[0]};
        if (!(first[0] > 0 && second[0] > first[0] && determinant > 1e-3L * first[0] * second[1]))
            throw std::runtime_error("Degenerate two-cell isothermal normal fit.");
        // Store outward derivative weights, i.e. minus the slope in inward z.
        coefficients_ = {-second[1] / determinant, first[1] / determinant};
    }

    [[nodiscard]] double derivative(const Point2 p, const double wall_temperature, const double tangent_gradient,
                                    const std::span<const PhysicalPrimitives> means) const
    {
        const auto eta{physical::dot(tangent_, {p.x - origin_.x, p.y - origin_.y})};
        long double derivative{};
        for (Index j = 0; j < cells_.size(); ++j)
        {
            const auto b{static_cast<long double>(means[cells_.at(j)].temperature) - wall_temperature -
                         tangent_gradient * (averages_.at(j)[2] - eta)};
            derivative += coefficients_.at(j) * b;
        }
        return static_cast<double>(derivative);
    }

  private:
    // The two synthetic families have axial grid lines at fixed x. The sole
    // other radial side of the owner has the same two x coordinates as the wall.
    static Index inward_cell(const Mesh &mesh, const Index owner, const Point2 a, const Point2 b)
    {
        const auto offsets{mesh.cell_node_offsets()};
        for (const auto face : mesh.cell_faces().subspan(offsets[owner], offsets[owner + 1] - offsets[owner]))
        {
            const auto adj{mesh.face_adjacencies()[face]};
            if (adj.is_boundary())
                continue;
            const auto ids{mesh.faces()[face].node_ids};
            const double x0{mesh.nodes()[ids[0]].x}, x1{mesh.nodes()[ids[1]].x};
            if ((x0 == a.x && x1 == b.x) || (x0 == b.x && x1 == a.x))
                return adj.owner == owner ? adj.neighbor : adj.owner;
        }
        throw std::runtime_error("Missing inward neighbor for the fitted isothermal wall.");
    }

    std::array<Index, 2> cells_;
    Point2 origin_;
    Vector2 normal_, tangent_;
    std::array<std::array<long double, 3>, 2> averages_{};
    std::array<long double, 2> coefficients_{};
};

} // namespace cfd::verification::viscous_wall_plateau
