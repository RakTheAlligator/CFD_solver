#pragma once

#include "../../common/AxisymmetricCellQuadrature.hpp"
#include "EulerTube.hpp"
#include "cfd/compressible/state/CaloricallyPerfectGas.hpp"
#include "cfd/compressible/viscous/AxisymmetricPhysicalGradients.hpp"
#include "cfd/geometry/AxisymmetricGeometry.hpp"
#include "cfd/mesh/MeshBuilder.hpp"

#include <cmath>
#include <numbers>
#include <vector>

namespace cfd::verification::physical
{

enum class Profile : std::uint8_t
{
    Constant,
    Affine,
    Parity,
    Quadratic,
    Smooth
};

struct Grid
{
    EulerTubeCells topology{EulerTubeCells::Quad};
    double inner_radius{}, skew{}, stretch{}, curve{};
};

inline Mesh make_mesh(const Index n, const Grid &grid)
{
    auto raw{make_euler_tube(n, n, grid.topology)};
    for (auto &point : raw.nodes)
    {
        const auto [x, eta]{point};
        const double s{grid.stretch == 0 ? eta : std::expm1(grid.stretch * eta) / std::expm1(grid.stretch)};
        point.x = x + grid.skew * s;
        point.y = grid.inner_radius + s * (1 + grid.curve * std::sin(std::numbers::pi * x));
    }
    return build_mesh(std::move(raw)).mesh;
}

inline PhysicalGradientSample exact(const Point2 point, const Profile profile)
{
    const auto [x, r]{point};
    if (profile == Profile::Constant)
        return {{1, 0, 3}, {{}, {}, 0}, {}};
    if (profile == Profile::Affine)
    {
        const double v{0.2 + 0.4 * x + 0.7 * r};
        return {{1 + 0.5 * x - 0.3 * r, v, 3 - 0.2 * x + 0.6 * r}, {{0.5, -0.3}, {0.4, 0.7}, v / r}, {-0.2, 0.6}};
    }
    const double s{r * r};
    if (profile == Profile::Parity)
    {
        const double b{0.2 + 0.4 * x + 0.7 * s};
        return {{1 + 0.5 * x - 0.3 * s, r * b, 3 - 0.2 * x + 0.6 * s},
                {{0.5, -0.6 * r}, {0.4 * r, b + 1.4 * s}, b},
                {-0.2, 1.2 * r}};
    }
    if (profile == Profile::Quadratic)
    {
        const double b{0.4 + 0.3 * x};
        return {{1 + 0.5 * x * x + 0.3 * s, r * b, 3 - 0.2 * x * x + 0.4 * s},
                {{x, 0.6 * r}, {0.3 * r, b}, b},
                {-0.4 * x, 0.8 * r}};
    }
    const double b{0.2 + std::sin(x) / 5 + std::cos(s) / 4};
    return {{1 + std::sin(x) * std::cos(s), r * b, 3 + std::cos(x) * std::sin(s)},
            {{std::cos(x) * std::cos(s), -2 * r * std::sin(x) * std::sin(s)},
             {r * std::cos(x) / 5, b - s * std::sin(s) / 2},
             b},
            {-std::sin(x) * std::sin(s), 2 * r * std::cos(x) * std::cos(s)}};
}

inline PhysicalPrimitives analytical_mean(const Mesh &mesh, const Index cell, const Profile profile)
{
    const auto average{integrate_axisymmetric_cell<3>(mesh, cell, [profile](long double x, long double r) {
                           const auto q{exact({static_cast<double>(x), static_cast<double>(r)}, profile).value};
                           return std::array<long double, 3>{q.axial_velocity, q.radial_velocity, q.temperature};
                       }).volume_average()};
    return {static_cast<double>(average[0]), static_cast<double>(average[1]), static_cast<double>(average[2])};
}

inline void set_exact_conservative_mean(const Mesh &mesh, const Index cell, const Profile profile,
                                        ConservativeField &field)
{
    // Independent analytic equation of state for gamma=1.5 and R=1.
    const auto average{integrate_axisymmetric_cell<4>(mesh, cell, [profile](long double x, long double r) {
                           const auto q{exact({static_cast<double>(x), static_cast<double>(r)}, profile).value};
                           const long double rho{1 + x / 5 + r * r / 7};
                           const long double u{q.axial_velocity}, v{q.radial_velocity};
                           return std::array{rho, rho * u, rho * v, rho * (2 * q.temperature + (u * u + v * v) / 2)};
                       }).volume_average()};
    field.set_state(cell, {static_cast<double>(average[0]), static_cast<double>(average[1]),
                           static_cast<double>(average[2]), static_cast<double>(average[3])});
}

inline Vector2 normal(const Mesh &mesh, const Index face)
{
    const auto area{mesh.face_area_vectors()[face]};
    const double length{mesh.face_lengths()[face]};
    return {area.x / length, area.y / length};
}

inline double dot(const Vector2 a, const Vector2 b)
{
    return a.x * b.x + a.y * b.y;
}

inline std::vector<PhysicalBoundaryRow> boundary_rows(const AxisymmetricGeometry &geometry,
                                                      const PhysicalBoundaryRow type)
{
    const auto &mesh{geometry.mesh()};
    std::vector<PhysicalBoundaryRow> result(mesh.face_count());
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto area{geometry.face_area_vectors()[face]};
        if (mesh.face_adjacencies()[face].is_boundary() && (area.x != 0 || area.y != 0))
            result[face] = type;
    }
    return result;
}

inline std::vector<PhysicalPrimitives> boundary_values(const Mesh &mesh, const AxisymmetricPhysicalGradients &gradient,
                                                       const std::span<const PhysicalBoundaryRow> rows,
                                                       const Profile profile)
{
    std::vector<PhysicalPrimitives> result(mesh.face_count());
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        if (rows[face] == PhysicalBoundaryRow::None)
            continue;
        const auto center{gradient.geometry().surface_centers()[face]};
        if (!center)
            throw std::invalid_argument("Analytic wall data require a non-axis face.");
        const auto q{exact(*center, profile)};
        const auto n{normal(mesh, face)};
        result[face] = rows[face] == PhysicalBoundaryRow::Value
                           ? q.value
                           : PhysicalPrimitives{dot(n, q.velocity_gradient.axial), dot(n, q.velocity_gradient.radial),
                                                dot(n, q.temperature_gradient)};
    }
    return result;
}

} // namespace cfd::verification::physical
