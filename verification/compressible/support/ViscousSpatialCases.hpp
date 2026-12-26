#pragma once

#include "ViscousWallCases.hpp"

#include <string_view>

namespace cfd::verification::viscous_spatial
{

struct Grid
{
    std::string_view name;
    EulerTubeCells topology;
    double curvature{}, stretch{}, skew{};
    bool annulus{};
};

inline constexpr std::array grids{
    Grid{"tube-quad", EulerTubeCells::Quad},
    Grid{"tube-tri", EulerTubeCells::Triangle},
    Grid{"tube-hybrid", EulerTubeCells::AxialHybrid},
    Grid{"tube-tri-stretched", EulerTubeCells::Triangle, 0, 2.5},
    Grid{"annulus-quad", EulerTubeCells::Quad, .16, 0, 0, true},
    Grid{"annulus-tri", EulerTubeCells::Triangle, .16, 0, 0, true},
    Grid{"annulus-hybrid", EulerTubeCells::AxialHybrid, .16, 0, 0, true},
    Grid{"annulus-hybrid-skew", EulerTubeCells::AxialHybrid, .16, 0, .14, true},
};

inline double shift(const double x, const double curvature)
{
    const double f{x * (1 - x)};
    return 16 * curvature * f * f;
}

inline double wall_radius(const Grid &grid, const double x, const bool outer)
{
    if (!grid.annulus)
        return outer ? 1 : 0;
    const double base{outer ? wall::outer_annulus : wall::inner_annulus};
    return std::sqrt(base * base + shift(x, grid.curvature));
}

inline Mesh build(const Grid &grid, const Index n)
{
    auto raw{make_euler_tube(n, n, grid.topology)};
    for (auto &point : raw.nodes)
    {
        const auto [x, eta]{point};
        const auto radius{grid.stretch == 0 ? eta : std::expm1(grid.stretch * eta) / std::expm1(grid.stretch)};
        // The extra skew moves interior nodes and leaves the boundary chord geometry fixed.
        const double skew{grid.skew * 16 * x * (1 - x) * eta * (1 - eta)};
        point = {x + skew, std::lerp(wall_radius(grid, x, false), wall_radius(grid, x, true), radius)};
    }
    return build_mesh(std::move(raw)).mesh;
}

/// NS-5 annular profile with both cylindrical wall radii shifted in r^2.
/// On the curved ideal walls u=0 and T=3. The chord trace mismatch is measured.
inline viscous::Field curved(const Point2 point, const double curvature)
{
    const auto [x, r]{point};
    constexpr double inner{wall::inner_annulus * wall::inner_annulus};
    constexpr double outer{wall::outer_annulus * wall::outer_annulus};
    constexpr double a{.4}, b{.25}, c{.3}, fxx{-2};
    const double f{x * (1 - x)}, fx{1 - 2 * x}, s{r * r};
    const double y{s - shift(x, curvature)};
    const double dx{32 * curvature * f * fx}, dxx{32 * curvature * (fx * fx + f * fxx)};
    const double g{(y - inner) * (outer - y)}, gs{inner + outer - 2 * y}, gss{-2};
    const double gx{-dx * gs}, gxx{-dxx * gs + dx * dx * gss}, gxs{-dx * gss};
    const double fp{fx * g + f * gx}, fpp{fxx * g + 2 * fx * gx + f * gxx};
    const double radial_lap{4 * (gs + s * gss)};
    return {{{a * f * g, b * r * f * g, 3 + c * f * f * g},
             {{a * fp, 2 * a * r * f * gs}, {b * r * fp, b * f * (g + 2 * s * gs)}, b * f * g},
             {c * (2 * f * fx * g + f * f * gx), 2 * c * r * f * f * gs}},
            1 + x / 5 + s / 7,
            .2,
            2 * r / 7,
            a * (fpp + f * radial_lap),
            b * r * (fpp + f * (8 * gs + 4 * s * gss)),
            c * (2 * (fx * fx + f * fxx) * g + 4 * f * fx * gx + f * f * (gxx + radial_lap)),
            a * fpp + 2 * b * (fp + s * (fx * gs + f * gxs)),
            2 * r * (a * (fx * gs + f * gxs) + b * f * (4 * gs + 2 * s * gss))};
}

inline viscous::Field exact(const Grid &grid, const Point2 p)
{
    return grid.annulus ? curved(p, grid.curvature) : wall::field(p, wall::Profile::Manufactured, true, true);
}

inline constexpr double viscosity{wall::viscosity}, conductivity{wall::conductivity};

/// Direct reference in the owner-normal convention, independent of production projection and Stokes kernels.
inline ViscousNormalFlux exact_flux(const PhysicalGradientSample &q, const Vector2 n)
{
    const auto d{q.velocity_gradient};
    const double third{(d.axial.x + d.radial.y + d.radial_velocity_over_radius) / 3};
    const double shear{viscosity * (d.axial.y + d.radial.x)};
    const Vector2 traction{2 * viscosity * (d.axial.x - third) * n.x + shear * n.y,
                           shear * n.x + 2 * viscosity * (d.radial.y - third) * n.y};
    return {traction, physical::dot(traction, {q.value.axial_velocity, q.value.radial_velocity}),
            -conductivity * physical::dot(q.temperature_gradient, n)};
}

inline double exact_hoop(const PhysicalGradientSample &q)
{
    const auto d{q.velocity_gradient};
    return 2 * viscosity * (2 * d.radial_velocity_over_radius - d.axial.x - d.radial.y) / 3;
}

} // namespace cfd::verification::viscous_spatial
