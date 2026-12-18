#pragma once

#include "ViscousAssemblyCases.hpp"

namespace cfd::verification::wall
{
enum class Profile : std::uint8_t
{
    Rest,
    LogHeat,
    TubeHeat,
    Manufactured
};

inline constexpr double viscosity{0.25}, conductivity{0.5};
inline constexpr double inner_annulus{0.3}, outer_annulus{1.3};

inline viscous::Field field(const Point2 p, const Profile profile, const bool tube, const bool variable_density)
{
    using Case = viscous::Case;
    if (profile == Profile::Rest)
        return viscous::field(p, Case::Rest);
    if (profile == Profile::LogHeat)
        return viscous::field(p, Case::AnnularHeat);
    if (profile == Profile::TubeHeat)
        return viscous::field(p, Case::TubeHeat);
    const auto [x, r]{p};
    const double s{r * r}, xshape{x * (1 - x)}, dx{1 - 2 * x};
    constexpr double ddx{-2}, a{0.4}, b{0.25}, c{0.3};
    constexpr double si{inner_annulus * inner_annulus}, so{outer_annulus * outer_annulus};
    const double g{tube ? 1 - s : (s - si) * (so - s)}, gs{tube ? -1 : si + so - 2 * s}, gss{tube ? 0.0 : -2.0};
    viscous::Field q{};
    q.sample = {
        {a * xshape * g, b * r * xshape * g, 3 + c * xshape * xshape * g},
        {{a * dx * g, 2 * a * r * xshape * gs}, {b * r * dx * g, b * xshape * (g + 2 * s * gs)}, b * xshape * g},
        {2 * c * xshape * dx * g, 2 * c * r * xshape * xshape * gs}};
    if (variable_density)
    {
        q.density = 1 + x / 5 + s / 7;
        q.density_x = 0.2;
        q.density_r = 2 * r / 7;
    }
    const double lap_g{4 * (gs + s * gss)};
    q.axial_laplacian = a * (ddx * g + xshape * lap_g);
    q.radial_laplacian = b * r * (ddx * g + xshape * (8 * gs + 4 * s * gss));
    q.thermal_laplacian = c * (2 * (dx * dx + xshape * ddx) * g + xshape * xshape * lap_g);
    q.divergence_x = a * ddx * g + 2 * b * dx * (g + s * gs);
    q.divergence_r = 2 * r * (a * dx * gs + b * xshape * (4 * gs + 2 * s * gss));
    return q;
}

inline std::array<ViscousWallPatch, 4> patches(const Profile profile, const bool tube)
{
    const ViscousWallPatch axis{tube ? ViscousWallPatch{ViscousAxis{}}
                                     : ViscousWallPatch{NoSlipWall{IsothermalWall{3}}}};
    const ViscousWallPatch radial{
        NoSlipWall{IsothermalWall{profile == Profile::LogHeat || profile == Profile::TubeHeat ? 3.4 : 3.0}}};
    const ViscousWallPatch end{NoSlipWall{AdiabaticWall{}}};
    return {axis, radial, end, end};
}

inline EulerBoundaryConditions convective(const bool tube)
{
    using BC = EulerBoundaryConditionType;
    return {4, {tube ? BC::Axis : BC::SlipWall, BC::SlipWall, BC::SlipWall, BC::SlipWall}};
}

struct Data
{
    std::vector<PhysicalPrimitives> means, centers, rows, traces;
    std::vector<PhysicalGradientSample> exact_faces, exact_sources;
    ConservativeField conservative;

    Data(const AxisymmetricGeometry &geometry, const AxisymmetricViscousOperator &quadrature_source,
         const Profile profile, const bool tube, const bool variable_density)
        : means(geometry.mesh().cell_count()), centers(means.size()), rows(geometry.mesh().face_count()),
          conservative(means.size())
    {
        const auto &mesh{geometry.mesh()};
        const auto &quad{quadrature_source.quadrature()};
        const auto exact = [&](const Point2 p) { return field(p, profile, tube, variable_density); };
        const AxisymmetricReconstructionGeometry moment_geometry(geometry);
        for (Index c = 0; c < mesh.cell_count(); ++c)
        {
            const auto v{integrate_axisymmetric_cell<7>(mesh, c, [&](long double x, long double r) {
                             const auto q{exact({static_cast<double>(x), static_cast<double>(r)})};
                             const auto u{viscous::conservation(q)};
                             const auto f{q.sample.value};
                             return std::array<long double, 7>{
                                 u[0], u[1], u[2], u[3], f.axial_velocity, f.radial_velocity, f.temperature};
                         }).volume_average()};
            conservative.set_state(c, {static_cast<double>(v[0]), static_cast<double>(v[1]), static_cast<double>(v[2]),
                                       static_cast<double>(v[3])});
            means[c] = {static_cast<double>(v[4]), static_cast<double>(v[5]), static_cast<double>(v[6])};
            centers[c] = exact(moment_geometry.volume_centers()[c]).sample.value;
            if (quadrature_source.source_sample_count() != 0)
                for (const auto &p : quad.source_points(c))
                    exact_sources.push_back(exact(p.point).sample);
        }
        for (Index f = 0; f < mesh.face_count(); ++f)
        {
            const auto is_boundary{mesh.face_adjacencies()[f].is_boundary()};
            for (const auto &p : quad.face_points(f))
            {
                const auto sample{exact(p.point).sample};
                exact_faces.push_back(sample);
                if (is_boundary)
                    traces.push_back(sample.value);
            }
            if (is_boundary)
                if (const auto center{moment_geometry.surface_centers()[f]})
                    rows[f] = exact(*center).sample.value;
        }
    }

    [[nodiscard]] ViscousBoundarySamples boundary() const noexcept
    {
        return {rows, traces};
    }
};

} // namespace cfd::verification::wall
