#pragma once

#include "PhysicalGradientCases.hpp"
#include "cfd/compressible/viscous/AxisymmetricViscousAssembly.hpp"

namespace cfd::verification::viscous
{

enum class Case : std::uint8_t
{
    Rest,
    Translation,
    Expansion,
    Shear,
    AnnularHeat,
    TubeHeat,
    Manufactured
};

/// Profile and independent physical derivatives with meridional laplacian terms.
/// radial_laplacian includes the vector-basis correction -u_r/r^2.
struct Field
{
    PhysicalGradientSample sample;
    double density{1}, density_x{}, density_r{};
    double axial_laplacian{}, radial_laplacian{}, thermal_laplacian{}, divergence_x{}, divergence_r{};
};

inline Field field(const Point2 point, const Case kind)
{
    const auto [x, r]{point};
    constexpr double inner{0.3}, outer{1.3};
    Field q{{{0, 0, 3}, {}, {}}};
    auto &s{q.sample};
    switch (kind)
    {
    case Case::Rest:
        return q;
    case Case::Translation:
        s.value.axial_velocity = 0.4;
        return q;
    case Case::Expansion:
        s.value.radial_velocity = 0.7 * r;
        s.velocity_gradient.radial.y = 0.7;
        s.velocity_gradient.radial_velocity_over_radius = 0.7;
        return q;
    case Case::Shear:
        s.value.axial_velocity = 0.4 + 0.3 * r * r;
        s.velocity_gradient.axial.y = 0.6 * r;
        q.axial_laplacian = 1.2;
        return q;
    case Case::AnnularHeat:
        s.value.temperature += 0.4 * std::log(r / inner) / std::log(outer / inner);
        s.temperature_gradient.y = 0.4 / (r * std::log(outer / inner));
        return q;
    case Case::TubeHeat:
        s.value.temperature += 0.4 * r * r;
        s.temperature_gradient.y = 0.8 * r;
        q.thermal_laplacian = 1.6;
        return q;
    case Case::Manufactured:
        break;
    }
    const double r2{r * r}, x2{x * x};
    // u=0.4+0.2*x^2+0.3*r^2+0.02*r^4, v=r*(0.1+0.2*x+0.05*x^2+0.1*r^2+0.01*r^4).
    const double beta{0.1 + 0.2 * x + 0.05 * x2 + 0.1 * r2 + 0.01 * r2 * r2};
    s = {{0.4 + 0.2 * x2 + 0.3 * r2 + 0.02 * r2 * r2, r * beta, 3 + 0.2 * x2 + 0.4 * r2 + 0.03 * r2 * r2},
         {{0.4 * x, r * (0.6 + 0.08 * r2)}, {r * (0.2 + 0.1 * x), beta + 0.2 * r2 + 0.04 * r2 * r2}, beta},
         {0.4 * x, r * (0.8 + 0.12 * r2)}};
    q.density = 1 + x / 5 + r2 / 7;
    q.density_x = 0.2;
    q.density_r = 2 * r / 7;
    q.axial_laplacian = 1.6 + 0.32 * r2;
    q.radial_laplacian = r * (0.9 + 0.24 * r2);
    q.thermal_laplacian = 2.0 + 0.48 * r2;
    q.divergence_x = 0.8 + 0.2 * x;
    q.divergence_r = r * (0.8 + 0.24 * r2);
    return q;
}

inline std::array<double, 4> conservation(const Field &q)
{
    const auto p{q.sample.value};
    return {q.density, q.density * p.axial_velocity, q.density * p.radial_velocity,
            q.density * (2 * p.temperature +
                         0.5 * (p.axial_velocity * p.axial_velocity + p.radial_velocity * p.radial_velocity))};
}

inline ConservativeState viscous_rate(const Field &q, const double mu, const double k)
{
    const auto &s{q.sample};
    const auto &g{s.velocity_gradient};
    const double dx{g.axial.x}, dr{g.radial.y}, hoop{g.radial_velocity_over_radius}, shear{g.axial.y + g.radial.x};
    const double axial{mu * (q.axial_laplacian + q.divergence_x / 3)};
    const double radial{mu * (q.radial_laplacian + q.divergence_r / 3)};
    // Direct Cartesian invariant for squared deviatoric strain in the cylindrical frame.
    const double phi{mu * (2.0 / 3 * ((dx - dr) * (dx - dr) + (dr - hoop) * (dr - hoop) + (hoop - dx) * (hoop - dx)) +
                           shear * shear)};
    return {0, axial, radial,
            s.value.axial_velocity * axial + s.value.radial_velocity * radial + phi + k * q.thermal_laplacian};
}

inline ConservativeState convective_rate(const Field &q)
{
    const auto &s{q.sample};
    const auto &g{s.velocity_gradient};
    const auto [u, v, t]{s.value};
    const double div{g.axial.x + g.radial.y + g.radial_velocity_over_radius};
    const double weight{3 * t + 0.5 * (u * u + v * v)};
    const double mass{q.density * div + u * q.density_x + v * q.density_r};
    const double dp_x{q.density_x * t + q.density * s.temperature_gradient.x};
    const double dp_r{q.density_r * t + q.density * s.temperature_gradient.y};
    const double h_x{3 * s.temperature_gradient.x + u * g.axial.x + v * g.radial.x};
    const double h_r{3 * s.temperature_gradient.y + u * g.axial.y + v * g.radial.y};
    return {-mass, -u * mass - q.density * (u * g.axial.x + v * g.axial.y) - dp_x,
            -v * mass - q.density * (u * g.radial.x + v * g.radial.y) - dp_r,
            -mass * weight - q.density * (u * h_x + v * h_r)};
}

struct PrescribedData
{
    std::vector<PhysicalGradientSample> faces, sources;
    std::vector<PhysicalPrimitives> means, rows, traces;
    ConservativeField conservative;

    PrescribedData(const AxisymmetricGeometry &geometry, const AxisymmetricViscousOperator &op, const Case kind)
        : means(geometry.mesh().cell_count()), rows(geometry.mesh().face_count()), conservative(means.size())
    {
        const auto &mesh{geometry.mesh()};
        const auto &quad{op.quadrature()};
        for (Index face = 0; face < mesh.face_count(); ++face)
        {
            for (const auto &[point, weight] : quad.face_points(face))
            {
                const auto sample{field(point, kind).sample};
                faces.push_back(sample);
                if (mesh.face_adjacencies()[face].is_boundary())
                    traces.push_back(sample.value);
            }
            if (mesh.face_adjacencies()[face].is_boundary())
            {
                const auto nodes{mesh.faces()[face].node_ids};
                if (const auto center{AxisymmetricReconstructionGeometry::surface_center(mesh.nodes()[nodes[0]],
                                                                                         mesh.nodes()[nodes[1]])})
                    rows[face] = field(*center, kind).sample.value;
            }
        }
        for (Index cell = 0; cell < mesh.cell_count(); ++cell)
        {
            if (op.source_sample_count() != 0)
                for (const auto &[point, weight] : quad.source_points(cell))
                    sources.push_back(field(point, kind).sample);
            const auto avg{integrate_axisymmetric_cell<7>(mesh, cell, [kind](long double x, long double r) {
                               const auto q{field({static_cast<double>(x), static_cast<double>(r)}, kind)};
                               const auto u{conservation(q)};
                               const auto v{q.sample.value};
                               return std::array<long double, 7>{
                                   u[0], u[1], u[2], u[3], v.axial_velocity, v.radial_velocity, v.temperature};
                           }).volume_average()};
            conservative.set_state(cell, {static_cast<double>(avg[0]), static_cast<double>(avg[1]),
                                          static_cast<double>(avg[2]), static_cast<double>(avg[3])});
            means[cell] = {static_cast<double>(avg[4]), static_cast<double>(avg[5]), static_cast<double>(avg[6])};
        }
    }

    [[nodiscard]] ViscousBoundarySamples boundary() const noexcept
    {
        return {rows, traces};
    }
};

} // namespace cfd::verification::viscous
