#pragma once

#include "EulerBoundaryAwareMms.hpp"

namespace cfd::verification::wall_bounds
{
using namespace all_mach;
using detail::AxisymmetricEulerQuadrature;
using detail::EulerLimiterEnvelope;

inline constexpr auto pi{std::numbers::pi_v<long double>};
inline constexpr Index radial_momentum{2};
inline constexpr std::array conservative_members{&ConservativeState::density, &ConservativeState::momentum_x,
                                                 &ConservativeState::momentum_r,
                                                 &ConservativeState::total_energy_density};

inline Values field(const long double x, const long double r)
{
    const auto s{r * r};
    return {1 + .13L * x + .09L * s, .32L * x, .23L * r * (1 - s) * (1 + .2L * x), 2.8L + .21L * x + .07L * s};
}

inline long double pressure(const Values &u)
{
    return (gamma - 1) * (u[3] - (u[1] * u[1] + u[2] * u[2]) / (2 * u[0]));
}

inline Values flux(const Values &u, const Vector2 n)
{
    const auto un{(n.x * u[1] + n.y * u[2]) / u[0]}, p{pressure(u)};
    return {un * u[0], un * u[1] + n.x * p, un * u[2] + n.y * p, un * (u[3] + p)};
}

inline Values directional_flux_derivative(const Values &u, const Values &du, const Index momentum)
{
    const auto ux{u[1] / u[0]}, ur{u[2] / u[0]}, un{u[momentum] / u[0]};
    const auto dun{(du[momentum] - un * du[0]) / u[0]};
    const auto dp{(gamma - 1) * (du[3] - ux * du[1] - ur * du[2] + (ux * ux + ur * ur) * du[0] / 2)};
    Values df{};
    for (Index k = 0; k < df.size(); ++k)
        df[k] = dun * u[k] + un * du[k];
    df[momentum] += dp;
    df[3] += dun * pressure(u) + un * dp;
    return df;
}

/// Independent steady forcing times r, derived by differentiating the physical flux.
inline Values weighted_force(const long double x, const long double r)
{
    const auto u{field(x, r)};
    const auto s{r * r};
    const auto fx{directional_flux_derivative(u, {.13L, .32L, .046L * r * (1 - s), .21L}, 1)};
    const auto fr{directional_flux_derivative(u, {.18L * r, 0, .23L * (1 - 3 * s) * (1 + .2L * x), .14L * r}, 2)};
    auto result{flux(u, {0, 1})};
    result[radial_momentum] -= pressure(u);
    for (Index k = 0; k < result.size(); ++k)
        result[k] += r * (fx[k] + fr[k]);
    return result;
}

inline Values exact_face(const Mesh &mesh, const Index face)
{
    const auto [i, j]{mesh.faces()[face].node_ids};
    const auto a{mesh.nodes()[i]}, b{mesh.nodes()[j]};
    const auto area{mesh.face_area_vectors()[face]};
    Values integral{};
    for (Index k = 0; k < axisymmetric_quadrature::nodes.size(); ++k)
    {
        const auto t{(1 + axisymmetric_quadrature::nodes.at(k)) / 2};
        const auto x{std::lerp(static_cast<long double>(a.x), static_cast<long double>(b.x), t)};
        const auto r{std::lerp(static_cast<long double>(a.y), static_cast<long double>(b.y), t)};
        add_weighted(integral, flux(field(x, r), area), pi * r * axisymmetric_quadrature::weights.at(k));
    }
    return integral;
}

struct CornerReference
{
    explicit CornerReference(const Mesh &mesh)
        : means(mesh.cell_count()), force(mesh.cell_count()), geometric(mesh.cell_count()), faces(mesh.face_count())
    {
        CellRates balance(mesh.cell_count());
        for (Index c = 0; c < mesh.cell_count(); ++c)
        {
            const auto v{integrate_axisymmetric_cell<4>(mesh, c, field).volume_average()};
            means.set_state(c, conservative_state(v));
            const auto f{integrate_axisymmetric_cell<4>(mesh, c, weighted_force).meridional};
            force[c] = {static_cast<double>(2 * pi * f[0]), static_cast<double>(2 * pi * f[1]),
                        static_cast<double>(2 * pi * f[2]), static_cast<double>(2 * pi * f[3])};
            geometric[c] = 2 * pi * integrate_axisymmetric_cell<1>(mesh, c, [](const auto x, const auto r) {
                                        return std::array{pressure(field(x, r))};
                                    }).meridional.front();
            balance[c] = values(force[c]);
            balance[c][radial_momentum] += geometric[c];
        }
        for (Index face = 0; face < mesh.face_count(); ++face)
        {
            faces[face] = exact_face(mesh, face);
            accumulate_face(balance, mesh.face_adjacencies()[face], faces[face]);
        }
        for (const auto &row : balance)
            require_wall(maximum_absolute(row) < 3e-14L, "Manufactured reference fails the independent balance.");
    }

    ConservativeField means;
    std::vector<EulerIntegralQuantities> force;
    std::vector<long double> geometric;
    CellRates faces;
};

/// Independent exact ranges of the four polynomial coordinates on the
/// cell's parent rectangle enlarged by h on every side, clipped to [0,1]^2.
inline EulerLimiterEnvelope exact_envelope(const Mesh &mesh, const Index cell, const double h)
{
    const auto offsets{mesh.cell_node_offsets()};
    const auto nodes{mesh.cell_nodes().subspan(offsets[cell], offsets[cell + 1] - offsets[cell])};
    double x0{1}, x1{}, r0{1}, r1{};
    for (const auto node : nodes)
    {
        const auto p{mesh.nodes()[node]};
        x0 = std::min(p.x, x0);
        r0 = std::min(p.y, r0);
        x1 = std::max(p.x, x1);
        r1 = std::max(p.y, r1);
    }
    x0 = std::max(0., x0 - h);
    r0 = std::max(0., r0 - h);
    x1 = std::min(1., x1 + h);
    r1 = std::min(1., r1 + h);
    auto lower{field(x0, r0)}, upper{field(x1, r1)};
    lower[radial_momentum] = .23L * (1 - r1 * r1) * (1 + .2L * x0);
    upper[radial_momentum] = .23L * (1 - r0 * r0) * (1 + .2L * x1);
    return {lower, upper};
}

template <class Visitor>
void visit_control_points(const Mesh &mesh, const AxisymmetricEulerQuadrature &rule, const Index cell, Visitor visit)
{
    const auto offsets{mesh.cell_node_offsets()};
    for (const auto face : mesh.cell_faces().subspan(offsets[cell], offsets[cell + 1] - offsets[cell]))
        for (const auto &p : rule.face_points(face))
            visit(p.point, false);
    for (const auto &p : rule.source_points(cell))
        visit(p.point, true);
}

inline Values coordinates(const ConservativeState &u, const double radius)
{
    auto q{values(u)};
    q[radial_momentum] /= radius;
    return q;
}

inline Values increment(const AxisymmetricEulerReconstruction &fit, const Index cell, const ConservativeGradient g,
                        const Point2 p)
{
    return coordinates(fit.evaluate(cell, {}, g, p), p.y);
}

/// Pointwise diagnostic evaluator. Uses the shipped scalar function with
/// independent envelope data. The caller also runs this against Vertex.
inline auto diagnostic_factors(const Mesh &mesh, const AxisymmetricEulerReconstruction &fit,
                               const AxisymmetricEulerQuadrature &rule, const Index cell, const ConservativeState mean,
                               const ConservativeGradient slope, const EulerLimiterEnvelope &envelope, const double k)
{
    const auto anchor{coordinates(mean, fit.geometry().volume_centers()[cell].y)};
    const long double step{2 * std::sqrt(static_cast<long double>(mesh.cell_areas()[cell]) / pi)};
    const auto epsilon{std::pow(k * step, 4.L / 3)};
    std::array factors{1., 1., 1., 1.};
    visit_control_points(mesh, rule, cell, [&](const Point2 p, bool) {
        const auto delta{increment(fit, cell, slope, p)};
        for (Index i = 0; i < factors.size(); ++i)
        {
            const auto a{delta[i] < 0 ? anchor[i] - envelope.lower[i] : envelope.upper[i] - anchor[i]};
            require_wall(a >= -4e-15L, "An envelope excluded its conservative anchor.");
            factors[i] = std::min(factors[i], nishikawa_r3(std::max(0.L, a), delta[i], epsilon));
        }
    });
    return factors;
}

inline void scale(ConservativeGradient &slope, const std::array<double, 4> &factors)
{
    for (Index i = 0; i < factors.size(); ++i)
    {
        slope.dx.*conservative_members[i] *= factors[i];
        slope.dr.*conservative_members[i] *= factors[i];
    }
}
} // namespace cfd::verification::wall_bounds
