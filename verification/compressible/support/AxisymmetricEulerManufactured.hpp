#pragma once

#include "../../common/AxisymmetricCellQuadrature.hpp"
#include "EulerTube.hpp"
#include "cfd/compressible/state/CaloricallyPerfectGas.hpp"

#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace cfd::verification
{

/// Unit reference length, density and pressure, so the velocity and time scales are also one.
inline constexpr double mms_gamma{1.4};
using MmsComponents = std::array<long double, 4>;

struct MmsPrimitive
{
    long double rho{}, u{}, v{}, p{};
};

inline MmsPrimitive mms_primitive(const long double x, const long double r)
{
    const long double r2{r * r};
    return {1 + .12L * x + (.08L + .05L * x) * r2, .35L + .09L * x + (.06L + .05L * x) * r2,
            r * (1 - r2) * (.18L + .07L * x), 1 + .16L * x + (.11L + .08L * x) * r2};
}

inline MmsComponents mms_conservative(const MmsPrimitive &q)
{
    return {q.rho, q.rho * q.u, q.rho * q.v, q.p / (mms_gamma - 1.0L) + .5L * q.rho * (q.u * q.u + q.v * q.v)};
}

inline MmsComponents mms_conservative_derivative(const MmsPrimitive &q, const MmsPrimitive &d)
{
    return {d.rho, d.rho * q.u + q.rho * d.u, d.rho * q.v + q.rho * d.v,
            d.p / (mms_gamma - 1.0L) + .5L * d.rho * (q.u * q.u + q.v * q.v) + q.rho * (q.u * d.u + q.v * d.v)};
}

/// r Q from the continuous stationary equations, before multiplying by 2 pi.
/// Differentiate the Cartesian Euler fluxes, then add F_r - p e_r.
inline MmsComponents mms_weighted_source(const long double x, const long double r)
{
    const auto q{mms_primitive(x, r)};
    const auto conservative{mms_conservative(q)};
    const long double r2{r * r};
    const MmsPrimitive dx{.12L + .05L * r2, .09L + .05L * r2, .07L * r * (1 - r2), .16L + .08L * r2};
    const MmsPrimitive dr{2 * r * (.08L + .05L * x), 2 * r * (.06L + .05L * x), (1 - 3 * r2) * (.18L + .07L * x),
                          2 * r * (.11L + .08L * x)};
    const auto ux{mms_conservative_derivative(q, dx)}, ur{mms_conservative_derivative(q, dr)};
    MmsComponents source{};
    for (Index n = 0; n < source.size(); ++n)
        source[n] = r * ((dx.u + dr.v) * conservative[n] + q.u * ux[n] + q.v * ur[n]) + q.v * conservative[n];
    source[1] += r * dx.p;
    source[2] += r * dr.p;
    source[3] += r * (dx.p * q.u + q.p * dx.u + dr.p * q.v + q.p * dr.v) + q.p * q.v;
    return source;
}

/// Independent physical flux integral for one straight face. Normal is outward.
inline MmsComponents mms_exact_face_flux(const Point2 a, const Point2 b, const Vector2 normal)
{
    using axisymmetric_quadrature::nodes;
    using axisymmetric_quadrature::weights;
    const long double dx{b.x - static_cast<long double>(a.x)}, dr{b.y - static_cast<long double>(a.y)};
    const long double length{std::hypot(dx, dr)};
    MmsComponents integral{};
    for (Index i = 0; i < nodes.size(); ++i)
    {
        const long double s{(1 + nodes[i]) / 2};
        const long double r{a.y + s * dr};
        const auto q{mms_primitive(a.x + s * dx, r)};
        const auto u{mms_conservative(q)};
        const long double un{q.u * normal.x + q.v * normal.y};
        const MmsComponents flux{q.rho * un, u[1] * un + q.p * normal.x, u[2] * un + q.p * normal.y, (u[3] + q.p) * un};
        const long double measure{std::numbers::pi_v<long double> * length * r * weights[i]};
        for (Index n = 0; n < integral.size(); ++n)
            integral[n] += measure * flux[n];
    }
    return integral;
}

struct MmsCase
{
    RawMeshData mesh;
    EulerBoundaryConditions boundaries;
};

/// Unit meridional square or its r >= 1/4 subdomain on the same parent grid.
inline MmsCase make_axisymmetric_mms_case(const Index nx, const bool include_axis, const EulerTubeCells cells)
{
    if (nx == 0 || nx % 4 != 0)
        throw std::invalid_argument("MMS requires a positive multiple of four axial cells.");
    const double ri{include_axis ? 0.0 : .25};
    const Index nr{include_axis ? nx : 3 * nx / 4};
    auto raw{make_euler_tube(nx, nr, cells)};
    for (Index node = 0; node < raw.nodes.size(); ++node)
        raw.nodes[node].y = ri + static_cast<double>(node / (nx + 1)) / nx;

    using Type = EulerBoundaryConditionType;
    std::vector<EulerBoundaryCondition> conditions;
    raw.boundary_groups.clear();
    if (include_axis)
    {
        conditions.emplace_back(Type::Axis);
        raw.boundary_groups.push_back({0, "axis"});
    }
    const auto wall{conditions.size()};
    conditions.emplace_back(Type::SlipWall);
    raw.boundary_groups.push_back({wall, "wall"});
    for (auto &edge : raw.boundary_edges)
    {
        if (edge.boundary_id == 0 && include_axis)
            continue;
        if (edge.boundary_id == 1)
        {
            edge.boundary_id = wall;
            continue;
        }
        const auto a{raw.nodes[edge.node_ids[0]]}, b{raw.nodes[edge.node_ids[1]]};
        // Weighted mean of the segment parameter with weight (1-s)r_a + s r_b.
        const long double s{(a.y + 2.0L * b.y) / (3.0L * (a.y + b.y))};
        const auto q{mms_primitive(a.x + s * (b.x - a.x), a.y + s * (b.y - a.y))};
        const auto group{conditions.size()};
        conditions.push_back(EulerBoundaryCondition::farfield({static_cast<double>(q.rho), static_cast<double>(q.u),
                                                               static_cast<double>(q.v), static_cast<double>(q.p)}));
        edge.boundary_id = group;
        raw.boundary_groups.push_back({group, "analytic_" + std::to_string(group)});
    }
    return {std::move(raw), EulerBoundaryConditions{conditions.size(), std::move(conditions)}};
}

} // namespace cfd::verification
