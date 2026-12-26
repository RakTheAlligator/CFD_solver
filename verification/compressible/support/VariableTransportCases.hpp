#pragma once

#include "VariableTransportPilot.hpp"
#include "ViscousWallPlateau.hpp"

namespace cfd::verification::variable_transport
{

enum class Profile : std::uint8_t
{
    Smooth,
    Alternate,
    Equilibrium,
    Rest
};
enum class Mode : std::uint8_t
{
    Constant,
    Heat,
    Stress,
    Both,
    HeatOnly,
    StressOnly,
    Reduced
};

inline constexpr double mu0{wall::viscosity}, k0{wall::conductivity};
inline constexpr double t0{3};
inline constexpr double pi{std::numbers::pi};
inline constexpr double cfl{.2};

inline double viscosity(const double t)
{
    return mu0 * (2 * t / t0 - 1);
}

inline double conductivity(const double t)
{
    return k0 * t / t0;
}

inline double constant_mu(double)
{
    return mu0;
}

inline double constant_k(double)
{
    return k0;
}

inline Transport laws(const Mode mode)
{
    const bool mu_variable{mode == Mode::Stress || mode == Mode::Both || mode == Mode::StressOnly};
    const bool k_variable{mode == Mode::Heat || mode == Mode::Both || mode == Mode::HeatOnly};
    return {mu_variable || mode == Mode::Reduced ? Law::variable("mu", 2, 5, mu_variable ? viscosity : constant_mu)
                                                 : Law::fixed("mu", mode == Mode::HeatOnly ? 0 : mu0),
            k_variable || mode == Mode::Reduced ? Law::variable("k", 2, 5, k_variable ? conductivity : constant_k)
                                                : Law::fixed("k", mode == Mode::StressOnly ? 0 : k0)};
}

inline std::string_view name(const Mode m)
{
    constexpr std::array names{"constant", "variable-k", "variable-mu", "both", "heat-only", "stress-only", "reduced"};
    return names.at(static_cast<std::size_t>(m));
}

inline Mesh annulus(const Index n)
{
    constexpr viscous_spatial::Grid grid{"tensor-annulus", EulerTubeCells::Quad, 0, 0, 0, true};
    return viscous_spatial::build(grid, n);
}

inline auto patches(const Profile p)
{
    return wall::patches(p == Profile::Equilibrium ? wall::Profile::LogHeat : wall::Profile::Manufactured, false);
}

inline auto wall_conditions(const Profile p)
{
    auto result{patches(p)};
    if (p == Profile::Equilibrium)
        result[1] = NoSlipWall{IsothermalWall{4}};
    return result;
}

inline double equilibrium_slope()
{
    return 7 / std::log(wall::outer_annulus / wall::inner_annulus);
}

inline viscous::Field field(const Point2 p, const Profile profile)
{
    if (profile == Profile::Rest)
        return wall::field(p, wall::Profile::Rest, false, false);
    if (profile == Profile::Equilibrium)
    {
        auto q{wall::field(p, wall::Profile::Rest, false, false)};
        const auto t{std::sqrt(9 + equilibrium_slope() * std::log(p.y / wall::inner_annulus))};
        const auto derivative{equilibrium_slope() / (2 * p.y * t)};
        q.sample.value.temperature = t;
        q.sample.temperature_gradient.y = derivative;
        q.thermal_laplacian = -derivative * derivative / t;
        return q;
    }
    auto q{wall::field(p, wall::Profile::Manufactured, false, true)};
    constexpr double amplitude{16};
    q.sample.value.temperature = t0 + amplitude * (q.sample.value.temperature - t0);
    q.sample.temperature_gradient.x *= amplitude;
    q.sample.temperature_gradient.y *= amplitude;
    q.thermal_laplacian *= amplitude;
    if (profile == Profile::Alternate)
    {
        constexpr double velocity_scale{.7}, temperature_scale{.65};
        auto &g{q.sample.velocity_gradient};
        q.sample.value.axial_velocity *= velocity_scale;
        q.sample.value.radial_velocity *= velocity_scale;
        g.axial.x *= velocity_scale;
        g.axial.y *= velocity_scale;
        g.radial.x *= velocity_scale;
        g.radial.y *= velocity_scale;
        g.radial_velocity_over_radius *= velocity_scale;
        q.axial_laplacian *= velocity_scale;
        q.radial_laplacian *= velocity_scale;
        q.divergence_x *= velocity_scale;
        q.divergence_r *= velocity_scale;
        q.sample.value.temperature = t0 + temperature_scale * (q.sample.value.temperature - t0);
        q.sample.temperature_gradient.x *= temperature_scale;
        q.sample.temperature_gradient.y *= temperature_scale;
        q.thermal_laplacian *= temperature_scale;
        q.density = 1 + p.x / 6 + p.y * p.y / 9;
        q.density_x = 1. / 6;
        q.density_r = 2 * p.y / 9;
    }
    return q;
}

struct ExactCoefficients
{
    double mu, k, mu_prime, k_prime;
};

inline ExactCoefficients analytical_coefficients(const Mode m, const double t)
{
    // Independent affine formulas, differentiated with respect to absolute temperature.
    const double mprime{m == Mode::Stress || m == Mode::Both || m == Mode::StressOnly ? 2 * mu0 / 3 : 0};
    const double kprime{m == Mode::Heat || m == Mode::Both || m == Mode::HeatOnly ? k0 / 3 : 0};
    return {m == Mode::HeatOnly ? 0 : mu0 + mprime * (t - 3), m == Mode::StressOnly ? 0 : k0 + kprime * (t - 3), mprime,
            kprime};
}

inline AxisymmetricViscousStress strain(const PhysicalGradientSample &s)
{
    const auto &v{s.velocity_gradient};
    const auto tr{(v.axial.x + v.radial.y + v.radial_velocity_over_radius) / 3};
    return {2 * (v.axial.x - tr), 2 * (v.radial.y - tr), 2 * (v.radial_velocity_over_radius - tr),
            v.axial.y + v.radial.x};
}

inline ViscousNormalFlux exact_face(const PhysicalGradientSample &s, const Vector2 n, const Mode mode)
{
    const auto c{analytical_coefficients(mode, s.value.temperature)};
    const auto a{strain(s)};
    const Vector2 tr{c.mu * (a.axial_normal * n.x + a.axial_radial * n.y),
                     c.mu * (a.axial_radial * n.x + a.radial_normal * n.y)};
    return {tr, tr.x * s.value.axial_velocity + tr.y * s.value.radial_velocity,
            -c.k * (s.temperature_gradient.x * n.x + s.temperature_gradient.y * n.y)};
}

inline Rate exact_rate(const viscous::Field &q, const ExactCoefficients c)
{
    const auto &s{q.sample};
    auto r{components(viscous::viscous_rate(q, c.mu, c.k))};
    const auto a{strain(s)};
    const auto [x, y]{s.temperature_gradient};
    const double mx{c.mu_prime * (a.axial_normal * x + a.axial_radial * y)};
    const double mr{c.mu_prime * (a.axial_radial * x + a.radial_normal * y)};
    r[1] += mx;
    r[2] += mr;
    r[3] += s.value.axial_velocity * mx + s.value.radial_velocity * mr + c.k_prime * (x * x + y * y);
    return r;
}

inline Rate exact_rate(const viscous::Field &q, const Mode mode)
{
    return exact_rate(q, analytical_coefficients(mode, q.sample.value.temperature));
}

struct Box
{
    Point2 lo, hi;
};

inline Box bounds(const Mesh &mesh, const Index cell)
{
    const auto o{mesh.cell_node_offsets()};
    const auto v{mesh.cell_nodes().subspan(o[cell], o[cell + 1] - o[cell])};
    return {mesh.nodes()[v[0]], mesh.nodes()[v[2]]};
}

template <std::size_t N, class Integrand>
std::array<long double, N> tensor(const Box box, const Index panels, const Integrand &f)
{
    using viscous_wall_plateau::integrate;
    return integrate<N>(box.lo.x, box.hi.x, panels, [&](const long double x) {
        return integrate<N>(box.lo.y, box.hi.y, panels, [&](const long double r) {
            return f(Point2{static_cast<double>(x), static_cast<double>(r)});
        });
    });
}

inline ConservativeField initial(const Mesh &mesh, const Profile profile)
{
    ConservativeField result(mesh.cell_count());
    for (Index cell = 0; cell < result.size(); ++cell)
    {
        const auto q{integrate_axisymmetric_cell<4>(mesh, cell, [&](const long double x, const long double r) {
                         const auto v{
                             viscous::conservation(field({static_cast<double>(x), static_cast<double>(r)}, profile))};
                         return Total{v[0], v[1], v[2], v[3]};
                     }).volume_average()};
        result.set_state(cell, {checked(q[0]), checked(q[1]), checked(q[2]), checked(q[3])});
    }
    return result;
}

} // namespace cfd::verification::variable_transport
