#pragma once

#include "../../common/AxisymmetricCellQuadrature.hpp"
#include "cfd/compressible/EulerDiagnostics.hpp"
#include "cfd/compressible/state/CaloricallyPerfectGas.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace cfd::verification::all_mach
{
inline constexpr double gamma{1.4};
inline constexpr long double thermal_pressure{1.0L / gamma}, h0{1.0L / (gamma - 1.0L)};
using Values = std::array<long double, 4>;
using CellRates = std::vector<Values>;

struct Sample
{
    long double u{}, v{}, p{}, ux{}, ur{}, vx{}, vr{}, px{}, pr{};
};

struct Profile
{
    bool shear{};
    long double mach{}, axial_offset{};

    Sample evaluate(const long double x, const long double r) const
    {
        const long double s{r * r};
        if (shear)
            return {.u = .5L * mach * (1 + s), .p = thermal_pressure, .ur = mach * r};

        // Psi = M A(x) r^2 (1-r^2)^2. These expressions already incorporate
        // the removable 1/r in both velocity components.
        const long double a{8 * x * x * (1 - x) * (1 - x)}, ax{16 * x * (1 - x) * (1 - 2 * x)},
            axx{16 * (1 - 6 * x + 6 * x * x)};
        const long double g{1 - s}, h{g * (1 - 3 * s)}, mx{mach * mach};
        return {axial_offset + 2 * mach * a * h,
                -mach * ax * r * g * g,
                thermal_pressure + mx * x * (1 - x) * (1 + s),
                2 * mach * ax * h,
                4 * mach * a * r * (-4 + 6 * s),
                -mach * axx * r * g * g,
                -mach * ax * (g * g - 4 * s * g),
                mx * (1 - 2 * x) * (1 + s),
                2 * mx * x * (1 - x) * r};
    }
};

inline Values conservative(const Sample &q)
{
    return {1, q.u, q.v, q.p / (gamma - 1.0L) + (q.u * q.u + q.v * q.v) / 2};
}

inline Values forcing(const Sample &q)
{
    // At rho=1 and zero axisymmetric divergence, the remaining convective
    // rates are material acceleration and velocity dotted into grad(E+p).
    const long double ax{q.u * q.ux + q.v * q.ur}, ar{q.u * q.vx + q.v * q.vr};
    const long double energy{q.u * ax + q.v * ar + gamma / (gamma - 1.0L) * (q.u * q.px + q.v * q.pr)};
    return {0, ax + q.px, ar + q.pr, energy};
}

inline Values physical_integral(const Mesh &mesh, const Index face, const Profile &profile)
{
    const auto [i, j]{mesh.faces()[face].node_ids};
    const auto a{mesh.nodes()[i]}, b{mesh.nodes()[j]};
    const auto area{mesh.face_area_vectors()[face]};
    Values integral{};
    for (Index k = 0; k < axisymmetric_quadrature::nodes.size(); ++k)
    {
        const long double t{(1 + axisymmetric_quadrature::nodes.at(k)) / 2};
        const long double x{std::lerp(static_cast<long double>(a.x), static_cast<long double>(b.x), t)};
        const long double r{std::lerp(static_cast<long double>(a.y), static_cast<long double>(b.y), t)};
        const auto q{profile.evaluate(x, r)};
        const long double un_area{q.u * area.x + q.v * area.y};
        const long double weight{std::numbers::pi_v<long double> * r * axisymmetric_quadrature::weights.at(k)};
        integral.at(0) += weight * un_area;
        integral.at(1) += weight * (q.u * un_area + q.p * area.x);
        integral.at(2) += weight * (q.v * un_area + q.p * area.y);
        integral.at(3) += weight * (conservative(q).at(3) + q.p) * un_area;
    }
    return integral;
}

inline void accumulate_face(CellRates &values, const FaceAdjacency adjacency, const Values &flux)
{
    for (Index k = 0; k < flux.size(); ++k)
    {
        values[adjacency.owner].at(k) -= flux.at(k);
        if (!adjacency.is_boundary())
            values[adjacency.neighbor].at(k) += flux.at(k);
    }
}

struct Reference
{
    explicit Reference(const Mesh &mesh, const Profile &profile, const CaloricallyPerfectGas &gas)
        : means(mesh.cell_count()), sources(mesh.cell_count()), exact_sources(mesh.cell_count()),
          geometric(mesh.cell_count()), faces(mesh.face_count())
    {
        CellRates closure(mesh.cell_count());
        for (Index cell = 0; cell < mesh.cell_count(); ++cell)
        {
            // Integrate state, force and pressure with the same independent
            // quadrature pass and retain their distinct geometric measures.
            const auto integrals{integrate_axisymmetric_cell<8>(mesh, cell, [&](long double x, long double r) {
                const auto q{profile.evaluate(x, r)};
                const auto state{conservative(q)}, source{forcing(q)};
                return std::array{state.at(0),  state.at(1),  state.at(2),  state.at(3),
                                  source.at(1), source.at(2), source.at(3), q.p};
            })};
            const auto mean{integrals.volume_average()};
            means.set_state(cell, {static_cast<double>(mean.at(0)), static_cast<double>(mean.at(1)),
                                   static_cast<double>(mean.at(2)), static_cast<double>(mean.at(3))});
            const auto &volume{integrals.revolved};
            sources[cell] = {0, static_cast<double>(volume.at(4)), static_cast<double>(volume.at(5)),
                             static_cast<double>(volume.at(6))};
            exact_sources[cell] = {0, volume.at(4), volume.at(5), volume.at(6)};
            geometric[cell] = 2 * std::numbers::pi_v<long double> * integrals.meridional.at(7);
            closure[cell] = {0, volume.at(4), volume.at(5) + geometric[cell], volume.at(6)};
            const auto mean_state{means.state(cell)};
            const long double pressure_error{gas.evaluate(mean_state).primitive.pressure - mean.at(7)};
            const long double covariance{(gamma - 1.0L) * (mean.at(3) - mean.at(7) / (gamma - 1.0L) -
                                                           (mean.at(1) * mean.at(1) + mean.at(2) * mean.at(2)) / 2)};
            projection_pressure = std::max(projection_pressure, std::abs(pressure_error));
            projection_roundoff = std::max(projection_roundoff, std::abs(pressure_error - covariance));
        }
        for (Index face = 0; face < mesh.face_count(); ++face)
        {
            faces[face] = physical_integral(mesh, face, profile);
            accumulate_face(closure, mesh.face_adjacencies()[face], faces[face]);
        }
        for (const auto &row : closure)
            for (const auto q : row)
                exact_balance = std::max(exact_balance, std::abs(q));
        if (exact_balance > 1e-14L)
            throw std::runtime_error(
                "Analytical cell forcing does not match the independently integrated flux and source.");
    }

    ConservativeField means;
    std::vector<EulerIntegralQuantities> sources;
    CellRates exact_sources;
    std::vector<long double> geometric;
    std::vector<Values> faces;
    long double exact_balance{}, projection_pressure{}, projection_roundoff{};
};

} // namespace cfd::verification::all_mach
