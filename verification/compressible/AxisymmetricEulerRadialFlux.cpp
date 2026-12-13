#include "../common/AxisymmetricCellQuadrature.hpp"
#include "cfd/compressible/fluxes/EulerFlux.hpp"
#include "cfd/compressible/limiters/detail/AxisymmetricEulerLimiter.hpp"
#include "cfd/compressible/positivity/detail/AxisymmetricEulerPositivity.hpp"
#include "cfd/compressible/reconstruction/detail/AxisymmetricEulerQuadrature.hpp"
#include "cfd/compressible/solvers/AxisymmetricEulerSolver.hpp"
#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "support/EulerTube.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace
{
using namespace cfd;
using namespace cfd::detail;
using namespace cfd::verification;

constexpr double heat_capacity_ratio{1.4};
constexpr long double revolution{2 * std::numbers::pi_v<long double>};
constexpr double tolerance{5.e-11};

enum class Profile : std::uint8_t
{
    Density,
    Velocity,
    Pressure,
    Internal,
    Coupled
};

struct AxialState
{
    long double rho{1}, u{.4L}, p{1};
};

AxialState state(const Profile profile, const long double x)
{
    switch (profile)
    {
    case Profile::Density:
        return {1 + .3L * x + .1L * x * x, .4L, 1};
    case Profile::Velocity:
        return {1, .4L + .5L * x + .2L * x * x, 1};
    case Profile::Pressure:
        return {1, .4L, 1 + .3L * x + .15L * x * x};
    case Profile::Internal: {
        const auto rho{1 + .2L * x};
        const auto internal_per_mass{2.2L + .4L * x - .15L * x * x};
        return {rho, .4L, (heat_capacity_ratio - 1) * rho * internal_per_mass};
    }
    case Profile::Coupled:
        return {1 + .4L * x + .1L * x * x, .4L + .5L * x + .2L * x * x, 1 + .2L * x + .2L * x * x * x};
    }
    throw std::invalid_argument("Unknown frozen Euler profile.");
}

void check(const bool valid, const char *message)
{
    if (!valid)
        throw std::runtime_error(message);
}

void face_controls(const CaloricallyPerfectGas &gas)
{
    // At equal rho and velocity, the two Davis bounds dominate the Roe bound.
    constexpr double u{.4}, pl{1.2}, pr{.8};
    const auto left{gas.to_conservative({1, u, 0, pl})}, right{gas.to_conservative({1, u, 0, pr})};
    const double a{std::sqrt(heat_capacity_ratio * pl)}, jump{(pl - pr) / (2 * a)};
    for (const auto normal : {Vector2{1, 0}, Vector2{0, 1}, Vector2{.6, .8}, Vector2{-.6, .8}})
    {
        const double contact{u * normal.x + jump};
        const double rho_star{a / (a + std::copysign(jump, contact))};
        const double p_star{(pl + pr) / 2};
        const double transport{rho_star * contact * jump * normal.y};
        const auto rusanov{compute_rusanov_flux(left, right, normal, gas)};
        const auto hllc{compute_hllc_flux(left, right, normal, gas)};
        check(std::abs(rusanov.flux.momentum_r - p_star * normal.y) < tolerance, "Rusanov radial average pressure");
        check(std::abs(hllc.flux.momentum_r - p_star * normal.y - transport) < tolerance, "HLLC radial star transport");
        std::cout << "face_control," << normal.x << ',' << normal.y << ',' << contact << ',' << jump * normal.y << ','
                  << transport << ',' << rusanov.flux.momentum_r << ',' << hllc.flux.momentum_r << '\n';
    }

    // Independent symmetric fan using the outer RH energy relation in the lab frame.
    for (const double speed : {2., 2.5})
    {
        constexpr double p{.4};
        const double sound{std::sqrt(heat_capacity_ratio * p)}, sl{-speed - sound};
        const double roe_sound{std::sqrt(heat_capacity_ratio * p + .5 * (heat_capacity_ratio - 1) * speed * speed)};
        check(roe_sound < -sl, "Symmetric rarefaction Davis bound must dominate Roe");
        const double p_star{p - speed * sound};
        const double rho_star{sound / -sl};
        const double initial_energy{p / (heat_capacity_ratio - 1) + .5 * speed * speed};
        const double energy_star{(sound * initial_energy - p * speed) / -sl};
        const double eos_pressure{(heat_capacity_ratio - 1) * energy_star};
        check(p_star < 0 && eos_pressure > 0, "Distinct model and EOS star pressures");
        const auto l{gas.to_conservative({1, -speed, 0, p})}, r{gas.to_conservative({1, speed, 0, p})};
        bool rejected{};
        try
        {
            (void)compute_hllc_flux(l, r, {1, 0}, gas);
        }
        catch (const EulerHllcModelError &)
        {
            rejected = true;
        }
        const auto fallback{compute_hllc_flux(l, r, {1, 0}, gas, EulerHllcFallback::Rusanov)};
        check(rejected && fallback.fallback_reason == EulerHllcFailure::StarPressure,
              "Strict HLLC must report the model-pressure criterion");
        check(std::abs(fallback.flux.momentum_x - p_star) < tolerance && fallback.flux.mass == 0 &&
                  fallback.flux.momentum_r == 0 && fallback.flux.energy == 0 &&
                  std::abs(fallback.maximum_wave_speed + sl) < tolerance,
              "Identical symmetric HLLC and Rusanov fluxes and signal speed");
        std::cout << "fan_control," << speed << ',' << sl << ',' << roe_sound << ',' << rho_star << ',' << p_star << ','
                  << eos_pressure << ',' << fallback.flux.momentum_x << '\n';
    }
}

struct ReferenceFields
{
    ConservativeField means;
    std::vector<long double> exact_source;
};

ReferenceFields project(const Mesh &mesh, const AxisymmetricGeometry &geometry, const Profile profile)
{
    ReferenceFields reference{ConservativeField{mesh.cell_count()}, std::vector<long double>(mesh.cell_count())};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto integrals{integrate_axisymmetric_cell<4>(mesh, cell, [profile](long double x, long double) {
            const auto [rho, u, p]{state(profile, x)};
            return std::array{rho, rho * u, p / (heat_capacity_ratio - 1.L) + .5L * rho * u * u, p};
        })};
        const auto avg{integrals.volume_average()};
        check(std::abs(integrals.volume / geometry.cell_volumes()[cell] - 1) < tolerance, "Independent cell volume");
        reference.means.set_state(
            cell, {static_cast<double>(avg[0]), static_cast<double>(avg[1]), 0, static_cast<double>(avg[2])});
        reference.exact_source[cell] = revolution * integrals.meridional[3];
    }
    return reference;
}

long double exact_face(const Mesh &mesh, const Index face, const Vector2 normal, const Profile profile)
{
    const auto ids{mesh.faces()[face].node_ids};
    const auto a{mesh.nodes()[ids[0]]}, b{mesh.nodes()[ids[1]]};
    long double integral{};
    for (Index k = 0; k < axisymmetric_quadrature::nodes.size(); ++k)
    {
        const auto s{(1 + axisymmetric_quadrature::nodes[k]) / 2};
        const auto x{std::lerp(static_cast<long double>(a.x), static_cast<long double>(b.x), s)};
        const auto r{std::lerp(static_cast<long double>(a.y), static_cast<long double>(b.y), s)};
        integral += axisymmetric_quadrature::weights[k] * r * state(profile, x).p;
    }
    return revolution * mesh.face_lengths()[face] * normal.y * integral / 2;
}

struct Component
{
    long double l1{}, l2{};
    double maximum{};
    Index cell{};

    void add(const long double integrated, const double volume, const Index index)
    {
        const double rate{static_cast<double>(std::abs(integrated) / volume)};
        l1 += std::abs(integrated);
        l2 += static_cast<long double>(rate) * rate * volume;
        if (rate > maximum)
        {
            maximum = rate;
            cell = index;
        }
    }
};

enum class Defect : std::uint8_t
{
    Residual,
    SourceTrace,
    SourceRule,
    FaceTrace,
    FaceRule,
    InteriorFlux,
    BoundaryClosure,
    AxialFaces,
    RadialFaces,
    ObliqueFaces,
    BoundaryFaces,
    ExactResidual,
    Count
};

using enum Defect;

constexpr Index index(const Defect term)
{
    return static_cast<Index>(term);
}

constexpr std::array<std::string_view, index(Count)> quantities{
    "residual",         "source_trace", "source_rule",  "face_trace",    "face_rule",      "interior_flux",
    "boundary_closure", "axial_faces",  "radial_faces", "oblique_faces", "boundary_faces", "exact_residual"};

void audit(const Mesh &mesh, const CaloricallyPerfectGas &gas, const AxisymmetricEulerOptions &options,
           const Profile profile, const std::string_view key)
{
    const bool constant{options.spatial_mode == EulerSpatialMode::Constant};
    AxisymmetricEulerSpatialOperator op{mesh,
                                        gas,
                                        euler_tube_conditions(),
                                        options.spatial_mode,
                                        EulerStencilExtent::Automatic,
                                        options.limiter,
                                        options.positivity,
                                        options.flux};
    const auto &geometry{op.geometry()};
    const auto [means, exact_source]{project(mesh, geometry, profile)};
    const AxisymmetricEulerQuadrature quadrature{geometry, constant ? EulerFaceRule::SurfaceCenter
                                                                    : EulerFaceRule::GaussTwoPoint};
    std::optional<AxisymmetricEulerReconstruction> fit;
    std::vector<ConservativeGradient> gradients(constant ? 0 : means.size());
    std::vector<EulerLimiterCell> limiter_data;
    Index limited{};
    double even_component_spread{};
    std::array<double, 4> coefficient_jumps{};
    if (!constant)
    {
        fit.emplace(geometry, EulerAxisReconstruction::PolynomialParity);
        fit->compute_gradients(means, gradients);
    }
    if (fit.has_value() && options.limiter.method != ReconstructionLimiter::None)
    {
        const AxisymmetricEulerLimiter limiter{geometry, *fit, quadrature, options.limiter};
        limiter_data.resize(means.size());
        limiter.apply(means, gradients, limiter_data);
        for (const auto &cell : limiter_data)
        {
            limited += static_cast<Index>(std::ranges::min(cell.coefficient) < 1 - 1e-12);
            const auto [low, high]{std::minmax({cell.coefficient[0], cell.coefficient[1], cell.coefficient[3]})};
            even_component_spread = std::max(even_component_spread, high - low);
        }
        (void)AxisymmetricEulerPositivity::apply(mesh, *fit, quadrature, means, gradients);
    }
    const auto pressure = [&](const Index cell, const Point2 point) {
        const auto u{fit ? fit->evaluate(cell, means.state(cell), gradients[cell], point) : means.state(cell)};
        check(u.momentum_r == 0., "Frozen axial input created radial momentum during reconstruction");
        return static_cast<long double>(gas.evaluate(u).primitive.pressure);
    };

    EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};
    op.assemble_traced(means, trace);
    std::vector<std::array<long double, index(Count)>> defects(means.size());
    for (Index cell = 0; cell < means.size(); ++cell)
    {
        auto &d{defects[cell]};
        long double sampled{};
        if (constant)
            sampled = geometry.cell_radial_source_coefficients()[cell] * state(profile, mesh.cell_centers()[cell].x).p;
        else
            for (const auto &[point, weight] : quadrature.source_points(cell))
                sampled += weight * state(profile, point.x).p;
        d.at(index(Residual)) = op.residual().momentum_r()[cell];
        d.at(index(SourceTrace)) = trace.cell_radial_sources()[cell] - sampled;
        d.at(index(SourceRule)) = sampled - exact_source[cell];
        d.at(index(ExactResidual)) = exact_source[cell];
    }
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto points{quadrature.face_points(face)};
        if (points.empty())
            continue;
        const auto adjacent{mesh.face_adjacencies()[face]};
        if (!limiter_data.empty() && !adjacent.is_boundary())
        {
            const auto &owner{limiter_data.at(adjacent.owner).coefficient};
            const auto &neighbor{limiter_data.at(adjacent.neighbor).coefficient};
            for (Index k = 0; k < coefficient_jumps.size(); ++k)
                coefficient_jumps.at(k) = std::max(coefficient_jumps.at(k), std::abs(owner.at(k) - neighbor.at(k)));
        }
        const auto v{mesh.face_area_vectors()[face]};
        const auto length{mesh.face_lengths()[face]};
        const Vector2 normal{v.x / length, v.y / length};
        const auto numerical{trace.face_fluxes()[face].momentum_r};
        long double sampled{}, mean_pressure{};
        for (const auto &[point, weight] : points)
        {
            const auto inside{pressure(adjacent.owner, point)};
            const auto face_pressure{
                adjacent.is_boundary() ? inside : std::midpoint(inside, pressure(adjacent.neighbor, point))};
            sampled += weight * normal.y * state(profile, point.x).p;
            mean_pressure += weight * normal.y * face_pressure;
        }
        const auto exact{exact_face(mesh, face, normal, profile)};
        const auto accumulate = [&](const Index cell, const int sign) {
            auto &d{defects[cell]};
            d.at(index(FaceTrace)) += sign * (mean_pressure - sampled);
            d.at(index(FaceRule)) += sign * (sampled - exact);
            d.at(index(adjacent.is_boundary() ? BoundaryClosure : InteriorFlux)) += sign * (numerical - mean_pressure);
            const auto tag{adjacent.is_boundary() ? BoundaryFaces
                           : normal.y == 0        ? AxialFaces
                           : normal.x == 0        ? RadialFaces
                                                  : ObliqueFaces};
            d.at(index(tag)) += sign * (numerical - exact);
            d.at(index(ExactResidual)) += sign * exact;
        };
        accumulate(adjacent.owner, -1);
        if (!adjacent.is_boundary())
            accumulate(adjacent.neighbor, 1);
    }
    std::array<Component, index(Count)> norms{};
    long double volume_total{};
    for (Index cell = 0; cell < means.size(); ++cell)
    {
        const auto &d{defects[cell]};
        const auto v{geometry.cell_volumes()[cell]};
        volume_total += v;
        check(std::abs(d.at(index(ExactResidual))) / v < tolerance, "Analytical axial radial residual is zero");
        const auto sum{d.at(index(SourceTrace)) + d.at(index(SourceRule)) + d.at(index(FaceTrace)) +
                       d.at(index(FaceRule)) + d.at(index(InteriorFlux)) + d.at(index(BoundaryClosure)) +
                       d.at(index(ExactResidual))};
        check(std::abs(sum - d.at(index(Residual))) / v < tolerance,
              "Radial defect decomposition must reproduce the assembly");
        if (options.flux.method == EulerNumericalFlux::Rusanov)
            check(std::abs(d.at(index(InteriorFlux))) / v < tolerance, "Rusanov must reduce to the mean pressure");
        for (Index term = 0; term < norms.size(); ++term)
            norms[term].add(d[term], v, cell);
    }
    std::cout << "activation," << key << ',' << means.size() << ',' << limited << ','
              << op.assembly().positivity().corrected_cells << '\n';
    if (!limiter_data.empty())
    {
        std::cout << "limiter_jumps," << key << ',' << even_component_spread;
        for (const auto jump : coefficient_jumps)
            std::cout << ',' << jump;
        std::cout << '\n';
    }
    for (Index term = 0; term < norms.size(); ++term)
    {
        const auto &norm{norms[term]};
        const auto center{mesh.cell_centers()[norm.cell]};
        std::cout << "frozen," << key << ',' << quantities[term] << ',' << norm.l1 / volume_total << ','
                  << std::sqrt(norm.l2 / volume_total) << ',' << norm.maximum << ',' << norm.cell << ',' << center.x
                  << ',' << center.y << '\n';
    }
}
} // namespace

int main()
{
    try
    {
        const CaloricallyPerfectGas gas{heat_capacity_ratio, 1};
        std::cout << std::scientific << std::setprecision(17);
        face_controls(gas);
        using Cells = EulerTubeCells;
        const std::array grids{std::pair{Cells::Quad, "quad"}, std::pair{Cells::Triangle, "tri"},
                               std::pair{Cells::TriangleReversed, "tri-reversed"},
                               std::pair{Cells::AxialHybrid, "hybrid"}};
        const std::array profiles{std::pair{Profile::Density, "density"}, std::pair{Profile::Velocity, "velocity"},
                                  std::pair{Profile::Pressure, "pressure"}, std::pair{Profile::Internal, "internal"},
                                  std::pair{Profile::Coupled, "coupled"}};
        for (const auto &[topology, shape] : grids)
            for (const Index nx : std::array<Index, 2>{16, 32})
            {
                const auto built{build_mesh(make_euler_tube(nx, nx / 2, topology))};
                for (const auto &[profile, name] : profiles)
                {
                    if (nx == 32 && profile != Profile::Coupled)
                        continue;
                    for (const auto method : {EulerNumericalFlux::Rusanov, EulerNumericalFlux::Hllc})
                        for (const std::string_view variant : {"constant", "parity", "parity-r3"})
                        {
                            AxisymmetricEulerOptions options;
                            options.flux.method = method;
                            if (variant != "constant")
                                options.spatial_mode = EulerSpatialMode::PolynomialParity;
                            if (variant == "parity-r3")
                            {
                                options.limiter.method = ReconstructionLimiter::NishikawaR3;
                                options.positivity = EulerPositivity::ConservativeContraction;
                            }
                            const auto key{std::string{shape} + ',' + std::to_string(nx) + ',' + name + ',' +
                                           (method == EulerNumericalFlux::Rusanov ? "rusanov" : "hllc") + ',' +
                                           std::string{variant}};
                            audit(built.mesh, gas, options, profile, key);
                        }
                }
            }
    }
    catch (const std::exception &error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
