#include "support/EulerCDV.hpp"
#include "support/EulerCDVDiagnostics.hpp"

#include "cfd/compressible/boundary/EulerCharacteristicBoundaryFlux.hpp"
#include "cfd/compressible/limiters/detail/AxisymmetricEulerLimiter.hpp"
#include "cfd/compressible/positivity/detail/AxisymmetricEulerPositivity.hpp"
#include "cfd/compressible/reconstruction/detail/AxisymmetricEulerQuadrature.hpp"
#include "cfd/mesh/Mesh.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <optional>
#include <vector>

namespace cfd::verification::cdv
{
namespace
{
using namespace detail;

using FlowSample = std::array<double, 8>; // M, p, T, rho, p0, T0, ux, ur.

FlowSample sample(const CaloricallyPerfectGas &gas, const ConservativeState &u)
{
    const auto q{gas.evaluate(u)};
    const auto &p{q.primitive};
    const double m{std::hypot(p.velocity_x, p.velocity_r) / q.thermodynamics.sound_speed};
    const double theta{1 + .5 * (heat_capacity_ratio - 1) * m * m};
    const double temperature{p.pressure / (gas_constant * p.density)};
    return {m,
            p.pressure,
            temperature,
            p.density,
            p.pressure * std::pow(theta, heat_capacity_ratio / (heat_capacity_ratio - 1)),
            temperature * theta,
            p.velocity_x,
            p.velocity_r};
}

template <typename Range> void emit(const Range &values)
{
    for (const auto value : values)
        std::cout << ',' << value;
}

struct SectionFlux
{
    std::array<long double, 4> integrated{};
    long double area{};
};

void report_fluxes(const Mesh &mesh, const AxisymmetricGeometry &geometry, const EulerSpatialAssemblyTrace &trace,
                   const EulerSpatialAssembly &assembly, const Index nx)
{
    std::vector<SectionFlux> sections(nx + 1);
    long double wall_x{}, boundary_r{}, geometry_source{};
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto nodes{mesh.faces()[face].node_ids};
        const auto surface{geometry.face_area_vectors()[face]};
        const auto &f{trace.face_fluxes()[face]};
        const auto adjacent{mesh.face_adjacencies()[face]};
        const Index i{nodes[0] % (nx + 1)};
        if (i == nodes[1] % (nx + 1))
        {
            auto &s{sections[i]};
            const double area_x{std::abs(surface.x)}, sign{std::copysign(1., surface.x)};
            s.area += area_x;
            s.integrated[0] += sign * f.mass;
            s.integrated[1] += sign * f.momentum_x;
            s.integrated[2] += sign * f.momentum_r;
            s.integrated[3] += sign * f.energy;
        }
        if (adjacent.is_boundary())
        {
            boundary_r += f.momentum_r;
            if (mesh.face_boundary_ids()[face] == boundary_id(BoundaryTag::Wall))
            {
                wall_x += f.momentum_x;
                std::cout << "wall," << mesh.face_centers()[face].x << ',' << f.momentum_r / surface.y << ','
                          << f.momentum_x << '\n';
            }
        }
    }
    std::array<long double, 4> raw{};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto q{assembly.residual().state(cell)};
        raw[0] += q.density;
        raw[1] += q.momentum_x;
        raw[2] += q.momentum_r;
        raw[3] += q.total_energy_density;
        geometry_source += trace.cell_radial_sources()[cell];
    }
    for (Index i = 0; i <= nx; ++i)
    {
        std::cout << "section," << axial_node(i, nx) << ',' << sections[i].area;
        emit(sections[i].integrated);
        std::cout << '\n';
    }
    std::cout << "balance," << wall_x << ',' << boundary_r << ',' << geometry_source;
    emit(raw);
    for (Index k = 0; k < raw.size(); ++k)
    {
        const auto boundary{sections.back().integrated.at(k) - sections.front().integrated.at(k)};
        const auto net{k == 2 ? boundary_r - geometry_source : boundary + (k == 1 ? wall_x : 0)};
        std::cout << ',' << net << ',' << raw.at(k) + net;
    }
    std::cout << '\n';
}

std::array<double, 4> entropy_variables(const CaloricallyPerfectGas &gas, const ConservativeState &u)
{
    const auto q{gas.evaluate(u).primitive};
    const double entropy{std::log(q.pressure) - gas.gamma() * std::log(q.density)};
    const double ratio{q.density / q.pressure};
    return {(gas.gamma() - entropy) / (gas.gamma() - 1) -
                .5 * ratio * (q.velocity_x * q.velocity_x + q.velocity_r * q.velocity_r),
            ratio * q.velocity_x, ratio * q.velocity_r, -ratio};
}

void report_internal_entropy(const Mesh &mesh, const AxisymmetricGeometry &geometry, const ConservativeField &state,
                             const CaloricallyPerfectGas &gas, const EulerSpatialAssemblyTrace &trace)
{
    std::vector<std::array<double, 4>> variables;
    variables.reserve(state.size());
    for (Index cell = 0; cell < state.size(); ++cell)
        variables.push_back(entropy_variables(gas, state.state(cell)));

    long double net{}, negative{};
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto adjacent{mesh.face_adjacencies()[face]};
        if (adjacent.is_boundary())
            continue;
        const auto left{state.state(adjacent.owner)}, right{state.state(adjacent.neighbor)};
        const auto surface{geometry.face_area_vectors()[face]};
        const auto flux{trace.face_fluxes()[face]};
        const std::array<double, 4> rates{flux.mass, flux.momentum_x, flux.momentum_r, flux.energy};
        long double production{static_cast<long double>(right.momentum_x - left.momentum_x) * surface.x +
                               static_cast<long double>(right.momentum_r - left.momentum_r) * surface.y};
        for (Index k = 0; k < rates.size(); ++k)
            production -=
                static_cast<long double>(variables[adjacent.neighbor].at(k) - variables[adjacent.owner].at(k)) *
                rates.at(k);
        net += production;
        negative += std::min(0.L, production);
    }
    std::cout << "internal_entropy," << net << ',' << negative << '\n';
}
} // namespace

void report_field(const Mesh &mesh, const ConservativeField &state, const EulerBoundaryConditions &boundaries,
                  const EulerLocalSteadyOptions &options, const Index nx, const Index nr, const bool report_entropy)
{
    const CaloricallyPerfectGas gas{heat_capacity_ratio, gas_constant};
    const bool parity{options.spatial_mode == EulerSpatialMode::PolynomialParity};
    AxisymmetricEulerSpatialOperator op{mesh,
                                        gas,
                                        boundaries,
                                        options.spatial_mode,
                                        EulerStencilExtent::Automatic,
                                        options.limiter,
                                        options.positivity,
                                        options.flux};
    EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};
    op.assemble_traced(state, trace);
    const auto &geometry{op.geometry()};
    const AxisymmetricEulerQuadrature rule{geometry,
                                           parity ? EulerFaceRule::GaussTwoPoint : EulerFaceRule::SurfaceCenter};
    std::optional<AxisymmetricEulerReconstruction> fit;
    std::vector<ConservativeGradient> gradients(parity ? state.size() : 0);
    if (parity)
    {
        fit.emplace(geometry, EulerAxisReconstruction::PolynomialParity);
        fit->compute_gradients(state, gradients);
        if (options.limiter.method != ReconstructionLimiter::None)
        {
            const AxisymmetricEulerLimiter limiter{geometry, *fit, rule, options.limiter};
            limiter.apply(state, gradients);
        }
        if (options.positivity == EulerPositivity::ConservativeContraction &&
            AxisymmetricEulerPositivity::apply(mesh, *fit, rule, state, gradients) != op.assembly().positivity())
            throw std::runtime_error("CDV diagnostic failed to reproduce the traced contraction.");
    }
    const auto value_at = [&](const Index cell, const Point2 p) {
        return fit ? fit->evaluate(cell, state.state(cell), gradients[cell], p) : state.state(cell);
    };
    double min_mach{std::numeric_limits<double>::infinity()}, max_mach{-min_mach};
    Index supersonic_points{}, outlet_points{};
    for (Index f = 0; f < mesh.face_count(); ++f)
    {
        const auto adj{mesh.face_adjacencies()[f]};
        if (!adj.is_boundary() || mesh.face_boundary_ids()[f] != boundary_id(BoundaryTag::Outlet))
            continue;
        for (const auto &[point, weight] : rule.face_points(f))
        {
            (void)weight;
            const auto evaluation{compute_euler_characteristic_boundary_flux(
                value_at(adj.owner, point), {1, 0}, boundaries.condition(boundary_id(BoundaryTag::Outlet)), gas)};
            min_mach = std::min(min_mach, evaluation.normal_mach);
            max_mach = std::max(max_mach, evaluation.normal_mach);
            supersonic_points += static_cast<Index>(evaluation.normal_mach >= 1);
            ++outlet_points;
        }
    }
    std::cout << "outlet," << outlet_points << ',' << supersonic_points << ',' << min_mach << ',' << max_mach << '\n';
    report_fluxes(mesh, geometry, trace, op.assembly(), nx);
    if (report_entropy)
    {
        report_internal_entropy(mesh, geometry, state, gas, trace);
        // Compare with the centered physical flux evaluated on the same limited traces.
        // This reference isolates a numerical flux difference, including upwind transport.
        std::array<long double, 4> interior_flux_difference{};
        for (Index face = 0; face < mesh.face_count(); ++face)
        {
            const auto adj{mesh.face_adjacencies()[face]};
            if (adj.is_boundary())
                continue;
            const auto area_vector{mesh.face_area_vectors()[face]};
            const double length{mesh.face_lengths()[face]};
            const Vector2 normal{area_vector.x / length, area_vector.y / length};
            std::array<long double, 4> centered{};
            for (const auto &[point, weight] : rule.face_points(face))
                for (const auto cell : {adj.owner, adj.neighbor})
                {
                    const auto f{compute_physical_euler_flux(value_at(cell, point), normal, gas)};
                    const long double half_weight{.5L * weight};
                    centered[0] += half_weight * f.mass;
                    centered[1] += half_weight * f.momentum_x;
                    centered[2] += half_weight * f.momentum_r;
                    centered[3] += half_weight * f.energy;
                }
            const auto f{trace.face_fluxes()[face]};
            const std::array integrated{f.mass, f.momentum_x, f.momentum_r, f.energy};
            for (Index k = 0; k < integrated.size(); ++k)
                interior_flux_difference.at(k) += std::abs(integrated.at(k) - centered.at(k));
        }
        std::cout << "interior_flux_difference_l1";
        emit(interior_flux_difference);
        std::cout << '\n';
    }

    Index skipped{};
    const auto point_sample = [&](const Index cell, const Point2 p) {
        try
        {
            return sample(gas, value_at(cell, p));
        }
        catch (const EulerStateAdmissibilityError &)
        {
            ++skipped;
            FlowSample unavailable;
            unavailable.fill(std::numeric_limits<double>::quiet_NaN());
            return unavailable;
        }
    };
    for (Index i = 0; i < nx; ++i)
    {
        const double left{axial_node(i, nx)}, right{axial_node(i + 1, nx)}, x{(left + right) / 2};
        const double rw{(radius(left) + radius(right)) / 2};
        const auto axis{point_sample(i, {x, 0})};
        FlowSample mean{};
        for (Index j = 0; j < nr; ++j)
        {
            const Index cell{j * nx + i};
            const double a{static_cast<double>(j) / static_cast<double>(nr)},
                b{static_cast<double>(j + 1) / static_cast<double>(nr)};
            const double center{(a + b) / 2}, half{(b - a) / 2};
            const auto u{state.state(cell)};
            const auto q{sample(gas, u)};
            const auto [xc, rc]{mesh.cell_centers()[cell]};
            std::cout << "cell," << cell << ',' << i << ',' << j << ',' << xc << ',' << rc << ','
                      << geometry.cell_volumes()[cell] << ',' << u.density << ',' << u.momentum_x << ',' << u.momentum_r
                      << ',' << u.total_energy_density;
            emit(q);
            std::cout << '\n';
            for (const double sign : {-1., 1.})
            {
                const double r{center + sign * half / std::sqrt(3.)};
                const auto point{point_sample(cell, {x, r * rw})};
                for (Index k = 0; k < mean.size(); ++k)
                    mean.at(k) += 2 * r * half * point.at(k);
            }
        }
        std::cout << "profile," << x;
        emit(axis);
        emit(mean);
        std::cout << '\n';
    }
    std::cout << "invalid_profile_points," << skipped << '\n';
}
} // namespace cfd::verification::cdv
