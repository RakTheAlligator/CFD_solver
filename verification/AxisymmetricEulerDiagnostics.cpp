#include "support/AxisymmetricEulerDiagnostics.hpp"

#include "cfd/compressible/EulerFarfieldBoundaryFlux.hpp"
#include "cfd/compressible/EulerSlipWallFlux.hpp"
#include "cfd/compressible/detail/AxisymmetricEulerSpatialOperator.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <vector>

namespace cfd::verification
{
namespace
{
using Clock = std::chrono::steady_clock;
constexpr long double tolerance{5e-12L};
constexpr double cfl{.4};

MmsComponents components(const ConservativeState &u)
{
    return {u.density, u.momentum_x, u.momentum_r, u.total_energy_density};
}

MmsComponents components(const EulerIntegralQuantities &q)
{
    return {q.mass, q.momentum_x, q.momentum_r, q.energy};
}

MmsComponents integrated(const EulerFlux &flux, const double area)
{
    const long double a{area};
    return {a * flux.mass, a * flux.momentum_x, a * flux.momentum_r, a * flux.energy};
}

void emit(const MmsComponents &values)
{
    for (const auto value : values)
        std::cout << ',' << value;
}

struct ProbeFace
{
    Point2 a, b;
    Vector2 normal;
};

ProbeFace face_geometry(const Mesh &mesh, const Index face)
{
    const auto ids{mesh.faces()[face].node_ids};
    const auto normal{mesh.face_area_vectors()[face]};
    const auto length{mesh.face_lengths()[face]};
    return {mesh.nodes()[ids[0]], mesh.nodes()[ids[1]], {normal.x / length, normal.y / length}};
}

EulerFlux boundary_flux(const ConservativeState &u, const Vector2 normal, const EulerBoundaryCondition &bc,
                        const CaloricallyPerfectGas &gas)
{
    if (bc.type() == EulerBoundaryConditionType::SlipWall)
        return compute_euler_slip_wall_flux(u, normal, gas).flux;
    if (bc.type() == EulerBoundaryConditionType::Farfield)
        return compute_euler_farfield_boundary_flux(u, normal, bc, gas).flux;
    throw std::invalid_argument("MMS probe expects farfield or slip wall on nonzero-area boundary faces.");
}

const char *boundary_side(const ProbeFace &face)
{
    if (face.normal.x < 0)
        return "left";
    if (face.normal.x > 0)
        return "right";
    return face.normal.y > 0 ? "outer" : "inner";
}

Index parent_index(const Point2 center, const Index nx, const double inner)
{
    return static_cast<Index>((center.y - inner) * nx) * nx + static_cast<Index>(center.x * nx);
}

void report_cell_moments(const Mesh &mesh, const Index cell, const Index nx, const Index parent, const double inner,
                         const double production_volume, const double production_source_coefficient)
{
    const auto offsets{mesh.cell_node_offsets()};
    const auto ids{mesh.cell_nodes().subspan(offsets[cell], offsets[cell + 1] - offsets[cell])};
    const long double xl{static_cast<long double>(parent % nx) / nx},
        rl{inner + static_cast<long double>(parent / nx) / nx};
    const auto integral{integrate_axisymmetric_cell<6>(mesh, cell, [xl, rl, nx](long double x, long double r) {
        const long double a{(x - xl) * nx}, b{(r - rl) * nx};
        return std::array{1.0L, a, b, a * a, a * b, b * b};
    })};
    std::cout << "moments," << nx << ',' << cell << ',' << parent << ',' << ids.size() << ',' << integral.area << ','
              << integral.volume << ',' << production_volume << ',' << production_source_coefficient << ','
              << (mesh.cell_centers()[cell].x - xl) * nx << ',' << (mesh.cell_centers()[cell].y - rl) * nx;
    for (const auto id : ids)
    {
        const auto point{mesh.nodes()[id]};
        std::cout << ',' << (point.x - xl) * nx << ',' << (point.y - rl) * nx;
    }
    for (Index n = 0; n < integral.meridional.size(); ++n)
        std::cout << ',' << integral.meridional[n] / integral.area;
    for (const auto moment : integral.volume_average())
        std::cout << ',' << moment;
    std::cout << '\n';
}

void report_face_moments(const Index nx, const Index face, const ProbeFace &geometry, const double production_area)
{
    using axisymmetric_quadrature::nodes;
    using axisymmetric_quadrature::weights;
    const long double ra{geometry.a.y}, rb{geometry.b.y}, dr{rb - ra};
    const long double length{std::hypot(geometry.b.x - static_cast<long double>(geometry.a.x), dr)};
    constexpr auto pi{std::numbers::pi_v<long double>};
    std::array<long double, 3> integrals{};
    for (Index q = 0; q < nodes.size(); ++q)
    {
        const long double s{(1 + nodes[q]) / 2}, weight{pi * length * (ra + s * dr) * weights[q]};
        integrals[0] += weight;
        integrals[1] += weight * s;
        integrals[2] += weight * s * s;
    }
    std::cout << "face_moments," << nx << ',' << face << ',' << ra << ',' << rb << ',' << length << ','
              << production_area << ',' << integrals[0] << ',' << integrals[1] << ',' << integrals[2] << '\n';
}

struct CellFluxDefect
{
    MmsComponents diagonal{}, internal{}, boundary{}, analytic_outflow{};
};

struct BoundaryReplacement
{
    Index owner;
    Vector2 normal;
    const EulerBoundaryCondition *condition;
    double area;
    MmsComponents exact;
};

MmsComponents inventory(const ConservativeField &state, const std::span<const double> volumes)
{
    MmsComponents sum{};
    for (Index cell = 0; cell < state.size(); ++cell)
    {
        const auto values{components(state.state(cell))};
        for (Index n = 0; n < values.size(); ++n)
            sum[n] += volumes[cell] * values[n];
    }
    return sum;
}
} // namespace

void report_mms_frozen_probe(const MmsProbe &probe, const Index nx)
{
    const auto &mesh{probe.mesh.get()};
    const CaloricallyPerfectGas gas{mms_gamma, 1};
    detail::AxisymmetricEulerSpatialOperator spatial{mesh, gas, probe.boundaries.get()};
    spatial.assemble(probe.state.get(), nullptr, probe.sources);
    const double inner{std::ranges::min(mesh.nodes(), {}, &Point2::y).y};
    std::vector<Index> parents;
    parents.reserve(mesh.cell_count());
    for (const auto center : mesh.cell_centers())
        parents.push_back(parent_index(center, nx, inner));
    std::vector<CellFluxDefect> cells(mesh.cell_count());
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto [owner, neighbor]{mesh.face_adjacencies()[face]};
        const auto geometry{face_geometry(mesh, face)};
        const auto area{spatial.face_areas()[face]};
        report_face_moments(nx, face, geometry, area);
        if (area == 0)
            continue;
        const auto left{probe.state.get().state(owner)};
        const auto analytic{mms_exact_face_flux(geometry.a, geometry.b, geometry.normal)};
        if (neighbor == invalid_index)
        {
            const auto num{
                integrated(boundary_flux(left, geometry.normal,
                                         probe.boundaries.get().condition(mesh.face_boundary_ids()[face]), gas),
                           area)};
            for (Index n = 0; n < num.size(); ++n)
            {
                cells[owner].analytic_outflow[n] += analytic[n];
                cells[owner].boundary[n] += analytic[n] - num[n];
            }
            std::cout << "external," << nx << ',' << owner << ',' << boundary_side(geometry) << ',' << area;
            emit(num);
            emit(analytic);
            std::cout << '\n';
        }
        else
        {
            const auto num{integrated(
                compute_rusanov_flux(left, probe.state.get().state(neighbor), geometry.normal, gas).flux, area)};
            const bool diagonal{parents[owner] == parents[neighbor]};
            auto &a{diagonal ? cells[owner].diagonal : cells[owner].internal};
            auto &b{diagonal ? cells[neighbor].diagonal : cells[neighbor].internal};
            for (Index n = 0; n < num.size(); ++n)
            {
                a[n] += analytic[n] - num[n];
                b[n] -= analytic[n] - num[n];
                cells[owner].analytic_outflow[n] += analytic[n];
                cells[neighbor].analytic_outflow[n] -= analytic[n];
            }
        }
    }

    long double max_closure{};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto &face{cells[cell]};
        const auto rate{components(spatial.residual().state(cell))};
        const long double geometric_num{
            static_cast<long double>(spatial.geometry().cell_radial_source_coefficients()[cell]) *
            gas.evaluate(probe.state.get().state(cell)).primitive.pressure};
        const MmsComponents geometric{0, 0, geometric_num - probe.geometric_source[cell], 0};
        auto manufactured{components(probe.sources[cell])};
        for (Index n = 0; n < rate.size(); ++n)
        {
            manufactured[n] += (n == 2 ? probe.geometric_source[cell] : 0) - face.analytic_outflow[n];
            max_closure = std::max(max_closure, std::abs(rate[n] - face.diagonal[n] - face.internal[n] -
                                                         face.boundary[n] - geometric[n] - manufactured[n]));
        }
        std::cout << "cell_defect," << nx << ',' << cell << ',' << parents[cell] << ',' << probe.volumes[cell];
        emit(rate);
        emit(face.diagonal);
        emit(face.internal);
        emit(face.boundary);
        emit(geometric);
        emit(manufactured);
        std::cout << '\n';
        report_cell_moments(mesh, cell, nx, parents[cell], inner, spatial.geometry().cell_volumes()[cell],
                            spatial.geometry().cell_radial_source_coefficients()[cell]);
    }
    if (!std::isfinite(max_closure) || max_closure > tolerance)
        throw std::runtime_error("MMS frozen face and source decomposition does not recover the assembled residual.");
    std::cout << "probe_closure," << nx << ',' << max_closure << '\n';
}

ConservativeField run_mms_exact_boundary(const MmsProbe &probe, const Index nx, const Index steps,
                                         const double final_time, const Clock::time_point deadline)
{
    const auto &mesh{probe.mesh.get()};
    const CaloricallyPerfectGas gas{mms_gamma, 1};
    detail::AxisymmetricEulerSpatialOperator spatial{mesh, gas, probe.boundaries.get()};
    ConservativeField field{probe.state.get()};
    std::vector<BoundaryReplacement> replacements;
    std::vector<MmsComponents> correction(field.size());
    MmsComponents outward{}, source{};
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto adjacency{mesh.face_adjacencies()[face]};
        if (!adjacency.is_boundary() || spatial.face_areas()[face] == 0)
            continue;
        const auto g{face_geometry(mesh, face)};
        const auto exact{mms_exact_face_flux(g.a, g.b, g.normal)};
        replacements.push_back({adjacency.owner, g.normal,
                                &probe.boundaries.get().condition(mesh.face_boundary_ids()[face]),
                                spatial.face_areas()[face], exact});
        for (Index n = 0; n < outward.size(); ++n)
            outward[n] += exact[n];
    }
    for (const auto &q : probe.sources)
    {
        const auto values{components(q)};
        for (Index n = 0; n < source.size(); ++n)
            source[n] += values[n];
    }
    const auto volumes{spatial.geometry().cell_volumes()};
    const auto start_inventory{inventory(field, volumes)};
    const double dt{final_time / steps};
    double max_cfl{}, min_density{std::numeric_limits<double>::infinity()}, min_pressure{min_density};
    long double geometric_integral{};
    const auto start{Clock::now()};
    for (Index step = 0; step < steps; ++step)
    {
        if (Clock::now() >= deadline)
            throw std::runtime_error("MMS exact boundary reached its wall-time limit.");
        spatial.assemble(field, nullptr, probe.sources);
        geometric_integral += static_cast<long double>(dt) * spatial.radial_source();
        std::ranges::fill(correction, MmsComponents{});
        for (const auto &face : replacements)
        {
            const auto native{
                integrated(boundary_flux(field.state(face.owner), face.normal, *face.condition, gas), face.area)};
            for (Index n = 0; n < native.size(); ++n)
                correction[face.owner][n] += native[n] - face.exact[n];
        }
        for (Index cell = 0; cell < field.size(); ++cell)
        {
            const double courant{dt * spatial.wave_sums()[cell] / volumes[cell]};
            if (!std::isfinite(courant) || courant > cfl)
                throw std::runtime_error("MMS exact-boundary step exceeds the production CFL diagnostic.");
            max_cfl = std::max(max_cfl, courant);
            auto u{components(field.state(cell))};
            const auto rate{components(spatial.residual().state(cell))};
            const long double scale{static_cast<long double>(dt) / volumes[cell]};
            for (Index n = 0; n < u.size(); ++n)
                u[n] += scale * (rate[n] + correction[cell][n]);
            for (const auto component : u)
                if (!std::isfinite(component) || std::abs(component) > std::numeric_limits<double>::max())
                    throw std::runtime_error("MMS exact-boundary step produced an invalid conservative state.");
            const ConservativeState next{static_cast<double>(u[0]), static_cast<double>(u[1]),
                                         static_cast<double>(u[2]), static_cast<double>(u[3])};
            const auto primitive{gas.evaluate(next).primitive};
            min_density = std::min(min_density, primitive.density);
            min_pressure = std::min(min_pressure, primitive.pressure);
            field.set_state(cell, next);
        }
    }
    const auto end{inventory(field, volumes)};
    std::cout << "exact_run," << nx << ',' << steps << ',' << dt * steps << ',' << max_cfl << ',' << min_density << ','
              << min_pressure << ',' << std::chrono::duration<double>(Clock::now() - start).count();
    for (Index n = 0; n < end.size(); ++n)
    {
        const auto defect{end[n] - start_inventory[n] + final_time * (outward[n] - source[n]) -
                          (n == 2 ? geometric_integral : 0)};
        if (!std::isfinite(defect) || std::abs(defect) > tolerance)
            throw std::runtime_error("MMS exact-boundary inventory check failed.");
        std::cout << ',' << defect;
    }
    std::cout << '\n';
    return field;
}

} // namespace cfd::verification
