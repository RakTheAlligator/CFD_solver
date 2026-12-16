#include "support/AxisymmetricEulerDiagnostics.hpp"

#include "cfd/compressible/boundary/EulerFarfieldBoundaryFlux.hpp"
#include "cfd/compressible/boundary/EulerSlipWallFlux.hpp"
#include "cfd/compressible/limiters/detail/AxisymmetricEulerLimiter.hpp"
#include "cfd/compressible/reconstruction/AxisymmetricEulerReconstruction.hpp"
#include "cfd/compressible/reconstruction/detail/AxisymmetricEulerQuadrature.hpp"
#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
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

namespace
{

using detail::EulerSpatialMode;

struct SpatialFaceTerms
{
    MmsComponents diagonal{}, internal{}, boundary{}, analytic{}, quadrature{}, fit{}, rusanov{}, boundary_trace{},
        boundary_model{};
};

struct FaceComparison
{
    MmsComponents exact_sampled{}, centered_reconstructed{}, closed_analytic{};
};

void add_components(MmsComponents &sum, const MmsComponents &term, const int sign = 1)
{
    for (Index n = 0; n < sum.size(); ++n)
        sum[n] += sign * term[n];
}

MmsComponents minus(MmsComponents a, const MmsComponents &b)
{
    add_components(a, b, -1);
    return a;
}

void accumulate_face(SpatialFaceTerms &sum, const int sign, const bool boundary, const bool diagonal,
                     const MmsComponents &exact, const MmsComponents &native, const FaceComparison &comparison)
{
    auto &group{boundary ? sum.boundary : diagonal ? sum.diagonal : sum.internal};
    add_components(group, minus(exact, native), sign);
    add_components(sum.analytic, exact, sign);
    add_components(sum.quadrature, minus(exact, comparison.exact_sampled), sign);
    if (boundary)
    {
        add_components(sum.boundary_trace, minus(comparison.closed_analytic, native), sign);
        add_components(sum.boundary_model, minus(comparison.exact_sampled, comparison.closed_analytic), sign);
    }
    else
    {
        add_components(sum.fit, minus(comparison.exact_sampled, comparison.centered_reconstructed), sign);
        add_components(sum.rusanov, minus(comparison.centered_reconstructed, native), sign);
    }
}

const char *spatial_mode_name(const EulerSpatialMode mode)
{
    switch (mode)
    {
    case EulerSpatialMode::Constant:
        return "constant";
    case EulerSpatialMode::Linear:
        return "linear";
    case EulerSpatialMode::LinearRegularAxis:
        return "regular";
    case EulerSpatialMode::LinearSurfaceCenter:
        return "center";
    case EulerSpatialMode::PolynomialParity:
        return "parity";
    }
    throw std::invalid_argument("Unknown MMS spatial mode.");
}

void report_spatial_mode(const MmsProbe &probe, const Index nx, const bool axis, const EulerSpatialMode mode,
                         const std::span<const Index> parents, const std::span<const MmsComponents> exact_fluxes,
                         const std::optional<EulerReconstructionLimiterOptions> limiter_probe = std::nullopt)
{
    const Mesh &mesh{probe.mesh.get()};
    const auto &means{probe.state.get()};
    const CaloricallyPerfectGas gas{mms_gamma, 1};
    const auto start{Clock::now()};
    const auto limiter{limiter_probe.value_or(EulerReconstructionLimiterOptions{})};
    const bool limited{limiter.method != ReconstructionLimiter::None};
    detail::AxisymmetricEulerSpatialOperator spatial{
        mesh, gas, probe.boundaries.get(), mode, EulerStencilExtent::Automatic, limiter};
    detail::EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};
    const auto assemble_start{Clock::now()};
    spatial.assemble_traced(means, trace, probe.sources);
    const auto assembled{Clock::now()};
    const auto suffix{limiter.method == ReconstructionLimiter::NishikawaR3       ? "-r3"
                      : limiter.method == ReconstructionLimiter::Venkatakrishnan ? "-venkatakrishnan"
                                                                                 : ""};
    const std::string name{std::string{spatial_mode_name(mode)} + suffix};
    std::cout << "spatial_time," << nx << ',' << name << ','
              << std::chrono::duration<double>(assemble_start - start).count() << ','
              << std::chrono::duration<double>(assembled - assemble_start).count() << '\n';

    // Rebuild only for the independent face and high-order pressure comparisons.
    const bool linear{mode != EulerSpatialMode::Constant};
    const detail::AxisymmetricEulerQuadrature rule{
        spatial.geometry(), mode == EulerSpatialMode::Constant || mode == EulerSpatialMode::LinearSurfaceCenter
                                ? detail::EulerFaceRule::SurfaceCenter
                                : detail::EulerFaceRule::GaussTwoPoint};
    std::optional<AxisymmetricEulerReconstruction> fit;
    std::vector<ConservativeGradient> gradients(linear ? means.size() : 0);
    std::vector<detail::EulerLimiterCell> limiter_cells(limited ? means.size() : 0);
    if (linear)
    {
        fit.emplace(spatial.geometry(),
                    mode == EulerSpatialMode::PolynomialParity    ? EulerAxisReconstruction::PolynomialParity
                    : mode == EulerSpatialMode::LinearRegularAxis ? EulerAxisReconstruction::Regular
                                                                  : EulerAxisReconstruction::Unconstrained);
        fit->compute_gradients(means, gradients);
        if (limited)
        {
            const detail::AxisymmetricEulerLimiter measure{spatial.geometry(), *fit, rule, limiter};
            measure.apply(means, gradients, limiter_cells);
        }
    }
    const auto sample = [&](const Index cell, const Point2 point) {
        return fit ? fit->evaluate(cell, means.state(cell), gradients[cell], point) : means.state(cell);
    };

    std::vector<SpatialFaceTerms> faces(mesh.cell_count());
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        if (spatial.face_areas()[face] == 0)
            continue;
        const auto adjacency{mesh.face_adjacencies()[face]};
        const auto [owner, neighbor]{adjacency};
        const auto geometry{face_geometry(mesh, face)};
        FaceComparison comparison;
        for (const auto &[point, weight] : rule.face_points(face))
        {
            const auto p{mms_primitive(point.x, point.y)};
            const auto u{gas.to_conservative({static_cast<double>(p.rho), static_cast<double>(p.u),
                                              static_cast<double>(p.v), static_cast<double>(p.p)})};
            add_components(comparison.exact_sampled,
                           integrated(compute_physical_euler_flux(u, geometry.normal, gas), weight));
            if (adjacency.is_boundary())
            {
                const auto &bc{probe.boundaries.get().condition(mesh.face_boundary_ids()[face])};
                add_components(comparison.closed_analytic,
                               integrated(boundary_flux(u, geometry.normal, bc, gas), weight));
            }
            else
            {
                const auto left{compute_physical_euler_flux(sample(owner, point), geometry.normal, gas)};
                const auto right{compute_physical_euler_flux(sample(neighbor, point), geometry.normal, gas)};
                add_components(comparison.centered_reconstructed, integrated(left, .5 * weight));
                add_components(comparison.centered_reconstructed, integrated(right, .5 * weight));
            }
        }
        const auto native{components(trace.face_fluxes()[face])};
        const auto &exact{exact_fluxes[face]};
        const bool diagonal{!adjacency.is_boundary() && parents[owner] == parents[neighbor]};
        accumulate_face(faces[owner], 1, adjacency.is_boundary(), diagonal, exact, native, comparison);
        if (!adjacency.is_boundary())
            accumulate_face(faces[neighbor], -1, false, diagonal, exact, native, comparison);
    }

    MmsComponents sum{}, forcing{}, first_row_error{};
    long double max_closure{}, max_axis_momentum{}, max_even_derivative{};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto projected_pressure = [&](const long double x, const long double r) {
            const auto u{sample(cell, {static_cast<double>(x), static_cast<double>(r)})};
            return std::array{static_cast<long double>(gas.evaluate(u).primitive.pressure)};
        };
        const long double geometric{trace.cell_radial_sources()[cell]};
        const long double integrated_fit{
            linear ? 2 * std::numbers::pi_v<long double> *
                         integrate_axisymmetric_cell<1>(mesh, cell, projected_pressure).meridional[0]
                   : geometric};
        const auto &part{faces[cell]};
        const auto rate{components(spatial.residual().state(cell))};
        const auto source{components(probe.sources[cell])};
        auto oracle{minus(source, part.analytic)};
        oracle[2] += probe.geometric_source[cell];
        auto recovered{oracle};
        recovered[2] += geometric - probe.geometric_source[cell];
        for (const auto *term :
             {&part.quadrature, &part.fit, &part.rusanov, &part.boundary_trace, &part.boundary_model})
            add_components(recovered, *term);
        for (Index n = 0; n < rate.size(); ++n)
            max_closure = std::max(max_closure, std::abs(rate[n] - recovered[n]));
        add_components(sum, rate);
        add_components(forcing, source);

        const auto center{mesh.cell_centers()[cell]};
        if (axis && center.y < 1.0 / static_cast<double>(nx))
        {
            const auto at_axis{components(sample(cell, {center.x, 0}))};
            const auto exact{mms_conservative(mms_primitive(center.x, 0))};
            for (Index n = 0; n < at_axis.size(); ++n)
                first_row_error[n] = std::max(first_row_error[n], std::abs(at_axis[n] - exact[n]));
            max_axis_momentum = std::max(max_axis_momentum, std::abs(at_axis[2]));
            if (fit)
            {
                const auto dr{
                    components(fit->point_gradient(cell, means.state(cell), gradients[cell], {center.x, 0}).dr)};
                max_even_derivative =
                    std::max({max_even_derivative, std::abs(dr[0]), std::abs(dr[1]), std::abs(dr[3])});
            }
        }
        std::cout << "spatial_cell," << nx << ',' << name << ',' << cell << ',' << parents[cell] << ',' << center.x
                  << ',' << center.y << ',' << probe.volumes[cell];
        for (const auto *term : std::array<const MmsComponents *, 10>{
                 &rate, &part.diagonal, &part.internal, &part.boundary, &part.quadrature, &part.fit, &part.rusanov,
                 &part.boundary_trace, &part.boundary_model, &oracle})
            emit(*term);
        std::cout << ',' << integrated_fit - probe.geometric_source[cell] << ',' << geometric - integrated_fit << '\n';
        if (limiter_probe)
        {
            MmsComponents face_error{}, source_error{}, excess{};
            double min_density{std::numeric_limits<double>::infinity()}, min_pressure{min_density};
            const auto check_point = [&](const Point2 p, MmsComponents &error) {
                const auto u{sample(cell, p)};
                const auto q{gas.evaluate(u).primitive};
                min_density = std::min(min_density, u.density);
                min_pressure = std::min(min_pressure, q.pressure);
                auto result{components(u)};
                const auto exact{mms_conservative(mms_primitive(p.x, p.y))};
                for (Index k = 0; k < error.size(); ++k)
                    error[k] = std::max(error[k], std::abs(result[k] - exact[k]));
                if (limited)
                {
                    if (mode == EulerSpatialMode::PolynomialParity)
                        result[2] /= p.y;
                    const auto &bounds{limiter_cells[cell]};
                    for (Index k = 0; k < excess.size(); ++k)
                        excess[k] = std::max({excess[k], bounds.lower[k] - result[k], result[k] - bounds.upper[k]});
                }
            };
            const auto offsets{mesh.cell_node_offsets()};
            for (const auto face : mesh.cell_faces().subspan(offsets[cell], offsets[cell + 1] - offsets[cell]))
                for (const auto &point : rule.face_points(face))
                    check_point(point.point, face_error);
            for (const auto &point : rule.source_points(cell))
                check_point(point.point, source_error);
            std::cout << "limiter_cell," << nx << ',' << name << ',' << cell << ',' << center.x << ',' << center.y
                      << ',' << min_density << ',' << min_pressure;
            const auto factors{limited ? limiter_cells[cell].coefficient : std::array{1., 1., 1., 1.}};
            for (const auto coefficient : factors)
                std::cout << ',' << coefficient;
            emit(face_error);
            emit(source_error);
            if (limited)
                emit(excess);
            std::cout << '\n';
            if (limited)
            {
                const auto &observation{limiter_cells[cell]};
                for (const auto family : {std::string_view{"face"}, std::string_view{"source"}})
                {
                    const auto &ratios{family == "face" ? observation.face_ratios : observation.source_ratios};
                    for (Index k = 0; k < ratios.size(); ++k)
                    {
                        const auto &record{ratios[k]};
                        std::cout << "limiter_ratio," << nx << ',' << name << ',' << cell << ',' << center.x << ','
                                  << center.y << ',' << family << ',' << k;
                        for (const auto count : record.count)
                            std::cout << ',' << count;
                        std::cout << ',' << record.minimum_coefficient << ',' << record.limiting_ratio << ','
                                  << record.point << '\n';
                    }
                }
            }
        }
    }

    add_components(sum, components(spatial.boundary_outflow()));
    add_components(sum, forcing, -1);
    sum[2] -= spatial.radial_source();
    for (const auto closure : sum)
        if (!std::isfinite(closure) || std::abs(closure) > tolerance)
            throw std::runtime_error("MMS reconstructed spatial global balance failed.");
    if (!std::isfinite(max_closure) || max_closure > tolerance)
        throw std::runtime_error("MMS reconstructed spatial cell balance failed.");
    std::cout << "spatial_balance," << nx << ',' << name << ',' << max_closure;
    emit(sum);
    std::cout << '\n';
    if (axis)
    {
        std::cout << "spatial_axis," << nx << ',' << name << ',' << max_axis_momentum << ',' << max_even_derivative;
        emit(first_row_error);
        std::cout << '\n';
    }
}

} // namespace

void report_mms_spatial_probe(const MmsProbe &probe, const Index nx, const bool axis, const bool include_surface_center,
                              const std::optional<EulerReconstructionLimiterOptions> limiter_probe)
{
    const auto &mesh{probe.mesh.get()};
    std::vector<Index> parents;
    parents.reserve(mesh.cell_count());
    for (const auto center : mesh.cell_centers())
        parents.push_back(parent_index(center, nx, axis ? 0.0 : .25));
    std::vector<MmsComponents> reference;
    reference.reserve(mesh.face_count());
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto [a, b, normal]{face_geometry(mesh, face)};
        reference.push_back(mms_exact_face_flux(a, b, normal));
    }
    if (limiter_probe)
    {
        const auto mode{axis ? EulerSpatialMode::PolynomialParity : EulerSpatialMode::Linear};
        report_spatial_mode(probe, nx, axis, mode, parents, reference, EulerReconstructionLimiterOptions{});
        if (limiter_probe->method != ReconstructionLimiter::None)
            report_spatial_mode(probe, nx, axis, mode, parents, reference, limiter_probe);
        return;
    }
    report_spatial_mode(probe, nx, axis, EulerSpatialMode::Constant, parents, reference);
    report_spatial_mode(probe, nx, axis, EulerSpatialMode::Linear, parents, reference);
    if (axis)
        report_spatial_mode(probe, nx, axis, EulerSpatialMode::LinearRegularAxis, parents, reference);
    if (include_surface_center)
        report_spatial_mode(probe, nx, axis, EulerSpatialMode::LinearSurfaceCenter, parents, reference);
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
