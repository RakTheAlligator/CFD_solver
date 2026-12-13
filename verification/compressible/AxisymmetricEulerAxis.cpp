#include "cfd/compressible/fluxes/EulerFlux.hpp"
#include "cfd/compressible/reconstruction/AxisymmetricEulerReconstruction.hpp"
#include "cfd/compressible/reconstruction/detail/AxisymmetricEulerQuadrature.hpp"
#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "support/AxisymmetricEulerManufactured.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <span>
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

constexpr auto pi{std::numbers::pi_v<long double>};
constexpr long double tolerance{5e-12L};
constexpr std::array<Index, 4> levels{8, 16, 32, 64};

struct AnalyticState
{
    MmsPrimitive primitive{}, dx{}, dr{};
};

AnalyticState analytic(const std::string_view field, const long double x, const long double r)
{
    const auto r2{r * r};
    if (field == "rest" || field == "axial")
        return {.primitive = {1, field == "rest" ? 0.0L : .35L, 0, 1}};
    if (field == "pressure")
        return {.primitive = {1, 0, 0, 1 + .22L * r2}, .dr = {0, 0, 0, .44L * r}};
    if (field == "odd")
        return {.primitive = {1, 0, .14L * r, 1}, .dr = {0, 0, .14L, 0}};
    if (field == "mixed")
        return {.primitive = {1, .32L, r * (.14L + .09L * x + .025L * r2), 1},
                .dx = {0, 0, .09L * r, 0},
                .dr = {0, 0, .14L + .09L * x + .075L * r2, 0}};
    if (field == "even")
        return {.primitive = {1 + .1L * x + .15L * r2, .28L + .08L * x + .06L * r2, 0, 1 + .13L * x + .11L * r2},
                .dx = {.1L, .08L, 0, .13L},
                .dr = {.3L * r, .12L * r, 0, .22L * r}};
    if (field != "mms")
        throw std::invalid_argument("Unknown axis verification field.");
    return {mms_primitive(x, r),
            {.12L + .05L * r2, .09L + .05L * r2, .07L * r * (1 - r2), .16L + .08L * r2},
            {2 * r * (.08L + .05L * x), 2 * r * (.06L + .05L * x), (1 - 3 * r2) * (.18L + .07L * x),
             2 * r * (.11L + .08L * x)}};
}

MmsComponents components(const ConservativeState &u)
{
    return {u.density, u.momentum_x, u.momentum_r, u.total_energy_density};
}

MmsComponents components(const EulerIntegralQuantities &q)
{
    return {q.mass, q.momentum_x, q.momentum_r, q.energy};
}

ConservativeState as_state(const MmsComponents &u)
{
    return {static_cast<double>(u[0]), static_cast<double>(u[1]), static_cast<double>(u[2]), static_cast<double>(u[3])};
}

using FaceTerms = std::array<long double, 5>; // mass, axial, radial convection, energy, radial pressure

FaceTerms exact_flux(const MmsPrimitive &q, const Vector2 normal)
{
    const auto u{mms_conservative(q)};
    const auto un{q.u * normal.x + q.v * normal.y};
    return {q.rho * un, u[1] * un + q.p * normal.x, u[2] * un, (u[3] + q.p) * un, q.p * normal.y};
}

struct FaceReference
{
    Point2 a{}, b{};
    Vector2 normal{};
    FaceTerms exact{};
};

FaceReference face_reference(const Mesh &mesh, const Index face, const std::string_view field)
{
    const auto ids{mesh.faces()[face].node_ids};
    const auto a{mesh.nodes()[ids[0]]}, b{mesh.nodes()[ids[1]]};
    const auto vector{mesh.face_area_vectors()[face]};
    const auto length{mesh.face_lengths()[face]};
    FaceReference ref{a, b, {vector.x / length, vector.y / length}, {}};
    using axisymmetric_quadrature::nodes;
    using axisymmetric_quadrature::weights;
    for (Index q = 0; q < nodes.size(); ++q)
    {
        const auto s{(1 + nodes[q]) / 2};
        const auto r{std::lerp(static_cast<long double>(a.y), static_cast<long double>(b.y), s)};
        const auto x{std::lerp(static_cast<long double>(a.x), static_cast<long double>(b.x), s)};
        const auto exact{exact_flux(analytic(field, x, r).primitive, ref.normal)};
        for (Index k = 0; k < exact.size(); ++k)
            ref.exact[k] += pi * length * r * weights[q] * exact[k];
    }
    return ref;
}

MmsCase fixture(const Index n, const EulerTubeCells topology, const std::string_view field, const bool axis)
{
    if (field == "mms")
        return make_axisymmetric_mms_case(n, axis, topology);
    auto raw{make_euler_tube(n, n, topology)};
    using BC = EulerBoundaryConditionType;
    const bool outer_wall{field != "odd" && field != "mixed"};
    std::vector<EulerBoundaryCondition> bc{BC::Axis};
    raw.boundary_groups = {{0, "axis"}};
    if (outer_wall)
    {
        bc.emplace_back(BC::SlipWall);
        raw.boundary_groups.push_back({1, "wall"});
    }
    for (auto &edge : raw.boundary_edges)
    {
        if (edge.boundary_id == 0 || (edge.boundary_id == 1 && outer_wall))
            continue;
        const auto a{raw.nodes[edge.node_ids[0]]}, b{raw.nodes[edge.node_ids[1]]};
        const auto center{AxisymmetricReconstructionGeometry::surface_center(a, b)};
        if (!center.has_value())
            throw std::logic_error("A non-axis analytic boundary must have a surface center.");
        const auto q{analytic(field, center->x, center->y).primitive};
        edge.boundary_id = bc.size();
        raw.boundary_groups.push_back({edge.boundary_id, "analytic_" + std::to_string(edge.boundary_id)});
        bc.push_back(EulerBoundaryCondition::farfield({static_cast<double>(q.rho), static_cast<double>(q.u),
                                                       static_cast<double>(q.v), static_cast<double>(q.p)}));
    }
    return {std::move(raw), EulerBoundaryConditions{bc.size(), std::move(bc)}};
}

struct CellReference
{
    long double volume{}, source{}, pressure_divergence{};
};

struct CellDefect
{
    FaceTerms exact_out{};
    long double adv_fit{}, pressure_fit{}, adv_quadrature{}, pressure_quadrature{}, rusanov{}, boundary{};
    long double inner_face{}, outer_face{}, point_error{}, gradient_error{};
    long double radial_point_error{}, diagonal{}, numerical_quadrature{};
};

void accumulate_face(CellDefect &c, const FaceReference &ref, const bool boundary, const int sign,
                     const long double exact_adv, const long double exact_pressure, const long double fit_adv,
                     const long double fit_pressure, const long double native, const double cell_radius)
{
    c.adv_fit += sign * (exact_adv - fit_adv);
    c.pressure_fit += sign * (exact_pressure - fit_pressure);
    c.adv_quadrature += sign * (ref.exact[2] - exact_adv);
    c.pressure_quadrature += sign * (ref.exact[4] - exact_pressure);
    auto &closure{boundary ? c.boundary : c.rusanov};
    closure += sign * (fit_adv + fit_pressure - native);
    for (Index k = 0; k < ref.exact.size(); ++k)
        c.exact_out[k] += sign * ref.exact[k];

    if (ref.a.y != ref.b.y)
        return;
    auto &ring_face{ref.a.y < cell_radius ? c.inner_face : c.outer_face};
    ring_face += sign * (ref.exact[2] + ref.exact[4] - native);
}

struct StudyMode
{
    std::string_view name;
    EulerSpatialMode spatial;
    EulerAxisReconstruction reconstruction;
    EulerStencilExtent extent{EulerStencilExtent::Minimal};
};

struct StudyCase
{
    std::string_view field;
    Index n;
    bool axis;
    bool stencils;
};

constexpr std::array modes{
    StudyMode{"linear", EulerSpatialMode::Linear, EulerAxisReconstruction::Unconstrained},
    StudyMode{"regular", EulerSpatialMode::LinearRegularAxis, EulerAxisReconstruction::Regular},
    StudyMode{"parity", EulerSpatialMode::PolynomialParity, EulerAxisReconstruction::PolynomialParity}};
constexpr std::array stencil_modes{modes[0], modes[2],
                                   StudyMode{"linear-wide", EulerSpatialMode::Linear,
                                             EulerAxisReconstruction::Unconstrained, EulerStencilExtent::TwoRings},
                                   StudyMode{"parity-wide", EulerSpatialMode::PolynomialParity,
                                             EulerAxisReconstruction::PolynomialParity, EulerStencilExtent::TwoRings}};

long double radial_flux_gauss9(const FaceReference &ref, const CaloricallyPerfectGas &gas, const auto &reconstruct,
                               const Index owner, const Index neighbor)
{
    using axisymmetric_quadrature::nodes;
    using axisymmetric_quadrature::weights;
    const auto length{std::hypot(ref.b.x - ref.a.x, ref.b.y - ref.a.y)};
    long double integrated{};
    for (Index q = 0; q < nodes.size(); ++q)
    {
        const auto s{(1 + static_cast<double>(nodes[q])) / 2};
        const Point2 p{std::lerp(ref.a.x, ref.b.x, s), std::lerp(ref.a.y, ref.b.y, s)};
        const auto flux{compute_rusanov_flux(reconstruct(owner, p), reconstruct(neighbor, p), ref.normal, gas)};
        integrated += pi * length * p.y * weights[q] * flux.flux.momentum_r;
    }
    return integrated;
}

bool same_parent(const Point2 a, const Point2 b, const StudyCase study)
{
    const auto n{static_cast<double>(study.n)};
    const double r0{study.axis ? 0.0 : .25};
    return std::floor(n * a.x) == std::floor(n * b.x) && std::floor(n * (a.y - r0)) == std::floor(n * (b.y - r0));
}

void report(const Mesh &mesh, const EulerBoundaryConditions &boundaries, const ConservativeField &means,
            const std::span<const CellReference> cells, const std::span<const FaceReference> faces,
            const StudyMode mode, const StudyCase study)
{
    const auto field{study.field};
    const auto n{study.n};
    const auto stencils{study.stencils};
    const CaloricallyPerfectGas gas{mms_gamma, 1};
    AxisymmetricEulerSpatialOperator spatial{mesh, gas, boundaries, mode.spatial, mode.extent};
    EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};
    spatial.assemble_traced(means, trace);
    const AxisymmetricEulerQuadrature rule{spatial.geometry(), EulerFaceRule::GaussTwoPoint};
    std::vector<EulerReconstructionMetrics> stencil_metrics(stencils ? mesh.cell_count() : 0);
    const AxisymmetricEulerReconstruction fit{spatial.geometry(), mode.reconstruction, mode.extent, stencil_metrics};
    std::vector<ConservativeGradient> coefficients(mesh.cell_count());
    fit.compute_gradients(means, coefficients);
    const auto reconstruct = [&](const Index cell, const Point2 p) {
        return fit.evaluate(cell, means.state(cell), coefficients[cell], p);
    };
    std::vector<CellDefect> defect(mesh.cell_count());
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto [owner, neighbor]{mesh.face_adjacencies()[face]};
        const auto &ref{faces[face]};
        long double exact_adv{}, exact_pressure{}, fit_adv{}, fit_pressure{};
        for (const auto &[point, weight] : rule.face_points(face))
        {
            const auto q{analytic(field, point.x, point.y).primitive};
            const auto exact{exact_flux(q, ref.normal)};
            const auto exact_u{mms_conservative(q)};
            exact_adv += weight * exact[2];
            exact_pressure += weight * exact[4];
            for (const auto cell : {owner, neighbor})
            {
                if (cell == invalid_index)
                    continue;
                const auto u{reconstruct(cell, point)};
                const auto p{gas.evaluate(u).primitive};
                const auto weight_side{neighbor == invalid_index ? weight : .5 * weight};
                const long double un{p.velocity_x * ref.normal.x + p.velocity_r * ref.normal.y};
                fit_adv += weight_side * u.momentum_r * un;
                fit_pressure += weight_side * p.pressure * ref.normal.y;
                const auto values{components(u)};
                for (Index k = 0; k < values.size(); ++k)
                    defect[cell].point_error = std::max(defect[cell].point_error, std::abs(values[k] - exact_u[k]));
                if (stencils)
                    defect[cell].radial_point_error =
                        std::max(defect[cell].radial_point_error, std::abs(values[2] - exact_u[2]));
            }
        }
        const auto native{trace.face_fluxes()[face].momentum_r};
        accumulate_face(defect[owner], ref, neighbor == invalid_index, 1, exact_adv, exact_pressure, fit_adv,
                        fit_pressure, native, mesh.cell_centers()[owner].y);
        if (neighbor != invalid_index)
        {
            accumulate_face(defect[neighbor], ref, false, -1, exact_adv, exact_pressure, fit_adv, fit_pressure, native,
                            mesh.cell_centers()[neighbor].y);
            if (stencils)
            {
                const auto quad_error{radial_flux_gauss9(ref, gas, reconstruct, owner, neighbor) - native};
                defect[owner].numerical_quadrature += quad_error;
                defect[neighbor].numerical_quadrature -= quad_error;
                if (same_parent(mesh.cell_centers()[owner], mesh.cell_centers()[neighbor], study))
                {
                    const auto diagonal{ref.exact[2] + ref.exact[4] - native};
                    defect[owner].diagonal += diagonal;
                    defect[neighbor].diagonal -= diagonal;
                }
            }
        }
    }
    MmsComponents balance{};
    long double source_sum{}, max_closure{}, max_identity{};
    for (Index cell = 0; cell < cells.size(); ++cell)
    {
        const auto &ref{cells[cell]};
        auto &d{defect[cell]};
        const auto planar = [&](const long double x, const long double r) {
            const auto u{reconstruct(cell, {static_cast<double>(x), static_cast<double>(r)})};
            return std::array{static_cast<long double>(gas.evaluate(u).primitive.pressure)};
        };
        const long double source_fit{2 * pi * integrate_axisymmetric_cell<1>(mesh, cell, planar).meridional[0]};
        const auto source{trace.cell_radial_sources()[cell]};
        const auto source_error{source_fit - ref.source}, source_quad{source - source_fit};
        const auto p_coupled{d.pressure_fit + d.pressure_quadrature + source_error + source_quad};
        max_identity = std::max(max_identity, std::abs(ref.source - d.exact_out[4] - ref.pressure_divergence));
        const auto residual{components(spatial.residual().state(cell))};
        MmsComponents error{};
        for (Index k = 0; k < error.size(); ++k)
        {
            error[k] = residual[k] + d.exact_out[k] + (k == 2 ? d.exact_out[4] - ref.source : 0);
            balance[k] += residual[k];
        }
        source_sum += source;
        max_closure = std::max(max_closure,
                               std::abs(error[2] - p_coupled - d.adv_fit - d.adv_quadrature - d.rusanov - d.boundary));
        const auto center{fit.geometry().volume_centers()[cell]};
        const auto q{analytic(field, center.x, center.y)};
        const auto g{fit.point_gradient(cell, means.state(cell), coefficients[cell], center)};
        const auto dx{components(g.dx)}, dr{components(g.dr)};
        const auto dx_ref{mms_conservative_derivative(q.primitive, q.dx)};
        const auto dr_ref{mms_conservative_derivative(q.primitive, q.dr)};
        for (Index k = 0; k < dx.size(); ++k)
            d.gradient_error = std::max({d.gradient_error, std::abs(dx[k] - dx_ref[k]), std::abs(dr[k] - dr_ref[k])});
        std::cout << "cell," << n << ',' << field << ',' << mode.name << ',' << cell << ',' << center.x << ','
                  << center.y << ',' << ref.volume;
        for (const auto value : error)
            std::cout << ',' << value;
        for (const auto value :
             {p_coupled, source_error, source_quad, d.pressure_fit, d.pressure_quadrature, d.adv_fit, d.adv_quadrature,
              d.rusanov, d.boundary, d.inner_face, d.outer_face, ref.pressure_divergence})
            std::cout << ',' << value;
        std::cout << ',' << d.point_error << ',' << d.gradient_error;
        if (stencils)
            std::cout << ',' << d.radial_point_error << ',' << d.diagonal << ',' << d.numerical_quadrature;
        std::cout << '\n';
        if (stencils)
        {
            std::cout << "stencil," << n << ',' << mode.name << ',' << cell << ',' << center.x << ',' << center.y;
            const auto &metrics{stencil_metrics[cell]};
            for (const auto &fit_metrics : {metrics.even, metrics.odd})
                std::cout << ',' << fit_metrics.first_neighbors << ',' << fit_metrics.neighbors << ','
                          << fit_metrics.first_rcond << ',' << fit_metrics.rcond << ','
                          << fit_metrics.coefficient_l1 / static_cast<double>(n);
            std::cout << '\n';
        }
        if ((field == "rest" || field == "axial") &&
            std::ranges::any_of(residual, [&](long double value) { return std::abs(value) / ref.volume > tolerance; }))
            throw std::runtime_error("Uniform axis state does not balance.");
    }
    const auto boundary{components(spatial.boundary_outflow())};
    long double global_defect{};
    for (Index k = 0; k < balance.size(); ++k)
        global_defect = std::max(global_defect, std::abs(balance[k] + boundary[k] - (k == 2 ? source_sum : 0)));
    if (std::max({global_defect, max_closure, max_identity}) > tolerance)
        throw std::runtime_error("Axis pressure identity or integrated conservation failed.");
    std::cout << "closure," << n << ',' << field << ',' << mode.name << ',' << max_identity << ',' << max_closure << ','
              << global_defect << '\n';
}

void run_study(const EulerTubeCells topology, const StudyCase study)
{
    const auto field{study.field};
    auto input{fixture(study.n, topology, field, study.axis)};
    const auto built{build_mesh(std::move(input.mesh))};
    const auto &mesh{built.mesh};
    ConservativeField means{mesh.cell_count()};
    std::vector<CellReference> cells;
    cells.reserve(mesh.cell_count());
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto ref{integrate_axisymmetric_cell<6>(mesh, cell, [&](const long double x, const long double r) {
            const auto q{analytic(field, x, r)};
            const auto u{mms_conservative(q.primitive)};
            return std::array{u[0], u[1], u[2], u[3], q.primitive.p, q.dr.p};
        })};
        const auto avg{ref.volume_average()};
        means.set_state(cell, as_state({avg[0], avg[1], avg[2], avg[3]}));
        cells.push_back({ref.volume, 2 * pi * ref.meridional[4], -ref.revolved[5]});
    }
    std::vector<FaceReference> faces;
    faces.reserve(mesh.face_count());
    for (Index face = 0; face < mesh.face_count(); ++face)
        faces.push_back(face_reference(mesh, face, field));
    const std::span<const StudyMode> selected{study.stencils ? std::span<const StudyMode>{stencil_modes} : modes};
    for (const auto mode : selected)
        report(mesh, input.boundaries, means, cells, faces, mode, study);
}

} // namespace

int main(const int argc, char **argv)
{
    try
    {
        const std::span args{argv, static_cast<Index>(argc)};
        if (args.size() != 4 && args.size() != 5)
            throw std::invalid_argument(
                "Usage: cfd_axisymmetric_euler_axis quad|tri|tri-reversed|hybrid|hybrid-reversed "
                "N all|mms|stencils [axis|annulus]");
        const std::string_view name{args[1]}, selection{args[3]};
        const std::string_view domain{args.size() == 5 ? args[4] : "axis"};
        using Cells = EulerTubeCells;
        constexpr std::array mesh_types{std::pair{"quad", Cells::Quad}, std::pair{"tri", Cells::Triangle},
                                        std::pair{"tri-reversed", Cells::TriangleReversed},
                                        std::pair{"hybrid", Cells::AxialHybrid},
                                        std::pair{"hybrid-reversed", Cells::AxialHybridReversed}};
        const auto mesh_type{std::ranges::find_if(mesh_types, [name](const auto &item) { return item.first == name; })};
        const auto maximum{std::stoul(args[2])};
        if (mesh_type == mesh_types.end() || std::ranges::find(levels, maximum) == levels.end() ||
            (selection != "all" && selection != "mms" && selection != "stencils") ||
            (domain != "axis" && domain != "annulus") || (domain == "annulus" && selection == "all"))
            throw std::invalid_argument("Invalid axis verification topology, level or field selection.");
        std::cout << std::scientific << std::setprecision(17) << "topology," << name << '\n';
        if (selection == "stencils")
            std::cout << "domain," << domain << '\n';
        for (const auto n : levels)
            if (n <= maximum)
                for (const std::string_view field : {"rest", "axial", "pressure", "odd", "mixed", "even", "mms"})
                    if (selection == "all" || field == selection || (selection == "stencils" && field == "mms"))
                        run_study(mesh_type->second, {field, n, domain == "axis", selection == "stencils"});
        return 0;
    }
    catch (const std::exception &error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
