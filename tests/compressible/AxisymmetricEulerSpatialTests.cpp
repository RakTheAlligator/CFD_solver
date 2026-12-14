#include "../support/TestUtils.hpp"
#include "cfd/compressible/boundary/EulerCharacteristicBoundaryFlux.hpp"
#include "cfd/compressible/fluxes/EulerFlux.hpp"
#include "cfd/compressible/reconstruction/AxisymmetricEulerReconstruction.hpp"
#include "cfd/compressible/reconstruction/detail/AxisymmetricEulerQuadrature.hpp"
#include "cfd/compressible/solvers/AxisymmetricEulerSolver.hpp"
#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"
#include "cfd/mesh/Mesh.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "common/AxisymmetricCellQuadrature.hpp"
#include "compressible/support/EulerTube.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <ranges>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

namespace
{

using namespace cfd;
using namespace cfd::detail;
using namespace cfd::verification;
using cfd::test::require;
using cfd::test::require_near;
using cfd::test::require_throws;
using cfd::test::require_throws_with_message;
using BC = EulerBoundaryConditionType;
using Values = std::array<long double, 4>;
constexpr double gamma{1.4};
constexpr double tolerance{4e-13};
constexpr auto pi{std::numbers::pi_v<long double>};
constexpr std::array modes{EulerSpatialMode::Constant, EulerSpatialMode::Linear, EulerSpatialMode::LinearRegularAxis,
                           EulerSpatialMode::LinearSurfaceCenter, EulerSpatialMode::PolynomialParity};
constexpr std::array topologies{EulerTubeCells::Quad, EulerTubeCells::Triangle, EulerTubeCells::TriangleReversed,
                                EulerTubeCells::AxialHybrid};

Values values(const ConservativeState &u)
{
    return {u.density, u.momentum_x, u.momentum_r, u.total_energy_density};
}

Values values(const EulerIntegralQuantities &q)
{
    return {q.mass, q.momentum_x, q.momentum_r, q.energy};
}

ConservativeState state(const Values &u)
{
    return {static_cast<double>(u[0]), static_cast<double>(u[1]), static_cast<double>(u[2]), static_cast<double>(u[3])};
}

RawMeshData tube(const EulerTubeCells topology, const bool axis, const bool skewed = false)
{
    auto raw{make_euler_tube(4, 4, topology)};
    for (auto &point : raw.nodes)
    {
        const auto [x, r]{point};
        const double inner{axis ? 0.0 : .25};
        point = skewed ? Point2{x + .18 * r + .07 * x * r, inner + r * (1 + .12 * x)} : Point2{x, inner + r};
    }
    return raw;
}

EulerBoundaryConditions conditions(const bool axis, const EulerBoundaryCondition &left = BC::Transmissive,
                                   const EulerBoundaryCondition &right = BC::Transmissive)
{
    return {4, {axis ? BC::Axis : BC::SlipWall, BC::SlipWall, left, right}};
}

void check_balance(const AxisymmetricEulerSpatialOperator &op, const EulerSpatialAssemblyTrace &trace,
                   const std::span<const EulerIntegralQuantities> sources = {})
{
    const auto &mesh{op.mesh()};
    std::vector<Values> reconstructed(mesh.cell_count());
    Values sum_residual{}, sum_sources{};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        if (!sources.empty())
            reconstructed[cell] = values(sources[cell]);
        for (Index k = 0; k < sum_sources.size(); ++k)
            sum_sources[k] += reconstructed[cell][k];
        reconstructed[cell][2] += trace.cell_radial_sources()[cell];
    }
    for (Index f = 0; f < mesh.face_count(); ++f)
    {
        const auto [owner, neighbor]{mesh.face_adjacencies()[f]};
        const auto flux{values(trace.face_fluxes()[f])};
        for (Index k = 0; k < flux.size(); ++k)
        {
            reconstructed[owner][k] -= flux[k];
            if (neighbor != invalid_index)
                reconstructed[neighbor][k] += flux[k];
        }
        if (op.face_areas()[f] == 0)
            require(trace.face_fluxes()[f] == EulerIntegralQuantities{}, "Axis must have zero integrated flux");
    }
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto actual{values(op.residual().state(cell))};
        for (Index k = 0; k < actual.size(); ++k)
        {
            require_near(static_cast<double>(actual[k]), static_cast<double>(reconstructed[cell][k]), tolerance,
                         "Local balance from oriented face integrals");
            sum_residual[k] += actual[k];
        }
    }
    sum_sources[2] += op.radial_source();
    const auto boundary{values(op.boundary_outflow())};
    for (Index k = 0; k < boundary.size(); ++k)
        require_near(static_cast<double>(sum_residual[k] + boundary[k] - sum_sources[k]), 0, tolerance,
                     "Global conservative rate balance");
}

void test_quadrature()
{
    const auto built{build_mesh(tube(EulerTubeCells::AxialHybrid, true, true))};
    const auto &mesh{built.mesh};
    const AxisymmetricGeometry geometry{mesh};
    const AxisymmetricEulerQuadrature gauss{geometry, EulerFaceRule::GaussTwoPoint};
    const AxisymmetricEulerQuadrature center{geometry, EulerFaceRule::SurfaceCenter};
    const auto basis = [](long double x, long double r) { return std::array{1.0L, x, r, x * x, x * r, r * r}; };
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        std::array<long double, 6> moments{};
        for (const auto &[point, weight] : gauss.source_points(cell))
        {
            const auto v{basis(point.x, point.y)};
            for (Index k = 0; k < v.size(); ++k)
                moments[k] += weight * v[k];
        }
        const auto ref{integrate_axisymmetric_cell<6>(mesh, cell, basis)};
        for (Index k = 0; k < moments.size(); ++k)
            require_near(static_cast<double>(moments[k]), static_cast<double>(2 * pi * ref.meridional[k]), tolerance,
                         "Planar pressure-source quadrature moment");
    }
    for (Index f = 0; f < mesh.face_count(); ++f)
    {
        const auto ids{mesh.faces()[f].node_ids};
        const auto a{mesh.nodes()[ids[0]]}, b{mesh.nodes()[ids[1]]};
        const long double ra{a.y}, dr{b.y - ra}, length{mesh.face_lengths()[f]};
        if (ra == 0 && b.y == 0)
        {
            require(gauss.face_points(f).empty() && center.face_points(f).empty(), "No quadrature on the axis");
            continue;
        }
        for (const auto rule : {&gauss, &center})
        {
            const auto points{rule->face_points(f)};
            const auto count{rule == &gauss ? 2U : 1U};
            require(points.size() == count, "Face quadrature cardinality");
            for (Index k = 0; k <= count; ++k)
            {
                long double integral{};
                for (const auto &[p, weight] : points)
                {
                    const double s{std::abs(b.x - a.x) > std::abs(b.y - a.y) ? (p.x - a.x) / (b.x - a.x)
                                                                             : (p.y - a.y) / (b.y - a.y)};
                    integral += weight * std::pow(s, static_cast<double>(k));
                }
                const long double degree{static_cast<long double>(k)};
                require_near(static_cast<double>(integral),
                             static_cast<double>(2 * pi * length * (ra / (degree + 1) + dr / (degree + 2))), tolerance,
                             "Revolved face quadrature moment");
            }
        }
    }
}

void test_axial_pressure_balance()
{
    const CaloricallyPerfectGas gas{gamma, 1};
    for (const bool axis : {false, true})
    {
        auto raw{tube(EulerTubeCells::Quad, axis)};
        if (axis)
            for (Index first = 0; first < raw.cell_nodes.size(); first += 4)
            {
                const auto nodes{std::span{raw.cell_nodes}.subspan(first, 4)};
                std::ranges::rotate(nodes, std::ranges::next(nodes.begin()));
            }
        const auto built{build_mesh(std::move(raw))};
        const auto &mesh{built.mesh};
        ConservativeField field{mesh.cell_count()};
        for (Index cell = 0; cell < field.size(); ++cell)
        {
            const auto x{mesh.cell_centers()[cell].x};
            // These are exact means for each rectangular cell. Nonzero axial
            // momentum and varying density make pressure rational in x.
            field.set_state(cell, {1 + .8 * x, .15 + .9 * x, 0, 3 + .2 * x});
        }
        for (const auto flux : {EulerNumericalFlux::Rusanov, EulerNumericalFlux::Hllc, EulerNumericalFlux::Slau2})
            for (const auto mode : {EulerSpatialMode::Linear, EulerSpatialMode::PolynomialParity})
            {
                AxisymmetricEulerSpatialOperator op{
                    mesh,  gas, conditions(axis), mode, EulerStencilExtent::Automatic, {}, EulerPositivity::None,
                    {flux}};
                EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};
                op.assemble_traced(field, trace);
                for (Index cell = 0; cell < field.size(); ++cell)
                    require_near(op.residual().momentum_r()[cell] / op.geometry().cell_volumes()[cell], 0, tolerance,
                                 "Axially varying nonlinear pressure must have zero transverse rate");
                check_balance(op, trace);
            }
    }
}

void require_uniform(const AxisymmetricEulerSpatialOperator &op)
{
    for (Index cell = 0; cell < op.residual().size(); ++cell)
        for (const auto q : values(op.residual().state(cell)))
            require_near(static_cast<double>(q / op.geometry().cell_volumes()[cell]), 0, tolerance,
                         "Uniform states must balance in every cell");
}

void test_uniform_and_boundaries()
{
    const CaloricallyPerfectGas gas{gamma, 1};
    for (const auto topology : topologies)
    {
        for (const bool axis : {false, true})
        {
            const auto built{build_mesh(tube(topology, axis))};
            const auto &mesh{built.mesh};
            EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};
            for (const auto flux : {EulerNumericalFlux::Rusanov, EulerNumericalFlux::Hllc, EulerNumericalFlux::Slau2})
                for (const auto mode : modes)
                {
                    AxisymmetricEulerSpatialOperator op{
                        mesh,  gas, conditions(axis), mode, EulerStencilExtent::Automatic, {}, EulerPositivity::None,
                        {flux}};
                    for (const double u : {0.0, .4})
                    {
                        const ConservativeField field{mesh.cell_count(), gas.to_conservative({1, u, 0, 1})};
                        op.assemble_traced(field, trace);
                        require_uniform(op);
                        check_balance(op, trace);
                    }
                }
        }
    }

    const auto built{build_mesh(tube(EulerTubeCells::TriangleReversed, true))};
    const auto &mesh{built.mesh};
    EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};
    constexpr double u{.4}, t0{1 + u * u * (gamma - 1) / (2 * gamma)};
    const double p0{std::pow(t0, gamma / (gamma - 1))};
    const double inlet_mdot{static_cast<double>(pi * u)};
    const PrimitiveState subsonic{1, u, 0, 1}, supersonic{1, 2, 0, 1};
    const std::array entries{
        std::pair{EulerBoundaryCondition::farfield(subsonic), EulerBoundaryCondition::farfield(subsonic)},
        std::pair{EulerBoundaryCondition::total_conditions_inlet(p0, t0, {1, 0}),
                  EulerBoundaryCondition::pressure_outlet(1)},
        std::pair{EulerBoundaryCondition::mass_flow_inlet(inlet_mdot, t0, {1, 0}),
                  EulerBoundaryCondition::pressure_outlet(1)},
        std::pair{EulerBoundaryCondition::supersonic_inlet(supersonic), EulerBoundaryCondition{BC::SupersonicOutlet}}};
    for (const auto &[left, right] : entries)
    {
        const auto uref{left.type() == BC::SupersonicInlet ? supersonic : subsonic};
        const ConservativeField field{mesh.cell_count(), gas.to_conservative(uref)};
        for (const auto mode : {EulerSpatialMode::Linear, EulerSpatialMode::LinearSurfaceCenter})
        {
            AxisymmetricEulerSpatialOperator op{mesh, gas, conditions(true, left, right), mode};
            op.assemble_traced(field, trace);
            require_uniform(op);
            check_balance(op, trace);
            if (left.type() == BC::MassFlowInlet)
                require_near(op.summarize_residual().mass_flow_in, inlet_mdot, tolerance, "Group inlet mass flow");
        }
    }

    // At fixed temperature and velocity, pressure and density vary along this
    // inlet. Its integrated mass rate must still equal the group prescription.
    const auto inlet{EulerBoundaryCondition::mass_flow_inlet(inlet_mdot, t0, {1, 0})};
    ConservativeField field{mesh.cell_count()};
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        const auto p{1 + .05 * mesh.cell_centers()[cell].y};
        field.set_state(cell, gas.to_conservative({p, u, 0, p}));
    }
    AxisymmetricEulerSpatialOperator op{mesh, gas, conditions(true, inlet), EulerSpatialMode::LinearRegularAxis};
    op.assemble_traced(field, trace);
    check_balance(op, trace);
    require_near(op.summarize_residual().mass_flow_in, inlet_mdot, tolerance, "Nonuniform group inlet mass flow");

    // The total-condition inlet also responds to an interior invariant that
    // varies along a single face. Use independently projected affine energy.
    const auto total_inlet{EulerBoundaryCondition::total_conditions_inlet(p0, t0, {1, 0})};
    const auto p = [](long double r) { return 1 + .02L * r; };
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        const auto mean{integrate_axisymmetric_cell<1>(mesh, cell, [&](long double, long double r) {
                            return std::array{p(r)};
                        }).volume_average()};
        field.set_state(cell, gas.to_conservative({1, u, 0, static_cast<double>(mean[0])}));
    }
    AxisymmetricEulerSpatialOperator linear{mesh, gas, conditions(true, total_inlet), EulerSpatialMode::Linear};
    linear.assemble_traced(field, trace);
    check_balance(linear, trace);
    const AxisymmetricEulerQuadrature rule{linear.geometry(), EulerFaceRule::GaussTwoPoint};
    double difference_from_cell_mean{};
    for (Index f = 0; f < mesh.face_count(); ++f)
    {
        if (mesh.face_boundary_ids()[f] != 2)
            continue;
        long double expected{};
        for (const auto &[point, weight] : rule.face_points(f))
        {
            const auto inside{gas.to_conservative({1, u, 0, static_cast<double>(p(point.y))})};
            const auto flux{compute_euler_characteristic_boundary_flux(inside, {-1, 0}, total_inlet, gas)};
            expected += static_cast<long double>(weight) * flux.flux.mass;
        }
        const auto cell{mesh.face_adjacencies()[f].owner};
        const auto cell_flux{compute_euler_characteristic_boundary_flux(field.state(cell), {-1, 0}, total_inlet, gas)};
        const auto actual{trace.face_fluxes()[f].mass};
        difference_from_cell_mean =
            std::max(difference_from_cell_mean, std::abs(actual - linear.face_areas()[f] * cell_flux.flux.mass));
        require_near(actual, static_cast<double>(expected), tolerance, "Total inlet integrates reconstruction traces");
    }
    require(difference_from_cell_mean > 1e-6, "Total inlet regression must distinguish face traces from cell means");
}

void test_affine_source_and_default_path()
{
    const auto built{build_mesh(tube(EulerTubeCells::AxialHybrid, false, true))};
    const auto &mesh{built.mesh};
    const CaloricallyPerfectGas gas{gamma, 1};
    ConservativeField field{mesh.cell_count()};
    const auto pressure = [](long double x, long double r) { return 1 + .2L * x + .3L * r; };
    const auto analytical = [&](long double x, long double r) {
        return Values{1, 0, 0, pressure(x, r) / (static_cast<long double>(gamma) - 1)};
    };
    std::vector<EulerIntegralQuantities> sources(mesh.cell_count(), {.1, .2, -.3, .4});
    for (Index cell = 0; cell < field.size(); ++cell)
        field.set_state(cell, state(integrate_axisymmetric_cell<4>(mesh, cell, analytical).volume_average()));
    EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};
    AxisymmetricEulerSpatialOperator constant{mesh, gas, conditions(false)};
    constant.assemble_traced(field, trace, sources);
    check_balance(constant, trace, sources);
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        const auto coeff{constant.geometry().cell_radial_source_coefficients()[cell]};
        const auto pc{gas.evaluate(field.state(cell)).primitive.pressure};
        require(trace.cell_radial_sources()[cell] == static_cast<double>(static_cast<long double>(coeff) * pc),
                "Default path must retain the cell-constant geometric source");
    }
    for (Index f = 0; f < mesh.face_count(); ++f)
    {
        const auto adjacency{mesh.face_adjacencies()[f]};
        if (adjacency.is_boundary())
            continue;
        const auto normal{mesh.face_area_vectors()[f]};
        const auto length{mesh.face_lengths()[f]};
        const auto flux{compute_rusanov_flux(field.state(adjacency.owner), field.state(adjacency.neighbor),
                                             {normal.x / length, normal.y / length}, gas)
                            .flux};
        const long double area{constant.face_areas()[f]};
        require(trace.face_fluxes()[f] == EulerIntegralQuantities{static_cast<double>(area * flux.mass),
                                                                  static_cast<double>(area * flux.momentum_x),
                                                                  static_cast<double>(area * flux.momentum_r),
                                                                  static_cast<double>(area * flux.energy)},
                "Default path must use one Rusanov flux from the two cell means");
    }
    AxisymmetricEulerSpatialOperator explicit_constant{mesh, gas, conditions(false), EulerSpatialMode::Constant};
    explicit_constant.assemble(field, nullptr, sources);
    for (Index cell = 0; cell < field.size(); ++cell)
        require(values(constant.residual().state(cell)) == values(explicit_constant.residual().state(cell)),
                "Default, explicit and traced constant paths must agree exactly");

    for (const auto mode : {EulerSpatialMode::Linear, EulerSpatialMode::LinearSurfaceCenter})
    {
        AxisymmetricEulerSpatialOperator op{mesh, gas, conditions(false), mode};
        op.assemble_traced(field, trace);
        check_balance(op, trace);
        for (Index cell = 0; cell < field.size(); ++cell)
        {
            const auto integral{integrate_axisymmetric_cell<1>(
                mesh, cell, [&](long double x, long double r) { return std::array{pressure(x, r)}; })};
            require_near(trace.cell_radial_sources()[cell], static_cast<double>(2 * pi * integral.meridional[0]),
                         tolerance, "Pressure from affine conservative states, integrated with planar measure");
            const auto rate{op.residual().state(cell)};
            const auto volume{op.geometry().cell_volumes()[cell]};
            require_near(rate.density / volume, 0, tolerance, "Affine pressure mass rate");
            require_near(rate.momentum_x / volume, -.2, tolerance, "Affine pressure axial rate");
            require_near(rate.momentum_r / volume, -.3, tolerance, "Affine pressure radial rate");
            require_near(rate.total_energy_density / volume, 0, tolerance, "Affine pressure energy rate");
        }
    }
}

void test_axis_regularity_and_rejection()
{
    const auto affine = [](long double x, long double r) { return Values{1 + x, .2L * x, .4L * r, 3 + .3L * x}; };
    for (const auto topology : topologies)
    {
        const auto built{build_mesh(tube(topology, true))};
        const auto &mesh{built.mesh};
        const AxisymmetricGeometry geometry{mesh};
        const AxisymmetricEulerReconstruction fit{geometry, EulerAxisReconstruction::Regular};
        ConservativeField field{mesh.cell_count()};
        std::vector<ConservativeGradient> gradients(field.size());
        for (Index cell = 0; cell < field.size(); ++cell)
            field.set_state(cell, state(integrate_axisymmetric_cell<4>(mesh, cell, affine).volume_average()));
        fit.compute_gradients(field, gradients);
        for (Index cell = 0; cell < field.size(); ++cell)
        {
            const auto c{fit.geometry().volume_centers()[cell]};
            if (c.y >= .25)
                continue;
            const auto trace{fit.evaluate(cell, field.state(cell), gradients[cell], {c.x, 0})};
            const auto expected{affine(c.x, 0)};
            const auto projected{integrate_axisymmetric_cell<4>(mesh, cell, [&](long double x, long double r) {
                                     return values(fit.evaluate(cell, field.state(cell), gradients[cell],
                                                                {static_cast<double>(x), static_cast<double>(r)}));
                                 }).volume_average()};
            require_near(trace.momentum_r, 0, tolerance, "Odd reconstructed axis trace");
            require(gradients[cell].dr.density == 0 && gradients[cell].dr.momentum_x == 0 &&
                        gradients[cell].dr.total_energy_density == 0,
                    "Even variables must have zero radial derivative in the first row");
            require_near(gradients[cell].dr.momentum_r, .4, tolerance, "Odd affine radial gradient");
            require_near(gradients[cell].dx.density, 1, tolerance, "Regular fit preserves the axial density slope");
            require_near(gradients[cell].dx.momentum_x, .2, tolerance,
                         "Regular fit preserves the axial momentum slope");
            require_near(gradients[cell].dx.total_energy_density, .3, tolerance,
                         "Regular fit preserves the axial energy slope");
            for (Index k = 0; k < expected.size(); ++k)
            {
                require_near(static_cast<double>(values(trace)[k]), static_cast<double>(expected[k]), tolerance,
                             "Axis-compatible affine axis value");
                require_near(static_cast<double>(projected[k]), static_cast<double>(values(field.state(cell))[k]),
                             tolerance, "Regular reconstruction must preserve the volume mean");
            }
        }
    }

    const auto built{build_mesh(tube(EulerTubeCells::Quad, true))};
    const auto &mesh{built.mesh};
    AxisymmetricEulerSpatialOperator op{mesh, {gamma, 1}, conditions(true), EulerSpatialMode::Linear};
    ConservativeField invalid{mesh.cell_count(), {1, 0, 0, 1}};
    for (Index cell = 0; cell < invalid.size(); ++cell)
        if (mesh.cell_centers()[cell].x < .25)
            invalid.total_energy_density()[cell] = .05;
    require_throws_with_message<std::runtime_error>([&] { op.assemble(invalid); }, "pressure-source quadrature in cell",
                                                    "Reconstructed source with negative pressure");
    for (Index cell = 0; cell < invalid.size(); ++cell)
        if (mesh.cell_centers()[cell].x < .25)
            invalid.set_state(cell, {.28, 0, 0, 1});
    require_throws_with_message<std::runtime_error>(
        [&] { op.assemble(invalid); }, "reconstructed flux on face",
        "Negative reconstructed face density with admissible source points");
    invalid.density().back() = std::numeric_limits<double>::quiet_NaN();
    require_throws_with_message<std::invalid_argument>(
        [&] { op.assemble(invalid); }, "Nonfinite conservative reconstruction mean", "Nonfinite conservative input");
    EulerSpatialAssemblyTrace wrong{1, mesh.cell_count()};
    require_throws<std::invalid_argument>([&] { op.assemble_traced(invalid, wrong); }, "Incompatible trace size");
    EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};
    require_throws_with_message<std::invalid_argument>(
        [&] { op.assemble_traced(invalid, trace, trace.face_fluxes().first(mesh.cell_count())); }, "overlap",
        "Trace must not overwrite integrated sources");
}

Values axis_point_errors(const Index n, const EulerTubeCells topology, const EulerAxisReconstruction axis)
{
    const auto exact = [](const long double x, const long double r) {
        return Values{1 + .2L * x + .3L * r * r, .3L + .1L * x * x + .2L * r * r, r * (.4L + .05L * x + .03L * r * r),
                      3 + .14L * x + .11L * r * r};
    };
    const auto built{build_mesh(make_euler_tube(n, n, topology))};
    const auto &mesh{built.mesh};
    const AxisymmetricGeometry geometry{mesh};
    const AxisymmetricEulerReconstruction fit{geometry, axis};
    const AxisymmetricEulerQuadrature rule{geometry, EulerFaceRule::GaussTwoPoint};
    ConservativeField field{mesh.cell_count()};
    std::vector<ConservativeGradient> gradients(field.size());
    for (Index cell = 0; cell < field.size(); ++cell)
        field.set_state(cell, state(integrate_axisymmetric_cell<4>(mesh, cell, exact).volume_average()));
    fit.compute_gradients(field, gradients);
    Values errors{};
    const auto offsets{mesh.cell_node_offsets()};
    const auto h{1.0 / static_cast<double>(n)};
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        if (mesh.cell_centers()[cell].y >= h)
            continue;
        const auto faces{mesh.cell_faces().subspan(offsets[cell], offsets[cell + 1] - offsets[cell])};
        for (const auto face : faces)
        {
            for (const auto &sample : rule.face_points(face))
            {
                const auto point{sample.point};
                const auto reference{exact(point.x, point.y)};
                const auto fitted{values(fit.evaluate(cell, field.state(cell), gradients[cell], point))};
                for (Index k = 0; k < errors.size(); ++k)
                    errors[k] = std::max(errors[k], std::abs(fitted[k] - reference[k]));
            }
        }
    }
    return errors;
}

void test_regular_point_convergence()
{
    for (const auto topology : topologies)
    {
        for (const auto axis : {EulerAxisReconstruction::Unconstrained, EulerAxisReconstruction::Regular})
        {
            constexpr Index medium{16}, fine{32};
            const auto before{axis_point_errors(medium, topology, axis)};
            const auto after{axis_point_errors(fine, topology, axis)};
            std::cout << "axis_point_order," << static_cast<int>(topology) << ',' << static_cast<int>(axis);
            for (Index k = 0; k < before.size(); ++k)
            {
                require(after[k] > 0 && before[k] / after[k] > 3,
                        "Regular first-row face values must improve on refinement");
                std::cout << ',' << std::log2(before[k] / after[k]);
            }
            std::cout << '\n';
        }
    }
}

void test_polynomial_parity(const EulerStencilExtent extent)
{
    const CaloricallyPerfectGas gas{gamma, 1};
    const auto exact = [](const long double x, const long double r) {
        return Values{1 + .2L * x + .3L * r * r, .3L - .1L * x + .2L * r * r, r * (.4L + .17L * x + .09L * r * r),
                      3 + .14L * x + .11L * r * r};
    };
    for (const auto topology : topologies)
    {
        const auto built{build_mesh(tube(topology, true, true))};
        const auto &mesh{built.mesh};
        AxisymmetricEulerSpatialOperator op{mesh, gas, conditions(true), EulerSpatialMode::PolynomialParity, extent};
        std::vector<EulerReconstructionMetrics> metrics(mesh.cell_count());
        const AxisymmetricEulerReconstruction fit{op.geometry(), EulerAxisReconstruction::PolynomialParity, extent,
                                                  metrics};
        if (extent == EulerStencilExtent::TwoRings)
            require(std::ranges::any_of(metrics, [](const auto &m) { return m.odd.neighbors > m.odd.first_neighbors; }),
                    "Second ring must add neighbors for the odd basis");
        ConservativeField means{mesh.cell_count()};
        std::vector<ConservativeGradient> coefficients(mesh.cell_count());
        for (Index cell = 0; cell < means.size(); ++cell)
            means.set_state(cell, state(integrate_axisymmetric_cell<4>(mesh, cell, exact).volume_average()));
        fit.compute_gradients(means, coefficients);
        for (Index cell = 0; cell < means.size(); ++cell)
        {
            const auto polynomial = [&](const long double x, const long double r) {
                return values(fit.evaluate(cell, means.state(cell), coefficients[cell],
                                           {static_cast<double>(x), static_cast<double>(r)}));
            };
            const Point2 p{fit.geometry().volume_centers()[cell]};
            const auto retained{integrate_axisymmetric_cell<4>(mesh, cell, polynomial).volume_average()};
            const auto actual{polynomial(p.x, p.y)}, expected{exact(p.x, p.y)}, mean{values(means.state(cell))};
            const auto gradient{fit.point_gradient(cell, means.state(cell), coefficients[cell], p)};
            const auto dx{values(gradient.dx)}, dr{values(gradient.dr)};
            const long double r{p.y};
            const Values dx_exact{.2L, -.1L, .17L * r, .14L};
            const Values dr_exact{.6L * r, .4L * r, .4L + .17L * p.x + .27L * r * r, .22L * r};
            for (Index k = 0; k < retained.size(); ++k)
            {
                require_near(static_cast<double>(retained[k]), static_cast<double>(mean[k]), tolerance,
                             "Parity polynomial must preserve the conservative mean");
                require_near(static_cast<double>(actual[k]), static_cast<double>(expected[k]), tolerance,
                             "Parity polynomial basis reproduction");
                require_near(static_cast<double>(dx[k]), static_cast<double>(dx_exact[k]), tolerance,
                             "Parity x gradient");
                require_near(static_cast<double>(dr[k]), static_cast<double>(dr_exact[k]), tolerance,
                             "Parity r gradient");
            }
            const auto axis{fit.evaluate(cell, means.state(cell), coefficients[cell], {p.x, 0})};
            const auto at_axis{fit.point_gradient(cell, means.state(cell), coefficients[cell], {p.x, 0})};
            require(axis.momentum_r == 0 && at_axis.dr.density == 0 && at_axis.dr.momentum_x == 0 &&
                        at_axis.dr.total_energy_density == 0,
                    "Polynomial must enforce parity exactly at the axis");
        }

        for (Index cell = 0; cell < means.size(); ++cell)
        {
            const auto pressure{integrate_axisymmetric_cell<1>(
                mesh, cell, [](long double, long double r) { return std::array{1 + .22L * r * r}; })};
            means.set_state(cell, gas.to_conservative({1, 0, 0, static_cast<double>(pressure.volume_average()[0])}));
        }
        EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};
        op.assemble_traced(means, trace);
        check_balance(op, trace);
        for (Index cell = 0; cell < means.size(); ++cell)
        {
            const auto expected{-0.44 * fit.geometry().volume_centers()[cell].y};
            require_near(op.residual().state(cell).momentum_r / op.geometry().cell_volumes()[cell], expected, tolerance,
                         "Shared pressure flux and planar source must recover quadratic-pressure acceleration");
        }
    }
    const auto strip{build_mesh(make_euler_tube(4, 1))};
    const AxisymmetricGeometry geometry{strip.mesh};
    require_throws_with_message<std::runtime_error>(
        [&] { (void)AxisymmetricEulerReconstruction{geometry, EulerAxisReconstruction::PolynomialParity}; },
        "Insufficient independent", "Parity stencils must reject rank deficiency");
}

void test_axis_corner_perturbation(const EulerNumericalFlux flux)
{
    const CaloricallyPerfectGas gas{gamma, 1};
    constexpr Index n{8}, steps{96};
    constexpr double h{1.0 / n}, dt{h / 32}, amplitude{1e-7};
    const auto background{gas.to_conservative({1, .35, 0, 1})};
    const auto farfield{EulerBoundaryCondition::farfield({1, .35, 0, 1})};
    for (const auto topology : {EulerTubeCells::Triangle, EulerTubeCells::TriangleReversed})
    {
        const auto built{build_mesh(make_euler_tube(n, n, topology))};
        const auto &mesh{built.mesh};
        const AxisymmetricGeometry geometry{mesh};
        const AxisymmetricReconstructionGeometry moments{geometry};
        ConservativeField initial{mesh.cell_count(), background};
        const bool reversed{topology == EulerTubeCells::TriangleReversed};
        for (Index cell = 0; cell < initial.size(); ++cell)
        {
            const auto [x, r]{mesh.cell_centers()[cell]};
            if (r < h && (reversed ? x > 1 - h : x < h))
                initial.momentum_r()[cell] = amplitude * moments.volume_centers()[cell].y / h;
        }
        AxisymmetricEulerSolver solver{mesh,
                                       initial,
                                       gas,
                                       conditions(true, farfield, farfield),
                                       {.cfl = .4,
                                        .maximum_step_attempts = 1,
                                        .maximum_steps = steps,
                                        .time_integrator = EulerTimeIntegrator::SspRk2,
                                        .spatial_mode = EulerSpatialDiscretization::PolynomialParity,
                                        .flux = {flux}}};
        for (Index step = 1; step <= steps; ++step)
        {
            const auto &result{solver.step(step * dt)};
            require(result.time_step == dt && result.rejected_steps == 0, "Corner probe must use the fixed time step");
        }
        const auto absolute = [](const double q) { return std::abs(q); };
        const auto radial_max{std::ranges::max(solver.state().momentum_r() | std::views::transform(absolute))};
        require(radial_max < amplitude, "A small regular perturbation must disperse on the corrected axis stencils");
    }
}

void test_hllc_fallback_on_shared_faces()
{
    const CaloricallyPerfectGas gas{gamma, 1};
    constexpr Index nx{4}, nr{2};
    const auto built{build_mesh(make_euler_tube(nx, nr))};
    const auto &mesh{built.mesh};
    const auto left{gas.to_conservative({1, -2.5, 0, .4})};
    const auto right{gas.to_conservative({1, 2.5, 0, .4})};
    ConservativeField field{mesh.cell_count()};
    for (Index cell = 0; cell < field.size(); ++cell)
        field.set_state(cell, mesh.cell_centers()[cell].x < .5 ? left : right);
    auto options{AxisymmetricEulerOptions{.time_integrator = EulerTimeIntegrator::SspRk2,
                                          .flux = {EulerNumericalFlux::Hllc, EulerHllcFallback::Reject}}};
    AxisymmetricEulerSolver strict{mesh, field, gas, conditions(true), options};
    require_throws_with_message<EulerHllcModelError>([&] { (void)strict.step(.001); }, "model star pressure",
                                                     "An unusable current-state model must fail before retry.");
    require(strict.diagnostics().time == 0 && strict.diagnostics().rejected_steps == 0,
            "Failure on the accepted state must preserve the state and skip retries.");
    options.flux.fallback = EulerHllcFallback::Rusanov;
    options.collect_hllc_fallback_points = true;
    AxisymmetricEulerSolver rescued{mesh, field, gas, conditions(true), options};
    const auto &result{rescued.step(.001)};
    const auto first{rescued.hllc_fallback_points(0)}, second{rescued.hllc_fallback_points(1)};
    require(first.size() == nr, "There must be one fallback per diaphragm face in the constant first stage.");
    require(result.hllc_fallback.count[1] == first.size() + second.size(),
            "Accepted counters must agree with the advancing-stage locations.");
    for (const auto &point : first)
    {
        require(point.reason == EulerHllcFailure::StarPressure && point.point == 0,
                "Unexpected constant-mode fallback point.");
        require(!mesh.face_adjacencies()[point.face].is_boundary(), "Fallback must use a shared interior face.");
    }
    for (const auto residual : values(result.balance_error))
        require_near(static_cast<double>(residual), 0, tolerance, "Fallback must preserve the shared flux balance.");
}

void test_hllc_rejects_an_unusable_rk_stage()
{
    const CaloricallyPerfectGas gas{gamma, 1};
    const auto built{build_mesh(make_euler_tube(4, 2))};
    const auto &mesh{built.mesh};
    const AxisymmetricGeometry geometry{mesh};
    const auto rest{gas.to_conservative({1, 0, 0, .4})};
    const ConservativeField field{mesh.cell_count(), rest};
    constexpr double dt{.001}, speed{2.5};
    std::vector<EulerIntegralQuantities> sources(field.size());
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        const double scale{geometry.cell_volumes()[cell] / dt};
        const double direction{mesh.cell_centers()[cell].x < .5 ? -1. : 1.};
        sources[cell] = {0, direction * speed * scale, 0, .5 * speed * speed * scale};
    }
    // At dt, the first update creates the admissible opposing streams of
    // the double rarefaction. Their HLLC model fails in the second assembly.
    AxisymmetricEulerOptions options{
        .maximum_step_attempts = 1, .time_integrator = EulerTimeIntegrator::SspRk2, .flux = {EulerNumericalFlux::Hllc}};
    AxisymmetricEulerSolver strict{mesh, field, gas, conditions(true), options, sources};
    auto expected{strict.diagnostics()};
    expected.rejected_steps = 1;
    require_throws_with_message<std::runtime_error>([&] { (void)strict.step(dt); }, "SSP-RK2 second-stage assembly",
                                                    "HLLC model failure must reject the entire RK trial.");
    require(strict.diagnostics() == expected, "A rejected HLLC trial changed accepted diagnostics.");
    for (Index cell = 0; cell < field.size(); ++cell)
        require(values(strict.state().state(cell)) == values(rest), "A rejected HLLC trial modified the state.");
    options.maximum_step_attempts = 8;
    AxisymmetricEulerSolver retry{mesh, field, gas, conditions(true), options, sources};
    const auto &result{retry.step(dt)};
    require(result.time > 0 && result.time < dt && result.rejected_steps > 0 && result.accepted_steps == 1,
            "The same trial must recover with a reduced global step.");
    for (const auto residual : values(result.balance_error))
        require_near(static_cast<double>(residual), 0, tolerance, "The accepted retry must close its source budget.");
}

void test_rejects_unrepresentable_rk_flux(const EulerFluxOptions flux, const std::string_view model)
{
    const CaloricallyPerfectGas gas{gamma, 1};
    const auto built{build_mesh(make_euler_tube(8, 4))};
    const auto &mesh{built.mesh};
    const AxisymmetricGeometry geometry{mesh};
    const auto rest{gas.to_conservative({1e306, 0, 0, 1e304})};
    const ConservativeField field{mesh.cell_count(), rest};
    constexpr double dt{.12}, speed{12};
    std::vector<EulerIntegralQuantities> sources(field.size());
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        const auto [x, r]{mesh.cell_centers()[cell]};
        if (x > .25 && x < .5 && r < .25)
        {
            const double scale{geometry.cell_volumes()[cell] / dt};
            sources[cell] = {0, scale * rest.density * speed, 0, scale * rest.density * (.5 * speed * speed)};
        }
    }
    AxisymmetricEulerOptions options{
        .cfl = 1, .maximum_step_attempts = 1, .time_integrator = EulerTimeIntegrator::SspRk2, .flux = flux};
    AxisymmetricEulerSolver strict{mesh, field, gas, conditions(true), options, sources};
    auto expected{strict.diagnostics()};
    expected.rejected_steps = 1;
    require_throws_with_message<std::runtime_error>([&] { (void)strict.step(dt); }, model,
                                                    "An unrepresentable trial flux must reject the entire RK step.");
    require(strict.diagnostics() == expected, "A rejected trial changed accepted diagnostics.");
    for (Index cell = 0; cell < field.size(); ++cell)
        require(values(strict.state().state(cell)) == values(rest), "A rejected trial modified the state.");
    options.maximum_step_attempts = 20;
    AxisymmetricEulerSolver retry{mesh, field, gas, conditions(true), options, sources};
    const auto &result{retry.step(dt)};
    require(result.time > 0 && result.time < dt && result.rejected_steps > 0 && result.accepted_steps == 1,
            "The same trial must recover with a reduced global step.");
}

void test_ausm_plus_up_contexts()
{
    const CaloricallyPerfectGas gas{gamma, 1};
    const auto built{build_mesh(make_euler_tube(4, 4))};
    const auto &mesh{built.mesh};
    const auto rest{gas.to_conservative({1, 0, 0, 1})};
    ConservativeField field{mesh.cell_count(), rest};
    for (Index cell = 0; cell < field.size(); ++cell)
        if (mesh.cell_centers()[cell].x > .5)
            field.set_state(cell, gas.to_conservative({1, 0, 0, 1.1}));
    const auto flux = [](const double ref) {
        return EulerFluxOptions{EulerNumericalFlux::AusmPlusUp, EulerHllcFallback::Reject, EulerAusmPlusUpOptions{ref}};
    };
    const auto options{flux(.1)};
    AxisymmetricEulerSpatialOperator a{mesh,
                                       gas,
                                       conditions(true),
                                       EulerSpatialMode::Constant,
                                       EulerStencilExtent::Automatic,
                                       {},
                                       EulerPositivity::None,
                                       options};
    AxisymmetricEulerSpatialOperator b{mesh,
                                       gas,
                                       conditions(true),
                                       EulerSpatialMode::Constant,
                                       EulerStencilExtent::Automatic,
                                       {},
                                       EulerPositivity::None,
                                       flux(.5)};
    EulerSpatialAssemblyTrace trace_a{mesh.face_count(), mesh.cell_count()},
        trace_b{mesh.face_count(), mesh.cell_count()};
    a.assemble_traced(field, trace_a);
    const auto first_face_fluxes{std::vector(trace_a.face_fluxes().begin(), trace_a.face_fluxes().end())};
    const auto first_residual{ConservativeField{a.residual()}};
    check_balance(a, trace_a);
    b.assemble_traced(field, trace_b);
    check_balance(b, trace_b);
    require(!std::ranges::equal(first_face_fluxes, trace_b.face_fluxes()), "Reference Mach must affect the solution.");
    a.assemble_traced(field, trace_a);
    require(std::ranges::equal(first_face_fluxes, trace_a.face_fluxes()), "Operators must own independent contexts.");
    for (Index cell = 0; cell < field.size(); ++cell)
        require(values(a.residual().state(cell)) == values(first_residual.state(cell)),
                "Residuals must be repeatable.");

    AxisymmetricEulerSolver solver{mesh, field, gas, conditions(true), {.flux = options}};
    const auto checkpoint{solver.restart_state()};
    require(checkpoint.flux == options, "AUSM+-up snapshot retains the complete bound flux identity.");
    AxisymmetricEulerSolver resumed{mesh, checkpoint, gas, conditions(true), {.flux = options}};
    const auto &done{solver.step(.001)};
    require(done.accepted_steps == 1, "The same parameterized flux must support Forward Euler.");
    require(done == resumed.step(.001), "Resuming with the same AUSM+-up context reproduces the step.");
}

} // namespace

int main()
{
    using cfd::test::run_test;
    const int quadrature{run_test("Independent flux and source quadrature moments", test_quadrature)};
    const int axial_balance{run_test("Radial balance with nonpolynomial axial pressure", test_axial_pressure_balance)};
    const int uniform{run_test("Uniform residual, balances and Euler boundaries", test_uniform_and_boundaries)};
    const int affine{
        run_test("Affine pressure source and unchanged default path", test_affine_source_and_default_path)};
    const int axis{run_test("Conservative axis parity and inadmissibility", test_axis_regularity_and_rejection)};
    const int convergence{run_test("Regular nonaffine face values near the axis", test_regular_point_convergence)};
    const int parity{run_test("Conservative polynomial parity and coupled quadratic pressure",
                              [] { test_polynomial_parity(EulerStencilExtent::Automatic); })};
    const int wide{run_test("Conservative polynomial parity with two rings",
                            [] { test_polynomial_parity(EulerStencilExtent::TwoRings); })};
    const int corner{run_test("Rusanov and HLLC with a local regular corner perturbation", [] {
        for (const auto flux : {EulerNumericalFlux::Rusanov, EulerNumericalFlux::Hllc})
            test_axis_corner_perturbation(flux);
    })};
    const int fallback{run_test("HLLC accepted-stage fallback on shared faces", test_hllc_fallback_on_shared_faces)};
    const int rejected{run_test("HLLC rejects and retries an SSP-RK2 trial", test_hllc_rejects_an_unusable_rk_stage)};
    const int slau2_rejected{run_test("SLAU2 rejects and retries an SSP-RK2 trial", [] {
        test_rejects_unrepresentable_rk_flux({EulerNumericalFlux::Slau2}, "SLAU2:");
    })};
    const int ausm_rejected{run_test("AUSM+-up rejects and retries an SSP-RK2 trial", [] {
        test_rejects_unrepresentable_rk_flux(
            {EulerNumericalFlux::AusmPlusUp, EulerHllcFallback::Reject, EulerAusmPlusUpOptions{1}}, "AUSM+-up:");
    })};
    const int ausm_contexts{
        run_test("AUSM+-up bound contexts, face balance and transient contract", test_ausm_plus_up_contexts)};
    return cfd::test::finish_tests(quadrature + axial_balance + uniform + affine + axis + convergence + parity + wide +
                                       corner + fallback + rejected + slau2_rejected + ausm_rejected + ausm_contexts,
                                   "Axisymmetric Euler spatial operator");
}
