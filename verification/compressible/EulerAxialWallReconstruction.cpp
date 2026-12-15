#include "cfd/mesh/MeshBuilder.hpp"
#include "support/EulerAxialWallFit.hpp"

#include <chrono>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <utility>

namespace
{
using namespace cfd;
using namespace cfd::detail;
using namespace cfd::verification;
using namespace cfd::verification::all_mach;

using Clock = std::chrono::steady_clock;

double elapsed(const Clock::time_point start)
{
    return std::chrono::duration<double>(Clock::now() - start).count();
}

const CaloricallyPerfectGas gas{all_mach::gamma, 1};

void assert_close(const Values &actual, const Values &expected, const char *context)
{
    for (Index k = 0; k < actual.size(); ++k)
        if (std::abs(actual.at(k) - expected.at(k)) > 2e-13L * std::max(1.L, std::abs(expected.at(k))))
            throw std::runtime_error(context);
}

struct WallError
{
    long double area{}, u2{}, p2{}, maximum{};
};

WallError wall_trace(const AxisymmetricEulerSpatialOperator &op, const ConservativeField &means,
                     const AxisymmetricEulerQuadrature &quadrature, const Profile &ref)
{
    WallError error;
    const auto slopes{op.reconstructed_gradients()};
    for (Index face = 0; face < op.mesh().face_count(); ++face)
    {
        if (!axial_wall(op, face))
            continue;
        const auto cell{op.mesh().face_adjacencies()[face].owner};
        for (const auto [point, weight] : quadrature.face_points(face))
        {
            const auto state{op.reconstruction()->evaluate(cell, means.state(cell), slopes[cell], point)};
            const auto &v{op.gas().evaluate(state).primitive};
            const auto exact{ref.evaluate(point.x, point.y)};
            const auto p{v.pressure - exact.p};
            error.area += weight;
            error.u2 += weight * v.velocity_x * v.velocity_x;
            error.p2 += weight * p * p;
            error.maximum = std::max(error.maximum, std::abs(static_cast<long double>(v.velocity_x)));
        }
    }
    return error;
}

void frozen_case(const Mesh &mesh, const Index n, const double mach, const std::string_view mesh_name,
                 const Profile &profile, const Reference &ref, const EulerFluxOptions &flux, const AxialFit choice,
                 const bool limit = false, const bool contract = false)
{
    const auto start{Clock::now()};
    const EulerReconstructionLimiterOptions limiter{.method = limit ? ReconstructionLimiter::NishikawaR3
                                                                    : ReconstructionLimiter::None};
    AxisymmetricEulerSpatialOperator op{mesh,
                                        gas,
                                        boundaries(Fixture::Closed, profile, gas),
                                        EulerSpatialMode::PolynomialParity,
                                        EulerStencilExtent::Automatic,
                                        limiter,
                                        contract ? EulerPositivity::ConservativeContraction : EulerPositivity::None,
                                        flux};
    auto phase{Clock::now()};
    const PreparedAxialWallFit fit{op, choice};
    const auto extra_setup{elapsed(phase)};
    const auto setup{elapsed(start)};
    double adjustment_time{};
    const EulerGradientAdjustment adjustment{[&](const ConservativeField &field, std::span<ConservativeGradient> g) {
        const auto begin{Clock::now()};
        fit.apply(field, g);
        adjustment_time += elapsed(begin);
    }};
    const AxisymmetricEulerQuadrature rule{op.geometry(), EulerFaceRule::GaussTwoPoint};
    EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};

    phase = Clock::now();
    if (choice == AxialFit::Historical)
        op.assemble_traced(ref.means, trace, ref.sources);
    else
        op.assemble_traced(ref.means, trace, ref.sources, adjustment);
    const auto assembly_seconds{elapsed(phase)};
    const auto wall{wall_trace(op, ref.means, rule, profile)};
    const auto volumes{op.geometry().cell_volumes()};
    const auto volume{std::accumulate(volumes.begin(), volumes.end(), 0.L)};
    CellRates interior(mesh.cell_count()), boundary(mesh.cell_count());
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto adjacent{mesh.face_adjacencies()[face]};
        const auto discrete{values(trace.face_fluxes()[face])};
        if (adjacent.is_boundary() && (discrete[0] != 0 || discrete[3] != 0))
            throw std::runtime_error("Closed frozen case transferred mass or energy through its boundary.");
        accumulate_face(adjacent.is_boundary() ? boundary : interior, adjacent, subtract(discrete, ref.faces.at(face)));
    }

    Values rate2{}, balance{};
    long double interior2{}, boundary2{};
    const std::array scales{static_cast<long double>(mach), static_cast<long double>(mach * mach),
                            static_cast<long double>(mach * mach), h0 * mach};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto r{values(op.residual().state(cell))};
        for (Index k = 0; k < r.size(); ++k)
        {
            const auto error{r.at(k) / scales.at(k)};
            rate2.at(k) += error * error / volumes[cell];
            balance.at(k) += r.at(k);
        }
        interior2 += interior.at(cell)[1] * interior.at(cell)[1] / volumes[cell];
        boundary2 += boundary.at(cell)[1] * boundary.at(cell)[1] / volumes[cell];
    }
    Values physical{};
    for (const auto &source : ref.sources)
        add_weighted(physical, values(source), 1);
    add_weighted(physical, values(op.boundary_outflow()), -1);
    physical[2] += op.radial_source();
    assert_close(balance, physical, "The complete frozen residual does not close its integrated ledger.");

    std::cout << "frozen," << mesh_name << ',' << n << ',' << mach << ',' << static_cast<int>(flux.method) << ','
              << fit_name(choice) << ',' << limit << ',' << contract;
    for (const auto n2 : rate2)
        std::cout << ',' << std::sqrt(n2 / volume);
    std::cout << ',' << std::sqrt(interior2 / volume) / scales[1] << ',' << std::sqrt(boundary2 / volume) / scales[1]
              << ',' << std::sqrt(wall.u2 / wall.area) << ',' << wall.maximum << ','
              << std::sqrt(wall.p2 / wall.area) / scales[1] << ',' << op.assembly().positivity().corrected_cells << ','
              << fit.cells() << ',' << fit.bytes() << ',' << fit.minimum_rcond() << ',' << setup << ',' << extra_setup
              << ',' << assembly_seconds << ',' << adjustment_time << '\n';
}

void frozen(const bool interactions)
{
    constexpr auto modes{axial_fits};
    if (interactions)
    {
        constexpr Index n{8};
        constexpr double mach{.001};
        for (const auto shape : {EulerTubeCells::Triangle, EulerTubeCells::AxialHybrid})
        {
            const auto built{build_mesh(make_euler_tube(n, n, shape))};
            const Profile profile{false, mach};
            const Reference ref{built.mesh, profile, gas};
            for (const auto choice : modes)
                for (const bool limit : {false, true})
                    frozen_case(built.mesh, n, mach, shape == EulerTubeCells::Triangle ? "tri" : "hybrid", profile, ref,
                                {EulerNumericalFlux::Slau2}, choice, limit, true);
        }
        return;
    }
    for (const Index n : {8, 16, 32})
    {
        const auto built{build_mesh(make_euler_tube(n, n))};
        for (const double mach : {.1, .01, .001})
        {
            const Profile profile{false, mach};
            const Reference ref{built.mesh, profile, gas};
            for (const auto choice : modes)
                for (const auto flux :
                     {EulerFluxOptions{EulerNumericalFlux::Rusanov}, EulerFluxOptions{EulerNumericalFlux::Slau2},
                      EulerFluxOptions{EulerNumericalFlux::AusmPlusUp, EulerHllcFallback::Reject,
                                       EulerAusmPlusUpOptions{mach}}})
                    frozen_case(built.mesh, n, mach, "quad", profile, ref, flux, choice);
        }
    }
}

Values polynomial(const long double x, const long double r, const bool uniform, const double wall_x)
{
    if (uniform)
        return {1, 0, 0, 2.5L};
    const long double r2{r * r};
    return {1 + .01L * x + .02L * r2, .05L * (x - wall_x), .03L * r * (1 + .02L * x + .03L * r2),
            2.5L + .03L * x + .04L * r2};
}

void check_polynomial(const Mesh &mesh, const AxialFit choice, const bool uniform, const double wall_x = 0)
{
    const EulerBoundaryConditions bc{4,
                                     {Boundary::Axis, uniform ? Boundary::SlipWall : Boundary::Transmissive,
                                      uniform || wall_x == 0 ? Boundary::SlipWall : Boundary::Transmissive,
                                      uniform || wall_x == 1 ? Boundary::SlipWall : Boundary::Transmissive}};
    AxisymmetricEulerSpatialOperator op{mesh, gas, bc, EulerSpatialMode::PolynomialParity};
    ConservativeField field{mesh.cell_count()};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto integral{integrate_axisymmetric_cell<4>(
            mesh, cell, [&](const long double x, const long double r) { return polynomial(x, r, uniform, wall_x); })};
        const auto u{integral.volume_average()};
        field.set_state(cell, {static_cast<double>(u[0]), static_cast<double>(u[1]), static_cast<double>(u[2]),
                               static_cast<double>(u[3])});
    }
    const PreparedAxialWallFit fit{op, choice};
    EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};
    op.assemble_traced(field, trace, {}, [&fit](const auto &means, const auto slopes) { fit.apply(means, slopes); });
    double maximum{};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto mean{field.state(cell)};
        const auto slope{op.reconstructed_gradients()[cell]};
        const auto evaluate = [&](const long double x, const long double r) {
            const Point2 p{static_cast<double>(x), static_cast<double>(r)};
            const auto u{op.reconstruction()->evaluate(cell, mean, slope, p)};
            assert_close(values(u), polynomial(x, r, uniform, wall_x), "Compatible polynomial is not reproduced.");
            (void)gas.evaluate(u);
            return values(u);
        };
        const auto measured{integrate_axisymmetric_cell<4>(mesh, cell, evaluate)};
        assert_close(measured.volume_average(), values(mean), "A reconstruction changed its conservative mean.");
        const auto center{mesh.cell_centers()[cell]};
        if (evaluate(center.x, 0)[2] != 0)
            throw std::runtime_error("Axis parity was lost.");
        if (uniform)
            for (const auto rate : values(op.residual().state(cell)))
                maximum = std::max(maximum, static_cast<double>(std::abs(rate)));
    }
    if (maximum > 3e-14)
        throw std::runtime_error("Uniform closed rest state lost pressure balance.");
    std::cout << "local," << fit_name(choice) << ',' << uniform << ',' << wall_x << ',' << mesh.cell_count() << ','
              << maximum << '\n';
}

void contraction_check(const AxialFit choice = AxialFit::Exact)
{
    const auto built{build_mesh(make_euler_tube(4, 4))};
    const auto &mesh{built.mesh};
    const auto bc{boundaries(Fixture::Closed, {}, gas)};
    const ConservativeState mean{1, .8, 0, .6};
    const ConservativeField field{mesh.cell_count(), mean};
    AxisymmetricEulerSpatialOperator op{mesh,
                                        gas,
                                        bc,
                                        EulerSpatialMode::PolynomialParity,
                                        EulerStencilExtent::Automatic,
                                        {},
                                        EulerPositivity::ConservativeContraction};
    const PreparedAxialWallFit fit{op, choice};
    EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};
    op.assemble_traced(field, trace, {}, [&fit](const auto &means, const auto slopes) { fit.apply(means, slopes); });
    const auto report{op.assembly().positivity()};
    const AxisymmetricEulerQuadrature rule{op.geometry(), EulerFaceRule::GaussTwoPoint};
    const auto defects{wall_trace(op, field, rule, {})};
    if (report.corrected_cells == 0 || defects.maximum < .01)
        throw std::runtime_error("Expected active positivity contraction at the closed wall.");
    if (choice == AxialFit::MeanVariance)
    {
        double radial_rate{};
        for (Index c = 0; c < field.size(); ++c)
            radial_rate =
                std::max(radial_rate, std::abs(op.residual().state(c).momentum_r / op.geometry().cell_volumes()[c]));
        if (radial_rate > 2e-12)
            throw std::runtime_error("Active contraction lost axial invariance on equal rings.");
        std::cout << "mean-variance-contraction," << report.corrected_cells << ',' << defects.maximum << ','
                  << radial_rate << '\n';
        return;
    }
    std::cout << "active-contraction," << report.corrected_cells << ',' << defects.maximum << '\n';
}

void qualification_frozen()
{
    for (const auto &[n, mach] : {std::pair<Index, double>{16, .001}, {32, .001}, {16, .01}})
    {
        const auto built{build_mesh(make_euler_tube(n, n))};
        const Profile profile{false, mach};
        const Reference ref{built.mesh, profile, gas};
        for (const auto choice : qualification_fits)
            for (const auto flux :
                 {EulerFluxOptions{EulerNumericalFlux::Rusanov}, EulerFluxOptions{EulerNumericalFlux::Slau2},
                  EulerFluxOptions{EulerNumericalFlux::AusmPlusUp, EulerHllcFallback::Reject,
                                   EulerAusmPlusUpOptions{mach}}})
                frozen_case(built.mesh, n, mach, "quad", profile, ref, flux, choice);
    }
}

void invariance(const Index nx, const double amplitude, const bool limit, const bool graded = false)
{
    constexpr Index nr{4};
    auto raw{make_euler_tube(nx, nr)};
    if (graded)
        for (auto &point : raw.nodes)
            point.y *= point.y;
    const auto built{build_mesh(std::move(raw))};
    const auto &mesh{built.mesh};
    const auto bc{boundaries(Fixture::Closed, {}, gas)};
    const EulerReconstructionLimiterOptions limiter{.method = limit ? ReconstructionLimiter::NishikawaR3
                                                                    : ReconstructionLimiter::None};
    AxisymmetricEulerSpatialOperator op{mesh,
                                        gas,
                                        bc,
                                        EulerSpatialMode::PolynomialParity,
                                        EulerStencilExtent::Automatic,
                                        limiter,
                                        limit ? EulerPositivity::ConservativeContraction : EulerPositivity::None,
                                        {EulerNumericalFlux::Slau2}};
    ConservativeField field{mesh.cell_count()};
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        const double x{(static_cast<double>(cell % nx) + .5) / static_cast<double>(nx)};
        const double u{amplitude * (cell % 2 == 0 ? 1 : -1)};
        field.set_state(cell,
                        gas.to_conservative({1, u, 0, static_cast<double>(thermal_pressure) + amplitude * (.5 - x)}));
    }
    EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};
    const AxisymmetricEulerQuadrature rule{op.geometry(), EulerFaceRule::GaussTwoPoint};
    const auto volumes{op.geometry().cell_volumes()};
    std::vector<EulerIntegralQuantities> historical;
    std::vector<double> historical_source;
    for (const auto choice : qualification_fits)
    {
        const PreparedAxialWallFit fit{op, choice};
        op.assemble_traced(field, trace, {},
                           [&fit](const auto &means, const auto slopes) { fit.apply(means, slopes); });
        if (choice == AxialFit::Historical)
        {
            historical.assign(trace.face_fluxes().begin(), trace.face_fluxes().end());
            historical_source.assign(trace.cell_radial_sources().begin(), trace.cell_radial_sources().end());
        }
        CellRates interior(mesh.cell_count()), boundary(mesh.cell_count());
        for (Index face = 0; face < mesh.face_count(); ++face)
        {
            const auto adjacency{mesh.face_adjacencies()[face]};
            const auto delta{subtract(values(trace.face_fluxes()[face]), values(historical.at(face)))};
            accumulate_face(adjacency.is_boundary() ? boundary : interior, adjacency, delta);
        }
        double radial_slope{}, ring_delta{}, mass_spread{}, radial_rate{};
        long double interior_radial{}, source_radial{}, boundary_radial{};
        const auto slopes{op.reconstructed_gradients()};
        for (Index cell = 0; cell < field.size(); ++cell)
        {
            const auto first{cell % nx};
            const auto axial{slopes[cell].dx.momentum_x};
            radial_slope = std::max(radial_slope, std::abs(slopes[cell].dr.momentum_x));
            ring_delta = std::max(ring_delta, std::abs(axial - slopes[first].dx.momentum_x));
            const auto rate{op.residual().state(cell)};
            mass_spread = std::max(mass_spread, std::abs(rate.density / volumes[cell] -
                                                         op.residual().state(first).density / volumes[first]));
            radial_rate = std::max(radial_rate, std::abs(rate.momentum_r / volumes[cell]));
            interior_radial = std::max(interior_radial, std::abs(interior.at(cell)[2] / volumes[cell]));
            boundary_radial = std::max(boundary_radial, std::abs(boundary.at(cell)[2] / volumes[cell]));
            source_radial = std::max(
                source_radial,
                std::abs((static_cast<long double>(trace.cell_radial_sources()[cell]) - historical_source.at(cell)) /
                         volumes[cell]));
        }
        if (!graded && (choice == AxialFit::SurfaceMean || choice == AxialFit::MeanVariance) &&
            (radial_slope > 2e-13 || ring_delta > 2e-13 || radial_rate > 2e-12 || mass_spread > 2e-12))
            throw std::runtime_error("The aligned tensor-product axial subspace was lost.");
        std::cout << "invariant," << nx << ',' << amplitude << ',' << limit << ',' << graded << ',' << fit_name(choice)
                  << ',' << radial_slope << ',' << ring_delta << ',' << mass_spread << ',' << radial_rate << ','
                  << interior_radial << ',' << boundary_radial << ',' << source_radial << ','
                  << op.assembly().positivity().corrected_cells << ',' << fit.minimum_rcond() << '\n';
        for (Index ring = 0; !limit && ring < nr; ++ring)
        {
            const Index cell{ring * nx};
            const auto geom{op.reconstruction()->even_parity_fit(cell)};
            const auto face_ids{mesh.cell_faces().subspan(
                mesh.cell_node_offsets()[cell], mesh.cell_node_offsets()[cell + 1] - mesh.cell_node_offsets()[cell])};
            const auto found{std::ranges::find_if(face_ids, [&](const Index f) { return axial_wall(op, f); })};
            if (found == face_ids.end())
                throw std::logic_error("The controlled tensor mesh has no left axial wall.");
            const Index face{*found};
            FitNormal normal{};
            for (const auto [point, weight] : rule.face_points(face))
            {
                const double dx{point.x - geom.center.x};
                const double dr{(point.y * point.y - geom.center.y) / geom.radial_scale};
                const double length{std::hypot(dx, dr)};
                normal.add({dx / length, dr / length}, weight / op.face_areas()[face]);
            }
            std::cout << "ring," << nx << ',' << amplitude << ',' << graded << ',' << fit_name(choice) << ',' << ring
                      << ',' << geom.center.y << ',' << geom.radial_scale << ',' << geom.xx << ',' << geom.xr << ','
                      << geom.rr << ',' << normal.xx << ',' << normal.xr << ',' << normal.rr << ','
                      << slopes[cell].dx.momentum_x << ',' << slopes[cell].dr.momentum_x << '\n';
        }
    }
}

void qualification_local()
{
    for (const auto shape : {EulerTubeCells::Quad, EulerTubeCells::Triangle, EulerTubeCells::AxialHybrid})
    {
        const auto built{build_mesh(make_euler_tube(6, 6, shape))};
        for (const auto choice : {AxialFit::SurfaceMean, AxialFit::MeanVariance})
        {
            check_polynomial(built.mesh, choice, true);
            for (const double wall : {0., 1.})
                check_polynomial(built.mesh, choice, false, wall);
        }
    }
    for (const double amplitude : {1e-4, 1e-6})
        invariance(32, amplitude, false);
    // At active scales the same statements must survive the existing R3 and contraction.
    invariance(32, .01, false);
    invariance(32, .01, true);
    invariance(32, 1e-4, false, true);
    contraction_check(AxialFit::MeanVariance);
}
} // namespace

int main(const int argc, char **argv)
try
{
    std::cout << std::scientific << std::setprecision(17);
    const auto args{std::span{argv, static_cast<cfd::Index>(argc)}};
    const std::string_view mode{args.size() == 2 ? args[1] : ""};
    if (mode == "local")
    {
        for (const auto shape : {EulerTubeCells::Quad, EulerTubeCells::Triangle, EulerTubeCells::AxialHybrid})
        {
            const auto built{build_mesh(make_euler_tube(6, 6, shape))};
            for (const auto choice : axial_fits)
            {
                check_polynomial(built.mesh, choice, true);
                for (const double wall_x : {0., 1.})
                    check_polynomial(built.mesh, choice, false, wall_x);
            }
        }
        contraction_check();
    }
    else if (mode == "frozen" || mode == "interaction")
        frozen(mode == "interaction");
    else if (mode == "qualify-local")
        qualification_local();
    else if (mode == "qualify-frozen")
        qualification_frozen();
    else
        throw std::invalid_argument("Expected local, frozen, interaction, qualify-local or qualify-frozen.");
}
catch (const std::exception &error)
{
    std::cerr << error.what() << '\n';
    return 1;
}
