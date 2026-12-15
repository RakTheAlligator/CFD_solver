#include "support/EulerGeometricWallCases.hpp"
#include "support/EulerLuSgsSteady.hpp"

#include <iomanip>

namespace
{
using namespace cfd;
using namespace cfd::detail;
using namespace cfd::verification;
using namespace cfd::verification::all_mach;
constexpr Index iteration_count{12};

void record(const std::string_view kind, const WallFit fit, const double cfl, const Index step, const Values &wall,
            const double geometry, const Values &raw, const Values &weighted, const Values &observed,
            const double min_step, const double max_step)
{
    require_wall(maximum_absolute(subtract(weighted, observed)) < 2e-13L,
                 "Accepted update disagrees with its rate ledger.");
    require_wall(wall[0] == 0 && wall[3] == 0 && std::abs(raw[0]) < 2e-13 && std::abs(raw[3]) < 2e-13,
                 "Mass and energy rates must close for the closed domain.");
    std::cout << kind << ',' << name(fit) << ',' << cfl << ',' << step << ',' << min_step << ',' << max_step << ','
              << geometry;
    print_values(wall);
    print_values(raw);
    print_values(weighted);
    print_values(observed);
    std::cout << '\n';
}

void verify_rate(const Values &raw, const Values &source, const Values &wall, const double geometry)
{
    auto physical{subtract(source, wall)};
    physical[2] += geometry;
    require_wall(maximum_absolute(subtract(raw, physical)) < 2e-13L,
                 "The raw integrated residual ledger did not close.");
}

void local(const Mesh &mesh, const EulerBoundaryConditions &bc, const Reference &ref, const Values &sources,
           const WallFit fit, const double cfl)
{
    const EulerLocalSteadyOptions options{.cfl = cfl,
                                          .maximum_iterations = iteration_count + 1,
                                          .minimum_iterations = iteration_count + 1,
                                          .reference_velocity = .1,
                                          .spatial_mode = EulerSpatialMode::PolynomialParity,
                                          .positivity = EulerPositivity::ConservativeContraction,
                                          .flux = {EulerNumericalFlux::Slau2}};
    verification::lusgs::SteadyExperiment experiment{
        mesh, ref.means, wall_gas, bc, options, ref.sources, verification::lusgs::SteadyMethod::ForwardEuler};
    if (fit == WallFit::Axial)
        experiment.set_reconstruction_adjustment(
            [p = PreparedAxialWallFit{experiment.spatial_operator(), AxialFit::MeanVariance}](const auto &f, auto s) {
                p.apply(f, s);
            });
    if (fit == WallFit::Geometric)
        experiment.set_reconstruction_adjustment(
            [p = prepare_geometric_wall_fit(experiment.spatial_operator())](const auto &f, auto s) { p.apply(f, s); });
    auto &solver{experiment.solver()};
    solver.observe();
    const auto volume{solver.geometry().cell_volumes()};
    const auto initial{sum_rates(solver.state(), volume)};
    ConservativeField before_residual{mesh.cell_count()};
    for (Index i = 0; i < iteration_count; ++i)
    {
        const auto &assembly{experiment.raw_assembly()};
        for (Index cell = 0; cell < before_residual.size(); ++cell)
            before_residual.set_state(cell, assembly.residual().state(cell));
        const auto raw{sum_rates(before_residual)};
        const auto wall{values(assembly.boundary_outflow())};
        const auto geometry{assembly.radial_source()};
        verify_rate(raw, sources, wall, geometry);
        const auto before{sum_rates(solver.state(), volume)};
        const auto &observed{solver.iterate()};
        require_wall(observed.iteration == i + 1, "No accepted local step in the inventory experiment.");
        const auto effective{solver.local_steps()};
        record("local", fit, cfl, i + 1, wall, geometry, raw, sum_rates(before_residual, effective),
               subtract(sum_rates(solver.state(), volume), before), observed.minimum_local_step,
               observed.maximum_local_step);
    }
    std::cout << "local-total," << name(fit) << ',' << cfl;
    print_values(subtract(sum_rates(solver.state(), volume), initial));
    std::cout << ',' << solver.diagnostics().rejected_attempts << '\n';
}

void global(const Mesh &mesh, const EulerBoundaryConditions &bc, const Reference &ref, const Values &sources,
            const WallFit fit, const double cfl)
{
    GeometricWallExperiment experiment{mesh, bc, fit};
    ConservativeField field{ref.means};
    const auto volume{experiment.op.geometry().cell_volumes()};
    const auto initial{sum_rates(field, volume)};
    for (Index i = 0; i < iteration_count; ++i)
    {
        experiment.assemble(field, ref.sources);
        const auto &op{experiment.op};
        const auto wall{values(op.boundary_outflow())};
        const auto raw{sum_rates(op.residual())};
        verify_rate(raw, sources, wall, op.radial_source());
        double dt{std::numeric_limits<double>::infinity()};
        for (Index c = 0; c < field.size(); ++c)
            dt = std::min(dt, cfl * volume[c] / op.wave_sums()[c]);
        require_wall(dt > 0 && std::isfinite(dt), "Invalid common step.");
        const auto before{sum_rates(field, volume)};
        for (Index c = 0; c < field.size(); ++c)
        {
            auto u{values(field.state(c))};
            add_weighted(u, values(op.residual().state(c)), static_cast<long double>(dt) / volume[c]);
            const auto update{conservative_state(u)};
            static_cast<void>(wall_gas.evaluate(update));
            field.set_state(c, update);
        }
        Values weighted{};
        add_weighted(weighted, raw, dt);
        record("global", fit, cfl, i + 1, wall, op.radial_source(), raw, weighted,
               subtract(sum_rates(field, volume), before), dt, dt);
    }
    std::cout << "global-total," << name(fit) << ',' << cfl;
    print_values(subtract(sum_rates(field, volume), initial));
    std::cout << ",0\n";
}
} // namespace

int main()
try
{
    std::cout << std::scientific << std::setprecision(17);
    const auto built{wall_mesh(8, 8)};
    const auto &mesh{built.mesh};
    const Profile profile{false, .1};
    const Reference ref{mesh, profile, wall_gas};
    const auto bc{wall_boundaries()};
    const auto initial{ref.means};
    const auto volume{AxisymmetricGeometry{mesh}};
    Values sources{};
    for (const auto &f : ref.sources)
        add_weighted(sources, values(f), 1);
    std::cout << "initial";
    print_values(sum_rates(initial, volume.cell_volumes()));
    std::cout << "\nmanufactured";
    print_values(sum_rates(ref.means, volume.cell_volumes()));
    std::cout << "\nsources";
    print_values(sources);
    std::cout << '\n';
    for (const double cfl : {.5, .05})
        for (const auto fit : wall_fits)
        {
            local(mesh, bc, ref, sources, fit, cfl);
            global(mesh, bc, ref, sources, fit, cfl);
        }
}
catch (const std::exception &error)
{
    std::cerr << error.what() << '\n';
    return 1;
}
