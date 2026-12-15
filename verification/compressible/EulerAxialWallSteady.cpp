#include "../common/VolumeErrorNorms.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "support/EulerAxialWallFit.hpp"
#include "support/EulerLuSgsSteady.hpp"

#include <chrono>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>

namespace
{
using namespace cfd;
using namespace cfd::detail;
using namespace cfd::verification;
using namespace cfd::verification::all_mach;

constexpr Index n{8};
constexpr double mach{.1}, tolerance{2e-6};

void trial(const Mesh &mesh, const CaloricallyPerfectGas &gas, const EulerBoundaryConditions &bc, const Reference &ref,
           const AxialFit choice, const double cfl)
{
    const EulerLocalSteadyOptions options{.cfl = cfl,
                                          .maximum_iterations = 6000,
                                          .minimum_iterations = 20,
                                          .maximum_wall_seconds = 6,
                                          .reference_velocity = mach,
                                          .residual_tolerance = tolerance,
                                          .field_change_tolerance = tolerance,
                                          .flow_change_tolerance = tolerance,
                                          .balance_tolerance = tolerance,
                                          .collect_timings = true,
                                          .spatial_mode = EulerSpatialMode::PolynomialParity,
                                          .positivity = EulerPositivity::ConservativeContraction,
                                          .flux = {EulerNumericalFlux::Slau2}};
    const auto setup{std::chrono::steady_clock::now()};
    verification::lusgs::SteadyExperiment experiment{
        mesh, ref.means, gas, bc, options, ref.sources, verification::lusgs::SteadyMethod::ForwardEuler};
    const auto &op{experiment.spatial_operator()};
    if (choice != AxialFit::Historical)
        experiment.set_reconstruction_adjustment(
            [fit = PreparedAxialWallFit{op, choice}](const auto &field, const auto slopes) {
                fit.apply(field, slopes);
            });
    auto &solver{experiment.solver()};
    const auto source{solver.additional_source_rate()};
    if (std::abs(source.mass) > 2e-15 || std::abs(source.energy) > 2e-15)
        throw std::runtime_error("The closed manufactured forcing has net mass or energy supply.");
    const auto start{std::chrono::steady_clock::now()};
    const auto initial{solver.observe().integrals};
    Index reported{invalid_index};
    while (true)
    {
        const auto &d{solver.diagnostics()};
        if (d.observation_iteration != reported)
        {
            reported = d.observation_iteration;
            std::cout << "observation," << fit_name(choice) << ',' << reported;
            for (const auto residual : d.maximum_cell_residual)
                std::cout << ',' << residual;
            for (const auto balance : d.stationary_balance)
                std::cout << ',' << balance;
            std::cout << '\n';
        }
        if (d.status != EulerLocalSteadyStatus::Running)
            break;
        solver.iterate();
    }
    const auto &result{solver.observe()};
    const auto time{std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()};
    const auto volume{solver.geometry().cell_volumes()};
    VolumeErrorAccumulator<7> norms;
    for (Index cell = 0; cell < solver.state().size(); ++cell)
    {
        const auto u{solver.state().state(cell)}, exact{ref.means.state(cell)};
        const auto p{gas.evaluate(u).primitive}, reference{gas.evaluate(exact).primitive};
        norms.add(volume[cell],
                  std::array{u.density - exact.density, (u.momentum_x - exact.momentum_x) / mach,
                             (u.momentum_r - exact.momentum_r) / mach,
                             (u.total_energy_density - exact.total_energy_density) / (mach * mach),
                             (p.velocity_x - reference.velocity_x) / mach, (p.velocity_r - reference.velocity_r) / mach,
                             (p.pressure - reference.pressure) / (mach * mach)});
    }
    std::cout << "steady," << fit_name(choice) << ',' << to_string(result.status) << ',' << result.iteration << ','
              << time << ',' << std::chrono::duration<double>(start - setup).count() << ',' << result.rejected_attempts
              << ',' << result.positivity.corrected_cells << ',' << experiment.assemblies() << ',' << source.mass << ','
              << source.energy << ',' << result.integrals.mass - initial.mass << ','
              << result.integrals.energy - initial.energy << ',' << result.minimum_density << ','
              << result.minimum_pressure << ',' << result.boundary_outflow_rate.mass << ','
              << result.boundary_outflow_rate.energy;
    for (const auto residual : result.maximum_cell_residual)
        std::cout << ',' << residual;
    for (const auto balance : result.stationary_balance)
        std::cout << ',' << balance;
    for (const auto error : norms.finish())
        std::cout << ',' << error.rms;
    std::cout << '\n';
    if (result.status == EulerLocalSteadyStatus::NumericalFailure)
        throw std::runtime_error(solver.failure_message());
}
} // namespace

int main(const int argc, const char *const *argv)
try
{
    const bool small_cfl{argc == 2 && std::string_view{argv[1]} == "small-cfl"};
    if (argc != 1 && !small_cfl)
        throw std::invalid_argument("Expected no argument or small-cfl.");
    const double cfl{small_cfl ? .05 : .5};
    const auto built{cfd::build_mesh(cfd::verification::make_euler_tube(n, n))};
    const cfd::CaloricallyPerfectGas gas{all_mach::gamma, 1};
    const Profile profile{false, mach};
    const auto bc{boundaries(Fixture::Closed, profile, gas)};
    const Reference ref{built.mesh, profile, gas};
    std::cout << std::scientific << std::setprecision(17);
    std::cout << "configuration," << n << ',' << mach << ',' << cfl << ',' << tolerance << '\n';
    for (const auto choice : {AxialFit::Historical, AxialFit::Soft, AxialFit::MeanVariance})
        trial(built.mesh, gas, bc, ref, choice, cfl);
}
catch (const std::exception &error)
{
    std::cerr << error.what() << '\n';
    return 1;
}
