#include "../common/VerificationStatistics.hpp"
#include "cfd/compressible/solvers/AxisymmetricEulerSolver.hpp"
#include "cfd/io/VtkWriter.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "support/EulerLimiterArguments.hpp"
#include "support/EulerTube.hpp"
#include "support/SodRiemann.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>

namespace
{
constexpr std::array snapshot_times{0.0, 0.05, 0.1, 0.15, 0.2};
constexpr std::array<cfd::Index, 2> grid_levels{100, 200};
constexpr double balance_tolerance{2.0e-12};

struct OutputFields
{
    explicit OutputFields(const cfd::Index count)
        : pressure(count), temperature(count), ux(count), ur(count), speed(count), mach(count)
    {
    }

    cfd::CellScalarField pressure, temperature, ux, ur, speed, mach;
};

void write_snapshot(const cfd::Mesh &mesh, const cfd::ConservativeField &state, const cfd::CaloricallyPerfectGas &gas,
                    OutputFields &fields, const std::filesystem::path &path)
{
    for (cfd::Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto evaluated{gas.evaluate(state.state(cell))};
        fields.pressure[cell] = evaluated.primitive.pressure;
        fields.temperature[cell] = evaluated.thermodynamics.temperature;
        fields.ux[cell] = evaluated.primitive.velocity_x;
        fields.ur[cell] = evaluated.primitive.velocity_r;
        fields.speed[cell] = std::hypot(fields.ux[cell], fields.ur[cell]);
        fields.mach[cell] = fields.speed[cell] / evaluated.thermodynamics.sound_speed;
    }
    const std::array data{cfd::VtkCellScalarData{"rho", state.density()},
                          cfd::VtkCellScalarData{"p", fields.pressure.values()},
                          cfd::VtkCellScalarData{"T", fields.temperature.values()},
                          cfd::VtkCellScalarData{"ux", fields.ux.values()},
                          cfd::VtkCellScalarData{"ur", fields.ur.values()},
                          cfd::VtkCellScalarData{"velocity_magnitude", fields.speed.values()},
                          cfd::VtkCellScalarData{"Mach", fields.mach.values()},
                          cfd::VtkCellScalarData{"rhoE", state.total_energy_density()}};
    cfd::write_vtu(mesh, path, {.scalars = data});
}

void write_series(const std::filesystem::path &directory, const std::span<const double> times)
{
    std::ofstream output{directory / "sod.pvd"};
    if (!output)
        throw std::runtime_error("Cannot open Sod PVD series.");
    output << std::setprecision(17)
           << "<?xml version=\"1.0\"?>\n<VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
              "  <Collection>\n";
    for (cfd::Index snapshot = 0; snapshot < times.size(); ++snapshot)
        output << "    <DataSet timestep=\"" << times[snapshot] << "\" group=\"\" part=\"0\" file=\"sod_" << snapshot
               << ".vtu\"/>\n";
    output << "  </Collection>\n</VTKFile>\n";
    output.close();
    if (!output)
        throw std::runtime_error("Cannot write Sod PVD series.");
}

struct SodErrors
{
    std::array<cfd::verification::ErrorStatistics, 3> fields;
};

SodErrors solve_level(const cfd::Index nx, const std::filesystem::path &root,
                      const cfd::AxisymmetricEulerOptions options, const std::span<const double> times,
                      const double maximum_dt = std::numeric_limits<double>::infinity())
{
    const auto built{cfd::build_mesh(cfd::verification::make_euler_tube(nx, 4))};
    const auto &mesh{built.mesh};
    const cfd::CaloricallyPerfectGas gas{1.4, 1.0};
    const cfd::verification::SodRiemann exact;
    if (0.5 - std::sqrt(1.4) * times.back() <= 0.0 || 0.5 + exact.shock_speed() * times.back() >= 1.0)
        throw std::runtime_error("Sod verification must stop before boundary interaction.");
    cfd::ConservativeField initial{mesh.cell_count()};
    for (cfd::Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto primitive{exact.sample(mesh.cell_centers()[cell].x, 0.0)};
        initial.set_state(cell, gas.to_conservative({primitive.density, primitive.velocity, 0.0, primitive.pressure}));
    }
    cfd::AxisymmetricEulerSolver solver{mesh, initial, gas, cfd::verification::euler_tube_conditions(), options};
    OutputFields output_fields{mesh.cell_count()};
    const auto directory{root / ("N" + std::to_string(nx))};
    std::filesystem::create_directories(directory);
    const auto initial_integrals{solver.diagnostics().integrals};
    // Independent time integration of measured boundary rates and radial source.
    std::array<long double, 4> integrated_rates{};
    double maximum_step_defect{}, maximum_radial_velocity{};
    cfd::EulerPositivityDiagnostics positivity;
    cfd::EulerHllcDiagnostics fallback;
    double minimum_density{solver.diagnostics().minimum_density},
        minimum_pressure{solver.diagnostics().minimum_pressure};
    for (cfd::Index snapshot = 0; snapshot < times.size(); ++snapshot)
    {
        while (solver.diagnostics().time < times[snapshot])
        {
            const auto &result{solver.step(std::min(times[snapshot], solver.diagnostics().time + maximum_dt))};
            positivity.accumulate(result.positivity);
            fallback.accumulate(result.hllc_fallback);
            minimum_density = std::min(minimum_density, result.minimum_density);
            minimum_pressure = std::min(minimum_pressure, result.minimum_pressure);
            const long double dt{result.time_step};
            integrated_rates[0] -= dt * result.boundary_outflow_rate.mass;
            integrated_rates[1] -= dt * result.boundary_outflow_rate.momentum_x;
            integrated_rates[2] += dt * (static_cast<long double>(result.radial_pressure_source_rate) -
                                         result.boundary_outflow_rate.momentum_r);
            integrated_rates[3] -= dt * result.boundary_outflow_rate.energy;
            maximum_step_defect = std::max(
                {maximum_step_defect, std::abs(result.balance_error.mass), std::abs(result.balance_error.momentum_x),
                 std::abs(result.balance_error.momentum_r), std::abs(result.balance_error.energy)});
        }
        write_snapshot(mesh, solver.state(), gas, output_fields,
                       directory / ("sod_" + std::to_string(snapshot) + ".vtu"));
    }
    write_series(directory, times);
    std::array<cfd::verification::ErrorAccumulator, 3> errors{};
    cfd::verification::ErrorAccumulator energy_error;
    for (cfd::Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto expected{exact.sample(mesh.cell_centers()[cell].x, times.back())};
        const auto state{solver.state().state(cell)};
        const auto actual{gas.evaluate(state).primitive};
        const double area{mesh.cell_areas()[cell]};
        errors[0].add(area, actual.density - expected.density);
        errors[1].add(area, actual.velocity_x - expected.velocity);
        errors[2].add(area, actual.pressure - expected.pressure);
        const double exact_energy{expected.pressure / (gas.gamma() - 1) +
                                  0.5 * expected.density * expected.velocity * expected.velocity};
        energy_error.add(area, state.total_energy_density - exact_energy);
        maximum_radial_velocity = std::max(maximum_radial_velocity, std::abs(actual.velocity_r));
    }
    const auto result{solver.diagnostics()};
    const std::array<long double, 4> global_defects{
        result.integrals.mass - static_cast<long double>(initial_integrals.mass) - integrated_rates[0],
        result.integrals.momentum_x - static_cast<long double>(initial_integrals.momentum_x) - integrated_rates[1],
        result.integrals.momentum_r - static_cast<long double>(initial_integrals.momentum_r) - integrated_rates[2],
        result.integrals.energy - static_cast<long double>(initial_integrals.energy) - integrated_rates[3]};
    const SodErrors statistics{{errors[0].finish(), errors[1].finish(), errors[2].finish()}};
    std::cout << "N=" << nx << " cells=" << mesh.cell_count() << " time=" << result.time << " CFL=" << result.cfl
              << " steps=" << result.accepted_steps << " rejected=" << result.rejected_steps << " rho=["
              << result.minimum_density << ',' << result.maximum_density << "] p=[" << result.minimum_pressure << ','
              << result.maximum_pressure << "]\n";
    constexpr std::array names{"rho", "ux", "p"};
    for (cfd::Index component = 0; component < names.size(); ++component)
        std::cout << "  " << names.at(component) << " RMS=" << statistics.fields.at(component).area_weighted_rms_error
                  << " Linf=" << statistics.fields.at(component).linf_error << '\n';
    const auto energy{energy_error.finish()};
    std::cout << "  rhoE RMS=" << energy.area_weighted_rms_error << " Linf=" << energy.linf_error << '\n'
              << "  minimum over accepted states: rho=" << minimum_density << " p=" << minimum_pressure << '\n';
    if (options.positivity != cfd::EulerPositivity::None)
        std::cout << "  positivity: cell-stage corrections=" << positivity.corrected_cells
                  << " invalid face/source traces=" << positivity.invalid_face_traces << '/'
                  << positivity.invalid_source_traces << " searches=" << positivity.root_searches
                  << " minimum theta=" << positivity.minimum_coefficient
                  << " seconds=" << solver.timings().positivity_seconds << '\n';
    std::cout << "  max per-step balance defect=" << maximum_step_defect << " max|ur|=" << maximum_radial_velocity
              << "\n  global defects (mass,mx,mr,energy)=" << global_defects[0] << ',' << global_defects[1] << ','
              << global_defects[2] << ',' << global_defects[3] << "\n  ParaView: " << (directory / "sod.pvd") << '\n';
    if (options.flux.method == cfd::EulerNumericalFlux::Hllc)
    {
        if (options.flux.fallback == cfd::EulerHllcFallback::Hlle)
            std::cout << "  HLLC with HLLE fallback\n";
        std::cout << "  HLLC fallback (wave fan, model pressure, star state, representation):";
        for (const auto count : fallback.count)
            std::cout << ' ' << count;
        std::cout << '\n';
    }
    if (maximum_step_defect > balance_tolerance)
        throw std::runtime_error("Sod per-step conservation verification failed.");
    for (const auto defect : global_defects)
        if (!std::isfinite(defect) || std::abs(defect) > balance_tolerance)
            throw std::runtime_error("Sod accumulated boundary/source balance verification failed.");
    if (maximum_radial_velocity > balance_tolerance)
        throw std::runtime_error("Sod radial-invariance verification failed.");
    return statistics;
}
} // namespace

int main(int argc, char **argv)
{
    try
    {
        const std::span arguments{argv, static_cast<cfd::Index>(argc)};
        const auto positions{cfd::verification::positional_euler_arguments(arguments)};
        if (positions.size() > 5)
            throw std::invalid_argument(
                "Usage: cfd_axisymmetric_euler_sod [output_directory [constant|linear|parity|wall-parity "
                "[forward-euler|ssprk2 [short]]]] [--limiter none|nishikawa-r3|venkatakrishnan] "
                "[--limiter-bounds face|wls|vertex] [--positivity none|contraction] "
                "[--flux rusanov|hllc|hlle|slau2] [--hllc-fallback reject|rusanov|hlle]");
        const std::filesystem::path output{positions.size() > 1 ? positions[1] : "euler_sod_results"};
        cfd::AxisymmetricEulerOptions options;
        const auto controls{
            cfd::verification::parse_euler_reconstruction(arguments.subspan(positions.size()), true, true)};
        options.limiter = controls.limiter;
        options.positivity = controls.positivity;
        options.flux = controls.flux;
        options.collect_timings = options.positivity != cfd::EulerPositivity::None;
        using Spatial = cfd::EulerSpatialDiscretization;
        const std::string_view reconstruction{positions.size() > 2 ? positions[2] : "constant"};
        if (reconstruction == "linear")
            options.spatial_mode = Spatial::Linear;
        else if (reconstruction == "parity" || reconstruction == "wall-parity")
        {
            options.spatial_mode = Spatial::PolynomialParity;
            if (reconstruction == "wall-parity")
                options.boundary_reconstruction = {cfd::EulerBoundaryReconstruction::MeanVariance, {"wall"}};
        }
        else if (reconstruction != "constant")
            throw std::invalid_argument("Unknown Sod reconstruction.");
        const std::string_view integrator{positions.size() > 3 ? positions[3] : "forward-euler"};
        if (integrator == "ssprk2")
            options.time_integrator = cfd::EulerTimeIntegrator::SspRk2;
        else if (integrator != "forward-euler")
            throw std::invalid_argument("Unknown Sod integrator.");
        const bool short_run{positions.size() == 5 && std::string_view{positions[4]} == "short"};
        if (positions.size() == 5 && !short_run)
            throw std::invalid_argument("Unknown Sod run length.");
        std::cout << std::scientific << std::setprecision(9);
        if (short_run)
        {
            options.maximum_steps = 1500;
            options.maximum_step_attempts = options.positivity == cfd::EulerPositivity::None ? 1 : 12;
            options.maximum_rejected_steps = 1500;
            const auto nx{grid_levels.front()};
            (void)solve_level(nx, output, options, std::span{snapshot_times}.first(2), .01 / nx);
            return 0;
        }
        const auto coarse{solve_level(grid_levels[0], output, options, snapshot_times)};
        const auto fine{solve_level(grid_levels[1], output, options, snapshot_times)};
        for (cfd::Index component = 0; component < coarse.fields.size(); ++component)
        {
            const double coarse_error{coarse.fields.at(component).area_weighted_rms_error};
            const double fine_error{fine.fields.at(component).area_weighted_rms_error};
            if (!(fine_error < coarse_error) || fine_error > 0.1)
                throw std::runtime_error("Sod quantitative RMS/refinement guard failed.");
            std::cout << "Observed RMS order component " << component << ": " << std::log2(coarse_error / fine_error)
                      << '\n';
        }
        std::cout << "Sod verification passed (no smooth-order requirement at discontinuities).\n";
        return 0;
    }
    catch (const std::exception &error)
    {
        std::cerr << "Sod verification failed: " << error.what() << '\n';
        return 1;
    }
}
