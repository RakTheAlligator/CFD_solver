#include "IncompressibleCaseInitialization.hpp"
#include "LiveConvergenceLauncher.hpp"
#include "SimpleRunOutput.hpp"

#include "cfd/field/CellScalarField.hpp"
#include "cfd/field/CellVelocityField.hpp"
#include "cfd/field/FaceFluxField.hpp"
#include "cfd/field/ScalarBoundaryConditions.hpp"
#include "cfd/incompressible/boundary/PressureCorrectionBoundaryConditions.hpp"
#include "cfd/incompressible/solvers/IncompressibleSimpleSolver.hpp"
#include "cfd/input/OpenFOAMCaseReader.hpp"
#include "cfd/io/MeshReport.hpp"
#include "cfd/io/SimpleConvergenceCsvWriter.hpp"
#include "cfd/io/VtkWriter.hpp"
#include "cfd/math/Vector2.hpp"
#include "cfd/mesh/Boundary.hpp"
#include "cfd/mesh/Cell.hpp"
#include "cfd/mesh/Face.hpp"
#include "cfd/mesh/Mesh.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "cfd/mesh/MeshStatistics.hpp"
#include "cfd/meshing/BackwardFacingStepGeometry.hpp"
#include "cfd/meshing/GeometryInput.hpp"
#include "cfd/meshing/GmshMesher.hpp"
#include "cfd/meshing/RawMeshData.hpp"
#include "cfd/meshing/RectangleGeometry.hpp"
#include "cfd/numerics/MassFluxBalance.hpp"
#include "cfd/numerics/transport/ScalarConvectionOperator.hpp"

#include <array>
#include <chrono>
#include <cmath>
#include <exception>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

namespace
{

constexpr double density{1.0};
constexpr double dynamic_viscosity{0.1};
constexpr std::array<double, 7> velocity_dimensions{0.0, 1.0, -1.0, 0.0, 0.0, 0.0, 0.0};
constexpr std::array<double, 7> physical_pressure_dimensions{1.0, -1.0, -2.0, 0.0, 0.0, 0.0, 0.0};

[[nodiscard]]
std::string_view cell_type_name(const cfd::CellType cell_type)
{
    switch (cell_type)
    {
    case cfd::CellType::Triangle:
        return "triangles";

    case cfd::CellType::Quadrilateral:
        return "quadrilaterals";

    default:
        return "unknown";
    }
}

struct GeometrySummaryWriter
{
    std::ostream *output;

    void operator()(const cfd::RectangleGeometry &geometry) const
    {
        *output << "  Domain            : rectangle " << geometry.length << " x " << geometry.height << " m\n";
    }

    void operator()(const cfd::BackwardFacingStepGeometry &geometry) const
    {
        *output << "  Domain            : backward-facing step, upstream=" << geometry.upstream_length
                << " m, downstream=" << geometry.downstream_length << " m, channel height=" << geometry.channel_height
                << " m, step height=" << geometry.step_height << " m\n";
    }

    void operator()(const cfd::RpaNozzleGeometry &geometry) const
    {
        *output << "  Domain            : RPA Cartesian meridian, CAD=" << geometry.file.string() << '\n';
    }
};

void require_field_metadata(const cfd::input::ScalarFieldInput &field_input,
                            const std::string_view expected_object_name,
                            const std::array<double, 7> &expected_dimensions,
                            const std::string_view expected_dimensions_text)
{
    if (field_input.object_name != expected_object_name)
    {
        throw std::invalid_argument("Expected field object '" + std::string{expected_object_name} + "', got '" +
                                    field_input.object_name + "'.");
    }

    if (field_input.dimensions != expected_dimensions)
    {
        throw std::invalid_argument("Field '" + field_input.object_name + "' must have dimensions " +
                                    std::string{expected_dimensions_text} + '.');
    }
}

} // namespace

int main(const int argc, char *argv[])
{
    const std::span<char *> arguments{argv, static_cast<std::size_t>(argc)};

    if (arguments.size() != 2)
    {
        std::cerr << "Usage: CFD_solver <case-directory>\n";
        return 1;
    }

    try
    {
        const std::filesystem::path case_directory{arguments[1]};
        const cfd::input::ControlInput control_input{
            cfd::input::read_control_dict(case_directory / "system" / "controlDict")};
        const cfd::input::MeshInput mesh_input{cfd::input::read_mesh_dict(case_directory / "system" / "meshDict")};
        const cfd::input::ScalarFieldInput u_input{cfd::input::read_scalar_field(case_directory / "0" / "u")};
        const cfd::input::ScalarFieldInput v_input{cfd::input::read_scalar_field(case_directory / "0" / "v")};
        const cfd::input::ScalarFieldInput pressure_input{cfd::input::read_scalar_field(case_directory / "0" / "p")};

        require_field_metadata(u_input, "u", velocity_dimensions, "[0 1 -1 0 0 0 0]");

        require_field_metadata(v_input, "v", velocity_dimensions, "[0 1 -1 0 0 0 0]");

        require_field_metadata(pressure_input, "p", physical_pressure_dimensions, "[1 -1 -2 0 0 0 0]");

        const cfd::GeometryInput &geometry{mesh_input.geometry};
        const cfd::MeshGenerationOptions &options{mesh_input.generation_options};

        std::cout << "============================================================\n"
                  << " CFD Solver\n"
                  << "============================================================\n";

        const auto mesh_generation_start{std::chrono::steady_clock::now()};

        cfd::RawMeshData raw_mesh{cfd::generate_mesh(geometry, options, mesh_input.automatic_meshing,
                                                     mesh_input.backward_facing_step_meshing,
                                                     mesh_input.rpa_nozzle_meshing)};

        const auto mesh_generation_end{std::chrono::steady_clock::now()};

        const auto mesh_generation_duration{
            std::chrono::duration<double, std::milli>(mesh_generation_end - mesh_generation_start)};

        std::cout << "\n[Mesh generation]\n" << std::fixed << std::setprecision(3);
        std::visit(GeometrySummaryWriter{&std::cout}, geometry);
        std::cout << "  Target mesh size  : " << options.mesh_size << " m\n";

        std::cout << "  Cell type         : " << cell_type_name(options.cell_type) << '\n'
                  << "  Nodes             : " << raw_mesh.nodes.size() << '\n'
                  << "  Cells             : " << raw_mesh.cell_types.size() << '\n';

        std::cout << std::fixed << std::setprecision(2) << "  Time              : " << mesh_generation_duration.count()
                  << " ms\n";

        cfd::MeshBuildResult mesh_build_result{cfd::build_mesh(std::move(raw_mesh))};
        const cfd::Mesh &mesh{mesh_build_result.mesh};
        const cfd::ScalarBoundaryConditions u_boundary_conditions{
            cfd::input::resolve_boundary_conditions(mesh, u_input)};
        const cfd::ScalarBoundaryConditions v_boundary_conditions{
            cfd::input::resolve_boundary_conditions(mesh, v_input)};
        const cfd::ScalarBoundaryConditions pressure_boundary_conditions{
            cfd::input::resolve_boundary_conditions(mesh, pressure_input)};
        const cfd::PressureCorrectionBoundaryConditions pressure_correction_boundary_conditions{
            cfd::app::make_pressure_correction_boundary_conditions(pressure_boundary_conditions)};

        const cfd::MeshStatistics mesh_statistics{cfd::compute_mesh_statistics(mesh)};
        cfd::write_mesh_report(std::cout, mesh, mesh_statistics, mesh_build_result.timings);

        cfd::CellVelocityField velocity{mesh.cell_count(),
                                        cfd::Vector2{u_input.internal_value, v_input.internal_value}};
        cfd::CellScalarField pressure{mesh.cell_count(), pressure_input.internal_value};
        cfd::FaceFluxField mass_flux{mesh.face_count()};
        cfd::app::initialize_fixed_mass_flux_boundaries(mesh, density, u_boundary_conditions, v_boundary_conditions,
                                                        pressure_correction_boundary_conditions, mass_flux);

        const cfd::IncompressibleSimpleOptions simple_options{
            .maximum_iterations = 2000,
            .momentum_relaxation_factor = 0.7,
            .pressure_relaxation_factor = 0.3,
            .rhie_chow_flux_relaxation_factor = 1.0,
            .velocity_relative_tolerance = 1.0e-5,
            .rhie_chow_flux_relative_tolerance = 1.0e-5,
            .continuity_relative_tolerance = 1.0e-5,
            .momentum_linear_solver = {.relative_tolerance = 1.0e-6, .maximum_iterations = 5000},
            .pressure_correction_linear_solver = {.relative_tolerance = 1.0e-3, .maximum_iterations = 5000},
        };
        const auto results_directory{case_directory / "results"};
        const auto output_directory{cfd::app::create_simple_run_directory(results_directory)};
        std::cout << "Run output directory: " << output_directory.string() << std::endl;
        const cfd::app::GridSequencingResult initialization{cfd::app::initialize_with_grid_sequencing(
            mesh, mesh_input, control_input.initialization, u_input, v_input, pressure_input, density,
            dynamic_viscosity, cfd::ScalarConvectionScheme::LinearUpwind, simple_options, velocity, pressure,
            [&output_directory](cfd::Index level, const cfd::Mesh &level_mesh,
                                const cfd::CellVelocityField &level_velocity,
                                const cfd::CellScalarField &level_pressure, const cfd::FaceFluxField &level_flux) {
                const std::filesystem::path initialization_directory{output_directory / "initialization"};
                std::filesystem::create_directories(initialization_directory);
                const std::filesystem::path file{initialization_directory /
                                                 ("level_" + std::to_string(level) + ".vtu")};
                cfd::CellScalarField imbalance{level_mesh.cell_count()};
                cfd::compute_cell_mass_imbalance(level_mesh, level_flux, imbalance);
                const std::array<cfd::VtkCellScalarData, 4> scalars{
                    cfd::VtkCellScalarData{"u", level_velocity.u().values()},
                    cfd::VtkCellScalarData{"v", level_velocity.v().values()},
                    cfd::VtkCellScalarData{"p", level_pressure.values()},
                    cfd::VtkCellScalarData{"mass_imbalance", imbalance.values()},
                };
                const std::array<cfd::VtkCellVectorComponentData, 1> vectors{
                    cfd::VtkCellVectorComponentData{"U", level_velocity.u().values(), level_velocity.v().values()},
                };
                cfd::write_vtu(level_mesh, file, cfd::VtkCellData{.scalars = scalars, .component_vectors = vectors});
                std::cout << "Initialization level " << level << " written: " << file.string() << '\n';
            })};
        std::cout << std::fixed << std::setprecision(6) << "\n[Initialization]\n"
                  << "  Initialization    : "
                  << (control_input.initialization.type == cfd::input::InitializationType::Zero ? "zero" : "coarseMesh")
                  << '\n';
        if (control_input.initialization.type == cfd::input::InitializationType::CoarseMesh)
        {
            std::cout << "  Final cells       : " << mesh.cell_count() << '\n';
            for (cfd::Index level = 0; level + 1 < initialization.levels.size(); ++level)
            {
                const auto &report{initialization.levels.at(level)};
                if (!report.iteration_count.has_value())
                {
                    continue;
                }
                std::cout << "  Level " << level << ":\n"
                          << "    Target cells    : " << report.plan.target_cell_count << '\n'
                          << "    Actual cells    : " << report.actual_cell_count << '\n'
                          << "    Mesh size       : " << report.plan.mesh_size << " m\n"
                          << "    SIMPLE iterations: " << *report.iteration_count << '\n'
                          << "    Solve time      : " << report.solve_seconds << " s\n"
                          << "    Transfer to next: " << report.transfer_seconds << " s\n";
            }
            if (initialization.automatic_fallback)
            {
                std::cout << "  Automatic fallback: " << initialization.fallback_reason << '\n'
                          << "  Using historical initialization\n";
            }
        }

        const std::filesystem::path convergence_output_file{output_directory / "convergence.csv"};
        const std::filesystem::path solution_output_file{output_directory / "solution.vtu"};
        if (control_input.live_convergence)
        {
            cfd::app::launch_live_convergence_plotter(convergence_output_file);
        }
        cfd::SimpleConvergenceCsvWriter convergence_writer{convergence_output_file};

        cfd::IncompressibleSimpleSolver solver{mesh, density, dynamic_viscosity, cfd::ScalarConvectionScheme::Linear,
                                               simple_options};
        const cfd::IncompressibleSimpleResult simple_result{solver.solve(
            u_boundary_conditions, v_boundary_conditions, pressure_boundary_conditions,
            pressure_correction_boundary_conditions, velocity, pressure, mass_flux,
            [&convergence_writer](const cfd::SimpleIterationInfo &info) { convergence_writer.write(info); })};
        convergence_writer.finish();
        if (!simple_result.converged)
        {
            throw std::runtime_error("SIMPLE did not converge within " + std::to_string(simple_result.iteration_count) +
                                     " iterations.");
        }

        cfd::CellScalarField mass_imbalance{mesh.cell_count()};
        cfd::compute_cell_mass_imbalance(mesh, mass_flux, mass_imbalance);

        const std::array<cfd::VtkCellScalarData, 2> scalar_data{
            cfd::VtkCellScalarData{"p", pressure.values()},
            cfd::VtkCellScalarData{"mass_imbalance", mass_imbalance.values()},
        };
        const std::array<cfd::VtkCellVectorComponentData, 1> vector_data{
            cfd::VtkCellVectorComponentData{"U", velocity.u().values(), velocity.v().values()},
        };
        cfd::write_vtu(mesh, solution_output_file,
                       cfd::VtkCellData{.scalars = scalar_data, .component_vectors = vector_data});

        cfd::app::publish_simple_run(results_directory, output_directory);

        std::cout << "\n[Summary]\n"
                  << "  Mesh              : " << mesh.node_count() << " nodes | " << mesh.cell_count() << " cells | "
                  << mesh.face_count() << " faces\n";

        std::cout << std::scientific << std::setprecision(6) << "  SIMPLE converged  : yes\n"
                  << "  Iterations        : " << simple_result.iteration_count << '\n'
                  << "  Velocity change   : " << simple_result.velocity_relative_change << '\n'
                  << "  Continuity rel.   : " << simple_result.continuity_relative_residual << '\n'
                  << "  Max mass imbalance: " << simple_result.maximum_mass_imbalance << '\n'
                  << "  Max pressure corr.: " << simple_result.maximum_pressure_correction << '\n';

        std::cout << "\n[Output]\n"
                  << "  Solution          : " << solution_output_file.string() << '\n'
                  << "  Convergence       : " << convergence_output_file.string() << '\n';

        std::cout << "\n============================================================\n"
                  << " Steady SIMPLE solution complete\n"
                  << "============================================================\n";
    }
    catch (const std::exception &error)
    {
        std::cerr << "\n[Error]\n"
                  << "  " << error.what() << '\n';

        return 1;
    }

    return 0;
}
