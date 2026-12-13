#include "cfd/input/OpenFOAMCaseReader.hpp"
#include "cfd/mesh/Boundary.hpp"
#include "cfd/mesh/Cell.hpp"
#include "cfd/mesh/Mesh.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "cfd/meshing/BackwardFacingStepGeometry.hpp"
#include "cfd/meshing/GeometryInput.hpp"
#include "cfd/meshing/RawMeshData.hpp"
#include "cfd/meshing/RectangleGeometry.hpp"

#include "../support/TestUtils.hpp"

#include <array>
#include <filesystem>
#include <fstream>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <variant>

namespace
{

using cfd::test::require;
using cfd::test::require_near;
using cfd::test::require_throws;
using cfd::test::require_throws_with_message;

class TemporaryDirectory
{
  public:
    TemporaryDirectory()
    {
        constexpr std::size_t maximum_attempt_count{64};

        const std::filesystem::path temporary_root{std::filesystem::temp_directory_path()};
        std::random_device random_source;
        std::uniform_int_distribution<unsigned long long> token_distribution;
        std::error_code last_error;

        for (std::size_t attempt = 0; attempt < maximum_attempt_count; ++attempt)
        {
            const std::filesystem::path candidate{temporary_root / ("cfd_openfoam_case_reader_tests_" +
                                                                    std::to_string(token_distribution(random_source)))};
            std::error_code creation_error;

            if (std::filesystem::create_directory(candidate, creation_error))
            {
                path_ = candidate;
                return;
            }

            last_error = creation_error;
        }

        std::string message{"Unable to create a unique temporary directory for OpenFOAMCaseReader tests."};
        if (last_error)
        {
            message += " Last filesystem error: " + last_error.message();
        }
        throw std::runtime_error(message);
    }

    ~TemporaryDirectory() noexcept
    {
        std::error_code cleanup_error;
        std::filesystem::remove_all(path_, cleanup_error);
    }

    TemporaryDirectory(const TemporaryDirectory &) = delete;
    TemporaryDirectory &operator=(const TemporaryDirectory &) = delete;
    TemporaryDirectory(TemporaryDirectory &&) = delete;
    TemporaryDirectory &operator=(TemporaryDirectory &&) = delete;

    [[nodiscard]]
    const std::filesystem::path &path() const noexcept
    {
        return path_;
    }

  private:
    std::filesystem::path path_;
};

void write_text_file(const std::filesystem::path &file_path, const std::string_view content)
{
    std::ofstream output{file_path};
    output << content;

    if (!output)
    {
        throw std::runtime_error("Unable to write test input file: " + file_path.string());
    }
}

[[nodiscard]]
cfd::input::MeshInput read_mesh_input(const std::string_view content)
{
    const TemporaryDirectory temporary_directory;
    const std::filesystem::path file_path{temporary_directory.path() / "meshDict"};
    write_text_file(file_path, content);
    return cfd::input::read_mesh_dict(file_path);
}

[[nodiscard]]
cfd::input::ScalarFieldInput read_scalar_input(const std::string_view content)
{
    const TemporaryDirectory temporary_directory;
    const std::filesystem::path file_path{temporary_directory.path() / "c"};
    write_text_file(file_path, content);
    return cfd::input::read_scalar_field(file_path);
}

[[nodiscard]]
cfd::input::ControlInput read_control_input(const std::string_view content)
{
    const TemporaryDirectory temporary_directory;
    const std::filesystem::path file_path{temporary_directory.path() / "controlDict"};
    write_text_file(file_path, content);
    return cfd::input::read_control_dict(file_path);
}

[[nodiscard]]
const cfd::RectangleGeometry &rectangle_geometry(const cfd::GeometryInput &geometry)
{
    const auto *const rectangle{std::get_if<cfd::RectangleGeometry>(&geometry)};
    require(rectangle != nullptr, "meshDict geometry is not a rectangle.");
    return *rectangle;
}

[[nodiscard]]
const cfd::BackwardFacingStepGeometry &backward_facing_step_geometry(const cfd::GeometryInput &geometry)
{
    const auto *const step{std::get_if<cfd::BackwardFacingStepGeometry>(&geometry)};
    require(step != nullptr, "meshDict geometry is not a backward-facing step.");
    return *step;
}

[[nodiscard]]
cfd::Mesh make_named_boundary_mesh()
{
    cfd::RawMeshData raw_mesh;

    raw_mesh.nodes = {
        {0.0, 0.0},
        {1.0, 0.0},
        {1.0, 1.0},
        {0.0, 1.0},
    };
    raw_mesh.cell_types = {cfd::CellType::Quadrilateral};
    raw_mesh.cell_nodes = {0, 1, 2, 3};
    raw_mesh.cell_node_offsets = {0, 4};

    raw_mesh.boundary_groups = {
        {0, "wall"},
        {1, "outlet"},
        {2, "inlet"},
    };
    raw_mesh.boundary_edges = {
        {{0, 1}, 0},
        {{1, 2}, 1},
        {{2, 3}, 0},
        {{3, 0}, 2},
    };

    return cfd::build_mesh(std::move(raw_mesh)).mesh;
}

[[nodiscard]]
const cfd::input::NamedScalarBoundaryCondition &find_named_condition(const cfd::input::ScalarFieldInput &field_input,
                                                                     const std::string_view name)
{
    for (const cfd::input::NamedScalarBoundaryCondition &condition : field_input.boundary_conditions)
    {
        if (condition.boundary_name == name)
        {
            return condition;
        }
    }

    cfd::test::fail("Parsed scalar field does not contain boundary '" + std::string(name) + "'.");
}

[[nodiscard]]
std::string make_mesh_dictionary(const std::string_view header_entries, const std::string_view geometry_entries,
                                 const std::string_view mesh_entries)
{
    std::ostringstream dictionary;
    dictionary << "FoamFile\n{\n"
               << header_entries << "\n}\ngeometry\n{\n"
               << geometry_entries << "\n}\nmesh\n{\n"
               << mesh_entries << "\n}\n";
    return dictionary.str();
}

[[nodiscard]]
std::string make_scalar_dictionary(const std::string_view header_entries, const std::string_view boundary_entries)
{
    std::ostringstream dictionary;
    dictionary << "FoamFile\n{\n"
               << header_entries << "\n}\ndimensions [0 0 0 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
               << boundary_entries << "\n}\n";
    return dictionary.str();
}

[[nodiscard]]
std::string make_control_dictionary(const std::string_view entries)
{
    std::ostringstream dictionary;
    dictionary << R"(FoamFile
{
    version 2.0;
    format ascii;
    class dictionary;
    object controlDict;
}
)" << entries << '\n';
    return dictionary.str();
}

void test_missing_control_dict_enables_live_convergence()
{
    const TemporaryDirectory temporary_directory;
    const std::filesystem::path file_path{temporary_directory.path() / "controlDict"};

    const cfd::input::ControlInput input{cfd::input::read_control_dict(file_path)};

    require(input.live_convergence, "A missing controlDict did not enable live convergence by default.");
    require(input.initialization.type == cfd::input::InitializationType::CoarseMesh,
            "A missing controlDict did not default to coarseMesh.");
    require(!input.initialization.target_coarse_cell_count.has_value(), "Unexpected default coarse target.");
}

void test_control_dict_without_monitoring_enables_live_convergence()
{
    const std::string content{make_control_dictionary(R"(application CFD_solver;
futureSettings
{
    enabled true;
})")};

    const cfd::input::ControlInput input{read_control_input(content)};

    require(input.live_convergence, "A controlDict without monitoring did not enable live convergence by default.");
    require(input.initialization.type == cfd::input::InitializationType::CoarseMesh,
            "An absent initialization block did not default to coarseMesh.");
}

void test_reads_initialization_modes_and_target()
{
    const auto coarse{read_control_input(make_control_dictionary("initialization { type coarseMesh; }"))};
    require(coarse.initialization.type == cfd::input::InitializationType::CoarseMesh, "Wrong coarseMesh mode.");
    require(!coarse.initialization.target_coarse_cell_count.has_value(), "Unexpected automatic target override.");
    const auto zero{read_control_input(make_control_dictionary("initialization { type zero; }"))};
    require(zero.initialization.type == cfd::input::InitializationType::Zero, "Wrong zero mode.");
    const auto explicit_target{read_control_input(make_control_dictionary(
        "initialization { targetCoarseCellCount 15000; type coarseMesh; } monitoring { liveConvergence false; }"))};
    require(explicit_target.initialization.target_coarse_cell_count == 15000, "Wrong explicit coarse target.");
    require(!explicit_target.live_convergence, "Initialization interfered with monitoring.");
    for (const std::string_view spelling : {"15000.0", "+15e3", ".15e5", "150000e-1"})
    {
        const auto input{read_control_input(make_control_dictionary(
            "initialization { type coarseMesh; targetCoarseCellCount " + std::string{spelling} + "; }"))};
        require(input.initialization.target_coarse_cell_count == 15000, "Equivalent integer spelling changed.");
    }
    const auto max_index{std::numeric_limits<cfd::Index>::max()};
    const auto largest{read_control_input(make_control_dictionary(
        "initialization { type coarseMesh; targetCoarseCellCount " + std::to_string(max_index - 1) + "; }"))};
    require(largest.initialization.target_coarse_cell_count == max_index - 1,
            "The largest non-sentinel index must round-trip exactly.");
    if constexpr (std::numeric_limits<cfd::Index>::digits > 53)
    {
        const auto input{read_control_input(
            make_control_dictionary("initialization { type coarseMesh; targetCoarseCellCount 9007199254740993; }"))};
        require(input.initialization.target_coarse_cell_count == 9007199254740993ULL,
                "Integer above double precision changed.");
    }
}

void test_rejects_invalid_initialization()
{
    constexpr std::array invalid_entries{
        "initialization { type unknown; }",
        "initialization { type coarseMesh; targetCoarseCellCount 0; }",
        "initialization { type coarseMesh; targetCoarseCellCount -1; }",
        "initialization { type coarseMesh; targetCoarseCellCount 1.5; }",
        "initialization { type coarseMesh; targetCoarseCellCount 1.00000000000000001; }",
        "initialization { type coarseMesh; targetCoarseCellCount 1e100; }",
        "initialization { type coarseMesh; targetCoarseCellCount many; }",
        "initialization { type zero; targetCoarseCellCount 1; }",
        "initialization { type zero; type coarseMesh; }",
        "initialization { type coarseMesh; targetCoarseCellCount 1; targetCoarseCellCount 2; }",
        "initialization { type zero; } initialization { type zero; }",
        "initialization { targetCoarseCellCount 1; }",
        "initialization {}",
        "initialization { type coarseMesh; extra true; }",
        "initialization { type zero }",
        "initialization { type zero;",
    };
    for (const auto *entry : invalid_entries)
    {
        require_throws<std::runtime_error>(
            [entry]() { static_cast<void>(read_control_input(make_control_dictionary(entry))); },
            "Accepted malformed initialization: " + std::string{entry});
    }
}

void test_monitoring_without_live_convergence_enables_it()
{
    const std::string content{make_control_dictionary("monitoring {}")};

    const cfd::input::ControlInput input{read_control_input(content)};

    require(input.live_convergence, "An empty monitoring dictionary did not enable live convergence by default.");
}

void test_reads_enabled_live_convergence()
{
    const std::string content{make_control_dictionary("monitoring { liveConvergence true; }")};

    const cfd::input::ControlInput input{read_control_input(content)};

    require(input.live_convergence, "controlDict did not retain liveConvergence true.");
}

void test_reads_disabled_live_convergence()
{
    const std::string content{make_control_dictionary("monitoring { liveConvergence false; }")};

    const cfd::input::ControlInput input{read_control_input(content)};

    require(!input.live_convergence, "controlDict did not retain liveConvergence false.");
}

void test_control_dict_comments_are_ignored()
{
    const std::string content{make_control_dictionary(R"(
// monitoring { liveConvergence false; }
monitoring
{
    /* Keep visualization enabled for this case. */
    liveConvergence true;
}
)")};

    const cfd::input::ControlInput input{read_control_input(content)};

    require(input.live_convergence, "Comments changed the parsed live-convergence setting.");
}

void test_rejects_duplicate_monitoring_dictionary()
{
    const std::string content{make_control_dictionary("monitoring {}\nmonitoring { liveConvergence true; }")};

    require_throws_with_message<std::runtime_error>([&content]() { static_cast<void>(read_control_input(content)); },
                                                    "Duplicate monitoring",
                                                    "controlDict accepted duplicate monitoring dictionaries.");
}

void test_rejects_duplicate_live_convergence_entry()
{
    const std::string content{make_control_dictionary("monitoring { liveConvergence true; liveConvergence false; }")};

    require_throws_with_message<std::runtime_error>([&content]() { static_cast<void>(read_control_input(content)); },
                                                    "Duplicate liveConvergence",
                                                    "controlDict accepted duplicate liveConvergence entries.");
}

void test_rejects_invalid_live_convergence_boolean()
{
    const std::string content{make_control_dictionary("monitoring { liveConvergence yes; }")};

    require_throws_with_message<std::runtime_error>([&content]() { static_cast<void>(read_control_input(content)); },
                                                    "exactly 'true' or 'false'",
                                                    "controlDict accepted an invalid liveConvergence value.");
}

void test_rejects_missing_live_convergence_semicolon()
{
    const std::string content{make_control_dictionary("monitoring { liveConvergence true }")};

    require_throws<std::runtime_error>([&content]() { static_cast<void>(read_control_input(content)); },
                                       "controlDict accepted liveConvergence without a semicolon.");
}

void test_rejects_malformed_control_dict_braces()
{
    const std::string content{make_control_dictionary("monitoring { liveConvergence true;")};

    require_throws<std::runtime_error>([&content]() { static_cast<void>(read_control_input(content)); },
                                       "controlDict accepted unbalanced monitoring braces.");
}

void test_reads_valid_quadrilateral_mesh_dict()
{
    constexpr std::string_view content{R"(
FoamFile
{
    version 2.0;
    format "ascii";
    class "dictionary";
    object "meshDict";
}

geometry
{
    type rectangle;
    length +5.0e0;
    height 1e0;
}

mesh
{
    cellType quadrilateral;
    size 2e-1;
}
)"};

    const cfd::input::MeshInput input{read_mesh_input(content)};
    const cfd::RectangleGeometry &geometry{rectangle_geometry(input.geometry)};

    require_near(geometry.length, 5.0, 0.0, "meshDict rectangle length was parsed incorrectly.");
    require_near(geometry.height, 1.0, 0.0, "meshDict rectangle height was parsed incorrectly.");
    require_near(input.generation_options.mesh_size, 0.2, 0.0, "meshDict mesh size was parsed incorrectly.");
    require(input.generation_options.cell_type == cfd::CellType::Quadrilateral,
            "meshDict quadrilateral cell type was parsed incorrectly.");
    require(input.automatic_meshing.enabled, "Automatic meshing is not enabled by default.");
    require_near(input.automatic_meshing.maximum_growth_rate, 1.2, 0.0,
                 "Default maximum mesh growth rate is incorrect.");
    require_near(input.automatic_meshing.wall_refinement_factor, 0.5, 0.0,
                 "Default wall refinement factor is incorrect.");
    require(input.automatic_meshing.wall_refinement_layers == 4, "Default wall refinement layer count is incorrect.");
    require_near(input.backward_facing_step_meshing.step_refinement_factor, 0.5, 0.0,
                 "Default step refinement factor is incorrect.");
    require(input.backward_facing_step_meshing.step_refinement_layers == 6,
            "Default step refinement layer count is incorrect.");
}

void test_reads_triangle_mesh_dict()
{
    constexpr std::string_view content{R"(
FoamFile
{
    version 2.0;
    format ascii;
    class dictionary;
    object meshDict;
}

geometry
{
    type rectangle;
    length 2;
    height 1;
}
mesh
{
    cellType triangle;
    size 0.25;
}
)"};

    const cfd::input::MeshInput input{read_mesh_input(content)};

    require(input.generation_options.cell_type == cfd::CellType::Triangle,
            "meshDict triangle cell type was parsed incorrectly.");
}

void test_reads_disabled_automatic_meshing()
{
    const std::string content{make_mesh_dictionary(
        R"(format ascii;
class dictionary;
object meshDict;)",
        R"(type backwardFacingStep;
upstreamLength 1;
downstreamLength 4;
channelHeight 1;
stepHeight 0.5;)",
        R"(cellType quadrilateral;
size 0.1;
automaticMeshing false;)")};

    const cfd::input::MeshInput input{read_mesh_input(content)};
    require(!input.automatic_meshing.enabled, "meshDict automaticMeshing false was not preserved.");
}

void test_reads_automatic_meshing_overrides()
{
    const std::string content{make_mesh_dictionary(
        R"(format ascii;
class dictionary;
object meshDict;)",
        R"(type backwardFacingStep;
upstreamLength 1;
downstreamLength 4;
channelHeight 1;
stepHeight 0.5;)",
        R"(stepRefinementLayers 9;
wallRefinementFactor 0.4;
automaticMeshing true;
cellType quadrilateral;
maximumGrowthRate 1.15;
stepRefinementFactor 0.3;
size 0.1;
wallRefinementLayers 7;)")};

    const cfd::input::MeshInput input{read_mesh_input(content)};
    require(input.automatic_meshing.enabled, "meshDict automaticMeshing true was not preserved.");
    require_near(input.automatic_meshing.maximum_growth_rate, 1.15, 0.0,
                 "maximumGrowthRate override was parsed incorrectly.");
    require_near(input.automatic_meshing.wall_refinement_factor, 0.4, 0.0,
                 "wallRefinementFactor override was parsed incorrectly.");
    require(input.automatic_meshing.wall_refinement_layers == 7,
            "wallRefinementLayers override was parsed incorrectly.");
    require_near(input.backward_facing_step_meshing.step_refinement_factor, 0.3, 0.0,
                 "stepRefinementFactor override was parsed incorrectly.");
    require(input.backward_facing_step_meshing.step_refinement_layers == 9,
            "stepRefinementLayers override was parsed incorrectly.");
}

void test_rejects_invalid_automatic_meshing_options()
{
    struct InvalidEntry
    {
        std::string_view entry;
        std::string_view diagnostic;
    };

    constexpr std::array invalid_entries{
        InvalidEntry{"maximumGrowthRate 1;", "maximumGrowthRate"},
        InvalidEntry{"wallRefinementFactor 0;", "wallRefinementFactor"},
        InvalidEntry{"wallRefinementLayers 0;", "wallRefinementLayers"},
        InvalidEntry{"stepRefinementFactor 1.1;", "stepRefinementFactor"},
        InvalidEntry{"stepRefinementLayers 2.5;", "stepRefinementLayers"},
    };

    for (const InvalidEntry &invalid : invalid_entries)
    {
        const std::string mesh_entries{"cellType quadrilateral;\nsize 0.1;\n" + std::string{invalid.entry}};
        const std::string content{make_mesh_dictionary(
            R"(format ascii;
class dictionary;
object meshDict;)",
            R"(type backwardFacingStep;
upstreamLength 1;
downstreamLength 4;
channelHeight 1;
stepHeight 0.5;)",
            mesh_entries)};
        require_throws_with_message<std::runtime_error>(
            [&content]() { static_cast<void>(read_mesh_input(content)); }, invalid.diagnostic,
            "meshDict reader accepted an invalid automatic-meshing option.");
    }
}

void test_rejects_duplicate_automatic_meshing_option()
{
    const std::string content{make_mesh_dictionary(
        R"(format ascii;
class dictionary;
object meshDict;)",
        R"(type backwardFacingStep;
upstreamLength 1;
downstreamLength 4;
channelHeight 1;
stepHeight 0.5;)",
        R"(cellType quadrilateral;
size 0.1;
stepRefinementFactor 0.5;
stepRefinementFactor 0.4;)")};

    require_throws_with_message<std::runtime_error>([&content]() { static_cast<void>(read_mesh_input(content)); },
                                                    "Duplicate mesh stepRefinementFactor entry",
                                                    "meshDict reader accepted a duplicate automatic-meshing option.");
}

void test_rejects_step_refinement_options_for_rectangle()
{
    constexpr std::array step_entries{
        std::string_view{"stepRefinementFactor 0.5;"},
        std::string_view{"stepRefinementLayers 6;"},
    };

    for (const std::string_view step_entry : step_entries)
    {
        const std::string mesh_entries{"cellType quadrilateral;\nsize 0.1;\n" + std::string{step_entry}};
        const std::string content{make_mesh_dictionary(
            R"(format ascii;
class dictionary;
object meshDict;)",
            R"(type rectangle;
length 5;
height 1;)",
            mesh_entries)};

        require_throws_with_message<std::runtime_error>(
            [&content]() { static_cast<void>(read_mesh_input(content)); }, "only valid for backwardFacingStep",
            "meshDict reader accepted a step-refinement option for rectangle geometry.");
    }
}

void test_accepts_reordered_foam_file_entries()
{
    const std::string content{make_mesh_dictionary(
        R"(object meshDict;
class dictionary;
version 2.0;
format ascii;)",
        R"(type rectangle;
length 5;
height 1;)",
        R"(cellType quadrilateral;
size 0.2;)")};

    const cfd::input::MeshInput input{read_mesh_input(content)};

    require(input.generation_options.cell_type == cfd::CellType::Quadrilateral,
            "Reordered FoamFile entries changed the parsed mesh input.");
}

void test_accepts_omitted_optional_version()
{
    const std::string content{make_mesh_dictionary(
        R"(format ascii;
class dictionary;
object meshDict;)",
        R"(type rectangle;
length 5;
height 1;)",
        R"(cellType triangle;
size 0.2;)")};

    const cfd::input::MeshInput input{read_mesh_input(content)};

    require(input.generation_options.cell_type == cfd::CellType::Triangle,
            "Omitting the optional FoamFile version changed the parsed mesh input.");
}

void test_accepts_optional_location()
{
    const std::string content{make_scalar_dictionary(
        R"(location "0";
object c;
format ascii;
class volScalarField;
version 2.0;)",
        R"(wall
{
    type zeroGradient;
})")};

    const cfd::input::ScalarFieldInput input{read_scalar_input(content)};

    require(input.object_name == "c", "Optional FoamFile location changed the parsed object name.");
}

void test_accepts_reordered_geometry_entries()
{
    const std::string content{make_mesh_dictionary(
        R"(version 2.0;
format ascii;
class dictionary;
object meshDict;)",
        R"(height 1;
type rectangle;
length 5;)",
        R"(cellType triangle;
size 0.2;)")};

    const cfd::input::MeshInput input{read_mesh_input(content)};
    const cfd::RectangleGeometry &geometry{rectangle_geometry(input.geometry)};

    require_near(geometry.length, 5.0, 0.0, "Reordered geometry length was parsed incorrectly.");
    require_near(geometry.height, 1.0, 0.0, "Reordered geometry height was parsed incorrectly.");
}

void test_reads_backward_facing_step_geometry()
{
    const std::string content{make_mesh_dictionary(
        R"(version 2.0;
format ascii;
class dictionary;
object meshDict;)",
        R"(stepHeight 0.5;
downstreamLength 4;
type backwardFacingStep;
channelHeight 1;
upstreamLength 1;)",
        R"(cellType triangle;
size 0.2;)")};

    const cfd::input::MeshInput input{read_mesh_input(content)};
    const cfd::BackwardFacingStepGeometry &geometry{backward_facing_step_geometry(input.geometry)};

    require_near(geometry.upstream_length, 1.0, 0.0, "Backward-facing-step upstream length was parsed incorrectly.");
    require_near(geometry.downstream_length, 4.0, 0.0,
                 "Backward-facing-step downstream length was parsed incorrectly.");
    require_near(geometry.channel_height, 1.0, 0.0, "Backward-facing-step channel height was parsed incorrectly.");
    require_near(geometry.step_height, 0.5, 0.0, "Backward-facing-step height was parsed incorrectly.");
}

void test_rejects_missing_backward_facing_step_parameter()
{
    const std::string content{make_mesh_dictionary(
        R"(format ascii;
class dictionary;
object meshDict;)",
        R"(type backwardFacingStep;
upstreamLength 1;
downstreamLength 4;
channelHeight 1;)",
        R"(cellType triangle;
size 0.2;)")};

    require_throws_with_message<std::runtime_error>(
        [&content]() { static_cast<void>(read_mesh_input(content)); }, "requires upstreamLength",
        "meshDict reader accepted a backward-facing step with a missing parameter.");
}

void test_rejects_invalid_backward_facing_step_parameters()
{
    const std::string zero_upstream{make_mesh_dictionary(
        R"(format ascii;
class dictionary;
object meshDict;)",
        R"(type backwardFacingStep;
upstreamLength 0;
downstreamLength 4;
channelHeight 1;
stepHeight 0.5;)",
        R"(cellType triangle;
size 0.2;)")};
    require_throws_with_message<std::runtime_error>(
        [&zero_upstream]() { static_cast<void>(read_mesh_input(zero_upstream)); }, "upstreamLength",
        "meshDict reader accepted a zero backward-facing-step upstream length.");

    const std::string oversized_step{make_mesh_dictionary(
        R"(format ascii;
class dictionary;
object meshDict;)",
        R"(type backwardFacingStep;
upstreamLength 1;
downstreamLength 4;
channelHeight 1;
stepHeight 1;)",
        R"(cellType triangle;
size 0.2;)")};
    require_throws_with_message<std::runtime_error>(
        [&oversized_step]() { static_cast<void>(read_mesh_input(oversized_step)); }, "less than channelHeight",
        "meshDict reader accepted a step height equal to the channel height.");
}

void test_rejects_geometry_specific_field_mismatch()
{
    const std::string rectangle_with_step_field{make_mesh_dictionary(
        R"(format ascii;
class dictionary;
object meshDict;)",
        R"(type rectangle;
length 5;
height 1;
stepHeight 0.5;)",
        R"(cellType triangle;
size 0.2;)")};
    require_throws_with_message<std::runtime_error>(
        [&rectangle_with_step_field]() { static_cast<void>(read_mesh_input(rectangle_with_step_field)); },
        "invalid for rectangle geometry", "meshDict reader accepted a step-specific rectangle field.");

    const std::string step_with_rectangle_field{make_mesh_dictionary(
        R"(format ascii;
class dictionary;
object meshDict;)",
        R"(type backwardFacingStep;
upstreamLength 1;
downstreamLength 4;
channelHeight 1;
stepHeight 0.5;
length 5;)",
        R"(cellType triangle;
size 0.2;)")};
    require_throws_with_message<std::runtime_error>(
        [&step_with_rectangle_field]() { static_cast<void>(read_mesh_input(step_with_rectangle_field)); },
        "invalid for backwardFacingStep geometry", "meshDict reader accepted a rectangle-specific step field.");
}

void test_rejects_duplicate_backward_facing_step_parameter()
{
    const std::string content{make_mesh_dictionary(
        R"(format ascii;
class dictionary;
object meshDict;)",
        R"(type backwardFacingStep;
upstreamLength 1;
upstreamLength 2;
downstreamLength 4;
channelHeight 1;
stepHeight 0.5;)",
        R"(cellType triangle;
size 0.2;)")};

    require_throws_with_message<std::runtime_error>(
        [&content]() { static_cast<void>(read_mesh_input(content)); }, "Duplicate geometry upstreamLength entry",
        "meshDict reader accepted a duplicate backward-facing-step parameter.");
}

void test_accepts_reordered_mesh_entries()
{
    const std::string content{make_mesh_dictionary(
        R"(version 2.0;
format ascii;
class dictionary;
object meshDict;)",
        R"(type rectangle;
length 5;
height 1;)",
        R"(size 0.125;
cellType quadrilateral;)")};

    const cfd::input::MeshInput input{read_mesh_input(content)};

    require_near(input.generation_options.mesh_size, 0.125, 0.0, "Reordered mesh size was parsed incorrectly.");
    require(input.generation_options.cell_type == cfd::CellType::Quadrilateral,
            "Reordered mesh cellType was parsed incorrectly.");
}

void test_accepts_reordered_fixed_value_entries()
{
    const std::string content{make_scalar_dictionary(
        R"(version 2.0;
format ascii;
class volScalarField;
object c;)",
        R"(inlet
{
    value uniform 1.5;
    type fixedValue;
})")};

    const cfd::input::ScalarFieldInput input{read_scalar_input(content)};
    const cfd::ScalarBoundaryCondition &condition{input.boundary_conditions.front().condition};

    require(condition.type == cfd::ScalarBoundaryConditionType::Dirichlet && condition.value == 1.5,
            "Reordered fixedValue entries were mapped incorrectly.");
}

void test_accepts_reordered_fixed_gradient_entries()
{
    const std::string content{make_scalar_dictionary(
        R"(version 2.0;
format ascii;
class volScalarField;
object c;)",
        R"(outlet
{
    gradient uniform -0.75;
    type fixedGradient;
})")};

    const cfd::input::ScalarFieldInput input{read_scalar_input(content)};
    const cfd::ScalarBoundaryCondition &condition{input.boundary_conditions.front().condition};

    require(condition.type == cfd::ScalarBoundaryConditionType::Neumann && condition.value == -0.75,
            "Reordered fixedGradient entries were mapped incorrectly.");
}

void test_rejects_duplicate_supported_key()
{
    const std::string content{make_mesh_dictionary(
        R"(version 2.0;
format ascii;
format ascii;
class dictionary;
object meshDict;)",
        R"(type rectangle;
length 5;
height 1;)",
        R"(cellType triangle;
size 0.2;)")};

    require_throws<std::runtime_error>([&content]() { static_cast<void>(read_mesh_input(content)); },
                                       "meshDict reader accepted a duplicate supported key.");
}

void test_rejects_missing_required_key()
{
    const std::string content{make_mesh_dictionary(
        R"(version 2.0;
class dictionary;
object meshDict;)",
        R"(type rectangle;
length 5;
height 1;)",
        R"(cellType triangle;
size 0.2;)")};

    require_throws<std::runtime_error>([&content]() { static_cast<void>(read_mesh_input(content)); },
                                       "meshDict reader accepted a missing required key.");
}

void test_rejects_unknown_key()
{
    const std::string content{make_mesh_dictionary(
        R"(version 2.0;
format ascii;
class dictionary;
object meshDict;)",
        R"(type rectangle;
length 5;
height 1;)",
        R"(cellType triangle;
algorithm automatic;
size 0.2;)")};

    require_throws<std::runtime_error>([&content]() { static_cast<void>(read_mesh_input(content)); },
                                       "meshDict reader accepted an unknown key.");
}

void test_reads_scalar_field_and_maps_supported_conditions()
{
    constexpr std::string_view content{R"(
FoamFile
{
    version 2.0;
    format ascii;
    class volScalarField;
    object c;
}
dimensions [0 0 0 0 0 0 0];
internalField uniform -1.25e+2;
boundaryField
{
    inlet
    {
        type fixedValue;
        value uniform 1;
    }
    wall
    {
        type zeroGradient;
    }
    outlet
    {
        type fixedGradient;
        gradient uniform -2.5e-1;
    }
}
)"};

    const cfd::input::ScalarFieldInput input{read_scalar_input(content)};

    require(input.object_name == "c", "Scalar field object name was not retained.");
    require(input.dimensions == std::array<double, 7>{}, "Dimensionless scalar-field dimensions were not retained.");
    require_near(input.internal_value, -125.0, 0.0, "Scalar internalField was parsed incorrectly.");
    require(input.boundary_conditions.size() == 3, "Scalar field has an incorrect boundary-condition count.");

    const cfd::ScalarBoundaryCondition &inlet{find_named_condition(input, "inlet").condition};
    const cfd::ScalarBoundaryCondition &wall{find_named_condition(input, "wall").condition};
    const cfd::ScalarBoundaryCondition &outlet{find_named_condition(input, "outlet").condition};

    require(inlet.type == cfd::ScalarBoundaryConditionType::Dirichlet && inlet.value == 1.0,
            "fixedValue was not mapped to the expected Dirichlet condition.");
    require(wall.type == cfd::ScalarBoundaryConditionType::Neumann && wall.value == 0.0,
            "zeroGradient was not mapped to the expected zero Neumann condition.");
    require(outlet.type == cfd::ScalarBoundaryConditionType::Neumann && outlet.value == -0.25,
            "fixedGradient was not mapped to the expected Neumann condition.");
}

void test_preserves_nonzero_physical_dimensions()
{
    constexpr std::string_view content{R"(
FoamFile
{
    version 2.0;
    format ascii;
    class volScalarField;
    object p;
}
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 0;
boundaryField {}
)"};

    const cfd::input::ScalarFieldInput input{read_scalar_input(content)};
    constexpr std::array<double, 7> expected_dimensions{1.0, -1.0, -2.0, 0.0, 0.0, 0.0, 0.0};

    require(input.dimensions == expected_dimensions, "Nonzero scalar-field dimensions were not retained.");
}

void test_rejects_malformed_dimension_list()
{
    constexpr std::string_view content{R"(
FoamFile
{
    format ascii;
    class volScalarField;
    object c;
}
dimensions [0 1 invalid 0 0 0 0];
internalField uniform 0;
boundaryField {}
)"};

    require_throws<std::runtime_error>([content]() { static_cast<void>(read_scalar_input(content)); },
                                       "Scalar reader accepted a malformed dimension list.");
}

void test_requires_exactly_seven_dimension_exponents()
{
    constexpr std::string_view too_few{R"(
FoamFile
{
    format ascii;
    class volScalarField;
    object c;
}
dimensions [0 0 0 0 0 0];
internalField uniform 0;
boundaryField {}
)"};
    constexpr std::string_view too_many{R"(
FoamFile
{
    format ascii;
    class volScalarField;
    object c;
}
dimensions [0 0 0 0 0 0 0 0];
internalField uniform 0;
boundaryField {}
)"};

    require_throws<std::runtime_error>([too_few]() { static_cast<void>(read_scalar_input(too_few)); },
                                       "Scalar reader accepted fewer than seven dimension exponents.");
    require_throws<std::runtime_error>([too_many]() { static_cast<void>(read_scalar_input(too_many)); },
                                       "Scalar reader accepted more than seven dimension exponents.");
}

void test_accepts_line_and_block_comments()
{
    constexpr std::string_view content{R"(
// Header comment
FoamFile
{
    version 2.0; /* inline block comment */
    format ascii;
    class volScalarField;
    object c;
}
dimensions [0 0 0 0 0 0 0];
internalField /* distribution */ uniform 0;
boundaryField
{
    wall
    {
        // Homogeneous outward-normal derivative.
        type zeroGradient;
    }
}
)"};

    const cfd::input::ScalarFieldInput input{read_scalar_input(content)};

    require(input.boundary_conditions.size() == 1, "Comments changed the parsed boundary-condition count.");
    require(input.boundary_conditions.front().condition.type == cfd::ScalarBoundaryConditionType::Neumann,
            "Comments changed the parsed boundary-condition type.");
}

void test_resolves_boundaries_independently_of_input_order()
{
    cfd::Mesh mesh{make_named_boundary_mesh()};
    const cfd::input::ScalarFieldInput field_input{
        .object_name = "c",
        .internal_value = 0.0,
        .boundary_conditions =
            {
                {"outlet", {cfd::ScalarBoundaryConditionType::Dirichlet, 0.0}},
                {"inlet", {cfd::ScalarBoundaryConditionType::Dirichlet, 1.0}},
                {"wall", {cfd::ScalarBoundaryConditionType::Neumann, 0.0}},
            },
    };

    const cfd::ScalarBoundaryConditions conditions{cfd::input::resolve_boundary_conditions(mesh, field_input)};

    require(conditions[0].type == cfd::ScalarBoundaryConditionType::Neumann,
            "Named wall condition was not assigned to the wall BoundaryId.");
    require(conditions[1].type == cfd::ScalarBoundaryConditionType::Dirichlet && conditions[1].value == 0.0,
            "Named outlet condition was not assigned to the outlet BoundaryId.");
    require(conditions[2].type == cfd::ScalarBoundaryConditionType::Dirichlet && conditions[2].value == 1.0,
            "Named inlet condition was not assigned to the inlet BoundaryId.");
}

void test_rejects_unknown_boundary_name()
{
    cfd::Mesh mesh{make_named_boundary_mesh()};
    const cfd::input::ScalarFieldInput field_input{
        .object_name = "c",
        .boundary_conditions =
            {
                {"wall", {cfd::ScalarBoundaryConditionType::Neumann, 0.0}},
                {"outlet", {cfd::ScalarBoundaryConditionType::Dirichlet, 0.0}},
                {"farfield", {cfd::ScalarBoundaryConditionType::Dirichlet, 1.0}},
            },
    };

    require_throws<std::invalid_argument>(
        [&mesh, &field_input]() { static_cast<void>(cfd::input::resolve_boundary_conditions(mesh, field_input)); },
        "Boundary resolution accepted an unknown boundary name.");
}

void test_rejects_duplicate_boundary_name()
{
    cfd::Mesh mesh{make_named_boundary_mesh()};
    const cfd::input::ScalarFieldInput field_input{
        .object_name = "c",
        .boundary_conditions =
            {
                {"wall", {cfd::ScalarBoundaryConditionType::Neumann, 0.0}},
                {"outlet", {cfd::ScalarBoundaryConditionType::Dirichlet, 0.0}},
                {"inlet", {cfd::ScalarBoundaryConditionType::Dirichlet, 1.0}},
                {"wall", {cfd::ScalarBoundaryConditionType::Dirichlet, 2.0}},
            },
    };

    require_throws<std::invalid_argument>(
        [&mesh, &field_input]() { static_cast<void>(cfd::input::resolve_boundary_conditions(mesh, field_input)); },
        "Boundary resolution accepted a duplicate boundary name.");
}

void test_rejects_missing_boundary_condition()
{
    cfd::Mesh mesh{make_named_boundary_mesh()};
    const cfd::input::ScalarFieldInput field_input{
        .object_name = "c",
        .boundary_conditions =
            {
                {"wall", {cfd::ScalarBoundaryConditionType::Neumann, 0.0}},
                {"inlet", {cfd::ScalarBoundaryConditionType::Dirichlet, 1.0}},
            },
    };

    require_throws<std::invalid_argument>(
        [&mesh, &field_input]() { static_cast<void>(cfd::input::resolve_boundary_conditions(mesh, field_input)); },
        "Boundary resolution accepted a missing boundary condition.");
}

void test_rejects_malformed_syntax_with_file_and_line()
{
    constexpr std::string_view content{R"(FoamFile
{
    version 2.0;
    format ascii;
    class volScalarField;
    object c;
}
dimensions [0 0 0 0 0 0 0];
internalField uniform 0
boundaryField {}
)"};

    const TemporaryDirectory temporary_directory;
    const std::filesystem::path file_path{temporary_directory.path() / "malformed_c"};
    write_text_file(file_path, content);

    require_throws_with_message<std::runtime_error>(
        [&file_path]() { static_cast<void>(cfd::input::read_scalar_field(file_path)); },
        file_path.string() + ":10:", "Malformed scalar syntax did not report its file and line.");
}

void test_rejects_unsupported_boundary_condition_type()
{
    constexpr std::string_view content{R"(
FoamFile
{
    version 2.0;
    format ascii;
    class volScalarField;
    object c;
}
dimensions [0 0 0 0 0 0 0];
internalField uniform 0;
boundaryField
{
    wall
    {
        type mixed;
    }
}
)"};

    require_throws<std::runtime_error>([content]() { static_cast<void>(read_scalar_input(content)); },
                                       "Scalar reader accepted an unsupported boundary-condition type.");
}

void test_rejects_nonuniform_scalar_field()
{
    constexpr std::string_view content{R"(
FoamFile
{
    version 2.0;
    format ascii;
    class volScalarField;
    object c;
}
dimensions [0 0 0 0 0 0 0];
internalField nonuniform 0;
boundaryField {}
)"};

    require_throws_with_message<std::runtime_error>([content]() { static_cast<void>(read_scalar_input(content)); },
                                                    "Nonuniform",
                                                    "Scalar reader accepted a nonuniform internal field.");
}

void test_rejects_non_positive_mesh_input()
{
    constexpr std::string_view content{R"(
FoamFile
{
    version 2.0;
    format ascii;
    class dictionary;
    object meshDict;
}
geometry
{
    type rectangle;
    length 0;
    height 1;
}
mesh
{
    cellType triangle;
    size 0.2;
}
)"};

    require_throws<std::runtime_error>([content]() { static_cast<void>(read_mesh_input(content)); },
                                       "meshDict reader accepted a non-positive rectangle dimension.");
}

} // namespace

int main()
{
    int failure_count{};

    failure_count += cfd::test::run_test("read case initialization", test_reads_initialization_modes_and_target);
    failure_count += cfd::test::run_test("reject invalid case initialization", test_rejects_invalid_initialization);

    failure_count += cfd::test::run_test("default missing controlDict live convergence",
                                         test_missing_control_dict_enables_live_convergence);
    failure_count += cfd::test::run_test("default controlDict live convergence",
                                         test_control_dict_without_monitoring_enables_live_convergence);
    failure_count += cfd::test::run_test("default empty monitoring live convergence",
                                         test_monitoring_without_live_convergence_enables_it);
    failure_count += cfd::test::run_test("read enabled live convergence", test_reads_enabled_live_convergence);
    failure_count += cfd::test::run_test("read disabled live convergence", test_reads_disabled_live_convergence);
    failure_count += cfd::test::run_test("ignore controlDict comments", test_control_dict_comments_are_ignored);
    failure_count += cfd::test::run_test("reject duplicate monitoring", test_rejects_duplicate_monitoring_dictionary);
    failure_count +=
        cfd::test::run_test("reject duplicate live convergence", test_rejects_duplicate_live_convergence_entry);
    failure_count +=
        cfd::test::run_test("reject invalid live convergence boolean", test_rejects_invalid_live_convergence_boolean);
    failure_count += cfd::test::run_test("reject missing live convergence semicolon",
                                         test_rejects_missing_live_convergence_semicolon);
    failure_count +=
        cfd::test::run_test("reject malformed controlDict braces", test_rejects_malformed_control_dict_braces);
    failure_count += cfd::test::run_test("read valid quadrilateral meshDict", test_reads_valid_quadrilateral_mesh_dict);
    failure_count += cfd::test::run_test("read triangle meshDict", test_reads_triangle_mesh_dict);
    failure_count += cfd::test::run_test("read disabled automatic meshing", test_reads_disabled_automatic_meshing);
    failure_count += cfd::test::run_test("read automatic meshing overrides", test_reads_automatic_meshing_overrides);
    failure_count +=
        cfd::test::run_test("reject invalid automatic meshing options", test_rejects_invalid_automatic_meshing_options);
    failure_count += cfd::test::run_test("reject duplicate automatic meshing option",
                                         test_rejects_duplicate_automatic_meshing_option);
    failure_count += cfd::test::run_test("reject step refinement options for rectangle",
                                         test_rejects_step_refinement_options_for_rectangle);
    failure_count += cfd::test::run_test("accept reordered FoamFile entries", test_accepts_reordered_foam_file_entries);
    failure_count +=
        cfd::test::run_test("accept omitted optional FoamFile version", test_accepts_omitted_optional_version);
    failure_count += cfd::test::run_test("accept optional FoamFile location", test_accepts_optional_location);
    failure_count += cfd::test::run_test("accept reordered geometry entries", test_accepts_reordered_geometry_entries);
    failure_count +=
        cfd::test::run_test("read backward-facing-step geometry", test_reads_backward_facing_step_geometry);
    failure_count += cfd::test::run_test("reject missing backward-facing-step parameter",
                                         test_rejects_missing_backward_facing_step_parameter);
    failure_count += cfd::test::run_test("reject invalid backward-facing-step parameters",
                                         test_rejects_invalid_backward_facing_step_parameters);
    failure_count +=
        cfd::test::run_test("reject geometry-specific field mismatch", test_rejects_geometry_specific_field_mismatch);
    failure_count += cfd::test::run_test("reject duplicate backward-facing-step parameter",
                                         test_rejects_duplicate_backward_facing_step_parameter);
    failure_count += cfd::test::run_test("accept reordered mesh entries", test_accepts_reordered_mesh_entries);
    failure_count +=
        cfd::test::run_test("accept reordered fixedValue entries", test_accepts_reordered_fixed_value_entries);
    failure_count +=
        cfd::test::run_test("accept reordered fixedGradient entries", test_accepts_reordered_fixed_gradient_entries);
    failure_count += cfd::test::run_test("reject duplicate supported key", test_rejects_duplicate_supported_key);
    failure_count += cfd::test::run_test("reject missing required key", test_rejects_missing_required_key);
    failure_count += cfd::test::run_test("reject unknown key", test_rejects_unknown_key);
    failure_count += cfd::test::run_test("read scalar field and map supported conditions",
                                         test_reads_scalar_field_and_maps_supported_conditions);
    failure_count +=
        cfd::test::run_test("preserve nonzero physical dimensions", test_preserves_nonzero_physical_dimensions);
    failure_count += cfd::test::run_test("reject malformed dimension list", test_rejects_malformed_dimension_list);
    failure_count += cfd::test::run_test("require exactly seven dimension exponents",
                                         test_requires_exactly_seven_dimension_exponents);
    failure_count += cfd::test::run_test("accept line and block comments", test_accepts_line_and_block_comments);
    failure_count += cfd::test::run_test("resolve boundary names independently of input order",
                                         test_resolves_boundaries_independently_of_input_order);
    failure_count += cfd::test::run_test("reject unknown boundary name", test_rejects_unknown_boundary_name);
    failure_count += cfd::test::run_test("reject duplicate boundary name", test_rejects_duplicate_boundary_name);
    failure_count += cfd::test::run_test("reject missing boundary condition", test_rejects_missing_boundary_condition);
    failure_count +=
        cfd::test::run_test("report malformed syntax file and line", test_rejects_malformed_syntax_with_file_and_line);
    failure_count += cfd::test::run_test("reject unsupported scalar boundary condition",
                                         test_rejects_unsupported_boundary_condition_type);
    failure_count += cfd::test::run_test("reject nonuniform scalar field", test_rejects_nonuniform_scalar_field);
    failure_count += cfd::test::run_test("reject non-positive mesh input", test_rejects_non_positive_mesh_input);

    return cfd::test::finish_tests(failure_count, "OpenFOAMCaseReader");
}
