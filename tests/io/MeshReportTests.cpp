#include "cfd/io/MeshReport.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "cfd/mesh/MeshStatistics.hpp"
#include "cfd/meshing/RawMeshData.hpp"

#include "../support/MeshFixtures.hpp"
#include "../support/TestUtils.hpp"

#include <chrono>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <string>
#include <utility>

namespace
{

using cfd::test::make_single_triangle_raw_mesh;
using cfd::test::make_two_triangle_raw_mesh;
using cfd::test::require;
using cfd::test::require_contains;

void test_single_triangle_mesh_report()
{
    cfd::RawMeshData raw_mesh{make_single_triangle_raw_mesh()};
    cfd::MeshBuildResult build_result{cfd::build_mesh(std::move(raw_mesh))};

    const cfd::MeshStatistics statistics{cfd::compute_mesh_statistics(build_result.mesh)};

    const cfd::MeshBuildTimings timings{
        .topology = std::chrono::duration<double, std::milli>{1.25},
        .geometry = std::chrono::duration<double, std::milli>{2.50},
    };

    std::ostringstream output;

    // Give the caller's stream a non-default formatting state so the test can
    // detect whether write_mesh_report() modifies flags or precision.
    output << std::scientific << std::setprecision(7);

    const auto original_flags{output.flags()};
    const auto original_precision{output.precision()};

    cfd::write_mesh_report(output, build_result.mesh, statistics, timings);

    require(output.flags() == original_flags, "Mesh report modified the output stream formatting flags.");
    require(output.precision() == original_precision, "Mesh report modified the output stream precision.");

    const std::string report{output.str()};

    require_contains(report, "[Mesh topology]", "Mesh report does not contain the topology section.");
    require_contains(report, "Faces             : 3", "Mesh report contains an incorrect face count.");
    require_contains(report, "Internal         : 0", "Mesh report contains an incorrect internal-face count.");
    require_contains(report, "Boundary         : 3", "Mesh report contains an incorrect boundary-face count.");
    require_contains(report, "1.25 ms", "Mesh report contains an incorrect topology timing.");

    require_contains(report, "[Mesh geometry]", "Mesh report does not contain the geometry section.");
    require_contains(report, "Total area        : 0.5000 m^2", "Mesh report contains an incorrect total area.");
    require_contains(report, "2.50 ms", "Mesh report contains an incorrect geometry timing.");

    require_contains(report, "Cell area", "Mesh report does not contain cell-area statistics.");
    require_contains(report, "Cell size", "Mesh report does not contain cell-size statistics.");
    require_contains(report, "Face length", "Mesh report does not contain face-length statistics.");
    require_contains(report, "Internal non-orth.",
                     "Mesh report does not contain internal-face non-orthogonality statistics.");
    require_contains(report, "Neighbor size ratio",
                     "Mesh report does not contain neighboring-cell size-ratio statistics.");
    require_contains(report, "Cell quality", "Mesh report does not contain cell-quality statistics.");
    require_contains(report, "Worst cell        : cell 0", "Mesh report contains an incorrect worst-quality cell.");
}

void test_reports_maximum_neighbor_size_ratio_location()
{
    cfd::RawMeshData raw_mesh{make_two_triangle_raw_mesh()};
    cfd::MeshBuildResult build_result{cfd::build_mesh(std::move(raw_mesh))};
    const cfd::Mesh &mesh{build_result.mesh};
    const cfd::MeshStatistics statistics{cfd::compute_mesh_statistics(mesh)};
    const cfd::Index face_id{statistics.maximum_neighbor_cell_size_ratio_face_id};
    require(face_id != cfd::invalid_index, "Two-cell mesh has no maximum neighboring-size-ratio face.");
    const cfd::FaceAdjacency &adjacency{mesh.face_adjacencies()[face_id]};

    std::ostringstream output;
    cfd::write_mesh_report(output, mesh, statistics, {});
    const std::string report{output.str()};

    require_contains(report, "Max size-ratio face: face " + std::to_string(face_id),
                     "Mesh report does not identify the maximum neighboring-size-ratio face.");
    require_contains(report,
                     "Owner / neighbor : cell " + std::to_string(adjacency.owner) + " / cell " +
                         std::to_string(adjacency.neighbor),
                     "Mesh report does not identify the cells adjacent to the maximum size-ratio face.");
    require_contains(report, "Ratio            : 1",
                     "Mesh report does not show the maximum neighboring-cell size ratio.");
    require_contains(report, "Face center      : (0.5, 0.5) m",
                     "Mesh report does not locate the maximum neighboring-size-ratio face center.");
}

void test_thin_triangle_aspect_and_quality_distribution()
{
    auto raw{make_single_triangle_raw_mesh()};
    raw.nodes[2] = {0.5, 0.001};
    const auto built{cfd::build_mesh(std::move(raw))};
    const auto statistics{cfd::compute_mesh_statistics(built.mesh)};
    cfd::test::require_near(statistics.cell_aspect_ratios.maximum, 1000.0, 1e-9,
                            "Aspect diagnostic missed a thin triangle.");
    require(statistics.triangle_cell_count == 1 && statistics.quadrilateral_cell_count == 0,
            "Incorrect diagnostic topology counts.");
    require(statistics.quality_histogram.at(0) == 1, "Thin triangle is missing from the low-quality bin.");
    require(std::isfinite(statistics.finite_volume_face_skewness.maximum), "Skewness diagnostic is not finite.");
}

} // namespace

int main()
{
    int failure_count{};

    failure_count += cfd::test::run_test("single triangle mesh report", test_single_triangle_mesh_report);
    failure_count +=
        cfd::test::run_test("maximum neighbor size-ratio location", test_reports_maximum_neighbor_size_ratio_location);
    failure_count +=
        cfd::test::run_test("thin triangle aspect/distribution", test_thin_triangle_aspect_and_quality_distribution);

    return cfd::test::finish_tests(failure_count, "mesh report");
}
