#include "cfd/incompressible/solvers/IncompressibleSimpleSolver.hpp"

#include "cfd/field/CellScalarField.hpp"
#include "cfd/field/CellVelocityField.hpp"
#include "cfd/field/FaceFluxField.hpp"
#include "cfd/field/ScalarBoundaryConditions.hpp"
#include "cfd/incompressible/boundary/PressureCorrectionBoundaryConditions.hpp"
#include "cfd/math/Vector2.hpp"
#include "cfd/mesh/Boundary.hpp"
#include "cfd/mesh/Cell.hpp"
#include "cfd/mesh/Mesh.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "cfd/mesh/Types.hpp"
#include "cfd/meshing/RawMeshData.hpp"

#include "../support/TestUtils.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace
{

using cfd::test::require;
using cfd::test::require_near;
using cfd::test::require_throws;
using cfd::test::require_throws_with_message;
using cfd::test::test_tolerance;

constexpr cfd::BoundaryId bottom_boundary_id{0};
constexpr cfd::BoundaryId right_boundary_id{1};
constexpr cfd::BoundaryId top_boundary_id{2};
constexpr cfd::BoundaryId left_boundary_id{3};

static_assert(!std::is_copy_constructible_v<cfd::IncompressibleSimpleSolver>);
static_assert(!std::is_copy_assignable_v<cfd::IncompressibleSimpleSolver>);
static_assert(!std::is_move_constructible_v<cfd::IncompressibleSimpleSolver>);
static_assert(!std::is_move_assignable_v<cfd::IncompressibleSimpleSolver>);
static_assert(std::is_trivially_copyable_v<cfd::SimpleTimingBreakdown>);

[[nodiscard]]
cfd::RawMeshData make_channel_raw_mesh(const cfd::Index x_cell_count, const cfd::Index y_cell_count,
                                       const double length = 2.0, const double height = 1.0)
{
    cfd::RawMeshData raw_mesh;
    const cfd::Index x_node_count{x_cell_count + 1};
    const cfd::Index y_node_count{y_cell_count + 1};
    raw_mesh.nodes.reserve(x_node_count * y_node_count);
    for (cfd::Index j = 0; j < y_node_count; ++j)
    {
        for (cfd::Index i = 0; i < x_node_count; ++i)
        {
            raw_mesh.nodes.push_back({length * static_cast<double>(i) / static_cast<double>(x_cell_count),
                                      height * static_cast<double>(j) / static_cast<double>(y_cell_count)});
        }
    }

    raw_mesh.cell_types.reserve(x_cell_count * y_cell_count);
    raw_mesh.cell_nodes.reserve(4 * x_cell_count * y_cell_count);
    raw_mesh.cell_node_offsets.reserve(x_cell_count * y_cell_count + 1);
    raw_mesh.cell_node_offsets.push_back(0);
    for (cfd::Index j = 0; j < y_cell_count; ++j)
    {
        for (cfd::Index i = 0; i < x_cell_count; ++i)
        {
            const cfd::Index lower_left{j * x_node_count + i};
            raw_mesh.cell_types.push_back(cfd::CellType::Quadrilateral);
            raw_mesh.cell_nodes.insert(
                raw_mesh.cell_nodes.end(),
                {lower_left, lower_left + 1, lower_left + x_node_count + 1, lower_left + x_node_count});
            raw_mesh.cell_node_offsets.push_back(raw_mesh.cell_nodes.size());
        }
    }

    raw_mesh.boundary_groups = {
        {bottom_boundary_id, "bottom"},
        {right_boundary_id, "right"},
        {top_boundary_id, "top"},
        {left_boundary_id, "left"},
    };
    for (cfd::Index i = 0; i < x_cell_count; ++i)
    {
        raw_mesh.boundary_edges.push_back({{i, i + 1}, bottom_boundary_id});
    }
    for (cfd::Index j = 0; j < y_cell_count; ++j)
    {
        const cfd::Index lower_right{j * x_node_count + x_cell_count};
        raw_mesh.boundary_edges.push_back({{lower_right, lower_right + x_node_count}, right_boundary_id});
    }
    const cfd::Index top_row{y_cell_count * x_node_count};
    for (cfd::Index i = x_cell_count; i > 0; --i)
    {
        raw_mesh.boundary_edges.push_back({{top_row + i, top_row + i - 1}, top_boundary_id});
    }
    for (cfd::Index j = y_cell_count; j > 0; --j)
    {
        raw_mesh.boundary_edges.push_back({{j * x_node_count, (j - 1) * x_node_count}, left_boundary_id});
    }
    return raw_mesh;
}

[[nodiscard]]
cfd::RawMeshData make_disconnected_two_cell_raw_mesh()
{
    constexpr cfd::BoundaryId wall_boundary_id{0};

    cfd::RawMeshData raw_mesh;
    raw_mesh.nodes = {
        {0.0, 0.0}, {1.0, 0.0}, {1.0, 1.0}, {0.0, 1.0}, {2.0, 0.0}, {3.0, 0.0}, {3.0, 1.0}, {2.0, 1.0},
    };
    raw_mesh.cell_types = {
        cfd::CellType::Quadrilateral,
        cfd::CellType::Quadrilateral,
    };
    raw_mesh.cell_nodes = {
        0, 1, 2, 3, 4, 5, 6, 7,
    };
    raw_mesh.cell_node_offsets = {0, 4, 8};
    raw_mesh.boundary_groups = {{wall_boundary_id, "wall"}};
    raw_mesh.boundary_edges = {
        {{0, 1}, wall_boundary_id}, {{1, 2}, wall_boundary_id}, {{2, 3}, wall_boundary_id}, {{3, 0}, wall_boundary_id},
        {{4, 5}, wall_boundary_id}, {{5, 6}, wall_boundary_id}, {{6, 7}, wall_boundary_id}, {{7, 4}, wall_boundary_id},
    };
    return raw_mesh;
}

[[nodiscard]]
cfd::ScalarBoundaryConditions uniform_scalar_conditions(const cfd::Mesh &mesh,
                                                        const cfd::ScalarBoundaryConditionType type,
                                                        const double value = 0.0)
{
    return {mesh.boundary_groups().size(),
            std::vector<cfd::ScalarBoundaryCondition>(mesh.boundary_groups().size(), {type, value})};
}

[[nodiscard]]
cfd::PressureCorrectionBoundaryConditions uniform_pressure_correction_conditions(
    const cfd::Mesh &mesh, const cfd::PressureCorrectionBoundaryConditionType type)
{
    return {mesh.boundary_groups().size(),
            std::vector<cfd::PressureCorrectionBoundaryConditionType>(mesh.boundary_groups().size(), type)};
}

[[nodiscard]]
cfd::ScalarBoundaryConditions channel_velocity_conditions(const cfd::Mesh &mesh, const double wall_value = 0.0)
{
    return {mesh.boundary_groups().size(),
            {
                {cfd::ScalarBoundaryConditionType::Dirichlet, wall_value},
                {cfd::ScalarBoundaryConditionType::Neumann, 0.0},
                {cfd::ScalarBoundaryConditionType::Dirichlet, wall_value},
                {cfd::ScalarBoundaryConditionType::Neumann, 0.0},
            }};
}

[[nodiscard]]
cfd::ScalarBoundaryConditions channel_pressure_conditions(const cfd::Mesh &mesh, const double inlet_pressure,
                                                          const double outlet_pressure)
{
    return {mesh.boundary_groups().size(),
            {
                {cfd::ScalarBoundaryConditionType::Neumann, 0.0},
                {cfd::ScalarBoundaryConditionType::Dirichlet, outlet_pressure},
                {cfd::ScalarBoundaryConditionType::Neumann, 0.0},
                {cfd::ScalarBoundaryConditionType::Dirichlet, inlet_pressure},
            }};
}

[[nodiscard]]
cfd::PressureCorrectionBoundaryConditions channel_pressure_correction_conditions(const cfd::Mesh &mesh)
{
    return {mesh.boundary_groups().size(),
            {
                cfd::PressureCorrectionBoundaryConditionType::FixedMassFlux,
                cfd::PressureCorrectionBoundaryConditionType::FixedPressure,
                cfd::PressureCorrectionBoundaryConditionType::FixedMassFlux,
                cfd::PressureCorrectionBoundaryConditionType::FixedPressure,
            }};
}

[[nodiscard]]
cfd::IncompressibleSimpleOptions test_options()
{
    return {
        .maximum_iterations = 200,
        .momentum_relaxation_factor = 1.0,
        .pressure_relaxation_factor = 0.3,
        .velocity_relative_tolerance = 1.0e-9,
        .continuity_relative_tolerance = 1.0e-10,
        .momentum_linear_solver = {.relative_tolerance = 1.0e-12, .maximum_iterations = 1000},
        .pressure_correction_linear_solver = {.relative_tolerance = 1.0e-12, .maximum_iterations = 1000},
    };
}

void test_constructor_and_options_validation()
{
    require(cfd::IncompressibleSimpleOptions{}.rhie_chow_flux_relaxation_factor == 1.0,
            "SIMPLE changed the default unrelaxed Rhie-Chow flux path.");
    cfd::MeshBuildResult build_result{cfd::build_mesh(make_channel_raw_mesh(2, 2))};
    const cfd::Mesh &mesh{build_result.mesh};
    require_throws<std::invalid_argument>(
        [&]() { cfd::IncompressibleSimpleSolver solver{mesh, 0.0, 0.1, cfd::ScalarConvectionScheme::Linear}; },
        "SIMPLE accepted zero density.");
    require_throws<std::invalid_argument>(
        [&]() { cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 0.0, cfd::ScalarConvectionScheme::Linear}; },
        "SIMPLE accepted zero dynamic viscosity.");

    cfd::IncompressibleSimpleOptions options{test_options()};
    options.maximum_iterations = 0;
    require_throws<std::invalid_argument>(
        [&]() { cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 0.1, cfd::ScalarConvectionScheme::Linear, options}; },
        "SIMPLE accepted zero outer iterations.");
    options = test_options();
    options.momentum_relaxation_factor = 0.7;
    const cfd::IncompressibleSimpleSolver momentum_relaxed_solver{mesh, 1.0, 0.1, cfd::ScalarConvectionScheme::Linear,
                                                                  options};
    static_cast<void>(momentum_relaxed_solver);

    for (const double invalid_factor :
         {0.0, -1.0, 1.1, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity(),
          -std::numeric_limits<double>::infinity()})
    {
        options = test_options();
        options.momentum_relaxation_factor = invalid_factor;
        require_throws<std::invalid_argument>(
            [&]() {
                cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 0.1, cfd::ScalarConvectionScheme::Linear, options};
            },
            "SIMPLE accepted an invalid momentum relaxation factor.");

        options = test_options();
        options.pressure_relaxation_factor = invalid_factor;
        require_throws<std::invalid_argument>(
            [&]() {
                cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 0.1, cfd::ScalarConvectionScheme::Linear, options};
            },
            "SIMPLE accepted an invalid pressure relaxation factor.");

        options = test_options();
        options.rhie_chow_flux_relaxation_factor = invalid_factor;
        require_throws<std::invalid_argument>(
            [&]() {
                cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 0.1, cfd::ScalarConvectionScheme::Linear, options};
            },
            "SIMPLE accepted an invalid Rhie-Chow flux relaxation factor.");
    }
    for (const double invalid_tolerance :
         {0.0, -1.0, 1.0, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()})
    {
        options = test_options();
        options.velocity_relative_tolerance = invalid_tolerance;
        require_throws<std::invalid_argument>(
            [&]() {
                cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 0.1, cfd::ScalarConvectionScheme::Linear, options};
            },
            "SIMPLE accepted an invalid velocity tolerance.");
        options = test_options();
        options.continuity_relative_tolerance = invalid_tolerance;
        require_throws<std::invalid_argument>(
            [&]() {
                cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 0.1, cfd::ScalarConvectionScheme::Linear, options};
            },
            "SIMPLE accepted an invalid continuity tolerance.");
        options = test_options();
        options.rhie_chow_flux_relative_tolerance = invalid_tolerance;
        require_throws<std::invalid_argument>(
            [&]() {
                cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 0.1, cfd::ScalarConvectionScheme::Linear, options};
            },
            "SIMPLE accepted an invalid Rhie-Chow flux relative tolerance.");
    }
    for (const double invalid_absolute_tolerance :
         {-1.0, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity(),
          -std::numeric_limits<double>::infinity()})
    {
        options = test_options();
        options.momentum_absolute_tolerance = invalid_absolute_tolerance;
        require_throws_with_message<std::invalid_argument>(
            [&]() {
                cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 0.1, cfd::ScalarConvectionScheme::Linear, options};
            },
            "momentum absolute tolerance", "SIMPLE accepted an invalid momentum absolute tolerance.");
    }
    for (const double absolute_tolerance : std::array{0.0, 1.0e-12, 2.0})
    {
        options = test_options();
        options.momentum_absolute_tolerance = absolute_tolerance;
        const cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 0.1, cfd::ScalarConvectionScheme::Linear, options};
        static_cast<void>(solver);
    }
}

void test_rejects_disconnected_cell_domain()
{
    cfd::MeshBuildResult build_result{cfd::build_mesh(make_disconnected_two_cell_raw_mesh())};
    const cfd::Mesh &mesh{build_result.mesh};

    require(mesh.cell_count() == 2, "Disconnected SIMPLE fixture did not build both valid cells.");
    require_throws_with_message<std::invalid_argument>(
        [&mesh]() {
            const cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 0.1, cfd::ScalarConvectionScheme::Linear,
                                                         test_options()};
        },
        "single connected cell domain", "SIMPLE accepted a disconnected cell domain.");
}

void test_pressure_boundary_semantic_consistency()
{
    cfd::MeshBuildResult build_result{cfd::build_mesh(make_channel_raw_mesh(2, 2))};
    const cfd::Mesh &mesh{build_result.mesh};
    const cfd::ScalarBoundaryConditions velocity_conditions{
        uniform_scalar_conditions(mesh, cfd::ScalarBoundaryConditionType::Dirichlet)};
    cfd::CellVelocityField velocity{mesh.cell_count()};
    cfd::CellScalarField pressure{mesh.cell_count()};
    cfd::FaceFluxField mass_flux{mesh.face_count()};

    {
        const cfd::ScalarBoundaryConditions pressure_conditions{
            uniform_scalar_conditions(mesh, cfd::ScalarBoundaryConditionType::Neumann)};
        const cfd::PressureCorrectionBoundaryConditions pressure_correction_conditions{
            uniform_pressure_correction_conditions(mesh, cfd::PressureCorrectionBoundaryConditionType::FixedPressure)};
        cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 0.1, cfd::ScalarConvectionScheme::Linear, test_options()};
        require_throws<std::invalid_argument>(
            [&]() {
                static_cast<void>(solver.solve(velocity_conditions, velocity_conditions, pressure_conditions,
                                               pressure_correction_conditions, velocity, pressure, mass_flux));
            },
            "SIMPLE accepted FixedPressure with physical pressure Neumann data.");
    }
    {
        const cfd::ScalarBoundaryConditions pressure_conditions{
            uniform_scalar_conditions(mesh, cfd::ScalarBoundaryConditionType::Dirichlet)};
        const cfd::PressureCorrectionBoundaryConditions pressure_correction_conditions{
            uniform_pressure_correction_conditions(mesh, cfd::PressureCorrectionBoundaryConditionType::FixedMassFlux)};
        cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 0.1, cfd::ScalarConvectionScheme::Linear, test_options()};
        require_throws<std::invalid_argument>(
            [&]() {
                static_cast<void>(solver.solve(velocity_conditions, velocity_conditions, pressure_conditions,
                                               pressure_correction_conditions, velocity, pressure, mass_flux));
            },
            "SIMPLE accepted FixedMassFlux with physical pressure Dirichlet data.");
    }
}

[[nodiscard]]
cfd::RawMeshData make_boundary_compatibility_raw_mesh(const bool rotated)
{
    cfd::RawMeshData raw{make_channel_raw_mesh(1, 1, 1.0, 1.0)};
    if (rotated)
    {
        for (cfd::Node &node : raw.nodes)
        {
            const double x{node.x};
            node.x = 0.8 * x - 0.6 * node.y;
            node.y = 0.6 * x + 0.8 * node.y;
        }
    }
    return raw;
}

[[nodiscard]]
cfd::Index find_boundary_face(const cfd::Mesh &mesh, const cfd::BoundaryId boundary_id)
{
    for (cfd::Index face_id = 0; face_id < mesh.face_count(); ++face_id)
    {
        if (mesh.face_boundary_ids()[face_id] == boundary_id)
        {
            return face_id;
        }
    }
    cfd::test::fail("Boundary compatibility fixture is missing its face.");
}

void require_boundary_rejection_is_transactional(const cfd::Mesh &mesh,
                                                 const cfd::ScalarBoundaryConditions &u_conditions,
                                                 const cfd::ScalarBoundaryConditions &v_conditions,
                                                 const cfd::ScalarBoundaryConditions &pressure_conditions,
                                                 const cfd::PressureCorrectionBoundaryConditions &correction_conditions,
                                                 const cfd::FaceFluxField &initial_flux, const std::string_view message,
                                                 const cfd::Vector2 initial_velocity = {1.25, -0.5},
                                                 const double initial_pressure = 0.75)
{
    cfd::CellVelocityField velocity{mesh.cell_count(), initial_velocity};
    cfd::CellScalarField pressure{mesh.cell_count(), initial_pressure};
    cfd::FaceFluxField mass_flux{initial_flux};
    cfd::Index callback_count{};
    cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 1.0, cfd::ScalarConvectionScheme::Linear, test_options()};
    require_throws_with_message<std::invalid_argument>(
        [&]() {
            static_cast<void>(solver.solve(u_conditions, v_conditions, pressure_conditions, correction_conditions,
                                           velocity, pressure, mass_flux,
                                           [&callback_count](const cfd::SimpleIterationInfo &) { ++callback_count; }));
        },
        message, "SIMPLE accepted incompatible velocity/pressure boundary data.");
    for (cfd::Index cell_id = 0; cell_id < mesh.cell_count(); ++cell_id)
    {
        require(velocity.u()[cell_id] == initial_velocity.x && velocity.v()[cell_id] == initial_velocity.y &&
                    pressure[cell_id] == initial_pressure,
                "Boundary rejection changed a caller-owned cell field.");
    }
    require(std::ranges::equal(mass_flux.values(), initial_flux.values()),
            "Boundary rejection changed caller-owned face fluxes.");
    require(callback_count == 0, "Boundary rejection reported a completed SIMPLE iteration.");
}

void test_rejects_fixed_pressure_with_prescribed_normal_velocity()
{
    const auto built{cfd::build_mesh(make_channel_raw_mesh(1, 1, 1.0, 1.0))};
    const cfd::Mesh &mesh{built.mesh};
    const auto velocity_conditions{uniform_scalar_conditions(mesh, cfd::ScalarBoundaryConditionType::Dirichlet)};
    const cfd::ScalarBoundaryConditions pressure_conditions{4,
                                                            {{cfd::ScalarBoundaryConditionType::Dirichlet, 0.5},
                                                             {cfd::ScalarBoundaryConditionType::Dirichlet, 0.0},
                                                             {cfd::ScalarBoundaryConditionType::Dirichlet, 0.5},
                                                             {cfd::ScalarBoundaryConditionType::Dirichlet, 1.0}}};
    const auto correction_conditions{
        uniform_pressure_correction_conditions(mesh, cfd::PressureCorrectionBoundaryConditionType::FixedPressure)};
    const cfd::FaceFluxField initial_flux{mesh.face_count()};
    require_boundary_rejection_is_transactional(mesh, velocity_conditions, velocity_conditions, pressure_conditions,
                                                correction_conditions, initial_flux,
                                                "cannot also prescribe normal velocity", {0.0, 0.0}, 0.5);
}

void test_fixed_pressure_mixed_velocity_conditions_by_face_orientation()
{
    using Type = cfd::ScalarBoundaryConditionType;
    using Correction = cfd::PressureCorrectionBoundaryConditionType;
    const std::array combinations{std::pair{Type::Dirichlet, Type::Dirichlet},
                                  std::pair{Type::Dirichlet, Type::Neumann}, std::pair{Type::Neumann, Type::Dirichlet},
                                  std::pair{Type::Neumann, Type::Neumann}};
    for (const bool rotated : {false, true})
    {
        const auto built{cfd::build_mesh(make_boundary_compatibility_raw_mesh(rotated))};
        const cfd::Mesh &mesh{built.mesh};
        for (const cfd::BoundaryId boundary_id :
             std::array{bottom_boundary_id, right_boundary_id, top_boundary_id, left_boundary_id})
        {
            for (const auto &[u_type, v_type] : combinations)
            {
                std::vector<cfd::ScalarBoundaryCondition> u_values(4, {Type::Dirichlet, 0.0});
                std::vector<cfd::ScalarBoundaryCondition> v_values{u_values};
                u_values.at(boundary_id) = {u_type, 0.0};
                v_values.at(boundary_id) = {v_type, 0.0};
                std::vector<cfd::ScalarBoundaryCondition> p_values(4, {Type::Neumann, 0.0});
                p_values.at(boundary_id) = {Type::Dirichlet, 0.0};
                std::vector<Correction> correction_values(4, Correction::FixedMassFlux);
                correction_values.at(boundary_id) = Correction::FixedPressure;
                const cfd::ScalarBoundaryConditions u_conditions{4, std::move(u_values)};
                const cfd::ScalarBoundaryConditions v_conditions{4, std::move(v_values)};
                const cfd::ScalarBoundaryConditions p_conditions{4, std::move(p_values)};
                const cfd::PressureCorrectionBoundaryConditions correction{4, std::move(correction_values)};
                cfd::FaceFluxField flux{mesh.face_count()};
                const bool vertical{boundary_id == right_boundary_id || boundary_id == left_boundary_id};
                const bool normal_prescribed{rotated ? u_type == Type::Dirichlet && v_type == Type::Dirichlet
                                                     : (vertical ? u_type : v_type) == Type::Dirichlet};
                if (normal_prescribed)
                {
                    require_boundary_rejection_is_transactional(mesh, u_conditions, v_conditions, p_conditions,
                                                                correction, flux, "FixedPressure boundary face");
                }
                else
                {
                    cfd::CellVelocityField velocity{mesh.cell_count()};
                    cfd::CellScalarField pressure{mesh.cell_count()};
                    cfd::Index callbacks{};
                    cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 1.0, cfd::ScalarConvectionScheme::Linear,
                                                           test_options()};
                    const auto result{solver.solve(u_conditions, v_conditions, p_conditions, correction, velocity,
                                                   pressure, flux,
                                                   [&callbacks](const cfd::SimpleIterationInfo &) { ++callbacks; })};
                    require(result.converged && callbacks == 1,
                            "A pressure boundary with free normal velocity rejected a compatible zero-flow solve.");
                }
            }
        }
    }
}

void test_fixed_mass_flux_velocity_compatibility_by_face_orientation()
{
    using Type = cfd::ScalarBoundaryConditionType;
    using Correction = cfd::PressureCorrectionBoundaryConditionType;
    const std::array combinations{std::pair{Type::Dirichlet, Type::Dirichlet},
                                  std::pair{Type::Dirichlet, Type::Neumann}, std::pair{Type::Neumann, Type::Dirichlet},
                                  std::pair{Type::Neumann, Type::Neumann}};
    for (const bool rotated : {false, true})
    {
        const auto built{cfd::build_mesh(make_boundary_compatibility_raw_mesh(rotated))};
        const cfd::Mesh &mesh{built.mesh};
        for (const cfd::BoundaryId boundary_id :
             std::array{bottom_boundary_id, right_boundary_id, top_boundary_id, left_boundary_id})
        {
            const cfd::BoundaryId outlet_id{boundary_id == bottom_boundary_id  ? top_boundary_id
                                            : boundary_id == top_boundary_id   ? bottom_boundary_id
                                            : boundary_id == right_boundary_id ? left_boundary_id
                                                                               : right_boundary_id};
            for (const auto &[u_type, v_type] : combinations)
            {
                std::vector<cfd::ScalarBoundaryCondition> u_values(4, {Type::Dirichlet, 0.0});
                std::vector<cfd::ScalarBoundaryCondition> v_values{u_values};
                u_values.at(boundary_id) = {u_type, u_type == Type::Dirichlet ? 0.125 : 0.0};
                v_values.at(boundary_id) = {v_type, v_type == Type::Dirichlet ? -0.25 : 0.0};
                u_values.at(outlet_id) = {Type::Neumann, 0.0};
                v_values.at(outlet_id) = {Type::Neumann, 0.0};
                std::vector<cfd::ScalarBoundaryCondition> p_values(4, {Type::Neumann, 0.0});
                p_values.at(outlet_id) = {Type::Dirichlet, 0.0};
                std::vector<Correction> corrections(4, Correction::FixedMassFlux);
                corrections.at(outlet_id) = Correction::FixedPressure;
                const cfd::ScalarBoundaryConditions u_conditions{4, std::move(u_values)};
                const cfd::ScalarBoundaryConditions v_conditions{4, std::move(v_values)};
                const cfd::ScalarBoundaryConditions p_conditions{4, std::move(p_values)};
                const cfd::PressureCorrectionBoundaryConditions correction{4, std::move(corrections)};
                const cfd::Index face_id{find_boundary_face(mesh, boundary_id)};
                const cfd::Vector2 &area{mesh.face_area_vectors()[face_id]};
                const bool vertical{boundary_id == right_boundary_id || boundary_id == left_boundary_id};
                const bool normal_prescribed{rotated ? u_type == Type::Dirichlet && v_type == Type::Dirichlet
                                                     : (vertical ? u_type : v_type) == Type::Dirichlet};
                const double supplied_flux{normal_prescribed ? u_conditions[boundary_id].value * area.x +
                                                                   v_conditions[boundary_id].value * area.y
                                                             : 0.03125};
                cfd::FaceFluxField flux{mesh.face_count()};
                flux[face_id] = supplied_flux;
                cfd::CellVelocityField velocity{mesh.cell_count()};
                cfd::CellScalarField pressure{mesh.cell_count()};
                auto options{test_options()};
                options.maximum_iterations = 1;
                cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 1.0, cfd::ScalarConvectionScheme::Linear, options};
                static_cast<void>(
                    solver.solve(u_conditions, v_conditions, p_conditions, correction, velocity, pressure, flux));
                require(flux[face_id] == supplied_flux, "SIMPLE changed a compatible imposed boundary flux.");
                if (normal_prescribed)
                {
                    flux[face_id] += 0.03125;
                    require_boundary_rejection_is_transactional(mesh, u_conditions, v_conditions, p_conditions,
                                                                correction, flux,
                                                                "incompatible with its prescribed normal velocity");
                }
            }
        }
    }
}

void test_impermeable_wall_rejects_even_tiny_nonzero_flux()
{
    for (const bool rotated : {false, true})
    {
        const auto built{cfd::build_mesh(make_boundary_compatibility_raw_mesh(rotated))};
        const cfd::Mesh &mesh{built.mesh};
        const auto velocity_conditions{uniform_scalar_conditions(mesh, cfd::ScalarBoundaryConditionType::Dirichlet)};
        const auto pressure_conditions{uniform_scalar_conditions(mesh, cfd::ScalarBoundaryConditionType::Neumann)};
        const auto correction{
            uniform_pressure_correction_conditions(mesh, cfd::PressureCorrectionBoundaryConditionType::FixedMassFlux)};
        for (const cfd::BoundaryId boundary_id : std::array{bottom_boundary_id, right_boundary_id})
        {
            cfd::FaceFluxField flux{mesh.face_count()};
            flux[find_boundary_face(mesh, boundary_id)] = 1.0e-20;
            require_boundary_rejection_is_transactional(mesh, velocity_conditions, velocity_conditions,
                                                        pressure_conditions, correction, flux,
                                                        "incompatible with its prescribed normal velocity");
        }
    }
}

void test_prescribed_flux_roundoff_with_oblique_cancellation()
{
    const auto built{cfd::build_mesh(make_boundary_compatibility_raw_mesh(true))};
    const cfd::Mesh &mesh{built.mesh};
    using Type = cfd::ScalarBoundaryConditionType;
    const cfd::ScalarBoundaryConditions u_conditions{
        4, {{Type::Dirichlet, 4.0}, {Type::Dirichlet, 0.0}, {Type::Neumann, 0.0}, {Type::Dirichlet, 0.0}}};
    const cfd::ScalarBoundaryConditions v_conditions{
        4, {{Type::Dirichlet, 3.0}, {Type::Dirichlet, 0.0}, {Type::Neumann, 0.0}, {Type::Dirichlet, 0.0}}};
    const cfd::ScalarBoundaryConditions p_conditions{
        4, {{Type::Neumann, 0.0}, {Type::Neumann, 0.0}, {Type::Dirichlet, 0.0}, {Type::Neumann, 0.0}}};
    using Correction = cfd::PressureCorrectionBoundaryConditionType;
    const cfd::PressureCorrectionBoundaryConditions correction{
        4,
        {Correction::FixedMassFlux, Correction::FixedMassFlux, Correction::FixedPressure, Correction::FixedMassFlux}};
    const cfd::Index face_id{find_boundary_face(mesh, bottom_boundary_id)};
    const cfd::Vector2 &area{mesh.face_area_vectors()[face_id]};
    const double computed_flux{4.0 * area.x + 3.0 * area.y};
    for (const double supplied_flux :
         std::array{computed_flux, std::nextafter(computed_flux, std::numeric_limits<double>::infinity()), 1.0e-14})
    {
        cfd::FaceFluxField flux{mesh.face_count()};
        flux[face_id] = supplied_flux;
        cfd::CellVelocityField velocity{mesh.cell_count()};
        cfd::CellScalarField pressure{mesh.cell_count()};
        auto options{test_options()};
        options.maximum_iterations = 1;
        cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 1.0, cfd::ScalarConvectionScheme::Linear, options};
        static_cast<void>(solver.solve(u_conditions, v_conditions, p_conditions, correction, velocity, pressure, flux));
        require(flux[face_id] == supplied_flux, "SIMPLE changed a roundoff-compatible prescribed flux.");
    }
    cfd::FaceFluxField incompatible{mesh.face_count()};
    incompatible[face_id] = 1.0e-8;
    require_boundary_rejection_is_transactional(mesh, u_conditions, v_conditions, p_conditions, correction,
                                                incompatible, "incompatible with its prescribed normal velocity");
}

void test_velocity_compatibility_checks_each_orientation_in_a_boundary_group()
{
    auto raw{make_boundary_compatibility_raw_mesh(false)};
    raw.boundary_groups = {{0, "wall"}, {1, "mixed_orientation"}};
    for (auto &edge : raw.boundary_edges)
    {
        edge.boundary_id = edge.boundary_id == bottom_boundary_id || edge.boundary_id == right_boundary_id ? 1 : 0;
    }
    const auto built{cfd::build_mesh(std::move(raw))};
    const cfd::Mesh &mesh{built.mesh};
    using Type = cfd::ScalarBoundaryConditionType;
    const cfd::ScalarBoundaryConditions u_conditions{2, {{Type::Dirichlet, 0.0}, {Type::Dirichlet, 0.0}}};
    const cfd::ScalarBoundaryConditions v_conditions{2, {{Type::Dirichlet, 0.0}, {Type::Neumann, 0.0}}};
    const cfd::ScalarBoundaryConditions p_conditions{2, {{Type::Neumann, 0.0}, {Type::Dirichlet, 0.0}}};
    const cfd::PressureCorrectionBoundaryConditions correction{
        2,
        {cfd::PressureCorrectionBoundaryConditionType::FixedMassFlux,
         cfd::PressureCorrectionBoundaryConditionType::FixedPressure}};
    cfd::Index vertical_face{cfd::invalid_index};
    for (cfd::Index face_id = 0; face_id < mesh.face_count(); ++face_id)
    {
        if (mesh.face_boundary_ids()[face_id] == 1 && mesh.face_area_vectors()[face_id].x != 0.0)
        {
            vertical_face = face_id;
        }
    }
    require(vertical_face != cfd::invalid_index, "Mixed-orientation group has no vertical face.");
    const cfd::FaceFluxField flux{mesh.face_count()};
    require_boundary_rejection_is_transactional(mesh, u_conditions, v_conditions, p_conditions, correction, flux,
                                                "FixedPressure boundary face " + std::to_string(vertical_face));
}

void test_all_fixed_mass_flux_compatibility_and_gauge_path()
{
    cfd::MeshBuildResult build_result{cfd::build_mesh(make_channel_raw_mesh(2, 2))};
    const cfd::Mesh &mesh{build_result.mesh};
    const cfd::ScalarBoundaryConditions velocity_conditions{
        uniform_scalar_conditions(mesh, cfd::ScalarBoundaryConditionType::Dirichlet)};
    const cfd::ScalarBoundaryConditions pressure_conditions{
        uniform_scalar_conditions(mesh, cfd::ScalarBoundaryConditionType::Neumann)};
    const cfd::PressureCorrectionBoundaryConditions pressure_correction_conditions{
        uniform_pressure_correction_conditions(mesh, cfd::PressureCorrectionBoundaryConditionType::FixedMassFlux)};

    {
        cfd::CellVelocityField velocity{mesh.cell_count()};
        cfd::CellScalarField pressure{mesh.cell_count()};
        cfd::FaceFluxField mass_flux{mesh.face_count()};
        mass_flux[0] = 1.0;
        const auto free_velocity_conditions{uniform_scalar_conditions(mesh, cfd::ScalarBoundaryConditionType::Neumann)};
        cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 0.1, cfd::ScalarConvectionScheme::Linear, test_options()};
        require_throws<std::runtime_error>(
            [&]() {
                static_cast<void>(solver.solve(free_velocity_conditions, free_velocity_conditions, pressure_conditions,
                                               pressure_correction_conditions, velocity, pressure, mass_flux));
            },
            "SIMPLE accepted globally incompatible all-FixedMassFlux boundary flow.");
    }
    {
        cfd::CellVelocityField velocity{mesh.cell_count()};
        cfd::CellScalarField pressure{mesh.cell_count()};
        cfd::FaceFluxField mass_flux{mesh.face_count()};
        cfd::IncompressibleSimpleOptions options{test_options()};
        options.maximum_iterations = 2;
        cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 0.1, cfd::ScalarConvectionScheme::Linear, options};
        const cfd::IncompressibleSimpleResult result{solver.solve(velocity_conditions, velocity_conditions,
                                                                  pressure_conditions, pressure_correction_conditions,
                                                                  velocity, pressure, mass_flux)};
        require(result.converged, "Compatible all-FixedMassFlux zero-flow case did not converge through gauge fixing.");
        require(result.maximum_mass_imbalance == 0.0, "Gauge-fixed zero-flow case created mass imbalance.");
    }
}

void test_closed_single_cell_zero_flow_gauge_path()
{
    cfd::MeshBuildResult build_result{cfd::build_mesh(make_channel_raw_mesh(1, 1))};
    const cfd::Mesh &mesh{build_result.mesh};
    const auto velocity_conditions{uniform_scalar_conditions(mesh, cfd::ScalarBoundaryConditionType::Dirichlet)};
    const auto pressure_conditions{uniform_scalar_conditions(mesh, cfd::ScalarBoundaryConditionType::Neumann)};
    const auto pressure_correction_conditions{
        uniform_pressure_correction_conditions(mesh, cfd::PressureCorrectionBoundaryConditionType::FixedMassFlux)};
    cfd::CellVelocityField velocity{mesh.cell_count()};
    cfd::CellScalarField pressure{mesh.cell_count(), 3.25};
    cfd::FaceFluxField mass_flux{mesh.face_count()};
    cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 0.1, cfd::ScalarConvectionScheme::Linear, test_options()};
    const auto result{solver.solve(velocity_conditions, velocity_conditions, pressure_conditions,
                                   pressure_correction_conditions, velocity, pressure, mass_flux)};
    require(result.converged && result.iteration_count == 1,
            "Closed single-cell zero-flow SIMPLE did not converge in one iteration.");
    require(velocity.u()[0] == 0.0 && velocity.v()[0] == 0.0 && pressure[0] == 3.25,
            "Closed single-cell gauge changed zero velocity or constant physical pressure.");
    require(result.maximum_mass_imbalance == 0.0 && result.maximum_pressure_correction == 0.0 &&
                result.provisional_continuity_relative_residual == 0.0 && result.continuity_relative_residual == 0.0,
            "Closed single-cell gauge created a pressure correction or mass imbalance.");
    for (const double flux : mass_flux.values())
    {
        require(flux == 0.0, "Closed single-cell gauge changed the imposed zero boundary flux.");
    }
}

void test_fixed_pressure_anchored_zero_flow_path()
{
    cfd::MeshBuildResult build_result{cfd::build_mesh(make_channel_raw_mesh(2, 2))};
    const cfd::Mesh &mesh{build_result.mesh};
    const cfd::ScalarBoundaryConditions velocity_conditions{
        uniform_scalar_conditions(mesh, cfd::ScalarBoundaryConditionType::Dirichlet)};
    std::vector<cfd::ScalarBoundaryCondition> u_values(mesh.boundary_groups().size(),
                                                       {cfd::ScalarBoundaryConditionType::Dirichlet, 0.0});
    u_values.at(left_boundary_id) = {cfd::ScalarBoundaryConditionType::Neumann, 0.0};
    const cfd::ScalarBoundaryConditions u_conditions{mesh.boundary_groups().size(), std::move(u_values)};
    std::vector<cfd::ScalarBoundaryCondition> pressure_values(mesh.boundary_groups().size(),
                                                              {cfd::ScalarBoundaryConditionType::Neumann, 0.0});
    pressure_values.at(left_boundary_id) = {cfd::ScalarBoundaryConditionType::Dirichlet, 0.0};
    const cfd::ScalarBoundaryConditions pressure_conditions{mesh.boundary_groups().size(), std::move(pressure_values)};
    std::vector<cfd::PressureCorrectionBoundaryConditionType> correction_values(
        mesh.boundary_groups().size(), cfd::PressureCorrectionBoundaryConditionType::FixedMassFlux);
    correction_values.at(left_boundary_id) = cfd::PressureCorrectionBoundaryConditionType::FixedPressure;
    const cfd::PressureCorrectionBoundaryConditions pressure_correction_conditions{mesh.boundary_groups().size(),
                                                                                   std::move(correction_values)};
    cfd::CellVelocityField velocity{mesh.cell_count()};
    cfd::CellScalarField pressure{mesh.cell_count()};
    cfd::FaceFluxField mass_flux{mesh.face_count()};
    cfd::IncompressibleSimpleOptions options{test_options()};
    options.maximum_iterations = 2;
    cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 0.1, cfd::ScalarConvectionScheme::Linear, options};

    const cfd::IncompressibleSimpleResult result{solver.solve(u_conditions, velocity_conditions, pressure_conditions,
                                                              pressure_correction_conditions, velocity, pressure,
                                                              mass_flux)};

    require(result.converged, "FixedPressure-anchored zero-flow case did not converge without an artificial gauge.");
    require(result.maximum_mass_imbalance == 0.0, "FixedPressure-anchored zero flow created mass imbalance.");
    require(result.x_momentum_relative_residual.value_or(std::numeric_limits<double>::infinity()) == 0.0 &&
                result.y_momentum_relative_residual.value_or(std::numeric_limits<double>::infinity()) == 0.0 &&
                result.x_momentum_absolute_residual.value_or(std::numeric_limits<double>::infinity()) == 0.0 &&
                result.y_momentum_absolute_residual.value_or(std::numeric_limits<double>::infinity()) == 0.0,
            "Zero-scale momentum equations must have zero relative and absolute residuals.");
}

void test_input_validation_precedes_iterations()
{
    cfd::MeshBuildResult build_result{cfd::build_mesh(make_channel_raw_mesh(2, 2))};
    const cfd::Mesh &mesh{build_result.mesh};
    const cfd::ScalarBoundaryConditions velocity_conditions{channel_velocity_conditions(mesh)};
    const cfd::ScalarBoundaryConditions pressure_conditions{channel_pressure_conditions(mesh, 0.02, 0.0)};
    const cfd::PressureCorrectionBoundaryConditions pressure_correction_conditions{
        channel_pressure_correction_conditions(mesh)};
    cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 0.1, cfd::ScalarConvectionScheme::Linear, test_options()};
    cfd::CellVelocityField velocity{mesh.cell_count()};
    cfd::CellScalarField pressure{mesh.cell_count()};
    cfd::FaceFluxField mass_flux{mesh.face_count()};
    cfd::CellVelocityField wrong_velocity{mesh.cell_count() - 1};
    require_throws<std::invalid_argument>(
        [&]() {
            static_cast<void>(solver.solve(velocity_conditions, velocity_conditions, pressure_conditions,
                                           pressure_correction_conditions, wrong_velocity, pressure, mass_flux));
        },
        "SIMPLE accepted the wrong velocity cardinality.");

    cfd::CellScalarField wrong_pressure{mesh.cell_count() - 1};
    require_throws<std::invalid_argument>(
        [&]() {
            static_cast<void>(solver.solve(velocity_conditions, velocity_conditions, pressure_conditions,
                                           pressure_correction_conditions, velocity, wrong_pressure, mass_flux));
        },
        "SIMPLE accepted the wrong pressure cardinality.");
    cfd::FaceFluxField wrong_mass_flux{mesh.face_count() - 1};
    require_throws<std::invalid_argument>(
        [&]() {
            static_cast<void>(solver.solve(velocity_conditions, velocity_conditions, pressure_conditions,
                                           pressure_correction_conditions, velocity, pressure, wrong_mass_flux));
        },
        "SIMPLE accepted the wrong mass-flux cardinality.");

    const cfd::ScalarBoundaryConditions wrong_boundary_conditions{1,
                                                                  {{cfd::ScalarBoundaryConditionType::Dirichlet, 0.0}}};
    require_throws<std::invalid_argument>(
        [&]() {
            static_cast<void>(solver.solve(wrong_boundary_conditions, velocity_conditions, pressure_conditions,
                                           pressure_correction_conditions, velocity, pressure, mass_flux));
        },
        "SIMPLE accepted the wrong boundary-condition cardinality.");

    velocity.u()[1] = std::numeric_limits<double>::quiet_NaN();
    require_throws<std::invalid_argument>(
        [&]() {
            static_cast<void>(solver.solve(velocity_conditions, velocity_conditions, pressure_conditions,
                                           pressure_correction_conditions, velocity, pressure, mass_flux));
        },
        "SIMPLE accepted non-finite initial velocity.");
    velocity.u()[1] = 0.0;
    pressure[1] = std::numeric_limits<double>::infinity();
    require_throws<std::invalid_argument>(
        [&]() {
            static_cast<void>(solver.solve(velocity_conditions, velocity_conditions, pressure_conditions,
                                           pressure_correction_conditions, velocity, pressure, mass_flux));
        },
        "SIMPLE accepted non-finite initial pressure.");
    pressure[1] = 0.0;
    mass_flux[1] = std::numeric_limits<double>::quiet_NaN();
    require_throws<std::invalid_argument>(
        [&]() {
            static_cast<void>(solver.solve(velocity_conditions, velocity_conditions, pressure_conditions,
                                           pressure_correction_conditions, velocity, pressure, mass_flux));
        },
        "SIMPLE accepted non-finite initial mass flux.");
}

[[nodiscard]]
cfd::IncompressibleSimpleResult solve_pressure_driven_channel(
    const cfd::Mesh &mesh, cfd::IncompressibleSimpleOptions options, cfd::CellVelocityField &velocity,
    cfd::CellScalarField &pressure, cfd::FaceFluxField &mass_flux, const bool initialize_exact_pressure = true,
    const cfd::SimpleIterationCallback &iteration_callback = {}, const double wall_normal_velocity = 0.0)
{
    constexpr double length{2.0};
    constexpr double inlet_pressure{0.02};
    constexpr double outlet_pressure{0.0};
    if (initialize_exact_pressure)
    {
        for (cfd::Index cell_id = 0; cell_id < mesh.cell_count(); ++cell_id)
        {
            pressure[cell_id] =
                inlet_pressure + (outlet_pressure - inlet_pressure) * mesh.cell_centers()[cell_id].x / length;
        }
    }
    const cfd::ScalarBoundaryConditions velocity_conditions{channel_velocity_conditions(mesh)};
    const cfd::ScalarBoundaryConditions v_conditions{channel_velocity_conditions(mesh, wall_normal_velocity)};
    const cfd::ScalarBoundaryConditions pressure_conditions{
        channel_pressure_conditions(mesh, inlet_pressure, outlet_pressure)};
    const cfd::PressureCorrectionBoundaryConditions pressure_correction_conditions{
        channel_pressure_correction_conditions(mesh)};
    cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 0.1, cfd::ScalarConvectionScheme::Linear, options};
    return solver.solve(velocity_conditions, v_conditions, pressure_conditions, pressure_correction_conditions,
                        velocity, pressure, mass_flux, iteration_callback);
}

struct OneIterationFluxResult
{
    cfd::IncompressibleSimpleResult solve_result;
    std::vector<double> mass_flux;
};

[[nodiscard]]
OneIterationFluxResult run_one_iteration_with_flux_relaxation(const cfd::Mesh &mesh, const double relaxation_factor,
                                                              const std::vector<double> &initial_mass_flux,
                                                              const double momentum_relaxation_factor = 1.0,
                                                              const double wall_normal_velocity = 0.0)
{
    cfd::CellVelocityField velocity{mesh.cell_count()};
    cfd::CellScalarField pressure{mesh.cell_count()};
    cfd::FaceFluxField mass_flux{mesh.face_count()};
    std::copy(initial_mass_flux.begin(), initial_mass_flux.end(), mass_flux.values().begin());
    cfd::IncompressibleSimpleOptions options{test_options()};
    options.maximum_iterations = 1;
    options.momentum_relaxation_factor = momentum_relaxation_factor;
    options.velocity_relative_tolerance = 1.0e-14;
    options.rhie_chow_flux_relaxation_factor = relaxation_factor;
    const cfd::IncompressibleSimpleResult result{
        solve_pressure_driven_channel(mesh, options, velocity, pressure, mass_flux, true, {}, wall_normal_velocity)};
    return {result, {mass_flux.values().begin(), mass_flux.values().end()}};
}

void test_momentum_relaxation_preserves_the_converged_channel_solution()
{
    cfd::MeshBuildResult build_result{cfd::build_mesh(make_channel_raw_mesh(8, 4))};
    const cfd::Mesh &mesh{build_result.mesh};

    cfd::CellVelocityField reference_velocity{mesh.cell_count()};
    cfd::CellScalarField reference_pressure{mesh.cell_count()};
    cfd::FaceFluxField reference_mass_flux{mesh.face_count()};
    cfd::IncompressibleSimpleOptions reference_options{test_options()};
    reference_options.maximum_iterations = 1000;
    reference_options.rhie_chow_flux_relaxation_factor = 1.0;
    const cfd::IncompressibleSimpleResult reference_result{solve_pressure_driven_channel(
        mesh, reference_options, reference_velocity, reference_pressure, reference_mass_flux, false)};
    require(reference_result.converged, "The alpha_u=1 channel reference did not converge.");

    cfd::CellVelocityField relaxed_velocity{mesh.cell_count()};
    cfd::CellScalarField relaxed_pressure{mesh.cell_count()};
    cfd::FaceFluxField relaxed_mass_flux{mesh.face_count()};
    cfd::IncompressibleSimpleOptions relaxed_options{reference_options};
    relaxed_options.momentum_relaxation_factor = 0.7;
    const cfd::IncompressibleSimpleResult relaxed_result{solve_pressure_driven_channel(
        mesh, relaxed_options, relaxed_velocity, relaxed_pressure, relaxed_mass_flux, false)};
    require(relaxed_result.converged, "The alpha_u=0.7, alpha_rc=1 channel did not converge.");

    constexpr double solution_tolerance{1.0e-8};
    for (cfd::Index cell_id = 0; cell_id < mesh.cell_count(); ++cell_id)
    {
        require_near(relaxed_velocity.u()[cell_id], reference_velocity.u()[cell_id], solution_tolerance,
                     "Momentum relaxation changed the converged channel u velocity.");
        require_near(relaxed_velocity.v()[cell_id], reference_velocity.v()[cell_id], solution_tolerance,
                     "Momentum relaxation changed the converged channel v velocity.");
        require_near(relaxed_pressure[cell_id], reference_pressure[cell_id], solution_tolerance,
                     "Momentum relaxation changed the converged channel pressure.");
    }
    for (cfd::Index face_id = 0; face_id < mesh.face_count(); ++face_id)
    {
        require_near(relaxed_mass_flux[face_id], reference_mass_flux[face_id], solution_tolerance,
                     "Momentum relaxation changed a converged channel mass flux.");
    }

    cfd::CellVelocityField jointly_relaxed_velocity{mesh.cell_count()};
    cfd::CellScalarField jointly_relaxed_pressure{mesh.cell_count()};
    cfd::FaceFluxField jointly_relaxed_mass_flux{mesh.face_count()};
    cfd::IncompressibleSimpleOptions jointly_relaxed_options{relaxed_options};
    jointly_relaxed_options.rhie_chow_flux_relaxation_factor = 0.3;
    const cfd::IncompressibleSimpleResult jointly_relaxed_result{
        solve_pressure_driven_channel(mesh, jointly_relaxed_options, jointly_relaxed_velocity, jointly_relaxed_pressure,
                                      jointly_relaxed_mass_flux, false)};
    require(jointly_relaxed_result.converged, "The alpha_u=0.7, alpha_rc=0.3 channel did not converge.");
    for (cfd::Index cell_id = 0; cell_id < mesh.cell_count(); ++cell_id)
    {
        require_near(jointly_relaxed_velocity.u()[cell_id], reference_velocity.u()[cell_id], solution_tolerance,
                     "Combined momentum/flux relaxation changed the converged channel u velocity.");
        require_near(jointly_relaxed_velocity.v()[cell_id], reference_velocity.v()[cell_id], solution_tolerance,
                     "Combined momentum/flux relaxation changed the converged channel v velocity.");
        require_near(jointly_relaxed_pressure[cell_id], reference_pressure[cell_id], solution_tolerance,
                     "Combined momentum/flux relaxation changed the converged channel pressure.");
    }
    for (cfd::Index face_id = 0; face_id < mesh.face_count(); ++face_id)
    {
        require_near(jointly_relaxed_mass_flux[face_id], reference_mass_flux[face_id], solution_tolerance,
                     "Combined momentum/flux relaxation changed a converged channel mass flux.");
    }
}

void test_rhie_chow_residual_is_measured_before_flux_relaxation()
{
    cfd::MeshBuildResult build_result{cfd::build_mesh(make_channel_raw_mesh(2, 2))};
    const cfd::Mesh &mesh{build_result.mesh};
    const std::vector<double> initial_mass_flux(mesh.face_count());
    constexpr double momentum_relaxation_factor{0.7};

    const OneIterationFluxResult unrelaxed_flux{
        run_one_iteration_with_flux_relaxation(mesh, 1.0, initial_mass_flux, momentum_relaxation_factor)};
    const OneIterationFluxResult relaxed_flux{
        run_one_iteration_with_flux_relaxation(mesh, 0.3, initial_mass_flux, momentum_relaxation_factor)};

    const auto unrelaxed{unrelaxed_flux.solve_result.rhie_chow_flux_relative_residual};
    const auto relaxed{relaxed_flux.solve_result.rhie_chow_flux_relative_residual};
    if (!unrelaxed || !relaxed)
        cfd::test::fail("Both solves must report a Rhie-Chow fixed-point residual.");
    require(*unrelaxed > 0.0, "The momentum-relaxed fixture produced a zero Rhie-Chow fixed-point residual.");
    require_near(*unrelaxed, *relaxed, test_tolerance,
                 "Rhie-Chow flux relaxation changed the pre-relaxation fixed-point residual.");
}

void test_reports_each_completed_iteration()
{
    cfd::MeshBuildResult build_result{cfd::build_mesh(make_channel_raw_mesh(2, 2))};
    const cfd::Mesh &mesh{build_result.mesh};
    cfd::CellVelocityField velocity{mesh.cell_count()};
    cfd::CellScalarField pressure{mesh.cell_count()};
    cfd::FaceFluxField mass_flux{mesh.face_count()};
    cfd::IncompressibleSimpleOptions options{test_options()};
    options.maximum_iterations = 10;
    std::vector<cfd::SimpleIterationInfo> iteration_infos;
    iteration_infos.reserve(options.maximum_iterations);

    const cfd::IncompressibleSimpleResult result{solve_pressure_driven_channel(
        mesh, options, velocity, pressure, mass_flux, true,
        [&iteration_infos](const cfd::SimpleIterationInfo &info) { iteration_infos.push_back(info); })};

    require(result.converged, "SIMPLE callback fixture did not reach its converged final iteration.");
    require(iteration_infos.size() == result.iteration_count,
            "SIMPLE callback count differs from the completed outer-iteration count.");
    require(iteration_infos.size() > 1, "SIMPLE callback fixture did not complete multiple outer iterations.");
    constexpr double residual_upper_bound{1.0 + 64.0 * std::numeric_limits<double>::epsilon()};
    for (std::size_t index = 0; index < iteration_infos.size(); ++index)
    {
        const cfd::SimpleIterationInfo &info{iteration_infos[index]};
        require(info.iteration == index + 1, "SIMPLE callback iteration numbers are not consecutive and 1-based.");
        require(info.u_solve.converged && info.v_solve.converged && info.pressure_correction_solve.converged,
                "SIMPLE callback reported a non-converged inner linear solve.");
        require(std::isfinite(info.u_solve.estimated_relative_error) &&
                    std::isfinite(info.v_solve.estimated_relative_error) &&
                    std::isfinite(info.pressure_correction_solve.estimated_relative_error),
                "SIMPLE callback reported a non-finite inner linear-solve error.");
        require(std::isfinite(info.x_velocity_equation_residual) && info.x_velocity_equation_residual >= 0.0 &&
                    info.x_velocity_equation_residual <= residual_upper_bound,
                "SIMPLE callback reported an invalid x-velocity equation residual.");
        require(std::isfinite(info.y_velocity_equation_residual) && info.y_velocity_equation_residual >= 0.0 &&
                    info.y_velocity_equation_residual <= residual_upper_bound,
                "SIMPLE callback reported an invalid y-velocity equation residual.");
        require(!info.rhie_chow_flux_relative_residual || (std::isfinite(*info.rhie_chow_flux_relative_residual) &&
                                                           *info.rhie_chow_flux_relative_residual >= 0.0),
                "SIMPLE callback reported an invalid Rhie-Chow flux residual.");
    }

    const cfd::SimpleIterationInfo &final_info{iteration_infos.back()};
    require(final_info.iteration == result.iteration_count,
            "Final SIMPLE callback iteration differs from the returned iteration count.");
    require(final_info.velocity_relative_change == result.velocity_relative_change,
            "Final SIMPLE callback velocity diagnostic differs from the returned result.");
    require(final_info.provisional_continuity_relative_residual == result.provisional_continuity_relative_residual,
            "Final SIMPLE callback provisional-continuity diagnostic differs from the returned result.");
    require(final_info.corrected_continuity_relative_residual == result.continuity_relative_residual,
            "Final SIMPLE callback corrected-continuity diagnostic differs from the returned result.");
    require(final_info.maximum_pressure_correction == result.maximum_pressure_correction,
            "Final SIMPLE callback pressure-correction diagnostic differs from the returned result.");
    require(final_info.rhie_chow_flux_relative_residual == result.rhie_chow_flux_relative_residual,
            "Final SIMPLE callback Rhie-Chow flux diagnostic differs from the returned result.");
    require(final_info.x_momentum_relative_residual == result.x_momentum_relative_residual &&
                final_info.y_momentum_relative_residual == result.y_momentum_relative_residual,
            "Final SIMPLE callback physical momentum diagnostics differ from the returned result.");
    require(final_info.x_momentum_absolute_residual == result.x_momentum_absolute_residual &&
                final_info.y_momentum_absolute_residual == result.y_momentum_absolute_residual,
            "Final SIMPLE callback absolute momentum diagnostics differ from the returned result.");
    require(result.x_momentum_relative_residual.has_value() && result.y_momentum_relative_residual.has_value() &&
                result.x_momentum_absolute_residual.has_value() && result.y_momentum_absolute_residual.has_value(),
            "Converged SIMPLE callback has no physical momentum check.");
    require(std::isfinite(result.x_momentum_relative_residual.value_or(std::numeric_limits<double>::infinity())) &&
                std::isfinite(result.y_momentum_relative_residual.value_or(std::numeric_limits<double>::infinity())) &&
                std::isfinite(result.x_momentum_absolute_residual.value_or(std::numeric_limits<double>::infinity())) &&
                std::isfinite(result.y_momentum_absolute_residual.value_or(std::numeric_limits<double>::infinity())),
            "Converged SIMPLE callback has non-finite physical momentum residuals.");
    require((result.x_momentum_relative_residual.value_or(std::numeric_limits<double>::infinity()) <=
                 options.velocity_relative_tolerance ||
             result.x_momentum_absolute_residual.value_or(std::numeric_limits<double>::infinity()) <=
                 options.momentum_absolute_tolerance) &&
                (result.y_momentum_relative_residual.value_or(std::numeric_limits<double>::infinity()) <=
                     options.velocity_relative_tolerance ||
                 result.y_momentum_absolute_residual.value_or(std::numeric_limits<double>::infinity()) <=
                     options.momentum_absolute_tolerance),
            "Converged SIMPLE callback has unresolved physical momentum.");
    const cfd::SimpleTimingBreakdown &timings{result.timings};
    const std::array phase_durations{
        timings.velocity_gradient_reconstruction_seconds,
        timings.pressure_gradient_reconstruction_seconds,
        timings.momentum_assembly_seconds,
        timings.momentum_residual_diagnostics_seconds,
        timings.momentum_matrix_preparation_seconds,
        timings.u_momentum_linear_solve_seconds,
        timings.v_momentum_linear_solve_seconds,
        timings.momentum_pressure_response_seconds,
        timings.rhie_chow_interpolation_seconds,
        timings.pressure_correction_assembly_seconds,
        timings.provisional_continuity_diagnostics_seconds,
        timings.pressure_correction_matrix_preparation_seconds,
        timings.pressure_correction_linear_solve_seconds,
        timings.pressure_correction_gradient_reconstruction_seconds,
        timings.field_correction_seconds,
        timings.convergence_diagnostics_seconds,
    };
    for (const double duration : phase_durations)
    {
        require(std::isfinite(duration) && duration >= 0.0, "SIMPLE returned an invalid cumulative phase duration.");
    }
    require(std::isfinite(timings.total_seconds) && timings.total_seconds > 0.0,
            "SIMPLE returned an invalid total solve duration.");
}

void test_rhie_chow_flux_relaxation_path()
{
    cfd::MeshBuildResult build_result{cfd::build_mesh(make_channel_raw_mesh(2, 2))};
    const cfd::Mesh &mesh{build_result.mesh};
    constexpr cfd::Vector2 uniform_flux_velocity{0.01, 0.001};
    std::vector<double> initial_mass_flux(mesh.face_count());
    for (cfd::Index face_id = 0; face_id < mesh.face_count(); ++face_id)
    {
        const cfd::Vector2 &area_vector{mesh.face_area_vectors()[face_id]};
        initial_mass_flux[face_id] = uniform_flux_velocity.x * area_vector.x + uniform_flux_velocity.y * area_vector.y;
    }

    // A uniform vector dotted with every owner-oriented area vector is
    // divergence-free. The linear pressure-correction projection therefore
    // preserves the same blend that was applied to the provisional flux.
    const OneIterationFluxResult unrelaxed{
        run_one_iteration_with_flux_relaxation(mesh, 1.0, initial_mass_flux, 1.0, uniform_flux_velocity.y)};
    require(!unrelaxed.solve_result.rhie_chow_flux_relative_residual,
            "Fully unrelaxed SIMPLE must report its flux residual as unavailable.");
    constexpr double relaxation_factor{0.25};
    const OneIterationFluxResult relaxed{run_one_iteration_with_flux_relaxation(
        mesh, relaxation_factor, initial_mass_flux, 1.0, uniform_flux_velocity.y)};
    require(unrelaxed.solve_result.maximum_mass_imbalance < 1.0e-12 &&
                relaxed.solve_result.maximum_mass_imbalance < 1.0e-12,
            "Flux relaxation prevented pressure correction from restoring continuity.");

    const auto face_adjacencies{mesh.face_adjacencies()};
    const auto face_boundary_ids{mesh.face_boundary_ids()};
    const cfd::PressureCorrectionBoundaryConditions pressure_correction_conditions{
        channel_pressure_correction_conditions(mesh)};
    bool checked_internal_face{};
    bool checked_fixed_pressure_face{};
    bool checked_nonzero_fixed_mass_flux_face{};
    for (cfd::Index face_id = 0; face_id < mesh.face_count(); ++face_id)
    {
        if (face_adjacencies[face_id].is_boundary() && pressure_correction_conditions[face_boundary_ids[face_id]] ==
                                                           cfd::PressureCorrectionBoundaryConditionType::FixedMassFlux)
        {
            require(relaxed.mass_flux[face_id] == initial_mass_flux[face_id],
                    "Flux relaxation changed a FixedMassFlux boundary value.");
            checked_nonzero_fixed_mass_flux_face =
                checked_nonzero_fixed_mass_flux_face || initial_mass_flux[face_id] != 0.0;
            continue;
        }

        checked_internal_face = checked_internal_face || !face_adjacencies[face_id].is_boundary();
        checked_fixed_pressure_face = checked_fixed_pressure_face || face_adjacencies[face_id].is_boundary();

        const double expected_flux{relaxation_factor * unrelaxed.mass_flux[face_id] +
                                   (1.0 - relaxation_factor) * initial_mass_flux[face_id]};
        require(std::abs(relaxed.mass_flux[face_id] - expected_flux) < 1.0e-11,
                "Computed-face flux does not follow the requested Rhie-Chow relaxation blend.");
    }
    require(checked_internal_face && checked_fixed_pressure_face && checked_nonzero_fixed_mass_flux_face,
            "Flux-relaxation fixture did not exercise every required face category.");
}

void test_pressure_correction_gradient_boundary_mapping()
{
    cfd::MeshBuildResult build_result{cfd::build_mesh(make_channel_raw_mesh(8, 4))};
    const cfd::Mesh &mesh{build_result.mesh};
    cfd::CellVelocityField velocity{mesh.cell_count()};
    cfd::CellScalarField pressure{mesh.cell_count()};
    cfd::FaceFluxField mass_flux{mesh.face_count()};

    const cfd::IncompressibleSimpleResult result{
        solve_pressure_driven_channel(mesh, test_options(), velocity, pressure, mass_flux, false)};

    require(result.converged, "Channel with initially uniform pressure did not converge.");
    double maximum_pressure_error{};
    for (cfd::Index cell_id = 0; cell_id < mesh.cell_count(); ++cell_id)
    {
        const double exact_pressure{0.02 * (1.0 - mesh.cell_centers()[cell_id].x / 2.0)};
        maximum_pressure_error = std::max(maximum_pressure_error, std::abs(pressure[cell_id] - exact_pressure));
    }
    require(maximum_pressure_error < 1.0e-8,
            "FixedPressure/FixedMassFlux p-prime reconstruction mapping produced an incorrect pressure field.");
}

void test_maximum_iteration_nonconvergence_and_channel_convergence()
{
    cfd::MeshBuildResult build_result{cfd::build_mesh(make_channel_raw_mesh(8, 4))};
    const cfd::Mesh &mesh{build_result.mesh};
    {
        cfd::CellVelocityField velocity{mesh.cell_count()};
        cfd::CellScalarField pressure{mesh.cell_count()};
        cfd::FaceFluxField mass_flux{mesh.face_count()};
        cfd::IncompressibleSimpleOptions options{test_options()};
        options.maximum_iterations = 1;
        options.velocity_relative_tolerance = 1.0e-14;
        const cfd::IncompressibleSimpleResult result{
            solve_pressure_driven_channel(mesh, options, velocity, pressure, mass_flux)};
        require(!result.converged && result.iteration_count == 1,
                "SIMPLE did not report maximum-iteration non-convergence.");
        require(!result.x_momentum_relative_residual.has_value() && !result.y_momentum_relative_residual.has_value() &&
                    !result.x_momentum_absolute_residual.has_value() &&
                    !result.y_momentum_absolute_residual.has_value(),
                "Physical momentum was checked on a non-candidate iteration.");
    }
    {
        cfd::CellVelocityField velocity{mesh.cell_count()};
        cfd::CellScalarField pressure{mesh.cell_count()};
        cfd::FaceFluxField mass_flux{mesh.face_count()};
        const cfd::IncompressibleSimpleResult result{
            solve_pressure_driven_channel(mesh, test_options(), velocity, pressure, mass_flux)};
        require(result.converged, "Small deterministic pressure-driven channel did not converge.");
        require(result.velocity_relative_change <= test_options().velocity_relative_tolerance,
                "Converged channel exceeds the velocity-change tolerance.");
        require(result.continuity_relative_residual <= test_options().continuity_relative_tolerance,
                "Converged channel exceeds the continuity tolerance.");
        require(result.provisional_continuity_relative_residual <= test_options().continuity_relative_tolerance,
                "Converged channel exceeds the provisional continuity tolerance.");
        require(result.maximum_mass_imbalance < 1.0e-12,
                "Converged channel retains excessive absolute mass imbalance.");
    }
}

void test_does_not_converge_while_relaxed_face_flux_is_still_changing()
{
    cfd::MeshBuildResult build_result{cfd::build_mesh(make_channel_raw_mesh(1, 1, 1.0, 1.0))};
    const cfd::Mesh &mesh{build_result.mesh};

    const cfd::ScalarBoundaryConditions velocity_conditions{channel_velocity_conditions(mesh)};
    const cfd::ScalarBoundaryConditions pressure_conditions{channel_pressure_conditions(mesh, 1.0, 0.0)};
    const cfd::PressureCorrectionBoundaryConditions pressure_correction_conditions{
        channel_pressure_correction_conditions(mesh)};

    cfd::CellVelocityField velocity{mesh.cell_count()};
    cfd::CellScalarField pressure{mesh.cell_count(), 0.5};
    cfd::FaceFluxField mass_flux{mesh.face_count()};

    cfd::IncompressibleSimpleOptions options{test_options()};
    options.maximum_iterations = 2;
    options.pressure_relaxation_factor = 0.3;
    options.rhie_chow_flux_relaxation_factor = 0.3;
    options.velocity_relative_tolerance = 1.0e-12;
    options.rhie_chow_flux_relative_tolerance = 1.0e-12;
    options.continuity_relative_tolerance = 1.0e-12;

    cfd::IncompressibleSimpleSolver solver{
        mesh, 1.0, 1.0, cfd::ScalarConvectionScheme::Linear, options,
    };

    const cfd::IncompressibleSimpleResult result{solver.solve(velocity_conditions, velocity_conditions,
                                                              pressure_conditions, pressure_correction_conditions,
                                                              velocity, pressure, mass_flux)};

    require(result.velocity_relative_change <= options.velocity_relative_tolerance,
            "Relaxed-flux false-convergence fixture does not satisfy the velocity-change criterion.");

    require(result.provisional_continuity_relative_residual <= options.continuity_relative_tolerance,
            "Relaxed-flux false-convergence fixture does not satisfy the provisional-continuity criterion.");
    require(result.rhie_chow_flux_relative_residual.value_or(0.0) > options.rhie_chow_flux_relative_tolerance,
            "Relaxed-flux false-convergence fixture does not retain a significant "
            "Rhie-Chow flux fixed-point residual.");
    require(!result.converged, "SIMPLE reported convergence while the relaxed face flux was still changing.");
}

void test_does_not_converge_while_pressure_correction_remains_large()
{
    cfd::MeshBuildResult build_result{cfd::build_mesh(make_channel_raw_mesh(1, 1, 1.0, 1.0))};
    const cfd::Mesh &mesh{build_result.mesh};
    const cfd::ScalarBoundaryConditions velocity_conditions{channel_velocity_conditions(mesh)};
    const cfd::ScalarBoundaryConditions pressure_conditions{channel_pressure_conditions(mesh, 1.0, 0.0)};
    const cfd::PressureCorrectionBoundaryConditions pressure_correction_conditions{
        channel_pressure_correction_conditions(mesh)};
    cfd::CellVelocityField velocity{mesh.cell_count()};
    cfd::CellScalarField pressure{mesh.cell_count()};
    cfd::FaceFluxField mass_flux{mesh.face_count()};
    cfd::IncompressibleSimpleOptions options{test_options()};
    options.maximum_iterations = 2;
    options.pressure_relaxation_factor = 0.3;
    options.rhie_chow_flux_relaxation_factor = 1.0;
    options.velocity_relative_tolerance = 1.0e-12;
    options.continuity_relative_tolerance = 1.0e-12;
    cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 1.0, cfd::ScalarConvectionScheme::Linear, options};

    const cfd::IncompressibleSimpleResult result{solver.solve(velocity_conditions, velocity_conditions,
                                                              pressure_conditions, pressure_correction_conditions,
                                                              velocity, pressure, mass_flux)};

    require(result.velocity_relative_change <= options.velocity_relative_tolerance,
            "False-convergence fixture does not satisfy the old velocity-change criterion.");
    require(result.continuity_relative_residual <= options.continuity_relative_tolerance,
            "False-convergence fixture does not satisfy the old corrected-continuity criterion.");
    require(result.provisional_continuity_relative_residual > options.continuity_relative_tolerance,
            "False-convergence fixture does not retain a significant provisional continuity residual.");
    require(result.maximum_pressure_correction > 0.1,
            "False-convergence fixture no longer retains a substantial pressure correction.");
    require(!result.converged, "SIMPLE reported convergence while pressure correction remains substantial.");
}

struct SingleCellMomentumResult
{
    cfd::IncompressibleSimpleResult result;
    double u{};
    double v{};
};

[[nodiscard]]
SingleCellMomentumResult solve_single_cell_momentum(
    const double initial_u, const double alpha_u, const double linear_tolerance, const double outer_tolerance,
    const cfd::Index maximum_iterations, const bool vertical_channel = false,
    const double absolute_tolerance = cfd::IncompressibleSimpleOptions{}.momentum_absolute_tolerance)
{
    cfd::RawMeshData raw_mesh{make_channel_raw_mesh(1, 1, 1.0, 1.0)};
    if (vertical_channel)
    {
        for (cfd::Node &node : raw_mesh.nodes)
        {
            const double old_x{node.x};
            node.x = 1.0 - node.y;
            node.y = old_x;
        }
    }
    cfd::MeshBuildResult build_result{cfd::build_mesh(std::move(raw_mesh))};
    const cfd::Mesh &mesh{build_result.mesh};
    const cfd::ScalarBoundaryConditions velocity_conditions{channel_velocity_conditions(mesh)};
    const cfd::ScalarBoundaryConditions pressure_conditions{channel_pressure_conditions(mesh, 1.0, 0.0)};
    const cfd::PressureCorrectionBoundaryConditions pressure_correction_conditions{
        channel_pressure_correction_conditions(mesh)};
    cfd::CellVelocityField velocity{mesh.cell_count()};
    if (vertical_channel)
    {
        velocity.v()[0] = initial_u;
    }
    else
    {
        velocity.u()[0] = initial_u;
    }
    cfd::CellScalarField pressure{mesh.cell_count(), 0.5};
    cfd::FaceFluxField mass_flux{mesh.face_count()};
    for (cfd::Index face_id = 0; face_id < mesh.face_count(); ++face_id)
    {
        mass_flux[face_id] =
            initial_u * (vertical_channel ? mesh.face_area_vectors()[face_id].y : mesh.face_area_vectors()[face_id].x);
    }
    cfd::IncompressibleSimpleOptions options{test_options()};
    options.maximum_iterations = maximum_iterations;
    options.momentum_relaxation_factor = alpha_u;
    options.velocity_relative_tolerance = outer_tolerance;
    options.rhie_chow_flux_relative_tolerance = outer_tolerance;
    options.continuity_relative_tolerance = outer_tolerance;
    options.momentum_linear_solver.relative_tolerance = linear_tolerance;
    options.momentum_absolute_tolerance = absolute_tolerance;
    cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 1.0, cfd::ScalarConvectionScheme::Linear, options};
    const cfd::IncompressibleSimpleResult result{solver.solve(velocity_conditions, velocity_conditions,
                                                              pressure_conditions, pressure_correction_conditions,
                                                              velocity, pressure, mass_flux)};
    return {result, velocity.u()[0], velocity.v()[0]};
}

void test_rejects_stagnant_momentum_with_loose_inner_tolerance()
{
    for (const double alpha_u : std::array{1.0, 0.7})
    {
        const SingleCellMomentumResult run{solve_single_cell_momentum(0.3, alpha_u, 0.3, 1.0e-10, 3)};
        // Two wall faces each contribute 2*u; grad(p) = (-1, 0).
        // Balanced opening fluxes cancel convection: the independent equation is 4*u = 1.
        require(std::abs(4.0 * run.u - 1.0) > 0.1, "Loose inner solve no longer reproduces unresolved momentum.");
        require(!run.result.converged, "SIMPLE accepted stagnant u=0.3 with unresolved physical momentum.");
        require(run.result.iteration_count == 3, "SIMPLE stopped before exhausting unresolved momentum iterations.");
        require(run.result.x_momentum_relative_residual.has_value(), "Unresolved momentum check was not reported.");
        require_near(run.result.x_momentum_relative_residual.value_or(std::numeric_limits<double>::infinity()),
                     0.2 / 2.2, test_tolerance, "Physical momentum residual contains artificial relaxation terms.");
    }
}

void test_rejects_stagnant_momentum_with_tiny_relaxation()
{
    for (const double alpha_u : std::array{1.0e-8, 1.0e-12})
    {
        const SingleCellMomentumResult run{solve_single_cell_momentum(1.0, alpha_u, 1.0e-6, 1.0e-5, 3)};
        require(std::abs(4.0 * run.u - 1.0) > 1.0, "Tiny relaxation no longer reproduces unresolved momentum.");
        require(!run.result.converged, "SIMPLE accepted stagnant u=1 with unresolved physical momentum.");
        require(run.result.iteration_count == 3, "SIMPLE stopped before exhausting unresolved momentum iterations.");
        require(run.result.x_momentum_relative_residual.has_value(), "Unresolved momentum check was not reported.");
        require_near(run.result.x_momentum_relative_residual.value_or(std::numeric_limits<double>::infinity()),
                     3.0 / 5.0, test_tolerance, "Physical momentum residual was masked by tiny relaxation.");
    }
}

void test_rejects_unresolved_y_momentum()
{
    const SingleCellMomentumResult run{solve_single_cell_momentum(0.3, 0.7, 0.3, 1.0e-10, 3, true)};
    require(std::abs(4.0 * run.v - 1.0) > 0.1, "Vertical channel no longer reproduces unresolved y momentum.");
    require(!run.result.converged, "SIMPLE ignored unresolved y momentum while x momentum was satisfied.");
    require(run.result.x_momentum_relative_residual.has_value() && run.result.y_momentum_relative_residual.has_value(),
            "Vertical channel has no physical momentum residual checks.");
    require_near(run.result.x_momentum_relative_residual.value_or(std::numeric_limits<double>::infinity()), 0.0,
                 test_tolerance, "Vertical channel has an unexpected x momentum imbalance.");
    require_near(run.result.y_momentum_relative_residual.value_or(std::numeric_limits<double>::infinity()), 0.2 / 2.2,
                 test_tolerance, "Vertical physical momentum residual contains artificial relaxation terms.");
}

void test_independent_momentum_scales_with_absolute_tolerance()
{
    cfd::MeshBuildResult build_result{cfd::build_mesh(make_channel_raw_mesh(1, 1, 1.0, 1.0))};
    const cfd::Mesh &mesh{build_result.mesh};
    for (const double wall_v : std::array{1.0e-10, 1.0e-20})
    {
        const cfd::ScalarBoundaryConditions u_conditions{channel_velocity_conditions(mesh)};
        const cfd::ScalarBoundaryConditions v_conditions{mesh.boundary_groups().size(),
                                                         {{cfd::ScalarBoundaryConditionType::Dirichlet, wall_v},
                                                          {cfd::ScalarBoundaryConditionType::Neumann, 0.0},
                                                          {cfd::ScalarBoundaryConditionType::Dirichlet, wall_v},
                                                          {cfd::ScalarBoundaryConditionType::Neumann, 0.0}}};
        const cfd::ScalarBoundaryConditions pressure_conditions{channel_pressure_conditions(mesh, 1.0, 0.0)};
        const cfd::PressureCorrectionBoundaryConditions correction_conditions{
            channel_pressure_correction_conditions(mesh)};
        cfd::CellVelocityField velocity{mesh.cell_count(), {0.25, 1.1 * wall_v}};
        cfd::CellScalarField pressure{mesh.cell_count(), 0.5};
        cfd::FaceFluxField mass_flux{mesh.face_count()};
        for (cfd::Index face_id = 0; face_id < mesh.face_count(); ++face_id)
        {
            const cfd::Vector2 &area_vector{mesh.face_area_vectors()[face_id]};
            mass_flux[face_id] = 0.25 * area_vector.x + wall_v * area_vector.y;
        }
        cfd::IncompressibleSimpleOptions options{test_options()};
        options.maximum_iterations = 3;
        options.velocity_relative_tolerance = 1.0e-10;
        options.rhie_chow_flux_relative_tolerance = 1.0e-10;
        options.continuity_relative_tolerance = 1.0e-10;
        options.momentum_linear_solver.relative_tolerance = 0.3;
        cfd::IncompressibleSimpleSolver solver{mesh, 1.0, 1.0, cfd::ScalarConvectionScheme::Linear, options};
        const auto result{solver.solve(u_conditions, v_conditions, pressure_conditions, correction_conditions, velocity,
                                       pressure, mass_flux)};

        // Independent equations: 4*u = 1 and 4*v = 4*wall_v. Linear boundary
        // convection cancels on each opposite pair; each wall diffusion coefficient is 2.
        const double u_product{4.0 * velocity.u()[0]};
        const double v_product{4.0 * velocity.v()[0]};
        const double u_scale{1.0 + std::abs(u_product)};
        const double v_scale{4.0 * wall_v + std::abs(v_product)};
        const double v_imbalance{std::abs(4.0 * wall_v - v_product)};
        require_near(u_product, 1.0, test_tolerance, "Two-scale fixture has unresolved dominant u momentum.");
        require(v_imbalance / (u_scale + v_scale) <= options.velocity_relative_tolerance,
                "Two-scale fixture does not reproduce masking by a common momentum scale.");
        require(v_imbalance / v_scale > 0.04, "Two-scale fixture no longer has a significant relative v imbalance.");
        require(result.converged == (v_imbalance <= options.momentum_absolute_tolerance),
                "Weak v momentum was not assessed against its explicit absolute tolerance.");
        if (wall_v == 1.0e-10)
        {
            require(!result.converged, "SIMPLE accepted unresolved weak v momentum masked by the dominant u equation.");
        }
        else
        {
            // A 10% relative error at this amplitude is intentionally acceptable:
            // the independent absolute imbalance is only about 4e-21 N/m.
            require(result.converged, "Negligible absolute v imbalance did not pass the mixed criterion.");
            options.momentum_absolute_tolerance = 0.0;
            cfd::IncompressibleSimpleSolver strict_solver{mesh, 1.0, 1.0, cfd::ScalarConvectionScheme::Linear, options};
            const auto strict_result{strict_solver.solve(u_conditions, v_conditions, pressure_conditions,
                                                         correction_conditions, velocity, pressure, mass_flux)};
            require(!strict_result.converged,
                    "Zero absolute allowance must restore strict relative accuracy for a very weak component.");
        }
        require_near(result.y_momentum_relative_residual.value_or(std::numeric_limits<double>::infinity()),
                     v_imbalance / v_scale, test_tolerance, "Weak v momentum does not use its own equation scale.");
        require_near(result.y_momentum_absolute_residual.value_or(std::numeric_limits<double>::infinity()) / v_scale,
                     v_imbalance / v_scale, test_tolerance, "Weak v absolute momentum imbalance is incorrect.");
    }
}

void test_momentum_relative_and_absolute_thresholds()
{
    const SingleCellMomentumResult probe{solve_single_cell_momentum(0.3, 1.0, 0.3, 1.0e-10, 3, false, 0.0)};
    require(!probe.result.converged, "Zero absolute tolerance accepted unresolved momentum.");
    const double relative{probe.result.x_momentum_relative_residual.value_or(std::numeric_limits<double>::infinity())};
    const double absolute{probe.result.x_momentum_absolute_residual.value_or(std::numeric_limits<double>::infinity())};
    require(std::isfinite(relative) && relative > 0.0 && std::isfinite(absolute) && absolute > 0.0,
            "Threshold fixture did not report finite nonzero momentum residuals.");
    require_near(absolute, std::abs(4.0 * probe.u - 1.0), test_tolerance,
                 "Threshold fixture violates its independent momentum equation.");
    for (const double relative_tolerance :
         std::array{std::nextafter(relative, 0.0), relative,
                    std::nextafter(relative, std::numeric_limits<double>::infinity())})
    {
        const auto run{solve_single_cell_momentum(0.3, 1.0, 0.3, relative_tolerance, 3, false, 0.0)};
        require(run.result.converged == (relative_tolerance >= relative),
                "Momentum relative threshold must be inclusive and independent of the absolute branch.");
    }
    for (const double absolute_tolerance :
         std::array{std::nextafter(absolute, 0.0), absolute,
                    std::nextafter(absolute, std::numeric_limits<double>::infinity())})
    {
        const auto run{solve_single_cell_momentum(0.3, 1.0, 0.3, 1.0e-10, 3, false, absolute_tolerance)};
        require(run.result.converged == (absolute_tolerance >= absolute),
                "Momentum absolute threshold must be inclusive and independent of the relative branch.");
    }
}

void test_converged_single_cell_satisfies_independent_momentum_equation()
{
    constexpr double outer_tolerance{1.0e-10};
    for (const double alpha_u : std::array{1.0, 0.7})
    {
        const SingleCellMomentumResult run{solve_single_cell_momentum(0.3, alpha_u, 1.0e-12, outer_tolerance, 200)};
        require(run.result.converged, "Accurate single-cell momentum solve did not converge.");
        require_near(4.0 * run.u, 1.0, 2.0 * outer_tolerance,
                     "Converged velocity does not satisfy the independent equation 4*u=1.");
        require_near(run.u, 0.25, outer_tolerance, "Momentum relaxation changed the exact single-cell solution.");
        require(run.result.x_momentum_relative_residual.has_value() &&
                    run.result.y_momentum_relative_residual.has_value(),
                "Converged momentum result has no physical residual checks.");
        require(run.result.x_momentum_relative_residual.has_value() &&
                    run.result.y_momentum_relative_residual.has_value() &&
                    *run.result.x_momentum_relative_residual <= outer_tolerance &&
                    *run.result.y_momentum_relative_residual <= outer_tolerance,
                "Converged momentum result violates its physical residual tolerances.");
    }
}

} // namespace

int main()
{
    int failure_count{};

    failure_count +=
        cfd::test::run_test("SIMPLE constructor and options validation", test_constructor_and_options_validation);
    failure_count +=
        cfd::test::run_test("SIMPLE connected cell-domain precondition", test_rejects_disconnected_cell_domain);
    failure_count +=
        cfd::test::run_test("SIMPLE pressure boundary semantics", test_pressure_boundary_semantic_consistency);
    failure_count += cfd::test::run_test("SIMPLE rejects prescribed normal velocity at fixed pressure",
                                         test_rejects_fixed_pressure_with_prescribed_normal_velocity);
    failure_count += cfd::test::run_test("SIMPLE mixed velocity conditions at fixed pressure",
                                         test_fixed_pressure_mixed_velocity_conditions_by_face_orientation);
    failure_count += cfd::test::run_test("SIMPLE imposed flux and velocity compatibility",
                                         test_fixed_mass_flux_velocity_compatibility_by_face_orientation);
    failure_count += cfd::test::run_test("SIMPLE impermeable wall flux consistency",
                                         test_impermeable_wall_rejects_even_tiny_nonzero_flux);
    failure_count += cfd::test::run_test("SIMPLE oblique prescribed flux roundoff",
                                         test_prescribed_flux_roundoff_with_oblique_cancellation);
    failure_count += cfd::test::run_test("SIMPLE per-face orientation in a boundary group",
                                         test_velocity_compatibility_checks_each_orientation_in_a_boundary_group);
    failure_count += cfd::test::run_test("SIMPLE all-FixedMassFlux compatibility and gauge",
                                         test_all_fixed_mass_flux_compatibility_and_gauge_path);
    failure_count +=
        cfd::test::run_test("SIMPLE closed single-cell zero-flow gauge", test_closed_single_cell_zero_flow_gauge_path);
    failure_count +=
        cfd::test::run_test("SIMPLE FixedPressure anchored path", test_fixed_pressure_anchored_zero_flow_path);
    failure_count += cfd::test::run_test("SIMPLE solve input validation", test_input_validation_precedes_iterations);
    failure_count += cfd::test::run_test("SIMPLE momentum-relaxation fixed point",
                                         test_momentum_relaxation_preserves_the_converged_channel_solution);
    failure_count += cfd::test::run_test("SIMPLE Rhie-Chow residual before flux relaxation",
                                         test_rhie_chow_residual_is_measured_before_flux_relaxation);
    failure_count += cfd::test::run_test("SIMPLE p-prime gradient boundary mapping",
                                         test_pressure_correction_gradient_boundary_mapping);
    failure_count += cfd::test::run_test("SIMPLE completed-iteration callback", test_reports_each_completed_iteration);
    failure_count += cfd::test::run_test("SIMPLE Rhie-Chow flux relaxation", test_rhie_chow_flux_relaxation_path);
    failure_count += cfd::test::run_test("SIMPLE channel convergence",
                                         test_maximum_iteration_nonconvergence_and_channel_convergence);
    failure_count += cfd::test::run_test("SIMPLE rejects convergence while relaxed face flux is changing",
                                         test_does_not_converge_while_relaxed_face_flux_is_still_changing);
    failure_count += cfd::test::run_test("SIMPLE rejects convergence with a large pressure correction",
                                         test_does_not_converge_while_pressure_correction_remains_large);
    failure_count += cfd::test::run_test("SIMPLE rejects stagnant momentum with loose inner tolerance",
                                         test_rejects_stagnant_momentum_with_loose_inner_tolerance);
    failure_count += cfd::test::run_test("SIMPLE rejects stagnant momentum with tiny relaxation",
                                         test_rejects_stagnant_momentum_with_tiny_relaxation);
    failure_count += cfd::test::run_test("SIMPLE rejects unresolved y momentum", test_rejects_unresolved_y_momentum);
    failure_count += cfd::test::run_test("SIMPLE independent momentum scales",
                                         test_independent_momentum_scales_with_absolute_tolerance);
    failure_count += cfd::test::run_test("SIMPLE momentum relative/absolute thresholds",
                                         test_momentum_relative_and_absolute_thresholds);
    failure_count += cfd::test::run_test("SIMPLE converged independent single-cell momentum equation",
                                         test_converged_single_cell_satisfies_independent_momentum_equation);
    return cfd::test::finish_tests(failure_count, "incompressible SIMPLE solver");
}
