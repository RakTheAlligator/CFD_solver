#include "cfd/incompressible/solvers/IncompressibleSimpleSolver.hpp"

#include "cfd/field/FaceFluxField.hpp"
#include "cfd/field/ScalarBoundaryConditions.hpp"
#include "cfd/incompressible/boundary/PressureCorrectionBoundaryConditions.hpp"
#include "cfd/incompressible/pressure_velocity/MomentumPressureResponse.hpp"
#include "cfd/incompressible/pressure_velocity/PressureCorrectionReference.hpp"
#include "cfd/linear_algebra/EigenSparseMatrixPattern.hpp"
#include "cfd/linear_algebra/LinearSolveResult.hpp"
#include "cfd/math/Vector2.hpp"
#include "cfd/mesh/Face.hpp"
#include "cfd/mesh/Mesh.hpp"
#include "cfd/numerics/LeastSquaresGradient.hpp"
#include "cfd/numerics/MassFluxBalance.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace cfd
{
namespace
{

using SimpleClock = std::chrono::steady_clock;

[[nodiscard]]
double elapsed_seconds_since(const SimpleClock::time_point start) noexcept
{
    return std::chrono::duration<double>(SimpleClock::now() - start).count();
}

[[nodiscard]]
std::vector<Index> collect_boundary_face_ids(const Mesh &mesh)
{
    const auto adjacencies{mesh.face_adjacencies()};
    std::vector<Index> face_ids;
    face_ids.reserve(static_cast<Index>(
        std::ranges::count_if(adjacencies, [](const FaceAdjacency &adjacency) { return adjacency.is_boundary(); })));
    for (Index face_id = 0; face_id < mesh.face_count(); ++face_id)
    {
        if (adjacencies[face_id].is_boundary())
        {
            face_ids.push_back(face_id);
        }
    }
    return face_ids;
}

void require_connected_cell_domain(const Mesh &mesh)
{
    const Index cell_count{mesh.cell_count()};
    if (cell_count == 0)
    {
        throw std::invalid_argument("SIMPLE requires a single connected cell domain.");
    }

    std::vector<bool> reached(cell_count);
    std::vector<Index> pending_cells;
    pending_cells.reserve(cell_count);
    reached[0] = true;
    pending_cells.push_back(0);

    Index reached_cell_count{};
    const auto cell_offsets{mesh.cell_node_offsets()};
    const auto cell_faces{mesh.cell_faces()};
    const auto face_adjacencies{mesh.face_adjacencies()};
    while (!pending_cells.empty())
    {
        const Index cell_id{pending_cells.back()};
        pending_cells.pop_back();
        ++reached_cell_count;

        for (Index position = cell_offsets[cell_id]; position < cell_offsets[cell_id + 1]; ++position)
        {
            const FaceAdjacency &adjacency{face_adjacencies[cell_faces[position]]};
            if (adjacency.is_boundary())
            {
                continue;
            }

            const Index adjacent_cell{adjacency.owner == cell_id ? adjacency.neighbor : adjacency.owner};
            if (!reached[adjacent_cell])
            {
                reached[adjacent_cell] = true;
                pending_cells.push_back(adjacent_cell);
            }
        }
    }

    if (reached_cell_count != cell_count)
    {
        throw std::invalid_argument("SIMPLE requires a single connected cell domain.");
    }
}

[[nodiscard]]
double validate_positive_physical_coefficient(const double value, const char *const name)
{
    if (!std::isfinite(value) || !(value > 0.0))
    {
        throw std::invalid_argument(std::string{name} + " must be finite and strictly positive.");
    }
    return value;
}

[[nodiscard]]
IncompressibleSimpleOptions validate_options(IncompressibleSimpleOptions options)
{
    if (options.maximum_iterations == 0)
    {
        throw std::invalid_argument("SIMPLE maximum iterations must be nonzero.");
    }
    if (!std::isfinite(options.momentum_relaxation_factor) || !(options.momentum_relaxation_factor > 0.0) ||
        !(options.momentum_relaxation_factor <= 1.0))
    {
        throw std::invalid_argument("SIMPLE momentum relaxation factor must be finite and in (0, 1].");
    }
    if (!std::isfinite(options.pressure_relaxation_factor) || !(options.pressure_relaxation_factor > 0.0) ||
        !(options.pressure_relaxation_factor <= 1.0))
    {
        throw std::invalid_argument("SIMPLE pressure relaxation factor must be finite and in (0, 1].");
    }
    if (!std::isfinite(options.rhie_chow_flux_relaxation_factor) || !(options.rhie_chow_flux_relaxation_factor > 0.0) ||
        !(options.rhie_chow_flux_relaxation_factor <= 1.0))
    {
        throw std::invalid_argument("SIMPLE Rhie-Chow flux relaxation factor must be finite and in (0, 1].");
    }
    if (!std::isfinite(options.velocity_relative_tolerance) || !(options.velocity_relative_tolerance > 0.0) ||
        !(options.velocity_relative_tolerance < 1.0))
    {
        throw std::invalid_argument("SIMPLE velocity relative tolerance must be finite and in (0, 1).");
    }
    if (!std::isfinite(options.rhie_chow_flux_relative_tolerance) ||
        !(options.rhie_chow_flux_relative_tolerance > 0.0) || !(options.rhie_chow_flux_relative_tolerance < 1.0))
    {
        throw std::invalid_argument("SIMPLE Rhie-Chow flux relative tolerance must be finite and in (0, 1).");
    }
    if (!std::isfinite(options.continuity_relative_tolerance) || !(options.continuity_relative_tolerance > 0.0) ||
        !(options.continuity_relative_tolerance < 1.0))
    {
        throw std::invalid_argument("SIMPLE continuity relative tolerance must be finite and in (0, 1).");
    }
    if (!std::isfinite(options.momentum_absolute_tolerance) || options.momentum_absolute_tolerance < 0.0)
    {
        throw std::invalid_argument("SIMPLE momentum absolute tolerance must be finite and non-negative.");
    }
    return options;
}

void validate_field_cardinalities(const Mesh &mesh, const CellVelocityField &velocity, const CellScalarField &pressure,
                                  const FaceFluxField &mass_flux)
{
    const Index cell_count{mesh.cell_count()};
    if (velocity.size() != cell_count)
    {
        throw std::invalid_argument("SIMPLE velocity cardinality must match the Mesh cell count.");
    }
    if (pressure.size() != cell_count)
    {
        throw std::invalid_argument("SIMPLE pressure cardinality must match the Mesh cell count.");
    }
    if (mass_flux.size() != mesh.face_count())
    {
        throw std::invalid_argument("SIMPLE mass-flux cardinality must match the Mesh face count.");
    }
}

void validate_boundary_cardinalities(
    const Mesh &mesh, const ScalarBoundaryConditions &u_boundary_conditions,
    const ScalarBoundaryConditions &v_boundary_conditions, const ScalarBoundaryConditions &pressure_boundary_conditions,
    const PressureCorrectionBoundaryConditions &pressure_correction_boundary_conditions)
{
    const Index boundary_count{mesh.boundary_groups().size()};
    if (u_boundary_conditions.size() != boundary_count || v_boundary_conditions.size() != boundary_count ||
        pressure_boundary_conditions.size() != boundary_count ||
        pressure_correction_boundary_conditions.size() != boundary_count)
    {
        throw std::invalid_argument("SIMPLE boundary-condition counts must match the Mesh boundary count.");
    }
}

void validate_initial_values(const CellVelocityField &velocity, const CellScalarField &pressure,
                             const FaceFluxField &mass_flux)
{
    for (Index cell_id = 0; cell_id < velocity.size(); ++cell_id)
    {
        if (!std::isfinite(velocity.u()[cell_id]) || !std::isfinite(velocity.v()[cell_id]))
        {
            throw std::invalid_argument("SIMPLE initial velocity values must be finite.");
        }
        if (!std::isfinite(pressure[cell_id]))
        {
            throw std::invalid_argument("SIMPLE initial pressure values must be finite.");
        }
    }
    for (const double flux : mass_flux.values())
    {
        if (!std::isfinite(flux))
        {
            throw std::invalid_argument("SIMPLE initial mass-flux values must be finite.");
        }
    }
}

[[nodiscard]]
bool validate_pressure_boundary_semantics(
    const ScalarBoundaryConditions &pressure_boundary_conditions,
    const PressureCorrectionBoundaryConditions &pressure_correction_boundary_conditions)
{
    bool has_fixed_pressure{};
    for (BoundaryId boundary_id = 0; boundary_id < pressure_boundary_conditions.size(); ++boundary_id)
    {
        const ScalarBoundaryConditionType physical_type{pressure_boundary_conditions[boundary_id].type};
        switch (pressure_correction_boundary_conditions[boundary_id])
        {
        case PressureCorrectionBoundaryConditionType::FixedMassFlux:
            if (physical_type != ScalarBoundaryConditionType::Neumann)
            {
                throw std::invalid_argument(
                    "SIMPLE FixedMassFlux pressure correction requires a physical pressure Neumann condition.");
            }
            break;

        case PressureCorrectionBoundaryConditionType::FixedPressure:
            if (physical_type != ScalarBoundaryConditionType::Dirichlet)
            {
                throw std::invalid_argument(
                    "SIMPLE FixedPressure pressure correction requires a physical pressure Dirichlet condition.");
            }
            has_fixed_pressure = true;
            break;
        }
    }
    return has_fixed_pressure;
}

void validate_velocity_boundary_compatibility(
    const Mesh &mesh, const std::span<const Index> boundary_face_ids, const double density,
    const ScalarBoundaryConditions &u_boundary_conditions, const ScalarBoundaryConditions &v_boundary_conditions,
    const PressureCorrectionBoundaryConditions &pressure_correction_boundary_conditions, const FaceFluxField &mass_flux)
{
    const auto boundary_ids{mesh.face_boundary_ids()};
    const auto area_vectors{mesh.face_area_vectors()};
    constexpr long double relative_roundoff{64.0L * std::numeric_limits<double>::epsilon()};
    for (const Index face_id : boundary_face_ids)
    {
        const BoundaryId boundary_id{boundary_ids[face_id]};
        const Vector2 &area_vector{area_vectors[face_id]};
        const ScalarBoundaryCondition &u_condition{u_boundary_conditions[boundary_id]};
        const ScalarBoundaryCondition &v_condition{v_boundary_conditions[boundary_id]};
        // Only Cartesian components with a nonzero normal projection constrain
        // normal velocity. Neumann data leave their boundary value free.
        const bool normal_velocity_prescribed{
            (area_vector.x == 0.0 || u_condition.type == ScalarBoundaryConditionType::Dirichlet) &&
            (area_vector.y == 0.0 || v_condition.type == ScalarBoundaryConditionType::Dirichlet)};
        if (!normal_velocity_prescribed)
        {
            continue;
        }
        switch (pressure_correction_boundary_conditions[boundary_id])
        {
        case PressureCorrectionBoundaryConditionType::FixedPressure:
            throw std::invalid_argument("SIMPLE FixedPressure boundary face " + std::to_string(face_id) +
                                        " (BoundaryId " + std::to_string(boundary_id) +
                                        ") cannot also prescribe normal velocity by Dirichlet.");

        case PressureCorrectionBoundaryConditionType::FixedMassFlux: {
            const long double x_flux{
                area_vector.x == 0.0 ? 0.0L : static_cast<long double>(density) * u_condition.value * area_vector.x};
            const long double y_flux{
                area_vector.y == 0.0 ? 0.0L : static_cast<long double>(density) * v_condition.value * area_vector.y};
            const long double prescribed_flux{x_flux + y_flux};
            const long double supplied_flux{mass_flux[face_id]};
            // Roundoff allowance for the supplied value and the dot-product
            // terms, including cancellation; no unit-dependent absolute floor.
            const long double tolerance{relative_roundoff *
                                        (std::abs(supplied_flux) + std::abs(x_flux) + std::abs(y_flux))};
            if (!std::isfinite(prescribed_flux) || !std::isfinite(tolerance) ||
                std::abs(supplied_flux - prescribed_flux) > tolerance)
            {
                throw std::invalid_argument("SIMPLE FixedMassFlux boundary face " + std::to_string(face_id) +
                                            " (BoundaryId " + std::to_string(boundary_id) +
                                            ") has mass flux incompatible with its prescribed normal velocity.");
            }
            break;
        }
        }
    }
}

[[nodiscard]]
ScalarBoundaryConditions make_pressure_correction_gradient_boundary_conditions(
    const PressureCorrectionBoundaryConditions &pressure_correction_boundary_conditions)
{
    std::vector<ScalarBoundaryCondition> conditions;
    conditions.reserve(pressure_correction_boundary_conditions.size());
    for (BoundaryId boundary_id = 0; boundary_id < pressure_correction_boundary_conditions.size(); ++boundary_id)
    {
        switch (pressure_correction_boundary_conditions[boundary_id])
        {
        case PressureCorrectionBoundaryConditionType::FixedMassFlux:
            conditions.emplace_back(ScalarBoundaryConditionType::Neumann, 0.0);
            break;

        case PressureCorrectionBoundaryConditionType::FixedPressure:
            conditions.emplace_back(ScalarBoundaryConditionType::Dirichlet, 0.0);
            break;
        }
    }
    return {pressure_correction_boundary_conditions.size(), std::move(conditions)};
}

void validate_fixed_mass_flux_compatibility(const std::span<const Index> boundary_face_ids,
                                            const FaceFluxField &mass_flux)
{
    long double boundary_flux_sum{};
    long double boundary_flux_magnitude{};
    for (const Index face_id : boundary_face_ids)
    {
        const long double flux{mass_flux[face_id]};
        boundary_flux_sum += flux;
        boundary_flux_magnitude += std::abs(flux);
    }

    constexpr long double relative_tolerance{64.0L * std::numeric_limits<double>::epsilon()};
    const long double compatibility_tolerance{relative_tolerance * boundary_flux_magnitude};
    if (std::abs(boundary_flux_sum) > compatibility_tolerance)
    {
        throw std::runtime_error("SIMPLE all-FixedMassFlux boundary flow is globally incompatible.");
    }
}

[[nodiscard]]
double relative_velocity_change(const CellVelocityField &velocity, const CellVelocityField &previous_velocity)
{
    double maximum_change{};
    double velocity_scale{};
    for (Index cell_id = 0; cell_id < velocity.size(); ++cell_id)
    {
        const double new_magnitude{std::hypot(velocity.u()[cell_id], velocity.v()[cell_id])};
        const double old_magnitude{std::hypot(previous_velocity.u()[cell_id], previous_velocity.v()[cell_id])};
        const double change_magnitude{std::hypot(velocity.u()[cell_id] - previous_velocity.u()[cell_id],
                                                 velocity.v()[cell_id] - previous_velocity.v()[cell_id])};
        maximum_change = std::max(maximum_change, change_magnitude);
        velocity_scale = std::max({velocity_scale, new_magnitude, old_magnitude});
    }
    if (velocity_scale == 0.0)
    {
        return maximum_change == 0.0 ? 0.0 : std::numeric_limits<double>::infinity();
    }
    return maximum_change / velocity_scale;
}

struct ContinuityDiagnostics
{
    double relative_residual{};
    double maximum_imbalance{};
};

[[nodiscard]]
ContinuityDiagnostics compute_continuity_diagnostics(const std::span<const double> mass_imbalance,
                                                     const FaceFluxField &mass_flux)
{
    double imbalance_sum{};
    double maximum_imbalance{};
    for (const double imbalance : mass_imbalance)
    {
        const double magnitude{std::abs(imbalance)};
        imbalance_sum += magnitude;
        maximum_imbalance = std::max(maximum_imbalance, magnitude);
    }

    double flux_sum{};
    for (const double flux : mass_flux.values())
    {
        flux_sum += std::abs(flux);
    }
    if (flux_sum == 0.0)
    {
        return {imbalance_sum == 0.0 ? 0.0 : std::numeric_limits<double>::infinity(), maximum_imbalance};
    }
    return {imbalance_sum / flux_sum, maximum_imbalance};
}

[[nodiscard]]
double maximum_absolute_value(const CellScalarField &field)
{
    double maximum{};
    for (const double value : field.values())
    {
        maximum = std::max(maximum, std::abs(value));
    }
    return maximum;
}

void require_converged(const LinearSolveResult &result, const char *const system_name)
{
    if (!result.converged)
    {
        throw std::runtime_error(std::string{"SIMPLE "} + system_name + " linear solve did not converge.");
    }
}

[[nodiscard]]
double normalized_equation_imbalance(const ScalarLinearSystem &system, const std::span<const double> values,
                                     const std::span<double> matrix_product_workspace)
{
    system.apply_matrix(values, matrix_product_workspace);

    long double imbalance_sum{};
    long double normalization_sum{};
    const auto rhs{system.rhs()};
    for (Index cell_id = 0; cell_id < system.cell_count(); ++cell_id)
    {
        const long double rhs_value{rhs[cell_id]};
        const long double matrix_product{matrix_product_workspace[cell_id]};
        imbalance_sum += std::abs(rhs_value - matrix_product);
        normalization_sum += std::abs(rhs_value) + std::abs(matrix_product);
    }

    if (normalization_sum == 0.0L)
    {
        return 0.0;
    }
    return static_cast<double>(imbalance_sum / normalization_sum);
}

struct MomentumResidual
{
    double absolute{};
    double relative{};
};

[[nodiscard]]
std::pair<MomentumResidual, MomentumResidual> physical_momentum_residuals(
    const ScalarLinearSystem &u_system, const ScalarLinearSystem &v_system, const CellVelocityField &velocity,
    const std::span<double> matrix_product_workspace)
{
    const auto component_imbalance = [&](const ScalarLinearSystem &system,
                                         const std::span<const double> values) -> MomentumResidual {
        system.apply_matrix(values, matrix_product_workspace);
        long double imbalance_sum{};
        long double physical_scale{};
        const auto rhs{system.rhs()};
        for (Index cell_id = 0; cell_id < system.cell_count(); ++cell_id)
        {
            const long double rhs_value{rhs[cell_id]};
            const long double matrix_product{matrix_product_workspace[cell_id]};
            if (!std::isfinite(rhs_value) || !std::isfinite(matrix_product))
            {
                throw std::runtime_error("SIMPLE physical momentum residual contains non-finite values.");
            }
            imbalance_sum += std::abs(rhs_value - matrix_product);
            physical_scale += std::abs(rhs_value) + std::abs(matrix_product);
        }
        if (!std::isfinite(imbalance_sum) || !std::isfinite(physical_scale) ||
            imbalance_sum > static_cast<long double>(std::numeric_limits<double>::max()))
        {
            throw std::runtime_error("SIMPLE physical momentum residual contains non-finite values.");
        }
        const double absolute{static_cast<double>(imbalance_sum)};
        const double relative{physical_scale == 0.0L
                                  ? (imbalance_sum == 0.0L ? 0.0 : std::numeric_limits<double>::infinity())
                                  : static_cast<double>(imbalance_sum / physical_scale)};
        return {absolute, relative};
    };

    const MomentumResidual u_residual{component_imbalance(u_system, velocity.u().values())};
    const MomentumResidual v_residual{component_imbalance(v_system, velocity.v().values())};
    return {u_residual, v_residual};
}

} // namespace

IncompressibleSimpleSolver::IncompressibleSimpleSolver(BorrowedMesh mesh_ref, const double density,
                                                       const double dynamic_viscosity,
                                                       const ScalarConvectionScheme convection_scheme,
                                                       IncompressibleSimpleOptions options)
    : IncompressibleSimpleSolver(mesh_ref, density, dynamic_viscosity, convection_scheme, ScalarConvectionLimiter::None,
                                 options)
{
}

IncompressibleSimpleSolver::IncompressibleSimpleSolver(BorrowedMesh mesh_ref, const double density,
                                                       const double dynamic_viscosity,
                                                       const ScalarConvectionScheme convection_scheme,
                                                       const ScalarConvectionLimiter convection_limiter,
                                                       IncompressibleSimpleOptions options)
    : mesh_(mesh_ref), density_(validate_positive_physical_coefficient(density, "SIMPLE density")),
      options_(validate_options(options)), boundary_face_ids_(collect_boundary_face_ids(mesh_ref.get())),
      matrix_pattern_(std::make_shared<EigenSparseMatrixPattern>(mesh_ref)),
      u_momentum_solver_(matrix_pattern_, options_.momentum_linear_solver),
      v_momentum_solver_(matrix_pattern_, options_.momentum_linear_solver),
      pressure_correction_solver_(matrix_pattern_, options_.pressure_correction_linear_solver),
      momentum_assembler_(mesh_ref,
                          validate_positive_physical_coefficient(dynamic_viscosity, "SIMPLE dynamic viscosity"),
                          convection_scheme, convection_limiter),
      internal_face_interpolation_(mesh_ref, density_), boundary_face_interpolation_(mesh_ref, density_),
      pressure_correction_assembler_(mesh_ref), pressure_velocity_corrector_(mesh_ref),
      previous_velocity_(mesh_ref.get().cell_count()), previous_mass_flux_(mesh_ref.get().face_count()),
      u_gradient_(mesh_ref.get().cell_count()), v_gradient_(mesh_ref.get().cell_count()),
      pressure_gradient_(mesh_ref.get().cell_count()), pressure_correction_gradient_(mesh_ref.get().cell_count()),
      momentum_response_(mesh_ref.get().cell_count()), face_pressure_response_(mesh_ref.get().face_count()),
      pressure_correction_(mesh_ref.get().cell_count()), mass_imbalance_(mesh_ref.get().cell_count()),
      momentum_matrix_product_workspace_(mesh_ref.get().cell_count()), u_momentum_system_(mesh_ref),
      v_momentum_system_(mesh_ref), pressure_correction_system_(mesh_ref)
{
    require_connected_cell_domain(mesh_ref.get());
}

IncompressibleSimpleResult IncompressibleSimpleSolver::solve(
    const ScalarBoundaryConditions &u_boundary_conditions, const ScalarBoundaryConditions &v_boundary_conditions,
    const ScalarBoundaryConditions &pressure_boundary_conditions,
    const PressureCorrectionBoundaryConditions &pressure_correction_boundary_conditions, CellVelocityField &velocity,
    CellScalarField &pressure, FaceFluxField &mass_flux, const SimpleIterationCallback &iteration_callback)
{
    const Mesh &mesh{mesh_.get()};
    const SimpleClock::time_point solve_start{SimpleClock::now()};
    SimpleTimingBreakdown timings;

    validate_field_cardinalities(mesh, velocity, pressure, mass_flux);
    validate_boundary_cardinalities(mesh, u_boundary_conditions, v_boundary_conditions, pressure_boundary_conditions,
                                    pressure_correction_boundary_conditions);
    validate_initial_values(velocity, pressure, mass_flux);
    const bool has_fixed_pressure{
        validate_pressure_boundary_semantics(pressure_boundary_conditions, pressure_correction_boundary_conditions)};
    validate_velocity_boundary_compatibility(mesh, boundary_face_ids_, density_, u_boundary_conditions,
                                             v_boundary_conditions, pressure_correction_boundary_conditions, mass_flux);
    const ScalarBoundaryConditions pressure_correction_gradient_boundary_conditions{
        make_pressure_correction_gradient_boundary_conditions(pressure_correction_boundary_conditions)};
    if (!has_fixed_pressure)
    {
        validate_fixed_mass_flux_compatibility(boundary_face_ids_, mass_flux);
    }

    IncompressibleSimpleResult result{};
    for (Index iteration = 0; iteration < options_.maximum_iterations; ++iteration)
    {
        const Index iteration_count{iteration + 1};
        std::copy(velocity.u().values().begin(), velocity.u().values().end(), previous_velocity_.u().values().begin());
        std::copy(velocity.v().values().begin(), velocity.v().values().end(), previous_velocity_.v().values().begin());

        const SimpleClock::time_point velocity_gradient_start{SimpleClock::now()};
        compute_least_squares_gradient(mesh, previous_velocity_.u(), u_boundary_conditions, u_gradient_);
        compute_least_squares_gradient(mesh, previous_velocity_.v(), v_boundary_conditions, v_gradient_);
        timings.velocity_gradient_reconstruction_seconds += elapsed_seconds_since(velocity_gradient_start);

        const SimpleClock::time_point pressure_gradient_start{SimpleClock::now()};
        compute_least_squares_gradient(mesh, pressure, pressure_boundary_conditions, pressure_gradient_);
        timings.pressure_gradient_reconstruction_seconds += elapsed_seconds_since(pressure_gradient_start);

        const SimpleClock::time_point momentum_assembly_start{SimpleClock::now()};
        momentum_assembler_.assemble(previous_velocity_, u_gradient_, v_gradient_, pressure_gradient_,
                                     u_boundary_conditions, v_boundary_conditions, mass_flux,
                                     options_.momentum_relaxation_factor, u_momentum_system_, v_momentum_system_);
        timings.momentum_assembly_seconds += elapsed_seconds_since(momentum_assembly_start);

        const SimpleClock::time_point momentum_residual_start{SimpleClock::now()};
        const double x_velocity_equation_residual{normalized_equation_imbalance(
            u_momentum_system_, previous_velocity_.u().values(), momentum_matrix_product_workspace_)};
        const double y_velocity_equation_residual{normalized_equation_imbalance(
            v_momentum_system_, previous_velocity_.v().values(), momentum_matrix_product_workspace_)};
        timings.momentum_residual_diagnostics_seconds += elapsed_seconds_since(momentum_residual_start);

        const SimpleClock::time_point u_matrix_preparation_start{SimpleClock::now()};
        u_momentum_solver_.compute_matrix(u_momentum_system_);
        timings.momentum_matrix_preparation_seconds += elapsed_seconds_since(u_matrix_preparation_start);

        const SimpleClock::time_point u_solve_start{SimpleClock::now()};
        const LinearSolveResult u_solve{u_momentum_solver_.solve(u_momentum_system_.rhs(), velocity.u().values())};
        timings.u_momentum_linear_solve_seconds += elapsed_seconds_since(u_solve_start);
        require_converged(u_solve, "u-momentum");

        const SimpleClock::time_point v_matrix_preparation_start{SimpleClock::now()};
        v_momentum_solver_.compute_matrix(v_momentum_system_);
        timings.momentum_matrix_preparation_seconds += elapsed_seconds_since(v_matrix_preparation_start);

        const SimpleClock::time_point v_solve_start{SimpleClock::now()};
        const LinearSolveResult v_solve{v_momentum_solver_.solve(v_momentum_system_.rhs(), velocity.v().values())};
        timings.v_momentum_linear_solve_seconds += elapsed_seconds_since(v_solve_start);
        require_converged(v_solve, "v-momentum");

        const SimpleClock::time_point momentum_response_start{SimpleClock::now()};
        compute_momentum_pressure_response(mesh, u_momentum_system_, v_momentum_system_, momentum_response_);
        timings.momentum_pressure_response_seconds += elapsed_seconds_since(momentum_response_start);
        const bool relax_momentum{options_.momentum_relaxation_factor != 1.0};
        const bool relax_rhie_chow_flux{options_.rhie_chow_flux_relaxation_factor != 1.0};
        const bool preserve_previous_mass_flux{relax_momentum || relax_rhie_chow_flux};

        const SimpleClock::time_point rhie_chow_start{SimpleClock::now()};
        if (preserve_previous_mass_flux)
        {
            std::copy(mass_flux.values().begin(), mass_flux.values().end(), previous_mass_flux_.values().begin());
        }
        internal_face_interpolation_.update_internal_faces(
            velocity, previous_velocity_, pressure, pressure_gradient_, momentum_response_, previous_mass_flux_,
            options_.momentum_relaxation_factor, mass_flux, face_pressure_response_);
        boundary_face_interpolation_.update_fixed_pressure_boundaries(
            velocity, previous_velocity_, pressure, pressure_gradient_, momentum_response_,
            pressure_boundary_conditions, pressure_correction_boundary_conditions, previous_mass_flux_,
            options_.momentum_relaxation_factor, mass_flux, face_pressure_response_);
        std::optional<double> rhie_chow_flux_relative_residual;
        if (preserve_previous_mass_flux)
        {
            const double relaxation_factor{options_.rhie_chow_flux_relaxation_factor};
            const auto face_adjacencies{mesh.face_adjacencies()};
            const auto face_boundary_ids{mesh.face_boundary_ids()};

            double maximum_flux_change{};
            double flux_scale{};

            for (Index face_id = 0; face_id < mesh.face_count(); ++face_id)
            {
                if (face_adjacencies[face_id].is_boundary())
                {
                    switch (pressure_correction_boundary_conditions[face_boundary_ids[face_id]])
                    {
                    case PressureCorrectionBoundaryConditionType::FixedMassFlux:
                        continue;

                    case PressureCorrectionBoundaryConditionType::FixedPressure:
                        break;
                    }
                }

                const double unrelaxed_flux{mass_flux[face_id]};
                const double previous_flux{previous_mass_flux_[face_id]};

                maximum_flux_change = std::max(maximum_flux_change, std::abs(unrelaxed_flux - previous_flux));

                flux_scale = std::max({flux_scale, std::abs(unrelaxed_flux), std::abs(previous_flux)});

                if (relax_rhie_chow_flux)
                {
                    mass_flux[face_id] = relaxation_factor * unrelaxed_flux + (1.0 - relaxation_factor) * previous_flux;
                }
            }

            if (flux_scale == 0.0)
            {
                rhie_chow_flux_relative_residual =
                    maximum_flux_change == 0.0 ? 0.0 : std::numeric_limits<double>::infinity();
            }
            else
            {
                rhie_chow_flux_relative_residual = maximum_flux_change / flux_scale;
            }
        }
        timings.rhie_chow_interpolation_seconds += elapsed_seconds_since(rhie_chow_start);

        const SimpleClock::time_point pressure_assembly_start{SimpleClock::now()};
        pressure_correction_assembler_.assemble(mass_flux, pressure_correction_boundary_conditions,
                                                face_pressure_response_, pressure_correction_system_);
        timings.pressure_correction_assembly_seconds += elapsed_seconds_since(pressure_assembly_start);

        const SimpleClock::time_point provisional_continuity_start{SimpleClock::now()};
        const ContinuityDiagnostics provisional_continuity{
            compute_continuity_diagnostics(pressure_correction_system_.rhs(), mass_flux)};
        timings.provisional_continuity_diagnostics_seconds += elapsed_seconds_since(provisional_continuity_start);
        if (!has_fixed_pressure)
        {
            apply_zero_pressure_correction_reference(0, pressure_correction_system_);
        }

        std::fill(pressure_correction_.values().begin(), pressure_correction_.values().end(), 0.0);
        const SimpleClock::time_point pressure_matrix_preparation_start{SimpleClock::now()};
        pressure_correction_solver_.compute_matrix(pressure_correction_system_);
        timings.pressure_correction_matrix_preparation_seconds +=
            elapsed_seconds_since(pressure_matrix_preparation_start);

        const SimpleClock::time_point pressure_solve_start{SimpleClock::now()};
        const LinearSolveResult pressure_correction_solve{
            pressure_correction_solver_.solve(pressure_correction_system_.rhs(), pressure_correction_.values())};
        timings.pressure_correction_linear_solve_seconds += elapsed_seconds_since(pressure_solve_start);
        require_converged(pressure_correction_solve, "pressure-correction");

        const SimpleClock::time_point pressure_correction_gradient_start{SimpleClock::now()};
        compute_least_squares_gradient(mesh, pressure_correction_, pressure_correction_gradient_boundary_conditions,
                                       pressure_correction_gradient_);
        timings.pressure_correction_gradient_reconstruction_seconds +=
            elapsed_seconds_since(pressure_correction_gradient_start);

        const SimpleClock::time_point field_correction_start{SimpleClock::now()};
        pressure_velocity_corrector_.correct_face_mass_flux(
            pressure_correction_, pressure_correction_boundary_conditions, face_pressure_response_, mass_flux);
        pressure_velocity_corrector_.correct_velocity(pressure_correction_gradient_, momentum_response_, velocity);
        pressure_velocity_corrector_.correct_pressure(pressure_correction_, options_.pressure_relaxation_factor,
                                                      pressure);
        timings.field_correction_seconds += elapsed_seconds_since(field_correction_start);

        const SimpleClock::time_point convergence_diagnostics_start{SimpleClock::now()};
        compute_cell_mass_imbalance(mesh, mass_flux, mass_imbalance_);

        const ContinuityDiagnostics continuity{compute_continuity_diagnostics(mass_imbalance_.values(), mass_flux)};
        result = {
            false,
            iteration_count,
            relative_velocity_change(velocity, previous_velocity_),
            rhie_chow_flux_relative_residual,
            provisional_continuity.relative_residual,
            continuity.relative_residual,
            continuity.maximum_imbalance,
            maximum_absolute_value(pressure_correction_),
            timings,
        };
        result.converged = result.velocity_relative_change <= options_.velocity_relative_tolerance &&
                           (!result.rhie_chow_flux_relative_residual ||
                            *result.rhie_chow_flux_relative_residual <= options_.rhie_chow_flux_relative_tolerance) &&
                           result.provisional_continuity_relative_residual <= options_.continuity_relative_tolerance;
        timings.convergence_diagnostics_seconds += elapsed_seconds_since(convergence_diagnostics_start);
        if (result.converged)
        {
            const SimpleClock::time_point current_velocity_gradient_start{SimpleClock::now()};
            compute_least_squares_gradient(mesh, velocity.u(), u_boundary_conditions, u_gradient_);
            compute_least_squares_gradient(mesh, velocity.v(), v_boundary_conditions, v_gradient_);
            timings.velocity_gradient_reconstruction_seconds += elapsed_seconds_since(current_velocity_gradient_start);

            const SimpleClock::time_point current_pressure_gradient_start{SimpleClock::now()};
            compute_least_squares_gradient(mesh, pressure, pressure_boundary_conditions, pressure_gradient_);
            timings.pressure_gradient_reconstruction_seconds += elapsed_seconds_since(current_pressure_gradient_start);

            const SimpleClock::time_point physical_assembly_start{SimpleClock::now()};
            momentum_assembler_.assemble(velocity, u_gradient_, v_gradient_, pressure_gradient_, u_boundary_conditions,
                                         v_boundary_conditions, mass_flux, 1.0, u_momentum_system_, v_momentum_system_);
            timings.momentum_assembly_seconds += elapsed_seconds_since(physical_assembly_start);

            const SimpleClock::time_point physical_residual_start{SimpleClock::now()};
            const auto [u_residual, v_residual]{physical_momentum_residuals(
                u_momentum_system_, v_momentum_system_, velocity, momentum_matrix_product_workspace_)};
            result.x_momentum_relative_residual = u_residual.relative;
            result.y_momentum_relative_residual = v_residual.relative;
            result.x_momentum_absolute_residual = u_residual.absolute;
            result.y_momentum_absolute_residual = v_residual.absolute;
            const auto component_converged = [this](const MomentumResidual &residual) {
                return std::isfinite(residual.relative) && std::isfinite(residual.absolute) &&
                       (residual.relative <= options_.velocity_relative_tolerance ||
                        residual.absolute <= options_.momentum_absolute_tolerance);
            };
            result.converged = component_converged(u_residual) && component_converged(v_residual);
            timings.momentum_residual_diagnostics_seconds += elapsed_seconds_since(physical_residual_start);
        }
        const SimpleIterationInfo iteration_info{
            .iteration = iteration_count,
            .u_solve = u_solve,
            .v_solve = v_solve,
            .pressure_correction_solve = pressure_correction_solve,
            .x_velocity_equation_residual = x_velocity_equation_residual,
            .y_velocity_equation_residual = y_velocity_equation_residual,
            .velocity_relative_change = result.velocity_relative_change,
            .rhie_chow_flux_relative_residual = result.rhie_chow_flux_relative_residual,
            .provisional_continuity_relative_residual = result.provisional_continuity_relative_residual,
            .corrected_continuity_relative_residual = result.continuity_relative_residual,
            .maximum_pressure_correction = result.maximum_pressure_correction,
            .x_momentum_relative_residual = result.x_momentum_relative_residual,
            .y_momentum_relative_residual = result.y_momentum_relative_residual,
            .x_momentum_absolute_residual = result.x_momentum_absolute_residual,
            .y_momentum_absolute_residual = result.y_momentum_absolute_residual,
        };
        if (iteration_callback)
        {
            iteration_callback(iteration_info);
            static_cast<void>(mesh_.get());
        }
        if (result.converged)
        {
            timings.total_seconds = elapsed_seconds_since(solve_start);
            result.timings = timings;
            return result;
        }
    }
    timings.total_seconds = elapsed_seconds_since(solve_start);
    result.timings = timings;
    return result;
}

} // namespace cfd
