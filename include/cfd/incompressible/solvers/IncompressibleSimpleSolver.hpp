#pragma once

#include "cfd/mesh/BorrowedMesh.hpp"

#include "cfd/field/CellScalarField.hpp"
#include "cfd/field/CellVectorField.hpp"
#include "cfd/field/CellVelocityField.hpp"
#include "cfd/field/FaceFluxField.hpp"
#include "cfd/incompressible/pressure_velocity/CellMomentumPressureResponse.hpp"
#include "cfd/incompressible/pressure_velocity/FacePressureResponseField.hpp"
#include "cfd/incompressible/pressure_velocity/IncompressiblePressureCorrectionAssembler.hpp"
#include "cfd/incompressible/pressure_velocity/IncompressiblePressureVelocityCorrection.hpp"
#include "cfd/incompressible/pressure_velocity/RhieChowBoundaryFaceInterpolation.hpp"
#include "cfd/incompressible/pressure_velocity/RhieChowInternalFaceInterpolation.hpp"
#include "cfd/incompressible/spatial/IncompressibleMomentumAssembler.hpp"
#include "cfd/linear_algebra/EigenBiCGSTABSolver.hpp"
#include "cfd/linear_algebra/EigenConjugateGradientSolver.hpp"
#include "cfd/linear_algebra/ScalarLinearSystem.hpp"
#include "cfd/mesh/Types.hpp"
#include "cfd/numerics/transport/ScalarConvectionOperator.hpp"

#include <functional>
#include <memory>
#include <optional>
#include <vector>

namespace cfd
{

class Mesh;
class PressureCorrectionBoundaryConditions;
class ScalarBoundaryConditions;

/// Controls for the steady incompressible SIMPLE iteration.
struct IncompressibleSimpleOptions
{
    Index maximum_iterations{500};
    /// Algebraic momentum-equation relaxation factor in `(0, 1]`.
    double momentum_relaxation_factor{1.0};
    double pressure_relaxation_factor{0.3};
    /// Relaxes computed integrated owner-oriented Rhie-Chow mass fluxes before pressure correction.
    ///
    /// Internal and `FixedPressure` boundary faces use
    /// `F_provisional = alpha_rc * F_Majumdar + (1 - alpha_rc) * F_previous`,
    /// where `F_previous` is the corrected flux from the preceding iteration.
    /// `FixedMassFlux` boundary values and face pressure-response coefficients
    /// are unchanged. A value of one preserves the unrelaxed path.
    double rhie_chow_flux_relaxation_factor{1.0};
    /// Tolerance for velocity change and both unrelaxed physical momentum residuals.
    double velocity_relative_tolerance{1.0e-8};
    /// Relative tolerance for the Rhie-Chow face-flux fixed-point residual.
    double rhie_chow_flux_relative_tolerance{1.0e-8};
    /// Tolerance for provisional continuity, which controls outer convergence.
    double continuity_relative_tolerance{1.0e-10};
    BiCGSTABOptions momentum_linear_solver{};
    ConjugateGradientOptions pressure_correction_linear_solver{};
    /// Absolute tolerance for each sum of integrated unrelaxed momentum imbalances.
    ///
    /// Finite and non-negative; zero disables the absolute allowance for nonzero
    /// imbalance. Units are force per unit depth (N/m for SI inputs). This is a
    /// domain sum, not a per-cell bound; mesh-dependent accumulated errors and
    /// physical scales require a problem-appropriate value.
    double momentum_absolute_tolerance{1.0e-12};
};

/// Linear-solve outcomes and nonlinear diagnostics for one completed SIMPLE iteration.
///
/// The x- and y-velocity equation residuals are normalized assembled-momentum
/// imbalances `sum(|b - A*x|) / (sum(|b|) + sum(|A*x|))`, evaluated with the
/// iteration-start velocity before the corresponding linear solve. They are
/// Fluent-like outer monitoring quantities, not Eigen inner-solver residuals
/// or the unrelaxed physical momentum convergence checks below.
struct SimpleIterationInfo
{
    Index iteration{};
    LinearSolveResult u_solve{};
    LinearSolveResult v_solve{};
    LinearSolveResult pressure_correction_solve{};
    double x_velocity_equation_residual{};
    double y_velocity_equation_residual{};
    double velocity_relative_change{};
    /// Relative fixed-point residual, absent when both flux and momentum relaxation equal one.
    std::optional<double> rhie_chow_flux_relative_residual{};
    /// Default continuity monitor: provisional continuity before pressure correction.
    double provisional_continuity_relative_residual{};
    double corrected_continuity_relative_residual{};
    double maximum_pressure_correction{};
    /// Current-state unrelaxed momentum checks; absent if not evaluated this iteration.
    /// Each component uses `sum(|b - A*U|) / sum(|b| + |A*U|)` with its own
    /// unrelaxed equation scale, without a cross-component floor. A zero scale gives zero for
    /// zero imbalance, infinity otherwise. No algebraic relaxation terms enter.
    std::optional<double> x_momentum_relative_residual{};
    std::optional<double> y_momentum_relative_residual{};
    /// Sums of absolute integrated momentum imbalances, in force per unit depth.
    /// Present on exactly the same iterations as the relative checks.
    std::optional<double> x_momentum_absolute_residual{};
    std::optional<double> y_momentum_absolute_residual{};
};

/// Observer invoked after each fully completed SIMPLE outer iteration.
using SimpleIterationCallback = std::function<void(const SimpleIterationInfo &)>;

/// Cumulative wall-clock timings for one steady SIMPLE solve.
///
/// Durations are measured with a monotonic clock and reported in seconds.
/// Matrix preparation covers coefficient updates and Eigen `compute()`;
/// linear-solve timings cover only the subsequent iterative `solve()` calls.
/// `total_seconds` covers the complete `solve()` execution, including optional
/// iteration-callback execution and orchestration not represented by the
/// individual phase counters.
struct SimpleTimingBreakdown
{
    double velocity_gradient_reconstruction_seconds{};
    double pressure_gradient_reconstruction_seconds{};
    double momentum_assembly_seconds{};
    double momentum_residual_diagnostics_seconds{};
    double momentum_matrix_preparation_seconds{};
    double u_momentum_linear_solve_seconds{};
    double v_momentum_linear_solve_seconds{};
    double momentum_pressure_response_seconds{};
    double rhie_chow_interpolation_seconds{};
    double pressure_correction_assembly_seconds{};
    double provisional_continuity_diagnostics_seconds{};
    double pressure_correction_matrix_preparation_seconds{};
    double pressure_correction_linear_solve_seconds{};
    double pressure_correction_gradient_reconstruction_seconds{};
    double field_correction_seconds{};
    double convergence_diagnostics_seconds{};
    double total_seconds{};
};

/// Outcome and final diagnostics of one steady SIMPLE solve.
struct IncompressibleSimpleResult
{
    bool converged{};
    Index iteration_count{};
    double velocity_relative_change{};
    /// Relative fixed-point residual, absent when both flux and momentum relaxation equal one.
    std::optional<double> rhie_chow_flux_relative_residual{};
    /// Relative continuity residual of the provisional flux before correction.
    double provisional_continuity_relative_residual{};
    /// Relative continuity residual of the corrected final flux.
    double continuity_relative_residual{};
    double maximum_mass_imbalance{};
    double maximum_pressure_correction{};
    SimpleTimingBreakdown timings{};
    /// Current-state unrelaxed checks, with the same scaling as SimpleIterationInfo.
    /// Evaluated only on a convergence candidate.
    std::optional<double> x_momentum_relative_residual{};
    std::optional<double> y_momentum_relative_residual{};
    std::optional<double> x_momentum_absolute_residual{};
    std::optional<double> y_momentum_absolute_residual{};
};

/// Reusable steady incompressible SIMPLE solver.
///
/// This class orchestrates the existing momentum, Rhie-Chow,
/// pressure-correction, field-correction, and linear-solver components. It owns
/// fixed-cardinality workspace and reuses it across outer iterations.
///
/// Momentum equations are algebraically under-relaxed. Momentum-weighted
/// interpolation applies the corresponding Majumdar correction using the
/// iteration-start cell velocity and corrected face flux. Pressure
/// under-relaxation remains independent.
///
/// Computed provisional face mass fluxes may be relaxed independently after
/// Rhie-Chow interpolation and before pressure-correction assembly. This is
/// provisional face-flux relaxation, not Majumdar momentum under-relaxation.
///
/// @note The referenced Mesh is not owned and must outlive this solver.
///       It must not be moved from or replaced while the solver is in use.
/// @note Construction allocates the field and system workspace. Outer
///       iterations do not allocate field-sized temporary arrays; Eigen sparse
///       matrix preparation may allocate as documented by the linear backends.
class IncompressibleSimpleSolver
{
  public:
    /// Constructs a SIMPLE solver and its fixed workspace.
    ///
    /// @throws std::invalid_argument If a physical coefficient or option is
    ///         invalid or the convection scheme is unsupported.
    /// @throws std::runtime_error If an existing numerical component rejects
    ///         the Mesh geometry.
    IncompressibleSimpleSolver(BorrowedMesh mesh, double density, double dynamic_viscosity,
                               ScalarConvectionScheme convection_scheme, IncompressibleSimpleOptions options = {});

    /// Constructs a SIMPLE solver with an explicitly selected convection limiter.
    ///
    /// @throws std::invalid_argument If a physical coefficient or option is
    ///         invalid, or the convection scheme/limiter combination is
    ///         unsupported.
    /// @throws std::runtime_error If an existing numerical component rejects the Mesh geometry.
    IncompressibleSimpleSolver(BorrowedMesh mesh, double density, double dynamic_viscosity,
                               ScalarConvectionScheme convection_scheme, ScalarConvectionLimiter convection_limiter,
                               IncompressibleSimpleOptions options = {});

    IncompressibleSimpleSolver(const IncompressibleSimpleSolver &) = delete;
    IncompressibleSimpleSolver &operator=(const IncompressibleSimpleSolver &) = delete;
    IncompressibleSimpleSolver(IncompressibleSimpleSolver &&) = delete;
    IncompressibleSimpleSolver &operator=(IncompressibleSimpleSolver &&) = delete;

    ~IncompressibleSimpleSolver() = default;

    /// Iterates until velocity relative change, provisional continuity, and the
    /// momentum-weighted face-flux fixed-point residual (when measured) satisfy
    /// their tolerances, and each current-state unrelaxed momentum component
    /// satisfies either `velocity_relative_tolerance` relatively or
    /// `momentum_absolute_tolerance` absolutely. Both components must pass;
    /// non-finite momentum residuals cannot establish convergence.
    /// The latter checks reassemble with current corrected velocity, pressure,
    /// face flux and reconstructed gradients, without algebraic relaxation,
    /// only on convergence candidates.
    /// Corrected continuity remains available as a diagnostic.
    ///
    /// `FixedPressure` pressure-correction conditions must correspond to
    /// physical pressure Dirichlet conditions. `FixedMassFlux` conditions must
    /// correspond to physical pressure Neumann conditions, and their boundary
    /// mass fluxes remain exactly caller-owned and unchanged.
    /// Compatibility is checked per boundary face before any caller-owned field
    /// is modified. Normal velocity is fully prescribed only when every Cartesian
    /// component with nonzero projection on that face's area vector is Dirichlet.
    /// `FixedPressure` rejects that combination; tangent-only Dirichlet data or
    /// mixed data leaving a normal projection free are supported.
    /// `FixedMassFlux` with fully prescribed normal velocity requires
    /// `F_b = rho * (u_D*S_x + v_D*S_y)` within dot-product roundoff. If normal
    /// velocity remains free, no velocity-derived flux constraint is invented.
    /// No angle cutoff or unit-dependent absolute flux tolerance is used.
    ///
    /// For reconstructing `grad(p')` only, `FixedPressure` maps to homogeneous
    /// scalar Dirichlet data and `FixedMassFlux` maps to homogeneous scalar
    /// Neumann data. The latter is the current SIMPLE reconstruction closure for the
    /// cell velocity correction: with unequal Cartesian momentum responses it
    /// does not generally imply `(D_P * grad(p')) . S_b = 0`. The discrete
    /// `FixedMassFlux` face correction remains exactly zero independently and
    /// is not recomputed from the corrected cell velocity.
    ///
    /// @return Final diagnostics. Reaching the outer iteration limit returns
    ///         `converged == false`.
    /// @param iteration_callback Optional observer called after convergence is
    ///        evaluated for every successfully completed outer iteration,
    ///        including the final one. An iteration interrupted by an inner
    ///        linear-solver failure is not reported.
    /// @throws std::invalid_argument If a cardinality, initial field value, boundary-condition
    ///         pairing or imposed boundary flux is incompatible.
    /// The solve updates its supplied fields in place. An exception after
    /// iteration starts may leave them partially updated. A successful
    /// completed-iteration callback, when used, sees a coherent iterate.
    /// @throws std::runtime_error If imposed all-`FixedMassFlux` boundary flow
    ///         is globally incompatible, an inner linear solve fails to
    ///         converge, or an existing numerical component rejects its data.
    [[nodiscard]]
    IncompressibleSimpleResult solve(
        const ScalarBoundaryConditions &u_boundary_conditions, const ScalarBoundaryConditions &v_boundary_conditions,
        const ScalarBoundaryConditions &pressure_boundary_conditions,
        const PressureCorrectionBoundaryConditions &pressure_correction_boundary_conditions,
        CellVelocityField &velocity, CellScalarField &pressure, FaceFluxField &mass_flux,
        const SimpleIterationCallback &iteration_callback = {});

  private:
    BorrowedMesh mesh_;
    double density_;
    IncompressibleSimpleOptions options_;
    std::vector<Index> boundary_face_ids_;

    std::shared_ptr<const EigenSparseMatrixPattern> matrix_pattern_;
    EigenBiCGSTABSolver u_momentum_solver_;
    EigenBiCGSTABSolver v_momentum_solver_;
    EigenConjugateGradientSolver pressure_correction_solver_;

    IncompressibleMomentumAssembler momentum_assembler_;
    RhieChowInternalFaceInterpolation internal_face_interpolation_;
    RhieChowBoundaryFaceInterpolation boundary_face_interpolation_;
    IncompressiblePressureCorrectionAssembler pressure_correction_assembler_;
    IncompressiblePressureVelocityCorrection pressure_velocity_corrector_;

    CellVelocityField previous_velocity_;
    FaceFluxField previous_mass_flux_;
    CellVectorField u_gradient_;
    CellVectorField v_gradient_;
    CellVectorField pressure_gradient_;
    CellVectorField pressure_correction_gradient_;
    CellMomentumPressureResponse momentum_response_;
    FacePressureResponseField face_pressure_response_;
    CellScalarField pressure_correction_;
    CellScalarField mass_imbalance_;
    std::vector<double> momentum_matrix_product_workspace_;

    ScalarLinearSystem u_momentum_system_;
    ScalarLinearSystem v_momentum_system_;
    ScalarLinearSystem pressure_correction_system_;
};

} // namespace cfd
