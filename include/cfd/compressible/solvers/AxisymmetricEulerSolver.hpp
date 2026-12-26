#pragma once

#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"

#include <array>
#include <cstdint>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace cfd::verification
{
class BoundaryAwareExperiment;
}

namespace cfd
{

class AxisymmetricNavierStokesSolver;
enum class NavierStokesRejection : std::uint8_t;

enum class EulerTimeIntegrator : std::uint8_t
{
    ForwardEuler,
    SspRk2
};

using EulerSpatialDiscretization = detail::EulerSpatialMode;

struct AxisymmetricEulerOptions
{
    double cfl{0.2};                 ///< Finite, 0 < CFL <= 1; positivity may require a smaller step.
    Index maximum_step_attempts{20}; ///< Includes the first candidate; subsequent attempts halve dt globally.
    Index maximum_steps{1000000};    ///< Total accepted-step limit over the solver lifetime.
    bool collect_timings{false};     ///< Optional wall-clock instrumentation, including per-boundary-face clocks.
    Index maximum_rejected_steps{std::numeric_limits<Index>::max()}; ///< Cumulative safety limit, never exceeded.
    EulerTimeIntegrator time_integrator{EulerTimeIntegrator::ForwardEuler};
    EulerSpatialDiscretization spatial_mode{EulerSpatialDiscretization::Constant};
    EulerReconstructionLimiterOptions limiter{};
    EulerPositivity positivity{EulerPositivity::None};
    EulerFluxOptions flux{};
    bool collect_hllc_fallback_points{false}; ///< Store face and quadrature IDs for the last accepted step.

    EulerBoundaryReconstructionOptions boundary_reconstruction{};

    [[nodiscard]] bool uses_legacy_discretization() const noexcept
    {
        return time_integrator == EulerTimeIntegrator::ForwardEuler &&
               spatial_mode == EulerSpatialDiscretization::Constant && limiter.method == ReconstructionLimiter::None &&
               positivity == EulerPositivity::None && flux.method == EulerNumericalFlux::Rusanov &&
               flux.fallback == EulerHllcFallback::Reject &&
               boundary_reconstruction.type == EulerBoundaryReconstruction::None;
    }
};

/// Option-only compatibility, independent of the selected mesh and its patch geometry.
[[nodiscard]] std::string_view euler_boundary_reconstruction_error(const AxisymmetricEulerOptions &options) noexcept;

/// Diagnostics of the last accepted step; step counters are cumulative.
struct AxisymmetricEulerResult
{
    double time{};
    double time_step{};
    double cfl{}; ///< Configured CFL upper bound, before final-time clipping/backtracking.
    Index accepted_steps{};
    Index rejected_steps{};
    double minimum_density{};
    double maximum_density{};
    double minimum_pressure{};
    double maximum_pressure{};
    EulerIntegralQuantities integrals;
    EulerIntegralQuantities boundary_outflow_rate; ///< Last accepted step's stage-weighted mean.
    double radial_pressure_source_rate{};          ///< Last accepted step's stage-weighted mean.
    /// I_new - I_old + dt*(boundary_outflow - geometric_source - additional_source).
    EulerIntegralQuantities balance_error;
    EulerPositivityDiagnostics positivity; ///< Spatial evaluations used to advance the last accepted step.
    EulerHllcDiagnostics hllc_fallback;    ///< Same advancing-stage scope as positivity.
    bool operator==(const AxisymmetricEulerResult &) const = default;
};

/// Owned accepted state, not a visualization field. Constructed only on demand.
struct AxisymmetricEulerRestartState
{
    ConservativeField conservative;
    AxisymmetricEulerResult diagnostics;
    std::vector<detail::EulerHllcFallbackPoint> fallback_points{};
    Index first_stage_fallback_count{};
    Index additional_source_count{};
    EulerFluxOptions flux{};
    EulerBoundaryReconstructionOptions boundary_reconstruction{};
};

/// Current-state CFL proposal, before final-time clipping or positivity retries.
/// The read-only spectral sums belong to the solver; the view is invalidated by
/// its next accepted step, move or destruction. No allocation or field copy.
struct EulerCflEvaluation
{
    double time_step{};
    std::span<const double> cell_wave_sums; ///< sum_f(|S_axi,f| * lambda_f), using the actual flux/BC waves.
};

/// Transient no-swirl axisymmetric Euler with independent spatial and time schemes.
///
/// Owns precomputed revolution metrics, BCs and persistent current/candidate,
/// residual and wave-sum buffers. The initial state is deep-copied once; steps
/// alternate buffers without field copies or allocations on the valid path.
/// Mesh must outlive this object and must not be moved from or replaced.
/// Views from state() remain valid only until the next accepted step or move.
/// No I/O, implicit solve, clipping or viscosity. Open BCs use the local normal
/// characteristic closures documented in CompressibleBoundaryConditions.md.
/// Farfield uses the normal Riemann boundary in AxisymmetricEulerFarfield.md.
class AxisymmetricEulerSolver
{
  public:
    /// @throws std::invalid_argument For invalid options, cardinality or BC geometry.
    /// @throws std::runtime_error For invalid geometry or inadmissible initial gas states.
    /// An optional source is copied once and held constant in time. Entries are
    /// already integrated over each revolved cell, ordered like the field,
    /// in kg/s, N, N, W. The rates may have either sign.
    AxisymmetricEulerSolver(BorrowedMesh mesh, const ConservativeField &initial_state, CaloricallyPerfectGas gas,
                            EulerBoundaryConditions boundary_conditions, AxisymmetricEulerOptions options = {},
                            std::span<const EulerIntegralQuantities> additional_cell_sources = {});

    /// Restores a validated accepted state; scratch is recomputed, timing counters restart at zero.
    /// The caller supplies the original discretization and integrated source rates.
    /// Exact compatibility across files belongs to the checkpoint reader.
    /// @throws std::invalid_argument For inconsistent times, counters or diagnostics.
    AxisymmetricEulerSolver(BorrowedMesh mesh, const AxisymmetricEulerRestartState &restart, CaloricallyPerfectGas gas,
                            EulerBoundaryConditions boundary_conditions, AxisymmetricEulerOptions options = {},
                            std::span<const EulerIntegralQuantities> additional_cell_sources = {});

    /// Deep copy of conservative storage, only when explicitly requested (e.g. checkpoint).
    [[nodiscard]] AxisymmetricEulerRestartState restart_state() const;

    AxisymmetricEulerSolver(const AxisymmetricEulerSolver &) = delete;
    AxisymmetricEulerSolver &operator=(const AxisymmetricEulerSolver &) = delete;
    AxisymmetricEulerSolver(AxisymmetricEulerSolver &&) noexcept;
    AxisymmetricEulerSolver &operator=(AxisymmetricEulerSolver &&) noexcept = delete;
    ~AxisymmetricEulerSolver();

    [[nodiscard]] const ConservativeField &state() const noexcept
    {
        return states_.at(current_);
    }

    [[nodiscard]] const AxisymmetricEulerResult &diagnostics() const noexcept
    {
        return result_;
    }

    [[nodiscard]] const AxisymmetricGeometry &geometry() const noexcept
    {
        return spatial_.geometry();
    }

    /// Interior quadrature evaluations in one complete spatial assembly.
    [[nodiscard]] Index interior_flux_point_count() const
    {
        return spatial_.interior_flux_point_count();
    }

    [[nodiscard]] const AxisymmetricEulerTimings &timings() const noexcept
    {
        return timings_;
    }

    /// Points from the last accepted step, separated by advancing stage (zero or one).
    /// Empty when collection is disabled. A successful step or move invalidates the view.
    [[nodiscard]] std::span<const detail::EulerHllcFallbackPoint> hllc_fallback_points(Index stage) const;

    /// Domain sum of the time-independent additional rates, excluding radial pressure.
    [[nodiscard]] EulerIntegralQuantities additional_source_rate() const noexcept
    {
        return additional_source_rate_;
    }

    /// Evaluates sum(abs(R_C)) on the current accepted state using the existing
    /// assembler, never a stale pre-update residual. Does not change state,
    /// time or accepted-step diagnostics. Prepared scratch can serve the next
    /// step; accepting a step invalidates it. No allocation on the valid path.
    /// Spatial flux/BC/arithmetic failures propagate without retry. No step is selected.
    [[nodiscard]] EulerResidualEvaluation evaluate_steady_residual();

    /// Explicitly requested diagnostic using the same cached assembly as step().
    /// Does not advance time or change accepted-state diagnostics. No extra work
    /// in ordinary steps; assembly errors propagate exactly as for step().
    [[nodiscard]] EulerCflEvaluation evaluate_cfl();

    /// Accepts one step, clipped to final_time, or does nothing if already there.
    /// dt = CFL*min(V/sum(A*lambda)); zero-area axis faces contribute nothing.
    /// The radial source is explicit; this face CFL alone is not a positivity
    /// theorem. Inadmissible candidates halve dt, with a bounded attempt count.
    /// Experimental schemes also check the candidate spatial assembly before
    /// committing. SSP-RK2 checks the CFL bound at its second evaluation state.
    /// With contraction enabled, both Euler updates inside SSP-RK2 must be
    /// admissible before the final convex average is checked.
    /// Candidate admissibility and typed reference/boundary/HLLC model failures halve dt. Failures
    /// on the already accepted state, and other assembly errors, propagate.
    /// On failure the last accepted state/time are preserved; rejected-step counts
    /// include all tested invalid candidates. Diagnostics describe accepted steps.
    /// @throws std::invalid_argument If final_time is non-finite or earlier than time.
    /// @throws std::runtime_error For non-representable arithmetic, no positive
    ///         time advance, exhausted attempts (with candidate context), or step limit.
    const AxisymmetricEulerResult &step(double final_time);

    /// Repeatedly calls step() up to final_time. No callbacks or hidden output.
    const AxisymmetricEulerResult &advance_to(double final_time);

  private:
    friend class verification::BoundaryAwareExperiment;
    friend class AxisymmetricNavierStokesSolver;

    struct AdoptField
    {
    };

    AxisymmetricEulerSolver(AdoptField, BorrowedMesh mesh, ConservativeField initial_state, CaloricallyPerfectGas gas,
                            EulerBoundaryConditions boundaries, AxisymmetricEulerOptions options,
                            std::span<const EulerIntegralQuantities> additional_cell_sources = {});
    void restore_restart_diagnostics(const AxisymmetricEulerRestartState &restart);
    [[nodiscard]] const detail::EulerSpatialAssembly &accepted_assembly() const;
    [[nodiscard]] const detail::EulerSpatialAssembly *assemble_candidate(const ConservativeField &field, double time,
                                                                         const char *context, std::string &failure,
                                                                         NavierStokesRejection &reason);
    void prepare_spatial_residual();
    double prepare_time_step();

    detail::AxisymmetricEulerSpatialOperator spatial_;
    AxisymmetricEulerOptions options_;
    std::array<ConservativeField, 2> states_;
    std::optional<ConservativeField> first_stage_;
    std::optional<detail::EulerSpatialAssembly> alternate_assembly_;
    bool accepted_in_alternate_assembly_{};
    Index current_{};
    AxisymmetricEulerResult result_;
    std::vector<detail::EulerHllcFallbackPoint> fallback_points_, trial_fallback_points_;
    Index first_stage_fallback_count_{};
    bool spatial_residual_ready_{};
    std::optional<double> assembled_time_step_; ///< Valid only for the current accepted state and steady BCs.
    AxisymmetricEulerTimings timings_;
    std::vector<EulerIntegralQuantities> additional_cell_sources_;
    EulerIntegralQuantities additional_source_rate_;
    std::unique_ptr<detail::NavierStokesTime> navier_stokes_;
};

} // namespace cfd
