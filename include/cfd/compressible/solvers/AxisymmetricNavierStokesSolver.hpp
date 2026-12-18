#pragma once

#include "cfd/compressible/solvers/AxisymmetricEulerSolver.hpp"
#include "cfd/compressible/viscous/AxisymmetricViscousAssembly.hpp"

#include <functional>

namespace cfd
{

/// Writes integrated rates at the requested physical stage time. The span is
/// cleared before invocation. Providers must be deterministic and tolerate retries.
using IntegratedTimeSource = std::function<void(double, std::span<EulerIntegralQuantities>)>;

enum class NavierStokesRejection : std::uint8_t
{
    CellState,
    Temperature,
    Assembly,
    ConvectiveStep,
    DiffusiveStep,
    CombinedStep,
    Count
};

struct NavierStokesStepLimit
{
    double combined{}, convective{}, diffusive{}; ///< In seconds; diffusion is infinite when disabled.
};

struct NavierStokesStageRates
{
    EulerIntegralQuantities convective_outflow, additional_source;
    ViscousNormalFlux viscous_boundary;
    double hoop_source{};
};

struct NavierStokesTimeDiagnostics
{
    NavierStokesStageRates last_step; ///< Advancing-stage weighted rates; unchanged on rejection.
    std::array<Index, static_cast<std::size_t>(NavierStokesRejection::Count)> rejected{};
};

struct NavierStokesTimings
{
    Index viscous_assemblies{};
    double viscous_seconds{}, decoding_seconds{}, gradient_seconds{}, step_limit_seconds{};
};

/// Experimental physical-time advance with constant molecular transport and Rusanov.
/// Tensor QUAD wall laws or the projected construction on mapped TRI/QUAD
/// can be selected explicitly. The same stage engine advances Euler at zero transport.
class AxisymmetricNavierStokesSolver
{
  public:
    AxisymmetricNavierStokesSolver(BorrowedMesh mesh, const ConservativeField &initial, CaloricallyPerfectGas gas,
                                   EulerBoundaryConditions convective, ConstantMolecularTransport transport,
                                   ViscousWallConfiguration walls, AxisymmetricEulerOptions options = {},
                                   IntegratedTimeSource source = {});

    const AxisymmetricEulerResult &step(double final_time)
    {
        return solver_.step(final_time);
    }

    const AxisymmetricEulerResult &advance_to(double final_time)
    {
        return solver_.advance_to(final_time);
    }

    [[nodiscard]] const ConservativeField &state() const noexcept
    {
        return solver_.state();
    }

    [[nodiscard]] const AxisymmetricEulerResult &diagnostics() const noexcept
    {
        return solver_.diagnostics();
    }

    [[nodiscard]] const AxisymmetricGeometry &geometry() const noexcept
    {
        return solver_.geometry();
    }

    [[nodiscard]] const AxisymmetricEulerTimings &time_engine_timings() const noexcept
    {
        return solver_.timings();
    }

    [[nodiscard]] NavierStokesStepLimit evaluate_step_limit();
    [[nodiscard]] const ConservativeField &evaluate_integrated_rate();
    [[nodiscard]] NavierStokesTimeDiagnostics transport_diagnostics() const noexcept;
    [[nodiscard]] NavierStokesTimings transport_timings() const noexcept;
    /// Includes both opt-in convective trace buffers used by open viscous boundaries.
    [[nodiscard]] std::size_t transport_workspace_bytes() const noexcept;

  private:
    AxisymmetricEulerSolver solver_;
};

} // namespace cfd
