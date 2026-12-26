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
    bool operator==(const NavierStokesStageRates &) const = default;
};

struct NavierStokesTimeDiagnostics
{
    NavierStokesStageRates last_step; ///< Advancing-stage weighted rates; unchanged on rejection.
    std::array<Index, static_cast<std::size_t>(NavierStokesRejection::Count)> rejected{};
    bool operator==(const NavierStokesTimeDiagnostics &) const = default;
};

struct NavierStokesTimings
{
    Index viscous_assemblies{};
    double viscous_seconds{}, decoding_seconds{}, gradient_seconds{}, step_limit_seconds{};
};

/// Borrows the mesh and bound case options for construction or I/O only.
struct NavierStokesSetup
{
    BorrowedMesh mesh;
    CaloricallyPerfectGas gas;
    std::reference_wrapper<const EulerBoundaryConditions> convective;
    ConstantMolecularTransport transport;
    ViscousWallConfiguration walls;
    std::reference_wrapper<const AxisymmetricEulerOptions> options;
    /// Admissibility of reconstructed temperatures used during viscous assembly.
    ViscousTemperatureContract temperature_contract{ViscousTemperatureContract::PositiveTrace};
};

struct NavierStokesRestartState
{
    AxisymmetricEulerRestartState accepted;
    NavierStokesTimeDiagnostics transport;
    ViscousTemperatureContract temperature_contract{ViscousTemperatureContract::PositiveTrace};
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

    /// Takes ownership of a decoded accepted field without copying it.
    AxisymmetricNavierStokesSolver(const NavierStokesSetup &setup, ConservativeField initial);
    AxisymmetricNavierStokesSolver(const NavierStokesSetup &setup, NavierStokesRestartState restart);

    [[nodiscard]] NavierStokesSetup setup() const &;
    NavierStokesSetup setup() const && = delete;
    [[nodiscard]] bool has_integrated_source() const noexcept;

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

    [[nodiscard]] EulerResidualEvaluation evaluate_residual()
    {
        return solver_.evaluate_steady_residual();
    }

    [[nodiscard]] NavierStokesTimeDiagnostics transport_diagnostics() const noexcept;
    [[nodiscard]] NavierStokesTimings transport_timings() const noexcept;
    /// Includes both opt-in convective trace buffers used by open viscous boundaries.
    [[nodiscard]] std::size_t transport_workspace_bytes() const noexcept;

  private:
    void prepare_transport(ViscousWallConfiguration walls, IntegratedTimeSource source);
    AxisymmetricEulerSolver solver_;
    ConstantMolecularTransport transport_;
    WallNormalGradient wall_rule_;
    ViscousTemperatureContract temperature_contract_{ViscousTemperatureContract::PositiveTrace};
    std::vector<ViscousWallPatch> inactive_walls_; ///< Only the zero-transport control owns its laws here.
};

} // namespace cfd
