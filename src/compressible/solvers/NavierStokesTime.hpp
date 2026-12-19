#pragma once

#include "cfd/compressible/solvers/AxisymmetricNavierStokesSolver.hpp"

namespace cfd::detail
{

void validate_transport_diagnostics(const NavierStokesTimeDiagnostics &diagnostics,
                                    const AxisymmetricEulerResult &accepted, bool active_transport);

/// Molecular part of a transactional physical-time assembly. Stores only scalar
/// ledgers and limits per accepted/trial Euler assembly. One viscous workspace
/// serves both, since its rate is folded into the corresponding Euler buffer.
class NavierStokesTime
{
  public:
    NavierStokesTime(const AxisymmetricEulerSpatialOperator &euler, ConstantMolecularTransport transport,
                     ViscousWallConfiguration walls, double cfl, bool timings, IntegratedTimeSource source,
                     ViscousTemperatureContract temperature_contract);

    [[nodiscard]] std::span<const EulerIntegralQuantities> sources(double time);

    [[nodiscard]] bool has_open_boundaries() const noexcept
    {
        return viscous_.has_open_boundaries();
    }

    [[nodiscard]] std::span<const ViscousWallPatch> wall_patches() const noexcept
    {
        return viscous_.wall_patches();
    }

    [[nodiscard]] bool has_source() const noexcept
    {
        return static_cast<bool>(source_);
    }

    void add(const AxisymmetricEulerSpatialOperator &euler, const ConservativeField &field,
             EulerSpatialAssembly &assembly, bool alternate);

    [[nodiscard]] NavierStokesStepLimit limit(bool alternate) const
    {
        return slots_.at(alternate).limit;
    }

    [[nodiscard]] NavierStokesStageRates rates(bool alternate) const
    {
        return slots_.at(alternate).rates;
    }

    [[nodiscard]] std::size_t workspace_bytes() const noexcept;
    void rejected(NavierStokesRejection reason);
    void restore_diagnostics(const NavierStokesTimeDiagnostics &diagnostics, const AxisymmetricEulerResult &accepted);

    void accepted(NavierStokesStageRates rates) noexcept
    {
        diagnostics_.last_step = rates;
    }

    [[nodiscard]] const NavierStokesTimeDiagnostics &diagnostics() const noexcept
    {
        return diagnostics_;
    }

    [[nodiscard]] const NavierStokesTimings &timings() const noexcept
    {
        return timings_;
    }

  private:
    struct Slot
    {
        NavierStokesStepLimit limit;
        NavierStokesStageRates rates;
    };

    AxisymmetricViscousOperator viscous_;
    std::vector<double> conductance_; ///< Geometric part of the row scale, in m^-2.
    long double dynamic_scale_;
    double cfl_;
    bool collect_timings_;
    IntegratedTimeSource source_;
    std::vector<EulerIntegralQuantities> source_buffer_;
    EulerIntegralQuantities source_rate_;
    std::array<Slot, 2> slots_;
    NavierStokesTimeDiagnostics diagnostics_;
    NavierStokesTimings timings_;
};

} // namespace cfd::detail
