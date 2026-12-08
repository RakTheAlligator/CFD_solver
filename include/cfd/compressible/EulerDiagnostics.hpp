#pragma once

#include "cfd/mesh/Types.hpp"

#include <array>

namespace cfd
{
/// Rusanov fallback counts by HLLC failure reason in enum order (excluding None).
struct EulerHllcDiagnostics
{
    std::array<Index, 4> count{};

    void accumulate(const EulerHllcDiagnostics &other) noexcept
    {
        for (Index reason = 0; reason < count.size(); ++reason)
            count[reason] += other.count[reason];
    }

    bool operator==(const EulerHllcDiagnostics &) const = default;
};

struct AxisymmetricEulerTimings
{
    double assembly_seconds{};       ///< Source, face fluxes, BCs and CFL; includes explicit residual preparation.
    double boundary_flux_seconds{};  ///< Subset of assembly_seconds; instrumentation overhead is not subtracted.
    double time_update_seconds{};    ///< Candidates, cell checks, accepted-state summary and commit; excludes assembly.
    double reconstruction_seconds{}; ///< Gradient preparation subset of assembly_seconds.
    double limiting_seconds{};       ///< Reconstruction limiting subset of assembly_seconds.
    double positivity_seconds{};     ///< Conservative contraction subset of assembly_seconds.
};

/// Full-revolution integrals: mass [kg], momenta [kg*m/s], energy [J].
/// For a boundary rate the respective units are per second.
struct EulerIntegralQuantities
{
    double mass{};
    double momentum_x{};
    double momentum_r{};
    double energy{};
    bool operator==(const EulerIntegralQuantities &) const = default;
};

/// Current-state integrated residual L1 sums: [kg/s, N, N, W]. No dt factor.
/// Boundary rates use exactly the same numerical flux as the update.
struct EulerResidualEvaluation
{
    std::array<double, 4> absolute_residual{};
    double mass_flow_in{};  ///< Positive inward mass flow over all boundary faces [kg/s].
    double mass_flow_out{}; ///< Positive outward mass flow over all boundary faces [kg/s].
};

} // namespace cfd
