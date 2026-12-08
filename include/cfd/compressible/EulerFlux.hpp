#pragma once

#include "cfd/compressible/CaloricallyPerfectGas.hpp"
#include "cfd/math/Vector2.hpp"

#include <cstdint>
#include <stdexcept>

namespace cfd
{

/// Normal Euler flux per unit surface, not a conservative state or integrated flux.
struct EulerFlux
{
    double mass{};       ///< [kg/(m^2*s)].
    double momentum_x{}; ///< [Pa].
    double momentum_r{}; ///< [Pa].
    double energy{};     ///< [W/m^2].
};

enum class EulerNumericalFlux : std::uint8_t
{
    Rusanov,
    Hllc
};

enum class EulerHllcFallback : std::uint8_t
{
    Reject,
    Rusanov
};

struct EulerFluxOptions
{
    EulerNumericalFlux method{EulerNumericalFlux::Rusanov};
    EulerHllcFallback fallback{EulerHllcFallback::Reject};
};

enum class EulerHllcFailure : std::uint8_t
{
    None,
    WaveFan,
    StarPressure,
    StarState,
    Representation
};

/// Valid input traces for which the selected HLLC model could not supply a flux.
class EulerHllcModelError : public std::runtime_error
{
  public:
    using std::runtime_error::runtime_error;
};

struct EulerNumericalFluxResult
{
    EulerFlux flux;
    double maximum_wave_speed{}; ///< Spectral bound [m/s] of the returned flux.
    EulerHllcFailure fallback_reason{EulerHllcFailure::None};
};

using RusanovFluxResult = EulerNumericalFluxResult;

/// Fn = [rho*un, rho*ux*un+p*nx, rho*ur*un+p*nr, (rhoE+p)*un].
///
/// The normal is (nx,nr), with nr stored in Vector2::y. It must be finite and
/// unit length within 64*epsilon; it is never
/// silently normalized. Valid calls allocate nothing and leave inputs unchanged.
/// @throws std::invalid_argument If the normal is invalid.
/// @throws std::runtime_error For invalid gas states or non-representable fluxes
///         (including a nonzero component underflowing to zero).
[[nodiscard]] EulerFlux compute_physical_euler_flux(const ConservativeState &state, const Vector2 &unit_normal,
                                                    const CaloricallyPerfectGas &gas);

/// Fhat = (Fn_L+Fn_R)/2 - lambda*(U_R-U_L)/2, per unit surface.
///
/// Same normal/state contract as compute_physical_euler_flux().
/// The normal points from the left state toward the right state.
/// Thermodynamics is evaluated once per side by the supplied model; no gamma/R appears here.
/// No face area, Mesh, boundary condition or time integration is involved.
/// A future assembler multiplies by revolved area and handles zero-area axis
/// faces without dividing by that area to construct a normal.
/// @throws std::invalid_argument If the normal is invalid.
/// @throws std::runtime_error For invalid gas states or non-representable fluxes/speed.
[[nodiscard]] RusanovFluxResult compute_rusanov_flux(const ConservativeState &left, const ConservativeState &right,
                                                     const Vector2 &unit_normal, const CaloricallyPerfectGas &gas);

/// HLLC with the local acoustic envelope extended by the Roe acoustic speeds.
/// The normal and input gas states are validated before applying any fallback.
/// Reject reports an unusable HLLC model by EulerHllcModelError.
[[nodiscard]] EulerNumericalFluxResult compute_hllc_flux(const ConservativeState &left, const ConservativeState &right,
                                                         const Vector2 &unit_normal, const CaloricallyPerfectGas &gas,
                                                         EulerHllcFallback fallback = EulerHllcFallback::Reject);

using EulerFluxKernel = EulerNumericalFluxResult (*)(const ConservativeState &, const ConservativeState &,
                                                     const Vector2 &, const CaloricallyPerfectGas &);

/// Validate options and bind a kernel once, outside numerical quadrature.
[[nodiscard]] EulerFluxKernel select_euler_flux(EulerFluxOptions options);

} // namespace cfd
