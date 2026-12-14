#pragma once

#include "cfd/compressible/state/CaloricallyPerfectGas.hpp"
#include "cfd/math/Vector2.hpp"

#include <cstdint>
#include <optional>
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
    Rusanov = 0,
    Hllc = 1,
    Hlle = 2,
    Slau2 = 3,
    AusmPlusUp = 4
};

enum class EulerHllcFallback : std::uint8_t
{
    Reject,
    Rusanov,
    Hlle
};

struct EulerAusmPlusUpOptions
{
    double reference_mach{}; ///< Required positive characteristic Mach of the problem.
    double pressure_diffusion{0.25};
    double velocity_diffusion{0.75};

    [[nodiscard]] bool operator==(const EulerAusmPlusUpOptions &) const = default;
};

struct EulerFluxOptions
{
    EulerNumericalFlux method{EulerNumericalFlux::Rusanov};
    EulerHllcFallback fallback{EulerHllcFallback::Reject};
    std::optional<EulerAusmPlusUpOptions> ausm_plus_up{};

    [[nodiscard]] bool operator==(const EulerFluxOptions &) const = default;

    [[nodiscard]] bool uses_hlle() const noexcept
    {
        return method == EulerNumericalFlux::Hlle || fallback == EulerHllcFallback::Hlle;
    }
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

/// Valid input traces for which the selected HLLE model could not supply a flux.
class EulerHlleModelError : public std::runtime_error
{
  public:
    using std::runtime_error::runtime_error;
};

/// Valid input traces for which SLAU2 could not represent a finite flux or CFL speed.
class EulerSlau2ModelError : public std::runtime_error
{
  public:
    using std::runtime_error::runtime_error;
};

/// Valid input traces for which AUSM+-up could not represent a finite flux or CFL speed.
class EulerAusmPlusUpModelError : public std::runtime_error
{
  public:
    using std::runtime_error::runtime_error;
};

struct EulerNumericalFluxResult
{
    EulerFlux flux;
    double maximum_wave_speed{}; ///< Spectral bound [m/s] of the returned flux.
    EulerHllcFailure fallback_reason{EulerHllcFailure::None};
    EulerNumericalFlux fallback_flux{EulerNumericalFlux::Rusanov}; ///< Valid only when fallback_reason is set.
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
/// Experimental HLLE fallback handles only StarPressure and StarState.
[[nodiscard]] EulerNumericalFluxResult compute_hllc_flux(const ConservativeState &left, const ConservativeState &right,
                                                         const Vector2 &unit_normal, const CaloricallyPerfectGas &gas,
                                                         EulerHllcFallback fallback = EulerHllcFallback::Reject);

struct EulerHlleFan
{
    long double left_speed{}, right_speed{};       ///< Signed Einfeldt wave speeds [m/s].
    std::optional<ConservativeState> intermediate; ///< Present when the fan straddles the interface.
};

/// Einfeldt HLLE with an optional diagnostic of the two-wave fan.
/// The returned CFL bound also covers both input traces' acoustic spectra.
/// Input validation follows compute_rusanov_flux(). Model and representation
/// failures after input validation throw EulerHlleModelError.
[[nodiscard]] EulerNumericalFluxResult compute_hlle_flux(const ConservativeState &left, const ConservativeState &right,
                                                         const Vector2 &unit_normal, const CaloricallyPerfectGas &gas,
                                                         EulerHlleFan *fan = nullptr);

struct EulerSlau2Interface
{
    long double sound_speed{}, left_mach{}, right_mach{}, rms_speed{}, chi{}, expansion{};
    long double left_pressure_split{}, right_pressure_split{}, mass_flux{}, pressure{};
};

/// SLAU2 with arithmetic interfacial sound speed and no fallback. The optional
/// interface record is written on success. Its pressure is a numerical flux
/// term. The CFL speed encloses the input acoustic spectra.
/// Input validation follows compute_rusanov_flux(). Representation errors
/// after input validation throw EulerSlau2ModelError.
[[nodiscard]] EulerNumericalFluxResult compute_slau2_flux(const ConservativeState &left, const ConservativeState &right,
                                                          const Vector2 &unit_normal, const CaloricallyPerfectGas &gas,
                                                          EulerSlau2Interface *interface = nullptr);

using EulerFluxKernel = EulerNumericalFluxResult (*)(const ConservativeState &, const ConservativeState &,
                                                     const Vector2 &, const CaloricallyPerfectGas &);

struct EulerAusmPlusUpInterface
{
    long double sound_speed{}, left_mach{}, right_mach{}, mach_squared_mean{}, scaled_mach{}, speed_scale{};
    long double left_mass_split{}, right_mass_split{}, left_pressure_split{}, right_pressure_split{};
    long double pressure_correction{}, velocity_correction{}, face_mach{}, mass_flux{}, pressure{};
    long double left_pressure_bias{}, right_pressure_bias{}; ///< Split weights minus one half, evaluated directly.
};

/// Liou (2006) with directional critical speeds. Context preparation validates
/// M_ref > 0 and Kp, Ku in [0,1]. Sigma and beta are fixed at 1 and 1/8.
/// The Rusanov input contract and acoustic CFL envelope apply. No fallback.
/// The optional record is written on success. Its pressure is a numerical term.
class EulerAusmPlusUp
{
  public:
    explicit EulerAusmPlusUp(EulerAusmPlusUpOptions options);

    [[nodiscard]] EulerNumericalFluxResult operator()(const ConservativeState &left, const ConservativeState &right,
                                                      const Vector2 &normal, const CaloricallyPerfectGas &gas,
                                                      EulerAusmPlusUpInterface *interface = nullptr) const;

  private:
    // The bound stateless kernels never inspect this context.
    EulerAusmPlusUp() : options_{1}
    {
    }

    EulerAusmPlusUpOptions options_;
    friend class EulerBoundFlux;
};

/// Owns the prepared context and dispatches once per face point.
class EulerBoundFlux
{
  public:
    [[nodiscard]] EulerNumericalFluxResult operator()(const ConservativeState &left, const ConservativeState &right,
                                                      const Vector2 &normal, const CaloricallyPerfectGas &gas) const
    {
        return evaluate_(ausm_plus_up_, left, right, normal, gas);
    }

  private:
    using Evaluate = EulerNumericalFluxResult (*)(const EulerAusmPlusUp &, const ConservativeState &,
                                                  const ConservativeState &, const Vector2 &,
                                                  const CaloricallyPerfectGas &);

    EulerBoundFlux(Evaluate evaluate, EulerAusmPlusUp context = {}) : evaluate_(evaluate), ausm_plus_up_(context)
    {
    }

    template <EulerFluxKernel kernel> static EulerBoundFlux stateless()
    {
        return {[](const EulerAusmPlusUp &, const ConservativeState &left, const ConservativeState &right,
                   const Vector2 &normal,
                   const CaloricallyPerfectGas &gas) { return kernel(left, right, normal, gas); }};
    }

    Evaluate evaluate_;
    EulerAusmPlusUp ausm_plus_up_;

    friend EulerBoundFlux select_euler_flux(EulerFluxOptions);
};

/// Validate options and bind a local, allocation-free kernel for the normal path.
/// States are admissible conservative point values and the normal is unit and
/// left-to-right. Reversing both traces and normal negates the flux and keeps
/// the spectral bound. Model-specific failures may still reject admissible
/// inputs. The bound belongs to the actual flux, including a configured rescue.
/// Bind outside quadrature. The caller integrates the flux once per face point
/// and applies it with opposite signs in the two adjacent cells.
[[nodiscard]] EulerBoundFlux select_euler_flux(EulerFluxOptions options);

} // namespace cfd
