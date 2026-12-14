#include "cfd/compressible/fluxes/EulerFlux.hpp"

#include "../state/detail/EulerInternalEnergy.hpp"
#include "detail/EulerFluxDetail.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

namespace cfd
{
namespace
{
using detail::checked_component;
using detail::normal_velocity;

struct StarState
{
    long double density{}, ux{}, ur{}, internal{};
};

StarState star(const ConservativeState &u, const long double normal_speed, const long double exterior_wave,
               const long double contact, const long double pressure, const Vector2 &normal)
{
    const long double rho{u.density};
    const long double ux{u.momentum_x / rho}, ur{u.momentum_r / rho};
    const auto jump{contact - normal_speed};
    const auto acoustic{exterior_wave - normal_speed};
    const auto ratio{acoustic / (exterior_wave - contact)};
    // Internal energy in the contact frame avoids subtracting two large
    // lab-frame energies after constructing the star momentum.
    const auto thermal{detail::internal_energy_density(u, ux, ur) + .5L * rho * jump * jump +
                       pressure * (jump / acoustic)};
    return {rho * ratio, ux + jump * normal.x, ur + jump * normal.y, ratio * thermal};
}

bool admissible(const StarState &state)
{
    return state.density > 0 && state.internal > 0 && std::isfinite(state.density) && std::isfinite(state.internal) &&
           std::isfinite(state.ux) && std::isfinite(state.ur);
}

const char *failure_message(const EulerHllcFailure failure)
{
    switch (failure)
    {
    case EulerHllcFailure::WaveFan:
        return "HLLC acoustic and contact speeds do not form a resolved ordered fan.";
    case EulerHllcFailure::StarPressure:
        return "HLLC has a nonpositive or nonfinite model star pressure.";
    case EulerHllcFailure::StarState:
        return "HLLC has an inadmissible conservative star state.";
    case EulerHllcFailure::Representation:
        return "HLLC flux or wave speed is not representable.";
    case EulerHllcFailure::None:
        break;
    }
    throw std::logic_error("Expected an HLLC failure reason.");
}

template <EulerHllcFallback Fallback>
EulerNumericalFluxResult hllc(const ConservativeState &left, const ConservativeState &right, const Vector2 &normal,
                              const CaloricallyPerfectGas &gas)
{
    detail::validate_normal(normal);
    const auto l{gas.evaluate(left)}, r{gas.evaluate(right)};
    const auto fail = [&](const EulerHllcFailure reason) -> EulerNumericalFluxResult {
        if constexpr (Fallback == EulerHllcFallback::Rusanov)
        {
            auto result{detail::rusanov_evaluated(left, right, normal, l, r)};
            result.fallback_reason = reason;
            return result;
        }
        if constexpr (Fallback == EulerHllcFallback::Hlle)
        {
            if (reason == EulerHllcFailure::StarPressure || reason == EulerHllcFailure::StarState)
            {
                try
                {
                    auto result{detail::hlle_evaluated(left, right, normal, l, r, gas.gamma())};
                    result.fallback_reason = reason;
                    result.fallback_flux = EulerNumericalFlux::Hlle;
                    return result;
                }
                catch (const EulerHlleModelError &error)
                {
                    throw EulerHlleModelError(std::string{failure_message(reason)} +
                                              " HLLE fallback failed: " + error.what());
                }
            }
        }
        throw EulerHllcModelError(failure_message(reason));
    };

    const auto ul{normal_velocity(l.primitive, normal)}, ur{normal_velocity(r.primitive, normal)};
    const long double al{l.thermodynamics.sound_speed}, ar{r.thermodynamics.sound_speed};
    const auto [roe_normal, roe_sound]{detail::roe_normal_and_sound(l, r, ul, ur, gas.gamma())};
    if (!std::isfinite(roe_sound))
        return fail(EulerHllcFailure::Representation);
    const auto sl{std::min({ul - al, ur - ar, roe_normal - roe_sound})};
    const auto sr{std::max({ul + al, ur + ar, roe_normal + roe_sound})};
    const auto wave{std::max(std::abs(sl), std::abs(sr))};
    if (!std::isfinite(wave) || wave > std::numeric_limits<double>::max())
        return fail(EulerHllcFailure::Representation);
    if (!(sl < sr))
        return fail(EulerHllcFailure::WaveFan);
    if (sl >= 0 || sr <= 0)
    {
        try
        {
            const double speed{checked_component(wave)};
            if (sl >= 0)
                return {detail::physical_flux(left, l.primitive, normal, ul), speed};
            return {detail::physical_flux(right, r.primitive, normal, ur), speed};
        }
        catch (const std::runtime_error &)
        {
            return fail(EulerHllcFailure::Representation);
        }
    }

    const auto dl{left.density * (ul - sl)}, dh{right.density * (sr - ur)};
    if (!(dl > 0 && dh > 0 && std::isfinite(dl + dh)))
        return fail(EulerHllcFailure::WaveFan);
    const auto sum{dl + dh}, weight{dh / sum};
    const long double pl{l.primitive.pressure}, pr{r.primitive.pressure};
    const auto contact{std::lerp(ul, ur, weight) + (pl - pr) / sum};
    const auto resolution{8 * std::numeric_limits<long double>::epsilon() * wave};
    if (!(contact - sl > resolution && sr - contact > resolution))
        return fail(EulerHllcFailure::WaveFan);
    const auto star_pressure{std::lerp(pr, pl, weight) + dl * weight * (ul - ur)};
    if (!(star_pressure > 0 && std::isfinite(star_pressure)))
        return fail(EulerHllcFailure::StarPressure);

    const auto a{star(left, ul, sl, contact, pl, normal)}, b{star(right, ur, sr, contact, pr, normal)};
    if (!admissible(a) || !admissible(b))
        return fail(EulerHllcFailure::StarState);
    const auto &s{contact >= 0 ? a : b};
    const auto mass{s.density * contact};
    const auto energy{s.internal + .5L * s.density * (s.ux * s.ux + s.ur * s.ur)};
    try
    {
        // Equivalent to the outer Rankine–Hugoniot flux, using model
        // pressure here and the EOS internal energy only for admissibility.
        return {{checked_component(mass), checked_component(mass * s.ux + star_pressure * normal.x),
                 checked_component(mass * s.ur + star_pressure * normal.y),
                 checked_component((energy + star_pressure) * contact)},
                checked_component(wave)};
    }
    catch (const std::runtime_error &)
    {
        return fail(EulerHllcFailure::Representation);
    }
}

EulerNumericalFluxResult hlle(const ConservativeState &l, const ConservativeState &r, const Vector2 &n,
                              const CaloricallyPerfectGas &gas)
{
    return compute_hlle_flux(l, r, n, gas);
}

EulerNumericalFluxResult slau2(const ConservativeState &l, const ConservativeState &r, const Vector2 &n,
                               const CaloricallyPerfectGas &gas)
{
    return compute_slau2_flux(l, r, n, gas);
}
} // namespace

EulerBoundFlux select_euler_flux(const EulerFluxOptions options)
{
    if (options.method != EulerNumericalFlux::AusmPlusUp && options.ausm_plus_up)
        throw std::invalid_argument("AUSM+-up parameters belong to AUSM+-up.");
    switch (options.method)
    {
    case EulerNumericalFlux::Rusanov:
        if (options.fallback == EulerHllcFallback::Reject)
            return EulerBoundFlux::stateless<compute_rusanov_flux>();
        break;
    case EulerNumericalFlux::Hllc:
        switch (options.fallback)
        {
        case EulerHllcFallback::Reject:
            return EulerBoundFlux::stateless<hllc<EulerHllcFallback::Reject>>();
        case EulerHllcFallback::Rusanov:
            return EulerBoundFlux::stateless<hllc<EulerHllcFallback::Rusanov>>();
        case EulerHllcFallback::Hlle:
            return EulerBoundFlux::stateless<hllc<EulerHllcFallback::Hlle>>();
        }
        break;
    case EulerNumericalFlux::Hlle:
        if (options.fallback == EulerHllcFallback::Reject)
            return EulerBoundFlux::stateless<hlle>();
        break;
    case EulerNumericalFlux::Slau2:
        if (options.fallback == EulerHllcFallback::Reject)
            return EulerBoundFlux::stateless<slau2>();
        break;
    case EulerNumericalFlux::AusmPlusUp:
        if (!options.ausm_plus_up)
            throw std::invalid_argument("AUSM+-up requires an explicit reference Mach.");
        if (options.fallback == EulerHllcFallback::Reject)
            return {[](const EulerAusmPlusUp &context, const ConservativeState &l, const ConservativeState &r,
                       const Vector2 &n, const CaloricallyPerfectGas &gas) { return context(l, r, n, gas); },
                    EulerAusmPlusUp{options.ausm_plus_up.value()}};
        break;
    }
    throw std::invalid_argument("Unsupported Euler numerical flux and fallback combination.");
}

EulerNumericalFluxResult compute_hllc_flux(const ConservativeState &left, const ConservativeState &right,
                                           const Vector2 &unit_normal, const CaloricallyPerfectGas &gas,
                                           const EulerHllcFallback fallback)
{
    return select_euler_flux({EulerNumericalFlux::Hllc, fallback})(left, right, unit_normal, gas);
}
} // namespace cfd
