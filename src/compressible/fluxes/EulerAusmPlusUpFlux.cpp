#include "cfd/compressible/fluxes/EulerFlux.hpp"

#include "detail/EulerFluxDetail.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <string>

namespace cfd
{
namespace
{
long double square(const long double value)
{
    return value * value;
}

long double mass_split(const long double mach, const bool positive)
{
    // Sign reflection gives the negative split without cancellation at sonic speed.
    const long double oriented{positive ? mach : -mach};
    const long double magnitude{std::abs(mach) >= 1 ? std::max(oriented, 0.0L)
                                                    : .25L * square(1 + oriented) * (1 + .5L * square(1 - oriented))};
    return positive ? magnitude : -magnitude;
}

long double convective_mach(const long double left, const long double right)
{
    if (std::abs(left) >= 1 || std::abs(right) >= 1)
        return mass_split(left, true) + mass_split(right, false);
    if (left < -.5L && right > .5L)
    {
        // Factor the same difference in distances to the two outgoing
        // sonic limits, where the convective Mach vanishes quadratically.
        const long double a{1 + left}, b{1 - right};
        return (left + right) *
               (.75L * (a + b) - .5L * (square(a) + a * b + square(b)) + .125L * (a + b) * (square(a) + square(b)));
    }
    // M4+ + M4- = (ML + MR)/2 + (ML^4 - MR^4)/8. Factor the
    // fourth-power difference to resolve transport down to very small Mach.
    return (left + right) * (.5L + .125L * (left - right) * (square(left) + square(right)));
}

long double pressure_split(const long double mach, const long double scale)
{
    if (std::abs(mach) >= 1)
        return mach > 0 ? 1 : 0;
    if (mach < 0)
    {
        // Factor the extra sonic zero at fa=1 and retain the same
        // polynomial for fa<1 by adding the change in alpha.
        const long double sonic{(1 + mach) * (8 - 9 * mach + 3 * square(mach)) / 16};
        const long double scale_change{(15.0L / 16) * (1 - scale) * (1 + scale) * (-mach) * square(1 - mach)};
        return square(1 + mach) * (sonic + scale_change);
    }
    const long double alpha{(3.0L / 16) * (5 * square(scale) - 4)};
    return square(1 + mach) * (.25L * (2 - mach) + alpha * mach * square(1 - mach));
}

long double pressure_bias(const long double mach, const long double scale)
{
    if (std::abs(mach) >= 1)
        return std::copysign(.5L, mach);
    const long double m2{square(mach)};
    return mach * (m2 * (1.25L - .75L * m2) + (15.0L / 16) * square(scale * (1 - m2)));
}

long double enthalpy(const ConservativeState &state, const double pressure)
{
    return (static_cast<long double>(state.total_energy_density) + pressure) / state.density;
}

long double directional_sound(const long double h, const long double outgoing_speed, const long double factor)
{
    const long double critical_squared{factor * h};
    return critical_squared / std::max(std::sqrt(critical_squared), outgoing_speed);
}
} // namespace

EulerAusmPlusUp::EulerAusmPlusUp(const EulerAusmPlusUpOptions options) : options_(options)
{
    if (!std::isfinite(options.reference_mach) || !(options.reference_mach > 0))
        throw std::invalid_argument("AUSM+-up requires a finite, positive reference Mach.");
    for (const double diffusion : {options.pressure_diffusion, options.velocity_diffusion})
        if (!(diffusion >= 0 && diffusion <= 1))
            throw std::invalid_argument("AUSM+-up requires Kp and Ku in [0,1].");
}

EulerNumericalFluxResult EulerAusmPlusUp::operator()(const ConservativeState &left, const ConservativeState &right,
                                                     const Vector2 &normal, const CaloricallyPerfectGas &gas,
                                                     EulerAusmPlusUpInterface *interface) const
{
    detail::validate_normal(normal);
    const auto l{gas.evaluate(left)}, r{gas.evaluate(right)};
    const long double ul{detail::normal_velocity(l.primitive, normal)},
        ur{detail::normal_velocity(r.primitive, normal)};
    const long double rl{left.density}, rr{right.density}, pl{l.primitive.pressure}, pr{r.primitive.pressure};
    const long double hl{enthalpy(left, l.primitive.pressure)}, hr{enthalpy(right, r.primitive.pressure)};
    const long double gamma{gas.gamma()}, factor{2 * ((gamma - 1) / (gamma + 1))};
    const long double sound{std::min(directional_sound(hl, ul, factor), directional_sound(hr, -ur, factor))};
    if (!(sound > 0) || !std::isfinite(sound) || !std::isfinite(hl) || !std::isfinite(hr))
        throw EulerAusmPlusUpModelError("AUSM+-up critical or interfacial sound speeds are not representable.");

    const long double ml{ul / sound}, mr{ur / sound};
    if (!std::isfinite(ml) || !std::isfinite(mr))
        throw EulerAusmPlusUpModelError("AUSM+-up interfacial Mach numbers are not representable.");
    const long double mean_squared{.5L * square(ml) + .5L * square(mr)};
    const long double mo{
        std::clamp(std::sqrt(mean_squared), std::min(1.0L, static_cast<long double>(options_.reference_mach)), 1.0L)};
    const long double fa{mo * (2 - mo)};
    const long double pp{pressure_split(ml, fa)}, pm{pressure_split(-mr, fa)};
    const long double cutoff{std::max(1 - mean_squared, 0.0L)}; // sigma = 1
    const long double pressure_correction{options_.pressure_diffusion == 0 || cutoff == 0 || pl == pr
                                              ? 0
                                              : -options_.pressure_diffusion * cutoff *
                                                    (((pr - pl) / std::midpoint(rl, rr)) / sound / sound / fa)};
    const long double velocity_correction{options_.velocity_diffusion == 0 || pp == 0 || pm == 0 || ul == ur
                                              ? 0
                                              : -options_.velocity_diffusion * pp * pm * fa * (rl + rr) * sound *
                                                    (ur - ul)};
    const long double mach{convective_mach(ml, mr) + pressure_correction};
    const bool left_upwind{mach >= 0};
    const long double mass{sound * mach * (left_upwind ? rl : rr)};
    const long double pressure{pp * pl + pm * pr + velocity_correction};
    const auto &upwind{left_upwind ? l.primitive : r.primitive};
    try
    {
        using detail::checked_component;
        const EulerNumericalFluxResult result{{checked_component(mass),
                                               checked_component(mass * upwind.velocity_x + pressure * normal.x),
                                               checked_component(mass * upwind.velocity_r + pressure * normal.y),
                                               checked_component(mass * (left_upwind ? hl : hr))},
                                              checked_component(std::max(std::abs(ul) + l.thermodynamics.sound_speed,
                                                                         std::abs(ur) + r.thermodynamics.sound_speed))};
        if (interface != nullptr)
            *interface = {sound,
                          ml,
                          mr,
                          mean_squared,
                          mo,
                          fa,
                          mass_split(ml, true),
                          mass_split(mr, false),
                          pp,
                          pm,
                          pressure_correction,
                          velocity_correction,
                          mach,
                          mass,
                          pressure,
                          pressure_bias(ml, fa),
                          pressure_bias(-mr, fa)};
        return result;
    }
    catch (const std::runtime_error &error)
    {
        throw EulerAusmPlusUpModelError(std::string{"AUSM+-up: "} + error.what());
    }
}
} // namespace cfd
