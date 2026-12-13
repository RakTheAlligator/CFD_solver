#include "cfd/compressible/fluxes/EulerFlux.hpp"

#include "detail/EulerFluxDetail.hpp"

#include <algorithm>
#include <cmath>
#include <string>

namespace cfd
{
namespace
{
long double positive_pressure_split(const long double mach)
{
    const long double shift{1 + mach};
    return .25L * (2 - mach) * shift * shift;
}

long double square(const long double value)
{
    return value * value;
}

long double transport_mass(const long double rl, const long double rr, const long double ul, const long double ur,
                           const long double shared_speed_fraction)
{
    const long double density_sum{rl + rr};
    // Same-sign traces have g=0. Express mass as the upwind density
    // times the signed mean to avoid subtracting downwind mass rates.
    if ((ul >= 0 && ur >= 0) || (ul <= 0 && ur <= 0))
        return (ul >= 0 && ur >= 0 ? rl : rr) * ((rl * ul + rr * ur) / density_sum);

    // In the outgoing transonic limit only the last term survives. Keep
    // the small remaining mass rate as a product of differences.
    return rl * std::max(ul, 0.0L) + rr * std::min(ur, 0.0L) +
           shared_speed_fraction * (rl * rr / density_sum) * (std::abs(ur) - std::abs(ul));
}
} // namespace

EulerNumericalFluxResult compute_slau2_flux(const ConservativeState &left, const ConservativeState &right,
                                            const Vector2 &normal, const CaloricallyPerfectGas &gas,
                                            EulerSlau2Interface *interface)
{
    detail::validate_normal(normal);
    const auto l{gas.evaluate(left)}, r{gas.evaluate(right)};
    const long double ul{detail::normal_velocity(l.primitive, normal)},
        ur{detail::normal_velocity(r.primitive, normal)};
    const long double al{l.thermodynamics.sound_speed}, ar{r.thermodynamics.sound_speed};
    const long double sound{.5L * al + .5L * ar};
    const long double ml{ul / sound}, mr{ur / sound};
    const long double tl{std::clamp(ml, -1.0L, 1.0L)}, tr{std::clamp(mr, -1.0L, 1.0L)};
    const long double rms{std::sqrt(.5L * (square(l.primitive.velocity_x) + square(l.primitive.velocity_r) +
                                           square(r.primitive.velocity_x) + square(r.primitive.velocity_r)))};
    if (!(sound > 0) || !std::isfinite(ml) || !std::isfinite(mr) || !std::isfinite(rms))
        throw EulerSlau2ModelError("SLAU2 interfacial Mach numbers or speed are not representable.");
    const long double chi{square(1 - std::min(1.0L, rms / sound))};
    const long double outgoing_left{-std::min(tl, 0.0L)}, outgoing_right{std::max(tr, 0.0L)};
    const long double shared_speed_fraction{(1 - outgoing_left) + outgoing_left * (1 - outgoing_right)};
    const long double rl{left.density}, rr{right.density}, pl{l.primitive.pressure}, pr{r.primitive.pressure};
    const long double mass{transport_mass(rl, rr, ul, ur, shared_speed_fraction) - .5L * chi * ((pr - pl) / sound)};

    // Use complementary pressure weights without subtracting nearly equal
    // numbers at a sonic limit. Evaluate beta_L+beta_R-1 as a factored
    // difference of the two centered cubics for small Mach numbers.
    const long double beta_l{positive_pressure_split(tl)}, beta_r{positive_pressure_split(-tr)};
    const long double weight_l{.5L * (beta_l + positive_pressure_split(tr))};
    const long double weight_r{.5L * (positive_pressure_split(-tl) + beta_r)};
    const long double split_sum{.25L * (tl - tr) * (3 - tl * tl - tl * tr - tr * tr)};
    const long double pressure{weight_l * pl + weight_r * pr + split_sum * rms * sound * (.5L * rl + .5L * rr)};

    // The sign of the mass rate selects one transported state without forming
    // (m +/- |m|)/2 or evaluating unused enthalpy on the downwind side.
    const auto &upwind{mass >= 0 ? left : right};
    const auto &primitive{mass >= 0 ? l.primitive : r.primitive};
    const long double energy{mass == 0
                                 ? 0
                                 : (mass / upwind.density) *
                                       (static_cast<long double>(upwind.total_energy_density) + primitive.pressure)};
    try
    {
        using detail::checked_component;
        const EulerNumericalFluxResult result{
            {checked_component(mass), checked_component(mass * primitive.velocity_x + pressure * normal.x),
             checked_component(mass * primitive.velocity_r + pressure * normal.y), checked_component(energy)},
            checked_component(std::max(std::abs(ul) + al, std::abs(ur) + ar))};
        if (interface != nullptr)
            *interface = {sound, ml, mr, rms, chi, outgoing_left * outgoing_right, beta_l, beta_r, mass, pressure};
        return result;
    }
    catch (const std::runtime_error &error)
    {
        throw EulerSlau2ModelError(std::string{"SLAU2: "} + error.what());
    }
}
} // namespace cfd
