#include "cfd/compressible/fluxes/EulerFlux.hpp"

#include "../state/detail/EulerInternalEnergy.hpp"
#include "detail/EulerFluxDetail.hpp"

#include <algorithm>
#include <cmath>
#include <string>

namespace cfd
{
namespace
{
using detail::checked_component;

struct HlleWaves
{
    long double left, right;
    double cfl_bound;
};

/// Rewrite the mass and advective terms before evaluating differences of fluxes.
ConservativeState intermediate_state(const ConservativeState &left, const ConservativeState &right,
                                     const Vector2 &normal, const long double ul, const long double ur,
                                     const long double pl, const long double pr, const HlleWaves &waves,
                                     const double gamma)
{
    const auto width{waves.right - waves.left};
    const auto l{(ul - waves.left) / width}, r{(waves.right - ur) / width};
    const auto pressure_jump{(pl - pr) / width};
    const ConservativeState middle{
        checked_component(l * left.density + r * right.density),
        checked_component(l * left.momentum_x + r * right.momentum_x + pressure_jump * normal.x),
        checked_component(l * left.momentum_r + r * right.momentum_r + pressure_jump * normal.y),
        checked_component(l * left.total_energy_density + r * right.total_energy_density +
                          (pl * ul - pr * ur) / width)};
    if (!(middle.density > 0))
        throw EulerHlleModelError("HLLE intermediate density must be positive.");
    const long double rho{middle.density};
    const auto internal{detail::internal_energy_density(middle, middle.momentum_x / rho, middle.momentum_r / rho)};
    if (!(internal > 0 && std::isfinite(internal)))
        throw EulerHlleModelError("HLLE intermediate internal energy density must be finite and positive.");
    if (!(checked_component((static_cast<long double>(gamma) - 1) * internal) > 0))
        throw EulerHlleModelError("HLLE intermediate pressure must be positive.");
    return middle;
}

EulerNumericalFluxResult evaluate_fan(const ConservativeState &left, const ConservativeState &right,
                                      const Vector2 &normal, const EvaluatedGasState &l, const EvaluatedGasState &r,
                                      const double gamma, EulerHlleFan *fan)
{
    const auto ul{detail::normal_velocity(l.primitive, normal)}, ur{detail::normal_velocity(r.primitive, normal)};
    const long double al{l.thermodynamics.sound_speed}, ar{r.thermodynamics.sound_speed};
    const auto [roe_normal, roe_sound]{detail::roe_normal_and_sound(l, r, ul, ur, gamma)};
    if (!(std::isfinite(roe_normal) && std::isfinite(roe_sound) && roe_sound > 0))
        throw EulerHlleModelError("HLLE Roe acoustics must be finite with positive sound speed.");
    const auto sl{std::min(ul - al, roe_normal - roe_sound)}, sr{std::max(ur + ar, roe_normal + roe_sound)};
    const auto width{sr - sl};
    if (!(width > 0 && std::isfinite(width)))
        throw EulerHlleModelError("HLLE wave speeds do not form a finite ordered fan.");
    const HlleWaves waves{
        sl, sr, checked_component(std::max({std::abs(sl), std::abs(sr), std::abs(ul) + al, std::abs(ur) + ar}))};
    const auto write_fan = [&](const std::optional<ConservativeState> &middle = std::nullopt) {
        if (fan != nullptr)
            *fan = {sl, sr, middle};
    };
    if (sl >= 0 || sr <= 0)
    {
        const auto flux{sl >= 0 ? detail::physical_flux(left, l.primitive, normal, ul)
                                : detail::physical_flux(right, r.primitive, normal, ur)};
        write_fan();
        return {flux, waves.cfl_bound};
    }

    const auto middle{
        intermediate_state(left, right, normal, ul, ur, l.primitive.pressure, r.primitive.pressure, waves, gamma)};
    const auto fl{detail::physical_flux(left, l.primitive, normal, ul)};
    const auto fr{detail::physical_flux(right, r.primitive, normal, ur)};
    const auto wl{sr / width}, wr{-sl / width}, dissipation{-sl * wl};
    const auto combine = [&](const double a, const double b, const double la, const double rb) {
        return checked_component(wl * a + wr * b - dissipation * (static_cast<long double>(rb) - la));
    };
    const EulerFlux flux{combine(fl.mass, fr.mass, left.density, right.density),
                         combine(fl.momentum_x, fr.momentum_x, left.momentum_x, right.momentum_x),
                         combine(fl.momentum_r, fr.momentum_r, left.momentum_r, right.momentum_r),
                         combine(fl.energy, fr.energy, left.total_energy_density, right.total_energy_density)};
    write_fan(middle);
    return {flux, waves.cfl_bound};
}
} // namespace

EulerNumericalFluxResult detail::hlle_evaluated(const ConservativeState &left, const ConservativeState &right,
                                                const Vector2 &normal, const EvaluatedGasState &l,
                                                const EvaluatedGasState &r, const double gamma, EulerHlleFan *fan)
{
    try
    {
        return evaluate_fan(left, right, normal, l, r, gamma, fan);
    }
    catch (const EulerHlleModelError &)
    {
        throw;
    }
    catch (const std::runtime_error &error)
    {
        throw EulerHlleModelError(std::string{"HLLE: "} + error.what());
    }
}

EulerNumericalFluxResult compute_hlle_flux(const ConservativeState &left, const ConservativeState &right,
                                           const Vector2 &normal, const CaloricallyPerfectGas &gas, EulerHlleFan *fan)
{
    detail::validate_normal(normal);
    const auto l{gas.evaluate(left)}, r{gas.evaluate(right)};
    return detail::hlle_evaluated(left, right, normal, l, r, gas.gamma(), fan);
}
} // namespace cfd
