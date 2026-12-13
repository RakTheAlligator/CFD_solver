#pragma once

#include "cfd/compressible/fluxes/EulerFlux.hpp"

#include <cmath>
#include <utility>

namespace cfd::detail
{

void validate_normal(const Vector2 &normal);
double checked_component(long double value);
long double normal_velocity(const PrimitiveState &state, const Vector2 &normal);
EulerFlux physical_flux(const ConservativeState &state, const PrimitiveState &primitive, const Vector2 &normal,
                        long double un);

/// Roe acoustic speeds expressed without subtracting lab-frame kinetic energy.
inline std::pair<long double, long double> roe_normal_and_sound(const EvaluatedGasState &left,
                                                                const EvaluatedGasState &right, const long double ul,
                                                                const long double ur, const double gamma)
{
    const long double al{left.thermodynamics.sound_speed}, ar{right.thermodynamics.sound_speed};
    const auto wl{std::sqrt(static_cast<long double>(left.primitive.density))};
    const auto wr{std::sqrt(static_cast<long double>(right.primitive.density))};
    const auto right_weight{wr / (wl + wr)}, left_weight{wl / (wl + wr)};
    const long double dx{static_cast<long double>(right.primitive.velocity_x) - left.primitive.velocity_x};
    const long double dr{static_cast<long double>(right.primitive.velocity_r) - left.primitive.velocity_r};
    const auto sound{std::sqrt(left_weight * al * al + right_weight * ar * ar +
                               .5L * (gamma - 1) * left_weight * right_weight * (dx * dx + dr * dr))};
    return {std::lerp(ul, ur, right_weight), sound};
}

RusanovFluxResult rusanov_evaluated(const ConservativeState &left, const ConservativeState &right,
                                    const Vector2 &unit_normal, const EvaluatedGasState &evaluated_left,
                                    const EvaluatedGasState &evaluated_right);

EulerNumericalFluxResult hlle_evaluated(const ConservativeState &left, const ConservativeState &right,
                                        const Vector2 &normal, const EvaluatedGasState &l, const EvaluatedGasState &r,
                                        double gamma, EulerHlleFan *fan = nullptr);

} // namespace cfd::detail
