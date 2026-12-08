#pragma once

#include "cfd/compressible/EulerFlux.hpp"

namespace cfd::detail
{

void validate_normal(const Vector2 &normal);
double checked_component(long double value);
long double normal_velocity(const PrimitiveState &state, const Vector2 &normal);
EulerFlux physical_flux(const ConservativeState &state, const PrimitiveState &primitive, const Vector2 &normal,
                        long double un);

RusanovFluxResult rusanov_evaluated(const ConservativeState &left, const ConservativeState &right,
                                    const Vector2 &unit_normal, const EvaluatedGasState &evaluated_left,
                                    const EvaluatedGasState &evaluated_right);

} // namespace cfd::detail
