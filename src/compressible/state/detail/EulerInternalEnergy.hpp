#pragma once

#include "cfd/compressible/state/ConservativeField.hpp"

namespace cfd::detail
{

/// Callers check density and finiteness before evaluating the thermodynamics.
inline long double internal_energy_density(const ConservativeState &u, const long double ux, const long double ur)
{
    const long double mx{u.momentum_x}, mr{u.momentum_r};
    const long double kinetic{0.5L * (mx * ux + mr * ur)};
    return static_cast<long double>(u.total_energy_density) - kinetic;
}

} // namespace cfd::detail
