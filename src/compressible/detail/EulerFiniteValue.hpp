#pragma once

#include <cmath>
#include <limits>
#include <stdexcept>

namespace cfd::detail
{
inline double finite_value(const long double value)
{
    if (!std::isfinite(value) || std::abs(value) > std::numeric_limits<double>::max())
        throw std::runtime_error("Axisymmetric Euler arithmetic is not representable as finite double.");
    return static_cast<double>(value);
}

} // namespace cfd::detail
