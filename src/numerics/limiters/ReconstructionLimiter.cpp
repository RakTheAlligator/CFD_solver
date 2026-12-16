#include "cfd/numerics/limiters/ReconstructionLimiter.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace cfd
{

double nishikawa_r3(const long double allowance, const long double increment, const long double epsilon)
{
    if (!std::isfinite(allowance) || !std::isfinite(increment) || !std::isfinite(epsilon) || allowance < 0 ||
        epsilon < 0)
        throw std::invalid_argument("R3 requires finite inputs and nonnegative allowance and epsilon.");

    const long double magnitude{std::abs(increment)};
    if (magnitude == 0 || allowance - magnitude >= magnitude)
        return 1;

    // Homogeneity removes the physical scale before forming cubic terms.
    const long double scale{std::max({allowance, magnitude, epsilon})};
    const long double a{allowance / scale}, b{magnitude / scale}, e{epsilon / scale};
    const long double numerator{a * (a * a + 4 * b * b) + e * e * e};
    const long double gap{2 * b - a};
    return static_cast<double>(numerator / (numerator + b * gap * gap));
}

double venkatakrishnan(const long double allowance, const long double increment, const long double epsilon)
{
    if (!std::isfinite(allowance) || !std::isfinite(increment) || !std::isfinite(epsilon) || allowance < 0 ||
        epsilon < 0)
        throw std::invalid_argument("Venkatakrishnan requires finite inputs and nonnegative allowance and epsilon.");

    const long double magnitude{std::abs(increment)};
    if (magnitude == 0)
        return 1;

    const long double scale{std::max({allowance, magnitude, epsilon})};
    const long double a{allowance / scale}, b{magnitude / scale}, e{epsilon / scale};
    const long double common{a * a + e * e};
    return static_cast<double>((common + 2 * a * b) / (common + b * (a + 2 * b)));
}

double capped_venkatakrishnan(const long double allowance, const long double increment, const long double epsilon)
{
    return std::min(1.0, venkatakrishnan(allowance, increment, epsilon));
}

} // namespace cfd
