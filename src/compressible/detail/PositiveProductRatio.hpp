#pragma once

#include <cmath>
#include <limits>

namespace cfd::detail
{

/// Products/ratios of finite positive factors with double's exponent range.
/// The caller checks that the result is representable in its target type.
inline long double positive_product_ratio(const long double a, const long double b, const long double c,
                                          const long double d)
{
    using Double = std::numeric_limits<double>;
    using Wide = std::numeric_limits<long double>;
    if constexpr (Wide::max_exponent > 2 * (Double::max_exponent - Double::min_exponent + Double::digits) &&
                  Wide::min_exponent < -2 * (Double::max_exponent - Double::min_exponent + Double::digits))
    {
        return (a * b) / (c * d);
    }
    else
    {
        // Normalize the factors before multiplying on platforms with a narrow long double exponent range.
        int ea{}, eb{}, ec{}, ed{};
        const auto numerator{std::frexp(a, &ea) * std::frexp(b, &eb)};
        const auto denominator{std::frexp(c, &ec) * std::frexp(d, &ed)};
        return std::scalbn(numerator / denominator, ea + eb - ec - ed);
    }
}

} // namespace cfd::detail
