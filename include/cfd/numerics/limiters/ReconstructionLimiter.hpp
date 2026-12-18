#pragma once

#include <cstdint>

namespace cfd
{

enum class ReconstructionLimiter : std::uint8_t
{
    None,
    NishikawaR3,
    Venkatakrishnan
};

/// Nishikawa (2022), Eq. (5.5) specialized to R3. Allowance is the distance
/// from the anchor to the bound in the direction of the signed increment.
/// All three inputs have the same units. Epsilon is the cube root of the
/// regularization term and may be zero. A zero increment gives one.
/// Throws std::invalid_argument for nonfinite inputs or negative distances.
/// With epsilon zero, coefficient times |increment| is at most allowance.
[[nodiscard]] double nishikawa_r3(long double allowance, long double increment, long double epsilon = 0);

/// Original rational function. Uses the same allowance and signed increment
/// convention as R3. Epsilon is the square root of the regularization term.
/// The coefficient can exceed one when allowance exceeds twice the increment
/// magnitude. Zero increment returns one, including for three zero inputs.
[[nodiscard]] double venkatakrishnan(long double allowance, long double increment, long double epsilon = 0);

/// Slope contraction used by the experimental Euler workspace. The explicit
/// cap gives a continuous but generally nondifferentiable join at ratio two.
[[nodiscard]] double capped_venkatakrishnan(long double allowance, long double increment, long double epsilon = 0);

} // namespace cfd
