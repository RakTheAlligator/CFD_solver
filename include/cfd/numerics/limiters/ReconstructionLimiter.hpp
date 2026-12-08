#pragma once

#include <cstdint>

namespace cfd
{

enum class ReconstructionLimiter : std::uint8_t
{
    None,
    NishikawaR3
};

/// Nishikawa (2022), Eq. (5.5) specialized to R3. Allowance is the distance
/// from the anchor to the bound in the direction of the signed increment.
/// All three inputs have the same units. Epsilon is the cube root of the
/// regularization term and may be zero. A zero increment gives one.
/// Throws std::invalid_argument for nonfinite inputs or negative distances.
/// With epsilon zero, coefficient times |increment| is at most allowance.
[[nodiscard]] double nishikawa_r3(long double allowance, long double increment, long double epsilon = 0);

} // namespace cfd
