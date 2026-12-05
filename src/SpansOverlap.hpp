#pragma once

#include <functional>
#include <span>

#include "cfd/math/Vector2.hpp"

namespace cfd::detail
{
/// Detects partial overlap, including a scalar view of a vector component.
template <class Left, class Right>
[[nodiscard]] inline bool storage_overlaps(std::span<const Left> first, std::span<const Right> second) noexcept
{
    if (first.empty() || second.empty())
        return false;
    const auto first_bytes{std::as_bytes(first)};
    const auto second_bytes{std::as_bytes(second)};
    const std::less<const std::byte *> precedes;
    return precedes(first_bytes.data(), second_bytes.data() + second_bytes.size()) &&
           precedes(second_bytes.data(), first_bytes.data() + first_bytes.size());
}

[[nodiscard]] inline bool spans_overlap(std::span<const double> first, std::span<const double> second) noexcept
{
    return storage_overlaps(first, second);
}

[[nodiscard]] inline bool spans_overlap(std::span<const double> first, std::span<const Vector2> second) noexcept
{
    return storage_overlaps(first, second);
}
} // namespace cfd::detail
