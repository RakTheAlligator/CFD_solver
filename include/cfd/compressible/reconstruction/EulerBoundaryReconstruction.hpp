#pragma once

#include <cstdint>
#include <set>
#include <string>
#include <string_view>

namespace cfd
{
enum class EulerBoundaryReconstruction : std::uint8_t
{
    None,
    MeanVariance
};

struct EulerBoundaryReconstructionOptions
{
    EulerBoundaryReconstruction type{EulerBoundaryReconstruction::None};
    std::set<std::string, std::less<>> patches; ///< Canonical set of selected SlipWall boundary names.
    bool operator==(const EulerBoundaryReconstructionOptions &) const = default;
};

inline constexpr std::string_view euler_mean_variance_identity{"WallMeanVariance-1"};
} // namespace cfd
