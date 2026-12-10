#pragma once

#include <cstdint>

namespace cfd
{
enum class EulerResidualSmoothing : std::uint8_t
{
    None,
    ImplicitJacobi
};

/// Optional filter of the local steady update direction.
struct EulerResidualSmoothingOptions
{
    EulerResidualSmoothing method{EulerResidualSmoothing::None};
    double coefficient{}; ///< Dimensionless graph weight.
    unsigned sweeps{4};

    [[nodiscard]] bool operator==(const EulerResidualSmoothingOptions &) const = default;
};

void validate_euler_residual_smoothing(const EulerResidualSmoothingOptions &options);
} // namespace cfd
