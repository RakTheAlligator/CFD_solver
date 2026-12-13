#pragma once

#include "cfd/mesh/Types.hpp"

#include <cstdint>

namespace cfd
{
enum class EulerLocalSteadyMethod : std::uint8_t
{
    ForwardEulerLocal,
    ScalarLUSGS,
};

/// Accepted pseudo-CFL range for each method, independent of problem-specific stability.
[[nodiscard]] double maximum_local_steady_cfl(EulerLocalSteadyMethod method);
[[nodiscard]] const char *to_string(EulerLocalSteadyMethod method) noexcept;

struct EulerScalarLuSgsTimings
{
    double preparation_seconds{};
    double factorization_seconds{};
    double forward_seconds{};
    double backward_seconds{};
};

struct EulerLocalSteadyPseudoTimeIdentity
{
    double cfl{};
    Index maximum_iterations{};
    Index maximum_step_attempts{};
    Index maximum_rejected_attempts{};
    bool operator==(const EulerLocalSteadyPseudoTimeIdentity &) const = default;
};

/// Lifetime counters and logical availability of the accepted residual cache.
struct EulerScalarLuSgsContinuation
{
    Index assemblies{};
    Index failed_directions{};
    bool accepted_assembly_ready{};
    EulerLocalSteadyPseudoTimeIdentity pseudo_time{};
    bool operator==(const EulerScalarLuSgsContinuation &) const = default;
};
} // namespace cfd
