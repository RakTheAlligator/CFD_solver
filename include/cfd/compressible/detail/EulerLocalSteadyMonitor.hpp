#pragma once

#include "cfd/mesh/Types.hpp"

#include <array>

namespace cfd
{
struct EulerLocalSteadyOptions;
struct EulerLocalSteadyResult;

namespace detail
{
/// Decision history for the local Euler solver, independent of Mesh and fields.
/// The integrator supplies one successfully evaluated observation per index.
class EulerLocalSteadyMonitor
{
  public:
    [[nodiscard]] bool has_observation() const noexcept
    {
        return observed_;
    }

    void observe(EulerLocalSteadyResult &result, const EulerLocalSteadyOptions &options, bool other_checks_pass);

  private:
    std::array<double, 4> initial_residual_{}, window_peaks_{}, reference_window_peaks_{};
    Index stable_checks_{}, window_checks_{}, unproductive_windows_{};
    bool observed_{}, have_reference_window_{};

    [[nodiscard]] bool update_stagnation(const EulerLocalSteadyOptions &options, bool above_absolute_tolerance);
};
} // namespace detail
} // namespace cfd
