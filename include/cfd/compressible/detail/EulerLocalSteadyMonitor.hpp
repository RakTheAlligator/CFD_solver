#pragma once

#include "cfd/mesh/Types.hpp"

#include <array>

namespace cfd
{
struct EulerLocalSteadyOptions;
struct EulerLocalSteadyResult;

namespace detail
{
struct EulerLocalSteadyMonitorState
{
    std::array<double, 4> initial_residual{}, window_peaks{}, reference_window_peaks{};
    Index stable_checks{}, window_checks{}, unproductive_windows{};
    bool observed{}, have_reference_window{};
    bool operator==(const EulerLocalSteadyMonitorState &) const = default;
};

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
    [[nodiscard]] EulerLocalSteadyMonitorState restart_state() const noexcept;
    void restore(const EulerLocalSteadyMonitorState &state, const EulerLocalSteadyResult &result,
                 const EulerLocalSteadyOptions &options);

  private:
    std::array<double, 4> initial_residual_{}, window_peaks_{}, reference_window_peaks_{};
    Index stable_checks_{}, window_checks_{}, unproductive_windows_{};
    bool observed_{}, have_reference_window_{};

    [[nodiscard]] bool update_stagnation(const EulerLocalSteadyOptions &options, bool residuals_pass);
};
} // namespace detail
} // namespace cfd
