#include "cfd/compressible/monitoring/detail/EulerLocalSteadyMonitor.hpp"

#include "../detail/EulerFiniteValue.hpp"
#include "cfd/compressible/solvers/AxisymmetricEulerSteadySolver.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace cfd::detail
{
namespace
{
double reduction_ratio(const double residual, const double initial, const double tolerance)
{
    return finite_value(static_cast<long double>(residual) / std::max(initial, tolerance));
}

bool residual_passes(const double residual, const double initial, const EulerLocalSteadyOptions &options)
{
    return residual <= options.residual_tolerance &&
           (initial <= options.residual_tolerance ||
            reduction_ratio(residual, initial, options.residual_tolerance) <= options.residual_reduction);
}
} // namespace

EulerLocalSteadyMonitorState EulerLocalSteadyMonitor::restart_state() const noexcept
{
    return {initial_residual_,     window_peaks_, reference_window_peaks_, stable_checks_, window_checks_,
            unproductive_windows_, observed_,     have_reference_window_};
}

void EulerLocalSteadyMonitor::restore(const EulerLocalSteadyMonitorState &state, const EulerLocalSteadyResult &result,
                                      const EulerLocalSteadyOptions &options)
{
    for (const auto &group : {state.initial_residual, state.window_peaks, state.reference_window_peaks})
        if (!std::ranges::all_of(group, [](const double q) { return std::isfinite(q) && q >= 0; }))
            throw std::invalid_argument("Local Euler restart has invalid monitor residuals.");
    if ((!state.observed && (state != EulerLocalSteadyMonitorState{} || result.iteration != 0)) ||
        (!state.have_reference_window &&
         (state.unproductive_windows != 0 || state.reference_window_peaks != std::array<double, 4>{})) ||
        (state.window_checks == 0 && state.window_peaks != std::array<double, 4>{} && state.have_reference_window) ||
        state.stable_checks > options.consecutive_checks || state.window_checks >= options.stagnation_checks ||
        state.unproductive_windows > options.stagnation_windows ||
        (result.status == EulerLocalSteadyStatus::Converged && state.stable_checks != options.consecutive_checks) ||
        (result.status == EulerLocalSteadyStatus::Running && state.stable_checks == options.consecutive_checks))
        throw std::invalid_argument("Local Euler restart has inconsistent monitor counters.");
    initial_residual_ = state.initial_residual;
    window_peaks_ = state.window_peaks;
    reference_window_peaks_ = state.reference_window_peaks;
    stable_checks_ = state.stable_checks;
    window_checks_ = state.window_checks;
    unproductive_windows_ = state.unproductive_windows;
    observed_ = state.observed;
    have_reference_window_ = state.have_reference_window;
}

bool EulerLocalSteadyMonitor::update_stagnation(const EulerLocalSteadyOptions &options, const bool residuals_pass)
{
    if (!observed_ || ++window_checks_ < options.stagnation_checks)
        return false;

    // Use complete peak windows to avoid interpreting a trough of a damped
    // oscillation as progress. Keep each reference until a significant decrease.
    bool progress{!have_reference_window_};
    for (Index k = 0; k < window_peaks_.size(); ++k)
    {
        auto &reference{reference_window_peaks_.at(k)};
        const double peak{window_peaks_.at(k)};
        if (!have_reference_window_ || residual_passes(reference, initial_residual_.at(k), options))
            reference = peak;
        else if (peak < (1.0 - options.minimum_residual_progress) * reference)
        {
            reference = peak;
            progress = true;
        }
    }
    if (progress)
        unproductive_windows_ = 0;
    else if (unproductive_windows_ < options.stagnation_windows)
        ++unproductive_windows_;
    window_peaks_.fill(0);
    window_checks_ = 0;
    have_reference_window_ = true;
    return !residuals_pass && unproductive_windows_ >= options.stagnation_windows;
}

void EulerLocalSteadyMonitor::observe(EulerLocalSteadyResult &result, const EulerLocalSteadyOptions &options,
                                      const bool other_checks_pass)
{
    const auto &maxima{result.maximum_cell_residual};
    if (!observed_)
        initial_residual_ = maxima;
    bool residuals_pass{true};
    for (Index k = 0; k < maxima.size(); ++k)
    {
        const double residual{maxima.at(k)};
        const double initial{initial_residual_.at(k)};
        result.residual_reduction.at(k) = reduction_ratio(residual, initial, options.residual_tolerance);
        residuals_pass = residuals_pass && residual_passes(residual, initial, options);
        window_peaks_.at(k) = std::max(window_peaks_.at(k), residual);
    }

    const bool passed{observed_ && result.iteration >= options.minimum_iterations && residuals_pass &&
                      other_checks_pass};
    stable_checks_ = passed ? stable_checks_ + 1 : 0;
    const bool stagnated{update_stagnation(options, residuals_pass)};
    observed_ = true;

    const double worst{*std::max_element(maxima.begin(), maxima.end())};
    const double initial_worst{*std::max_element(initial_residual_.begin(), initial_residual_.end())};
    if (worst >
        static_cast<long double>(options.maximum_residual_growth) * std::max(initial_worst, options.residual_tolerance))
        result.status = EulerLocalSteadyStatus::Diverged;
    if (result.status == EulerLocalSteadyStatus::Running)
    {
        if (stable_checks_ >= options.consecutive_checks)
            result.status = EulerLocalSteadyStatus::Converged;
        else if (result.iteration >= options.maximum_iterations)
            result.status = EulerLocalSteadyStatus::MaximumIterations;
        else if (stagnated)
            result.status = EulerLocalSteadyStatus::Stagnated;
    }
}
} // namespace cfd::detail
