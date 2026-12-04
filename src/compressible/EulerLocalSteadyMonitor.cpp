#include "cfd/compressible/detail/EulerLocalSteadyMonitor.hpp"

#include "EulerFiniteValue.hpp"
#include "cfd/compressible/AxisymmetricEulerSteadySolver.hpp"

#include <algorithm>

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

bool EulerLocalSteadyMonitor::update_stagnation(const EulerLocalSteadyOptions &options, const bool above_absolute_tolerance)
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
        if (!have_reference_window_ || reference <= options.residual_tolerance)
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
    return above_absolute_tolerance && unproductive_windows_ >= options.stagnation_windows;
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
    const double worst{*std::max_element(maxima.begin(), maxima.end())};
    const bool stagnated{update_stagnation(options, worst > options.residual_tolerance)};
    observed_ = true;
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
