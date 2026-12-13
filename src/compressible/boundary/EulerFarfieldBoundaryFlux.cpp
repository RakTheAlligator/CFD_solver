#include "cfd/compressible/boundary/EulerFarfieldBoundaryFlux.hpp"

#include "../fluxes/detail/EulerFluxDetail.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <optional>
#include <stdexcept>

namespace cfd
{
namespace
{
double checked(const long double value)
{
    if (!std::isfinite(value) || std::abs(value) > std::numeric_limits<double>::max())
        throw std::runtime_error("Euler farfield: non-representable arithmetic.");
    const double stored{static_cast<double>(value)};
    if (value != 0.0L && stored == 0.0)
        throw std::runtime_error("Euler farfield: arithmetic underflows to zero.");
    return stored;
}

struct NormalState
{
    long double rho, un, ut, pressure, sound;
};

NormalState normal_state(const EvaluatedGasState &state, const Vector2 n)
{
    const auto p{state.primitive};
    return {p.density, static_cast<long double>(p.velocity_x) * n.x + static_cast<long double>(p.velocity_r) * n.y,
            -static_cast<long double>(p.velocity_x) * n.y + static_cast<long double>(p.velocity_r) * n.x, p.pressure,
            state.thermodynamics.sound_speed};
}

struct WaveCurve
{
    std::reference_wrapper<const NormalState> initial;
    long double log_initial_pressure, expansion_scale, expansion_exponent, shock_scale, shock_offset;

    WaveCurve(const NormalState &side, const long double gamma)
        : initial(side), log_initial_pressure(std::log(side.pressure)),
          expansion_scale(2.0L * side.sound / (gamma - 1.0L)), expansion_exponent((gamma - 1.0L) / (2.0L * gamma)),
          shock_scale(2.0L / ((gamma + 1.0L) * side.rho)), shock_offset((gamma - 1.0L) / (gamma + 1.0L) * side.pressure)
    {
    }

    long double operator()(const long double log_pressure, long double *slope = nullptr) const
    {
        const long double log_ratio{log_pressure - log_initial_pressure};
        if (log_ratio <= 0.0L)
        {
            const long double exponent{expansion_exponent * log_ratio};
            const long double change{std::expm1(exponent)};
            if (slope != nullptr)
                *slope = expansion_scale * expansion_exponent * (change > -0.5L ? 1.0L + change : std::exp(exponent));
            return expansion_scale * change;
        }
        const long double pressure{std::exp(log_pressure)};
        const long double jump{pressure - initial.get().pressure};
        const long double denominator{pressure + shock_offset};
        const long double factor{std::sqrt(shock_scale / denominator)};
        if (slope != nullptr)
            *slope = pressure * factor * (1.0L - 0.5L * jump / denominator);
        return jump * factor;
    }
};

struct PressurePoint
{
    long double logarithm;
    long double value;
    double pressure;
};

struct PressureBracket
{
    PressurePoint low, high;

    [[nodiscard]] bool adjacent() const
    {
        return std::nextafter(low.pressure, std::numeric_limits<double>::infinity()) >= high.pressure;
    }

    [[nodiscard]] double closest_pressure() const
    {
        return std::abs(low.value) < std::abs(high.value) ? low.pressure : high.pressure;
    }

    [[nodiscard]] long double width() const
    {
        return high.logarithm - low.logarithm;
    }

    void update(const long double logarithm, const long double value)
    {
        if (!std::isfinite(value))
            throw std::runtime_error("Euler farfield: invalid pressure wave curve.");
        auto &endpoint{value < 0.0L ? low : high};
        endpoint = {logarithm, value, checked(std::exp(logarithm))};
    }
};

// A small Newton correction only triggers this check. Acceptance requires an
// evaluated root at a double pressure or opposite signs at adjacent doubles.
std::optional<double> adjacent_root(const auto &function, const double pressure, const long double min_log,
                                    const long double max_log)
{
    const long double logarithm{std::log(static_cast<long double>(pressure))};
    if (logarithm < min_log || logarithm > max_log)
        return {};
    const long double value{function(logarithm)};
    if (!std::isfinite(value))
        return {};
    if (value == 0.0L)
        return pressure;
    const bool below{value < 0.0L};
    const double neighbor{std::nextafter(pressure, below ? std::numeric_limits<double>::infinity() : 0.0)};
    if (!(neighbor > 0.0) || !std::isfinite(neighbor))
        return {};
    const long double neighbor_log{std::log(static_cast<long double>(neighbor))};
    if (neighbor_log < min_log || neighbor_log > max_log || neighbor_log == logarithm)
        return {};
    const long double neighbor_value{function(neighbor_log)};
    if (!std::isfinite(neighbor_value) || (neighbor_value != 0.0L && (neighbor_value < 0.0L) == below))
        return {};
    if (std::abs(value) == std::abs(neighbor_value))
        return std::max(pressure, neighbor);
    return std::abs(value) < std::abs(neighbor_value) ? pressure : neighbor;
}

std::optional<long double> try_newton(const auto &function, PressureBracket &bracket)
{
    const auto min_log{bracket.low.logarithm}, max_log{bracket.high.logarithm};
    long double proposed{min_log};
    // Limit acceleration work separately so bisection keeps its full budget.
    for (int attempt = 0; attempt < 24; ++attempt)
    {
        if (bracket.adjacent())
            return bracket.closest_pressure();
        const auto width{bracket.width()};
        const bool use_newton{proposed > bracket.low.logarithm && proposed < bracket.high.logarithm};
        const auto trial{use_newton ? proposed : bracket.low.logarithm + width / 2.0L};
        if (trial == bracket.low.logarithm || trial == bracket.high.logarithm)
            return std::exp(trial);
        long double derivative{};
        const auto value{function(trial, &derivative)};
        if (value == 0.0L)
            return std::exp(trial);
        const bool usable_derivative{std::isfinite(derivative) && derivative > 0.0L};
        const auto correction{usable_derivative ? value / derivative : 0.0L};
        // A rounded neighbor can lie just outside the active bracket.
        // Its sign is still usable inside the original mixed bracket.
        if (usable_derivative && std::abs(correction) <= 4.0L * std::numeric_limits<double>::epsilon())
            if (const auto root{adjacent_root(function, checked(std::exp(trial)), min_log, max_log)})
                return *root;
        bracket.update(trial, value);
        // Force a midpoint next if a Newton step barely shrank the bracket.
        proposed = usable_derivative && (!use_newton || bracket.width() < 0.75L * width) ? trial - correction
                                                                                         : bracket.low.logarithm;
    }
    return {};
}

long double bisect_pressure(const auto &function, PressureBracket bracket)
{
    for (int iteration = 0; iteration < 128; ++iteration)
    {
        if (bracket.adjacent())
            return bracket.closest_pressure();
        const auto middle{bracket.low.logarithm + bracket.width() / 2.0L};
        if (middle == bracket.low.logarithm || middle == bracket.high.logarithm)
            return std::exp(middle);
        const auto value{function(middle)};
        if (value == 0.0L)
            return std::exp(middle);
        bracket.update(middle, value);
    }
    throw std::runtime_error("Euler farfield: pressure root did not resolve.");
}

long double star_pressure(const WaveCurve &left, const WaveCurve &right, const long double gamma)
{
    const auto &left_state{left.initial.get()}, &right_state{right.initial.get()};
    if (right_state.un - left_state.un >= 2.0L * (left_state.sound + right_state.sound) / (gamma - 1.0L))
        throw EulerBoundaryCompatibilityError("Euler farfield: vacuum-generating normal Riemann data are unsupported.");
    const auto function = [&](const long double log_pressure, long double *slope = nullptr) {
        long double left_slope{}, right_slope{};
        const auto value = left(log_pressure, slope != nullptr ? &left_slope : nullptr) +
                           right(log_pressure, slope != nullptr ? &right_slope : nullptr) + right_state.un -
                           left_state.un;
        if (slope != nullptr)
            *slope = left_slope + right_slope;
        return value;
    };
    const long double min_log{std::log(static_cast<long double>(std::numeric_limits<double>::denorm_min()))};
    const long double max_log{std::log(static_cast<long double>(std::numeric_limits<double>::max()))};
    long double lower{std::min(left.log_initial_pressure, right.log_initial_pressure)};
    long double upper{std::max(left.log_initial_pressure, right.log_initial_pressure)};
    long double upper_value{function(upper)};
    long double lower_value{};
    // A strict sign change between the side pressures brackets a mixed wave.
    // Equal pressures and two-shock data go straight to the full lower bound.
    bool mixed_bracket{};
    if (lower < upper && std::isfinite(upper_value) && upper_value >= 0.0L)
    {
        lower_value = function(lower);
        if (lower_value == 0.0L)
            return std::exp(lower);
        mixed_bracket = std::isfinite(lower_value) && lower_value < 0.0L;
    }
    if (!mixed_bracket)
    {
        lower = min_log;
        lower_value = function(lower);
        if (lower_value == 0.0L)
            return std::exp(lower);
        if (!(lower_value < 0.0L))
            throw std::runtime_error("Euler farfield: positive star pressure is below the representable range.");
    }
    while (upper_value < 0.0L)
    {
        if (upper == max_log)
            throw std::runtime_error("Euler farfield: star pressure exceeds the representable range.");
        upper = std::min(max_log, upper + std::log(2.0L));
        upper_value = function(upper);
    }
    if (upper_value == 0.0L)
        return std::exp(upper);
    if (!(upper_value > 0.0L))
        throw std::runtime_error("Euler farfield: invalid pressure wave curve.");
    PressureBracket bracket{{lower, lower_value, checked(std::exp(lower))},
                            {upper, upper_value, checked(std::exp(upper))}};
    if (mixed_bracket)
        if (const auto root{try_newton(function, bracket)})
            return *root;
    return bisect_pressure(function, bracket);
}

NormalState star_state(const NormalState &side, const long double pressure, const long double un,
                       const long double gamma)
{
    const long double ratio{pressure / side.pressure}, c{(gamma - 1.0L) / (gamma + 1.0L)};
    const long double rho{side.rho * (ratio > 1.0L ? (ratio + c) / (c * ratio + 1.0L) : std::pow(ratio, 1.0L / gamma))};
    if (!std::isfinite(rho) || !(rho > 0.0L))
        throw std::runtime_error("Euler farfield: invalid star density.");
    return {rho, un, side.ut, pressure, std::sqrt(gamma * pressure / rho)};
}

long double shock_speed(const NormalState &side, const long double pressure, const long double sign,
                        const long double gamma)
{
    return side.un +
           sign * side.sound *
               std::sqrt((gamma + 1.0L) / (2.0L * gamma) * pressure / side.pressure + (gamma - 1.0L) / (2.0L * gamma));
}

NormalState sample(const NormalState &side, const NormalState &star, const long double sign, const long double gamma)
{
    if (star.pressure > side.pressure)
        return sign * shock_speed(side, star.pressure, sign, gamma) <= 0.0L ? side : star;
    if (sign * (side.un + sign * side.sound) <= 0.0L)
        return side;
    if (sign * (star.un + sign * star.sound) >= 0.0L)
        return star;
    // The boundary lies inside a rarefaction: its local characteristic speed is zero.
    const long double sound{2.0L / (gamma + 1.0L) * (side.sound - sign * (gamma - 1.0L) * side.un / 2.0L)};
    const long double ratio{sound / side.sound};
    return {side.rho * std::pow(ratio, 2.0L / (gamma - 1.0L)), -sign * sound, side.ut,
            side.pressure * std::pow(ratio, 2.0L * gamma / (gamma - 1.0L)), sound};
}

EulerFarfieldRegime regime(const double mach)
{
    if (mach <= -1.0)
        return EulerFarfieldRegime::SupersonicInflow;
    if (mach < 0.0)
        return EulerFarfieldRegime::SubsonicInflow;
    if (mach < 1.0)
        return EulerFarfieldRegime::SubsonicOutflow;
    return EulerFarfieldRegime::SupersonicOutflow;
}
} // namespace

EulerFarfieldBoundaryFluxResult compute_euler_farfield_boundary_flux(const ConservativeState &inside,
                                                                     const Vector2 &outward_unit_normal,
                                                                     const EulerBoundaryCondition &condition,
                                                                     const CaloricallyPerfectGas &gas)
{
    const Vector2 n{outward_unit_normal};
    if (condition.type() != EulerBoundaryConditionType::Farfield)
        throw std::invalid_argument("Euler farfield flux requires a Farfield condition.");
    if (!std::isfinite(n.x) || !std::isfinite(n.y) ||
        std::abs(std::hypot(n.x, n.y) - 1.0) > 64.0 * std::numeric_limits<double>::epsilon())
        throw std::invalid_argument("Euler farfield requires a finite unit normal.");
    const auto left{normal_state(gas.evaluate(inside), n)};
    const auto outside{gas.to_conservative(condition.prescribed_state())};
    const auto right{normal_state(gas.evaluate(outside), n)};
    const long double gamma{gas.gamma()};
    const WaveCurve left_wave{left, gamma}, right_wave{right, gamma};
    const long double pressure{star_pressure(left_wave, right_wave, gamma)};
    const long double log_pressure{std::log(pressure)};
    const long double un{(left.un + right.un + right_wave(log_pressure) - left_wave(log_pressure)) / 2.0L};
    const auto left_star{star_state(left, pressure, un, gamma)}, right_star{star_state(right, pressure, un, gamma)};
    const auto trace{un >= 0.0L ? sample(left, left_star, -1.0L, gamma) : sample(right, right_star, 1.0L, gamma)};
    const auto boundary{gas.to_conservative({checked(trace.rho), checked(trace.un * n.x - trace.ut * n.y),
                                             checked(trace.un * n.y + trace.ut * n.x), checked(trace.pressure)})};
    const auto evaluated{gas.evaluate(boundary)};
    const auto &primitive{evaluated.primitive};
    const long double trace_un{detail::normal_velocity(primitive, n)};
    const auto sound{evaluated.thermodynamics.sound_speed};
    const double mach{checked(trace_un / sound)};
    long double wave{std::max({std::abs(left.un) + left.sound, std::abs(right.un) + right.sound,
                               std::abs(un) + left_star.sound, std::abs(un) + right_star.sound})};
    wave = std::max(wave, std::abs(trace_un) + sound);
    if (pressure > left.pressure)
        wave = std::max(wave, std::abs(shock_speed(left, pressure, -1.0L, gamma)));
    if (pressure > right.pressure)
        wave = std::max(wave, std::abs(shock_speed(right, pressure, 1.0L, gamma)));
    double stored_wave{checked(wave)};
    if (static_cast<long double>(stored_wave) < wave)
        stored_wave = std::nextafter(stored_wave, std::numeric_limits<double>::infinity());
    if (!std::isfinite(stored_wave) || !(stored_wave > 0.0))
        throw std::runtime_error("Euler farfield requires a finite positive wave bound.");
    return {boundary, detail::physical_flux(boundary, primitive, n, trace_un), stored_wave, mach, regime(mach)};
}
} // namespace cfd
