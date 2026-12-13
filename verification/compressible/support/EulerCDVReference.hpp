#pragma once

#include "EulerCDV.hpp"
#include "EulerNozzle.hpp"

#include <array>
#include <cmath>
#include <numeric>
#include <optional>

namespace cfd::verification::cdv
{
struct Flow
{
    double mach{}, pressure{}, temperature{}, density{}, velocity{}, total_pressure{};
};

inline Flow isentropic_state(const double mach, const double total_pressure = p0)
{
    const double theta{1 + .5 * (heat_capacity_ratio - 1) * mach * mach};
    const double temperature{t0 / theta},
        pressure{total_pressure * std::pow(theta, -heat_capacity_ratio / (heat_capacity_ratio - 1))};
    const double velocity{mach * std::sqrt(heat_capacity_ratio * gas_constant * temperature)};
    return {mach, pressure, temperature, pressure / (gas_constant * temperature), velocity, total_pressure};
}

struct NormalShock
{
    double x{};
    Flow upstream, downstream;
    double downstream_critical_area{};
};

class Reference
{
  public:
    explicit Reference(const Regime regime) : regime_(regime)
    {
        if (regime_ == Regime::Subsonic)
        {
            const double mach_exit{std::sqrt(
                2 * std::expm1(-(heat_capacity_ratio - 1) / heat_capacity_ratio * std::log(pressure_ratio(regime_))) /
                (heat_capacity_ratio - 1))};
            critical_area_ =
                area(length) / static_cast<double>(std::exp(nozzle_log_area_ratio(mach_exit, heat_capacity_ratio)));
        }
        else if (regime_ == Regime::InternalShock)
        {
            double lower{throat}, upper{length};
            const double target{p0 * pressure_ratio(regime_)};
            if (!(exit_pressure(shock_at(lower)) > target && exit_pressure(shock_at(upper)) < target))
                throw std::runtime_error("NASA pressure ratio does not bracket an internal shock.");
            for (int i = 0; i < 60; ++i)
            {
                const double midpoint{std::midpoint(lower, upper)};
                if (exit_pressure(shock_at(midpoint)) > target)
                    lower = midpoint;
                else
                    upper = midpoint;
            }
            shock_ = shock_at(std::midpoint(lower, upper));
        }
    }

    [[nodiscard]] const std::optional<NormalShock> &shock() const noexcept
    {
        return shock_;
    }

    [[nodiscard]] Flow at(const double x) const
    {
        const double a{area(x)};
        if (shock_.has_value() && x >= shock_->x)
            return isentropic_state(
                nozzle_mach_from_area(a / shock_->downstream_critical_area, false, heat_capacity_ratio),
                shock_->downstream.total_pressure);
        const bool supersonic{regime_ != Regime::Subsonic && x > throat};
        return isentropic_state(nozzle_mach_from_area(a / critical_area_, supersonic, heat_capacity_ratio));
    }

    [[nodiscard]] double mass_flow() const
    {
        const auto sonic{isentropic_state(1)};
        return critical_area_ * sonic.density * sonic.velocity;
    }

  private:
    static NormalShock shock_at(const double x)
    {
        const double a{area(x)}, gm{heat_capacity_ratio - 1};
        const auto left{isentropic_state(nozzle_mach_from_area(a / throat_area, true, heat_capacity_ratio))};
        const double m2{left.mach * left.mach};
        const double m_right{std::sqrt((1 + .5 * gm * m2) / (heat_capacity_ratio * m2 - .5 * gm))};
        const double pressure{left.pressure * (1 + 2 * heat_capacity_ratio / (heat_capacity_ratio + 1) * (m2 - 1))};
        auto right{isentropic_state(m_right)};
        right.total_pressure *= pressure / right.pressure;
        right.pressure = pressure;
        right.density = pressure / (gas_constant * right.temperature);
        const double critical{a / static_cast<double>(std::exp(nozzle_log_area_ratio(m_right, heat_capacity_ratio)))};
        return {x, left, right, critical};
    }

    static double exit_pressure(const NormalShock &shock)
    {
        return isentropic_state(
                   nozzle_mach_from_area(area(length) / shock.downstream_critical_area, false, heat_capacity_ratio),
                   shock.downstream.total_pressure)
            .pressure;
    }

    Regime regime_;
    double critical_area_{throat_area};
    std::optional<NormalShock> shock_;
};

inline ConservativeState conservative(const Flow &q, const CaloricallyPerfectGas &gas)
{
    return gas.to_conservative({q.density, q.velocity, 0, q.pressure});
}

/// Project into the actual straight-sided revolved cells. A radial-fraction
/// ring contributes a constant multiplier which cancels in each cell mean.
inline ConservativeField initial_field(const Index nx, const Index nr, const Reference &reference, const bool uniform)
{
    const CaloricallyPerfectGas gas{heat_capacity_ratio, gas_constant};
    if (uniform)
        return ConservativeField{nx * nr, conservative(isentropic_state(.2), gas)};
    constexpr std::array points{-.9602898564975363, -.7966664774136267, -.5255324099163290, -.1834346424956498,
                                .1834346424956498,  .5255324099163290,  .7966664774136267,  .9602898564975363};
    constexpr std::array weights{.1012285362903763, .2223810344533745, .3137066458778873, .3626837833783620,
                                 .3626837833783620, .3137066458778873, .2223810344533745, .1012285362903763};
    ConservativeField result{nx * nr};
    for (Index i = 0; i < nx; ++i)
    {
        const double left{axial_node(i, nx)}, right{axial_node(i + 1, nx)};
        const double rl{radius(left)}, rr{radius(right)};
        std::array<long double, 4> integrated{};
        const auto integrate = [&](const double a, const double b) {
            for (Index k = 0; k < points.size(); ++k)
            {
                const double x{std::lerp(a, b, (1 + points.at(k)) / 2)};
                const long double r{std::lerp(rl, rr, (x - left) / (right - left))};
                const long double weight{(b - a) * weights.at(k) * r * r};
                const auto q{conservative(reference.at(x), gas)};
                integrated[0] += weight;
                integrated[1] += weight * q.density;
                integrated[2] += weight * q.momentum_x;
                integrated[3] += weight * q.total_energy_density;
            }
        };
        const auto &shock{reference.shock()};
        if (shock.has_value() && left < shock->x && shock->x < right)
        {
            integrate(left, shock->x);
            integrate(shock->x, right);
        }
        else
            integrate(left, right);
        const ConservativeState mean{static_cast<double>(integrated[1] / integrated[0]),
                                     static_cast<double>(integrated[2] / integrated[0]), 0,
                                     static_cast<double>(integrated[3] / integrated[0])};
        (void)gas.evaluate(mean);
        for (Index j = 0; j < nr; ++j)
            result.set_state(j * nx + i, mean);
    }
    return result;
}
} // namespace cfd::verification::cdv
