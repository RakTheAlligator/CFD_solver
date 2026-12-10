#pragma once

#include "EulerTube.hpp"

#include <cmath>
#include <cstdint>
#include <numbers>
#include <stdexcept>
#include <string_view>

namespace cfd::verification::cdv
{
enum class Regime : std::uint8_t
{
    Subsonic,
    Supersonic,
    InternalShock
};

inline Regime parse_regime(const std::string_view text)
{
    if (text == "89")
        return Regime::Subsonic;
    if (text == "16")
        return Regime::Supersonic;
    if (text == "75")
        return Regime::InternalShock;
    throw std::invalid_argument("Expected the NASA exit pressure ratio as 89, 16 or 75.");
}

inline constexpr double inch{0.0254}, length{10 * inch}, throat{length / 2}, throat_area{inch * inch};
inline constexpr double heat_capacity_ratio{1.4}, gas_constant{287.05};
inline constexpr double p0{6894.757293168}, t0{100.0 * 5 / 9};

enum class BoundaryTag : std::uint8_t
{
    Axis,
    Wall,
    Inlet,
    Outlet,
    Count
};

inline constexpr BoundaryId boundary_id(const BoundaryTag tag)
{
    return static_cast<BoundaryId>(tag);
}

inline double pressure_ratio(const Regime regime)
{
    switch (regime)
    {
    case Regime::Subsonic:
        return .89;
    case Regime::Supersonic:
        return .16;
    case Regime::InternalShock:
        return .75;
    }
    throw std::invalid_argument("Unknown NASA CDV regime.");
}

inline double area(const double x)
{
    if (!std::isfinite(x) || x < 0 || x > length)
        throw std::invalid_argument("CDV coordinate must belong to [0,L].");
    const double cosine{std::cos((2 * x / length - 1) * std::numbers::pi)};
    return throat_area * (x < throat ? 1.75 - .75 * cosine : 1.25 - .25 * cosine);
}

inline double radius(const double x)
{
    return std::sqrt(area(x) / std::numbers::pi);
}

inline double axial_node(const Index i, const Index nx)
{
    return (static_cast<double>(i) / static_cast<double>(nx)) * length;
}

inline RawMeshData make_mesh(const Index nx, const Index nr)
{
    if (nx < 4 || nx > 400 || nx % 2 != 0 || nr < 2 || nr > 120)
        throw std::invalid_argument("CDV requires even nx in [4,400] and nr in [2,120].");
    auto raw{make_euler_tube(nx, nr)};
    raw.boundary_groups = {{boundary_id(BoundaryTag::Axis), "axis"},
                           {boundary_id(BoundaryTag::Wall), "wall"},
                           {boundary_id(BoundaryTag::Inlet), "inlet"},
                           {boundary_id(BoundaryTag::Outlet), "outlet"}};
    for (auto &point : raw.nodes)
    {
        point.x *= length;
        point.y *= radius(point.x);
    }
    return raw;
}

inline EulerBoundaryConditions boundaries(const Regime regime, const bool strict_supersonic = false)
{
    if (strict_supersonic && regime != Regime::Supersonic)
        throw std::invalid_argument("Strict supersonic extrapolation requires regime 16.");
    using Type = EulerBoundaryConditionType;
    const auto outlet{strict_supersonic ? EulerBoundaryCondition{Type::SupersonicOutlet}
                                        : EulerBoundaryCondition::pressure_outlet(pressure_ratio(regime) * p0)};
    return {boundary_id(BoundaryTag::Count),
            {Type::Axis, Type::SlipWall, EulerBoundaryCondition::total_conditions_inlet(p0, t0, {1, 0}), outlet}};
}
} // namespace cfd::verification::cdv
