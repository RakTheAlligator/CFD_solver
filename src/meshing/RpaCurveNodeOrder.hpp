#pragma once

#include "cfd/mesh/Types.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <span>
#include <stdexcept>

namespace cfd::detail
{

/// Sort local Gmsh node indices by their coordinate along a CAD curve.
/// Gmsh can omit parametric coordinates, even when requested.
inline void order_rpa_curve_nodes(std::span<const double> parameters, std::span<Index> order)
{
    if (parameters.size() != order.size() ||
        !std::ranges::all_of(parameters, [](double parameter) { return std::isfinite(parameter); }))
    {
        throw std::runtime_error("RPA Gmsh curve nodes require one finite parameter per node.");
    }

    std::iota(order.begin(), order.end(), Index{0});
    std::ranges::sort(order, {}, [parameters](Index i) { return parameters[i]; });
}

} // namespace cfd::detail
