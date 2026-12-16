#pragma once

#include "AxisymmetricEulerManufactured.hpp"
#include "EulerBoundaryAwareBounds.hpp"

namespace cfd::verification
{
struct BoundaryMmsFixture
{
    std::string_view name;
    Index n;
    bool axis;
    EulerTubeCells elements;
};

inline constexpr std::array boundary_mms_cases{BoundaryMmsFixture{"annulus", 16, false, EulerTubeCells::Quad},
                                               BoundaryMmsFixture{"tube", 8, true, EulerTubeCells::Quad},
                                               BoundaryMmsFixture{"tube", 16, true, EulerTubeCells::Quad},
                                               BoundaryMmsFixture{"tube", 32, true, EulerTubeCells::Quad},
                                               BoundaryMmsFixture{"tri", 16, true, EulerTubeCells::Triangle},
                                               BoundaryMmsFixture{"hybrid", 16, true, EulerTubeCells::AxialHybrid}};

using Regions = std::array<bool, 6>;
inline constexpr std::array<std::string_view, 6> region_names{"all",    "boundary", "interior",
                                                              "corner", "outer",    "interface"};

inline Regions regions(const Point2 center, const BoundaryMmsFixture fixture)
{
    const double h{1. / static_cast<double>(fixture.n)};
    const auto x_edge{center.x < h || center.x > 1 - h};
    const auto bottom{center.y < (fixture.axis ? 0. : .25) + h};
    const auto top{center.y > 1 - h};
    const auto border{x_edge || bottom || top};
    return {true,    border,
            !border, x_edge && (bottom || top),
            top,     fixture.elements == EulerTubeCells::AxialHybrid && std::abs(center.x - .5) < h};
}

inline auto boundary_mms_data(const Mesh &mesh)
{
    constexpr auto pi{std::numbers::pi_v<long double>};
    auto means{
        all_mach::wall_means(mesh, [](long double x, long double r) { return mms_conservative(mms_primitive(x, r)); })};
    std::vector<EulerIntegralQuantities> sources;
    sources.reserve(mesh.cell_count());
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto rate{integrate_axisymmetric_cell<4>(mesh, cell, mms_weighted_source).meridional};
        sources.push_back({static_cast<double>(2 * pi * rate[0]), static_cast<double>(2 * pi * rate[1]),
                           static_cast<double>(2 * pi * rate[2]), static_cast<double>(2 * pi * rate[3])});
    }
    return std::pair{std::move(means), std::move(sources)};
}
} // namespace cfd::verification
