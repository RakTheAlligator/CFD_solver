#pragma once

#include "EulerGeometricWallFit.hpp"
#include "cfd/mesh/MeshBuilder.hpp"

#include <iostream>
#include <optional>

namespace cfd::verification::all_mach
{
enum class WallShape : std::uint8_t
{
    Tube,
    Cone,
    Skew,
    Graded
};
enum class WallFit : std::uint8_t
{
    Historical,
    Axial,
    Geometric,
    Integrated
};
inline constexpr std::array wall_fits{WallFit::Historical, WallFit::Axial, WallFit::Geometric};
inline const CaloricallyPerfectGas wall_gas{gamma, 1};

inline std::string_view name(const WallFit fit)
{
    switch (fit)
    {
    case WallFit::Historical:
        return "historical";
    case WallFit::Axial:
        return "axial";
    case WallFit::Geometric:
        return "geometric";
    case WallFit::Integrated:
        return "integrated";
    }
    throw std::invalid_argument("Unknown wall reconstruction selection.");
}

inline auto wall_mesh(const Index nx, const Index nr, const WallShape shape = WallShape::Tube,
                      const EulerTubeCells elements = EulerTubeCells::Quad)
{
    auto raw{make_euler_tube(nx, nr, elements)};
    for (auto &point : raw.nodes)
    {
        if (shape == WallShape::Cone || shape == WallShape::Skew)
        {
            point.x = 1 + 1.4 * point.x;
            point.y *= .5 * point.x;
            if (shape == WallShape::Skew)
                point.x += .2 * point.y;
        }
        if (shape == WallShape::Graded)
            point.y *= point.y;
    }
    return build_mesh(std::move(raw));
}

inline EulerBoundaryConditions wall_boundaries(const std::optional<BoundaryId> single = std::nullopt)
{
    std::vector<EulerBoundaryCondition> bc{Boundary::Axis};
    for (BoundaryId i = 1; i < 4; ++i)
        bc.emplace_back(!single || *single == i ? Boundary::SlipWall : Boundary::Transmissive);
    return {4, std::move(bc)};
}

inline ConservativeState conservative_state(const Values &u)
{
    return {static_cast<double>(u[0]), static_cast<double>(u[1]), static_cast<double>(u[2]), static_cast<double>(u[3])};
}

template <class ProfileAtPoint> ConservativeField wall_means(const Mesh &mesh, const ProfileAtPoint &profile)
{
    ConservativeField result{mesh.cell_count()};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
        result.set_state(cell,
                         conservative_state(integrate_axisymmetric_cell<4>(mesh, cell, profile).volume_average()));
    return result;
}

inline void require_wall(const bool condition, const char *why)
{
    if (!condition)
        throw std::runtime_error(why);
}

inline Values sum_rates(const ConservativeField &rates, const std::span<const double> scale = {})
{
    Values out{};
    for (Index cell = 0; cell < rates.size(); ++cell)
        add_weighted(out, values(rates.state(cell)), scale.empty() ? 1 : scale[cell]);
    return out;
}

inline long double maximum_absolute(const Values &q)
{
    long double out{};
    for (const auto x : q)
        out = std::max(out, std::abs(x));
    return out;
}

inline void print_values(const Values &q)
{
    for (const auto x : q)
        std::cout << ',' << x;
}

class GeometricWallExperiment
{
  public:
    GeometricWallExperiment(const Mesh &mesh, const EulerBoundaryConditions &bc, const WallFit fit,
                            const EulerNumericalFlux flux = EulerNumericalFlux::Slau2,
                            const EulerPositivity positivity = EulerPositivity::ConservativeContraction,
                            const EulerReconstructionLimiterOptions limiter = {})
        : op(mesh, wall_gas, bc, detail::EulerSpatialMode::PolynomialParity, EulerStencilExtent::Automatic, limiter,
             positivity, {flux}, false,
             fit == WallFit::Integrated ? EulerBoundaryReconstructionOptions{EulerBoundaryReconstruction::MeanVariance,
                                                                             {"left", "right", "wall"}}
                                        : EulerBoundaryReconstructionOptions{}),
          trace(mesh.face_count(), mesh.cell_count())
    {
        if (fit == WallFit::Axial)
            adjustment = [prepared = PreparedAxialWallFit{op, AxialFit::MeanVariance}](const auto &field, auto slopes) {
                prepared.apply(field, slopes);
            };
        if (fit == WallFit::Geometric)
            adjustment = [prepared = prepare_geometric_wall_fit(op)](const auto &field, auto slopes) {
                prepared.apply(field, slopes);
            };
    }

    void assemble(const ConservativeField &field, const std::span<const EulerIntegralQuantities> sources = {})
    {
        op.assemble_traced(field, trace, sources, adjustment);
    }

    detail::AxisymmetricEulerSpatialOperator op;
    detail::EulerSpatialAssemblyTrace trace;
    detail::EulerGradientAdjustment adjustment;
};
} // namespace cfd::verification::all_mach
