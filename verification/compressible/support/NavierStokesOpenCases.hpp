#pragma once

#include "ViscousWallCases.hpp"
#include "cfd/compressible/solvers/AxisymmetricNavierStokesSolver.hpp"

namespace cfd::verification::open_ns
{

inline const CaloricallyPerfectGas gas(1.5, 1);
inline constexpr double density{1}, pressure{3};
inline constexpr std::array<ViscousWallPatch, 4> through_flow{ViscousAxis{}, ViscousOpenBoundary::Farfield,
                                                              ViscousOpenBoundary::Inlet, ViscousOpenBoundary::Outlet};
inline constexpr std::array<ViscousWallPatch, 4> curved_duct{ViscousAxis{}, NoSlipWall{AdiabaticWall{}},
                                                             ViscousOpenBoundary::Inlet, ViscousOpenBoundary::Outlet};
inline constexpr std::array<ViscousWallPatch, 4> ambient{ViscousAxis{}, ViscousOpenBoundary::Farfield,
                                                         ViscousOpenBoundary::Farfield, ViscousOpenBoundary::Farfield};

inline Mesh mapped(const Index n, const EulerTubeCells topology, const double ri = 0)
{
    auto raw{make_euler_tube(n, n, topology)};
    for (auto &p : raw.nodes)
        p.y = ri + p.y * (0.8 + .17 * p.x + .06 * std::sin(std::numbers::pi * p.x));
    return build_mesh(std::move(raw)).mesh;
}

inline EulerBoundaryConditions ends(const double speed, const bool solid, const bool supersonic,
                                    const bool all_farfield = false)
{
    using BC = EulerBoundaryConditionType;
    const auto outside{EulerBoundaryCondition::farfield({density, speed, 0, pressure})};
    if (all_farfield)
        return {4, {BC::Axis, outside, outside, outside}};
    const auto lateral{solid ? EulerBoundaryCondition{BC::SlipWall} : outside};
    if (supersonic)
        return {4,
                {BC::Axis, lateral, EulerBoundaryCondition::supersonic_inlet({density, speed, 0, pressure}),
                 BC::SupersonicOutlet}};
    const double ratio{1 + (gas.gamma() - 1) * speed * speed / (2 * gas.gamma() * pressure / density)};
    return {4,
            {BC::Axis, lateral,
             EulerBoundaryCondition::total_conditions_inlet(pressure * std::pow(ratio, gas.gamma() / (gas.gamma() - 1)),
                                                            3 * ratio, {1, 0}),
             EulerBoundaryCondition::pressure_outlet(pressure)}};
}

inline AxisymmetricEulerOptions options(const double cfl = .35)
{
    AxisymmetricEulerOptions o;
    o.spatial_mode = EulerSpatialDiscretization::PolynomialParity;
    o.time_integrator = EulerTimeIntegrator::SspRk2;
    o.positivity = EulerPositivity::ConservativeContraction;
    o.cfl = cfl;
    o.maximum_steps = 3000;
    o.maximum_rejected_steps = 1200;
    return o;
}

inline ConservativeField uniform(const Mesh &mesh, const double speed)
{
    ConservativeField result(mesh.cell_count());
    const auto state{gas.to_conservative({density, speed, 0, pressure})};
    for (Index c = 0; c < result.size(); ++c)
        result.set_state(c, state);
    return result;
}

} // namespace cfd::verification::open_ns
