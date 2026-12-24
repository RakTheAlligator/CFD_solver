#pragma once

#include "cfd/compressible/solvers/AxisymmetricSteadyViscousSolver.hpp"
#include "cfd/compressible/solvers/detail/SteadyViscousIteration.hpp"
#include "cfd/configuration/EulerCase.hpp"

#include <charconv>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string_view>

namespace cfd::verification::annulus
{
namespace steady = cfd::detail::steady_viscous;
using steady::require;

struct PressureCase
{
    explicit PressureCase(const Index axial, const Index radial)
        : grid(configuration::build_annular_case_mesh({2.4, .65, 1.45, axial, radial}).mesh),
          initial(grid.cell_count(), gas.to_conservative({1.003, .0009, 0, 3.009}))
    {
    }

    Mesh grid;
    CaloricallyPerfectGas gas{1.5, 1};
    ConstantMolecularTransport properties{.45, 3};
    EulerBoundaryConditions convective{4,
                                       {EulerBoundaryConditionType::SlipWall, EulerBoundaryConditionType::SlipWall,
                                        EulerBoundaryCondition::total_conditions_inlet(3.018, 3, {1, 0}),
                                        EulerBoundaryCondition::pressure_outlet(3)}};
    std::array<ViscousWallPatch, 4> walls{NoSlipWall{IsothermalWall{3}}, NoSlipWall{IsothermalWall{3}},
                                          ViscousOpenBoundary::Inlet, ViscousOpenBoundary::Outlet};
    ConservativeField initial;
};

inline void check_ports(const PressureCase &f, const ConservativeField &state, const bool write_faces)
{
    const auto &grid{f.grid};
    const AxisymmetricGeometry geometry{grid};
    detail::AxisymmetricEulerSpatialOperator convection{grid, f.gas, f.convective};
    convection.prepare_open_traces();
    detail::EulerSpatialAssemblyTrace trace{grid.face_count(), grid.cell_count()};
    convection.assemble_traced(state, trace);
    const auto open{convection.assembly().open_traces()};
    AxisymmetricViscousOperator viscous{geometry, f.properties, {f.walls, WallNormalGradient::ProjectedOwner}};
    viscous.assemble_conservative(state, f.gas, {{}, {}, open});
    // Check the shared residual against an independently sequenced
    // convective plus viscous assembly, including every port corner.
    steady::ConstantResidual residual{geometry, f.gas, f.convective, f.properties, f.walls};
    steady::Evaluation assembled{state.size()};
    residual.evaluate(state, assembled, steady::RateUse::Initial);
    for (Index cell = 0; cell < state.size(); ++cell)
    {
        const auto e{steady::field_components(convection.residual().state(cell))};
        const auto v{steady::field_components(viscous.residual().state(cell))};
        for (Index part = 0; part < 4; ++part)
            require(assembled.rate[steady::index(cell, part)] ==
                        static_cast<double>((static_cast<long double>(e.at(part)) + v.at(part)) /
                                            geometry.cell_volumes()[cell]),
                    "Stationary residual disagrees with traced spatial assembly.");
    }
    if (write_faces)
        std::clog << "patch,cell,x,r,area,mass,momentumX,momentumR,energy,tx,tr,work,heat,mach\n";
    for (Index face = 0; face < grid.face_count(); ++face)
    {
        const auto adjacency{grid.face_adjacencies()[face]};
        if (!adjacency.is_boundary())
            continue;
        const auto id{grid.face_boundary_ids()[face]};
        const auto area_vector{geometry.face_area_vectors()[face]};
        const auto area{std::hypot(area_vector.x, area_vector.y)};
        const auto e{trace.face_fluxes()[face]};
        const auto v{viscous.face_fluxes()[face]};
        const auto &point{open[face].front()};
        if (id >= 2)
        {
            const bool inlet{id == 2};
            require(point.available && (inlet ? point.normal_mach < 0 : point.normal_mach > 0) &&
                        std::abs(point.normal_mach) < 1,
                    "The axial trace must have the prescribed subsonic sign.");
            const auto p{f.gas.evaluate(point.conservative).primitive};
            const double h0{(point.conservative.total_energy_density + p.pressure) / p.density};
            const auto same = [](double x, double y) { return std::abs(x - y) <= 1e-12 * std::max(1., std::abs(y)); };
            require(same(e.mass, p.density * p.velocity_x * area_vector.x) &&
                        same(e.momentum_x, e.mass * p.velocity_x + area_vector.x * p.pressure) &&
                        same(e.momentum_r, e.mass * p.velocity_r) && same(e.energy, e.mass * h0),
                    "Open flux disagrees with the outward physical trace.");
            if (inlet)
                require(same(h0, 9.) && same(p.pressure * std::pow(3 * p.density / p.pressure, 3), 3.018) &&
                            p.velocity_r == 0,
                        "Inlet stagnation data mismatch.");
            else
                require(same(p.pressure, 3.) && v.heat_out == 0, "Outlet pressure or insulation mismatch.");
        }
        else
            require(e.mass == 0 && e.energy == 0 && v.work == 0, "Stationary wall leaks mass or work.");
        if (write_faces)
        {
            const auto center{grid.face_centers()[face]};
            std::clog << id << ',' << adjacency.owner << ',' << center.x << ',' << center.y << ',' << area << ','
                      << e.mass << ',' << e.momentum_x << ',' << e.momentum_r << ',' << e.energy << ',' << v.traction.x
                      << ',' << v.traction.y << ',' << v.work << ',' << v.heat_out << ',' << point.normal_mach << '\n';
        }
    }
    if (write_faces)
        std::clog << "sources," << convection.radial_source() << ','
                  << std::accumulate(viscous.hoop_sources().begin(), viscous.hoop_sources().end(), 0.L) << '\n';
}

inline void control()
{
    const PressureCase f{4, 4};
    const AxisymmetricGeometry geometry{f.grid};
    auto state{f.initial};
    for (Index cell = 0; cell < state.size(); ++cell)
    {
        const auto [x, r]{f.grid.cell_centers()[cell]};
        state.set_state(
            cell, f.gas.to_conservative({1.003 + .0002 * r, .0008 + .0001 * x * r, .00001 * r, 3.009 - .003 * x}));
    }
    check_ports(f, state, false);
    steady::ConstantResidual residual{geometry, f.gas, f.convective, f.properties, f.walls};
    steady::Iterates u{f.gas, state};
    u.initial(residual);
    const auto ledger{u.evaluation()};
    steady::ImplicitDirection dense{geometry, f.walls};
    steady::ImplicitDirection sparse{geometry, f.walls, 1, steady::Linearization::Complete,
                                     steady::MatrixStorage::Colored};
    dense.linearize(residual, state);
    sparse.linearize(residual, state);
    const auto *graph{sparse.colored_jacobian()};
    require(graph != nullptr, "Missing sparse pattern.");
    double omitted{}, shared{};
    Index occupied{};
    for (Eigen::Index col = 0; col < ledger.rate.size(); ++col)
        for (Eigen::Index row = 0; row < ledger.rate.size(); ++row)
        {
            const double entry{dense.coefficient(row, col)};
            if (!graph->has_slot(row, col))
                omitted = std::max(omitted, std::abs(entry));
            else
            {
                occupied += entry != 0;
                shared = std::max(shared, std::abs(entry - sparse.coefficient(row, col)));
            }
        }
    require(omitted < 1e-12 && shared < 5e-10 && occupied > 0, "Incomplete open boundary Jacobian.");
    constexpr double dt{.1};
    const auto update{sparse.solve(ledger, dt)};
    const auto defect{(update / dt - dense.apply(update) - ledger.rate).cwiseAbs().maxCoeff() /
                      std::max(1., ledger.linf)};
    require(defect < 2e-10, "Open solve lost a continuity equation.");
    const auto dense_update{dense.solve(ledger, dt)};
    require((update - dense_update).cwiseAbs().maxCoeff() < 2e-10,
            "The pressure step differs from the dense solution.");
    steady::Vec reverse{steady::Vec::Zero(ledger.rate.size())};
    reverse[steady::index(3, 1)] = -.01;
    require(!u.attempt(residual, reverse, 1, true) && u.rejections == 1 && !u.last_rejection.empty() &&
                u.accepted == 0 && u.evaluation().rate == ledger.rate &&
                u.evaluation().integrated_rate == ledger.integrated_rate &&
                u.evaluation().boundary_and_source_rate == ledger.boundary_and_source_rate,
            "Rejected outlet backflow changed the accepted ledger.");
    for (Index cell = 0; cell < state.size(); ++cell)
        require(steady::field_components(state.state(cell)) == steady::field_components(u.state_now().state(cell)),
                "Rejected outlet backflow changed the accepted field.");
    require(u.evaluation().closure == ledger.closure && u.evaluation().wall_heat == ledger.wall_heat &&
                u.evaluation().wall_traction == ledger.wall_traction,
            "Port rejection corrupted the accepted diagnostics.");
    require(u.attempt(residual, update, 1, true), "Retry after rejected outlet flow failed.");
    std::cout << "entries,nonzero,missing,shared,defect,rejections\n"
              << ledger.rate.size() * ledger.rate.size() << ',' << occupied << ',' << omitted << ',' << shared << ','
              << defect << ',' << u.rejections << '\n';
}

inline void flow(const std::string_view level, const std::string_view target)
{
    Index n{};
    const auto [end, error]{std::from_chars(level.data(), level.data() + level.size(), n)};
    require(error == std::errc{} && end == level.data() + level.size() && (n == 4 || n == 8 || n == 12 || n == 16),
            "Select 4, 8, 12 or 16 radial layers.");
    require(target == "base" || target == "tight", "Select base or tight stopping.");
    const auto threshold{target == "base" ? 1e-9 : 1e-10};
    const PressureCase f{5 * n, n};
    AxisymmetricSteadyViscousSolver solver{f.grid, f.initial, f.gas, f.convective, f.properties, f.walls};
    solver.advance(threshold);
    const auto d{solver.diagnostics()};
    require(d.maximum_rate <= threshold, "The pressure annulus did not converge.");
    std::clog << std::setprecision(std::numeric_limits<double>::max_digits10) << "CONVERGED," << d.iterations << ','
              << d.rejected << ',' << d.maximum_rate << ',' << d.relative_mass_drift << '\n';
    check_ports(f, solver.state(), true);
    std::cout << std::setprecision(std::numeric_limits<double>::max_digits10)
              << "cell,rho,rhoUx,rhoUr,rhoE,rhoRate,rhoUxRate,rhoUrRate,rhoERate\n";
    for (Index cell = 0; cell < f.grid.cell_count(); ++cell)
    {
        std::cout << cell;
        for (const auto value : steady::field_components(solver.state().state(cell)))
            std::cout << ',' << value;
        for (const auto value : solver.normalized_rate(cell))
            std::cout << ',' << value;
        std::cout << '\n';
    }
}
} // namespace cfd::verification::annulus
