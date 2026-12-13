#include "../support/TestUtils.hpp"
#include "cfd/compressible/boundary/EulerCharacteristicBoundaryFlux.hpp"
#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "compressible/support/EulerCDVReference.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace
{
using namespace cfd;
using namespace cfd::detail;
using namespace cfd::verification::cdv;
using cfd::test::require;
using cfd::test::require_near;
using cfd::test::require_throws;

void verify_mesh(const Index nx, const Index nr)
{
    const auto built{build_mesh(make_mesh(nx, nr))};
    const auto &mesh{built.mesh};
    const AxisymmetricGeometry geometry{mesh};
    require(mesh.cell_count() == nx * nr && mesh.nodes().size() == (nx + 1) * (nr + 1) &&
                mesh.face_count() == nx * (nr + 1) + nr * (nx + 1),
            "CDV connectivity cardinality.");
    std::array<Index, boundary_id(BoundaryTag::Count)> boundary_faces{};
    std::array<double, boundary_id(BoundaryTag::Count)> boundary_areas{};
    const auto adjacency{mesh.face_adjacencies()};
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto [owner, neighbor]{adjacency[face]};
        const auto a{mesh.cell_centers()[owner]};
        const auto b{adjacency[face].is_boundary() ? mesh.face_centers()[face] : mesh.cell_centers()[neighbor]};
        const auto n{mesh.face_area_vectors()[face]};
        require((b.x - a.x) * n.x + (b.y - a.y) * n.y > 0, "CDV face orientation.");
        if (adjacency[face].is_boundary())
        {
            const auto group{mesh.face_boundary_ids()[face]};
            ++boundary_faces.at(group);
            boundary_areas.at(group) += geometry.face_area_vectors()[face].x;
            if (group == boundary_id(BoundaryTag::Axis))
            {
                const auto s{geometry.face_area_vectors()[face]};
                require(s.x == 0 && s.y == 0, "CDV axis has zero physical surface.");
            }
        }
    }
    require(boundary_faces == std::array<Index, boundary_id(BoundaryTag::Count)>{nx, nx, nr, nr},
            "CDV boundary groups.");
    require_near(boundary_areas[boundary_id(BoundaryTag::Inlet)] / area(0), -1, 2.e-14, "CDV inlet revolved area.");
    require_near(boundary_areas[boundary_id(BoundaryTag::Outlet)] / area(length), 1, 2.e-14,
                 "CDV outlet revolved area.");

    const auto offsets{mesh.cell_node_offsets()};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const Index i{cell % nx}, j{cell / nx};
        const double rl{radius(axial_node(i, nx))}, rr{radius(axial_node(i + 1, nx))};
        const double ring{static_cast<double>(2 * j + 1) / static_cast<double>(nr * nr)};
        const double expected{std::numbers::pi * length / static_cast<double>(nx) * (rl * rl + rl * rr + rr * rr) *
                              ring / 3};
        require_near(geometry.cell_volumes()[cell] / expected, 1, 2.e-13, "CDV frustum cell volume.");
        require(mesh.cell_types()[cell] == CellType::Quadrilateral, "CDV quadrilateral topology.");
        const auto nodes{mesh.cell_nodes().subspan(offsets[cell], offsets[cell + 1] - offsets[cell])};
        for (Index k = 0; k < nodes.size(); ++k)
        {
            const auto a{mesh.nodes()[nodes[k]]}, b{mesh.nodes()[nodes[(k + 1) % nodes.size()]]};
            const auto c{mesh.nodes()[nodes[(k + 2) % nodes.size()]]};
            const double ux{b.x - a.x}, uy{b.y - a.y}, vx{c.x - b.x}, vy{c.y - b.y};
            require((ux * vy - uy * vx) > .95 * std::hypot(ux, uy) * std::hypot(vx, vy),
                    "CDV positive, well-oriented quadrilateral corner.");
        }
    }
}

void geometry()
{
    require_near(area(0) / throat_area, 2.5, 1.e-14, "CDV inlet area.");
    require_near(area(throat) / throat_area, 1, 1.e-14, "CDV throat area.");
    require_near(area(length) / throat_area, 1.5, 1.e-14, "CDV outlet area.");
    require(area(throat - inch) > area(throat) && area(throat + inch) > area(throat), "CDV interior minimum.");
    verify_mesh(24, 12);
    verify_mesh(50, 30);
}

auto flux(const Flow &q)
{
    const double m{q.density * q.velocity};
    return std::array{m, m * q.velocity + q.pressure,
                      m * (heat_capacity_ratio * gas_constant / (heat_capacity_ratio - 1) * q.temperature +
                           q.velocity * q.velocity / 2)};
}

void reference_states()
{
    for (const auto regime : {Regime::Subsonic, Regime::Supersonic, Regime::InternalShock})
    {
        const Reference reference{regime};
        const auto exit{reference.at(length)}, sonic{reference.at(throat)};
        require(reference.at(0).mach < 1, "CDV subsonic inlet branch.");
        if (regime != Regime::Supersonic)
            require_near(exit.pressure / p0, pressure_ratio(regime), 2.e-14, "CDV imposed subsonic exit ratio.");
        if (regime != Regime::Subsonic)
            require_near(sonic.mach, 1, 1.e-14, "CDV choked throat Mach.");
        if (regime == Regime::Supersonic)
        {
            require_near(exit.mach, 1.8541235, 2.e-6, "Independent CDV supersonic area–Mach value.");
            require_near(exit.pressure / p0, .16017598, 3.e-6, "CDV extrapolated supersonic pressure.");
        }
        for (Index i = 0; i <= 25; ++i)
        {
            const double x{axial_node(i, 25)};
            const auto q{reference.at(x)};
            require_near(area(x) * q.density * q.velocity / reference.mass_flow(), 1, 3.e-14,
                         "CDV constant reference mass flow.");
            require_near(q.temperature * (1 + .2 * q.mach * q.mach) / t0, 1, 3.e-14, "CDV constant total temperature.");
        }
    }
    const Reference reference{Regime::InternalShock};
    const auto &jump{reference.shock()};
    if (!jump)
        throw std::runtime_error("Internal-shock regime did not supply the CDV reference jump.");
    const auto &shock{*jump};
    require_near(shock.x / inch, 7.5623, .004, "NASA shock coordinate in inches.");
    require(shock.upstream.mach > 1 && shock.downstream.mach < 1 &&
                shock.downstream.total_pressure < shock.upstream.total_pressure,
            "Compression shock with total-pressure loss.");
    const auto left{flux(shock.upstream)}, right{flux(shock.downstream)};
    for (Index k = 0; k < left.size(); ++k)
        require_near(right.at(k) / left.at(k), 1, 2.e-14, "CDV Rankine–Hugoniot flux.");
}

auto state_values(const ConservativeState &u)
{
    return std::array{u.density, u.momentum_x, u.momentum_r, u.total_energy_density};
}

void initialization_and_boundaries()
{
    const CaloricallyPerfectGas gas{heat_capacity_ratio, gas_constant};
    constexpr Index nx{24}, nr{12};
    for (const auto regime : {Regime::Subsonic, Regime::Supersonic, Regime::InternalShock})
    {
        const Reference reference{regime};
        const auto initial{initial_field(nx, nr, reference, false)};
        const auto bc{boundaries(regime)};
        const auto in{compute_euler_characteristic_boundary_flux(initial.state(0), {-1, 0},
                                                                 bc.condition(boundary_id(BoundaryTag::Inlet)), gas)};
        const auto core{initial.state(nx - 1)};
        const auto out{compute_euler_characteristic_boundary_flux(core, {1, 0},
                                                                  bc.condition(boundary_id(BoundaryTag::Outlet)), gas)};
        require(in.normal_mach < 0 && in.normal_mach > -1, "CDV initial inlet normal Mach.");
        require((out.normal_mach >= 1) == (regime == Regime::Supersonic), "CDV initial outlet normal branch.");
        if (regime == Regime::Supersonic)
        {
            const auto strict{boundaries(regime, true)};
            const auto extrapolated{compute_euler_characteristic_boundary_flux(
                core, {1, 0}, strict.condition(boundary_id(BoundaryTag::Outlet)), gas)};
            require(state_values(out.boundary_state) == state_values(core) &&
                        state_values(extrapolated.boundary_state) == state_values(core),
                    "Both CDV outlet policies extrapolate supersonic outflow.");
            const auto uniform{initial_field(nx, nr, reference, true).state(0)};
            for (const auto flag : {false, true})
            {
                const auto policy{boundaries(regime, flag)};
                require_throws<EulerBoundaryCompatibilityError>(
                    [&] {
                        (void)compute_euler_characteristic_boundary_flux(
                            uniform, {1, 0}, policy.condition(boundary_id(BoundaryTag::Outlet)), gas);
                    },
                    "CDV regime 16 uniform start must report incompatibility with the original outlet.");
            }
        }
        else
            require_near(gas.evaluate(out.boundary_state).primitive.pressure / p0, pressure_ratio(regime), 2.e-14,
                         "CDV outlet preserves the imposed static pressure.");
        for (Index j = 0; j < nr; ++j)
            for (Index i = 0; i < nx; ++i)
                require(state_values(initial.state(j * nx + i)) == state_values(initial.state(i)),
                        "CDV conservative initialization radial symmetry.");
    }

    const Reference reference{Regime::InternalShock};
    const auto &jump{reference.shock()};
    if (!jump)
        throw std::runtime_error("Internal-shock regime did not supply the CDV reference jump.");
    const auto &shock{*jump};
    const Index col{static_cast<Index>(shock.x / length * static_cast<double>(nx))};
    const double x0{axial_node(col, nx)}, x1{axial_node(col + 1, nx)};
    long double volume{}, mass{}, energy{};
    for (const auto &[a, b] : {std::array{x0, shock.x}, std::array{shock.x, x1}})
    {
        constexpr Index intervals{512};
        const long double dx{(static_cast<long double>(b) - a) / intervals};
        for (Index i = 0; i < intervals; ++i)
        {
            const double x{static_cast<double>(a + (i + .5L) * dx)};
            const double r{std::lerp(radius(x0), radius(x1), (x - x0) / (x1 - x0))};
            const long double weight{dx * r * r};
            const auto q{reference.at(x)};
            volume += weight;
            mass += weight * q.density;
            energy += weight * (q.pressure / (heat_capacity_ratio - 1) + .5L * q.density * q.velocity * q.velocity);
        }
    }
    const auto projected{initial_field(nx, nr, reference, false).state(col)};
    require_near(projected.density / static_cast<double>(mass / volume), 1, 1.e-8,
                 "CDV conservative cut-cell density.");
    require_near(projected.total_energy_density / static_cast<double>(energy / volume), 1, 1.e-8,
                 "CDV conservative cut-cell energy.");
}

void uniform_pressure_balance()
{
    const auto built{build_mesh(make_mesh(24, 12))};
    const auto &mesh{built.mesh};
    const CaloricallyPerfectGas gas{heat_capacity_ratio, gas_constant};
    using Type = EulerBoundaryConditionType;
    const EulerBoundaryConditions bc{boundary_id(BoundaryTag::Count),
                                     {Type::Axis, Type::SlipWall, Type::Transmissive, Type::Transmissive}};
    const ConservativeField state{mesh.cell_count(), gas.to_conservative({.5, 0, 0, p0})};
    for (const auto mode : {EulerSpatialMode::Constant, EulerSpatialMode::PolynomialParity})
    {
        AxisymmetricEulerSpatialOperator op{mesh, gas, bc, mode};
        op.assemble(state);
        for (Index cell = 0; cell < mesh.cell_count(); ++cell)
        {
            const auto r{op.residual().state(cell)};
            const double scale{p0 * op.geometry().cell_radial_source_coefficients()[cell]};
            require(r.density == 0 && r.total_energy_density == 0 && std::abs(r.momentum_x) < 2.e-13 * scale &&
                        std::abs(r.momentum_r) < 2.e-13 * scale,
                    "Actual Euler flux–source balance on NASA CDV geometry.");
        }
    }
}
} // namespace

int main()
{
    int failures{};
    failures += cfd::test::run_test("NASA CDV geometry", geometry);
    failures += cfd::test::run_test("NASA CDV independent quasi-1D reference", reference_states);
    failures += cfd::test::run_test("NASA CDV initialization and boundary contracts", initialization_and_boundaries);
    failures += cfd::test::run_test("NASA CDV uniform-pressure geometric balance", uniform_pressure_balance);
    return cfd::test::finish_tests(failures, "Euler CDV");
}
