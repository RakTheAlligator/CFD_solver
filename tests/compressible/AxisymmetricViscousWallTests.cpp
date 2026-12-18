#include "../support/TestUtils.hpp"
#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"
#include "compressible/support/ViscousWallCases.hpp"

#include <algorithm>
#include <limits>
#include <numbers>

namespace
{
using namespace cfd;
using namespace cfd::verification;
using namespace cfd::verification::wall;
using cfd::test::require;
using cfd::test::require_near;
using cfd::test::require_throws;

void closed_rest()
{
    const auto mesh{physical::make_mesh(5, {EulerTubeCells::Quad})};
    const AxisymmetricGeometry geometry(mesh);
    const auto mixed{patches(Profile::Rest, true)};
    const std::array<ViscousWallPatch, 4> adiabatic{ViscousAxis{}, NoSlipWall{}, NoSlipWall{}, NoSlipWall{}};
    for (const auto &conditions : {mixed, adiabatic})
    {
        AxisymmetricViscousOperator op(geometry, {viscosity, conductivity}, {conditions});
        const Data data(geometry, op, Profile::Rest, true, false);
        detail::AxisymmetricEulerSpatialOperator euler(mesh, {1.5, 1}, convective(true),
                                                       detail::EulerSpatialMode::PolynomialParity);
        detail::EulerSpatialAssemblyTrace trace(mesh.face_count(), mesh.cell_count());
        ConservativeField total(mesh.cell_count());
        (void)assemble_frozen_compressible(euler, data.conservative, &op, &total, {}, &trace);
        for (Index c = 0; c < mesh.cell_count(); ++c)
        {
            const auto rate{total.state(c)};
            require(rate.density == 0 && rate.total_energy_density == 0, "Closed uniform fluid energy and mass.");
            require_near(rate.momentum_x, 0, 3e-14, "Uniform axial momentum.");
            require_near(rate.momentum_r, 0, 3e-14, "Uniform pressure-source balance.");
        }
        for (Index f = 0; f < mesh.face_count(); ++f)
        {
            if (!mesh.face_adjacencies()[f].is_boundary() || mesh.face_boundary_ids()[f] == 0)
                continue;
            const auto flux{trace.face_fluxes()[f]};
            require(flux.mass == 0 && flux.energy == 0, "Convective wall impermeability.");
            const auto load{op.wall_load(f, trace)};
            require(load.pressure_on_fluid.x == -flux.momentum_x && load.pressure_on_fluid.y == -flux.momentum_r,
                    "Pressure force opposes the outward momentum flux.");
            require(load.heat_out == 0 && load.viscous_on_fluid.x == 0 && load.viscous_on_fluid.y == 0,
                    "No stress or heat at uniform rest.");
        }
    }
}

void heat_and_work()
{
    for (const bool tube : {false, true})
    {
        const auto n{12U};
        const auto mesh{physical::make_mesh(n, {EulerTubeCells::Quad, tube ? 0 : inner_annulus})};
        const AxisymmetricGeometry geometry(mesh);
        const auto profile{tube ? Profile::TubeHeat : Profile::LogHeat};
        const auto conditions{patches(profile, tube)};
        AxisymmetricViscousOperator op(geometry, {0, conductivity}, {conditions});
        const Data data(geometry, op, profile, tube, false);
        op.assemble_primitives(data.means, {});
        double inner{}, outer{}, volume_rate{};
        for (Index f = 0; f < mesh.face_count(); ++f)
        {
            if (!mesh.face_adjacencies()[f].is_boundary())
                continue;
            const auto flux{op.face_fluxes()[f]};
            const auto patch{mesh.face_boundary_ids()[f]};
            require(flux.work == 0 && flux.traction.x == 0 && flux.traction.y == 0, "Pure conduction has zero stress.");
            if (patch == 0)
                inner += flux.heat_out;
            else if (patch == 1)
                outer += flux.heat_out;
            else
                require(flux.heat_out == 0, "Adiabatic walls have exactly zero normal heat.");
        }
        for (Index c = 0; c < mesh.cell_count(); ++c)
            volume_rate += op.residual().state(c).total_energy_density;
        require_near(volume_rate, -outer - inner, 2e-13, "Conductive balance and sign.");
        const double ref{tube ? 2 * std::numbers::pi * conductivity * .8
                              : 2 * std::numbers::pi * conductivity * .4 / std::log(outer_annulus / inner_annulus)};
        require_near(outer, -ref, tube ? 2e-13 : 0.002, "Outer wall heat into the fluid.");
        require_near(inner, tube ? 0 : ref, tube ? 0 : 0.02, "Inner wall heat from the fluid.");
        AxisymmetricViscousOperator stress(geometry, {viscosity, 0}, {conditions});
        const Data moving(geometry, stress, Profile::Manufactured, tube, false);
        stress.assemble_primitives(moving.means, {});
        double axial_traction{};
        for (Index f = 0; f < mesh.face_count(); ++f)
            if (mesh.face_adjacencies()[f].is_boundary())
            {
                const auto v{stress.face_fluxes()[f]};
                axial_traction += std::abs(v.traction.x);
                require(v.work == 0 && v.heat_out == 0, "Stationary wall power and zero-conductivity flux.");
            }
        require(axial_traction > 0.01, "NoSlip retains nonzero shear.");
        require_near(stress.boundary_flux().work, 0, 0, "Integrated fixed-wall power.");
    }
}

void exact_moments_and_axis()
{
    const auto mesh{physical::make_mesh(6, {EulerTubeCells::Quad})};
    const AxisymmetricGeometry geometry(mesh);
    const auto conditions{patches(Profile::Manufactured, true)};
    AxisymmetricViscousOperator op(geometry, {viscosity, conductivity}, {conditions});
    const AxisymmetricViscousWalls walls(geometry, op.quadrature(), {conditions});
    const Data data(geometry, op, Profile::Manufactured, true, false);
    const AxisymmetricPhysicalGradients gradients(geometry, PhysicalGradientBasis::AxisParity);
    std::vector<PhysicalGradientPolynomial> polynomials(mesh.cell_count());
    gradients.fit_into(data.means, polynomials);
    for (Index f = 0; f < mesh.face_count(); ++f)
    {
        const auto adj{mesh.face_adjacencies()[f]};
        if (!adj.is_boundary())
            continue;
        if (mesh.face_boundary_ids()[f] == 0)
        {
            require(!walls.is_wall(f) && op.quadrature().face_points(f).empty(), "Axis has no solid-wall samples.");
            const auto p{gradients.sample_cell(adj.owner, mesh.face_centers()[f], polynomials[adj.owner])};
            const auto s{stokes_stress(p.velocity_gradient, {viscosity, conductivity})};
            require(p.value.radial_velocity == 0 && p.velocity_gradient.axial.y == 0 && p.temperature_gradient.y == 0 &&
                        s.radial_normal == s.hoop_normal,
                    "Regular viscous axis and equal diagonal stresses.");
            continue;
        }
        const auto points{op.quadrature().face_points(f)};
        for (Index j = 0; j < points.size(); ++j)
        {
            const auto point{points[j].point};
            const auto owner{gradients.sample_cell(adj.owner, point, polynomials[adj.owner])};
            const auto p{walls.sample(f, j, data.means, owner)};
            const auto exact{field(point, Profile::Manufactured, true, false).sample};
            require(p.value.axial_velocity == 0 && p.value.radial_velocity == 0 &&
                        p.velocity_gradient.radial_velocity_over_radius == 0,
                    "Wall point is stationary.");
            require_near(p.velocity_gradient.axial.x, exact.velocity_gradient.axial.x, 3e-13, "Wall axial derivative.");
            require_near(p.velocity_gradient.axial.y, exact.velocity_gradient.axial.y, 3e-13,
                         "Wall radial derivative.");
            require_near(p.velocity_gradient.radial.x, exact.velocity_gradient.radial.x, 3e-13, "Odd wall derivative.");
            require_near(p.velocity_gradient.radial.y, exact.velocity_gradient.radial.y, 3e-13,
                         "Odd cylindrical derivative.");
            if (mesh.face_boundary_ids()[f] == 1)
                require(p.value.temperature == 3 && p.temperature_gradient.x == 0, "Isothermal wall data.");
            else
                require(p.temperature_gradient.x == 0 && p.temperature_gradient.y == owner.temperature_gradient.y,
                        "Adiabatic normal derivative preserves tangential derivative.");
        }
    }
}

void integrated_tube_load()
{
    const auto mesh{physical::make_mesh(8, {EulerTubeCells::Quad})};
    const AxisymmetricGeometry geometry(mesh);
    const auto conditions{patches(Profile::Manufactured, true)};
    AxisymmetricViscousOperator op(geometry, {viscosity, conductivity}, {conditions});
    const Data data(geometry, op, Profile::Manufactured, true, false);
    op.assemble_primitives(data.means, {});
    Vector2 traction{};
    double heat{};
    for (Index f = 0; f < mesh.face_count(); ++f)
        if (mesh.face_adjacencies()[f].is_boundary() && mesh.face_boundary_ids()[f] == 1)
        {
            const auto v{op.face_fluxes()[f]};
            traction.x += v.traction.x;
            traction.y += v.traction.y;
            heat += v.heat_out;
        }
    // At r=1 the shear is -0.8*mu*x*(1-x) and tau_rr is
    // (-0.5*4/3)*mu*x*(1-x). Integrate using the cylindrical area 2*pi*dx.
    const double area_factor{2 * std::numbers::pi / 6};
    require_near(traction.x, -0.8 * viscosity * area_factor, 1e-13, "Analytic cylindrical shear force.");
    require_near(traction.y, -(0.5 * 4 / 3) * viscosity * area_factor, 1e-13, "Analytic cylindrical radial traction.");
    require(heat > 0, "A cooler isothermal wall receives heat.");
    const auto heat_wall{patches(Profile::TubeHeat, true)};
    const AxisymmetricViscousWalls walls(geometry, op.quadrature(), {heat_wall});
    const Data thermal(geometry, op, Profile::TubeHeat, true, false);
    const auto &quad{op.quadrature()};
    for (Index f = 0; f < mesh.face_count(); ++f)
        if (mesh.face_adjacencies()[f].is_boundary() && mesh.face_boundary_ids()[f] >= 2)
        {
            const auto point{quad.face_points(f).front().point};
            auto owner{field(point, Profile::TubeHeat, true, false).sample};
            owner.temperature_gradient.x = 0.1;
            const auto at_wall{walls.sample(f, 0, thermal.means, owner)};
            require(at_wall.temperature_gradient.x == 0 && at_wall.temperature_gradient.y == 0.8 * point.y,
                    "Adiabatic boundary preserves a nonzero tangential derivative.");
        }
}

void invalid_and_reordering()
{
    const auto mesh{physical::make_mesh(5, {EulerTubeCells::Quad})};
    const AxisymmetricGeometry geometry(mesh);
    auto conditions{patches(Profile::Rest, true)};
    conditions[1] = NoSlipWall{IsothermalWall{std::numeric_limits<double>::quiet_NaN()}};
    require_throws<std::invalid_argument>([&] { AxisymmetricViscousOperator op(geometry, {0, 0}, {conditions}); },
                                          "Reject invalid wall temperature with zero transport.");
    conditions = patches(Profile::Rest, true);
    conditions[2] = NoSlipWall{IsothermalWall{4}};
    require_throws<std::invalid_argument>([&] { AxisymmetricViscousOperator op(geometry, {1, 1}, {conditions}); },
                                          "Reject conflicting Dirichlet corner temperatures.");
    conditions = patches(Profile::Rest, true);
    conditions[0] = NoSlipWall{};
    require_throws<std::invalid_argument>([&] { AxisymmetricViscousOperator op(geometry, {1, 1}, {conditions}); },
                                          "Reject NoSlip on the axis.");
    conditions = patches(Profile::Manufactured, true);
    AxisymmetricViscousOperator op(geometry, {viscosity, conductivity}, {conditions});
    require_throws<std::invalid_argument>([&] { op.require_compatible_walls(euler_tube_conditions()); },
                                          "Reject convective open boundaries in the closed path.");
    const auto tri{physical::make_mesh(5, {EulerTubeCells::Triangle})};
    const AxisymmetricGeometry triangular(tri);
    require_throws<std::invalid_argument>([&] { AxisymmetricViscousOperator bad(triangular, {1, 1}, {conditions}); },
                                          "Reject TRI for the tensor wall operator.");

    auto raw{make_euler_tube(5, 5)};
    std::reverse(raw.boundary_edges.begin(), raw.boundary_edges.end());
    for (auto &edge : raw.boundary_edges)
        edge.boundary_id = 3 - edge.boundary_id;
    for (Index i = 0, j = raw.cell_types.size() - 1; i < j; ++i, --j)
        std::swap_ranges(raw.cell_nodes.begin() + static_cast<std::ptrdiff_t>(4 * i),
                         raw.cell_nodes.begin() + static_cast<std::ptrdiff_t>(4 * (i + 1)),
                         raw.cell_nodes.begin() + static_cast<std::ptrdiff_t>(4 * j));
    const auto reordered{build_mesh(std::move(raw)).mesh};
    const AxisymmetricGeometry rg(reordered);
    auto reverse{conditions};
    std::reverse(reverse.begin(), reverse.end());
    AxisymmetricViscousOperator shifted(rg, {viscosity, conductivity}, {reverse});
    const Data a(geometry, op, Profile::Manufactured, true, false), b(rg, shifted, Profile::Manufactured, true, false);
    op.assemble_primitives(a.means, {});
    shifted.assemble_primitives(b.means, {});
    const auto f{op.boundary_flux()}, g{shifted.boundary_flux()};
    require_near(f.traction.x, g.traction.x, 2e-13, "Integrated loads are invariant to numbering.");
    require_near(f.traction.y, g.traction.y, 2e-13, "Radial load is invariant to numbering.");
    require_near(f.heat_out, g.heat_out, 2e-13, "Heat balance is invariant to numbering.");
}
} // namespace

int main()
{
    int failures{};
    failures += cfd::test::run_test("closed thermal rest and convective loads", closed_rest);
    failures += cfd::test::run_test("wall heat, shear and mechanical power", heat_and_work);
    failures += cfd::test::run_test("independent wall moments and regular axis", exact_moments_and_axis);
    failures += cfd::test::run_test("analytic integrated tube forces and heat", integrated_tube_load);
    failures += cfd::test::run_test("invalid wall data and reordered mesh", invalid_and_reordering);
    return cfd::test::finish_tests(failures, "viscous wall conditions");
}
