#include "../support/TestUtils.hpp"
#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"
#include "compressible/support/ViscousAssemblyCases.hpp"

#include <limits>
#include <numbers>

namespace
{
using namespace cfd;
using namespace cfd::verification;
using namespace cfd::verification::viscous;
using cfd::test::require;
using cfd::test::require_near;
using cfd::test::require_throws;

void flux_projection()
{
    const AxisymmetricViscousStress s{2, -3, 5, 4};
    const Vector2 u{3, -2}, q{1, 5};
    for (const auto n : {Vector2{1, 0}, Vector2{0, 1}, Vector2{0.6, -0.8}})
    {
        const auto f{project_viscous_flux(s, u, q, n)}, reverse{project_viscous_flux(s, u, q, {-n.x, -n.y})};
        require(f.traction.x == -reverse.traction.x && f.traction.y == -reverse.traction.y && f.work == -reverse.work &&
                    f.heat_out == -reverse.heat_out,
                "Flux reversal.");
        require_near(f.work - f.heat_out, -3 * n.x + 13 * n.y, 1e-14, "Projection of Cartesian energy columns.");
    }
    require_throws<std::invalid_argument>([&] { (void)project_viscous_flux(s, u, q, {}); }, "Reject a zero normal.");
    require_throws<std::invalid_argument>(
        [&] { (void)project_viscous_flux(s, u, q, {std::numeric_limits<double>::quiet_NaN(), 1}); },
        "Reject a NaN normal.");
}

void check_case(const AxisymmetricGeometry &geometry, const physical::Grid grid, const Case kind)
{
    constexpr double mu{0.25}, k{0.5};
    const auto &mesh{geometry.mesh()};
    const auto rows{physical::boundary_rows(geometry, PhysicalBoundaryRow::Value)};
    const auto basis{grid.inner_radius == 0 ? PhysicalGradientBasis::AxisParity : PhysicalGradientBasis::Affine};
    AxisymmetricViscousOperator op(geometry, {mu, k}, basis, rows);
    const PrescribedData data(geometry, op, kind);
    op.assemble_exact(data.faces, data.sources);
    for (int pass = 0; pass < 2; ++pass)
    {
        for (Index cell = 0; cell < mesh.cell_count(); ++cell)
        {
            const auto a{op.residual().state(cell)};
            const auto p{mesh.cell_centers()[cell]};
            const double volume{geometry.cell_volumes()[cell]};
            require(a.density == 0, "Viscosity does not transport mass.");
            if (kind == Case::AnnularHeat)
            {
                require_near(a.total_energy_density / volume, 0, 1e-12, "Logarithmic steady conduction.");
                continue;
            }
            const auto expected{viscous_rate(field(p, kind), mu, k)};
            require_near(a.momentum_x / volume, expected.momentum_x, 3e-11, "Integrated axial viscous rate.");
            require_near(a.momentum_r / volume, expected.momentum_r, 3e-11,
                         "Integrated radial flux/hoop cancellation.");
            // For shear the energy contains r^2, which requires its weighted cell mean.
            const auto energy{integrate_axisymmetric_cell<1>(mesh, cell, [kind](long double x, long double r) {
                                  return std::array<long double, 1>{
                                      viscous_rate(field({static_cast<double>(x), static_cast<double>(r)}, kind), mu, k)
                                          .total_energy_density};
                              }).volume_average()};
            require_near(a.total_energy_density / volume, static_cast<double>(energy[0]), 3e-11,
                         "Energy work and conduction.");
            if (kind == Case::Expansion)
                require_near(op.hoop_sources()[cell],
                             -2 * mu * 0.7 / 3 * geometry.cell_radial_source_coefficients()[cell], 1e-13,
                             "Hoop source uses meridional measure.");
        }
        if (kind == Case::AnnularHeat)
        {
            const double rate{2 * std::numbers::pi * k * 0.4 / std::log(1.3 / 0.3)};
            for (Index face = 0; face < mesh.face_count(); ++face)
                if (mesh.face_adjacencies()[face].is_boundary())
                {
                    const auto n{physical::normal(mesh, face)};
                    require_near(op.face_fluxes()[face].heat_out, -rate * mesh.face_lengths()[face] * n.y, 1e-13,
                                 "Logarithmic cylinder heat rate.");
                }
            break;
        }
        if (pass == 0)
            op.assemble_primitives(data.means, data.boundary());
    }
}

void integral_identities()
{
    for (const auto n : {4U, 8U, 16U})
        for (const double inner : {0.0, 0.3})
        {
            const physical::Grid grid{EulerTubeCells::Quad, inner};
            const auto mesh{physical::make_mesh(n, grid)};
            const AxisymmetricGeometry geometry{mesh};
            check_case(geometry, grid, Case::Rest);
            check_case(geometry, grid, Case::Translation);
            check_case(geometry, grid, Case::Expansion);
            if (inner == 0)
            {
                check_case(geometry, grid, Case::Shear);
                check_case(geometry, grid, Case::TubeHeat);
            }
            else
                check_case(geometry, grid, Case::AnnularHeat);
        }
}

void conductive_alternating_mode()
{
    constexpr Index n{8};
    constexpr double conductivity{0.5};
    const auto mesh{physical::make_mesh(n, {EulerTubeCells::Quad, 0.3})};
    const AxisymmetricGeometry geometry(mesh);
    AxisymmetricViscousOperator op(geometry, {0, conductivity}, PhysicalGradientBasis::Affine);
    std::vector<PhysicalPrimitives> means(mesh.cell_count(), {0, 0, 3});
    const std::vector<PhysicalPrimitives> boundary(op.boundary_sample_count(), {0, 0, 3});
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto column{static_cast<Index>(n * mesh.cell_centers()[cell].x)};
        means[cell].temperature += column % 2 == 0 ? 1 : -1;
    }
    op.assemble_primitives(means, {{}, boundary});
    Index faces{};
    long double power{}, expected{};
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto adj{mesh.face_adjacencies()[face]};
        if (adj.is_boundary())
            continue;
        const double x0{mesh.cell_centers()[adj.owner].x}, x1{mesh.cell_centers()[adj.neighbor].x};
        const double jump{means[adj.neighbor].temperature - means[adj.owner].temperature};
        if (std::min(x0, x1) < 0.25 || std::max(x0, x1) > 0.75 || jump == 0)
            continue;
        const auto area{geometry.face_area_vectors()[face]};
        power += jump * op.face_fluxes()[face].heat_out;
        expected -= conductivity * std::hypot(area.x, area.y) * jump * jump / std::abs(x1 - x0);
        ++faces;
    }
    require(faces > 0 && power < 0, "Correction damps the pure internal axial alternating mode.");
    require_near(static_cast<double>(power / expected), 1, 1e-12,
                 "Internal face conduction matches the two-point jump.");
}

void coupled_and_invalid_inputs()
{
    const auto mesh{physical::make_mesh(5, {EulerTubeCells::Quad})};
    const AxisymmetricGeometry geo(mesh);
    const auto rows{physical::boundary_rows(geo, PhysicalBoundaryRow::Value)};
    AxisymmetricViscousOperator full(geo, {0.25, 0.5}, PhysicalGradientBasis::AxisParity, rows);
    AxisymmetricViscousOperator heat(geo, {0, 0.5}, PhysicalGradientBasis::AxisParity, rows), off(geo, {0, 0});
    const PrescribedData data(geo, full, Case::Manufactured);
    detail::AxisymmetricEulerSpatialOperator euler(mesh, {1.5, 1}, euler_tube_conditions(),
                                                   detail::EulerSpatialMode::PolynomialParity);
    euler.assemble(data.conservative);
    const ConservativeField before(euler.residual());
    require(!off.active() && off.workspace_bytes() == 0 && off.face_sample_count() == 0, "Disabled path is empty.");
    require(&assemble_frozen_compressible(euler, data.conservative, &off) == &euler.residual(),
            "Disabled assembly must use Euler storage.");
    ConservativeField total(mesh.cell_count());
    (void)assemble_frozen_compressible(euler, data.conservative, &full, &total, data.boundary());
    heat.assemble_exact(data.faces, {});
    AxisymmetricViscousOperator stress(geo, {0.25, 0});
    stress.assemble_exact(data.faces, data.sources);
    require(stress.boundary_flux().heat_out == 0 && std::abs(stress.boundary_flux().work) > 0.01,
            "Zero conductivity retains mechanical work only.");
    require(heat.source_sample_count() == 0, "Pure conduction bypasses hoop sources.");
    long double axial{}, radial{}, energy{}, hoop{};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto c{before.state(cell)}, current{euler.residual().state(cell)}, v{full.residual().state(cell)},
            t{total.state(cell)};
        require(c.density == current.density && c.momentum_x == current.momentum_x &&
                    c.momentum_r == current.momentum_r && c.total_energy_density == current.total_energy_density,
                "Euler rate changed.");
        require(t.density == c.density, "Viscous assembly changed mass.");
        require_near(t.total_energy_density, c.total_energy_density + v.total_energy_density, 1e-14, "Coupled energy.");
        require(heat.hoop_sources()[cell] == 0 && heat.residual().state(cell).momentum_r == 0,
                "Pure conduction has no stress.");
        axial += v.momentum_x;
        radial += v.momentum_r;
        energy += v.total_energy_density;
        hoop += full.hoop_sources()[cell];
    }
    const auto boundary{full.boundary_flux()};
    require_near(static_cast<double>(axial), boundary.traction.x, 1e-13, "Axial traction balance.");
    require_near(static_cast<double>(radial - hoop), boundary.traction.y, 1e-13, "Radial traction and hoop balance.");
    require_near(static_cast<double>(energy), boundary.work - boundary.heat_out, 1e-13,
                 "Work and Fourier heat balance.");
    auto invalid{data.faces};
    invalid.front().value.temperature = 0;
    require_throws<std::invalid_argument>([&] { full.assemble_exact(invalid, data.sources); },
                                          "Reject nonphysical trace.");
    require_throws<std::logic_error>([&] { (void)full.residual(); }, "Failed assembly invalidates the rates.");
    require_throws<std::invalid_argument>([&] { full.assemble_exact({}, data.sources); }, "Reject wrong cardinality.");
    invalid = data.faces;
    invalid.front().temperature_gradient.x = std::numeric_limits<double>::quiet_NaN();
    require_throws<std::invalid_argument>([&] { full.assemble_exact(invalid, data.sources); },
                                          "Reject nonfinite gradient.");
}
} // namespace

int main()
{
    int failures{};
    failures += cfd::test::run_test("local viscous projection", flux_projection);
    failures += cfd::test::run_test("independent flux, stress and heat integral identities", integral_identities);
    failures += cfd::test::run_test("conductive alternating mode", conductive_alternating_mode);
    failures += cfd::test::run_test("frozen coupling, balance and invalid samples", coupled_and_invalid_inputs);
    return cfd::test::finish_tests(failures, "axisymmetric viscous assembly");
}
