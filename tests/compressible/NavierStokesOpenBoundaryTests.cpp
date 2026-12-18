#include "../support/TestUtils.hpp"
#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"
#include "compressible/support/NavierStokesOpenCases.hpp"

namespace
{
using namespace cfd;
using namespace cfd::verification;
using namespace cfd::verification::open_ns;
using cfd::test::require;
using cfd::test::require_near;
using cfd::test::require_throws;

void uniform_open()
{
    const auto mesh{physical::make_mesh(5, {EulerTubeCells::Quad})};
    for (const bool supersonic : {false, true})
    {
        const double u{supersonic ? 3.0 : .4};
        const auto initial{uniform(mesh, u)};
        const auto cfg{ViscousWallConfiguration{through_flow, WallNormalGradient::ProjectedOwner}};
        auto option{options()};
        if (supersonic)
        {
            option.spatial_mode = EulerSpatialDiscretization::Constant;
            option.positivity = EulerPositivity::None;
        }
        AxisymmetricNavierStokesSolver solver(mesh, initial, gas, ends(u, false, supersonic), {.02, .04}, cfg, option);
        const auto d{solver.advance_to(.035)};
        const auto r{solver.transport_diagnostics().last_step};
        require(d.accepted_steps > 2 && d.rejected_steps == 0, "Several unrejected steps through open boundaries.");
        for (Index c = 0; c < mesh.cell_count(); ++c)
        {
            const auto s{solver.state().state(c)}, exact{initial.state(c)};
            require_near(s.density, exact.density, 2e-13, "Uniform open density.");
            require_near(s.momentum_x, exact.momentum_x, 2e-13, "Uniform open axial momentum.");
            require_near(s.momentum_r, 0, 2e-13, "Uniform open radial momentum.");
            require_near(s.total_energy_density, exact.total_energy_density, 2e-12, "Uniform open energy.");
        }
        require_near(r.convective_outflow.mass, 0, 1e-12, "Uniform mass balances independently.");
        require_near(r.convective_outflow.energy, 0, 1e-11, "Uniform enthalpy flux balances independently.");
        require_near(r.viscous_boundary.work, 0, 1e-12, "Uniform traces carry no viscous work.");
        require_near(r.viscous_boundary.heat_out, 0, 1e-12, "Uniform traces carry no heat.");
        require_near(d.balance_error.energy, 0, 1e-12, "Temporal energy closure.");
        AxisymmetricNavierStokesSolver off(mesh, initial, gas, ends(u, false, supersonic), {0, 0}, cfg, option);
        AxisymmetricEulerSolver euler(mesh, initial, gas, ends(u, false, supersonic), option);
        require(off.advance_to(.03) == euler.advance_to(.03),
                "Zero transport preserves open Euler diagnostics exactly.");
    }
}

Index face_of(const Mesh &mesh, const BoundaryId patch)
{
    for (Index f = 0; f < mesh.face_count(); ++f)
        if (mesh.face_boundary_ids()[f] == patch)
            return f;
    throw std::logic_error("Fixture face not found.");
}

void face_laws()
{
    const auto mesh{mapped(4, EulerTubeCells::Mixed)};
    const AxisymmetricGeometry geometry(mesh);
    const detail::AxisymmetricEulerQuadrature quadrature(geometry, detail::EulerFaceRule::GaussTwoPoint);
    AxisymmetricViscousWalls prep(geometry, quadrature, {curved_duct, WallNormalGradient::ProjectedOwner});
    const std::vector<PhysicalPrimitives> means(mesh.cell_count(), {.2, .1, 3});
    const auto wall{face_of(mesh, 1)}, inlet{face_of(mesh, 2)}, out{face_of(mesh, 3)};
    const PhysicalGradientSample p{{.2, .1, 3}, {{.4, .2}, {-.1, .5}, .3}, {.6, .7}};
    const auto solid{prep.boundary_sample(wall, 0, .8, means, p)};
    require(solid.insulated && solid.state.value.axial_velocity == 0 && solid.state.value.radial_velocity == 0,
            "Mapped adiabatic NoSlip trace.");
    const auto n{physical::normal(mesh, wall)};
    require_near(physical::dot(n, solid.state.temperature_gradient), 0, 1e-14, "Adiabatic normal derivative.");
    const Vector2 t{-n.y, n.x};
    require_near(physical::dot(t, solid.state.velocity_gradient.axial), 0, 1e-14,
                 "Wall velocity tangential derivative.");
    const AxisymmetricReconstructionGeometry moments(geometry);
    const auto normal_gap = [&](const Index face) {
        const auto center{moments.volume_centers()[mesh.face_adjacencies()[face].owner]};
        const auto [x, r]{quadrature.face_points(face).front().point};
        return physical::dot({x - center.x, r - center.y}, physical::normal(mesh, face));
    };
    require_near(physical::dot(n, solid.state.velocity_gradient.axial),
                 physical::dot(n, p.velocity_gradient.axial) - p.value.axial_velocity / normal_gap(wall), 1e-13,
                 "Projected wall correction uses the physical normal distance.");
    auto thermal{curved_duct};
    thermal[1] = NoSlipWall{IsothermalWall{3.4}};
    const AxisymmetricViscousWalls hot(geometry, quadrature, {thermal, WallNormalGradient::ProjectedOwner});
    const auto isothermal{hot.boundary_sample(wall, 0, .8, means, p)};
    require(!isothermal.insulated && isothermal.state.value.temperature == 3.4, "Prescribed isothermal trace.");
    require_near(physical::dot(t, isothermal.state.temperature_gradient), 0, 1e-13, "Constant wall temperature.");
    require_near(physical::dot(n, isothermal.state.temperature_gradient),
                 physical::dot(n, p.temperature_gradient) + (3.4 - p.value.temperature) / normal_gap(wall), 1e-13,
                 "Isothermal wall conducts heat from its prescribed temperature.");

    const PhysicalOpenTrace in{{.4, 0, 3.5}, -.2}, exit{{.4, 0, 3.5}, .2};
    const auto entering{prep.boundary_sample(inlet, 0, .2, means, p, &in)};
    require(entering.state.value.axial_velocity == .4 && entering.state.value.temperature == 3.5 && !entering.insulated,
            "Incoming trace supplies the actual Euler face velocity and temperature.");
    require_near(entering.state.temperature_gradient.y, p.temperature_gradient.y, 1e-14, "Inlet tangent retained.");
    require_near(physical::dot(physical::normal(mesh, inlet), entering.state.temperature_gradient),
                 -p.temperature_gradient.x + (in.value.temperature - p.value.temperature) / normal_gap(inlet), 1e-13,
                 "Incoming temperature changes the normal heat derivative.");
    const auto leaving{prep.boundary_sample(out, 0, .2, means, p, &exit)};
    require(leaving.insulated && leaving.state.temperature_gradient.x == 0 &&
                leaving.state.temperature_gradient.y == p.temperature_gradient.y,
            "Outlet normal heat closure.");
    require(leaving.state.velocity_gradient.axial.x == 0 && leaving.state.velocity_gradient.axial.y == .2,
            "Outlet keeps tangential velocity gradient.");
    const auto traction{stokes_stress(leaving.state.velocity_gradient, {.2, .5})};
    require(std::abs(traction.axial_radial) > 0, "Outlet retains nonzero shear stress.");
    require_throws<EulerBoundaryCompatibilityError>([&] { (void)prep.boundary_sample(out, 0, .2, means, p, &in); },
                                                    "Reject exit-only backflow.");
    require_throws<EulerBoundaryCompatibilityError>([&] { (void)prep.boundary_sample(inlet, 0, .2, means, p, &exit); },
                                                    "Reject reverse inflow.");
    require_throws<std::invalid_argument>([&] { (void)prep.boundary_sample(inlet, 0, .2, means, p); },
                                          "Require a convective trace on open faces.");
    AxisymmetricViscousWalls far(geometry, quadrature, {ambient, WallNormalGradient::ProjectedOwner});
    require(!far.boundary_sample(out, 0, .2, means, p, &in).insulated &&
                far.boundary_sample(out, 0, .2, means, p, &exit).insulated,
            "Farfield switches locally on trace direction.");

    const auto state{uniform(mesh, .4)};
    AxisymmetricEulerOptions incompatible;
    incompatible.spatial_mode = EulerSpatialDiscretization::LinearSurfaceCenter;
    require_throws<std::invalid_argument>(
        [&] {
            AxisymmetricNavierStokesSolver invalid(mesh, state, gas, ends(.4, true, false), {.01, .02},
                                                   {curved_duct, WallNormalGradient::ProjectedOwner}, incompatible);
        },
        "Refuse mismatched Euler/viscous quadratures when open walls are active.");
}

void mapped_coupled()
{
    for (const auto topology : {EulerTubeCells::Quad, EulerTubeCells::Mixed})
    {
        const auto mesh{mapped(6, topology)};
        const auto initial{uniform(mesh, .35)};
        AxisymmetricNavierStokesSolver solver(mesh, initial, gas, ends(.35, true, false), {.025, .035},
                                              {curved_duct, WallNormalGradient::ProjectedOwner}, options());
        const auto &limit{solver.evaluate_step_limit()};
        require(limit.combined > 0 && limit.combined < limit.diffusive,
                "Mapped step limit includes the molecular rate.");
        const auto d{solver.advance_to(.025)};
        require(d.accepted_steps > 2 && d.minimum_density > 0 && d.minimum_pressure > 0,
                "Admissible short mapped open-domain trajectory.");
        require_near(d.balance_error.mass, 0, 2e-14, "Mapped stage-weighted mass ledger.");
        require_near(d.balance_error.momentum_r, 0, 2e-14, "Mapped radial pressure, traction and hoop ledger.");
        require_near(d.balance_error.energy, 0, 3e-14, "Mapped stage-weighted energy ledger.");
        const auto s{solver.transport_diagnostics().last_step};
        require(std::abs(s.viscous_boundary.traction.x) > 1e-6, "Exercise nonzero traction.");
        require(std::abs(s.convective_outflow.energy) > 1e-6, "Exercise nonzero net enthalpy transport.");
    }
}
} // namespace

int main()
{
    int failures{};
    failures += cfd::test::run_test("subsonic and supersonic open rest controls", uniform_open);
    failures += cfd::test::run_test("physical wall/open traces and refusal", face_laws);
    failures += cfd::test::run_test("short coupled mapped QUAD and hybrid trajectories", mapped_coupled);
    return cfd::test::finish_tests(failures, "Navier-Stokes open boundaries");
}
