#include "../support/TestUtils.hpp"
#include "cfd/compressible/solvers/AxisymmetricEulerSolver.hpp"
#include "cfd/mesh/Mesh.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "compressible/support/EulerLuSgsSteady.hpp"
#include "compressible/support/EulerTube.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <iostream>
#include <limits>
#include <utility>
#include <vector>

namespace
{
using namespace cfd;
using namespace cfd::verification;
using namespace cfd::verification::lusgs;
using cfd::test::require;
using cfd::test::require_near;
constexpr std::array methods{SteadyMethod::ForwardEuler, SteadyMethod::Scalar, SteadyMethod::BlockCoupled};
const CaloricallyPerfectGas gas{1.4, 287};
using Status = EulerLocalSteadyStatus;

void check_uniform_and_perturbed()
{
    const auto built{build_mesh(make_euler_tube(4, 2, EulerTubeCells::AxialHybrid))};
    const auto &mesh{built.mesh};
    const auto boundaries{euler_tube_conditions()};
    const EulerLocalSteadyOptions options{
        .cfl = .5, .maximum_iterations = 25, .check_interval = 5, .minimum_iterations = 5};
    for (const auto method : methods)
    {
        const auto uniform{gas.to_conservative({1.2, .4, 0, 1.34})};
        const ConservativeField constant{mesh.cell_count(), uniform};
        SteadyExperiment uniform_pressure{mesh, constant, gas, boundaries, options, {}, method};
        auto &solver{uniform_pressure.solver()};
        const auto initial{solver.observe()};
        const auto next{solver.iterate()};
        require(initial.maximum_cell_residual[2] < 2e-14 && next.iteration == 1 && next.rejected_attempts == 0,
                "Compatible uniform pressure and axial velocity at the axis and wall");
        require(uniform_pressure.assemblies() == 2, "One initial assembly and one full candidate assembly");
        for (Index i = 0; i < constant.size(); ++i)
        {
            const auto accepted{solver.state().state(i)};
            require_near(accepted.momentum_r, 0, 2e-14, "Uniform flow cannot acquire radial momentum near the axis");
            require_near(accepted.total_energy_density, uniform.total_energy_density, 2e-14,
                         "Uniform energy remains stationary");
        }
        (void)solver.observe();
        require(uniform_pressure.assemblies() == 2, "An observation reuses the candidate assembly");
        if (method == SteadyMethod::Scalar)
        {
            const auto saved{solver.restart_state()};
            require(saved.method == EulerLocalSteadyMethod::ScalarLUSGS && saved.scalar_lusgs &&
                        saved.scalar_lusgs->assemblies == 2,
                    "Integrated scalar LU-SGS exports its own continuation and assembly history");
        }
        else
            cfd::test::require_throws<std::logic_error>([&] { (void)solver.restart_state(); },
                                                        "Verification-only methods cannot produce checkpoints");

        ConservativeField disturbance{constant};
        for (Index cell = 0; cell < mesh.cell_count(); ++cell)
        {
            const auto [x, r]{mesh.cell_centers()[cell]};
            disturbance.set_state(cell, gas.to_conservative({1.2, .4 + .03 * x, .01 * r * (1 - r), 1.34}));
        }
        SteadyExperiment perturbation{mesh, disturbance, gas, boundaries, options, {}, method};
        auto &advanced{perturbation.solver()};
        const auto original{advanced.observe()};
        require(original.maximum_cell_residual[1] > .01 && original.maximum_cell_residual[2] > .01,
                "Axial and axis-regular radial perturbations exercise the raw residual");
        for (Index i = 0; i < 10; ++i)
            (void)advanced.iterate();
        const auto d{advanced.diagnostics()};
        require(d.iteration == 10 && d.rejected_attempts == 0 && perturbation.assemblies() == 11 &&
                    d.minimum_pressure > 0 && d.minimum_density > 0,
                "Admissible perturbed states reach a complete observation with exactly one assembly per iterate");
    }
}

void check_dimensional_scaling()
{
    const auto built{build_mesh(make_euler_tube(2, 1))};
    const AxisymmetricGeometry geometry{built.mesh};
    const auto boundaries{euler_tube_conditions()};
    constexpr double density_scale{1e-6}, velocity_scale{1e5};
    const Vector units{density_scale, density_scale * velocity_scale, density_scale * velocity_scale,
                       density_scale * velocity_scale * velocity_scale};
    const auto base{gas.to_conservative({1.2, .4, 0, 1.34})};
    const auto scaled{gas.to_conservative(
        {1.2 * density_scale, .4 * velocity_scale, 0, 1.34 * density_scale * velocity_scale * velocity_scale})};
    const ConservativeField field{2, base}, scaled_field{2, scaled};
    const std::array dt{.17, .13};
    const std::array scaled_dt{dt[0] / velocity_scale, dt[1] / velocity_scale};
    ConservativeField rhs{2}, scaled_rhs{2};
    for (Index i = 0; i < field.size(); ++i)
    {
        const double cell{static_cast<double>(i)};
        const Vector r{.13 + cell, -.24, .33 - cell, 1.17};
        const Vector r_scaled{velocity_scale * units.cwiseProduct(r)};
        rhs.set_state(i, {r[0], r[1], r[2], r[3]});
        scaled_rhs.set_state(i, {r_scaled[0], r_scaled[1], r_scaled[2], r_scaled[3]});
    }

    for (const auto method : {SteadyMethod::Scalar, SteadyMethod::BlockCoupled})
    {
        SteadyDirection reference{geometry, boundaries, gas, method, false};
        SteadyDirection experiment{geometry, boundaries, gas, method, false};
        std::array<std::array<double, 4>, 2> normal{}, dimensional{};
        reference.compute(field, rhs, dt, normal);
        experiment.compute(scaled_field, scaled_rhs, scaled_dt, dimensional);
        for (Index i = 0; i < field.size(); ++i)
        {
            const Vector delta{Eigen::Map<const Vector>{dimensional[i].data()}.cwiseQuotient(units)};
            const Eigen::Map<const Vector> expected{normal[i].data()};
            require((delta - expected).norm() < 3e-14 * expected.norm(),
                    "A change of density and velocity units must transform the entire LU-SGS direction");
        }
        require_near(reference.statistics().minimum_block_rcond, experiment.statistics().minimum_block_rcond, 3e-14,
                     "Normalized block conditioning is invariant with these changes of units");

        auto invalid{rhs.state(0)};
        invalid.momentum_r = std::numeric_limits<double>::infinity();
        auto nonfinite{rhs};
        nonfinite.set_state(0, invalid);
        cfd::test::require_throws<std::runtime_error>([&] { experiment.compute(field, nonfinite, dt, dimensional); },
                                                      "LU-SGS cannot return a direction from a nonfinite residual");
        require(experiment.statistics().failed_directions == 1, "Nonfinite residual has an explicit failed direction");
    }
}

void check_experimental_cfl_limits()
{
    const auto built{build_mesh(make_euler_tube(2, 1))};
    const auto conditions{euler_tube_conditions()};
    const ConservativeField field{2, gas.to_conservative({1.2, .4, 0, 1.34})};
    EulerLocalSteadyOptions options{.cfl = 64.0};
    for (const auto method : {SteadyMethod::ForwardEuler, SteadyMethod::Scalar})
    {
        const SteadyExperiment accepted{built.mesh, field, gas, conditions, options, {}, method};
        (void)accepted;
    }
    const auto check_rejection = [&](const SteadyMethod method) {
        cfd::test::require_throws<std::invalid_argument>(
            [&] { (void)SteadyExperiment{built.mesh, field, gas, conditions, options, {}, method}; },
            "Experimental CFL beyond its method-specific ceiling is rejected");
    };
    check_rejection(SteadyMethod::BlockCoupled);
    options.cfl = 65.0;
    check_rejection(SteadyMethod::ForwardEuler);
    check_rejection(SteadyMethod::Scalar);
    options.cfl = 1.01;
    cfd::test::require_throws<std::invalid_argument>(
        [&] { (void)AxisymmetricEulerSteadySolver{built.mesh, field, gas, conditions, options}; },
        "Native pseudo-CFL stays capped at one");
}

void check_native_method_combinations()
{
    const auto built{build_mesh(make_euler_tube(2, 1))};
    const auto conditions{euler_tube_conditions()};
    const ConservativeField field{2, gas.to_conservative({1.2, .4, 0, 1.34})};
    EulerLocalSteadyOptions options{.cfl = 2, .method = EulerLocalSteadyMethod::ScalarLUSGS};
    const AxisymmetricEulerSteadySolver scalar{built.mesh, field, gas, conditions, options};
    require(scalar.scalar_lusgs_workspace_bytes() > 0 && !scalar.scalar_lusgs_timings(),
            "Native scalar method prepares its own workspace without forcing timing collection");
    const auto reject = [&] {
        cfd::test::require_throws<std::invalid_argument>(
            [&] { (void)AxisymmetricEulerSteadySolver{built.mesh, field, gas, conditions, options}; },
            "Incompatible implicit method selection must be rejected");
    };
    options.residual_smoothing = {EulerResidualSmoothing::ImplicitJacobi, 0.0, 2};
    reject();
    options.residual_smoothing = {};
    options.flux.method = EulerNumericalFlux::Hllc;
    reject();
}

void compare_hllc_forward_euler(AxisymmetricEulerSteadySolver &native, SteadyExperiment &pilot, Index iterations)
{
    auto &reference{pilot.solver()};
    require(native.observe() == reference.observe(), "Public and pilot HLLC observe the same initial state");
    for (Index step = 0; step < iterations; ++step)
    {
        const auto actual{native.iterate()};
        require(actual == reference.iterate(), "Public and pilot HLLC diagnostics agree, including raw residuals");
        require(std::ranges::equal(native.local_steps(), reference.local_steps()),
                "Public and pilot HLLC accept identical pseudo-steps");
        const auto &a{native.state()};
        const auto &b{reference.state()};
        require(std::ranges::equal(a.density(), b.density()) && std::ranges::equal(a.momentum_x(), b.momentum_x()) &&
                    std::ranges::equal(a.momentum_r(), b.momentum_r()) &&
                    std::ranges::equal(a.total_energy_density(), b.total_energy_density()),
                "Public and pilot HLLC accept identical conservative states");
    }
}

void check_hllc_steady_residual()
{
    const auto built{build_mesh(make_euler_tube(4, 3))};
    const auto &mesh{built.mesh};
    const auto boundaries{euler_tube_conditions()};
    const auto mean{gas.to_conservative({1.2, .4, 0, 1.34})};
    const ConservativeField uniform{mesh.cell_count(), mean};
    ConservativeField field{uniform};
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        const auto [x, r]{mesh.cell_centers()[cell]};
        field.set_state(cell, gas.to_conservative({1.2 + .05 * x, .4 + .03 * x, .02 * r, 1.34 + .1 * r * r}));
    }
    const auto mode{detail::EulerSpatialMode::PolynomialParity};
    const auto positivity{EulerPositivity::ConservativeContraction};
    const EulerFluxOptions flux{EulerNumericalFlux::Hllc};
    const EulerLocalSteadyOptions options{.cfl = .5, .spatial_mode = mode, .positivity = positivity, .flux = flux};

    AxisymmetricEulerSolver transient{
        mesh, field, gas, boundaries, {.spatial_mode = mode, .positivity = positivity, .flux = flux}};
    const auto unsteady{transient.evaluate_steady_residual()};
    detail::AxisymmetricEulerSpatialOperator op{mesh, gas,        boundaries, mode, EulerStencilExtent::Automatic,
                                                {},   positivity, flux};
    detail::EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};
    op.assemble_traced(field, trace);
    const auto expected{op.summarize_residual()};

    std::array<double, 4> balance{};
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        if (!mesh.face_adjacencies()[face].is_boundary())
            continue;
        const auto f{trace.face_fluxes()[face]};
        balance[0] += f.mass;
        balance[1] += f.momentum_x;
        balance[2] += f.momentum_r;
        balance[3] += f.energy;
    }
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        const auto r{op.residual().state(cell)};
        balance[0] += r.density;
        balance[1] += r.momentum_x;
        balance[2] += r.momentum_r - trace.cell_radial_sources()[cell];
        balance[3] += r.total_energy_density;
    }
    for (const double defect : balance)
        require_near(defect, 0, 3e-14, "HLLC shared fluxes must cancel in the full meridional balance");

    for (const auto method : {SteadyMethod::ForwardEuler, SteadyMethod::Scalar})
    {
        SteadyExperiment steady{mesh, field, gas, boundaries, options, {}, method};
        (void)steady.solver().observe();
        const auto &raw{steady.raw_assembly()};
        const auto actual{raw.summarize_residual()};
        require(actual.absolute_residual == unsteady.absolute_residual &&
                    actual.absolute_residual == expected.absolute_residual &&
                    actual.mass_flow_in == unsteady.mass_flow_in && actual.mass_flow_out == unsteady.mass_flow_out,
                "HLLC transient and both steady methods must observe the same raw spatial residual and boundary flux");
        require(std::ranges::equal(raw.wave_sums(), op.wave_sums()),
                "Both steady methods must use the HLLC spectral sums");
        require(raw.positivity() == op.assembly().positivity(), "Both steady methods reuse identical reconstruction");
        for (Index cell = 0; cell < field.size(); ++cell)
        {
            const auto v{raw.residual().state(cell)}, r{op.residual().state(cell)};
            require(v.density == r.density && v.momentum_x == r.momentum_x && v.momentum_r == r.momentum_r &&
                        v.total_energy_density == r.total_energy_density,
                    "Each integrated HLLC residual matches the traced spatial operator");
        }
        const auto accepted{steady.solver().iterate()};
        require(accepted.iteration == 1 && accepted.rejected_attempts == 0 && steady.assemblies() == 2,
                "HLLC accepts and caches the validated candidate");
        cfd::test::require_throws<std::logic_error>([&] { (void)steady.solver().restart_state(); },
                                                    "Experimental HLLC has no exact checkpoint representation");

        SteadyExperiment equilibrium{mesh, uniform, gas, boundaries, options, {}, method};
        const auto initial{equilibrium.solver().observe()};
        const auto next{equilibrium.solver().iterate()};
        require(initial.maximum_cell_residual[2] < 4e-14 && next.iteration == 1 && next.rejected_attempts == 0,
                "Compatible uniform axial HLLC flow is balanced");
        for (Index cell = 0; cell < uniform.size(); ++cell)
            require_near(equilibrium.solver().state().state(cell).momentum_r, 0, 4e-14,
                         "HLLC uniform flow cannot acquire radial momentum");
    }

    for (const auto *initial : std::array<const ConservativeField *, 2>{&uniform, &field})
    {
        auto comparison{options};
        comparison.minimum_iterations = 5;
        AxisymmetricEulerSteadySolver native{mesh, *initial, gas, boundaries, comparison};
        SteadyExperiment pilot{mesh, *initial, gas, boundaries, comparison, {}, SteadyMethod::ForwardEuler};
        compare_hllc_forward_euler(native, pilot, comparison.minimum_iterations);
    }

    SteadyDirection implicit{op.geometry(), boundaries, gas, SteadyMethod::Scalar, false};
    const ConservativeField zero{field.size(), {0, 0, 0, 0}};
    const std::vector<double> steps(field.size(), .01);
    std::vector<std::array<double, 4>> increment(field.size(), {1, 1, 1, 1});
    implicit.compute(field, zero, steps, increment);
    require(std::ranges::all_of(increment, [](const auto &delta) { return delta == std::array<double, 4>{}; }),
            "The frozen Rusanov implicit direction maps an exactly zero physical residual to zero");
}

void check_hllc_steady_transactions()
{
    const auto built{build_mesh(make_euler_tube(4, 2))};
    const auto &mesh{built.mesh};
    const auto boundaries{euler_tube_conditions()};
    const auto rest{gas.to_conservative({1, 0, 0, .4})};
    const ConservativeField initial{mesh.cell_count(), rest};
    auto diverging{initial};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const double direction{mesh.cell_centers()[cell].x < .5 ? -1. : 1.};
        diverging.set_state(cell, gas.to_conservative({1, direction * 2.5, 0, .4}));
    }
    EulerLocalSteadyOptions options{.cfl = .5, .maximum_step_attempts = 1, .flux = {EulerNumericalFlux::Hllc}};
    SteadyExperiment bad{mesh, diverging, gas, boundaries, options, {}, SteadyMethod::ForwardEuler};
    const auto &invalid{bad.solver().iterate()};
    require(invalid.failure == EulerLocalSteadyFailure::HllcModel && invalid.rejected_attempts == 0 &&
                invalid.iteration == 0 && !bad.has_raw_residual(),
            "HLLC rejects an invalid accepted-state model before retrying");
    options.flux.fallback = EulerHllcFallback::Rusanov;
    SteadyExperiment rescued{mesh, diverging, gas, boundaries, options, {}, SteadyMethod::Scalar};
    (void)rescued.solver().observe();
    const auto &filtered{rescued.raw_assembly()};
    require(filtered.hllc_fallback_points().size() == 2 && filtered.hllc_fallback().count[1] == 2,
            "The fallback ledger counts each diaphragm face once");
    for (const auto point : filtered.hllc_fallback_points())
        require(point.reason == EulerHllcFailure::StarPressure && point.point == 0 &&
                    !mesh.face_adjacencies()[point.face].is_boundary(),
                "The fallback ledger preserves shared interior face and quadrature identifiers");

    auto fallback_options{options};
    fallback_options.cfl = 1e-4;
    AxisymmetricEulerSteadySolver native_fallback{mesh, diverging, gas, boundaries, fallback_options};
    SteadyExperiment pilot_fallback{mesh, diverging, gas, boundaries, fallback_options, {}, SteadyMethod::ForwardEuler};
    compare_hllc_forward_euler(native_fallback, pilot_fallback, 5);
    const auto &diagnostics{native_fallback.diagnostics()};
    require(diagnostics.iteration == 5 && diagnostics.hllc && diagnostics.hllc->fallback.count[1] > 0,
            "The public fallback path advanced using the Rusanov fallback");

    options.flux.fallback = EulerHllcFallback::Reject;
    detail::AxisymmetricEulerSpatialOperator rest_op{
        mesh,        gas, boundaries, options.spatial_mode, EulerStencilExtent::Automatic, {}, EulerPositivity::None,
        options.flux};
    rest_op.assemble(initial);
    std::vector<EulerIntegralQuantities> sources(initial.size());
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto jump{diverging.state(cell)};
        const auto scale{rest_op.wave_sums()[cell] / options.cfl};
        sources[cell] = {0, jump.momentum_x * scale, 0,
                         (jump.total_energy_density - rest.total_energy_density) * scale};
    }
    SteadyExperiment rejected{mesh, initial, gas, boundaries, options, sources, SteadyMethod::ForwardEuler};
    const auto &failed{rejected.solver().iterate()};
    require(failed.failure == EulerLocalSteadyFailure::HllcModel && failed.iteration == 0 &&
                failed.rejected_attempts == 1 && rejected.assemblies() == 2,
            "An unusable HLLC model in a candidate rejects the whole update");
    for (Index cell = 0; cell < initial.size(); ++cell)
        require(rejected.solver().state().state(cell).momentum_x == 0 && rejected.solver().local_steps()[cell] == 0,
                "Rejected HLLC transaction preserves state and accepted steps");
    AxisymmetricEulerSteadySolver native_rejected{mesh, initial, gas, boundaries, options, {}, sources};
    require(native_rejected.iterate() == failed &&
                std::ranges::equal(native_rejected.local_steps(), rejected.solver().local_steps()) &&
                std::ranges::equal(native_rejected.state().momentum_x(), initial.momentum_x()),
            "Public strict HLLC rejects the same candidate transaction");

    options.maximum_step_attempts = 8;
    SteadyExperiment retried{mesh, initial, gas, boundaries, options, sources, SteadyMethod::ForwardEuler};
    const auto &accepted{retried.solver().iterate()};
    require(accepted.iteration == 1 && accepted.rejected_attempts > 0 && accepted.step_scale < 1 &&
                accepted.minimum_pressure > 0,
            "The same candidate becomes admissible under global halving");
}

void check_stationary_flux_residual_and_steps(const EulerFluxOptions flux)
{
    const auto built{build_mesh(make_euler_tube(4, 3))};
    const auto &mesh{built.mesh};
    const auto bc{euler_tube_conditions()};
    const ConservativeField uniform{mesh.cell_count(), gas.to_conservative({1.2, .4, 0, 1.34})};
    auto field{uniform};
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        const auto [x, r]{mesh.cell_centers()[cell]};
        field.set_state(cell, gas.to_conservative({1.2 + .05 * x, .4 + .03 * x, .02 * r, 1.34 + .1 * r * r}));
    }
    const bool ausm{flux.method == EulerNumericalFlux::AusmPlusUp};
    const auto space{EulerSpatialDiscretization::PolynomialParity};
    const EulerLocalSteadyOptions options{
        .cfl = .5, .spatial_mode = space, .positivity = EulerPositivity::ConservativeContraction, .flux = flux};

    AxisymmetricEulerSolver transient{
        mesh, field, gas, bc, {.spatial_mode = space, .positivity = options.positivity, .flux = flux}};
    const auto expected{transient.evaluate_steady_residual()};
    const auto spectrum{transient.evaluate_cfl().cell_wave_sums};
    for (const auto method : {SteadyMethod::ForwardEuler, SteadyMethod::Scalar})
    {
        SteadyExperiment steady{mesh, field, gas, bc, options, {}, method};
        auto &solver{steady.solver()};
        const auto initial{solver.observe()};
        require(initial.absolute_residual == expected.absolute_residual &&
                    initial.mass_flow_in == expected.mass_flow_in && initial.mass_flow_out == expected.mass_flow_out,
                "The transient and stationary paths see the same raw physical operator");
        require(std::ranges::equal(steady.raw_assembly().wave_sums(), spectrum),
                "Both updates use the same local spectrum on the accepted field");
        const auto &raw{steady.raw_residual()};
        std::vector<double> steps;
        steps.reserve(mesh.cell_count());
        for (Index cell = 0; cell < mesh.cell_count(); ++cell)
            steps.push_back(static_cast<double>(.5L * solver.geometry().cell_volumes()[cell] / spectrum[cell]));
        std::vector<std::array<double, 4>> increment(mesh.cell_count());
        if (method == SteadyMethod::Scalar)
        {
            detail::EulerScalarLuSgs implicit{solver.geometry(), bc, gas, false};
            implicit.compute(field, raw, steps, increment);
        }
        else
        {
            for (Index cell = 0; cell < field.size(); ++cell)
            {
                const auto rate{raw.state(cell)};
                const double scale{steps[cell] / solver.geometry().cell_volumes()[cell]};
                increment[cell] = {scale * rate.density, scale * rate.momentum_x, scale * rate.momentum_r,
                                   scale * rate.total_energy_density};
            }
        }
        const auto advanced{solver.iterate()};
        require(advanced.step_scale == 1 && advanced.rejected_attempts == 0 && advanced.iteration == 1 &&
                    steady.assemblies() == 2,
                "The full candidate assembly is accepted and reused");
        for (Index cell = 0; cell < mesh.cell_count(); ++cell)
        {
            require(solver.local_steps()[cell] == steps[cell], "The pseudo-step uses the physical flux spectrum");
            const auto before{field.state(cell)}, after{solver.state().state(cell)};
            const std::array changes{after.density - before.density, after.momentum_x - before.momentum_x,
                                     after.momentum_r - before.momentum_r,
                                     after.total_energy_density - before.total_energy_density};
            for (Index k = 0; k < changes.size(); ++k)
                require_near(changes.at(k), increment[cell].at(k), 1e-15,
                             "The explicit or frozen Rusanov direction uses the physical raw RHS and pseudo-steps");
        }
        if (ausm && method == SteadyMethod::ForwardEuler)
        {
            AxisymmetricEulerSolver accepted{
                mesh, solver.state(), gas, bc, {.spatial_mode = space, .positivity = options.positivity, .flux = flux}};
            require(accepted.evaluate_steady_residual().absolute_residual == solver.observe().absolute_residual &&
                        steady.assemblies() == 2,
                    "The accepted observation uses the raw candidate assembly without re-evaluating the flux");
        }
        if (method == SteadyMethod::ForwardEuler)
        {
            AxisymmetricEulerSteadySolver native{mesh, field, gas, bc, options};
            require(native.observe() == initial && native.iterate() == advanced &&
                        std::ranges::equal(native.local_steps(), solver.local_steps()),
                    "The native solver reproduces the pilot observation and update");
            const auto &a{native.state()};
            const auto &b{solver.state()};
            require(std::ranges::equal(a.density(), b.density()) &&
                        std::ranges::equal(a.momentum_x(), b.momentum_x()) &&
                        std::ranges::equal(a.momentum_r(), b.momentum_r()) &&
                        std::ranges::equal(a.total_energy_density(), b.total_energy_density()),
                    "Native and pilot use the same conservative update");
        }
        cfd::test::require_throws<std::logic_error>([&] { (void)solver.restart_state(); },
                                                    "An experimental steady combination must refuse continuation");

        SteadyExperiment equilibrium{mesh, uniform, gas, bc, options, {}, method};
        const auto equi{equilibrium.solver().observe()};
        require(std::ranges::all_of(equi.maximum_cell_residual, [](const double q) { return q < 5e-14; }),
                "Uniform axisymmetric flow has balanced fluxes and source");
        const auto &uniform_update{equilibrium.solver().iterate()};
        require(uniform_update.iteration == 1 && uniform_update.rejected_attempts == 0 && equilibrium.assemblies() == 2,
                "Uniform flow remains admissible and reuses the candidate assembly");
    }
    auto unsupported{options};
    unsupported.method = EulerLocalSteadyMethod::ScalarLUSGS;
    cfd::test::require_throws<std::invalid_argument>(
        [&] { (void)AxisymmetricEulerSteadySolver{mesh, field, gas, bc, unsupported}; },
        "Native solver cannot use these fluxes with Scalar LU-SGS");

    SteadyDirection implicit{transient.geometry(), bc, gas, SteadyMethod::Scalar, false};
    const ConservativeField zero{field.size(), {0, 0, 0, 0}};
    const std::vector<double> steps(field.size(), .01);
    std::vector<std::array<double, 4>> increment(field.size(), {1, 1, 1, 1});
    implicit.compute(field, zero, steps, increment);
    require(std::ranges::all_of(increment, [](const auto &q) { return q == std::array<double, 4>{}; }),
            "The frozen Rusanov approximation maps a zero physical residual to zero");
}

void check_stationary_flux_transaction(const EulerFluxOptions flux, const EulerLocalSteadyFailure failure)
{
    auto tube{make_euler_tube(3, 1)};
    for (auto &point : tube.nodes)
        point.y *= .1;
    const auto built{build_mesh(std::move(tube))};
    const auto &mesh{built.mesh};
    const auto bc{euler_tube_conditions()};
    const auto initial{gas.to_conservative({1e300, 0, 0, 1e300})};
    const ConservativeField rest{mesh.cell_count(), initial};
    EulerLocalSteadyOptions options{.cfl = .5, .maximum_step_attempts = 1, .flux = flux};
    detail::AxisymmetricEulerSpatialOperator spatial{
        mesh, gas, bc, options.spatial_mode, EulerStencilExtent::Automatic, {}, EulerPositivity::None, options.flux};
    spatial.assemble(rest);
    const double scale{spatial.wave_sums()[1] / options.cfl};
    // The full trial has admissible means but its physical energy flux overflows.
    // The small revolved face area keeps the assembled retest within range.
    const std::array source{EulerIntegralQuantities{}, EulerIntegralQuantities{0, scale * 6e302, 0, scale * 6e305},
                            EulerIntegralQuantities{}};
    SteadyExperiment trial{mesh, rest, gas, bc, options, source, SteadyMethod::ForwardEuler};
    auto &stopped{trial.solver()};
    const auto accepted_before{stopped.observe()};
    const auto &failed{stopped.iterate()};
    require(failed.failure == failure && failed.rejected_attempts == 1 && failed.iteration == 0 &&
                failed.status == Status::NumericalFailure && trial.assemblies() == 2,
            "An unusable trial reports the selected flux model failure: " + stopped.failure_message());
    require(std::ranges::equal(stopped.state().total_energy_density(), rest.total_energy_density()) &&
                std::ranges::equal(stopped.state().momentum_x(), rest.momentum_x()) &&
                std::ranges::all_of(stopped.local_steps(), [](const double dt) { return dt == 0; }),
            "Trial flux failure preserves accepted means and pseudo-steps");
    require(failed.absolute_residual == accepted_before.absolute_residual &&
                failed.integrals == accepted_before.integrals && failed.positivity == accepted_before.positivity,
            "Trial flux failure preserves the accepted residual, ledger and positivity counters");
    if (flux.method != EulerNumericalFlux::AusmPlusUp)
    {
        AxisymmetricEulerSteadySolver native{mesh, rest, gas, bc, options, {}, source};
        require(native.iterate() == failed, "Native and pilot classify the same terminal failure");
        AxisymmetricEulerSteadySolver terminal{mesh, native.restart_state(), gas, bc, options, {}, source};
        require(terminal.iterate() == failed, "A restored interior flux model failure stays terminal");
    }
    else
    {
        auto unusable{rest};
        unusable.set_state(1, {initial.density, 6e302, 0, initial.total_energy_density + 6e305});
        SteadyExperiment invalid_operator{mesh, unusable, gas, bc, options, {}, SteadyMethod::ForwardEuler};
        const auto &broken{invalid_operator.solver().iterate()};
        require(broken.failure == failure && broken.status == Status::NumericalFailure &&
                    broken.rejected_attempts == 0 && broken.iteration == 0,
                "An unusable current-state flux is terminal without candidate retries");
    }
    options.maximum_step_attempts = 8;
    SteadyExperiment retry{mesh, rest, gas, bc, options, source, SteadyMethod::ForwardEuler};
    auto &retried{retry.solver()};
    const auto &accepted{retried.iterate()};
    require(accepted.iteration == 1 && accepted.rejected_attempts > 0 && accepted.step_scale < 1,
            "A failed trial can succeed after reducing the global step: " + retried.failure_message());
}

void check_stationary_ausm_context()
{
    const auto built{build_mesh(make_euler_tube(2, 1))};
    const auto &mesh{built.mesh};
    const auto bc{euler_tube_conditions()};
    ConservativeField field{mesh.cell_count(), gas.to_conservative({1, .1, 0, 1})};
    field.set_state(1, gas.to_conservative({1, .1, 0, 1.01}));
    EulerLocalSteadyOptions options{
        .cfl = .5, .flux = {EulerNumericalFlux::AusmPlusUp, EulerHllcFallback::Reject, EulerAusmPlusUpOptions{.1}}};
    SteadyExperiment low{mesh, field, gas, bc, options, {}, SteadyMethod::ForwardEuler};
    options.flux.ausm_plus_up->reference_mach = 1;
    SteadyExperiment high{mesh, field, gas, bc, options, {}, SteadyMethod::ForwardEuler};
    const auto high_result{high.solver().observe()};
    const auto low_result{low.solver().observe()};
    require(low_result.absolute_residual != high_result.absolute_residual,
            "Each steady operator owns its Mach cutoff independently of the caller and other operators");
    const auto difference{low.raw_residual().density()[0] - high.raw_residual().density()[0]};
    require(std::abs(difference) > 1e-4, "The pressure jump produces a measurable difference in mass flux");
    require_near(difference, high.raw_residual().density()[1] - low.raw_residual().density()[1], 1e-15,
                 "Changing the interior mass flux gives opposite changes to the adjacent residuals");
    options.method = EulerLocalSteadyMethod::ScalarLUSGS;
    cfd::test::require_throws<std::invalid_argument>(
        [&] { (void)AxisymmetricEulerSteadySolver{mesh, field, gas, bc, options}; },
        "AUSM+-up with Scalar LU-SGS remains a verification-only combination");
    options.method = EulerLocalSteadyMethod::ForwardEulerLocal;
    cfd::test::require_throws<std::invalid_argument>(
        [&] { (void)SteadyExperiment{mesh, field, gas, bc, options, {}, SteadyMethod::BlockCoupled}; },
        "Block LU-SGS is outside the experiment");
    options.residual_smoothing = {EulerResidualSmoothing::ImplicitJacobi, .1, 2};
    cfd::test::require_throws<std::invalid_argument>(
        [&] { (void)SteadyExperiment{mesh, field, gas, bc, options, {}, SteadyMethod::ForwardEuler}; },
        "Residual smoothing is outside the experiment");
}

void check_hlle_stationary_fallback()
{
    const auto built{build_mesh(make_euler_tube(4, 2))};
    const auto &mesh{built.mesh};
    const auto bc{euler_tube_conditions()};
    const auto left{gas.to_conservative({1, -2.5, 0, .4})}, right{gas.to_conservative({.7, 1.9, 0, .3})};
    ConservativeField field{mesh.cell_count()};
    for (Index cell = 0; cell < field.size(); ++cell)
        field.set_state(cell, mesh.cell_centers()[cell].x < .5 ? left : right);

    EulerLocalSteadyOptions options{.cfl = .005, .flux = {EulerNumericalFlux::Hllc}};
    SteadyExperiment strict{mesh, field, gas, bc, options, {}, SteadyMethod::ForwardEuler};
    require(strict.solver().iterate().failure == EulerLocalSteadyFailure::HllcModel &&
                strict.solver().diagnostics().rejected_attempts == 0,
            "An unusable accepted HLLC fan is distinct from a rejected candidate");
    options.flux.fallback = EulerHllcFallback::Rusanov;
    SteadyExperiment rusanov{mesh, field, gas, bc, options, {}, SteadyMethod::ForwardEuler};
    options.flux.fallback = EulerHllcFallback::Hlle;
    SteadyExperiment hlle{mesh, field, gas, bc, options, {}, SteadyMethod::ForwardEuler};
    (void)rusanov.solver().observe();
    (void)hlle.solver().observe();
    const auto &different{hlle.raw_assembly()};
    require(different.hllc_fallback_points().size() == 2, "Two diaphragm points use the rescue on the initial field");
    require(different.summarize_residual().absolute_residual !=
                rusanov.raw_assembly().summarize_residual().absolute_residual,
            "The asymmetric rescue policies change the actual assembled residual");
    const auto &reference{rusanov.raw_assembly()};
    const auto &geometry{hlle.solver().geometry()};
    for (const auto point : different.hllc_fallback_points())
    {
        const auto adjacent{mesh.face_adjacencies()[point.face]};
        require(point.flux == EulerNumericalFlux::Hlle && point.reason == EulerHllcFailure::StarPressure &&
                    !adjacent.is_boundary(),
                "The stationary ledger identifies the actual rescue flux");
        const auto area_vector{geometry.face_area_vectors()[point.face]};
        const auto area{std::hypot(area_vector.x, area_vector.y)};
        const Vector2 normal{area_vector.x / area, area_vector.y / area};
        const auto a{field.state(adjacent.owner)}, b{field.state(adjacent.neighbor)};
        const auto h{compute_hlle_flux(a, b, normal, gas)}, r{compute_rusanov_flux(a, b, normal, gas)};
        const double mass_difference{area * (h.flux.mass - r.flux.mass)};
        const double wave_difference{area * (h.maximum_wave_speed - r.maximum_wave_speed)};
        for (const auto cell : {adjacent.owner, adjacent.neighbor})
        {
            const auto sign{cell == adjacent.owner ? -1. : 1.};
            require_near(different.residual().density()[cell] - reference.residual().density()[cell],
                         sign * mass_difference, 3e-14, "The rescue changes the common interior mass flux");
            require_near(different.wave_sums()[cell] - reference.wave_sums()[cell], wave_difference, 3e-14,
                         "The pseudo-step bound uses the spectrum of the actual rescue");
        }
    }
    const auto &advanced{hlle.solver().iterate()};
    require(advanced.iteration == 1 && advanced.rejected_attempts == 0 && advanced.minimum_pressure > 0 &&
                advanced.hllc && advanced.hllc->fallback.count == std::array<Index, 4>{0, 2, 0, 0},
            "Accepted stationary HLLE rescue advances at the common local-step contract and retains its ledger");
}

void check_rejection()
{
    const auto built{build_mesh(make_euler_tube(2, 1))};
    const auto &mesh{built.mesh};
    const auto boundaries{euler_tube_conditions()};
    const auto uniform{gas.to_conservative({1.2, .4, 0, 1.34})};
    const ConservativeField initial{mesh.cell_count(), uniform};
    // Only the second cell loses mass. Failed candidate construction must not expose the first cell either.
    const std::array<EulerIntegralQuantities, 2> sources{{{}, {-1e4, 0, 0, 0}}};
    EulerLocalSteadyOptions options{.cfl = .5, .maximum_step_attempts = 1};
    for (const auto method : methods)
    {
        options.maximum_step_attempts = 1;
        SteadyExperiment rejected{mesh, initial, gas, boundaries, options, sources, method};
        auto &solver{rejected.solver()};
        auto expected{solver.observe()};
        const auto failed{solver.iterate()};
        require(failed.status == Status::NumericalFailure && failed.rejected_attempts == 1 &&
                    failed.failure == EulerLocalSteadyFailure::CandidateMean && rejected.assemblies() == 1,
                "Forced candidate mean rejects before a new assembly");
        expected.rejected_attempts = failed.rejected_attempts;
        expected.status = failed.status;
        expected.failure = failed.failure;
        require(expected == failed && expected == solver.observe(), "Only rejection metadata may change");
        for (Index cell = 0; cell < initial.size(); ++cell)
        {
            const auto u{solver.state().state(cell)};
            require(u.density == uniform.density && u.momentum_x == uniform.momentum_x && u.momentum_r == 0 &&
                        u.total_energy_density == uniform.total_energy_density && solver.local_steps()[cell] == 0,
                    "Rejected transaction preserves the entire accepted field and effective local steps");
        }

        options.maximum_step_attempts = 20;
        SteadyExperiment retried{mesh, initial, gas, boundaries, options, sources, method};
        const auto result{retried.solver().iterate()};
        require(result.iteration == 1 && result.rejected_attempts > 0 && result.step_scale < 1 &&
                    retried.assemblies() == 2 && result.minimum_density > 0 && result.minimum_pressure > 0,
                "Global halving reuses the same direction and eventually accepts an admissible candidate");
    }
}
} // namespace

int main()
{
    int failures{};
    failures += cfd::test::run_test("LU-SGS steady perturbations", check_uniform_and_perturbed);
    failures += cfd::test::run_test("LU-SGS dimensional scaling", check_dimensional_scaling);
    failures += cfd::test::run_test("LU-SGS experimental CFL ceilings", check_experimental_cfl_limits);
    failures += cfd::test::run_test("Native Scalar LU-SGS combinations", check_native_method_combinations);
    failures += cfd::test::run_test("LU-SGS transactional rejection", check_rejection);
    failures +=
        cfd::test::run_test("HLLC steady and transient shared residual and zero direction", check_hllc_steady_residual);
    failures += cfd::test::run_test("HLLC steady transactions and fallback provenance", check_hllc_steady_transactions);
    for (const auto flux : {EulerNumericalFlux::Hlle, EulerNumericalFlux::Slau2})
    {
        const bool slau2{flux == EulerNumericalFlux::Slau2};
        failures += cfd::test::run_test(slau2 ? "Stationary SLAU2 shared residual and update"
                                              : "Stationary HLLE shared residual and update",
                                        [flux] { check_stationary_flux_residual_and_steps({flux}); });
        failures += cfd::test::run_test(
            slau2 ? "Stationary SLAU2 candidate rejection and retry" : "Stationary HLLE candidate rejection and retry",
            [flux, slau2] {
                check_stationary_flux_transaction({flux}, slau2 ? EulerLocalSteadyFailure::Slau2Model
                                                                : EulerLocalSteadyFailure::HlleModel);
            });
    }
    const EulerFluxOptions ausm{EulerNumericalFlux::AusmPlusUp, EulerHllcFallback::Reject, EulerAusmPlusUpOptions{.4}};
    failures += cfd::test::run_test("Stationary AUSM+-up shared residual and update",
                                    [&] { check_stationary_flux_residual_and_steps(ausm); });
    failures += cfd::test::run_test("Stationary AUSM+-up candidate rejection and retry", [&] {
        check_stationary_flux_transaction(ausm, EulerLocalSteadyFailure::AusmPlusUpModel);
    });
    failures +=
        cfd::test::run_test("Stationary AUSM+-up independent contexts and restrictions", check_stationary_ausm_context);
    failures += cfd::test::run_test("Asymmetric stationary HLLC rescue policies", check_hlle_stationary_fallback);
    return failures == 0 ? 0 : 1;
}
