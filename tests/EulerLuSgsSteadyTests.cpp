#include "cfd/mesh/Mesh.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "support/EulerLuSgsSteady.hpp"
#include "support/EulerTube.hpp"
#include "support/TestUtils.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <iostream>
#include <limits>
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
    return failures == 0 ? 0 : 1;
}
