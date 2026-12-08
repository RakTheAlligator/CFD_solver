#include "cfd/configuration/EulerCase.hpp"
#include "cfd/io/EulerCheckpoint.hpp"
#include "cfd/mesh/Mesh.hpp"
#include "support/TestUtils.hpp"

#include <algorithm>
#include <bit>
#include <iostream>
#include <string_view>

namespace
{
using namespace cfd;
using namespace cfd::configuration;
using cfd::test::require;

void equal_fields(const ConservativeField &a, const ConservativeField &b)
{
    require(a.size() == b.size(), "Conservative field cardinality");
    const auto bits = [](const ConservativeState &u) {
        return std::array{std::bit_cast<std::uint64_t>(u.density), std::bit_cast<std::uint64_t>(u.momentum_x),
                          std::bit_cast<std::uint64_t>(u.momentum_r),
                          std::bit_cast<std::uint64_t>(u.total_energy_density)};
    };
    for (Index cell = 0; cell < a.size(); ++cell)
        require(bits(a.state(cell)) == bits(b.state(cell)), "Conservative field differs bitwise from direct C++ setup");
}

void check_steady(const std::filesystem::path &path, const EulerCheckpointModel &model,
                  const ConservativeField &initial)
{
    const EulerLocalSteadyOptions options{.cfl = .5,
                                          .maximum_iterations = 20,
                                          .check_interval = 1,
                                          .minimum_iterations = 2,
                                          .consecutive_checks = 2,
                                          .reference_density = 1.2,
                                          .reference_velocity = 300,
                                          .spatial_mode = EulerSpatialDiscretization::PolynomialParity};
    const EulerLocalCheckpointConfiguration configuration{model, options, {}, {}, "Euler file case; steady"};
    const auto saved{read_euler_checkpoint(path, configuration)};
    AxisymmetricEulerSteadySolver direct{model.mesh, initial, model.gas, model.boundaries, options};
    (void)direct.observe();
    while (direct.diagnostics().status == EulerLocalSteadyStatus::Running)
        (void)direct.iterate();
    equal_fields(saved.conservative, direct.state());
    auto state{direct.restart_state()};
    equal_fields(saved.previous_observation, state.previous_observation);
    require(saved.diagnostics == state.diagnostics && saved.regions == state.regions &&
                saved.monitor.stable_checks == state.monitor.stable_checks &&
                saved.monitor.initial_residual == state.monitor.initial_residual,
            "File setup changed a steady residual, balance or termination decision");
}

void check_transient(const std::filesystem::path &path, const EulerCheckpointModel &model,
                     const ConservativeField &initial, const bool nondefault_limiter)
{
    constexpr double target{.0002};
    AxisymmetricEulerOptions options{.cfl = .4,
                                     .time_integrator = EulerTimeIntegrator::SspRk2,
                                     .spatial_mode = EulerSpatialDiscretization::PolynomialParity,
                                     .limiter = {.method = ReconstructionLimiter::NishikawaR3},
                                     .positivity = EulerPositivity::ConservativeContraction,
                                     .flux = {EulerNumericalFlux::Hllc, EulerHllcFallback::Rusanov}};
    if (nondefault_limiter)
    {
        options.limiter.regularization = .123456789012345;
        options.limiter.bounds = EulerLimiterBounds::ReconstructionStencil;
    }
    const EulerTransientCheckpointConfiguration configuration{
        model, options, {}, {}, "Euler file case; physical target 0.00020000000000000001"};
    const auto saved{read_euler_checkpoint(path, configuration)};
    if (!saved.history)
        throw std::runtime_error("Missing trajectory balance ledger");
    AxisymmetricEulerSolver direct{model.mesh, initial, model.gas, model.boundaries, options};
    const auto initial_integrals{direct.diagnostics().integrals};
    std::array<long double, 4> boundary{};
    long double source{};
    while (direct.diagnostics().time < target)
    {
        const auto &d{direct.step(target)};
        const auto &q{d.boundary_outflow_rate};
        const long double dt{d.time_step};
        boundary[0] += dt * q.mass;
        boundary[1] += dt * q.momentum_x;
        boundary[2] += dt * q.momentum_r;
        boundary[3] += dt * q.energy;
        source += dt * d.radial_pressure_source_rate;
    }
    equal_fields(saved.solver.conservative, direct.state());
    require(saved.solver.diagnostics == direct.diagnostics() && saved.history->initial == initial_integrals &&
                saved.history->integrated_boundary == boundary && saved.history->integrated_source == source,
            "File setup changed physical-time diagnostics or the conservative balance ledger");
    if (nondefault_limiter)
    {
        const auto check_sensitivity = [&](const AxisymmetricEulerOptions changed, const char *description) {
            AxisymmetricEulerSolver alternative{model.mesh, initial, model.gas, model.boundaries, changed};
            while (alternative.diagnostics().time < target)
                (void)alternative.step(target);
            require(
                !std::ranges::equal(direct.state().total_energy_density(), alternative.state().total_energy_density()),
                description);
        };
        auto changed{options};
        const EulerReconstructionLimiterOptions defaults;
        changed.limiter.regularization = defaults.regularization;
        check_sensitivity(changed, "The fixture must distinguish regularization from its default");
        changed = options;
        changed.limiter.bounds = defaults.bounds;
        check_sensitivity(changed, "The fixture must distinguish WLS bounds from the default vertex bounds");
    }
}
} // namespace

int main(const int argc, char **argv)
{
    if (argc != 3)
        return 2;
    const std::span args{argv, static_cast<std::size_t>(argc)};
    const auto built{
        build_euler_case_mesh({.geometry = RectangleGeometry{1, .5},
                               .generation_options = {.mesh_size = .12, .cell_type = CellType::Quadrilateral},
                               .automatic_meshing = {},
                               .backward_facing_step_meshing = {}})};
    const CaloricallyPerfectGas gas{1.4, 287.05};
    constexpr PrimitiveState state{1.2, 10, 0, 101325};
    const std::string_view mode{args[1]};
    const bool nondefault_limiter{mode == "transient-nondefault-r3"};
    auto inlet{state};
    if (nondefault_limiter)
        inlet.pressure = 103500;
    using BC = EulerBoundaryConditionType;
    const std::array<NamedEulerBoundary, 4> named{{{"axis", BC::Axis},
                                                   {"wall", BC::SlipWall},
                                                   {"inlet", EulerBoundaryCondition::farfield(inlet)},
                                                   {"outlet", BC::Transmissive}}};
    const auto bc{resolve_euler_boundaries(built.mesh, named)};
    const EulerCheckpointModel model{built.mesh, gas, bc};
    const ConservativeField initial{built.mesh.cell_count(), gas.to_conservative(state)};
    return cfd::test::finish_tests(cfd::test::run_test("Numerical equivalence with direct C++ configuration",
                                                       [&] {
                                                           if (mode == "steady")
                                                               check_steady(args[2], model, initial);
                                                           else
                                                               check_transient(args[2], model, initial,
                                                                               nondefault_limiter);
                                                       }),
                                   "Euler file configuration");
}
