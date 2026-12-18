#include "../support/TestUtils.hpp"
#include "cfd/configuration/EulerCase.hpp"
#include "cfd/io/EulerCheckpoint.hpp"
#include "cfd/mesh/Mesh.hpp"

#include <algorithm>
#include <bit>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <sstream>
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
                  const ConservativeField &initial, const EulerFluxOptions flux, const bool shock = false)
{
    const EulerLocalSteadyOptions options{.cfl = shock ? .25 : .5,
                                          .maximum_iterations = 20,
                                          .check_interval = 1,
                                          .minimum_iterations = 2,
                                          .consecutive_checks = 2,
                                          .reference_density = 1.2,
                                          .reference_velocity = 300,
                                          .spatial_mode = shock ? EulerSpatialDiscretization::Constant
                                                                : EulerSpatialDiscretization::PolynomialParity,
                                          .flux = flux};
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
                saved.local_steps == state.local_steps && saved.monitor == state.monitor &&
                saved.monitor.stable_checks == state.monitor.stable_checks &&
                saved.monitor.initial_residual == state.monitor.initial_residual,
            "File setup changed a steady residual, balance or termination decision");
}

void check_transient(const std::filesystem::path &path, const EulerCheckpointModel &model,
                     const ConservativeField &initial, const std::string_view mode)
{
    const bool seed_case{mode == "hlle-sod" || mode == "slau2-sod" || mode == "hllc-hlle" || mode == "ausm-sod"};
    const bool double_rarefaction{mode == "slau2-double"};
    const double target{double_rarefaction ? .05 : seed_case ? .02 : .0002};
    AxisymmetricEulerOptions options{.cfl = .4,
                                     .time_integrator = EulerTimeIntegrator::SspRk2,
                                     .spatial_mode = EulerSpatialDiscretization::PolynomialParity,
                                     .limiter = {.method = ReconstructionLimiter::NishikawaR3},
                                     .positivity = EulerPositivity::ConservativeContraction,
                                     .flux = {EulerNumericalFlux::Hllc, EulerHllcFallback::Rusanov}};
    if (mode == "hlle-sod" || mode == "hlle-forward")
        options.flux = {EulerNumericalFlux::Hlle};
    if (mode.starts_with("slau2-"))
        options.flux = {EulerNumericalFlux::Slau2};
    if (mode.starts_with("ausm-"))
        options.flux = {EulerNumericalFlux::AusmPlusUp, EulerHllcFallback::Reject, EulerAusmPlusUpOptions{.1}};
    if (mode.ends_with("-forward"))
        options.time_integrator = EulerTimeIntegrator::ForwardEuler;
    if (mode == "hllc-hlle")
    {
        options.flux.fallback = EulerHllcFallback::Hlle;
        options.collect_hllc_fallback_points = true;
    }
    if (mode == "transient-nondefault-r3")
    {
        options.limiter.regularization = .123456789012345;
        options.limiter.bounds = EulerLimiterBounds::ReconstructionStencil;
    }
    std::ostringstream context;
    context.imbue(std::locale::classic());
    context << "Euler file case; physical target " << std::setprecision(std::numeric_limits<double>::max_digits10)
            << target;
    const auto physical_context{context.str()};
    const EulerTransientCheckpointConfiguration configuration{model, options, {}, {}, physical_context};
    const auto saved{read_euler_checkpoint(path, configuration)};
    if (!saved.history)
        throw std::runtime_error("Missing trajectory balance ledger");
    AxisymmetricEulerSolver direct{model.mesh, initial, model.gas, model.boundaries, options};
    const auto initial_integrals{direct.diagnostics().integrals};
    std::array<long double, 4> boundary{};
    long double source{};
    EulerHllcDiagnostics fallback;
    EulerPositivityDiagnostics positivity;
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
        fallback.accumulate(d.hllc_fallback);
        positivity.accumulate(d.positivity);
    }
    equal_fields(saved.solver.conservative, direct.state());
    require(saved.solver.diagnostics == direct.diagnostics() && saved.history->initial == initial_integrals &&
                saved.history->integrated_boundary == boundary && saved.history->integrated_source == source &&
                saved.history->cumulative_positivity == positivity &&
                saved.history->cumulative_hllc_fallback == fallback &&
                saved.solver.fallback_points == direct.restart_state().fallback_points,
            "File setup changed physical-time diagnostics or the conservative balance ledger");
    if (mode == "hllc-hlle")
        require(fallback.count[1] > 0, "The asymmetric trajectory must actually rescue HLLC with HLLE");
    if (double_rarefaction)
        require(positivity.corrected_cells > 0, "The double rarefaction must activate the positivity contraction");
    if (mode == "transient-nondefault-r3")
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

void check_application_flux_contexts(const std::filesystem::path &low, const std::filesystem::path &high)
{
    const auto a{read_euler_case(low)}, b{read_euler_case(high)};
    const auto &settings{a.settings()};
    const auto built{build_euler_case_mesh(settings.mesh)};
    const auto &mesh{built.mesh};
    const auto bc{resolve_euler_boundaries(mesh, settings.boundaries)};
    ConservativeField field{mesh.cell_count(), settings.gas.to_conservative({1, .1, 0, 1})};
    for (Index cell = 0; cell < field.size(); ++cell)
        if (mesh.cell_centers()[cell].x > .5)
            field.set_state(cell, settings.gas.to_conservative({1, .1, 0, 1.01}));

    const auto from_low{std::get<TransientCaseOptions>(settings.solver).solver};
    const auto from_high{std::get<TransientCaseOptions>(b.settings().solver).solver};
    auto expected_options{from_low};
    expected_options.flux = {EulerNumericalFlux::AusmPlusUp, EulerHllcFallback::Reject, EulerAusmPlusUpOptions{.1}};
    AxisymmetricEulerSolver expected_low{mesh, field, settings.gas, bc, expected_options};
    expected_options.flux = {EulerNumericalFlux::AusmPlusUp, EulerHllcFallback::Reject, EulerAusmPlusUpOptions{.7}};
    AxisymmetricEulerSolver expected_high{mesh, field, settings.gas, bc, expected_options};
    AxisymmetricEulerSolver actual_low{mesh, field, settings.gas, bc, from_low};
    AxisymmetricEulerSolver actual_high{mesh, field, settings.gas, bc, from_high};
    for (const double target : {.0001, .0002})
    {
        require(actual_low.step(target) == expected_low.step(target),
                "The low reference Mach changes only its operator");
        require(actual_high.step(target) == expected_high.step(target),
                "The high reference Mach changes only its operator");
        equal_fields(actual_low.state(), expected_low.state());
        equal_fields(actual_high.state(), expected_high.state());
    }
    require(!std::ranges::equal(actual_low.state().density(), actual_high.state().density()),
            "The application fixture distinguishes the two configured Mach cutoffs");
}

void write_wall_seed(const std::filesystem::path &path)
{
    const auto built{
        build_euler_case_mesh({.geometry = RectangleGeometry{1, .5},
                               .generation_options = {.mesh_size = .12, .cell_type = CellType::Quadrilateral},
                               .automatic_meshing = {},
                               .backward_facing_step_meshing = {}},
                              true)};
    using BC = EulerBoundaryConditionType;
    const std::array<NamedEulerBoundary, 4> names{
        {{"axis", BC::Axis}, {"wall", BC::SlipWall}, {"inlet", BC::SlipWall}, {"outlet", BC::SlipWall}}};
    const auto bc{resolve_euler_boundaries(built.mesh, names)};
    const CaloricallyPerfectGas gas{1.4, 287.05};
    const EulerCheckpointModel model{built.mesh, gas, bc};
    ConservativeField field{built.mesh.cell_count()};
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        const auto p{built.mesh.cell_centers()[cell]};
        field.set_state(cell, gas.to_conservative({1.2 + .01 * p.x, 40 * p.x * (1 - p.x),
                                                   10 * p.y * (1 - 4 * p.y * p.y), 101325 + 350 * p.x}));
    }
    const AxisymmetricEulerSolver seed{model.mesh, field, gas, bc};
    write_euler_checkpoint(path, EulerTransientCheckpointConfiguration{model, {}}, {seed.restart_state()});
}
} // namespace

int main(const int argc, char **argv)
{
    if (argc == 4 && std::string_view{argv[1]} == "ausm-context")
        return cfd::test::finish_tests(cfd::test::run_test("Coexisting AUSM+-up operators with dictionary contexts",
                                                           [&] { check_application_flux_contexts(argv[2], argv[3]); }),
                                       "Euler file configuration");
    if (argc != 3)
        return 2;
    if (std::string_view{argv[1]} == "wall-seed")
        return cfd::test::finish_tests(
            cfd::test::run_test("Create the nonuniform wall continuation seed", [&] { write_wall_seed(argv[2]); }),
            "Euler file configuration");
    const std::span args{argv, static_cast<std::size_t>(argc)};
    const auto built{
        build_euler_case_mesh({.geometry = RectangleGeometry{1, .5},
                               .generation_options = {.mesh_size = .12, .cell_type = CellType::Quadrilateral},
                               .automatic_meshing = {},
                               .backward_facing_step_meshing = {}})};
    const CaloricallyPerfectGas gas{1.4, 287.05};
    constexpr PrimitiveState state{1.2, 10, 0, 101325};
    const std::string_view mode{args[1]};
    auto inlet{state};
    if (mode == "transient-nondefault-r3")
        inlet.pressure = 103500;
    using BC = EulerBoundaryConditionType;
    const bool sod{mode == "sod-seed" || mode == "hlle-sod" || mode == "slau2-sod" || mode == "ausm-sod"};
    const bool asymmetric{mode == "asymmetric-seed" || mode == "hllc-hlle"};
    const bool rarefaction{mode == "double-seed" || mode == "slau2-double"};
    const bool shock{mode == "shock-seed" || mode == "slau2-shock" || mode == "ausm-shock"};
    constexpr double compression{8.0 / 3.0};
    const PrimitiveState shock_left{1, 1, 0, 5.0 / 28.0}, shock_right{compression, 1 / compression, 0, 45.0 / 56.0};
    const auto inlet_bc{sod || asymmetric || rarefaction ? EulerBoundaryCondition{BC::Transmissive}
                        : shock                          ? EulerBoundaryCondition::supersonic_inlet(shock_left)
                                                         : EulerBoundaryCondition::farfield(inlet)};
    const auto outlet_bc{shock ? EulerBoundaryCondition::pressure_outlet(shock_right.pressure)
                               : EulerBoundaryCondition{BC::Transmissive}};
    const std::array<NamedEulerBoundary, 4> named{
        {{"axis", BC::Axis}, {"wall", BC::SlipWall}, {"inlet", inlet_bc}, {"outlet", outlet_bc}}};
    const auto bc{resolve_euler_boundaries(built.mesh, named)};
    const EulerCheckpointModel model{built.mesh, gas, bc};
    ConservativeField initial{built.mesh.cell_count(), gas.to_conservative(state)};
    if (sod || asymmetric || rarefaction || shock)
    {
        const auto left{gas.to_conservative(sod           ? PrimitiveState{1, 0, 0, 1}
                                            : shock       ? shock_left
                                            : rarefaction ? PrimitiveState{1, -3.70, 0, .4}
                                                          : PrimitiveState{1, -2.5, 0, .4})};
        const auto right{gas.to_conservative(sod           ? PrimitiveState{.125, 0, 0, .1}
                                             : shock       ? shock_right
                                             : rarefaction ? PrimitiveState{1, 3.70, 0, .4}
                                                           : PrimitiveState{.7, 1.9, 0, .3})};
        for (Index cell = 0; cell < initial.size(); ++cell)
            initial.set_state(cell, built.mesh.cell_centers()[cell].x < .5 ? left : right);
    }
    return cfd::test::finish_tests(
        cfd::test::run_test("Numerical equivalence with direct C++ configuration",
                            [&] {
                                if (mode.ends_with("-seed"))
                                {
                                    const EulerTransientCheckpointConfiguration config{model, {}};
                                    const AxisymmetricEulerSolver seed{model.mesh, initial, gas, bc};
                                    write_euler_checkpoint(args[2], config, {seed.restart_state()});
                                }
                                else if (mode == "ausm-steady" || mode == "ausm-shock")
                                    check_steady(args[2], model, initial,
                                                 {EulerNumericalFlux::AusmPlusUp, EulerHllcFallback::Reject,
                                                  EulerAusmPlusUpOptions{shock ? 2. : .4}},
                                                 shock);
                                else if (mode == "steady" || mode == "hlle-steady" || mode == "slau2-steady" || shock)
                                    check_steady(args[2], model, initial,
                                                 {mode == "steady"        ? EulerNumericalFlux::Rusanov
                                                  : mode == "hlle-steady" ? EulerNumericalFlux::Hlle
                                                                          : EulerNumericalFlux::Slau2},
                                                 shock);
                                else
                                    check_transient(args[2], model, initial, mode);
                            }),
        "Euler file configuration");
}
