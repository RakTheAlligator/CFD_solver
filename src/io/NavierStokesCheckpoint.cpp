#include "cfd/io/NavierStokesCheckpoint.hpp"

#include "../compressible/solvers/NavierStokesTime.hpp"
#include "EulerCheckpointFormat.hpp"

#include <algorithm>
#include <bit>
#include <utility>

namespace cfd
{
namespace
{
using namespace detail::euler_checkpoint;
using namespace std::string_view_literals;

constexpr std::string_view magic{"CFD_NAVIER_STOKES_CHECKPOINT"};
constexpr unsigned positive_trace_version{1};
constexpr unsigned thermal_evaluation_version{2};
constexpr std::string_view formulation{"LAMINAR_AXISYMMETRIC_CONSTANT_RUSANOV_NS6B"};
constexpr std::size_t maximum_stops{256};

std::ostringstream text_stream(const int precision = std::numeric_limits<long double>::max_digits10)
{
    std::ostringstream stream;
    stream.imbue(std::locale::classic());
    stream << std::setprecision(precision);
    return stream;
}

void validate_targets(const NavierStokesStepTargets targets)
{
    if (!std::isfinite(targets.final_time) || !(targets.final_time > 0) ||
        targets.physical_stops.size() > maximum_stops)
        throw std::invalid_argument("Navier-Stokes checkpoint: invalid final time or number of physical stops.");
    double previous{};
    for (const auto time : targets.physical_stops)
    {
        if (!(time > previous && time < targets.final_time))
            throw std::invalid_argument(
                "Navier-Stokes checkpoint: physical stops must increase inside the run horizon.");
        previous = time;
    }
}

void validate_setup(const NavierStokesSetup &setup)
{
    (void)navier_stokes_checkpoint_version(setup.temperature_contract);
    if (setup.temperature_contract == ViscousTemperatureContract::ConstantTransport &&
        setup.transport.dynamic_viscosity() == 0 && setup.transport.thermal_conductivity() == 0)
        throw std::invalid_argument(
            "Navier-Stokes checkpoint: ConstantTransport thermal evaluation requires active molecular transport.");
    const auto &s{setup.options.get()};
    if (s.flux != EulerFluxOptions{EulerNumericalFlux::Rusanov})
        throw std::invalid_argument(
            "Navier-Stokes checkpoint: the supported convective flux is Rusanov without fallback.");
    if (s.spatial_mode != EulerSpatialDiscretization::Constant || s.limiter.method != ReconstructionLimiter::None ||
        s.positivity != EulerPositivity::None || s.boundary_reconstruction != EulerBoundaryReconstructionOptions{} ||
        s.collect_hllc_fallback_points)
        throw std::invalid_argument(
            "Navier-Stokes checkpoint: requires Constant convection without limiting or reconstruction corrections.");
    (void)AxisymmetricViscousWalls::validate(setup.mesh.get(), setup.walls);
    const auto &bc{setup.convective.get()};
    if (bc.size() != setup.walls.patches.size())
        throw std::invalid_argument("Navier-Stokes checkpoint: incompatible boundary cardinalities.");
    for (const auto &group : setup.mesh.get().boundary_groups())
        if (!viscous_patch_compatible(bc[group.id], setup.walls.patches[group.id]))
            throw std::invalid_argument("Navier-Stokes checkpoint: incompatible convective and viscous laws on patch " +
                                        group.name + ".");
}

void block(std::ostream &out, const std::string_view contents)
{
    out << contents.size() << '\n' << contents;
}

void expect_tag(std::istream &in, const std::string_view expected)
{
    std::string token;
    if (!(in >> token) || token != expected)
        throw std::runtime_error("Navier-Stokes checkpoint: expected section " + std::string{expected} + ".");
}

std::string wall_text(const ViscousWallPatch &wall)
{
    auto out{text_stream()};
    if (const auto *solid{std::get_if<NoSlipWall>(&wall)})
    {
        if (const auto *thermal{std::get_if<IsothermalWall>(&solid->thermal)})
            put(out, "NoSlip"sv, "Isothermal"sv, thermal->temperature);
        else
            put(out, "NoSlip"sv, "Adiabatic"sv);
    }
    else if (const auto *open{std::get_if<ViscousOpenBoundary>(&wall)})
        put(out, "Open"sv, static_cast<unsigned>(*open));
    else
        put(out, "Axis"sv);
    return out.str();
}

struct MeshIdentity
{
    std::string geometry, convection;
};

MeshIdentity mesh_identity(const NavierStokesSetup &setup)
{
    const auto &mesh{setup.mesh.get()};
    auto geometry{text_stream(std::numeric_limits<double>::max_digits10)};
    auto convection{text_stream(std::numeric_limits<double>::max_digits10)};
    put_mesh_geometry(geometry, mesh);
    put_mesh_boundaries(convection, mesh, setup.convective.get());
    return {std::move(geometry).str(), std::move(convection).str()};
}

void put_physics(std::ostream &out, const NavierStokesSetup &setup, const MeshIdentity &mesh)
{
    block(out, mesh.geometry);
    block(out, mesh.convection);
    put(out, setup.gas.gamma(), setup.gas.gas_constant());
    put(out, setup.transport.dynamic_viscosity(), setup.transport.thermal_conductivity());
    for (const auto &patch : setup.walls.patches)
        block(out, wall_text(patch));
}

void expect_value(std::istream &in, const double expected, const std::string_view parameter)
{
    double value{};
    get(in, value);
    if (std::bit_cast<std::uint64_t>(value) != std::bit_cast<std::uint64_t>(expected))
        throw std::runtime_error("Navier-Stokes checkpoint: incompatible " + std::string{parameter} + ".");
}

void expect_physics(std::istream &in, const NavierStokesSetup &setup, const MeshIdentity &mesh)
{
    expect_block(in, mesh.geometry, "Navier-Stokes checkpoint: incompatible ordered mesh and geometry.");
    expect_block(in, mesh.convection, "Navier-Stokes checkpoint: incompatible convective boundary identity.");
    expect_value(in, setup.gas.gamma(), "gas gamma");
    expect_value(in, setup.gas.gas_constant(), "specific gas constant");
    expect_value(in, setup.transport.dynamic_viscosity(), "dynamic viscosity");
    expect_value(in, setup.transport.thermal_conductivity(), "thermal conductivity");
    for (const auto &group : setup.mesh.get().boundary_groups())
        expect_block(in, wall_text(setup.walls.patches[group.id]),
                     "Navier-Stokes checkpoint: incompatible viscous law or temperature on patch " + group.name + ".");
}

void put_numerics(std::ostream &out, const NavierStokesSetup &setup, const NavierStokesStepTargets targets)
{
    const auto &s{setup.options.get()};
    put(out, static_cast<unsigned>(setup.walls.normal_gradient), static_cast<unsigned>(s.time_integrator), s.cfl,
        s.maximum_steps, s.maximum_rejected_steps, s.maximum_step_attempts);
    put(out, targets.final_time, targets.physical_stops.size());
    for (const auto stop : targets.physical_stops)
        put(out, stop);
}

// The initialization path checks the source controls for well-formedness even though it replaces them.
struct SavedNumerics
{
    unsigned wall_gradient{}, integrator{};
    double cfl{}, final_time{};
    Index steps{}, rejected{}, attempts{};
    std::vector<double> stops;
};

SavedNumerics get_numerics(std::istream &in)
{
    SavedNumerics s;
    get(in, s.wall_gradient);
    get(in, s.integrator);
    get(in, s.cfl);
    get(in, s.steps);
    get(in, s.rejected);
    get(in, s.attempts);
    get(in, s.final_time);
    Index count{};
    get(in, count);
    if (s.wall_gradient > static_cast<unsigned>(WallNormalGradient::ProjectedOwner) ||
        (s.integrator != static_cast<unsigned>(EulerTimeIntegrator::ForwardEuler) &&
         s.integrator != static_cast<unsigned>(EulerTimeIntegrator::SspRk2)) ||
        !(s.cfl > 0 && s.cfl <= 1) || s.steps == 0 || s.rejected == 0 || s.attempts == 0 || count > maximum_stops)
        throw std::runtime_error("Navier-Stokes checkpoint: invalid numerical controls.");
    s.stops.resize(count);
    for (auto &stop : s.stops)
        get(in, stop);
    validate_targets({s.final_time, s.stops});
    return s;
}

void expect_numerics(const SavedNumerics &saved, const NavierStokesSetup &setup, const NavierStokesStepTargets targets)
{
    const auto &s{setup.options.get()};
    if (saved.wall_gradient != static_cast<unsigned>(setup.walls.normal_gradient))
        throw std::runtime_error("Navier-Stokes checkpoint: incompatible wall-normal gradient.");
    if (saved.integrator != static_cast<unsigned>(s.time_integrator))
        throw std::runtime_error("Navier-Stokes checkpoint: incompatible time integrator.");
    if (saved.cfl != s.cfl)
        throw std::runtime_error("Navier-Stokes checkpoint: incompatible CFL.");
    if (saved.steps != s.maximum_steps)
        throw std::runtime_error("Navier-Stokes checkpoint: incompatible accepted-step limit.");
    if (saved.rejected != s.maximum_rejected_steps || saved.attempts != s.maximum_step_attempts)
        throw std::runtime_error("Navier-Stokes checkpoint: incompatible retry limits.");
    if (saved.final_time != targets.final_time || !std::ranges::equal(saved.stops, targets.physical_stops))
        throw std::runtime_error("Navier-Stokes checkpoint: incompatible final time or physical stop schedule.");
}

void put_transport(std::ostream &out, const NavierStokesTimeDiagnostics &d)
{
    put_integral(out, d.last_step.convective_outflow);
    const auto &wall{d.last_step.viscous_boundary};
    put(out, wall.traction.x, wall.traction.y, wall.work, wall.heat_out, d.last_step.hoop_source);
    for (const auto count : d.rejected)
        put(out, count);
}

NavierStokesTimeDiagnostics get_transport(std::istream &in)
{
    NavierStokesTimeDiagnostics d;
    auto &wall{d.last_step.viscous_boundary};
    get_integral(in, d.last_step.convective_outflow);
    get(in, wall.traction.x);
    get(in, wall.traction.y);
    get(in, wall.work);
    get(in, wall.heat_out);
    get(in, d.last_step.hoop_source);
    for (auto &count : d.rejected)
        get(in, count);
    return d;
}

void validate_history(const NavierStokesCheckpointHistory &history, const AxisymmetricEulerResult &d)
{
    const auto &initial{history.initial};
    if (history.through_step != d.accepted_steps || !(initial.mass > 0 && initial.energy > 0) ||
        !std::isfinite(initial.mass) || !std::isfinite(initial.energy) || !std::isfinite(initial.momentum_x) ||
        !std::isfinite(initial.momentum_r) || !std::isfinite(history.integrated_radial_source) ||
        !std::ranges::all_of(history.integrated_outflow, [](long double v) { return std::isfinite(v); }))
        throw std::invalid_argument("Navier-Stokes checkpoint: inconsistent conservation history.");
    if (d.accepted_steps == 0 && (initial != d.integrals || history.integrated_radial_source != 0 ||
                                  history.integrated_outflow != std::array<long double, 4>{}))
        throw std::invalid_argument("Navier-Stokes checkpoint: initial state cannot carry cumulative rates.");
}

NavierStokesCheckpointHistory get_ledger(std::istream &in, const AxisymmetricEulerResult &d)
{
    NavierStokesCheckpointHistory h;
    get_integral(in, h.initial);
    for (auto &value : h.integrated_outflow)
        get(in, value);
    get(in, h.integrated_radial_source);
    get(in, h.through_step);
    validate_history(h, d);
    return h;
}

struct ParsedCheckpoint
{
    NavierStokesRestartState run;
    NavierStokesCheckpointHistory history;
};

ParsedCheckpoint read_checkpoint(const std::filesystem::path &path, const NavierStokesSetup &setup,
                                 const std::optional<NavierStokesStepTargets> exact)
{
    validate_setup(setup);
    const auto mesh{mesh_identity(setup)};
    const auto count{setup.mesh.get().cell_count()};
    const long double bound{static_cast<long double>(mesh.geometry.size()) + mesh.convection.size() +
                            128.L * (static_cast<long double>(count) + setup.walls.patches.size()) + 65536.L};
    std::istringstream in{read_payload(path, bound)};
    in.imbue(std::locale::classic());
    std::string tag;
    if (!(in >> tag) || tag != magic)
        throw std::runtime_error("Navier-Stokes checkpoint: invalid magic; expected a laminar checkpoint.");
    unsigned file_version{};
    get(in, file_version);
    if (file_version != positive_trace_version && file_version != thermal_evaluation_version)
        throw std::runtime_error("Navier-Stokes checkpoint: unknown version.");
    if (!(in >> tag) || tag != formulation)
        throw std::runtime_error("Navier-Stokes checkpoint: incompatible physical model or formulation.");
    auto temperature_contract{ViscousTemperatureContract::PositiveTrace};
    if (file_version == thermal_evaluation_version)
    {
        expect_tag(in, "THERMAL_EVALUATION");
        temperature_contract = ViscousTemperatureContract::ConstantTransport;
        if (!(in >> tag) || tag != to_string(temperature_contract))
            throw std::runtime_error("Navier-Stokes checkpoint: invalid version 2 thermal evaluation policy.");
    }
    if (exact && temperature_contract != setup.temperature_contract)
        throw std::runtime_error("Navier-Stokes checkpoint: incompatible thermal evaluation policy.");
    expect_physics(in, setup, mesh);
    const bool transport_active{setup.transport.dynamic_viscosity() > 0 || setup.transport.thermal_conductivity() > 0};
    if (!transport_active && temperature_contract == ViscousTemperatureContract::ConstantTransport)
        throw std::runtime_error("Navier-Stokes checkpoint: ConstantTransport requires active molecular transport.");
    expect_tag(in, "NUMERICS");
    const auto saved{get_numerics(in)};
    if (exact)
        expect_numerics(saved, setup, *exact);

    NavierStokesRestartState run{{ConservativeField{count}, {}}, {}, temperature_contract};
    auto &accepted{run.accepted};
    expect_tag(in, "FIELD");
    get_field(in, accepted.conservative, setup.gas);
    expect_tag(in, "ACCEPTED");
    get_result(in, accepted.diagnostics);
    const auto &d{accepted.diagnostics};
    if (d.time < 0 || d.time > saved.final_time || d.time_step < 0 || d.time_step > d.time || d.cfl != saved.cfl ||
        (d.accepted_steps == 0 ? d.time != 0 || d.time_step != 0 : !(d.time > 0 && d.time_step > 0)) ||
        d.accepted_steps > saved.steps || d.rejected_steps > saved.rejected)
        throw std::runtime_error("Navier-Stokes checkpoint: inconsistent time or lifetime counts.");
    expect_tag(in, "TRANSPORT");
    run.transport = get_transport(in);
    detail::validate_transport_diagnostics(run.transport, d, transport_active);
    expect_tag(in, "LEDGER");
    auto history{get_ledger(in, d)};
    expect_end(in);
    return {std::move(run), history};
}

NavierStokesContinuation initialize(const NavierStokesSetup &destination, ConservativeField field)
{
    AxisymmetricNavierStokesSolver solver{destination, std::move(field)};
    (void)solver.evaluate_step_limit();
    const NavierStokesCheckpointHistory history{.initial = solver.diagnostics().integrals};
    return {std::move(solver), history};
}
} // namespace

unsigned navier_stokes_checkpoint_version(const ViscousTemperatureContract policy)
{
    switch (policy)
    {
    case ViscousTemperatureContract::PositiveTrace:
        return positive_trace_version;
    case ViscousTemperatureContract::ConstantTransport:
        return thermal_evaluation_version;
    }
    throw std::invalid_argument("Navier-Stokes checkpoint: unknown thermal evaluation policy.");
}

double NavierStokesStepTargets::next_target(const double time) const
{
    const auto next{std::ranges::upper_bound(physical_stops, time)};
    return next == physical_stops.end() ? final_time : *next;
}

void NavierStokesCheckpointHistory::record_step(const AxisymmetricNavierStokesSolver &solver)
{
    const auto &d{solver.diagnostics()};
    if (d.accepted_steps == 0 || through_step != d.accepted_steps - 1 || !(d.time_step > 0))
        throw std::invalid_argument("Navier-Stokes checkpoint: record exactly one newly accepted step.");
    const auto &flux{d.boundary_outflow_rate};
    const std::array rates{flux.mass, flux.momentum_x, flux.momentum_r, flux.energy};
    NavierStokesCheckpointHistory next{*this};
    for (std::size_t i = 0; i < rates.size(); ++i)
        next.integrated_outflow.at(i) += static_cast<long double>(d.time_step) * rates.at(i);
    next.integrated_radial_source +=
        static_cast<long double>(d.time_step) * (static_cast<long double>(d.radial_pressure_source_rate) +
                                                 solver.transport_diagnostics().last_step.hoop_source);
    next.through_step = d.accepted_steps;
    validate_history(next, d);
    *this = next;
}

void write_navier_stokes_checkpoint(const std::filesystem::path &path, const AxisymmetricNavierStokesSolver &solver,
                                    const NavierStokesStepTargets targets, const NavierStokesCheckpointHistory &history,
                                    const EulerCheckpointPublication publication)
{
    if (solver.has_integrated_source())
        throw std::invalid_argument(
            "Navier-Stokes checkpoint: a source callback has no supported continuation identity.");
    const auto setup{solver.setup()};
    validate_setup(setup);
    validate_targets(targets);
    const auto &d{solver.diagnostics()};
    if (d.time > targets.final_time)
        throw std::invalid_argument("Navier-Stokes checkpoint: accepted time exceeds the configured final time.");
    validate_history(history, d);
    if (publication != EulerCheckpointPublication::NewFile && publication != EulerCheckpointPublication::Replace)
        throw std::invalid_argument("Navier-Stokes checkpoint: invalid publication policy.");
    auto out{text_stream()};
    const auto version{navier_stokes_checkpoint_version(setup.temperature_contract)};
    put(out, magic, version, formulation);
    if (version == thermal_evaluation_version)
        put(out, "THERMAL_EVALUATION"sv, to_string(setup.temperature_contract));
    put_physics(out, setup, mesh_identity(setup));
    put(out, "NUMERICS"sv);
    put_numerics(out, setup, targets);
    put(out, "FIELD"sv);
    put_field(out, solver.state());
    put(out, "ACCEPTED"sv);
    put_result(out, d);
    put(out, "TRANSPORT"sv);
    put_transport(out, solver.transport_diagnostics());
    put(out, "LEDGER"sv);
    put_integral(out, history.initial);
    for (const auto value : history.integrated_outflow)
        put(out, value);
    put(out, history.integrated_radial_source, history.through_step);
    publish(path, out.view(), publication == EulerCheckpointPublication::Replace);
}

NavierStokesContinuation restart_navier_stokes(const std::filesystem::path &path, const NavierStokesSetup &setup,
                                               const NavierStokesStepTargets targets)
{
    validate_targets(targets);
    auto parsed{read_checkpoint(path, setup, targets)};
    AxisymmetricNavierStokesSolver solver{setup, std::move(parsed.run)};
    (void)solver.evaluate_step_limit();
    return {std::move(solver), parsed.history};
}

NavierStokesContinuation initialize_navier_stokes(const std::filesystem::path &path,
                                                  const NavierStokesSetup &destination)
{
    auto parsed{read_checkpoint(path, destination, std::nullopt)};
    return initialize(destination, std::move(parsed.run.accepted.conservative));
}

NavierStokesContinuation initialize_navier_stokes_from_euler(const std::filesystem::path &path,
                                                             const NavierStokesSetup &destination,
                                                             const EulerBoundaryConditions &source_boundaries)
{
    validate_setup(destination);
    return initialize(destination,
                      read_euler_initial_field(path, {destination.mesh, destination.gas, source_boundaries}));
}
} // namespace cfd
