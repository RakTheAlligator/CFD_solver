#include "EulerCheckpointFormat.hpp"

#include <algorithm>
#include <limits>
#include <utility>

namespace cfd
{
namespace
{
using namespace detail::euler_checkpoint;

std::ostringstream text_stream()
{
    std::ostringstream stream;
    stream.imbue(std::locale::classic());
    stream << std::setprecision(std::numeric_limits<long double>::max_digits10);
    return stream;
}

std::string model_text(const EulerCheckpointModel &model)
{
    std::ostringstream stream;
    stream.imbue(std::locale::classic());
    stream << std::setprecision(std::numeric_limits<double>::max_digits10);
    put(stream, model.gas.gamma(), model.gas.gas_constant());
    stream << mesh_text(model.mesh, model.boundaries.get());
    return stream.str();
}

void put_discretization(std::ostream &out, const detail::EulerSpatialMode mode,
                        const EulerReconstructionLimiterOptions &limiter, const EulerPositivity positivity,
                        const EulerFluxOptions &flux)
{
    if (limiter.method == ReconstructionLimiter::Venkatakrishnan)
        throw std::invalid_argument("Euler checkpoint: experimental Venkatakrishnan is unavailable for continuation.");
    put(out, static_cast<unsigned>(mode), static_cast<unsigned>(limiter.method), static_cast<unsigned>(limiter.bounds),
        limiter.regularization, limiter.reference_length, limiter.reference_density, limiter.reference_speed,
        static_cast<unsigned>(positivity), static_cast<unsigned>(flux.method), static_cast<unsigned>(flux.fallback));
    if (flux.method == EulerNumericalFlux::AusmPlusUp || flux.ausm_plus_up)
        (void)select_euler_flux(flux);
    if (const auto &context{flux.ausm_plus_up})
        put(out, std::string_view{"AUSMPlusUp-Liou-1"}, context->reference_mach, context->pressure_diffusion,
            context->velocity_diffusion);
}

void put_forcing(std::ostream &out, const EulerCheckpointModel &model,
                 const std::span<const EulerIntegralQuantities> sources, const std::string_view context)
{
    if (!sources.empty() && sources.size() != model.mesh.get().cell_count())
        throw std::invalid_argument("Euler checkpoint: additional source cardinality mismatch.");
    (void)detail::sum_additional_sources(sources);
    out << std::quoted(context) << '\n';
    put(out, sources.size());
    for (const auto &q : sources)
        put_integral(out, q);
}

std::string numerics_text(const EulerTransientCheckpointConfiguration &configuration)
{
    auto out{text_stream()};
    const auto &s{configuration.solver};
    put_discretization(out, s.spatial_mode, s.limiter, s.positivity, s.flux);
    put(out, s.cfl, s.maximum_step_attempts, s.maximum_steps, s.maximum_rejected_steps,
        static_cast<unsigned>(s.time_integrator), s.collect_hllc_fallback_points ? 1 : 0);
    put(out, configuration.monitor ? 1 : 0);
    if (configuration.monitor)
    {
        const auto &m{*configuration.monitor};
        put(out, m.reference_density, m.reference_velocity, m.reference_length, m.residual_tolerance,
            m.field_change_tolerance, m.mass_flow_change_tolerance, m.mass_flow_imbalance_tolerance, m.check_interval,
            m.minimum_steps, m.maximum_steps, m.consecutive_checks, m.maximum_time);
    }
    put_forcing(out, configuration.model, configuration.additional_cell_sources, configuration.physical_context);
    if (const auto error{euler_boundary_reconstruction_error(s)}; !error.empty())
        throw std::invalid_argument(std::string{error});
    const auto &wall{s.boundary_reconstruction};
    if (wall.type == EulerBoundaryReconstruction::MeanVariance)
    {
        put(out, euler_mean_variance_identity, wall.patches.size());
        for (const auto &patch : wall.patches)
            out << std::quoted(patch) << '\n';
    }
    return out.str();
}

constexpr std::string_view legacy_local_kind{"LOCAL_STEADY"};
constexpr std::string_view scalar_local_kind{"LOCAL_STEADY_SCALAR_LUSGS"};

std::string_view local_kind(const EulerLocalSteadyMethod method)
{
    switch (method)
    {
    case EulerLocalSteadyMethod::ForwardEulerLocal:
        return legacy_local_kind;
    case EulerLocalSteadyMethod::ScalarLUSGS:
        return scalar_local_kind;
    }
    throw std::invalid_argument("Euler checkpoint: unknown local pseudo-time method.");
}

std::string numerics_text(const EulerLocalCheckpointConfiguration &configuration)
{
    auto out{text_stream()};
    const auto &s{configuration.solver};
    put_discretization(out, s.spatial_mode, s.limiter, s.positivity, s.flux);
    put(out, s.cfl, s.maximum_iterations, s.maximum_step_attempts, s.maximum_rejected_attempts, s.check_interval,
        s.minimum_iterations, s.consecutive_checks, s.reference_density, s.reference_velocity, s.reference_length,
        s.residual_tolerance, s.residual_reduction, s.field_change_tolerance, s.flow_change_tolerance,
        s.balance_tolerance, s.maximum_residual_growth, s.stagnation_checks, s.stagnation_windows,
        s.minimum_residual_progress);
    put_forcing(out, configuration.model, configuration.additional_cell_sources, configuration.physical_context);
    put(out, configuration.cell_regions.size());
    for (const auto region : configuration.cell_regions)
        put(out, region);
    const auto &smoothing{s.residual_smoothing};
    validate_euler_residual_smoothing(smoothing);
    if (smoothing.method == EulerResidualSmoothing::ImplicitJacobi)
        put(out, std::string_view{"IRS-Jacobi-1"}, smoothing.coefficient, smoothing.sweeps);
    if (s.method == EulerLocalSteadyMethod::ScalarLUSGS)
        put(out, std::string_view{"ScalarLUSGS-RusanovFrozen-1"});
    return out.str();
}

void header(std::ostream &out, const std::string_view mode, const std::string_view model,
            const std::string_view numerics)
{
    out << "CFD_EULER_CHECKPOINT 2\n"
        << mode << '\n'
        << model.size() << '\n'
        << model << numerics.size() << '\n'
        << numerics;
}

unsigned file_version(std::istream &in)
{
    std::string magic;
    if (!(in >> magic) || magic != "CFD_EULER_CHECKPOINT")
        throw std::runtime_error("Euler checkpoint: invalid magic.");
    unsigned version{};
    get(in, version);
    if (version != 1 && version != 2)
        throw std::runtime_error("Euler checkpoint: unknown version.");
    return version;
}

std::streamsize block_length(std::istream &in)
{
    std::streamsize size{};
    get(in, size);
    if (size < 0 || in.get() != '\n')
        throw std::runtime_error("Euler checkpoint: invalid metadata length.");
    return size;
}

void expect_block(std::istream &in, const std::string_view expected, const char *description)
{
    const auto size{block_length(in)};
    if (static_cast<std::uintmax_t>(size) != expected.size())
        throw std::runtime_error(description);
    std::string saved(static_cast<std::size_t>(size), '\0');
    in.read(saved.data(), size);
    if (!in || saved != expected)
        throw std::runtime_error(description);
}

void expect_end(std::istream &in)
{
    in >> std::ws;
    if (!in.eof())
        throw std::runtime_error("Euler checkpoint: unexpected trailing data.");
}

long double byte_budget(const EulerCheckpointModel &model, const std::size_t mesh_bytes,
                        const std::size_t numerics_bytes)
{
    return static_cast<long double>(mesh_bytes) + static_cast<long double>(numerics_bytes) +
           static_cast<long double>(model.mesh.get().cell_count()) * 4096 + 1048576;
}

std::istringstream open_exact(const std::filesystem::path &path, const EulerCheckpointModel &model,
                              const std::string_view kind, const std::string_view numerics)
{
    const auto physical{model_text(model)};
    auto bytes{read_payload(path, byte_budget(model, physical.size(), numerics.size()))};
    std::istringstream in{std::move(bytes)};
    in.imbue(std::locale::classic());
    if (file_version(in) != 2)
        throw std::runtime_error(
            "Euler checkpoint: version 1 requires its legacy exact-restart API or explicit initialization.");
    std::string type;
    if (!(in >> type) || type != kind)
        throw std::runtime_error("Euler checkpoint: incompatible solver kind.");
    expect_block(in, physical, "Euler checkpoint: incompatible mesh/EOS/BC identity.");
    expect_block(in, numerics, "Euler checkpoint: incompatible numerical settings, sources, regions or monitor.");
    return in;
}

template <typename Enum> Enum get_enum(std::istream &in, const Enum maximum)
{
    unsigned value{};
    get(in, value);
    if (value > static_cast<unsigned>(maximum))
        throw std::runtime_error("Euler checkpoint: unknown enumerator.");
    return static_cast<Enum>(value);
}

bool get_flag(std::istream &in)
{
    unsigned flag{};
    get(in, flag);
    if (flag > 1)
        throw std::runtime_error("Euler checkpoint: invalid flag.");
    return flag != 0;
}

template <typename T> void get_values(std::istream &in, T &values)
{
    for (auto &value : values)
        get(in, value);
}

void put_positivity(std::ostream &out, const EulerPositivityDiagnostics &p)
{
    put(out, p.corrected_cells, p.invalid_face_traces, p.invalid_source_traces, p.root_searches, p.minimum_coefficient);
}

void get_positivity(std::istream &in, EulerPositivityDiagnostics &p)
{
    get(in, p.corrected_cells);
    get(in, p.invalid_face_traces);
    get(in, p.invalid_source_traces);
    get(in, p.root_searches);
    get(in, p.minimum_coefficient);
}

void put_transient_extras(std::ostream &out, const AxisymmetricEulerResult &d)
{
    put_positivity(out, d.positivity);
    for (const auto count : d.hllc_fallback.count)
        put(out, count);
}

void get_transient_extras(std::istream &in, AxisymmetricEulerResult &d)
{
    get_positivity(in, d.positivity);
    get_values(in, d.hllc_fallback.count);
}

void validate_observation(const EulerSteadyRestartState &observation, const CaloricallyPerfectGas &gas)
{
    for (Index cell = 0; cell < observation.previous.size(); ++cell)
        (void)gas.evaluate(observation.previous.state(cell));
    const auto &last{observation.last.temporal};
    if (!(last.positivity.minimum_coefficient >= 0 && last.positivity.minimum_coefficient <= 1))
        throw std::invalid_argument("Euler checkpoint: invalid observed positivity coefficient.");
    auto out{text_stream()};
    put_result(out, last);
    std::istringstream in{out.str()};
    AxisymmetricEulerResult verified;
    get_result(in, verified);
}

void put_history_extras(std::ostream &out, const EulerCheckpointHistory &history)
{
    for (const auto rate : history.integrated_additional)
        put(out, rate);
    put_positivity(out, history.cumulative_positivity);
    for (const auto count : history.cumulative_hllc_fallback.count)
        put(out, count);
}

void get_history_extras(std::istream &in, EulerCheckpointHistory &history)
{
    get_values(in, history.integrated_additional);
    get_positivity(in, history.cumulative_positivity);
    get_values(in, history.cumulative_hllc_fallback.count);
    if (!(history.cumulative_positivity.minimum_coefficient >= 0 &&
          history.cumulative_positivity.minimum_coefficient <= 1))
        throw std::runtime_error("Euler checkpoint: invalid cumulative positivity coefficient.");
}

template <typename Result> auto local_arrays(Result &d)
{
    return std::array{&d.absolute_residual,   &d.normalized_residual, &d.maximum_cell_residual, &d.field_change,
                      &d.maximum_cell_change, &d.residual_reduction,  &d.stationary_balance};
}

void put_local_result(std::ostream &out, const EulerLocalSteadyResult &d)
{
    put(out, d.iteration, d.observation_iteration, d.rejected_attempts, d.minimum_local_step, d.maximum_local_step,
        d.step_scale, d.minimum_density, d.minimum_pressure);
    put_integral(out, d.integrals);
    for (const auto *array : local_arrays(d))
        for (const auto value : *array)
            put(out, value);
    put_integral(out, d.boundary_outflow_rate);
    put(out, d.radial_pressure_source_rate, d.mass_flow_in, d.mass_flow_out, d.mass_flow_relative_imbalance,
        d.flow_change, static_cast<unsigned>(d.status), static_cast<unsigned>(d.failure));
    put_positivity(out, d.positivity);
}

void get_local_result(std::istream &in, EulerLocalSteadyResult &d)
{
    get(in, d.iteration);
    get(in, d.observation_iteration);
    get(in, d.rejected_attempts);
    get(in, d.minimum_local_step);
    get(in, d.maximum_local_step);
    get(in, d.step_scale);
    get(in, d.minimum_density);
    get(in, d.minimum_pressure);
    get_integral(in, d.integrals);
    for (auto *array : local_arrays(d))
        get_values(in, *array);
    get_integral(in, d.boundary_outflow_rate);
    get(in, d.radial_pressure_source_rate);
    get(in, d.mass_flow_in);
    get(in, d.mass_flow_out);
    get(in, d.mass_flow_relative_imbalance);
    get(in, d.flow_change);
    d.status = get_enum(in, EulerLocalSteadyStatus::NumericalFailure);
    d.failure = get_enum(in, EulerLocalSteadyFailure::AusmPlusUpModel);
    get_positivity(in, d.positivity);
}

void put_local_state(std::ostream &out, const EulerLocalSteadyRestartState &snapshot)
{
    put_field(out, snapshot.conservative);
    put_field(out, snapshot.previous_observation);
    put_local_result(out, snapshot.diagnostics);
    const auto &m{snapshot.monitor};
    put(out, m.observed ? 1 : 0, m.have_reference_window ? 1 : 0, m.stable_checks, m.window_checks,
        m.unproductive_windows);
    for (const auto &group : {m.initial_residual, m.window_peaks, m.reference_window_peaks})
        for (const auto value : group)
            put(out, value);
    put(out, snapshot.local_steps.size());
    for (const auto dt : snapshot.local_steps)
        put(out, dt);
    put(out, snapshot.regions.size());
    for (const auto &r : snapshot.regions)
    {
        put(out, r.region, r.volume);
        for (const auto &group : {r.absolute_residual, r.normalized_residual, r.maximum_cell_residual})
            for (const auto q : group)
                put(out, q);
    }
    out << std::quoted(snapshot.failure_message) << '\n';
    put(out, snapshot.additional_source_count);
}

EulerLocalSteadyRestartState get_local_state(std::istream &in, const EulerCheckpointModel &model)
{
    const auto size{model.mesh.get().cell_count()};
    EulerLocalSteadyRestartState snapshot{ConservativeField{size}, ConservativeField{size}, {}, {}, {}, {}, {}, 0};
    get_field(in, snapshot.conservative, model.gas);
    get_field(in, snapshot.previous_observation, model.gas);
    get_local_result(in, snapshot.diagnostics);
    auto &m{snapshot.monitor};
    m.observed = get_flag(in);
    m.have_reference_window = get_flag(in);
    get(in, m.stable_checks);
    get(in, m.window_checks);
    get(in, m.unproductive_windows);
    get_values(in, m.initial_residual);
    get_values(in, m.window_peaks);
    get_values(in, m.reference_window_peaks);
    Index count{};
    get(in, count);
    if (count != size)
        throw std::runtime_error("Euler checkpoint: incompatible local-step count.");
    snapshot.local_steps.resize(size);
    get_values(in, snapshot.local_steps);
    get(in, count);
    if (count > size || count == 0)
        throw std::runtime_error("Euler checkpoint: incompatible region count.");
    snapshot.regions.resize(count);
    for (auto &r : snapshot.regions)
    {
        get(in, r.region);
        get(in, r.volume);
        get_values(in, r.absolute_residual);
        get_values(in, r.normalized_residual);
        get_values(in, r.maximum_cell_residual);
    }
    if (!(in >> std::quoted(snapshot.failure_message)) || snapshot.failure_message.size() > 4096)
        throw std::runtime_error("Euler checkpoint: invalid failure message.");
    get(in, snapshot.additional_source_count);
    return snapshot;
}

void validate(const EulerLocalCheckpointConfiguration &configuration, const EulerLocalSteadyRestartState &snapshot)
{
    const auto &model{configuration.model};
    const AxisymmetricEulerSteadySolver solver{model.mesh,
                                               snapshot,
                                               model.gas,
                                               model.boundaries.get(),
                                               configuration.solver,
                                               configuration.cell_regions,
                                               configuration.additional_cell_sources};
    if (snapshot.failure_message.size() > 4096)
        throw std::invalid_argument("Euler checkpoint: invalid failure message.");
}

void validate(const EulerTransientCheckpointConfiguration &configuration, const EulerTransientCheckpoint &snapshot)
{
    const auto &model{configuration.model};
    AxisymmetricEulerSolver solver{model.mesh,
                                   snapshot.solver,
                                   model.gas,
                                   model.boundaries.get(),
                                   configuration.solver,
                                   configuration.additional_cell_sources};
    if (configuration.monitor.has_value() != snapshot.monitor.has_value())
        throw std::invalid_argument("Euler checkpoint: monitor configuration/state mismatch.");
    if (configuration.monitor && snapshot.monitor)
    {
        validate_observation(*snapshot.monitor, model.gas);
        validate_monitor(solver, *configuration.monitor, *snapshot.monitor);
    }
    if (snapshot.history)
    {
        // Only the small diagnostic ledger is round-tripped here.
        auto out{text_stream()};
        put_history(out, *snapshot.history);
        put_history_extras(out, *snapshot.history);
        std::istringstream in{out.str()};
        EulerCheckpointHistory verified;
        get_history(in, verified, snapshot.solver.diagnostics.time);
        get_history_extras(in, verified);
    }
}

bool replace(const EulerCheckpointPublication value)
{
    switch (value)
    {
    case EulerCheckpointPublication::NewFile:
        return false;
    case EulerCheckpointPublication::Replace:
        return true;
    }
    throw std::invalid_argument("Euler checkpoint: invalid publication policy.");
}

ConservativeField seed_version_one(std::istream &in, const EulerCheckpointModel &model, const std::string_view mesh)
{
    const auto length{block_length(in)};
    if (static_cast<long double>(length) > static_cast<long double>(mesh.size()) + 1048576)
        throw std::runtime_error("Euler checkpoint: implausible legacy metadata length.");
    std::string metadata(static_cast<std::size_t>(length), '\0');
    in.read(metadata.data(), length);
    if (!in)
        throw std::runtime_error("Euler checkpoint: truncated legacy metadata.");
    std::istringstream prefix{std::move(metadata)};
    prefix.imbue(std::locale::classic());
    double gamma{}, gas_constant{};
    get(prefix, gamma);
    get(prefix, gas_constant);
    prefix.ignore(std::numeric_limits<std::streamsize>::max(), '\n'); // Legacy solver options.
    prefix.ignore(std::numeric_limits<std::streamsize>::max(), '\n'); // Legacy monitor options.
    std::string context;
    if (!(prefix >> std::quoted(context)) || prefix.get() != '\n' || gamma != model.gas.gamma() ||
        gas_constant != model.gas.gas_constant() ||
        prefix.view().substr(static_cast<std::size_t>(prefix.tellg())) != mesh)
        throw std::runtime_error("Euler checkpoint: incompatible legacy mesh/EOS/BC identity.");
    AxisymmetricEulerResult ignored;
    get_result(in, ignored);
    ConservativeField field{model.mesh.get().cell_count()};
    get_field(in, field, model.gas);
    return field;
}

} // namespace

void write_euler_checkpoint(const std::filesystem::path &path, const EulerLocalCheckpointConfiguration &configuration,
                            const EulerLocalSteadyRestartState &snapshot, const EulerCheckpointPublication policy)
{
    validate(configuration, snapshot);
    auto out{text_stream()};
    header(out, local_kind(configuration.solver.method), model_text(configuration.model), numerics_text(configuration));
    put_local_state(out, snapshot);
    if (const auto &hllc = snapshot.diagnostics.hllc)
    {
        put(out, hllc->evaluations, hllc->model_rejections, hllc->assemblies);
        for (const auto count : hllc->fallback.count)
            put(out, count);
    }
    if (const auto &history = snapshot.scalar_lusgs)
        put(out, history->assemblies, history->failed_directions, history->accepted_assembly_ready ? 1 : 0);
    publish(path, out.view(), replace(policy));
}

EulerLocalSteadyRestartState read_euler_checkpoint(const std::filesystem::path &path,
                                                   const EulerLocalCheckpointConfiguration &configuration)
{
    const auto &options{configuration.solver};
    auto in{open_exact(path, configuration.model, local_kind(options.method), numerics_text(configuration))};
    auto snapshot{get_local_state(in, configuration.model)};
    snapshot.method = options.method;
    snapshot.flux = options.flux;
    if (snapshot.flux.method == EulerNumericalFlux::Hllc)
    {
        auto &hllc{snapshot.diagnostics.hllc.emplace()};
        get(in, hllc.evaluations);
        get(in, hllc.model_rejections);
        get(in, hllc.assemblies);
        get_values(in, hllc.fallback.count);
    }
    if (options.method == EulerLocalSteadyMethod::ScalarLUSGS)
    {
        EulerScalarLuSgsContinuation history;
        get(in, history.assemblies);
        get(in, history.failed_directions);
        history.accepted_assembly_ready = get_flag(in);
        history.pseudo_time = {options.cfl, options.maximum_iterations, options.maximum_step_attempts,
                               options.maximum_rejected_attempts};
        snapshot.scalar_lusgs = history;
    }
    expect_end(in);
    snapshot.residual_smoothing = configuration.solver.residual_smoothing;
    validate(configuration, snapshot);
    return snapshot;
}

void write_euler_checkpoint(const std::filesystem::path &path,
                            const EulerTransientCheckpointConfiguration &configuration,
                            const EulerTransientCheckpoint &snapshot, const EulerCheckpointPublication policy)
{
    validate(configuration, snapshot);
    auto out{text_stream()};
    header(out, "TRANSIENT", model_text(configuration.model), numerics_text(configuration));
    const auto &s{snapshot.solver};
    put_field(out, s.conservative);
    put_result(out, s.diagnostics);
    put_transient_extras(out, s.diagnostics);
    put(out, s.additional_source_count, s.first_stage_fallback_count, s.fallback_points.size());
    for (const auto &point : s.fallback_points)
        put(out, point.face, point.point, static_cast<unsigned>(point.reason));
    put(out, snapshot.monitor ? 1 : 0, snapshot.history ? 1 : 0);
    if (snapshot.monitor)
    {
        put_monitor(out, *snapshot.monitor);
        put_transient_extras(out, snapshot.monitor->last.temporal);
    }
    if (snapshot.history)
    {
        put_history(out, *snapshot.history);
        put_history_extras(out, *snapshot.history);
    }
    publish(path, out.view(), replace(policy));
}

EulerTransientCheckpoint read_euler_checkpoint(const std::filesystem::path &path,
                                               const EulerTransientCheckpointConfiguration &configuration)
{
    const auto &model{configuration.model};
    auto in{open_exact(path, model, "TRANSIENT", numerics_text(configuration))};
    EulerTransientCheckpoint snapshot{{ConservativeField{model.mesh.get().cell_count()}, {}}};
    auto &s{snapshot.solver};
    s.flux = configuration.solver.flux;
    s.boundary_reconstruction = configuration.solver.boundary_reconstruction;
    get_field(in, s.conservative, model.gas);
    get_result(in, s.diagnostics);
    get_transient_extras(in, s.diagnostics);
    get(in, s.additional_source_count);
    get(in, s.first_stage_fallback_count);
    Index count{};
    get(in, count);
    if (static_cast<long double>(count) > 4.L * model.mesh.get().face_count() ||
        (count != 0 && !configuration.solver.collect_hllc_fallback_points))
        throw std::runtime_error("Euler checkpoint: invalid fallback point count.");
    s.fallback_points.resize(count);
    for (auto &point : s.fallback_points)
    {
        get(in, point.face);
        get(in, point.point);
        point.reason = get_enum(in, EulerHllcFailure::Representation);
        // The exact numerical identity fixes the only possible rescue flux.
        if (s.flux.fallback == EulerHllcFallback::Hlle)
            point.flux = EulerNumericalFlux::Hlle;
    }
    const bool monitor{get_flag(in)}, history{get_flag(in)};
    if (monitor)
    {
        snapshot.monitor.emplace(
            EulerSteadyRestartState{ConservativeField{model.mesh.get().cell_count()}, {}, 0, false});
        get_monitor(in, *snapshot.monitor, model.gas);
        get_transient_extras(in, snapshot.monitor->last.temporal);
    }
    if (history)
    {
        snapshot.history.emplace();
        get_history(in, *snapshot.history, s.diagnostics.time);
        get_history_extras(in, *snapshot.history);
    }
    expect_end(in);
    validate(configuration, snapshot);
    return snapshot;
}

ConservativeField read_euler_initial_field(const std::filesystem::path &path, const EulerCheckpointModel &model)
{
    const auto mesh{mesh_text(model.mesh, model.boundaries.get())};
    auto bytes{read_payload(path, byte_budget(model, mesh.size(), 0))};
    std::istringstream in{std::move(bytes)};
    in.imbue(std::locale::classic());
    if (file_version(in) == 1)
        return seed_version_one(in, model, mesh);

    std::string kind;
    if (!(in >> kind) || (kind != legacy_local_kind && kind != scalar_local_kind && kind != "TRANSIENT"))
        throw std::runtime_error("Euler checkpoint: unknown solver kind.");
    expect_block(in, model_text(model), "Euler checkpoint: incompatible mesh/EOS/BC identity.");
    in.ignore(block_length(in)); // This operation intentionally replaces the stored numerical choices.
    if (!in)
        throw std::runtime_error("Euler checkpoint: truncated numerical settings.");
    ConservativeField field{model.mesh.get().cell_count()};
    get_field(in, field, model.gas);
    return field;
}
} // namespace cfd
