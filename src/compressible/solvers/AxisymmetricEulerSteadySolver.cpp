#include "cfd/compressible/solvers/AxisymmetricEulerSteadySolver.hpp"
#include "cfd/compressible/boundary/EulerCharacteristicBoundaryFlux.hpp"
#include "cfd/compressible/pseudo_time/detail/EulerScalarLuSgs.hpp"
#include "cfd/mesh/Mesh.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <utility>

namespace cfd
{
namespace
{
using Clock = std::chrono::steady_clock;

double checked(const long double value)
{
    if (!std::isfinite(value) || std::abs(value) > std::numeric_limits<double>::max())
        throw std::runtime_error("Euler local steady arithmetic is not finite/representable.");
    return static_cast<double>(value);
}

void validate(const EulerLocalSteadyOptions &o, const double maximum_cfl)
{
    validate_euler_residual_smoothing(o.residual_smoothing);
    for (const double value :
         {o.maximum_wall_seconds, o.reference_density, o.reference_velocity, o.reference_length, o.residual_tolerance,
          o.field_change_tolerance, o.flow_change_tolerance, o.balance_tolerance})
        if (!std::isfinite(value) || !(value > 0.0))
            throw std::invalid_argument(
                "Euler local steady scales, tolerances and wall limit must be finite positive.");
    if (!std::isfinite(o.cfl) || !(o.cfl > 0.0 && o.cfl <= maximum_cfl) || !std::isfinite(o.residual_reduction) ||
        !(o.residual_reduction > 0.0 && o.residual_reduction <= 1.0) || !std::isfinite(o.minimum_residual_progress) ||
        !(o.minimum_residual_progress > 0.0 && o.minimum_residual_progress < 1.0) ||
        !std::isfinite(o.maximum_residual_growth) || !(o.maximum_residual_growth > 1.0))
        throw std::invalid_argument("Euler local steady CFL/reduction/progress/growth is invalid.");
    if (o.maximum_iterations == 0 || o.maximum_step_attempts == 0 || o.maximum_rejected_attempts == 0 ||
        o.check_interval == 0 || o.minimum_iterations == 0 || o.minimum_iterations > o.maximum_iterations ||
        o.consecutive_checks == 0 || o.stagnation_checks == 0 || o.stagnation_windows == 0)
        throw std::invalid_argument("Euler local steady iteration/attempt/check limits must be positive and ordered.");
}

std::array<double, 4> components(const ConservativeState &u)
{
    return {u.density, u.momentum_x, u.momentum_r, u.total_energy_density};
}

bool nonnegative(const std::span<const double> values)
{
    return std::ranges::all_of(values, [](const double q) { return std::isfinite(q) && q >= 0; });
}

EulerLocalSteadyPseudoTimeIdentity pseudo_time_identity(const EulerLocalSteadyOptions &options)
{
    return {options.cfl, options.maximum_iterations, options.maximum_step_attempts, options.maximum_rejected_attempts};
}

detail::EulerSpatialMode steady_spatial_mode(const EulerLocalSteadyOptions &options, const bool verification)
{
    if (options.flux.method == EulerNumericalFlux::AusmPlusUp)
    {
        if (!verification && options.method != EulerLocalSteadyMethod::ForwardEulerLocal)
            throw std::invalid_argument(
                "Local steady AUSM+-up requires ForwardEulerLocal; ScalarLUSGS requires Rusanov.");
        if (options.residual_smoothing.method != EulerResidualSmoothing::None)
            throw std::invalid_argument("Stationary AUSM+-up requires residual smoothing None.");
    }
    if (options.flux.method == EulerNumericalFlux::Slau2)
    {
        if (!verification && options.method != EulerLocalSteadyMethod::ForwardEulerLocal)
            throw std::invalid_argument("Local steady SLAU2 requires ForwardEulerLocal; ScalarLUSGS requires Rusanov.");
        if (options.residual_smoothing.method != EulerResidualSmoothing::None)
            throw std::invalid_argument("Local steady SLAU2 requires residual smoothing None.");
    }
    if (options.flux.fallback == EulerHllcFallback::Hlle && !verification)
        throw std::invalid_argument("Stationary HLLC with HLLE fallback is available only in verification pilots.");
    using Mode = detail::EulerSpatialMode;
    if (options.spatial_mode != Mode::Constant && options.spatial_mode != Mode::Linear &&
        options.spatial_mode != Mode::PolynomialParity)
        throw std::invalid_argument(
            "Local steady Euler supports constant, linear and polynomial parity reconstruction.");
    if (options.flux.method == EulerNumericalFlux::Hllc)
    {
        if (!verification && options.method != EulerLocalSteadyMethod::ForwardEulerLocal)
            throw std::invalid_argument("Local steady HLLC requires ForwardEulerLocal; ScalarLUSGS requires Rusanov.");
        if (options.residual_smoothing.method != EulerResidualSmoothing::None)
            throw std::invalid_argument("Local steady HLLC requires residual smoothing None.");
    }
    if (options.flux.method == EulerNumericalFlux::Hlle)
    {
        if (!verification && options.method != EulerLocalSteadyMethod::ForwardEulerLocal)
            throw std::invalid_argument("Local steady HLLE requires ForwardEulerLocal; ScalarLUSGS requires Rusanov.");
        if (options.residual_smoothing.method != EulerResidualSmoothing::None)
            throw std::invalid_argument("Local steady HLLE requires residual smoothing None.");
    }
    return options.spatial_mode;
}
} // namespace

double maximum_local_steady_cfl(const EulerLocalSteadyMethod method)
{
    switch (method)
    {
    case EulerLocalSteadyMethod::ForwardEulerLocal:
        return 1.0;
    case EulerLocalSteadyMethod::ScalarLUSGS:
        return 64.0;
    }
    throw std::invalid_argument("Unknown Euler local steady method.");
}

const char *to_string(const EulerLocalSteadyMethod method) noexcept
{
    switch (method)
    {
    case EulerLocalSteadyMethod::ForwardEulerLocal:
        return "ForwardEulerLocal";
    case EulerLocalSteadyMethod::ScalarLUSGS:
        return "ScalarLUSGS";
    }
    return "UNKNOWN";
}

AxisymmetricEulerSteadySolver::~AxisymmetricEulerSteadySolver() = default;

const char *to_string(const EulerLocalSteadyStatus status) noexcept
{
    switch (status)
    {
    case EulerLocalSteadyStatus::Running:
        return "RUNNING";
    case EulerLocalSteadyStatus::Converged:
        return "CONVERGED";
    case EulerLocalSteadyStatus::MaximumIterations:
        return "MAX_ITERATIONS";
    case EulerLocalSteadyStatus::WallLimit:
        return "WALL_LIMIT";
    case EulerLocalSteadyStatus::Stagnated:
        return "STAGNATED";
    case EulerLocalSteadyStatus::Diverged:
        return "DIVERGED";
    case EulerLocalSteadyStatus::NumericalFailure:
        return "NUMERICAL_FAILURE";
    }
    return "UNKNOWN";
}

const char *to_string(const EulerLocalSteadyFailure failure) noexcept
{
    switch (failure)
    {
    case EulerLocalSteadyFailure::None:
        return "NONE";
    case EulerLocalSteadyFailure::CandidateMean:
        return "CANDIDATE_MEAN";
    case EulerLocalSteadyFailure::Reconstruction:
        return "RECONSTRUCTION";
    case EulerLocalSteadyFailure::Boundary:
        return "BOUNDARY";
    case EulerLocalSteadyFailure::HllcModel:
        return "HLLC_MODEL";
    case EulerLocalSteadyFailure::HlleModel:
        return "HLLE_MODEL";
    case EulerLocalSteadyFailure::Slau2Model:
        return "SLAU2_MODEL";
    case EulerLocalSteadyFailure::AusmPlusUpModel:
        return "AUSM_PLUS_UP_MODEL";
    case EulerLocalSteadyFailure::Arithmetic:
        return "ARITHMETIC";
    }
    return "UNKNOWN";
}

AxisymmetricEulerSteadySolver::AxisymmetricEulerSteadySolver(BorrowedMesh mesh_ref, const ConservativeField &initial,
                                                             CaloricallyPerfectGas gas,
                                                             EulerBoundaryConditions conditions,
                                                             EulerLocalSteadyOptions options,
                                                             const std::span<const Index> cell_regions,
                                                             const std::span<const EulerIntegralQuantities> sources)
    : AxisymmetricEulerSteadySolver(mesh_ref, initial, gas, std::move(conditions), options, cell_regions, sources, {},
                                    maximum_local_steady_cfl(options.method), false)
{
}

AxisymmetricEulerSteadySolver::AxisymmetricEulerSteadySolver(
    BorrowedMesh mesh_ref, const ConservativeField &initial, CaloricallyPerfectGas gas,
    EulerBoundaryConditions conditions, EulerLocalSteadyOptions options, const std::span<const Index> cell_regions,
    const std::span<const EulerIntegralQuantities> sources, std::optional<ExperimentalDirection> experimental_direction,
    const double maximum_cfl, const bool verification, const bool profile_interior_flux)
    : spatial_(mesh_ref, gas, std::move(conditions), steady_spatial_mode(options, verification),
               EulerStencilExtent::Automatic, options.limiter, options.positivity, options.flux,
               verification && options.flux.fallback != EulerHllcFallback::Reject),
      states_{ConservativeField{initial}, ConservativeField{mesh_ref.get().cell_count()}},
      profile_interior_flux_(profile_interior_flux), experimental_direction_(std::move(experimental_direction)),
      options_(options), previous_(initial), local_steps_(mesh_ref.get().cell_count()),
      region_index_(mesh_ref.get().cell_count())
{
    const Mesh &mesh{mesh_ref.get()};
    validate(options_, maximum_cfl);
    const auto &smoothing{options_.residual_smoothing};
    const bool hllc{options_.flux.method == EulerNumericalFlux::Hllc};
    const bool hlle{options_.flux.method == EulerNumericalFlux::Hlle};
    const bool slau2{options_.flux.method == EulerNumericalFlux::Slau2};
    const bool ausm{options_.flux.method == EulerNumericalFlux::AusmPlusUp};
    const bool scalar{options_.method == EulerLocalSteadyMethod::ScalarLUSGS};
    if (hllc)
    {
        hllc_points_per_assembly_ = spatial_.interior_flux_point_count();
        if (hllc_points_per_assembly_ != 0 &&
            options_.maximum_iterations > std::numeric_limits<Index>::max() / hllc_points_per_assembly_)
            throw std::invalid_argument("Local steady HLLC evaluation counters would overflow.");
        result_.hllc.emplace();
    }
    if (scalar && experimental_direction_)
        throw std::invalid_argument("ScalarLUSGS cannot be combined with a verification direction.");
    if ((scalar || experimental_direction_) && smoothing.method != EulerResidualSmoothing::None)
        throw std::invalid_argument("ScalarLUSGS and verification updates cannot use residual smoothing.");
    if (scalar)
        scalar_lusgs_ = std::make_unique<detail::EulerScalarLuSgs>(geometry(), spatial_.boundaries(), gas,
                                                                   options_.collect_timings);
    if (scalar || experimental_direction_ || hllc || hlle || slau2 || ausm)
    {
        if (scalar || (experimental_direction_ && *experimental_direction_))
            implicit_increment_.resize(mesh.cell_count());
        proposed_steps_.resize(mesh.cell_count());
    }
    if (smoothing.method == EulerResidualSmoothing::ImplicitJacobi && smoothing.coefficient != 0.0)
        smoothing_.emplace(mesh, geometry().cell_volumes(), smoothing);
    if (options_.spatial_mode == detail::EulerSpatialMode::Constant && !experimental_direction_ && !scalar_lusgs_ &&
        !hllc && !hlle && !slau2 && !ausm)
    {
        for (Index face = 0; face < mesh.face_count(); ++face)
            if (mesh.face_adjacencies()[face].is_boundary() && spatial_.face_areas()[face] > 0.0)
                boundary_faces_.push_back(face);
    }
    else
    {
        alternate_assembly_.emplace(mesh.cell_count());
        if (hllc)
            spatial_.reserve_fallback_points(*alternate_assembly_, hllc_points_per_assembly_);
    }
    if (!sources.empty())
    {
        if (sources.size() != mesh.cell_count())
            throw std::invalid_argument("Euler additional sources must match Mesh cells.");
        additional_source_rate_ = detail::sum_additional_sources(sources);
        additional_cell_sources_.assign(sources.begin(), sources.end());
    }
    if (!cell_regions.empty() && cell_regions.size() != mesh.cell_count())
        throw std::invalid_argument("Euler local steady region cardinality must match cells.");
    std::vector<Index> labels;
    if (cell_regions.empty())
        labels.push_back(0);
    else
    {
        labels.assign(cell_regions.begin(), cell_regions.end());
        std::ranges::sort(labels);
        labels.erase(std::unique(labels.begin(), labels.end()), labels.end());
    }
    regions_.resize(labels.size());
    region_sums_.resize(labels.size());
    region_volumes_.resize(labels.size());
    for (Index r = 0; r < labels.size(); ++r)
        regions_[r].region = labels[r];
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const Index label{cell_regions.empty() ? 0 : cell_regions[cell]};
        const auto region{static_cast<Index>(std::lower_bound(labels.begin(), labels.end(), label) - labels.begin())};
        region_index_[cell] = region;
        const double v{geometry().cell_volumes()[cell]};
        region_volumes_[region] += v;
        volume_ += v;
    }
    const long double rho{options_.reference_density}, u{options_.reference_velocity},
        length{options_.reference_length};
    field_scales_ = {rho, rho * u, rho * u, rho * u * u};
    reference_time_ = length / u;
    flow_scale_ = rho * u * length * length;
    for (Index r = 0; r < regions_.size(); ++r)
    {
        regions_[r].volume = checked(region_volumes_[r]);
        for (const auto q : field_scales_)
            if (!std::isfinite(region_volumes_[r] * q / reference_time_) ||
                !(region_volumes_[r] * q / reference_time_ > 0) || !std::isfinite(q * u * length * length) ||
                !(q * u * length * length > 0))
                throw std::invalid_argument("Euler local steady normalization is not representable.");
    }
    if (!std::isfinite(volume_) || !(volume_ > 0) || !std::isfinite(flow_scale_) || !(flow_scale_ > 0))
        throw std::invalid_argument("Euler local steady volume/flow scale is invalid.");
    const auto summary{spatial_.summarize(state())};
    result_.integrals = summary.integrals;
    result_.minimum_density = summary.minimum_density;
    result_.minimum_pressure = summary.minimum_pressure;
}

EulerLocalSteadyRestartState AxisymmetricEulerSteadySolver::restart_state() const
{
    if (experimental_direction_ || options_.flux.fallback == EulerHllcFallback::Hlle ||
        (scalar_lusgs_ && options_.flux.method != EulerNumericalFlux::Rusanov))
        throw std::logic_error("Experimental steady updates do not support exact continuation.");
    return {ConservativeField{state()},
            previous_,
            result_,
            monitor_.restart_state(),
            local_steps_,
            regions_,
            failure_,
            additional_cell_sources_.size(),
            options_.residual_smoothing,
            options_.method,
            scalar_lusgs_history(),
            options_.flux};
}

AxisymmetricEulerSteadySolver::AxisymmetricEulerSteadySolver(
    BorrowedMesh mesh, const EulerLocalSteadyRestartState &restart, CaloricallyPerfectGas gas,
    EulerBoundaryConditions conditions, EulerLocalSteadyOptions options, const std::span<const Index> cell_regions,
    const std::span<const EulerIntegralQuantities> additional_cell_sources)
    : AxisymmetricEulerSteadySolver(mesh, restart.conservative, gas, std::move(conditions), options, cell_regions,
                                    additional_cell_sources)
{
    if (options_.method != restart.method || static_cast<bool>(scalar_lusgs_) != restart.scalar_lusgs.has_value())
        throw std::invalid_argument("Local Euler restart has an incompatible pseudo-time method.");
    if (options_.flux != restart.flux)
        throw std::invalid_argument("Local Euler restart has incompatible flux or fallback policy or flux parameters.");
    const auto &smoothing{options_.residual_smoothing};
    if (smoothing.method != restart.residual_smoothing.method ||
        (smoothing.method != EulerResidualSmoothing::None && smoothing != restart.residual_smoothing))
        throw std::invalid_argument("Local Euler restart has incompatible residual smoothing options.");
    const auto &d{restart.diagnostics};
    if (restart.previous_observation.size() != state().size() || restart.local_steps.size() != state().size() ||
        restart.regions.size() != regions_.size() || restart.additional_source_count != additional_cell_sources.size())
        throw std::invalid_argument("Local Euler restart cardinality mismatch.");
    const bool valid_failure{
        d.failure <= EulerLocalSteadyFailure::Arithmetic ||
        (result_.hllc && d.failure == EulerLocalSteadyFailure::HllcModel) ||
        (options_.flux.method == EulerNumericalFlux::Hlle && d.failure == EulerLocalSteadyFailure::HlleModel) ||
        (options_.flux.method == EulerNumericalFlux::Slau2 && d.failure == EulerLocalSteadyFailure::Slau2Model) ||
        (options_.flux.method == EulerNumericalFlux::AusmPlusUp &&
         d.failure == EulerLocalSteadyFailure::AusmPlusUpModel)};
    if (d.status > EulerLocalSteadyStatus::NumericalFailure || !valid_failure ||
        d.iteration > options_.maximum_iterations || d.observation_iteration > d.iteration ||
        d.rejected_attempts > options_.maximum_rejected_attempts || d.minimum_density != result_.minimum_density ||
        d.minimum_pressure != result_.minimum_pressure || d.integrals != result_.integrals ||
        !std::isfinite(d.step_scale) || d.step_scale <= 0 || d.step_scale > 1 ||
        !nonnegative(std::array{d.minimum_local_step, d.maximum_local_step, d.radial_pressure_source_rate,
                                d.mass_flow_in, d.mass_flow_out, d.mass_flow_relative_imbalance, d.flow_change}) ||
        d.minimum_local_step > d.maximum_local_step ||
        (d.iteration == 0 ? d.maximum_local_step != 0 : d.minimum_local_step == 0) ||
        d.mass_flow_relative_imbalance > 1 || !nonnegative(restart.local_steps) ||
        !(d.positivity.minimum_coefficient >= 0 && d.positivity.minimum_coefficient <= 1) ||
        ((options_.positivity == EulerPositivity::None || d.iteration == 0) &&
         d.positivity != EulerPositivityDiagnostics{}) ||
        (d.status == EulerLocalSteadyStatus::NumericalFailure
             ? d.failure == EulerLocalSteadyFailure::None || restart.failure_message.empty()
             : d.failure != EulerLocalSteadyFailure::None || !restart.failure_message.empty()) ||
        (d.status == EulerLocalSteadyStatus::MaximumIterations && d.iteration != options_.maximum_iterations) ||
        (d.status == EulerLocalSteadyStatus::Running && d.iteration == options_.maximum_iterations))
        throw std::invalid_argument("Local Euler restart has inconsistent accepted diagnostics.");

    for (const auto &values : {d.absolute_residual, d.normalized_residual, d.maximum_cell_residual, d.field_change,
                               d.maximum_cell_change, d.residual_reduction, d.stationary_balance})
        if (!nonnegative(values))
            throw std::invalid_argument("Local Euler restart contains invalid observation values.");
    for (const double rate : {d.boundary_outflow_rate.mass, d.boundary_outflow_rate.momentum_x,
                              d.boundary_outflow_rate.momentum_r, d.boundary_outflow_rate.energy})
        if (!std::isfinite(rate))
            throw std::invalid_argument("Local Euler restart contains an invalid boundary flux.");

    for (Index cell = 0; cell < state().size(); ++cell)
    {
        const auto value{restart.previous_observation.state(cell)};
        (void)spatial_.gas().evaluate(value);
        if (d.observation_iteration == d.iteration && components(value) != components(state().state(cell)))
            throw std::invalid_argument("Local Euler restart observation field disagrees with the accepted field.");
        previous_.set_state(cell, value);
    }
    for (Index region = 0; region < regions_.size(); ++region)
    {
        const auto &saved{restart.regions.at(region)};
        const auto &expected{regions_.at(region)};
        if (saved.region != expected.region || saved.volume != expected.volume ||
            !nonnegative(saved.absolute_residual) || !nonnegative(saved.normalized_residual) ||
            !nonnegative(saved.maximum_cell_residual))
            throw std::invalid_argument("Local Euler restart contains incompatible regional diagnostics.");
    }
    if (d.hllc.has_value() != result_.hllc.has_value())
        throw std::invalid_argument("Local Euler restart has incompatible HLLC history.");
    if (const auto &hllc{d.hllc}; hllc)
    {
        if (hllc->evaluations != d.iteration * hllc_points_per_assembly_ ||
            hllc->model_rejections > d.rejected_attempts || (d.iteration != 0 && hllc->assemblies <= d.iteration) ||
            hllc->model_rejections > hllc->assemblies || (restart.monitor.observed && hllc->assemblies == 0))
            throw std::invalid_argument("Local Euler restart has inconsistent HLLC counters.");
        Index remaining{hllc->evaluations};
        for (const auto count : hllc->fallback.count)
        {
            if (count > remaining || (count != 0 && options_.flux.fallback == EulerHllcFallback::Reject))
                throw std::invalid_argument("Local Euler restart has inconsistent HLLC fallback counters.");
            remaining -= count;
        }
        rebuild_accepted_assembly_ = restart.monitor.observed || d.iteration != 0;
    }
    monitor_.restore(restart.monitor, d, options_);
    result_ = d;
    previous_in_ = d.mass_flow_in;
    previous_out_ = d.mass_flow_out;
    local_steps_ = restart.local_steps;
    regions_ = restart.regions;
    failure_ = restart.failure_message;
    if (const auto &saved{restart.scalar_lusgs}; saved)
    {
        if (saved->pseudo_time != pseudo_time_identity(options_) || saved->assemblies < d.iteration ||
            (saved->accepted_assembly_ready && saved->assemblies == 0) ||
            (d.iteration != 0 && !saved->accepted_assembly_ready) || saved->failed_directions > 1 ||
            (saved->failed_directions != 0 && d.status != EulerLocalSteadyStatus::NumericalFailure))
            throw std::invalid_argument(
                "Local Euler restart has incompatible ScalarLUSGS history or pseudo-time settings.");
        measured_assemblies_ = saved->assemblies;
        scalar_failed_directions_ = saved->failed_directions;
        rebuild_accepted_assembly_ = saved->accepted_assembly_ready;
    }
}

std::optional<EulerScalarLuSgsTimings> AxisymmetricEulerSteadySolver::scalar_lusgs_timings() const noexcept
{
    if (scalar_lusgs_ && options_.collect_timings)
        return scalar_lusgs_->timings();
    return std::nullopt;
}

std::optional<EulerScalarLuSgsContinuation> AxisymmetricEulerSteadySolver::scalar_lusgs_history() const noexcept
{
    if (!scalar_lusgs_)
        return std::nullopt;
    return EulerScalarLuSgsContinuation{measured_assemblies_, scalar_failed_directions_,
                                        spatial_residual_ready_ || rebuild_accepted_assembly_,
                                        pseudo_time_identity(options_)};
}

Index AxisymmetricEulerSteadySolver::scalar_lusgs_workspace_bytes() const noexcept
{
    if (!scalar_lusgs_)
        return 0;
    return scalar_lusgs_->memory_bytes() + implicit_increment_.capacity() * sizeof(implicit_increment_[0]) +
           proposed_steps_.capacity() * sizeof(double);
}

bool AxisymmetricEulerSteadySolver::wall_limit()
{
    if (result_.status != EulerLocalSteadyStatus::Running)
        return false;
    if (!start_)
        start_ = Clock::now();
    if (std::chrono::duration<double>(Clock::now() - *start_).count() >= options_.maximum_wall_seconds)
    {
        result_.status = EulerLocalSteadyStatus::WallLimit;
        return true;
    }
    return false;
}

void AxisymmetricEulerSteadySolver::fail(const std::runtime_error &error)
{
    if (dynamic_cast<const EulerBoundaryCompatibilityError *>(&error) != nullptr)
        result_.failure = EulerLocalSteadyFailure::Boundary;
    else if (dynamic_cast<const EulerStateAdmissibilityError *>(&error) != nullptr ||
             dynamic_cast<const EulerPositivityReferenceError *>(&error) != nullptr)
        result_.failure = EulerLocalSteadyFailure::Reconstruction;
    else if (dynamic_cast<const EulerHllcModelError *>(&error) != nullptr)
        result_.failure = EulerLocalSteadyFailure::HllcModel;
    else if (dynamic_cast<const EulerHlleModelError *>(&error) != nullptr)
        result_.failure = EulerLocalSteadyFailure::HlleModel;
    else if (dynamic_cast<const EulerSlau2ModelError *>(&error) != nullptr)
        result_.failure = EulerLocalSteadyFailure::Slau2Model;
    else if (dynamic_cast<const EulerAusmPlusUpModelError *>(&error) != nullptr)
        result_.failure = EulerLocalSteadyFailure::AusmPlusUpModel;
    else if (result_.failure == EulerLocalSteadyFailure::None)
        result_.failure = EulerLocalSteadyFailure::Arithmetic;
    failure_ = error.what();
    result_.status = EulerLocalSteadyStatus::NumericalFailure;
}

const EulerLocalSteadyResult &AxisymmetricEulerSteadySolver::observe()
{
    if (monitor_.has_observation() && result_.observation_iteration == result_.iteration)
        return result_;
    static_cast<void>(spatial_.mesh());
    (void)wall_limit();
    const auto terminal_status{result_.status};
    try
    {
        observe_current();
        if (terminal_status != EulerLocalSteadyStatus::Running)
            result_.status = terminal_status; // Refresh diagnostics, never resume a terminal solve.
    }
    catch (const std::runtime_error &error)
    {
        fail(error);
    }
    return result_;
}

void AxisymmetricEulerSteadySolver::prepare_spatial_residual()
{
    static_cast<void>(spatial_.mesh());
    if (!spatial_residual_ready_)
    {
        // The reconstructed cache belongs to setup. From this point the counters
        // continue at the saved trajectory's value.
        assemble(state(), accepted_in_alternate_assembly_, !rebuild_accepted_assembly_);
        rebuild_accepted_assembly_ = false;
        spatial_residual_ready_ = true;
    }
}

void AxisymmetricEulerSteadySolver::assemble(const ConservativeField &field, const bool alternate,
                                             const bool count_toward_history)
{
    if (count_toward_history)
    {
        if (experimental_direction_ || scalar_lusgs_)
            ++measured_assemblies_;
        if (auto &hllc{result_.hllc}; hllc)
            ++hllc->assemblies;
    }
    const auto start{options_.collect_timings ? Clock::now() : Clock::time_point{}};
    auto *boundary{options_.collect_timings ? &timings_.boundary_flux_seconds : nullptr};
    auto *reconstruction{options_.collect_timings ? &timings_.reconstruction_seconds : nullptr};
    auto *limiting{options_.collect_timings ? &timings_.limiting_seconds : nullptr};
    auto *positivity{options_.collect_timings ? &timings_.positivity_seconds : nullptr};
    auto *interior{profile_interior_flux_ ? &interior_flux_seconds_ : nullptr};
    if (alternate)
    {
        if (!alternate_assembly_)
            throw std::logic_error("Missing alternate steady Euler assembly.");
        spatial_.assemble_into(field, *alternate_assembly_, boundary, additional_cell_sources_, reconstruction,
                               limiting, positivity, interior);
    }
    else
        spatial_.assemble(field, boundary, additional_cell_sources_, reconstruction, limiting, positivity, interior);
    if (options_.collect_timings)
        timings_.assembly_seconds += std::chrono::duration<double>(Clock::now() - start).count();
}

const detail::EulerSpatialAssembly &AxisymmetricEulerSteadySolver::accepted_assembly() const
{
    if (!accepted_in_alternate_assembly_)
        return spatial_.assembly();
    if (!alternate_assembly_)
        throw std::logic_error("Missing accepted steady Euler assembly.");
    return *alternate_assembly_;
}

void AxisymmetricEulerSteadySolver::observe_current()
{
    prepare_spatial_residual();
    const auto &assembly{accepted_assembly()};
    const auto current{assembly.summarize_residual()};
    result_.absolute_residual = current.absolute_residual;
    for (auto &sums : region_sums_)
        sums.fill(0);
    for (auto &r : regions_)
        r.maximum_cell_residual.fill(0);
    std::array<long double, 4> changes{};
    result_.maximum_cell_residual.fill(0);
    result_.maximum_cell_change.fill(0);
    for (Index cell = 0; cell < state().size(); ++cell)
    {
        const auto r{components(assembly.residual().state(cell))}, now{components(state().state(cell))},
            old{components(previous_.state(cell))};
        const long double v{geometry().cell_volumes()[cell]};
        const auto region{region_index_[cell]};
        for (Index k = 0; k < 4; ++k)
        {
            const long double absolute{std::abs(static_cast<long double>(r.at(k)))};
            const double local{checked(absolute * reference_time_ / (v * field_scales_.at(k)))};
            region_sums_[region].at(k) += absolute;
            regions_[region].maximum_cell_residual.at(k) =
                std::max(regions_[region].maximum_cell_residual.at(k), local);
            result_.maximum_cell_residual.at(k) = std::max(result_.maximum_cell_residual.at(k), local);
            changes.at(k) += v * std::abs(static_cast<long double>(now.at(k)) - old.at(k));
            result_.maximum_cell_change.at(k) =
                std::max(result_.maximum_cell_change.at(k),
                         checked(std::abs(static_cast<long double>(now.at(k)) - old.at(k)) / field_scales_.at(k)));
        }
    }
    bool passed{true};
    const auto boundary{assembly.boundary_outflow()};
    const std::array rates{boundary.mass, boundary.momentum_x, boundary.momentum_r, boundary.energy};
    const std::array additional{additional_source_rate_.mass, additional_source_rate_.momentum_x,
                                additional_source_rate_.momentum_r, additional_source_rate_.energy};
    for (Index k = 0; k < 4; ++k)
    {
        const long double q{field_scales_.at(k)};
        result_.normalized_residual.at(k) = checked(current.absolute_residual.at(k) * reference_time_ / (volume_ * q));
        result_.field_change.at(k) = checked(changes.at(k) / (volume_ * q));
        for (Index r = 0; r < regions_.size(); ++r)
        {
            regions_[r].absolute_residual.at(k) = checked(region_sums_[r].at(k));
            regions_[r].normalized_residual.at(k) =
                checked(region_sums_[r].at(k) * reference_time_ / (region_volumes_[r] * q));
            passed = passed && regions_[r].normalized_residual.at(k) <= options_.residual_tolerance;
        }
        const long double source{k == 2 ? assembly.radial_source() : 0.0};
        result_.stationary_balance.at(k) =
            checked(std::abs(static_cast<long double>(rates.at(k)) - source - additional.at(k)) /
                    (q * options_.reference_velocity * options_.reference_length * options_.reference_length));
        passed = passed && result_.normalized_residual.at(k) <= options_.residual_tolerance &&
                 result_.field_change.at(k) <= options_.field_change_tolerance &&
                 result_.maximum_cell_change.at(k) <= options_.field_change_tolerance &&
                 result_.stationary_balance.at(k) <= options_.balance_tolerance;
    }
    result_.mass_flow_in = current.mass_flow_in;
    result_.mass_flow_out = current.mass_flow_out;
    const long double in{current.mass_flow_in}, out{current.mass_flow_out};
    result_.mass_flow_relative_imbalance = checked(in + out == 0 ? 0 : std::abs(out - in) / (in + out));
    result_.flow_change = checked(std::max(std::abs(in - previous_in_), std::abs(out - previous_out_)) / flow_scale_);
    monitor_.observe(result_, options_, passed && result_.flow_change <= options_.flow_change_tolerance);
    result_.boundary_outflow_rate = boundary;
    result_.radial_pressure_source_rate = assembly.radial_source();
    result_.observation_iteration = result_.iteration;
    previous_in_ = current.mass_flow_in;
    previous_out_ = current.mass_flow_out;
    for (Index cell = 0; cell < state().size(); ++cell)
        previous_.set_state(cell, state().state(cell));
}

bool AxisymmetricEulerSteadySolver::candidate_boundaries_compatible(const ConservativeField &candidate,
                                                                    const double alpha)
{
    const auto &mesh{spatial_.mesh()};
    for (const Index face : boundary_faces_)
    {
        try
        {
            spatial_.validate_boundary_state(mesh, candidate, face);
        }
        catch (const EulerCharacteristicCompatibilityError &error)
        {
            std::ostringstream message;
            message.precision(17);
            message << "Euler local steady incompatible candidate BC: face=" << face
                    << ", cell=" << mesh.face_adjacencies()[face].owner << ", group=" << mesh.face_boundary_ids()[face]
                    << ", alpha=" << alpha << ": " << error.what();
            failure_ = message.str();
            result_.failure = EulerLocalSteadyFailure::Boundary;
            return false;
        }
    }
    return true;
}

bool AxisymmetricEulerSteadySolver::candidate_assembly_compatible(const ConservativeField &candidate,
                                                                  const double alpha)
{
    const auto reject = [&](const std::runtime_error &error, const EulerLocalSteadyFailure kind) {
        std::ostringstream message;
        message.precision(17);
        message << "Euler local steady candidate assembly: alpha=" << alpha << ": " << error.what();
        failure_ = message.str();
        result_.failure = kind;
        return false;
    };
    try
    {
        assemble(candidate, !accepted_in_alternate_assembly_);
        return true;
    }
    catch (const EulerBoundaryCompatibilityError &error)
    {
        return reject(error, EulerLocalSteadyFailure::Boundary);
    }
    catch (const EulerHllcModelError &error)
    {
        if (auto &hllc{result_.hllc}; hllc)
            ++hllc->model_rejections;
        return reject(error, EulerLocalSteadyFailure::HllcModel);
    }
    catch (const EulerHlleModelError &error)
    {
        return reject(error, EulerLocalSteadyFailure::HlleModel);
    }
    catch (const EulerSlau2ModelError &error)
    {
        return reject(error, EulerLocalSteadyFailure::Slau2Model);
    }
    catch (const EulerAusmPlusUpModelError &error)
    {
        return reject(error, EulerLocalSteadyFailure::AusmPlusUpModel);
    }
    catch (const EulerStateAdmissibilityError &error)
    {
        return reject(error, EulerLocalSteadyFailure::Reconstruction);
    }
    catch (const EulerPositivityReferenceError &error)
    {
        return reject(error, EulerLocalSteadyFailure::Reconstruction);
    }
}

void AxisymmetricEulerSteadySolver::update_candidate()
{
    const auto &assembly{accepted_assembly()};
    auto &steps{proposed_steps_.empty() ? local_steps_ : proposed_steps_};
    for (Index cell = 0; cell < state().size(); ++cell)
    {
        const double volume{geometry().cell_volumes()[cell]}, wave{assembly.wave_sums()[cell]};
        if (!std::isfinite(volume) || !(volume > 0) || !std::isfinite(wave) || !(wave > 0))
            throw std::runtime_error("Euler local steady requires positive finite cell volume and spectral sum.");
        steps[cell] = checked(static_cast<long double>(options_.cfl) * volume / wave);
        if (!(steps[cell] > 0))
            throw std::runtime_error("Euler local steady pseudo-step underflows to zero.");
    }
    if (smoothing_)
    {
        const auto start{options_.collect_timings ? Clock::now() : Clock::time_point{}};
        smoothing_->compute(assembly.residual());
        if (options_.collect_timings)
            residual_smoothing_seconds_ += std::chrono::duration<double>(Clock::now() - start).count();
    }
    const bool verification_update{experimental_direction_ && *experimental_direction_};
    const bool implicit_update{scalar_lusgs_ || verification_update};
    if (scalar_lusgs_)
    {
        try
        {
            scalar_lusgs_->compute(state(), assembly.residual(), steps, implicit_increment_);
        }
        catch (const std::runtime_error &)
        {
            ++scalar_failed_directions_;
            throw;
        }
    }
    else if (verification_update)
        experimental_direction_.value()(state(), assembly, steps, implicit_increment_);
    auto &candidate{states_.at(1 - current_)};
    const auto form_candidate = [&](const double alpha, const auto &direction) {
        for (Index cell = 0; cell < state().size(); ++cell)
        {
            const auto u{components(state().state(cell))}, r{direction(cell)};
            const double dt{checked(static_cast<long double>(alpha) * steps[cell])};
            if (!(dt > 0))
                throw std::runtime_error("Euler local steady effective pseudo-step underflows to zero.");
            const long double scale{implicit_update ? static_cast<long double>(alpha)
                                                    : static_cast<long double>(dt) / geometry().cell_volumes()[cell]};
            try
            {
                const ConservativeState value{checked(u[0] + scale * r[0]), checked(u[1] + scale * r[1]),
                                              checked(u[2] + scale * r[2]), checked(u[3] + scale * r[3])};
                (void)spatial_.gas().evaluate(value);
                candidate.set_state(cell, value);
            }
            catch (const std::runtime_error &error)
            {
                std::ostringstream message;
                message.precision(17);
                message << "Euler local steady inadmissible candidate: cell=" << cell << ", alpha=" << alpha
                        << ", dtau=" << dt << ": " << error.what();
                failure_ = message.str();
                result_.failure = EulerLocalSteadyFailure::CandidateMean;
                return false;
            }
        }
        return true;
    };
    const bool profile_candidates{(experimental_direction_ || scalar_lusgs_) && options_.collect_timings};
    double alpha{1.0};
    for (Index attempt = 0; attempt < options_.maximum_step_attempts; ++attempt)
    {
        const auto candidate_start{profile_candidates ? Clock::now() : Clock::time_point{}};
        const double assembly_before{timings_.assembly_seconds};
        const auto record_candidate_seconds = [&] {
            if (profile_candidates)
                candidate_seconds_ +=
                    std::max(0.0, std::chrono::duration<double>(Clock::now() - candidate_start).count() -
                                      (timings_.assembly_seconds - assembly_before));
        };
        result_.failure = EulerLocalSteadyFailure::None;
        const bool admissible{
            implicit_update ? form_candidate(alpha, [&](const Index cell) { return implicit_increment_[cell]; })
            : smoothing_
                ? form_candidate(alpha, [&](const Index cell) { return smoothing_->integrated(cell); })
                : form_candidate(alpha, [&](const Index cell) { return components(assembly.residual().state(cell)); })};
        const bool full_candidate_assembly{alternate_assembly_.has_value()};
        if (admissible && (full_candidate_assembly ? candidate_assembly_compatible(candidate, alpha)
                                                   : candidate_boundaries_compatible(candidate, alpha)))
        {
            const auto summary{spatial_.summarize(candidate)};
            result_.positivity.accumulate(assembly.positivity());
            if (auto &hllc{result_.hllc}; hllc)
            {
                hllc->evaluations += hllc_points_per_assembly_;
                hllc->fallback.accumulate(assembly.hllc_fallback());
            }
            current_ = 1 - current_;
            spatial_residual_ready_ = full_candidate_assembly;
            if (full_candidate_assembly)
                accepted_in_alternate_assembly_ = !accepted_in_alternate_assembly_;
            ++result_.iteration;
            result_.step_scale = alpha;
            result_.minimum_local_step = std::numeric_limits<double>::infinity();
            result_.maximum_local_step = 0;
            for (Index cell = 0; cell < steps.size(); ++cell)
            {
                const double dt{checked(static_cast<long double>(alpha) * steps[cell])};
                local_steps_[cell] = dt;
                result_.minimum_local_step = std::min(result_.minimum_local_step, dt);
                result_.maximum_local_step = std::max(result_.maximum_local_step, dt);
            }
            result_.integrals = summary.integrals;
            result_.minimum_density = summary.minimum_density;
            result_.minimum_pressure = summary.minimum_pressure;
            failure_.clear();
            record_candidate_seconds();
            return;
        }
        record_candidate_seconds();
        ++result_.rejected_attempts;
        if (result_.rejected_attempts >= options_.maximum_rejected_attempts)
            throw std::runtime_error("Euler local steady rejection limit. " + failure_);
        alpha *= 0.5;
    }
    throw std::runtime_error("Euler local steady exhausted candidate attempts. " + failure_);
}

const EulerLocalSteadyResult &AxisymmetricEulerSteadySolver::iterate()
{
    if (result_.status != EulerLocalSteadyStatus::Running)
        return result_;
    static_cast<void>(spatial_.mesh());
    if (wall_limit())
        return observe();
    if (!monitor_.has_observation())
        observe();
    if (result_.status != EulerLocalSteadyStatus::Running)
        return result_;
    try
    {
        prepare_spatial_residual();
        const auto begin{options_.collect_timings ? Clock::now() : Clock::time_point{}};
        const double assembly_before{timings_.assembly_seconds};
        update_candidate();
        if (options_.collect_timings)
            timings_.time_update_seconds += std::max(0.0, std::chrono::duration<double>(Clock::now() - begin).count() -
                                                              (timings_.assembly_seconds - assembly_before));
    }
    catch (const std::runtime_error &error)
    {
        fail(error);
        return result_;
    }
    if (result_.iteration % options_.check_interval == 0 || result_.iteration >= options_.maximum_iterations)
        observe();
    (void)wall_limit();
    if (result_.status == EulerLocalSteadyStatus::WallLimit)
        observe();
    return result_;
}

const EulerLocalSteadyResult &AxisymmetricEulerSteadySolver::solve()
{
    while (result_.status == EulerLocalSteadyStatus::Running)
        iterate();
    return result_;
}
} // namespace cfd
