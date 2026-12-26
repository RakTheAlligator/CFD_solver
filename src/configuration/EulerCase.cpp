#include "cfd/configuration/CompressibleCase.hpp"

#include "cfd/input/CaseDictionary.hpp"
#include "cfd/io/NavierStokesCheckpoint.hpp"
#include "cfd/mesh/Mesh.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <limits>
#include <optional>
#include <set>
#include <sstream>
#include <utility>

namespace cfd::configuration
{
namespace
{
using enum Qualification;

struct Spec
{
    std::string_view description;
    std::string_view units{};
    std::string_view constraint{};
    std::string_view active_when{};
    Qualification qualification{Reference};
    bool active{true};
    bool required{false};
    bool allow_inactive{false};
};

template <class Enum> struct Choice
{
    std::string_view name;
    Enum value;
    Qualification qualification{Reference};
};

struct Document
{
    std::string name;
    input::CaseDictionary syntax;
};

class Registry
{
  public:
    explicit Registry(std::filesystem::path directory, CaseReadTimings *const timings = nullptr)
        : directory_(std::move(directory)), timings_(timings)
    {
    }

    [[nodiscard]] bool catalogue() const noexcept
    {
        return directory_.empty();
    }

    void open(std::string relative, const bool optional = false, std::string object = {})
    {
        finish_document();
        if (!catalogue() && (!optional || std::filesystem::exists(directory_ / relative)))
        {
            if (object.empty())
                object = std::filesystem::path{relative}.filename().string();
            const auto start{timings_ ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{}};
            document_ = {relative, input::read_case_dictionary(directory_ / relative, object)};
            if (timings_)
                timings_->dictionary_seconds +=
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        }
        else
            document_ = {std::move(relative), {}};
        consumed_.clear();
        inactive_blocks_.clear();
    }

    [[nodiscard]] bool has_document() const noexcept
    {
        return !document_.syntax.source.empty();
    }

    void finish_document()
    {
        for (const auto &[key, entry] : document_.syntax.entries)
        {
            if (!consumed_.contains(key))
            {
                if (const auto block{inactive_blocks_.find(key)}; block != inactive_blocks_.end())
                    fail(key, &entry, "block is inactive; requires " + std::string{block->second});
                fail(key, &entry, "unknown parameter or block");
            }
        }
        if (has_document())
            inputs.push_back({document_.name, std::move(document_.syntax.source)});
        document_ = {};
    }

    [[nodiscard]] bool has(const std::string_view key) const
    {
        return document_.syntax.entries.contains(key);
    }

    [[nodiscard]] const std::string &source() const noexcept
    {
        return document_.syntax.source;
    }

    void derived(const std::string &key, const std::string_view description, ParameterValue value,
                 const bool active = true)
    {
        if (catalogue())
            return;
        record(key, "derived", {description, {}, {}, {}, Reference, active}, nullptr, std::move(value), {}, Reference);
        parameters.back().derived = true;
    }

    [[noreturn]] void reject(const std::string_view key, const std::string_view reason) const
    {
        const auto found{document_.syntax.entries.find(key)};
        fail(key, found == document_.syntax.entries.end() ? nullptr : &found->second, reason);
    }

    template <class E>
    E choice(const std::string &key, const E fallback, const Spec spec,
             const std::initializer_list<Choice<E>> alternatives)
    {
        const auto *const entry{find(key, spec)};
        std::string_view selected;
        if (entry != nullptr)
            selected = word(key, *entry);
        const auto by_value{std::ranges::find(alternatives, fallback, &Choice<E>::value)};
        if (entry == nullptr && by_value != alternatives.end())
            selected = by_value->name;
        const auto found{std::ranges::find(alternatives, selected, &Choice<E>::name)};
        std::vector<ParameterChoice> choices;
        std::string accepted;
        for (const auto &alternative : alternatives)
        {
            choices.push_back({alternative.name, alternative.qualification});
            if (alternative.qualification == Unsupported)
                continue;
            if (!accepted.empty())
                accepted += ", ";
            accepted += alternative.name;
        }
        if (found == alternatives.end() || (found->qualification == Unsupported && (entry || spec.active)))
            fail(key, entry, "unsupported choice; expected one of " + accepted);
        const auto fallback_value{by_value == alternatives.end() ? ParameterValue{}
                                                                 : ParameterValue{std::string{by_value->name}}};
        record(key, "choice", spec, entry, std::string{selected}, fallback_value, found->qualification,
               std::move(choices));
        return found->value;
    }

    double number(const std::string &key, const double fallback, const Spec spec, const double lower,
                  const double upper = std::numeric_limits<double>::max(), const bool include_lower = false,
                  const bool include_upper = true)
    {
        const auto *const entry{find(key, spec)};
        double value{fallback};
        if (entry != nullptr)
        {
            const auto *const parsed{std::get_if<input::DictionaryNumber>(&entry->value)};
            if (parsed == nullptr)
                fail(key, entry, "expected a finite number in SI units");
            value = parsed->value;
            if (value < lower || (!include_lower && value == lower) || value > upper ||
                (!include_upper && value == upper))
                fail(key, entry, spec.constraint);
        }
        record(key, "number", spec, entry, value, fallback, spec.qualification);
        return value;
    }

    Index index(const std::string &key, const Index fallback, const Spec spec, const Index minimum = 0)
    {
        const auto *const entry{find(key, spec)};
        Index value{fallback};
        if (entry != nullptr)
        {
            const auto *const parsed{std::get_if<input::DictionaryNumber>(&entry->value)};
            if (parsed == nullptr)
                fail(key, entry, "expected a decimal integer");
            std::string_view digits{parsed->spelling};
            if (digits.starts_with('+'))
                digits.remove_prefix(1);
            const auto result{std::from_chars(digits.begin(), digits.end(), value)};
            if (result.ec != std::errc{} || result.ptr != digits.end() || value < minimum)
                fail(key, entry, spec.constraint);
        }
        record(key, "integer", spec, entry, value, fallback, spec.qualification);
        return value;
    }

    bool boolean(const std::string &key, const bool fallback, const Spec spec)
    {
        const auto *const entry{find(key, spec)};
        auto value{fallback};
        if (entry != nullptr)
        {
            const auto text{word(key, *entry)};
            if (text != "true" && text != "false")
                fail(key, entry, "expected true or false");
            value = text == "true";
        }
        record(key, "boolean", spec, entry, value, fallback, spec.qualification);
        return value;
    }

    std::string text(const std::string &key, const Spec spec)
    {
        const auto *const entry{find(key, spec)};
        const std::string value{entry != nullptr ? word(key, *entry) : std::string_view{}};
        if (entry != nullptr && value.empty())
            fail(key, entry, "expected a nonempty value");
        record(key, "string", spec, entry, value, {}, spec.qualification);
        return value;
    }

    std::vector<Parameter> parameters;
    std::vector<InputDocument> inputs;

    [[nodiscard]] CaseReadTimings *timings() const noexcept
    {
        return timings_;
    }

  private:
    [[noreturn]] void fail(const std::string_view key, const input::DictionaryEntry *entry,
                           const std::string_view reason) const
    {
        std::string received;
        if (entry != nullptr)
        {
            if (const auto *number = std::get_if<input::DictionaryNumber>(&entry->value))
                received = number->spelling;
            else if (const auto *value = std::get_if<std::string>(&entry->value))
                received = *value;
            else
                received = "{...}";
        }
        const auto line{entry != nullptr ? ":" + std::to_string(entry->line) : std::string{}};
        const auto detail{entry != nullptr ? " = '" + received + "'" : std::string{}};
        throw std::runtime_error((directory_ / document_.name).string() + line + ": " + std::string{key} + detail +
                                 ": " + std::string{reason});
    }

    [[nodiscard]] const std::string &word(const std::string &key, const input::DictionaryEntry &entry) const
    {
        if (const auto *value = std::get_if<std::string>(&entry.value))
            return *value;
        fail(key, &entry, "expected a name or quoted string");
    }

    [[nodiscard]] const input::DictionaryEntry *find(const std::string &key, const Spec spec)
    {
        for (auto end{key.find('/')}; end != std::string::npos; end = key.find('/', end + 1))
        {
            const auto parent{key.substr(0, end)};
            if (const auto p{document_.syntax.entries.find(parent)}; p != document_.syntax.entries.end())
            {
                if (!std::holds_alternative<std::monostate>(p->second.value))
                    fail(parent, &p->second, "expected a block");
                if (spec.active || spec.allow_inactive)
                    consumed_.insert(parent);
                else
                    inactive_blocks_.try_emplace(parent, spec.active_when);
            }
        }
        const auto entry{document_.syntax.entries.find(key)};
        if (entry == document_.syntax.entries.end())
        {
            if (spec.active && spec.required && !catalogue())
                fail(key, nullptr, "required parameter is missing");
            return nullptr;
        }
        if (!spec.active && !spec.allow_inactive)
            fail(key, &entry->second, "parameter is inactive; requires " + std::string{spec.active_when});
        consumed_.insert(key);
        return &entry->second;
    }

    void record(const std::string &key, const std::string_view type, const Spec spec,
                const input::DictionaryEntry *entry, ParameterValue value, ParameterValue fallback,
                const Qualification qualification, std::vector<ParameterChoice> choices = {})
    {
        parameters.push_back({document_.name, key, type, spec.description, spec.units, spec.constraint,
                              spec.active_when, qualification, std::move(choices),
                              spec.active ? std::move(value) : ParameterValue{},
                              spec.required ? ParameterValue{} : std::move(fallback), entry ? entry->line : 0,
                              spec.active, spec.required});
    }

    std::filesystem::path directory_;
    CaseReadTimings *timings_;
    Document document_;
    std::set<std::string, std::less<>> consumed_;
    std::map<std::string, std::string_view, std::less<>> inactive_blocks_;
};

constexpr auto positive = "must be strictly positive";
constexpr auto count = "must be an integer greater than zero";
constexpr auto cfl = "must be in (0, 1]";

struct SpatialOptions
{
    EulerSpatialDiscretization reconstruction{EulerSpatialDiscretization::Constant};
    EulerReconstructionLimiterOptions limiter;
    EulerPositivity positivity{EulerPositivity::None};
    EulerFluxOptions flux;
};

SpatialOptions spatial_options(Registry &r, const EulerLocalSteadyOptions *steady, AxisymmetricEulerOptions &transient,
                               const bool laminar)
{
    r.open("system/fvSchemes");
    using Space = EulerSpatialDiscretization;
    using Limiter = ReconstructionLimiter;
    using Bounds = EulerLimiterBounds;
    using Positivity = EulerPositivity;
    using Flux = EulerNumericalFlux;
    using Fallback = EulerHllcFallback;
    const auto reconstruction{
        r.choice<Space>("convection/reconstruction", Space::Constant, {"Conservative reconstruction"},
                        {{"Constant", Space::Constant},
                         {"Linear", Space::Linear, laminar ? Unsupported : Verified},
                         {"AxisParity", Space::PolynomialParity, laminar ? Unsupported : Verified}})};
    const bool reconstructed{reconstruction != Space::Constant};
    const auto flux{
        r.choice<Flux>("convection/flux", Flux::Rusanov,
                       {"Internal numerical flux",
                        {},
                        "AUSMPlusUp requires Constant or AxisParity. Steady HLLC, HLLE, SLAU2 and AUSMPlusUp require "
                        "ForwardEulerLocal and residualSmoothing/type None"},
                       {{"Rusanov", Flux::Rusanov},
                        {"HLLC", Flux::Hllc, laminar ? Unsupported : Experimental},
                        {"HLLE", Flux::Hlle, laminar ? Unsupported : Experimental},
                        {"SLAU2", Flux::Slau2, laminar ? Unsupported : Experimental},
                        {"AUSMPlusUp", Flux::AusmPlusUp, laminar ? Unsupported : Experimental}})};
    const bool uses_ausm{flux == Flux::AusmPlusUp};
    if (uses_ausm && reconstruction == Space::Linear)
        r.reject("convection/reconstruction", "AUSMPlusUp requires Constant or AxisParity in file-based cases");
    if (steady != nullptr && flux != Flux::Rusanov)
    {
        const std::string label{flux == Flux::Hllc    ? "stationary HLLC"
                                : flux == Flux::Hlle  ? "stationary HLLE"
                                : flux == Flux::Slau2 ? "stationary SLAU2"
                                                      : "stationary AUSMPlusUp"};
        if (steady->method != EulerLocalSteadyMethod::ForwardEulerLocal)
            r.reject("convection/flux", label + " requires ForwardEulerLocal; ScalarLUSGS requires Rusanov");
        if (steady->residual_smoothing.method != EulerResidualSmoothing::None)
            r.reject("convection/flux", label + " requires residualSmoothing/type None");
    }
    const auto fallback{r.choice<Fallback>(
        "convection/fallback", Fallback::Reject,
        {"Policy for interior flux model failures",
         {},
         "Primary HLLE, SLAU2 and AUSMPlusUp accept only Reject; HLLC with HLLE fallback requires the Transient regime",
         "HLLC, HLLE, SLAU2 or AUSMPlusUp flux",
         Experimental,
         flux != Flux::Rusanov},
        {{"Reject", Fallback::Reject, Experimental},
         {"Rusanov", Fallback::Rusanov, Experimental},
         {"HLLE", Fallback::Hlle, Experimental}})};
    if (flux == Flux::Hlle && fallback != Fallback::Reject)
        r.reject("convection/fallback", "primary HLLE requires Reject");
    if (flux == Flux::Slau2 && fallback != Fallback::Reject)
        r.reject("convection/fallback", "primary SLAU2 requires Reject");
    if (uses_ausm && fallback != Fallback::Reject)
        r.reject("convection/fallback", "primary AUSMPlusUp requires Reject");
    if (steady != nullptr && fallback == Fallback::Hlle)
        r.reject("convection/fallback", "HLLC with HLLE fallback requires the Transient regime");
    const double reference_mach{
        r.number("convection/referenceMach", 0,
                 {"AUSM+-up reference Mach", {}, positive, "AUSMPlusUp flux", Experimental, uses_ausm, true}, 0)};
    EulerFluxOptions flux_options{flux, fallback};
    if (uses_ausm)
        flux_options.ausm_plus_up.emplace(EulerAusmPlusUpOptions{reference_mach});
    EulerReconstructionLimiterOptions limiter;
    limiter.method = r.choice<Limiter>(
        "convection/limiter/type", limiter.method,
        {"Slope limiter", {}, {}, "Linear or AxisParity", Reference, reconstructed},
        {{"None", Limiter::None}, {"NishikawaR3", Limiter::NishikawaR3, laminar ? Unsupported : Experimental}});
    const bool limited{limiter.method == Limiter::NishikawaR3};
    limiter.bounds = r.choice<Bounds>("convection/limiter/bounds", limiter.bounds,
                                      {"Slope limiter bounds", {}, {}, "NishikawaR3", Experimental, limited},
                                      {{"Face", Bounds::FaceNeighbors, Experimental},
                                       {"WLS", Bounds::ReconstructionStencil, Experimental},
                                       {"Vertex", Bounds::VertexNeighbors, Experimental}});
    limiter.regularization =
        r.number("convection/limiter/regularization", limiter.regularization,
                 {"R3 regularization coefficient", {}, "must be nonnegative", "NishikawaR3", Experimental, limited}, 0,
                 std::numeric_limits<double>::max(), true);
    limiter.reference_length =
        r.number("convection/limiter/referenceLength", limiter.reference_length,
                 {"R3 reference length", "m", positive, "NishikawaR3", Experimental, limited}, 0);
    limiter.reference_density =
        r.number("convection/limiter/referenceDensity", limiter.reference_density,
                 {"R3 reference density", "kg/m³", positive, "NishikawaR3", Experimental, limited}, 0);
    limiter.reference_speed =
        r.number("convection/limiter/referenceSpeed", limiter.reference_speed,
                 {"R3 reference speed", "m/s", positive, "NishikawaR3", Experimental, limited}, 0);
    const auto positivity{r.choice<Positivity>(
        "convection/positivity", Positivity::None,
        {"Reconstruction positivity", {}, {}, "Linear or AxisParity", Reference, reconstructed},
        {{"None", Positivity::None},
         {"Contraction", Positivity::ConservativeContraction, laminar ? Unsupported : Experimental}})};
    using Wall = EulerBoundaryReconstruction;
    auto &wall{transient.boundary_reconstruction};
    wall.type = r.choice<Wall>(
        "boundaryReconstruction/type", Wall::None,
        {"Momentum reconstruction on selected SlipWall patches",
         {},
         "MeanVariance requires Transient SSP-RK2, AxisParity, Contraction and a uniform QUAD tube"},
        {{"None", Wall::None}, {"MeanVariance", Wall::MeanVariance, laminar ? Unsupported : Experimental}});
    const bool mean_variance{wall.type == Wall::MeanVariance};
    const auto patch_names{r.text("boundaryReconstruction/patches", {"Space-separated SlipWall patch names",
                                                                     {},
                                                                     "nonempty and unique",
                                                                     "MeanVariance",
                                                                     Experimental,
                                                                     mean_variance,
                                                                     true})};
    if (mean_variance && !r.catalogue())
    {
        std::istringstream names{patch_names};
        for (std::string patch; names >> patch;)
            if (!wall.patches.insert(patch).second)
                r.reject("boundaryReconstruction/patches", "duplicate patch name '" + patch + "'");
        if (steady)
            r.reject("boundaryReconstruction/type",
                     "MeanVariance requires the Transient regime; stationary use is pilot-only");
        transient.spatial_mode = reconstruction;
        transient.positivity = positivity;
        transient.limiter = limiter;
        transient.flux = flux_options;
        if (const auto error{euler_boundary_reconstruction_error(transient)}; !error.empty())
            r.reject("boundaryReconstruction/type", error);
        r.derived("boundaryReconstruction/formulation", "Checkpoint formulation identity",
                  std::string{euler_mean_variance_identity});
    }
    r.derived("convection/gradientMethod", "Gradient method used by reconstruction",
              std::string{"WeightedLeastSquares"}, reconstructed);
    return {reconstruction, limiter, positivity, flux_options};
}

void steady_options(Registry &r, EulerLocalSteadyOptions &s, const bool active, const bool laminar)
{
    const auto spec = [active](const std::string_view description, const std::string_view constraint,
                               const std::string_view units = {}) {
        return Spec{description, units, constraint, "Steady regime", Verified, active};
    };
    using Method = EulerLocalSteadyMethod;
    s.method = r.choice<Method>("pseudoTime/method", s.method,
                                {"Local pseudo-time update", {}, {}, "Steady regime", Verified, active},
                                {{"ForwardEulerLocal", Method::ForwardEulerLocal, laminar ? Unsupported : Verified},
                                 {"ScalarLUSGS", Method::ScalarLUSGS, laminar ? Unsupported : Experimental}});
    s.cfl = r.number("pseudoTime/CFL", s.cfl,
                     spec("Local pseudo-time CFL", "in (0, 1] for ForwardEulerLocal or (0, 64] for ScalarLUSGS"), 0,
                     maximum_local_steady_cfl(s.method));
    auto &smoothing{s.residual_smoothing};
    using Smoothing = EulerResidualSmoothing;
    smoothing.method =
        r.choice<Smoothing>("residualSmoothing/type", smoothing.method,
                            {"Stationary update direction filter", {}, {}, "Steady regime", Reference, active},
                            {{"None", Smoothing::None},
                             {"ImplicitJacobi", Smoothing::ImplicitJacobi, laminar ? Unsupported : Experimental}});
    if (active && s.method == Method::ScalarLUSGS && smoothing.method != Smoothing::None)
        r.reject("residualSmoothing/type", "ScalarLUSGS requires None");
    const bool smoothed{active && smoothing.method == Smoothing::ImplicitJacobi};
    smoothing.coefficient = r.number(
        "residualSmoothing/coefficient", smoothing.coefficient,
        {"Harmonic-volume graph weight", {}, "must be in [0, 1]", "ImplicitJacobi", Experimental, smoothed, true}, 0, 1,
        true);
    const auto sweeps{
        r.index("residualSmoothing/sweeps", smoothing.sweeps,
                {"Fixed Jacobi sweep count", {}, "must be 2 or 4", "ImplicitJacobi", Experimental, smoothed}, 2)};
    if (sweeps != 2 && sweeps != 4)
        r.reject("residualSmoothing/sweeps", "must be 2 or 4");
    smoothing.sweeps = static_cast<unsigned>(sweeps);
    s.maximum_iterations =
        r.index("pseudoTime/maximumIterations", s.maximum_iterations, spec("Lifetime iteration limit", count), 1);
    s.maximum_step_attempts = r.index("pseudoTime/maximumStepAttempts", s.maximum_step_attempts,
                                      spec("Attempts per iteration including the first", count), 1);
    s.maximum_rejected_attempts = r.index("pseudoTime/maximumRejectedAttempts", s.maximum_rejected_attempts,
                                          spec("Lifetime rejected attempts", count), 1);
    s.maximum_wall_seconds = r.number("pseudoTime/maximumWallSeconds", s.maximum_wall_seconds,
                                      spec("Wall time budget per process", positive, "s"), 0);
    s.check_interval =
        r.index("convergence/observationInterval", s.check_interval, spec("Iterations between observations", count), 1);
    s.minimum_iterations =
        r.index("convergence/minimumIterations", s.minimum_iterations, spec("Earliest convergence decision", count), 1);
    if (active && s.minimum_iterations > s.maximum_iterations)
        r.reject("convergence/minimumIterations", "must not exceed pseudoTime/maximumIterations");
    s.consecutive_checks =
        r.index("convergence/confirmations", s.consecutive_checks, spec("Consecutive passing observations", count), 1);
    s.reference_density = r.number("convergence/referenceDensity", s.reference_density,
                                   spec("Residual scale density", positive, "kg/m³"), 0);
    s.reference_velocity = r.number("convergence/referenceVelocity", s.reference_velocity,
                                    spec("Residual scale velocity", positive, "m/s"), 0);
    s.reference_length =
        r.number("convergence/referenceLength", s.reference_length, spec("Residual scale length", positive, "m"), 0);
    s.residual_tolerance = r.number("convergence/residualTolerance", s.residual_tolerance,
                                    spec("Global and maximum cell-normalized residual tolerance", positive), 0);
    s.residual_reduction =
        r.number("convergence/residualReduction", s.residual_reduction,
                 spec("Maximum residual ratio relative to its initial reference", "must be in (0, 1]"), 0, 1);
    s.field_change_tolerance = r.number("convergence/fieldChangeTolerance", s.field_change_tolerance,
                                        spec("Normalized conservative field change tolerance", positive), 0);
    s.flow_change_tolerance = r.number("convergence/flowChangeTolerance", s.flow_change_tolerance,
                                       spec("Normalized mass-flow change tolerance", positive), 0);
    s.balance_tolerance = r.number("convergence/balanceTolerance", s.balance_tolerance,
                                   spec("Normalized stationary balance tolerance", positive), 0);
    s.maximum_residual_growth =
        r.number("convergence/maximumResidualGrowth", s.maximum_residual_growth,
                 spec("Divergence threshold relative to initial residual or tolerance", "must exceed one"), 1);
    s.stagnation_checks = r.index("convergence/stagnationChecks", s.stagnation_checks,
                                  spec("Observations per stagnation window", count), 1);
    s.stagnation_windows = r.index("convergence/stagnationWindows", s.stagnation_windows,
                                   spec("Unproductive windows before stagnation", count), 1);
    s.minimum_residual_progress =
        r.number("convergence/minimumResidualProgress", s.minimum_residual_progress,
                 spec("Required decrease of peak residual in a window", "must be in (0, 1)"), 0, 1, false, false);
}

TransientCaseOptions transient_options(Registry &r, const bool active)
{
    TransientCaseOptions result;
    auto &s{result.solver};
    const auto spec = [active](const std::string_view description, const std::string_view constraint,
                               const std::string_view units = {}, const bool required = false) {
        return Spec{description, units, constraint, "Transient regime", Reference, active, required};
    };
    using Time = EulerTimeIntegrator;
    s.time_integrator =
        r.choice<Time>("timeIntegration/scheme", s.time_integrator, spec("Physical-time integrator", {}),
                       {{"ForwardEuler", Time::ForwardEuler}, {"SSP-RK2", Time::SspRk2, Verified}});
    result.final_time = r.number("timeIntegration/finalTime", 1, spec("Final physical time", positive, "s", true), 0);
    s.cfl = r.number("timeIntegration/CFL", s.cfl, spec("Global physical-time CFL", cfl), 0, 1);
    s.maximum_steps =
        r.index("timeIntegration/maximumSteps", s.maximum_steps, spec("Lifetime accepted steps", count), 1);
    s.maximum_rejected_steps = r.index("timeIntegration/maximumRejectedSteps", s.maximum_rejected_steps,
                                       spec("Lifetime rejected steps", count), 1);
    s.maximum_step_attempts = r.index("timeIntegration/maximumStepAttempts", s.maximum_step_attempts,
                                      spec("Attempts per step including the first", count), 1);
    return result;
}

PrimitiveState primitive(Registry &r, const std::string &key, const bool active, const std::string_view dependency,
                         const bool allow_inactive = false)
{
    const auto spec = [=](const std::string_view desc, const std::string_view units,
                          const std::string_view constraint) {
        return Spec{desc, units, constraint, dependency, Reference, active, true, allow_inactive};
    };
    const double lowest{std::numeric_limits<double>::lowest()};
    return {r.number(key + "/density", 1, spec("Static density", "kg/m³", positive), 0),
            r.number(key + "/velocityX", 0, spec("Axial velocity", "m/s", {}), lowest,
                     std::numeric_limits<double>::max(), true),
            r.number(key + "/velocityR", 0, spec("Radial velocity", "m/s", {}), lowest,
                     std::numeric_limits<double>::max(), true),
            r.number(key + "/pressure", 1, spec("Absolute static pressure", "Pa", positive), 0)};
}

EulerBoundaryCondition boundary(Registry &r, const std::string &key, const bool axis, const CaloricallyPerfectGas &gas)
{
    using BC = EulerBoundaryConditionType;
    const auto type{r.choice<BC>(key + "/type", axis ? BC::Axis : BC::SlipWall,
                                 {"Euler boundary closure", {}, {}, {}, Reference, true, true},
                                 {{"Axis", BC::Axis},
                                  {"SlipWall", BC::SlipWall},
                                  {"Transmissive", BC::Transmissive},
                                  {"Farfield", BC::Farfield},
                                  {"TotalConditionsInlet", BC::TotalConditionsInlet},
                                  {"MassFlowInlet", BC::MassFlowInlet},
                                  {"SupersonicInlet", BC::SupersonicInlet},
                                  {"PressureOutlet", BC::PressureOutlet},
                                  {"SupersonicOutlet", BC::SupersonicOutlet}})};
    if ((type == BC::Axis) != axis)
        r.reject(key + "/type", "Axis is required on the geometric axis and can only be used there");
    const bool has_state{type == BC::Farfield || type == BC::SupersonicInlet};
    const auto state{primitive(r, key + "/state", has_state, "Farfield or SupersonicInlet")};
    const bool has_direction{type == BC::TotalConditionsInlet || type == BC::MassFlowInlet};
    const auto temperature{r.number(key + "/totalTemperature", 1,
                                    {"Total inlet temperature", "K", positive, "TotalConditionsInlet or MassFlowInlet",
                                     Reference, has_direction, true},
                                    0)};
    const double lowest{std::numeric_limits<double>::lowest()};
    const Vector2 direction{r.number(key + "/directionX", 1,
                                     {"Axial direction component",
                                      {},
                                      {},
                                      "TotalConditionsInlet or MassFlowInlet",
                                      Reference,
                                      has_direction,
                                      true},
                                     lowest, std::numeric_limits<double>::max(), true),
                            r.number(key + "/directionR", 0,
                                     {"Radial direction component",
                                      {},
                                      {},
                                      "TotalConditionsInlet or MassFlowInlet",
                                      Reference,
                                      has_direction,
                                      true},
                                     lowest, std::numeric_limits<double>::max(), true)};
    const auto p0{r.number(key + "/totalPressure", 1,
                           {"Absolute total pressure", "Pa", positive, "TotalConditionsInlet", Reference,
                            type == BC::TotalConditionsInlet, true},
                           0)};
    const auto flow{r.number(key + "/inwardMassFlow", 1,
                             {"Imposed positive inward group flow", "kg/s", positive, "MassFlowInlet", Reference,
                              type == BC::MassFlowInlet, true},
                             0)};
    const auto pressure{r.number(
        key + "/pressure", 1,
        {"Absolute outlet pressure", "Pa", positive, "PressureOutlet", Reference, type == BC::PressureOutlet, true},
        0)};
    if (has_direction && direction.x == 0 && direction.y == 0)
        r.reject(key + "/directionX", "inlet direction must be nonzero");
    if (has_state)
    {
        try
        {
            (void)gas.to_conservative(state);
        }
        catch (const std::runtime_error &error)
        {
            r.reject(key + "/state", error.what());
        }
    }
    if (has_direction)
    {
        try
        {
            const auto condition{type == BC::TotalConditionsInlet
                                     ? EulerBoundaryCondition::total_conditions_inlet(p0, temperature, direction)
                                     : EulerBoundaryCondition::mass_flow_inlet(flow, temperature, direction)};
            r.derived(key + "/unitDirectionX", "Normalized direction used by the boundary", condition.direction().x);
            r.derived(key + "/unitDirectionR", "Normalized direction used by the boundary", condition.direction().y);
            return condition;
        }
        catch (const std::invalid_argument &error)
        {
            r.reject(key + "/directionX", error.what());
        }
    }
    switch (type)
    {
    case BC::Farfield:
        return EulerBoundaryCondition::farfield(state);
    case BC::SupersonicInlet:
        return EulerBoundaryCondition::supersonic_inlet(state);
    case BC::PressureOutlet:
        return EulerBoundaryCondition::pressure_outlet(pressure);
    default:
        return EulerBoundaryCondition{type};
    }
}

std::pair<input::MeshInput, bool> mesh_options(Registry &r, const std::filesystem::path &directory, const bool laminar)
{
    r.open("system/meshDict");
    enum class Shape : std::uint8_t
    {
        Rectangle,
        Step,
        Rpa
    };
    const auto shape{r.choice<Shape>("geometry/type", Shape::Rectangle,
                                     {"Meridional geometry", {}, {}, {}, Reference, true, true},
                                     {{"rectangle", Shape::Rectangle},
                                      {"backwardFacingStep", Shape::Step, laminar ? Unsupported : Experimental},
                                      {"rpaNozzle", Shape::Rpa, Unsupported}})};
    const bool step{shape == Shape::Step};
    const auto rectangle = [](const std::string_view description, const bool active) {
        return Spec{description, "m", positive, active ? "" : "selected geometry", Reference, active, true};
    };
    const auto length{r.number("geometry/length", 1, rectangle("Axial length", !step), 0)};
    const auto radius{r.number("geometry/height", 1, rectangle("Outer radius", !step), 0)};
    (void)r.number("geometry/upstreamLength", 1, rectangle("Upstream length", step), 0);
    (void)r.number("geometry/downstreamLength", 1, rectangle("Downstream length", step), 0);
    const auto height{r.number("geometry/channelHeight", 1, rectangle("Channel radius", step), 0)};
    const auto step_height{r.number("geometry/stepHeight", .5, rectangle("Step height", step), 0)};
    if (step && step_height >= height)
        r.reject("geometry/stepHeight", "must be smaller than geometry/channelHeight");
    const auto cells{r.choice<CellType>(
        "mesh/cellType", CellType::Triangle, {"Gmsh cell topology", {}, {}, {}, Reference, true, true},
        {{"triangle", CellType::Triangle}, {"quadrilateral", CellType::Quadrilateral}})};
    const auto size{r.number("mesh/size", 1, {"Target mesh length", "m", positive, {}, Reference, true, true}, 0)};
    const bool has_tensor_option{r.has("mesh/uniformTensor")};
    const bool uniform_tensor{r.boolean("mesh/uniformTensor", false,
                                        {"Uniform tensor-product rectangle including the axis",
                                         {},
                                         {},
                                         "rectangle quadrilaterals",
                                         Verified,
                                         !step && cells == CellType::Quadrilateral})};
    const AutomaticMeshingOptions defaults;
    const BackwardFacingStepMeshingOptions step_defaults;
    const bool can_grade{step && cells == CellType::Quadrilateral};
    const bool automatic{
        r.boolean("mesh/automaticMeshing", defaults.enabled,
                  {"Structured step meshing", {}, {}, "backwardFacingStep quadrilaterals", Reference, can_grade})};
    const auto grading = [active = automatic && can_grade](const std::string_view description,
                                                           const std::string_view constraint) {
        return Spec{description, {}, constraint, "automatic step meshing", Reference, active};
    };
    (void)r.number("mesh/maximumGrowthRate", defaults.maximum_growth_rate,
                   grading("Maximum cell growth ratio", "must exceed one"), 1);
    (void)r.number("mesh/wallRefinementFactor", defaults.wall_refinement_factor, grading("Wall refinement factor", cfl),
                   0, 1);
    const auto wall_layers{r.index("mesh/wallRefinementLayers", defaults.wall_refinement_layers,
                                   grading("Wall transition layers", count), 1)};
    (void)r.number("mesh/stepRefinementFactor", step_defaults.step_refinement_factor,
                   grading("Step refinement factor", cfl), 0, 1);
    const auto step_layers{r.index("mesh/stepRefinementLayers", step_defaults.step_refinement_layers,
                                   grading("Step transition layers", count), 1)};
    const auto maximum_layers{static_cast<Index>(std::numeric_limits<int>::max())};
    if (wall_layers >= maximum_layers)
        r.reject("mesh/wallRefinementLayers", "must be representable by Gmsh");
    if (step_layers >= maximum_layers)
        r.reject("mesh/stepRefinementLayers", "must be representable by Gmsh");
    if (r.catalogue())
        return {};
    if (has_tensor_option)
        return {input::MeshInput{RectangleGeometry{length, radius}, MeshGenerationOptions{size, cells}, {}, {}},
                uniform_tensor};
    return {input::read_mesh_dict_source(directory / "system/meshDict", r.source()), false};
}

AnnularTensorMesh read_annular_mesh(Registry &r)
{
    r.open("system/meshDict");
    (void)r.choice<bool>("geometry/type", true, {"Meridional geometry", {}, {}, {}, Experimental, true, true},
                         {{"annulus", true, Experimental}});
    (void)r.choice<bool>("mesh/cellType", true, {"Tensor cell topology", {}, {}, {}, Experimental, true, true},
                         {{"quadrilateral", true, Experimental}});
    const auto p = [](std::string_view label) { return Spec{label, "m", positive, {}, Experimental, true, true}; };
    const auto length{r.number("geometry/length", 1, p("Axial length"), 0)};
    const auto inner{r.number("geometry/innerRadius", .5, p("Positive inner radius"), 0)};
    const auto outer{r.number("geometry/outerRadius", 1, p("Outer radius"), 0)};
    const auto nx{r.index("mesh/axialCells", 8, {"Axial intervals", {}, "requires at least three intervals"}, 3)};
    const auto nr{r.index("mesh/radialCells", 8, {"Radial intervals", {}, "requires at least three intervals"}, 3)};
    if (inner >= outer)
        r.reject("geometry/outerRadius", "must exceed the positive inner radius");
    if (nx > 1296 / nr)
        r.reject("mesh/axialCells", "the experimental annulus is limited to 1296 cells");
    return {length, inner, outer, nx, nr};
}

std::pair<Initialization, OutputOptions> run_options(Registry &r, const bool steady, TransientCaseOptions &transient,
                                                     const std::filesystem::path &directory, bool &timings,
                                                     const EulerFluxOptions flux, const bool laminar,
                                                     SteadyViscousCaseOptions *sparse)
{
    r.open("system/controlDict");
    Initialization initialization;
    using Method = StartMethod;
    initialization.method =
        r.choice<Method>("initialization/type", Method::Uniform, {"How to obtain the initial field"},
                         {{"Uniform", Method::Uniform},
                          {"Restart", Method::Restart, sparse ? Unsupported : Verified},
                          {"InitializeFrom", Method::InitializeFrom, sparse ? Unsupported : Verified}});
    const bool has_checkpoint{initialization.method != Method::Uniform};
    const auto checkpoint{
        r.text("initialization/file",
               {"Path to source checkpoint", {}, {}, "Restart or InitializeFrom", Verified, has_checkpoint, true})};
    if (has_checkpoint)
    {
        initialization.checkpoint = (directory / checkpoint).lexically_normal();
        if (!r.catalogue() && !std::filesystem::is_regular_file(initialization.checkpoint))
            r.reject("initialization/file", "checkpoint must be an existing regular file");
    }
    OutputOptions output;
    output.write_fields = r.boolean("output/writeFields", output.write_fields, {"Write conservative VTU fields"});
    output.field_every = r.index("output/fieldEvery", output.field_every,
                                 {"Accepted steps between VTU exports; zero writes the final state only",
                                  {},
                                  "must be a nonnegative integer",
                                  "writeFields enabled",
                                  Reference,
                                  output.write_fields});
    output.checkpoint_every =
        r.index("output/checkpointEvery", output.checkpoint_every,
                {laminar ? "Accepted steps between Navier-Stokes v1 checkpoints; zero disables periodic writes"
                         : "Accepted steps between v2 checkpoints; zero disables periodic writes",
                 {},
                 "must be a nonnegative integer"});
    output.final_checkpoint =
        r.boolean("output/finalCheckpoint", output.final_checkpoint, {"Write the accepted state and history at stop"});
    output.stop_after =
        r.index("output/stopAfter", output.stop_after,
                {"Accepted-step cap for this segment; zero disables the cap", {}, "must be a nonnegative integer"});
    if (sparse && output.checkpoint_every != 0)
        r.reject("output/checkpointEvery", "the experimental stationary mode does not write checkpoints");
    if (sparse && output.final_checkpoint)
        r.reject("output/finalCheckpoint", "the experimental stationary mode does not write checkpoints");
    if (!sparse && output.stop_after > 0 && !output.final_checkpoint)
        r.reject("output/stopAfter", "a controlled pause requires output/finalCheckpoint true");
    transient.monitor_every =
        r.index("monitoring/every", transient.monitor_every,
                {sparse ? "Accepted stationary iterations between CSV samples"
                        : "Accepted steps between physical-time CSV samples",
                 {},
                 count,
                 sparse ? "Experimental stationarity" : "Transient regime; Steady uses convergence/observationInterval",
                 Reference,
                 !steady},
                1);
    if (sparse)
        sparse->monitor_every = transient.monitor_every;
    timings = r.boolean("monitoring/timings", timings, {"Collect internal solver timings"});
    if (sparse && timings)
        r.reject("monitoring/timings", "internal timing export is unavailable for the experimental stationary mode");
    const bool collectable{!steady && flux.method == EulerNumericalFlux::Hllc &&
                           flux.fallback != EulerHllcFallback::Reject &&
                           (output.final_checkpoint || output.checkpoint_every != 0)};
    transient.solver.collect_hllc_fallback_points =
        r.boolean("monitoring/checkpointFallbackPoints", transient.solver.collect_hllc_fallback_points,
                  {"Include accepted fallback locations in checkpoints",
                   {},
                   {},
                   "HLLC with Rusanov or HLLE fallback and checkpoint output",
                   Experimental,
                   collectable});
    return {std::move(initialization), output};
}

struct Medium
{
    CaloricallyPerfectGas gas;
    CompressiblePhysics physics;
};

Medium read_medium(Registry &r, const std::optional<CompressibleCaseUse> use, const bool laminar_catalogue = false)
{
    r.open("constant/thermophysicalProperties");
    bool laminar{};
    if (use)
        laminar = r.choice<bool>("physics/equations", false, {"Equation system"},
                                 {{"Euler", false}, {"NavierStokesLaminar", true, Experimental}});
    else
        (void)r.choice<bool>("physics/equations", true, {"Equation system"}, {{"Euler", true}});
    (void)r.choice<bool>("physics/geometry", true, {"Geometric conservation formulation"}, {{"Axisymmetric", true}});
    (void)r.choice<bool>("physics/gas", true, {"Equation of state"}, {{"CaloricallyPerfect", true}});
    const auto gamma{r.number("physics/gamma", 1.4, {"Ratio of specific heats", {}, "must exceed one"}, 1)};
    const auto constant{r.number("physics/gasConstant", 287.05, {"Specific gas constant", "J/(kg·K)", positive}, 0)};
    const CaloricallyPerfectGas gas{gamma, constant};
    if (!laminar && !laminar_catalogue)
        return {gas, EulerModel{}};

    (void)r.choice<bool>("transport/model", true, {"Molecular transport law", {}, {}, {}, Experimental, true, true},
                         {{"Constant", true, Experimental}});
    constexpr auto nonnegative = "must be finite and nonnegative";
    const auto mu{r.number("transport/mu", 0, {"Dynamic viscosity", "Pa·s", nonnegative, {}, Experimental, true, true},
                           0, std::numeric_limits<double>::max(), true)};
    const auto k{r.number("transport/k", 0,
                          {"Thermal conductivity", "W/(m·K)", nonnegative, {}, Experimental, true, true}, 0,
                          std::numeric_limits<double>::max(), true)};
    const bool zero_transport{mu == 0 && k == 0};
    if (zero_transport && !r.catalogue() && use != CompressibleCaseUse::Verification)
        r.reject("transport", "zero molecular transport requires the explicit verification profile");
    r.derived("transport/zeroTransportControl", "Laminar identity with the inviscid verification operator",
              zero_transport);
    return {gas, LaminarNavierStokesModel{ConstantMolecularTransport{mu, k}, WallNormalGradient::ProjectedOwner, {}}};
}

ViscousWallPatch read_viscous_patch(Registry &r, const std::string &key, const EulerBoundaryConditionType convective,
                                    const WallNormalGradient gradient)
{
    enum class Mechanical : std::uint8_t
    {
        Axis,
        NoSlip,
        Inlet,
        Outlet,
        Farfield
    };
    const auto mechanical{r.choice<Mechanical>(key + "/mechanical", Mechanical::Axis,
                                               {"Viscous mechanical closure", {}, {}, {}, Experimental, true, true},
                                               {{"Axis", Mechanical::Axis},
                                                {"NoSlip", Mechanical::NoSlip},
                                                {"Inlet", Mechanical::Inlet, Experimental},
                                                {"Outlet", Mechanical::Outlet, Experimental},
                                                {"Farfield", Mechanical::Farfield, Experimental}})};
    const bool solid{mechanical == Mechanical::NoSlip};
    const bool isothermal{r.choice<bool>(key + "/thermal", false,
                                         {"Solid-wall thermal law", {}, {}, "NoSlip", Experimental, solid, true},
                                         {{"Adiabatic", false}, {"Isothermal", true}})};
    const auto temperature{
        r.number(key + "/temperature", 1,
                 {"Absolute wall temperature", "K", positive, "Isothermal", Experimental, isothermal, true}, 0)};
    ViscousWallPatch patch;
    switch (mechanical)
    {
    case Mechanical::Axis:
        patch = ViscousAxis{};
        break;
    case Mechanical::NoSlip:
        if (isothermal)
            patch = NoSlipWall{IsothermalWall{temperature}};
        else
            patch = NoSlipWall{AdiabaticWall{}};
        break;
    case Mechanical::Inlet:
        patch = ViscousOpenBoundary::Inlet;
        break;
    case Mechanical::Outlet:
        patch = ViscousOpenBoundary::Outlet;
        break;
    case Mechanical::Farfield:
        patch = ViscousOpenBoundary::Farfield;
        break;
    }
    if (!r.catalogue() && !viscous_patch_compatible(convective, patch))
        r.reject(key + "/mechanical", "incompatible with the convective condition on this patch");
    if (std::holds_alternative<ViscousOpenBoundary>(patch) && gradient != WallNormalGradient::ProjectedOwner)
        r.reject(key + "/mechanical", "open viscous boundaries require ProjectedOwner");
    return patch;
}

// Keep the first open user path within the measured low-Mach witness.
// This is an application qualification limit, independent of the residual.
void qualify_pressure_annulus(const AnnularTensorMesh &mesh, const CaloricallyPerfectGas &gas,
                              const ConstantMolecularTransport transport, const PrimitiveState initial)
{
    const auto layers{mesh.radial_cells};
    if (mesh.length != 2.4 || mesh.inner_radius != .65 || mesh.outer_radius != 1.45 ||
        (layers != 8 && layers != 12 && layers != 16) || mesh.axial_cells != 5 * layers)
        throw std::invalid_argument("The pressure annulus requires the qualified 2.4 m annulus [0.65, 1.45] and a "
                                    "40x8, 60x12 or 80x16 grid.");
    if (gas.gamma() != 1.5 || gas.gas_constant() != 1 || transport.dynamic_viscosity() != .45 ||
        transport.thermal_conductivity() != 3)
        throw std::invalid_argument("The pressure annulus requires gamma 1.5, R 1, mu 0.45 and k 3.");
    if (initial.velocity_x != .0009 || initial.velocity_r != 0 || initial.pressure != 3.009 || initial.density != 1.003)
        throw std::invalid_argument("The pressure annulus requires the qualified uniform subsonic seed.");
}

struct CaseSettings
{
    CompressibleCaseSettings common;
    CompressiblePhysics physics;
};

std::vector<NamedEulerBoundary> read_boundaries(Registry &r, const CaloricallyPerfectGas &gas,
                                                LaminarNavierStokesModel *const laminar = nullptr,
                                                const bool annulus = false)
{
    std::vector<NamedEulerBoundary> boundaries;
    constexpr std::array<std::string_view, 4> historic{"axis", "wall", "inlet", "outlet"};
    constexpr std::array<std::string_view, 4> annular{"innerWall", "outerWall", "left", "right"};
    using BC = EulerBoundaryConditionType;
    const bool pressure_flow{annulus && laminar && laminar->wall_normal_gradient == WallNormalGradient::ProjectedOwner};
    for (const auto name : annulus ? annular : historic)
    {
        const auto key{"boundaries/" + std::string{name}};
        const auto convective{boundary(r, key, name == "axis", gas)};
        boundaries.push_back({std::string{name}, convective});
        if (laminar)
        {
            const bool radial{name == annular.at(0) || name == annular.at(1)};
            if (annulus)
            {
                const auto expected{!pressure_flow || radial ? BC::SlipWall
                                    : name == "left"         ? BC::TotalConditionsInlet
                                                             : BC::PressureOutlet};
                if (convective.type() != expected)
                    r.reject(key + "/type", "incompatible with the selected stationary annulus wall gradient");
            }
            if (pressure_flow && name == "left" &&
                (convective.direction().x != 1 || convective.direction().y != 0 ||
                 convective.total_pressure() != 3.018 || convective.total_temperature() != 3))
                r.reject(key, "the pressure annulus requires an axial total inlet at 3.018 Pa and 3 K");
            if (pressure_flow && name == "right" && convective.static_pressure() != 3)
                r.reject(key + "/pressure", "the pressure annulus requires a 3 Pa static outlet");
            const auto patch{read_viscous_patch(r, key + "/viscous", convective.type(), laminar->wall_normal_gradient)};
            if (annulus && (radial || !pressure_flow))
            {
                const auto *wall{std::get_if<NoSlipWall>(&patch)};
                if (!wall || radial != std::holds_alternative<IsothermalWall>(wall->thermal))
                    r.reject(key + "/viscous/thermal",
                             "the stationary annulus uses isothermal radial walls and adiabatic closed ends");
                if (pressure_flow && std::get<IsothermalWall>(wall->thermal).temperature != 3)
                    r.reject(key + "/viscous/temperature", "the pressure witness requires both radial walls at 3 K");
            }
            laminar->patches.push_back(patch);
        }
    }
    return boundaries;
}

void read_field_import(Registry &r, LaminarNavierStokesModel &laminar, const StartMethod method,
                       const std::filesystem::path &directory, const CaloricallyPerfectGas &gas)
{
    using Source = CheckpointSourceModel;
    const bool importing{method == StartMethod::InitializeFrom};
    const auto source{r.choice<Source>(
        "initialization/sourceModel", Source::NavierStokesLaminar,
        {"Physical model of the source checkpoint", {}, {}, "InitializeFrom", Verified, importing, true},
        {{"Euler", Source::Euler, Verified}, {"NavierStokesLaminar", Source::NavierStokesLaminar, Verified}})};
    const bool from_euler{importing && source == Source::Euler};
    const auto file{r.text("initialization/sourceBoundaryConditions",
                           {"Original convective boundary dictionary of an Euler checkpoint",
                            {},
                            {},
                            "InitializeFrom Euler",
                            Verified,
                            from_euler,
                            true})};
    if (!importing)
        return;
    laminar.field_import.emplace(NavierStokesFieldImport{source, {}});
    if (from_euler)
    {
        const auto path{(directory / file).lexically_normal()};
        Registry original{path.parent_path(), r.timings()};
        original.open(path.filename().string(), false, "boundaryConditions");
        laminar.field_import->euler_boundaries = read_boundaries(original, gas);
        original.finish_document();
        r.inputs.push_back({"continuation/sourceBoundaryConditions", std::move(original.inputs.at(0).source)});
    }
}

CaseSettings read_settings(Registry &r, const std::filesystem::path &directory,
                           const std::optional<CompressibleCaseUse> use = std::nullopt,
                           const bool laminar_catalogue = false)
{
    // The historical reader visits the documents in its original reporting order.
    std::optional<Medium> medium;
    if (use)
        medium.emplace(read_medium(r, use, laminar_catalogue));
    auto *const laminar{medium ? std::get_if<LaminarNavierStokesModel>(&medium->physics) : nullptr};
    r.open("system/fvSolution");
    enum class Regime : std::uint8_t
    {
        Transient,
        Steady,
        Sparse
    };
    const auto regime{laminar
                          ? r.choice<Regime>("solver/regime", Regime::Transient, {"Simulation regime"},
                                             {{"Transient", Regime::Transient},
                                              {"Steady", Regime::Steady, Unsupported},
                                              {"SteadyImplicitSparse", Regime::Sparse, Experimental}})
                          : r.choice<Regime>("solver/regime", Regime::Transient, {"Simulation regime"},
                                             {{"Transient", Regime::Transient}, {"Steady", Regime::Steady, Verified}})};
    const bool steady{regime == Regime::Steady}, sparse{regime == Regime::Sparse};
    auto transient{transient_options(r, !steady && !sparse)};
    EulerLocalSteadyOptions local;
    steady_options(r, local, steady, laminar != nullptr);
    SteadyViscousCaseOptions stationary;
    if (sparse || (r.catalogue() && laminar))
    {
        const auto setting = [&](std::string_view name, std::string_view constraint) {
            return Spec{name, {}, constraint, "SteadyImplicitSparse", Experimental, sparse};
        };
        stationary.tolerance = r.number("stationary/residualTolerance", stationary.tolerance,
                                        setting("Maximum absolute volume-normalized conservative rate", positive), 0);
        stationary.maximum_iterations = r.index("stationary/maximumIterations", stationary.maximum_iterations,
                                                setting("Accepted stationarity iteration cap", "requires 1 to 80"), 1);
        if (stationary.maximum_iterations > 80)
            r.reject("stationary/maximumIterations", "the qualified nonlinear guard permits at most 80 iterations");
    }
    r.derived("solver/stepSelection", "Step selection used by the solver",
              std::string{sparse                                                ? "GlobalImplicitPseudoTime"
                          : !steady                                             ? "GlobalPhysicalTime"
                          : local.method == EulerLocalSteadyMethod::ScalarLUSGS ? "ImplicitLocalPseudoTime"
                                                                                : "ExplicitLocalPseudoTime"});
    const auto space{spatial_options(r, steady ? &local : nullptr, transient.solver, laminar != nullptr)};
    if (laminar)
    {
        using Gradient = WallNormalGradient;
        laminar->wall_normal_gradient = r.choice<Gradient>(
            "viscous/wallNormalGradient", sparse ? Gradient::PolynomialMoments : Gradient::ProjectedOwner,
            {"Wall-normal physical derivative", {}, {}, {}, Experimental, true, true},
            {{"OneCell", Gradient::OneCell, sparse ? Unsupported : Experimental},
             {"PolynomialMoments", Gradient::PolynomialMoments, Experimental},
             {"ProjectedOwner", Gradient::ProjectedOwner, Experimental}});
        r.derived("viscous/physicalGradients",
                  sparse ? "Physical least-squares basis on the off-axis annulus"
                         : "Physical least-squares basis on the supported axis-touching geometry",
                  std::string{sparse ? "Affine" : "AxisParity"});
        using enum ViscousTemperatureContract;
        laminar->temperature_contract = r.choice<ViscousTemperatureContract>(
            "viscous/temperatureEvaluation", PositiveTrace,
            {"Admissibility policy for temperatures in viscous assembly",
             {},
             "ConstantTransport requires active constant molecular transport",
             "NavierStokesLaminar"},
            {{to_string(PositiveTrace), PositiveTrace},
             {to_string(ConstantTransport), ConstantTransport, sparse ? Unsupported : Experimental}});
        if (sparse && (laminar->transport.dynamic_viscosity() <= 0 || laminar->transport.thermal_conductivity() <= 0))
            r.reject("transport", "the experimental stationary annulus requires positive viscosity and conductivity");
        if (!r.catalogue() && laminar->temperature_contract == ConstantTransport &&
            laminar->transport.dynamic_viscosity() == 0 && laminar->transport.thermal_conductivity() == 0)
            r.reject("viscous/temperatureEvaluation", "ConstantTransport requires active molecular transport");
        r.derived("checkpoint/format", "Checkpoint format emitted by the selected thermal evaluation policy",
                  sparse ? std::string{"None"}
                         : "NavierStokes-v" +
                               std::to_string(navier_stokes_checkpoint_version(laminar->temperature_contract)));
    }
    if (!medium)
        medium.emplace(read_medium(r, std::nullopt));
    const auto &gas{medium->gas};
    std::optional<AnnularTensorMesh> annulus;
    auto [mesh, uniform_tensor] =
        sparse ? std::pair<input::MeshInput, bool>{} : mesh_options(r, directory, laminar != nullptr);
    if (sparse)
        annulus = read_annular_mesh(r);
    if (laminar && !sparse && laminar->wall_normal_gradient != WallNormalGradient::ProjectedOwner && !uniform_tensor)
        r.reject("mesh/uniformTensor", "OneCell and PolynomialMoments require a uniform tensor rectangle");
    r.open("constant/boundaryConditions");
    auto boundaries{read_boundaries(r, gas, laminar, sparse)};
    bool timings{};
    auto [initialization, output] = run_options(r, steady, transient, directory, timings, space.flux,
                                                laminar != nullptr, sparse ? &stationary : nullptr);
    if (laminar)
        read_field_import(r, *laminar, initialization.method, directory, gas);
    const bool uniform{initialization.method == StartMethod::Uniform};
    r.open("0/initialConditions", !uniform);
    initialization.uniform = primitive(r, "uniform", uniform, "Uniform initialization", true);
    if (uniform)
    {
        if (sparse && laminar->wall_normal_gradient == WallNormalGradient::ProjectedOwner)
            qualify_pressure_annulus(annulus.value(), gas, laminar->transport, initialization.uniform);
        else if (sparse && (initialization.uniform.velocity_x != 0 || initialization.uniform.velocity_r != 0))
            r.reject("uniform", "the stationary conduction mode requires an initial state at rest");
        if (!sparse && initialization.uniform.velocity_r != 0)
            r.reject("uniform/velocityR", "a uniform axis-touching state requires zero radial velocity");
        try
        {
            (void)gas.to_conservative(initialization.uniform);
        }
        catch (const std::runtime_error &error)
        {
            r.reject("uniform", error.what());
        }
    }
    r.finish_document();
    const auto apply_spatial = [&](auto &solver) {
        solver.spatial_mode = space.reconstruction;
        solver.limiter = space.limiter;
        solver.positivity = space.positivity;
        solver.flux = space.flux;
        solver.collect_timings = timings;
    };
    apply_spatial(transient.solver);
    apply_spatial(local);
    using Options = decltype(EulerCaseSettings::solver);
    const Options options{sparse ? Options{stationary} : (steady ? Options{local} : Options{transient})};
    return {{mesh, gas, std::move(boundaries), options, std::move(initialization), output, uniform_tensor, annulus},
            std::move(medium->physics)};
}

std::filesystem::path case_directory(const std::filesystem::path &directory)
{
    auto root{std::filesystem::absolute(directory).lexically_normal()};
    if (root.has_relative_path() && root.filename().empty())
        root = root.parent_path();
    return root;
}
} // namespace

EulerCase::EulerCase(EulerCaseSettings settings, std::filesystem::path directory, std::vector<Parameter> parameters,
                     std::vector<InputDocument> inputs)
    : settings_(std::move(settings)), directory_(std::move(directory)), parameters_(std::move(parameters)),
      inputs_(std::move(inputs))
{
}

EulerCase read_euler_case(const std::filesystem::path &directory)
{
    auto root{case_directory(directory)};
    Registry registry{root};
    auto resolved{read_settings(registry, root)};
    return {std::move(resolved.common), std::move(root), std::move(registry.parameters), std::move(registry.inputs)};
}

CompressibleCase::CompressibleCase(CompressibleCaseSettings settings, CompressiblePhysics physics,
                                   std::filesystem::path directory, std::vector<Parameter> parameters,
                                   std::vector<InputDocument> inputs)
    : settings_(std::move(settings)), physics_(std::move(physics)), directory_(std::move(directory)),
      parameters_(std::move(parameters)), inputs_(std::move(inputs))
{
}

CompressibleCase read_compressible_case(const std::filesystem::path &directory, const CompressibleCaseUse use,
                                        CaseReadTimings *const timings)
{
    auto root{case_directory(directory)};
    using Clock = std::chrono::steady_clock;
    const auto start{timings ? Clock::now() : Clock::time_point{}};
    if (timings)
        *timings = {};
    Registry registry{root, timings};
    auto resolved{read_settings(registry, root, use)};
    if (timings)
        timings->resolution_seconds =
            std::chrono::duration<double>(Clock::now() - start).count() - timings->dictionary_seconds;
    return {std::move(resolved.common), std::move(resolved.physics), std::move(root), std::move(registry.parameters),
            std::move(registry.inputs)};
}

std::vector<ViscousWallPatch> CompressibleCase::resolve_viscous_patches(const Mesh &mesh) const
{
    const auto *const laminar{std::get_if<LaminarNavierStokesModel>(&physics_)};
    if (!laminar)
        throw std::invalid_argument("Euler cases have no viscous boundary patches.");
    if (settings_.boundaries.size() != mesh.boundary_groups().size())
        throw std::invalid_argument("Viscous boundary conditions must cover every prepared mesh boundary.");
    std::vector<ViscousWallPatch> ordered;
    ordered.reserve(settings_.boundaries.size());
    for (const auto &group : mesh.boundary_groups())
    {
        const auto found{std::ranges::find(settings_.boundaries, group.name, &NamedEulerBoundary::name)};
        if (found == settings_.boundaries.end())
            throw std::invalid_argument("Viscous mesh has no condition for boundary '" + group.name + "'.");
        ordered.push_back(laminar->patches.at(static_cast<Index>(found - settings_.boundaries.begin())));
    }
    return ordered;
}

std::vector<Parameter> euler_case_catalogue()
{
    Registry registry{{}};
    (void)read_settings(registry, {});
    return std::move(registry.parameters);
}

std::vector<Parameter> navier_stokes_case_catalogue()
{
    Registry registry{{}};
    (void)read_settings(registry, {}, CompressibleCaseUse::Case, true);
    return std::move(registry.parameters);
}

namespace
{
RawMeshData uniform_euler_rectangle(const input::MeshInput &options)
{
    const auto *rectangle{std::get_if<RectangleGeometry>(&options.geometry)};
    const auto &generation{options.generation_options};
    if (!rectangle || generation.cell_type != CellType::Quadrilateral || generation.hybrid ||
        !(rectangle->length > 0) || !(rectangle->height > 0) || !(generation.mesh_size > 0) ||
        !std::isfinite(rectangle->length) || !std::isfinite(rectangle->height) || !std::isfinite(generation.mesh_size))
        throw std::invalid_argument("uniformTensor requires a finite positive rectangle and quadrilateral cells.");
    const auto intervals = [&](const double length) {
        const double count{std::max(2., std::ceil(length / generation.mesh_size))};
        if (!(count <= std::numeric_limits<int>::max()))
            throw std::invalid_argument("uniformTensor axis is too large to represent.");
        return static_cast<Index>(count);
    };
    const auto nx{intervals(rectangle->length)}, nr{intervals(rectangle->height)};
    const auto stride{nx + 1};
    RawMeshData mesh;
    if (stride > mesh.nodes.max_size() / (nr + 1) || nx > mesh.cell_nodes.max_size() / 4 / nr)
        throw std::invalid_argument("uniformTensor mesh cardinality is too large to represent.");
    constexpr BoundaryId inlet{0}, wall{1}, outlet{2};
    mesh.boundary_groups = {{inlet, "inlet"}, {wall, "wall"}, {outlet, "outlet"}};
    mesh.nodes.reserve(stride * (nr + 1));
    mesh.cell_types.assign(nx * nr, CellType::Quadrilateral);
    mesh.cell_node_offsets.reserve(nx * nr + 1);
    mesh.cell_nodes.reserve(4 * nx * nr);
    for (Index j = 0; j <= nr; ++j)
        for (Index i = 0; i <= nx; ++i)
            mesh.nodes.push_back({rectangle->length * (static_cast<double>(i) / static_cast<double>(nx)),
                                  rectangle->height * (static_cast<double>(j) / static_cast<double>(nr))});
    mesh.cell_node_offsets.push_back(0);
    for (Index j = 0; j < nr; ++j)
        for (Index i = 0; i < nx; ++i)
        {
            const Index a{j * stride + i}, b{a + 1};
            mesh.cell_nodes.insert(mesh.cell_nodes.end(), {a, b, b + stride, a + stride});
            mesh.cell_node_offsets.push_back(mesh.cell_nodes.size());
        }
    for (Index i = 0; i < nx; ++i)
    {
        mesh.boundary_edges.push_back({{i, i + 1}, wall});
        mesh.boundary_edges.push_back({{nr * stride + i, nr * stride + i + 1}, wall});
    }
    for (Index j = 0; j < nr; ++j)
    {
        mesh.boundary_edges.push_back({{j * stride, (j + 1) * stride}, inlet});
        mesh.boundary_edges.push_back({{j * stride + nx, (j + 1) * stride + nx}, outlet});
    }
    return mesh;
}
} // namespace

MeshBuildResult build_euler_case_mesh(const input::MeshInput &options, const bool uniform_tensor)
{
    auto raw{uniform_tensor ? uniform_euler_rectangle(options)
                            : generate_mesh(options.geometry, options.generation_options, options.automatic_meshing,
                                            options.backward_facing_step_meshing, options.rpa_nozzle_meshing)};
    const auto wall{std::ranges::find(raw.boundary_groups, "wall", &BoundaryGroup::name)};
    if (wall == raw.boundary_groups.end())
        throw std::runtime_error("Expected a wall group before axis extraction.");
    const auto axis{raw.boundary_groups.size()};
    const auto wall_id{wall->id};
    Index count{};
    for (auto &edge : raw.boundary_edges)
        if (edge.boundary_id == wall_id && raw.nodes.at(edge.node_ids[0]).y == 0 &&
            raw.nodes.at(edge.node_ids[1]).y == 0)
        {
            edge.boundary_id = axis;
            ++count;
        }
    if (count == 0)
        throw std::runtime_error("The prepared mesh has no axis edges at r=0.");
    raw.boundary_groups.push_back({axis, "axis"});
    return build_mesh(std::move(raw));
}

MeshBuildResult build_annular_case_mesh(const AnnularTensorMesh &o)
{
    const auto nx{o.axial_cells}, nr{o.radial_cells};
    if (!(o.length > 0) || !(o.inner_radius > 0) || !(o.outer_radius > o.inner_radius) || !std::isfinite(o.length) ||
        !std::isfinite(o.outer_radius) || nx < 3 || nr < 3 || nx > 1296 / nr)
        throw std::invalid_argument("Invalid closed off-axis tensor annulus.");
    constexpr BoundaryId inner{0}, outer{1}, left{2}, right{3};
    RawMeshData raw;
    raw.boundary_groups = {{inner, "innerWall"}, {outer, "outerWall"}, {left, "left"}, {right, "right"}};
    const auto stride{nx + 1};
    for (Index j = 0; j <= nr; ++j)
        for (Index i = 0; i <= nx; ++i)
            raw.nodes.push_back({o.length * (static_cast<double>(i) / static_cast<double>(nx)),
                                 o.inner_radius + (o.outer_radius - o.inner_radius) *
                                                      (static_cast<double>(j) / static_cast<double>(nr))});
    raw.cell_node_offsets.push_back(0);
    raw.cell_types.assign(nx * nr, CellType::Quadrilateral);
    for (Index j = 0; j < nr; ++j)
        for (Index i = 0; i < nx; ++i)
        {
            const auto a{j * stride + i}, b{a + 1};
            raw.cell_nodes.insert(raw.cell_nodes.end(), {a, b, b + stride, a + stride});
            raw.cell_node_offsets.push_back(raw.cell_nodes.size());
        }
    for (Index i = 0; i < nx; ++i)
    {
        raw.boundary_edges.push_back({{i, i + 1}, inner});
        raw.boundary_edges.push_back({{nr * stride + i, nr * stride + i + 1}, outer});
    }
    for (Index j = 0; j < nr; ++j)
    {
        raw.boundary_edges.push_back({{j * stride, (j + 1) * stride}, left});
        raw.boundary_edges.push_back({{j * stride + nx, (j + 1) * stride + nx}, right});
    }
    return build_mesh(std::move(raw));
}

EulerBoundaryConditions resolve_euler_boundaries(const Mesh &mesh, const std::span<const NamedEulerBoundary> named)
{
    if (named.size() != mesh.boundary_groups().size())
        throw std::invalid_argument("Euler boundary conditions must cover every prepared mesh boundary.");
    std::vector<EulerBoundaryCondition> ordered;
    ordered.reserve(named.size());
    for (const auto &group : mesh.boundary_groups())
    {
        const auto match{std::ranges::find(named, group.name, &NamedEulerBoundary::name)};
        if (match == named.end())
            throw std::invalid_argument("Euler mesh has no condition for boundary '" + group.name + "'.");
        ordered.push_back(match->condition);
    }
    return {mesh.boundary_groups().size(), std::move(ordered)};
}
} // namespace cfd::configuration
