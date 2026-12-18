#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"

#include "../../SpansOverlap.hpp"
#include "../detail/EulerFiniteValue.hpp"
#include "cfd/compressible/boundary/EulerCharacteristicBoundaryFlux.hpp"
#include "cfd/compressible/boundary/EulerFarfieldBoundaryFlux.hpp"
#include "cfd/compressible/boundary/EulerSlipWallFlux.hpp"
#include "cfd/compressible/fluxes/EulerFlux.hpp"
#include "cfd/compressible/limiters/detail/AxisymmetricEulerLimiter.hpp"
#include "cfd/compressible/positivity/detail/AxisymmetricEulerPositivity.hpp"
#include "cfd/compressible/reconstruction/AxisymmetricEulerReconstruction.hpp"
#include "cfd/compressible/reconstruction/detail/AxisymmetricEulerQuadrature.hpp"
#include "cfd/compressible/reconstruction/detail/AxisymmetricEulerWallReconstruction.hpp"
#include "cfd/mesh/Mesh.hpp"

#include <algorithm>
#include <chrono>
#include <limits>
#include <optional>
#include <string>
#include <utility>

namespace cfd::detail
{
namespace
{
using Clock = std::chrono::steady_clock;

// Attach the quadrature location without conflating physical and arithmetic failures.
template <typename Calculate, typename Context> auto with_point_context(Calculate calculate, Context context)
{
    try
    {
        return calculate();
    }
    catch (const EulerStateAdmissibilityError &error)
    {
        throw EulerStateAdmissibilityError(context() + ": " + error.what());
    }
    catch (const EulerBoundaryCompatibilityError &error)
    {
        throw EulerBoundaryCompatibilityError(context() + ": " + error.what());
    }
    catch (const EulerHllcModelError &error)
    {
        throw EulerHllcModelError(context() + ": " + error.what());
    }
    catch (const EulerHlleModelError &error)
    {
        throw EulerHlleModelError(context() + ": " + error.what());
    }
    catch (const EulerSlau2ModelError &error)
    {
        throw EulerSlau2ModelError(context() + ": " + error.what());
    }
    catch (const EulerAusmPlusUpModelError &error)
    {
        throw EulerAusmPlusUpModelError(context() + ": " + error.what());
    }
    catch (const std::runtime_error &error)
    {
        throw std::runtime_error(context() + ": " + error.what());
    }
}

bool is_characteristic(const EulerBoundaryConditionType type) noexcept
{
    switch (type)
    {
    case EulerBoundaryConditionType::TotalConditionsInlet:
    case EulerBoundaryConditionType::MassFlowInlet:
    case EulerBoundaryConditionType::SupersonicInlet:
    case EulerBoundaryConditionType::PressureOutlet:
    case EulerBoundaryConditionType::SupersonicOutlet:
        return true;
    default:
        return false;
    }
}

void validate_boundary_geometry(const Mesh &mesh, const EulerBoundaryConditions &conditions)
{
    if (conditions.size() != mesh.boundary_groups().size())
        throw std::invalid_argument("Euler boundary condition count must match Mesh boundary groups.");
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        if (!mesh.face_adjacencies()[face].is_boundary())
            continue;
        const auto nodes{mesh.faces()[face].node_ids};
        const bool on_axis{mesh.nodes()[nodes[0]].y == 0.0 && mesh.nodes()[nodes[1]].y == 0.0};
        if ((conditions[mesh.face_boundary_ids()[face]] == EulerBoundaryConditionType::Axis) != on_axis)
            throw std::invalid_argument("Euler Axis BC must identify exactly the faces on r=0 (face " +
                                        std::to_string(face) + ").");
    }
}

EulerNumericalFluxResult boundary_flux(const ConservativeState &inside, const Vector2 normal,
                                       const EulerBoundaryCondition &condition, const CaloricallyPerfectGas &gas,
                                       const double group_area, EulerOpenTrace *trace = nullptr)
{
    switch (condition.type())
    {
    case EulerBoundaryConditionType::SlipWall: {
        const auto wall{compute_euler_slip_wall_flux(inside, normal, gas)};
        return {wall.flux, wall.maximum_wave_speed};
    }
    case EulerBoundaryConditionType::Transmissive:
        return compute_rusanov_flux(inside, inside, normal, gas);
    case EulerBoundaryConditionType::Axis:
        break; // Axis faces must have been skipped before requesting any flux.
    case EulerBoundaryConditionType::Farfield: {
        const auto farfield{compute_euler_farfield_boundary_flux(inside, normal, condition, gas)};
        if (trace)
            *trace = {farfield.boundary_state, farfield.normal_mach, true};
        return {farfield.flux, farfield.maximum_wave_speed};
    }
    case EulerBoundaryConditionType::TotalConditionsInlet:
    case EulerBoundaryConditionType::MassFlowInlet:
    case EulerBoundaryConditionType::SupersonicInlet:
    case EulerBoundaryConditionType::PressureOutlet:
    case EulerBoundaryConditionType::SupersonicOutlet: {
        const auto open{compute_euler_characteristic_boundary_flux(inside, normal, condition, gas, group_area)};
        if (trace)
            *trace = {open.boundary_state, open.normal_mach, true};
        return {open.flux, open.maximum_wave_speed};
    }
    }
    throw std::runtime_error("Unexpected zero-area Axis flux evaluation.");
}

EulerNumericalFluxResult timed_boundary_flux(const ConservativeState &inside, const Vector2 normal,
                                             const EulerBoundaryCondition &condition, const CaloricallyPerfectGas &gas,
                                             const double group_area, double *seconds, EulerOpenTrace *trace = nullptr)
{
    const auto start{seconds != nullptr ? Clock::now() : Clock::time_point{}};
    const auto flux{boundary_flux(inside, normal, condition, gas, group_area, trace)};
    if (seconds != nullptr)
        *seconds += std::chrono::duration<double>(Clock::now() - start).count();
    return flux;
}

struct IntegratedFaceFlux
{
    long double mass{}, momentum_x{}, momentum_r{}, energy{}, wave{};

    void add(const EulerNumericalFluxResult &numerical, const double area)
    {
        mass += static_cast<long double>(area) * numerical.flux.mass;
        momentum_x += static_cast<long double>(area) * numerical.flux.momentum_x;
        momentum_r += static_cast<long double>(area) * numerical.flux.momentum_r;
        energy += static_cast<long double>(area) * numerical.flux.energy;
        wave += static_cast<long double>(area) * numerical.maximum_wave_speed;
    }
};

void add_flux(ConservativeField &residual, const Index cell, const IntegratedFaceFlux &flux, const int sign)
{
    auto value{residual.state(cell)};
    value.density = finite_value(value.density + sign * flux.mass);
    value.momentum_x = finite_value(value.momentum_x + sign * flux.momentum_x);
    value.momentum_r = finite_value(value.momentum_r + sign * flux.momentum_r);
    value.total_energy_density = finite_value(value.total_energy_density + sign * flux.energy);
    residual.set_state(cell, value);
}

} // namespace

EulerIntegralQuantities sum_additional_sources(const std::span<const EulerIntegralQuantities> sources)
{
    long double mass{}, mx{}, mr{}, energy{};
    for (const auto &source : sources)
    {
        if (!std::isfinite(source.mass) || !std::isfinite(source.momentum_x) || !std::isfinite(source.momentum_r) ||
            !std::isfinite(source.energy))
            throw std::invalid_argument("Euler additional source rates must be finite.");
        mass += source.mass;
        mx += source.momentum_x;
        mr += source.momentum_r;
        energy += source.energy;
    }
    return {finite_value(mass), finite_value(mx), finite_value(mr), finite_value(energy)};
}

struct AxisymmetricEulerSpatialOperator::LinearWorkspace
{
    LinearWorkspace(const AxisymmetricGeometry &geometry, const EulerSpatialMode mode, const EulerStencilExtent extent,
                    const EulerReconstructionLimiterOptions options)
        : reconstruction(geometry,
                         mode == EulerSpatialMode::PolynomialParity    ? EulerAxisReconstruction::PolynomialParity
                         : mode == EulerSpatialMode::LinearRegularAxis ? EulerAxisReconstruction::Regular
                                                                       : EulerAxisReconstruction::Unconstrained,
                         extent),
          quadrature(geometry, mode == EulerSpatialMode::LinearSurfaceCenter ? EulerFaceRule::SurfaceCenter
                                                                             : EulerFaceRule::GaussTwoPoint),
          gradients(geometry.mesh().cell_count())
    {
        if (options.method != ReconstructionLimiter::None)
            limiter.emplace(geometry, reconstruction, quadrature, options);
    }

    [[nodiscard]] ConservativeState evaluate(const ConservativeField &field, const Index cell, const Point2 point) const
    {
        return reconstruction.evaluate(cell, field.state(cell), gradients[cell], point);
    }

    [[nodiscard]] double radial_source(const ConservativeField &field, const Index cell,
                                       const CaloricallyPerfectGas &gas) const
    {
        const auto points{quadrature.source_points(cell)};
        long double rate{};
        for (Index q = 0; q < points.size(); ++q)
        {
            const auto [point, weight]{points[q]};
            const auto pressure{
                with_point_context([&] { return gas.evaluate(evaluate(field, cell, point)).primitive.pressure; },
                                   [&] {
                                       return "Euler pressure-source quadrature in cell " + std::to_string(cell) +
                                              ", point " + std::to_string(q);
                                   })};
            rate += static_cast<long double>(weight) * pressure;
        }
        return finite_value(rate);
    }

    AxisymmetricEulerReconstruction reconstruction;
    AxisymmetricEulerQuadrature quadrature;
    std::vector<ConservativeGradient> gradients;
    std::optional<AxisymmetricEulerLimiter> limiter;
    EulerGradientAdjustment verification_adjustment;
    std::unique_ptr<PreparedGeometricWallFit> wall_fit;
};

AxisymmetricEulerSpatialOperator::AxisymmetricEulerSpatialOperator(
    BorrowedMesh mesh_ref, CaloricallyPerfectGas gas, EulerBoundaryConditions conditions, const EulerSpatialMode mode,
    const EulerStencilExtent extent, const EulerReconstructionLimiterOptions limiter, const EulerPositivity positivity,
    const EulerFluxOptions flux, const bool collect_hllc_fallback_points,
    const EulerBoundaryReconstructionOptions &boundary_reconstruction)
    : mesh_(mesh_ref), geometry_(mesh_ref), gas_(gas), boundary_conditions_(std::move(conditions)),
      assembly_(mesh_ref.get().cell_count()), face_areas_(mesh_ref.get().face_count()),
      boundary_group_areas_(mesh_ref.get().boundary_groups().size()), positivity_(positivity),
      interior_flux_(select_euler_flux(flux)), collect_hllc_fallback_points_(collect_hllc_fallback_points)
{
    const Mesh &mesh{mesh_ref.get()};
    if (limiter.method != ReconstructionLimiter::None &&
        (mode == EulerSpatialMode::Constant || mode == EulerSpatialMode::LinearRegularAxis))
        throw std::invalid_argument("Euler limiting requires unrestricted linear or polynomial parity reconstruction.");
    if (positivity_ != EulerPositivity::None && positivity_ != EulerPositivity::ConservativeContraction)
        throw std::invalid_argument("Unknown Euler positivity mechanism.");
    if (positivity_ == EulerPositivity::ConservativeContraction &&
        (mode == EulerSpatialMode::Constant || mode == EulerSpatialMode::LinearRegularAxis))
        throw std::invalid_argument(
            "Euler positivity requires unrestricted linear or polynomial parity reconstruction.");
    validate_boundary_geometry(mesh, boundary_conditions_);
    std::vector<Index> wall_faces;
    switch (boundary_reconstruction.type)
    {
    case EulerBoundaryReconstruction::None:
        if (!boundary_reconstruction.patches.empty())
            throw std::invalid_argument("Boundary reconstruction patches require MeanVariance.");
        break;
    case EulerBoundaryReconstruction::MeanVariance:
        if (mode != EulerSpatialMode::PolynomialParity || extent != EulerStencilExtent::Automatic)
            throw std::invalid_argument("MeanVariance requires AxisParity and its automatic stencil.");
        wall_faces = qualified_wall_faces(mesh, boundary_conditions_, boundary_reconstruction,
                                          limiter.method != ReconstructionLimiter::None);
        break;
    default:
        throw std::invalid_argument("Unknown Euler boundary reconstruction.");
    }
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto area{geometry_.face_area_vectors()[face]};
        face_areas_[face] = std::hypot(area.x, area.y);
        if (!std::isfinite(face_areas_[face]))
            throw std::runtime_error("Euler revolved face area is not finite.");
        if (mesh.face_adjacencies()[face].is_boundary())
        {
            const auto group{mesh.face_boundary_ids()[face]};
            const auto type{boundary_conditions_[group]};
            if (is_characteristic(type))
                characteristic_faces_.push_back(face);
            if (type == EulerBoundaryConditionType::MassFlowInlet)
                boundary_group_areas_[group] =
                    finite_value(static_cast<long double>(boundary_group_areas_[group]) + face_areas_[face]);
        }
    }
    for (Index group = 0; group < boundary_conditions_.size(); ++group)
        if (boundary_conditions_[group] == EulerBoundaryConditionType::MassFlowInlet &&
            !(boundary_group_areas_[group] > 0.0))
            throw std::invalid_argument("Euler mass inlet group must have a positive revolution area.");
    switch (mode)
    {
    case EulerSpatialMode::Constant:
        if (extent != EulerStencilExtent::Automatic && extent != EulerStencilExtent::Minimal)
            throw std::invalid_argument("Constant Euler reconstruction does not use a least-squares stencil.");
        break;
    case EulerSpatialMode::Linear:
    case EulerSpatialMode::LinearRegularAxis:
    case EulerSpatialMode::LinearSurfaceCenter:
    case EulerSpatialMode::PolynomialParity:
        linear_ = std::make_unique<LinearWorkspace>(geometry_, mode, extent, limiter);
        if (!wall_faces.empty())
            linear_->wall_fit = std::make_unique<PreparedGeometricWallFit>(mesh, linear_->reconstruction, wall_faces);
        break;
    default:
        throw std::invalid_argument("Unknown Euler spatial reconstruction mode.");
    }
}

AxisymmetricEulerSpatialOperator::AxisymmetricEulerSpatialOperator(AxisymmetricEulerSpatialOperator &&) noexcept =
    default;

void AxisymmetricEulerSpatialOperator::prepare_open_traces(EulerSpatialAssembly &output) const
{
    if (linear_ && linear_->quadrature.points_per_face() != 2)
        throw std::invalid_argument("Open viscous traces require constant states or the two-point Euler face rule.");
    output.open_traces_.resize(mesh().face_count());
}

Index AxisymmetricEulerSpatialOperator::interior_flux_point_count() const
{
    const auto &mesh{mesh_.get()};
    Index points{};
    for (Index face = 0; face < mesh.face_count(); ++face)
        if (face_areas_[face] > 0.0 && !mesh.face_adjacencies()[face].is_boundary())
            points += linear_ != nullptr ? linear_->quadrature.face_points(face).size() : 1;
    return points;
}

void AxisymmetricEulerSpatialOperator::reserve_fallback_points(EulerSpatialAssembly &alternate, const Index points)
{
    if (!collect_hllc_fallback_points_)
        return;
    assembly_.hllc_fallback_points_.reserve(points);
    alternate.hllc_fallback_points_.reserve(points);
}

AxisymmetricEulerSpatialOperator::~AxisymmetricEulerSpatialOperator() = default;

void AxisymmetricEulerSpatialOperator::validate_boundary_state(const Mesh &mesh, const ConservativeField &field,
                                                               const Index face) const
{
    if (linear_ != nullptr)
        throw std::logic_error("Linear Euler boundary states are checked at quadrature points during assembly.");
    const auto area{mesh.face_area_vectors()[face]};
    const double length{mesh.face_lengths()[face]};
    const Vector2 normal{area.x / length, area.y / length};
    const auto group{mesh.face_boundary_ids()[face]};
    (void)boundary_flux(field.state(mesh.face_adjacencies()[face].owner), normal, boundary_conditions_.condition(group),
                        gas_, boundary_group_areas_[group]);
}

EulerFieldSummary AxisymmetricEulerSpatialOperator::summarize(const ConservativeField &field) const
{
    const Mesh &mesh{mesh_.get()};
    if (field.size() != mesh.cell_count())
        throw std::invalid_argument("Euler field cardinality must match Mesh cells.");
    EulerFieldSummary summary;
    summary.minimum_density = std::numeric_limits<double>::infinity();
    summary.minimum_pressure = std::numeric_limits<double>::infinity();
    long double mass{}, mx{}, mr{}, energy{};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto value{field.state(cell)};
        const auto primitive{gas_.evaluate(value).primitive};
        summary.minimum_density = std::min(summary.minimum_density, primitive.density);
        summary.maximum_density = std::max(summary.maximum_density, primitive.density);
        summary.minimum_pressure = std::min(summary.minimum_pressure, primitive.pressure);
        summary.maximum_pressure = std::max(summary.maximum_pressure, primitive.pressure);
        const long double volume{geometry_.cell_volumes()[cell]};
        mass += volume * value.density;
        mx += volume * value.momentum_x;
        mr += volume * value.momentum_r;
        energy += volume * value.total_energy_density;
    }
    summary.integrals = {finite_value(mass), finite_value(mx), finite_value(mr), finite_value(energy)};
    return summary;
}

void AxisymmetricEulerSpatialOperator::assemble(const ConservativeField &field, double *boundary_seconds,
                                                const std::span<const EulerIntegralQuantities> additional_cell_sources,
                                                double *reconstruction_seconds, double *limiting_seconds,
                                                double *positivity_seconds, double *interior_seconds)
{
    assemble_into(field, assembly_, boundary_seconds, additional_cell_sources, reconstruction_seconds, limiting_seconds,
                  positivity_seconds, interior_seconds);
}

void AxisymmetricEulerSpatialOperator::assemble_into(
    const ConservativeField &field, EulerSpatialAssembly &output, double *boundary_seconds,
    const std::span<const EulerIntegralQuantities> additional_cell_sources, double *reconstruction_seconds,
    double *limiting_seconds, double *positivity_seconds, double *interior_seconds)
{
    if (linear_ != nullptr)
        assemble_impl<true, false>(field, output, boundary_seconds, additional_cell_sources, nullptr,
                                   reconstruction_seconds, limiting_seconds, positivity_seconds, interior_seconds);
    else
        assemble_impl<false, false>(field, output, boundary_seconds, additional_cell_sources, nullptr, nullptr, nullptr,
                                    nullptr, interior_seconds);
}

void AxisymmetricEulerSpatialOperator::assemble_traced(
    const ConservativeField &field, EulerSpatialAssemblyTrace &trace,
    const std::span<const EulerIntegralQuantities> additional_cell_sources, const EulerGradientAdjustment &adjustment)
{
    if (trace.face_fluxes_.size() != face_areas_.size() || trace.cell_radial_sources_.size() != residual().size())
        throw std::invalid_argument("Euler assembly trace cardinality must match Mesh faces and cells.");
    if (storage_overlaps(additional_cell_sources, trace.face_fluxes()))
        throw std::invalid_argument("Euler assembly trace cannot overlap the additional cell sources.");
    if (linear_ != nullptr && linear_->wall_fit && adjustment)
        throw std::invalid_argument("MeanVariance cannot be combined with a verification gradient adjustment.");
    if (linear_ != nullptr)
        assemble_impl<true, true>(field, assembly_, nullptr, additional_cell_sources, &trace, nullptr, nullptr, nullptr,
                                  nullptr, &adjustment);
    else
    {
        if (adjustment)
            throw std::invalid_argument("Constant Euler assembly has no reconstruction coefficients to adjust.");
        assemble_impl<false, true>(field, assembly_, nullptr, additional_cell_sources, &trace, nullptr, nullptr,
                                   nullptr, nullptr);
    }
}

const AxisymmetricEulerReconstruction *AxisymmetricEulerSpatialOperator::reconstruction() const noexcept
{
    return linear_ ? &linear_->reconstruction : nullptr;
}

std::span<const ConservativeGradient> AxisymmetricEulerSpatialOperator::reconstructed_gradients() const noexcept
{
    return linear_ ? std::span<const ConservativeGradient>{linear_->gradients}
                   : std::span<const ConservativeGradient>{};
}

void AxisymmetricEulerSpatialOperator::set_verification_gradient_adjustment(EulerGradientAdjustment adjustment)
{
    if (!linear_ || !adjustment || linear_->verification_adjustment || linear_->wall_fit)
        throw std::invalid_argument("A verification gradient adjustment requires an unadjusted linear reconstruction.");
    linear_->verification_adjustment = std::move(adjustment);
}

template <bool Linear, bool Traced>
void AxisymmetricEulerSpatialOperator::assemble_impl(
    const ConservativeField &field, EulerSpatialAssembly &output, double *boundary_seconds,
    const std::span<const EulerIntegralQuantities> additional_cell_sources, EulerSpatialAssemblyTrace *trace,
    double *reconstruction_seconds, double *limiting_seconds, double *positivity_seconds, double *interior_seconds,
    const EulerGradientAdjustment *adjustment)
{
    const Mesh &mesh{mesh_.get()};
    if (field.size() != mesh.cell_count() || output.residual_.size() != mesh.cell_count())
        throw std::invalid_argument("Euler field and assembly cardinalities must match Mesh cells.");
    if (&field == &output.residual_)
        throw std::invalid_argument("Euler assembly output must not alias its input field.");
    if (!additional_cell_sources.empty() && additional_cell_sources.size() != field.size())
        throw std::invalid_argument("Euler additional sources must match Mesh cells.");
    if (!output.open_traces_.empty())
    {
        if (output.open_traces_.size() != mesh.face_count())
            throw std::invalid_argument("Open trace storage must match the Euler mesh.");
        if constexpr (Linear)
            if (linear_->quadrature.points_per_face() != 2)
                throw std::invalid_argument("Open trace storage requires the two-point Euler face rule.");
    }
    output.positivity_ = {};
    output.hllc_fallback_ = {};
    output.hllc_fallback_points_.clear();
    if constexpr (Traced)
        trace->hllc_fallback_points_.clear();
    if constexpr (Linear)
    {
        const auto start{reconstruction_seconds != nullptr ? Clock::now() : Clock::time_point{}};
        linear_->reconstruction.compute_gradients(field, linear_->gradients);
        const auto *selected{&linear_->verification_adjustment};
        if constexpr (Traced)
            if (adjustment != nullptr && *adjustment)
                selected = adjustment;
        if (linear_->wall_fit)
            linear_->wall_fit->apply(field, linear_->gradients);
        else if (*selected)
            (*selected)(field, linear_->gradients);
        if (reconstruction_seconds != nullptr)
            *reconstruction_seconds += std::chrono::duration<double>(Clock::now() - start).count();
        if (linear_->limiter.has_value())
        {
            const auto limiter_start{limiting_seconds != nullptr ? Clock::now() : Clock::time_point{}};
            linear_->limiter->apply(field, linear_->gradients);
            if (limiting_seconds != nullptr)
                *limiting_seconds += std::chrono::duration<double>(Clock::now() - limiter_start).count();
        }
        if (positivity_ == EulerPositivity::ConservativeContraction)
        {
            const auto positivity_start{positivity_seconds != nullptr ? Clock::now() : Clock::time_point{}};
            output.positivity_ = AxisymmetricEulerPositivity::apply(mesh, linear_->reconstruction, linear_->quadrature,
                                                                    field, linear_->gradients);
            if (positivity_seconds != nullptr)
                *positivity_seconds += std::chrono::duration<double>(Clock::now() - positivity_start).count();
        }
    }
    auto &residual{output.residual_};
    auto &wave_sums{output.wave_sums_};
    std::fill(wave_sums.begin(), wave_sums.end(), 0.0);
    long double source{};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        double radial{};
        if constexpr (Linear)
            radial = linear_->radial_source(field, cell, gas_);
        else
        {
            const double pressure{gas_.evaluate(field.state(cell)).primitive.pressure};
            radial =
                finite_value(static_cast<long double>(geometry_.cell_radial_source_coefficients()[cell]) * pressure);
        }
        if constexpr (Traced)
            trace->cell_radial_sources_[cell] = radial;
        residual.set_state(cell, {0.0, 0.0, radial, 0.0});
        source += radial;
    }
    output.radial_source_ = finite_value(source);
    long double mass{}, mx{}, mr{}, energy{}, mass_in{}, mass_out{};
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const double area{face_areas_[face]};
        if (area == 0.0)
        {
            if constexpr (Traced)
                trace->face_fluxes_[face] = {};
            continue; // No flux, wave contribution, or axis-area normalization.
        }
        const auto adjacency{mesh.face_adjacencies()[face]};
        const auto area_2d{mesh.face_area_vectors()[face]};
        const double length{mesh.face_lengths()[face]};
        const Vector2 normal{area_2d.x / length, area_2d.y / length};
        const auto numerical = [&](const ConservativeState &left, const auto &right, const Index q) {
            if (adjacency.is_boundary())
            {
                const auto group{mesh.face_boundary_ids()[face]};
                auto *open{output.open_traces_.empty() ? nullptr : &output.open_traces_[face].at(q)};
                if (open)
                    *open = {};
                const auto flux{timed_boundary_flux(left, normal, boundary_conditions_.condition(group), gas_,
                                                    boundary_group_areas_[group], boundary_seconds, open)};
                if constexpr (!Linear)
                    if (open)
                        output.open_traces_[face][1] = *open;
                return flux;
            }
            if (interior_seconds == nullptr)
                return interior_flux_(left, right(), normal, gas_);
            const auto neighbor{right()};
            const auto start{Clock::now()};
            const auto value{interior_flux_(left, neighbor, normal, gas_)};
            *interior_seconds += std::chrono::duration<double>(Clock::now() - start).count();
            return value;
        };
        IntegratedFaceFlux flux;
        const auto add_point = [&](const EulerNumericalFluxResult &value, const double weight, const Index point) {
            flux.add(value, weight);
            if (value.fallback_reason != EulerHllcFailure::None)
            {
                ++output.hllc_fallback_.count.at(static_cast<Index>(value.fallback_reason) - 1);
                const EulerHllcFallbackPoint entry{face, point, value.fallback_reason, value.fallback_flux};
                if (collect_hllc_fallback_points_)
                    output.hllc_fallback_points_.push_back(entry);
                if constexpr (Traced)
                    trace->hllc_fallback_points_.push_back(entry);
            }
        };
        if constexpr (Linear)
        {
            const auto points{linear_->quadrature.face_points(face)};
            for (Index q = 0; q < points.size(); ++q)
            {
                const auto [point, weight]{points[q]};
                const auto point_flux{with_point_context(
                    [&] {
                        return numerical(
                            linear_->evaluate(field, adjacency.owner, point),
                            [&] { return linear_->evaluate(field, adjacency.neighbor, point); }, q);
                    },
                    [&] {
                        auto context{"Euler reconstructed flux on face " + std::to_string(face) + ", point " +
                                     std::to_string(q) + ", owner cell " + std::to_string(adjacency.owner)};
                        if (!adjacency.is_boundary())
                            context += ", neighbor cell " + std::to_string(adjacency.neighbor);
                        return context;
                    })};
                add_point(point_flux, weight, q);
            }
        }
        else
        {
            try
            {
                add_point(numerical(
                              field.state(adjacency.owner), [&] { return field.state(adjacency.neighbor); }, 0),
                          area, 0);
            }
            catch (const EulerHllcModelError &error)
            {
                throw EulerHllcModelError("Euler flux on face " + std::to_string(face) + ": " + error.what());
            }
            catch (const EulerHlleModelError &error)
            {
                throw EulerHlleModelError("Euler flux on face " + std::to_string(face) + ": " + error.what());
            }
            catch (const EulerSlau2ModelError &error)
            {
                throw EulerSlau2ModelError("Euler flux on face " + std::to_string(face) + ": " + error.what());
            }
            catch (const EulerAusmPlusUpModelError &error)
            {
                throw EulerAusmPlusUpModelError("Euler flux on face " + std::to_string(face) + ": " + error.what());
            }
        }

        if constexpr (Traced)
            trace->face_fluxes_[face] = {finite_value(flux.mass), finite_value(flux.momentum_x),
                                         finite_value(flux.momentum_r), finite_value(flux.energy)};
        const double wave{finite_value(flux.wave)};
        wave_sums[adjacency.owner] = finite_value(static_cast<long double>(wave_sums[adjacency.owner]) + wave);
        add_flux(residual, adjacency.owner, flux, -1);
        if (!adjacency.is_boundary())
        {
            add_flux(residual, adjacency.neighbor, flux, 1);
            wave_sums[adjacency.neighbor] =
                finite_value(static_cast<long double>(wave_sums[adjacency.neighbor]) + wave);
        }
        else
        {
            const long double boundary_mass{flux.mass};
            mass += boundary_mass;
            mass_in += std::max(-boundary_mass, 0.0L);
            mass_out += std::max(boundary_mass, 0.0L);
            mx += flux.momentum_x;
            mr += flux.momentum_r;
            energy += flux.energy;
        }
    }
    output.boundary_outflow_ = {finite_value(mass), finite_value(mx), finite_value(mr), finite_value(energy)};
    output.mass_flow_in_ = finite_value(mass_in);
    output.mass_flow_out_ = finite_value(mass_out);
    // Keep the geometric-pressure/face cancellation and the unforced path intact.
    for (Index cell = 0; cell < additional_cell_sources.size(); ++cell)
    {
        const auto rate{residual.state(cell)};
        const auto extra{additional_cell_sources[cell]};
        residual.set_state(cell, {finite_value(static_cast<long double>(rate.density) + extra.mass),
                                  finite_value(static_cast<long double>(rate.momentum_x) + extra.momentum_x),
                                  finite_value(static_cast<long double>(rate.momentum_r) + extra.momentum_r),
                                  finite_value(static_cast<long double>(rate.total_energy_density) + extra.energy)});
    }
}

EulerResidualEvaluation EulerSpatialAssembly::summarize_residual() const
{
    std::array<long double, 4> absolute{};
    for (Index cell = 0; cell < residual_.size(); ++cell)
    {
        const auto value{residual_.state(cell)};
        absolute[0] += std::abs(static_cast<long double>(value.density));
        absolute[1] += std::abs(static_cast<long double>(value.momentum_x));
        absolute[2] += std::abs(static_cast<long double>(value.momentum_r));
        absolute[3] += std::abs(static_cast<long double>(value.total_energy_density));
    }
    return {
        {finite_value(absolute[0]), finite_value(absolute[1]), finite_value(absolute[2]), finite_value(absolute[3])},
        mass_flow_in_,
        mass_flow_out_};
}

} // namespace cfd::detail
