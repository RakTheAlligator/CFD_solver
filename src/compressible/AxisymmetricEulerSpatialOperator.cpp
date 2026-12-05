#include "cfd/compressible/detail/AxisymmetricEulerSpatialOperator.hpp"

#include "EulerFiniteValue.hpp"
#include "cfd/compressible/EulerCharacteristicBoundaryFlux.hpp"
#include "cfd/compressible/EulerFarfieldBoundaryFlux.hpp"
#include "cfd/compressible/EulerFlux.hpp"
#include "cfd/compressible/EulerSlipWallFlux.hpp"
#include "cfd/mesh/Mesh.hpp"

#include <algorithm>
#include <chrono>
#include <limits>
#include <string>
#include <utility>

namespace cfd::detail
{
namespace
{
using Clock = std::chrono::steady_clock;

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

RusanovFluxResult boundary_flux(const ConservativeState &inside, const Vector2 normal,
                                const EulerBoundaryCondition &condition, const CaloricallyPerfectGas &gas,
                                const double group_area)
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
        return {farfield.flux, farfield.maximum_wave_speed};
    }
    case EulerBoundaryConditionType::TotalConditionsInlet:
    case EulerBoundaryConditionType::MassFlowInlet:
    case EulerBoundaryConditionType::SupersonicInlet:
    case EulerBoundaryConditionType::PressureOutlet:
    case EulerBoundaryConditionType::SupersonicOutlet: {
        const auto open{compute_euler_characteristic_boundary_flux(inside, normal, condition, gas, group_area)};
        return {open.flux, open.maximum_wave_speed};
    }
    }
    throw std::runtime_error("Unexpected zero-area Axis flux evaluation.");
}

RusanovFluxResult timed_boundary_flux(const ConservativeState &inside, const Vector2 normal,
                                      const EulerBoundaryCondition &condition, const CaloricallyPerfectGas &gas,
                                      const double group_area, double *seconds)
{
    const auto start{seconds != nullptr ? Clock::now() : Clock::time_point{}};
    const auto flux{boundary_flux(inside, normal, condition, gas, group_area)};
    if (seconds != nullptr)
        *seconds += std::chrono::duration<double>(Clock::now() - start).count();
    return flux;
}

void add_flux(ConservativeField &residual, const Index cell, const EulerFlux &flux, const double signed_area)
{
    auto value{residual.state(cell)};
    value.density =
        finite_value(static_cast<long double>(value.density) + signed_area * static_cast<long double>(flux.mass));
    value.momentum_x = finite_value(static_cast<long double>(value.momentum_x) +
                                    signed_area * static_cast<long double>(flux.momentum_x));
    value.momentum_r = finite_value(static_cast<long double>(value.momentum_r) +
                                    signed_area * static_cast<long double>(flux.momentum_r));
    value.total_energy_density = finite_value(static_cast<long double>(value.total_energy_density) +
                                              signed_area * static_cast<long double>(flux.energy));
    residual.set_state(cell, value);
}

} // namespace

AxisymmetricEulerSpatialOperator::AxisymmetricEulerSpatialOperator(BorrowedMesh mesh_ref, CaloricallyPerfectGas gas,
                                                                   EulerBoundaryConditions conditions)
    : mesh_(mesh_ref), geometry_(mesh_ref), gas_(gas), boundary_conditions_(std::move(conditions)),
      residual_(mesh_ref.get().cell_count()), wave_sums_(mesh_ref.get().cell_count()),
      face_areas_(mesh_ref.get().face_count()), boundary_group_areas_(mesh_ref.get().boundary_groups().size())
{
    const Mesh &mesh{mesh_ref.get()};
    validate_boundary_geometry(mesh, boundary_conditions_);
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
}

void AxisymmetricEulerSpatialOperator::validate_boundary_state(const Mesh &mesh, const ConservativeField &field,
                                                               const Index face) const
{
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
                                                const std::span<const EulerIntegralQuantities> additional_cell_sources)
{
    const Mesh &mesh{mesh_.get()};
    if (field.size() != mesh.cell_count())
        throw std::invalid_argument("Euler field cardinality must match Mesh cells.");
    if (!additional_cell_sources.empty() && additional_cell_sources.size() != field.size())
        throw std::invalid_argument("Euler additional sources must match Mesh cells.");
    std::fill(wave_sums_.begin(), wave_sums_.end(), 0.0);
    long double source{};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const double pressure{gas_.evaluate(field.state(cell)).primitive.pressure};
        const double radial{
            finite_value(static_cast<long double>(geometry_.cell_radial_source_coefficients()[cell]) * pressure)};
        residual_.set_state(cell, {0.0, 0.0, radial, 0.0});
        source += radial;
    }
    radial_source_ = finite_value(source);
    long double mass{}, mx{}, mr{}, energy{}, mass_in{}, mass_out{};
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const double area{face_areas_[face]};
        if (area == 0.0)
            continue; // No flux, wave contribution, or axis-area normalization.
        const auto adjacency{mesh.face_adjacencies()[face]};
        const auto area_2d{mesh.face_area_vectors()[face]};
        const double length{mesh.face_lengths()[face]};
        const Vector2 normal{area_2d.x / length, area_2d.y / length};
        const auto left{field.state(adjacency.owner)};
        const auto numerical{
            adjacency.is_boundary()
                ? timed_boundary_flux(left, normal, boundary_conditions_.condition(mesh.face_boundary_ids()[face]),
                                      gas_, boundary_group_areas_[mesh.face_boundary_ids()[face]], boundary_seconds)
                : compute_rusanov_flux(left, field.state(adjacency.neighbor), normal, gas_)};
        const double wave{finite_value(static_cast<long double>(area) * numerical.maximum_wave_speed)};
        wave_sums_[adjacency.owner] = finite_value(static_cast<long double>(wave_sums_[adjacency.owner]) + wave);
        add_flux(residual_, adjacency.owner, numerical.flux, -area);
        if (!adjacency.is_boundary())
        {
            add_flux(residual_, adjacency.neighbor, numerical.flux, area);
            wave_sums_[adjacency.neighbor] =
                finite_value(static_cast<long double>(wave_sums_[adjacency.neighbor]) + wave);
        }
        else
        {
            const long double boundary_mass{static_cast<long double>(area) * numerical.flux.mass};
            mass += boundary_mass;
            mass_in += std::max(-boundary_mass, 0.0L);
            mass_out += std::max(boundary_mass, 0.0L);
            mx += static_cast<long double>(area) * numerical.flux.momentum_x;
            mr += static_cast<long double>(area) * numerical.flux.momentum_r;
            energy += static_cast<long double>(area) * numerical.flux.energy;
        }
    }
    boundary_outflow_ = {finite_value(mass), finite_value(mx), finite_value(mr), finite_value(energy)};
    mass_flow_in_ = finite_value(mass_in);
    mass_flow_out_ = finite_value(mass_out);
    // Keep the geometric-pressure/face cancellation and the unforced path intact.
    for (Index cell = 0; cell < additional_cell_sources.size(); ++cell)
    {
        const auto rate{residual_.state(cell)};
        const auto extra{additional_cell_sources[cell]};
        residual_.set_state(cell, {finite_value(static_cast<long double>(rate.density) + extra.mass),
                                   finite_value(static_cast<long double>(rate.momentum_x) + extra.momentum_x),
                                   finite_value(static_cast<long double>(rate.momentum_r) + extra.momentum_r),
                                   finite_value(static_cast<long double>(rate.total_energy_density) + extra.energy)});
    }
}

EulerResidualEvaluation AxisymmetricEulerSpatialOperator::summarize_residual() const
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
