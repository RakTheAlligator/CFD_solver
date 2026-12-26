#include "cfd/compressible/viscous/AxisymmetricViscousAssembly.hpp"

#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"
#include "cfd/mesh/Mesh.hpp"

#include <chrono>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace cfd
{
namespace
{

using Clock = std::chrono::steady_clock;

Clock::time_point tick(const ViscousAssemblyTimings *timings)
{
    return timings ? Clock::now() : Clock::time_point{};
}

double elapsed(const Clock::time_point start)
{
    return std::chrono::duration<double>(Clock::now() - start).count();
}

double checked(const long double value)
{
    if (!std::isfinite(value) || std::abs(value) > std::numeric_limits<double>::max())
        throw std::range_error("Viscous spatial rate is not representable.");
    return static_cast<double>(value);
}

long double dot(const Vector2 a, const Vector2 b)
{
    return static_cast<long double>(a.x) * b.x + static_cast<long double>(a.y) * b.y;
}

void check_trace(const PhysicalPrimitives &trace, const bool require_positive_temperature)
{
    if (!std::isfinite(trace.axial_velocity) || !std::isfinite(trace.radial_velocity))
        throw std::invalid_argument("Viscous face trace requires finite velocities.");
    if (!std::isfinite(trace.temperature) || (require_positive_temperature && !(trace.temperature > 0.0)))
        throw ViscousTemperatureError("Viscous face trace requires positive finite temperature.");
}

struct IntegratedFlux
{
    long double axial{}, radial{}, work{}, heat{};

    void add(const ViscousNormalFlux &flux, const double weight)
    {
        axial += static_cast<long double>(weight) * flux.traction.x;
        radial += static_cast<long double>(weight) * flux.traction.y;
        work += static_cast<long double>(weight) * flux.work;
        heat += static_cast<long double>(weight) * flux.heat_out;
    }

    [[nodiscard]] ViscousNormalFlux value() const
    {
        return {{checked(axial), checked(radial)}, checked(work), checked(heat)};
    }
};

void scatter(ConservativeField &residual, const Index cell, const IntegratedFlux &flux, const int sign)
{
    const auto old{residual.state(cell)};
    residual.set_state(cell,
                       {0, checked(old.momentum_x + sign * flux.axial), checked(old.momentum_r + sign * flux.radial),
                        checked(old.total_energy_density + sign * (flux.work - flux.heat))});
}

} // namespace

ViscousNormalFlux project_viscous_flux(const AxisymmetricViscousStress &stress, const Vector2 velocity,
                                       const Vector2 heat, const Vector2 unit_normal)
{
    const double length{std::hypot(unit_normal.x, unit_normal.y)};
    if (!std::isfinite(length) || std::abs(length - 1) > 64 * std::numeric_limits<double>::epsilon())
        throw std::invalid_argument("Viscous flux requires a finite unit normal.");
    if (!std::isfinite(stress.hoop_normal))
        throw std::invalid_argument("Viscous flux requires a finite stress tensor.");
    const Vector2 traction{checked(dot({stress.axial_normal, stress.axial_radial}, unit_normal)),
                           checked(dot({stress.axial_radial, stress.radial_normal}, unit_normal))};
    return {traction, checked(dot(velocity, traction)), checked(dot(heat, unit_normal))};
}

struct AxisymmetricViscousOperator::Workspace
{
    detail::AxisymmetricEulerQuadrature quadrature;
    ConservativeField residual;
    std::vector<Vector2> normals;
    std::vector<ViscousNormalFlux> faces;
    std::vector<double> hoop;
    std::optional<AxisymmetricPhysicalGradients> gradients;
    std::optional<AxisymmetricViscousWalls> walls;
    std::vector<PhysicalPrimitives> decoded;
    std::vector<PhysicalGradientPolynomial> polynomials;
    Index face_count{}, source_count{}, boundary_count{}, row_count{};
    ViscousNormalFlux boundary;
    bool valid{};

    Workspace(const AxisymmetricGeometry &geometry, const bool stress, const std::optional<PhysicalGradientBasis> basis,
              const std::span<const PhysicalBoundaryRow> rows)
        : quadrature(geometry, detail::EulerFaceRule::GaussTwoPoint), residual(geometry.mesh().cell_count()),
          normals(geometry.mesh().face_count()), faces(normals.size()), hoop(residual.size())
    {
        const auto &mesh{geometry.mesh()};
        for (Index face = 0; face < mesh.face_count(); ++face)
        {
            const auto count{quadrature.face_points(face).size()};
            face_count += count;
            if (mesh.face_adjacencies()[face].is_boundary())
                boundary_count += count;
            if (count != 0)
            {
                const auto area{mesh.face_area_vectors()[face]};
                const double length{mesh.face_lengths()[face]};
                normals[face] = {area.x / length, area.y / length};
            }
        }
        if (stress)
            for (Index cell = 0; cell < residual.size(); ++cell)
                source_count += quadrature.source_points(cell).size();
        if (basis.has_value())
        {
            gradients.emplace(geometry, *basis, PhysicalGradientWeight::InverseDistance, rows);
            for (const auto row : rows)
                if (row != PhysicalBoundaryRow::None)
                    row_count = mesh.face_count();
            decoded.resize(residual.size());
            polynomials.resize(residual.size());
        }
        else if (!rows.empty())
            throw std::invalid_argument("Viscous boundary rows require a prepared physical gradient basis.");
    }
};

AxisymmetricViscousOperator::AxisymmetricViscousOperator(const AxisymmetricGeometry &geometry,
                                                         const ConstantMolecularTransport transport,
                                                         const std::optional<PhysicalGradientBasis> basis,
                                                         const std::span<const PhysicalBoundaryRow> boundary_rows,
                                                         const ViscousTemperatureContract temperature)
    : mesh_(geometry.mesh()), transport_(transport), temperature_contract_(temperature)
{
    if (temperature != ViscousTemperatureContract::PositiveTrace &&
        temperature != ViscousTemperatureContract::ConstantTransport)
        throw std::invalid_argument("Unknown viscous temperature contract.");
    const bool stress{transport.dynamic_viscosity() > 0};
    if (stress || transport.thermal_conductivity() > 0)
        work_ = std::make_unique<Workspace>(geometry, stress, basis, boundary_rows);
}

AxisymmetricViscousOperator::AxisymmetricViscousOperator(const AxisymmetricGeometry &geometry,
                                                         const ConstantMolecularTransport transport,
                                                         const ViscousWallConfiguration walls,
                                                         const ViscousTemperatureContract temperature)
    : AxisymmetricViscousOperator(geometry, transport, AxisymmetricViscousWalls::validate(geometry.mesh(), walls), {},
                                  temperature)
{
    if (work_)
        work_->walls.emplace(geometry, work_->quadrature, walls);
}

AxisymmetricViscousOperator::~AxisymmetricViscousOperator() = default;

const detail::AxisymmetricEulerQuadrature &AxisymmetricViscousOperator::quadrature() const
{
    if (!work_)
        throw std::logic_error("Viscous quadrature is unavailable with disabled transport.");
    return work_->quadrature;
}

Index AxisymmetricViscousOperator::face_sample_count() const noexcept
{
    return work_ ? work_->face_count : 0;
}

Index AxisymmetricViscousOperator::source_sample_count() const noexcept
{
    return work_ ? work_->source_count : 0;
}

Index AxisymmetricViscousOperator::boundary_sample_count() const noexcept
{
    return work_ ? work_->boundary_count : 0;
}

std::size_t AxisymmetricViscousOperator::workspace_bytes() const noexcept
{
    if (!work_)
        return 0;
    const auto &w{*work_};
    const auto fit{w.gradients ? w.gradients->storage_bytes() : PhysicalGradientStorage{}};
    return sizeof(Workspace) + w.residual.size() * 4 * sizeof(double) + w.normals.capacity() * sizeof(Vector2) +
           w.faces.capacity() * sizeof(ViscousNormalFlux) + w.hoop.capacity() * sizeof(double) +
           w.decoded.capacity() * sizeof(PhysicalPrimitives) +
           w.polynomials.capacity() * sizeof(PhysicalGradientPolynomial) + fit.cell_tables + fit.face_tables +
           fit.stencil_entries + w.quadrature.storage_bytes() + (w.walls ? w.walls->storage_bytes() : 0);
}

AxisymmetricViscousOperator::Workspace &AxisymmetricViscousOperator::fitted_workspace()
{
    auto &w{*work_};
    w.valid = false;
    if (!w.gradients.has_value())
        throw std::logic_error("Viscous operator has no prepared physical gradient basis.");
    return w;
}

const AxisymmetricViscousOperator::Workspace &AxisymmetricViscousOperator::assembled_workspace() const
{
    if (!work_ || !work_->valid)
        throw std::logic_error("Viscous rates require a successful active assembly.");
    return *work_;
}

const ConservativeField &AxisymmetricViscousOperator::residual() const
{
    return assembled_workspace().residual;
}

std::span<const ViscousNormalFlux> AxisymmetricViscousOperator::face_fluxes() const
{
    return assembled_workspace().faces;
}

std::span<const double> AxisymmetricViscousOperator::hoop_sources() const
{
    return assembled_workspace().hoop;
}

ViscousNormalFlux AxisymmetricViscousOperator::boundary_flux() const
{
    return assembled_workspace().boundary;
}

bool AxisymmetricViscousOperator::has_open_boundaries() const noexcept
{
    return work_ && work_->walls && work_->walls->has_open();
}

std::span<const ViscousWallPatch> AxisymmetricViscousOperator::wall_patches() const noexcept
{
    return work_ && work_->walls ? work_->walls->patches() : std::span<const ViscousWallPatch>{};
}

void AxisymmetricViscousOperator::require_compatible_walls(const EulerBoundaryConditions &convective) const
{
    if (work_ && work_->walls)
        work_->walls->require_compatible(convective);
}

ViscousWallLoad AxisymmetricViscousOperator::wall_load(const Index face,
                                                       const detail::EulerSpatialAssemblyTrace &convective) const
{
    const auto &w{assembled_workspace()};
    const auto fluxes{convective.face_fluxes()};
    if (!w.walls || !w.walls->is_wall(face) || fluxes.size() != w.faces.size())
        throw std::invalid_argument("Wall load requires a solid face and a compatible Euler trace.");
    const auto pressure{fluxes[face]};
    if (pressure.mass != 0 || pressure.energy != 0)
        throw std::invalid_argument("Wall load requires an impermeable Euler pressure flux.");
    return {{-pressure.momentum_x, -pressure.momentum_r}, w.faces[face].traction, w.faces[face].heat_out};
}

void AxisymmetricViscousOperator::assemble_exact(const std::span<const PhysicalGradientSample> faces,
                                                 const std::span<const PhysicalGradientSample> source,
                                                 ViscousAssemblyTimings *timings)
{
    if (timings)
        *timings = {};
    if (!work_)
        return;
    auto &w{*work_};
    w.valid = false;
    if (w.walls || faces.size() != w.face_count || source.size() != w.source_count)
        throw std::invalid_argument("Exact data require an analytic assembly and matching face and source samples.");
    Index f{}, s{};
    assemble_impl(
        w, [&](Index, const FaceAdjacency &, Point2, Index) { return PhysicalBoundarySample{faces[f++], false}; },
        [&](Index, Point2) { return source[s++].velocity_gradient; }, timings);
}

void AxisymmetricViscousOperator::assemble_primitives(const std::span<const PhysicalPrimitives> means,
                                                      const ViscousBoundarySamples boundary,
                                                      ViscousAssemblyTimings *timings)
{
    assemble_fitted(means, boundary, nullptr, timings);
}

void AxisymmetricViscousOperator::assemble_fitted(const std::span<const PhysicalPrimitives> means,
                                                  const ViscousBoundarySamples boundary,
                                                  const CaloricallyPerfectGas *gas, ViscousAssemblyTimings *timings)
{
    if (timings)
        *timings = {};
    if (!work_)
        return;
    auto &w{fitted_workspace()};
    if (boundary.rows.size() != w.row_count || boundary.traces.size() != (w.walls ? 0 : w.boundary_count))
        throw std::invalid_argument("Viscous boundary data do not match the prepared faces and quadrature.");
    if (has_open_boundaries() && (gas == nullptr || boundary.open_traces.size() != w.faces.size()))
        throw std::invalid_argument("Open viscous assembly requires gas and the matching Euler open traces.");
    if (!w.gradients.has_value())
        throw std::logic_error("Missing physical gradient basis.");
    const auto &gradients{*w.gradients};
    const auto start{tick(timings)};
    gradients.fit_into(means, w.polynomials, boundary.rows);
    if (timings)
        timings->fitting = elapsed(start);
    Index b{};
    assemble_impl(
        w,
        [&](const Index face, const FaceAdjacency &adj, const Point2 point, const Index q) {
            if (!adj.is_boundary())
                return PhysicalBoundarySample{gradients.sample_internal_face(face, point, w.polynomials), false};
            auto sample{gradients.sample_cell(adj.owner, point, w.polynomials[adj.owner])};
            if (w.walls)
            {
                if (w.walls->is_open(face))
                {
                    const auto &e{boundary.open_traces[face].at(q)};
                    if (!e.available)
                        throw std::invalid_argument("Missing Euler trace at a prepared open face point.");
                    const auto state{gas->evaluate(e.conservative)};
                    const PhysicalOpenTrace incoming{
                        {state.primitive.velocity_x, state.primitive.velocity_r, state.thermodynamics.temperature},
                        e.normal_mach};
                    return w.walls->boundary_sample(face, q, point.y, means, sample, &incoming);
                }
                return w.walls->boundary_sample(face, q, point.y, means, sample);
            }
            sample.value = boundary.traces[b++];
            return PhysicalBoundarySample{sample, false};
        },
        [&](const Index cell, const Point2 point) {
            return gradients.sample_cell(cell, point, w.polynomials[cell]).velocity_gradient;
        },
        timings);
}

void AxisymmetricViscousOperator::assemble_conservative(const ConservativeField &state,
                                                        const CaloricallyPerfectGas &gas,
                                                        const ViscousBoundarySamples boundary,
                                                        ViscousAssemblyTimings *timings)
{
    if (timings)
        *timings = {};
    if (!work_)
        return;
    auto &w{fitted_workspace()};
    const auto start{tick(timings)};
    decode_physical_primitives(state, gas, w.decoded);
    const double conversion{timings ? elapsed(start) : 0.0};
    assemble_fitted(w.decoded, boundary, &gas, timings);
    if (timings)
        timings->decoding = conversion;
}

template <class FaceSample, class CellSample>
void AxisymmetricViscousOperator::assemble_impl(Workspace &w, const FaceSample &face_sample,
                                                const CellSample &cell_sample, ViscousAssemblyTimings *timings)
{
    const auto &mesh{mesh_.get()};
    auto start{tick(timings)};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        long double rate{};
        if (w.source_count != 0)
            for (const auto &[point, weight] : w.quadrature.source_points(cell))
                rate -=
                    static_cast<long double>(weight) * stokes_stress(cell_sample(cell, point), transport_).hoop_normal;
        w.hoop[cell] = checked(rate);
        w.residual.set_state(cell, {0, 0, w.hoop[cell], 0});
    }
    if (timings)
        timings->hoop = elapsed(start);
    start = tick(timings);
    IntegratedFlux boundary{};
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        w.faces[face] = {};
        const auto points{w.quadrature.face_points(face)};
        if (points.empty())
            continue;
        const auto adj{mesh.face_adjacencies()[face]};
        const bool historical_temperature_check{temperature_contract_ == ViscousTemperatureContract::PositiveTrace};
        IntegratedFlux flux{};
        for (Index q = 0; q < points.size(); ++q)
        {
            const auto [point, weight]{points[q]};
            const auto [sample, insulated]{face_sample(face, adj, point, q)};
            check_trace(sample.value, historical_temperature_check || (adj.is_boundary() && !insulated));
            flux.add(
                project_viscous_flux(stokes_stress(sample.velocity_gradient, transport_),
                                     {sample.value.axial_velocity, sample.value.radial_velocity},
                                     insulated ? Vector2{} : fourier_heat_flux(sample.temperature_gradient, transport_),
                                     w.normals[face]),
                weight);
        }
        w.faces[face] = flux.value();
        scatter(w.residual, adj.owner, flux, 1);
        if (adj.is_boundary())
            boundary.add(w.faces[face], 1);
        else
            scatter(w.residual, adj.neighbor, flux, -1);
    }
    w.boundary = boundary.value();
    w.valid = true;
    if (timings)
        timings->faces = elapsed(start);
}

const ConservativeField &assemble_frozen_compressible(detail::AxisymmetricEulerSpatialOperator &euler,
                                                      const ConservativeField &state,
                                                      AxisymmetricViscousOperator *viscous, ConservativeField *total,
                                                      const ViscousBoundarySamples boundary,
                                                      detail::EulerSpatialAssemblyTrace *trace)
{
    const auto assemble_euler = [&] {
        if (trace)
            euler.assemble_traced(state, *trace);
        else
            euler.assemble(state);
    };
    if (viscous == nullptr || !viscous->active())
    {
        assemble_euler();
        return euler.residual();
    }
    if (!viscous->matches(euler.mesh()) || total == nullptr || total->size() != state.size() || total == &state ||
        total == &euler.residual())
        throw std::invalid_argument("Coupled frozen assembly requires a common mesh and distinct output.");
    viscous->require_compatible_walls(euler.boundaries());
    if (viscous->has_open_boundaries())
    {
        euler.prepare_open_traces();
        assemble_euler();
        viscous->assemble_conservative(state, euler.gas(),
                                       {boundary.rows, boundary.traces, euler.assembly().open_traces()});
    }
    else
    {
        viscous->assemble_conservative(state, euler.gas(), boundary);
        assemble_euler();
    }
    const auto &rate{viscous->residual()};
    if (total == &rate)
        throw std::invalid_argument("Coupled output must not alias the viscous residual.");
    for (Index cell = 0; cell < state.size(); ++cell)
    {
        const auto c{euler.residual().state(cell)}, v{rate.state(cell)};
        total->set_state(cell, {c.density, checked(static_cast<long double>(c.momentum_x) + v.momentum_x),
                                checked(static_cast<long double>(c.momentum_r) + v.momentum_r),
                                checked(static_cast<long double>(c.total_energy_density) + v.total_energy_density)});
    }
    return *total;
}

} // namespace cfd
