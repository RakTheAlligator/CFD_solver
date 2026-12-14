#include "../common/VerificationStatistics.hpp"
#include "../common/VolumeErrorNorms.hpp"
#include "cfd/compressible/boundary/EulerFarfieldBoundaryFlux.hpp"
#include "cfd/compressible/boundary/EulerSlipWallFlux.hpp"
#include "cfd/compressible/solvers/AxisymmetricEulerSolver.hpp"
#include "cfd/compressible/solvers/AxisymmetricEulerSteadySolver.hpp"
#include "cfd/io/EulerCheckpoint.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "support/AxisymmetricEulerDiagnostics.hpp"
#include "support/EulerCheckpointArguments.hpp"
#include "support/EulerLimiterArguments.hpp"
#include "support/EulerLuSgsSteady.hpp"
#include "support/EulerSteadyNumericalArguments.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <memory>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace
{
using namespace cfd;
using namespace cfd::verification;
using Clock = std::chrono::steady_clock;
using Norms = std::array<VolumeErrorNorms, 4>;

enum class Region : std::uint8_t
{
    all,
    interior,
    boundary,
    axis_row,
    axis_strip,
    interface_layer,
    interface_strip,
    tri,
    quad,
    corner_patch,
    corner_cell,
    axis_second,
    axis_third,
    axis_corner_patch,
    count
};

constexpr Index region_index(const Region value)
{
    return static_cast<Index>(value);
}

constexpr Index region_count{region_index(Region::count)};

constexpr std::array<const char *, region_count> regions{
    "all", "interior", "boundary",     "axis_row",    "axis_strip",  "interface_layer", "interface_strip",
    "tri", "quad",     "corner_patch", "corner_cell", "axis_second", "axis_third",      "axis_corner_patch"};
using RegionMask = std::array<bool, region_count>;
using RegionalNorms = std::array<std::optional<Norms>, region_count>;
constexpr std::array equations{"rho", "rhou", "rhov", "rhoE"};
constexpr std::array sides{"left", "right", "outer", "inner"};
constexpr std::array<Index, 4> levels{8, 16, 32, 64};
constexpr double final_time{.125};
constexpr double balance_tolerance{5e-12};
constexpr long double reference_tolerance{2e-13L};
const CaloricallyPerfectGas gas{mms_gamma, 1.0};

double seconds(const Clock::time_point start)
{
    return std::chrono::duration<double>(Clock::now() - start).count();
}

MmsComponents components(const EulerIntegralQuantities &u)
{
    return {u.mass, u.momentum_x, u.momentum_r, u.energy};
}

MmsComponents components(const ConservativeState &u)
{
    return {u.density, u.momentum_x, u.momentum_r, u.total_energy_density};
}

std::array<double, 4> difference(const ConservativeState &a, const ConservativeState &b)
{
    return {a.density - b.density, a.momentum_x - b.momentum_x, a.momentum_r - b.momentum_r,
            a.total_energy_density - b.total_energy_density};
}

MmsComponents integrate_field(const ConservativeField &field, const std::span<const double> volumes)
{
    MmsComponents integral{};
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        const auto u{components(field.state(cell))};
        for (Index n = 0; n < u.size(); ++n)
            integral[n] += volumes[cell] * u[n];
    }
    return integral;
}

struct Reference
{
    explicit Reference(const Index size) : state(size), volumes(size), sources(size), geometric_source(size)
    {
    }

    ConservativeField state;
    std::vector<double> volumes;
    std::vector<EulerIntegralQuantities> sources;
    std::vector<long double> geometric_source;
    MmsComponents total_source{};
    long double source_oracle_defect{};
    long double volume_defect{};
};

Reference prepare_reference(const Mesh &mesh, const bool axis)
{
    Reference ref{mesh.cell_count()};
    constexpr auto two_pi{2 * std::numbers::pi_v<long double>};
    const double inner{axis ? 0.0 : .25};
    std::array<long double, 4> forcing_magnitude{};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto projection{integrate_axisymmetric_cell<5>(mesh, cell, [](long double x, long double r) {
            const auto q{mms_primitive(x, r)};
            const auto u{mms_conservative(q)};
            return std::array{u[0], u[1], u[2], u[3], q.p};
        })};
        const auto source{integrate_axisymmetric_cell<4>(mesh, cell, mms_weighted_source)};
        const auto average{projection.volume_average()};
        ref.state.set_state(cell, {static_cast<double>(average[0]), static_cast<double>(average[1]),
                                   static_cast<double>(average[2]), static_cast<double>(average[3])});
        ref.volumes[cell] = static_cast<double>(projection.volume);
        ref.geometric_source[cell] = two_pi * projection.meridional[4];
        ref.sources[cell] = {
            static_cast<double>(two_pi * source.meridional[0]), static_cast<double>(two_pi * source.meridional[1]),
            static_cast<double>(two_pi * source.meridional[2]), static_cast<double>(two_pi * source.meridional[3])};

        // Independently integrate physical face fluxes on the CCW polygon.
        // The polygon moment follows Green's formula for the integral of r.
        const auto offsets{mesh.cell_node_offsets()};
        const auto ids{mesh.cell_nodes().subspan(offsets[cell], offsets[cell + 1] - offsets[cell])};
        const long double x0{mesh.nodes()[ids.front()].x};
        MmsComponents flux_sum{}, flux_scale{};
        long double radius_moment{};
        for (Index edge = 0; edge < ids.size(); ++edge)
        {
            const auto a{mesh.nodes()[ids[edge]]}, b{mesh.nodes()[ids[(edge + 1) % ids.size()]]};
            const double dx{b.x - a.x}, dr{b.y - a.y}, length{std::hypot(dx, dr)};
            radius_moment += (a.y + static_cast<long double>(b.y)) * ((a.x - x0) * b.y - (b.x - x0) * a.y) / 6;
            const auto face_flux{mms_exact_face_flux(a, b, {dr / length, -dx / length})};
            for (Index n = 0; n < equations.size(); ++n)
            {
                flux_sum[n] += face_flux[n];
                flux_scale[n] += std::abs(face_flux[n]);
            }
        }
        const long double exact_volume{two_pi * radius_moment};
        ref.volume_defect = std::max(ref.volume_defect, std::abs(projection.volume / exact_volume - 1));
        for (Index n = 0; n < equations.size(); ++n)
        {
            const long double geometric{n == 2 ? ref.geometric_source[cell] : 0};
            const long double oracle{flux_sum[n] - geometric};
            const long double value{two_pi * source.meridional[n]};
            const long double scale{std::max(exact_volume, flux_scale[n] + geometric)};
            ref.source_oracle_defect = std::max(ref.source_oracle_defect, std::abs(value - oracle) / scale);
            ref.total_source[n] += oracle;
            forcing_magnitude[n] += std::abs(value);
        }
    }
    const std::array domain{Point2{0, inner}, Point2{1, inner}, Point2{1, 1}, Point2{0, 1}};
    const auto exact{integrate_axisymmetric_cell<4>(
        domain, [](long double x, long double r) { return mms_conservative(mms_primitive(x, r)); })};
    const auto projected{integrate_field(ref.state, ref.volumes)};
    for (Index n = 0; n < equations.size(); ++n)
        if (std::abs(projected[n] - exact.revolved[n]) > reference_tolerance * exact.volume)
            throw std::runtime_error("MMS cell averages do not recover the whole-domain conservative integral.");
    if (ref.source_oracle_defect > reference_tolerance || ref.volume_defect > reference_tolerance ||
        std::ranges::min(forcing_magnitude) <= 0)
        throw std::runtime_error("MMS reference failed the independent face, volume or source-coverage check.");
    return ref;
}

std::vector<RegionMask> region_masks(const Mesh &mesh, const double h, const bool axis, const bool hybrid,
                                     const bool corners)
{
    constexpr double width{.125}, interface_x{.5};
    const double inner{axis ? 0.0 : .25};
    const auto offsets{mesh.cell_node_offsets()};
    std::vector<RegionMask> masks(mesh.cell_count());
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        double xmin{1}, xmax{}, rmin{1}, rmax{};
        for (const auto node : mesh.cell_nodes().subspan(offsets[cell], offsets[cell + 1] - offsets[cell]))
        {
            const auto [x, r]{mesh.nodes()[node]};
            xmin = std::min(xmin, x);
            xmax = std::max(xmax, x);
            rmin = std::min(rmin, r);
            rmax = std::max(rmax, r);
        }
        auto &mask{masks[cell]};
        mask[region_index(Region::all)] = true;
        mask[region_index(Region::interior)] =
            xmin >= width && xmax <= 1 - width && rmin >= inner + width && rmax <= 1 - width;
        mask[region_index(Region::axis_row)] = axis && rmax <= h;
        mask[region_index(Region::axis_strip)] = axis && rmax <= width;
        mask[region_index(Region::interface_strip)] =
            hybrid && xmin >= interface_x - width && xmax <= interface_x + width;
        mask[region_index(Region::tri)] = hybrid && mesh.cell_types()[cell] == CellType::Triangle;
        mask[region_index(Region::quad)] = hybrid && mesh.cell_types()[cell] == CellType::Quadrilateral;
        mask[region_index(Region::corner_patch)] = corners && xmin >= 1 - width && rmin >= 1 - width;
        mask[region_index(Region::corner_cell)] = corners && xmax == 1 && rmax == 1;
        mask[region_index(Region::axis_second)] = corners && axis && rmin == h && rmax == 2 * h;
        mask[region_index(Region::axis_third)] = corners && axis && rmin == 2 * h && rmax == 3 * h;
    }
    Index joints{};
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto [owner, neighbor]{mesh.face_adjacencies()[face]};
        if (neighbor == invalid_index)
        {
            const auto ids{mesh.faces()[face].node_ids};
            const bool zero_axis_face{mesh.nodes()[ids[0]].y == 0 && mesh.nodes()[ids[1]].y == 0};
            masks[owner][region_index(Region::boundary)] |= !zero_axis_face;
        }
        else if (mesh.cell_types()[owner] != mesh.cell_types()[neighbor])
        {
            for (const auto node : mesh.faces()[face].node_ids)
                if (mesh.nodes()[node].x != interface_x)
                    throw std::runtime_error("MMS mixed face is outside the fixed interface.");
            ++joints;
            masks[owner][region_index(Region::interface_layer)] =
                masks[neighbor][region_index(Region::interface_layer)] = true;
        }
    }
    const Index expected{hybrid ? static_cast<Index>((1 - inner) / h) : 0};
    if (joints != expected)
        throw std::runtime_error("MMS mixed interface has an unexpected number of faces.");
    return masks;
}

void emit_norms(const char *kind, const Index nx, const char *region, const Norms &norm)
{
    for (Index n = 0; n < equations.size(); ++n)
        std::cout << kind << ',' << nx << ',' << region << ',' << equations[n] << ',' << norm[n].l1 << ','
                  << norm[n].rms << ',' << norm[n].linf << '\n';
}

struct RegionErrors
{
    void add(const RegionMask &mask, const double volume, const std::array<double, 4> &error)
    {
        for (Index i = 0; i < regions.size(); ++i)
            if (mask[i])
            {
                norms[i].add(volume, error);
                ++counts[i];
            }
    }

    RegionalNorms report(const char *kind, const Index nx) const
    {
        RegionalNorms result{};
        for (Index i = 0; i < regions.size(); ++i)
            if (counts[i] != 0)
            {
                const auto norm{norms[i].finish()};
                emit_norms(kind, nx, regions[i], norm);
                result[i] = norm;
            }
        return result;
    }

    std::array<Index, region_count> counts{};
    std::array<VolumeErrorAccumulator<4>, region_count> norms;
};

std::vector<MmsComponents> measure_boundary_fluxes(const Mesh &mesh, const EulerBoundaryConditions &bc,
                                                   const Reference &ref, const std::span<const double> face_areas,
                                                   const Index nx, const bool axis)
{
    std::array<VolumeErrorAccumulator<4>, sides.size()> boundary;
    std::vector<MmsComponents> defects(mesh.cell_count());
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto adjacency{mesh.face_adjacencies()[face]};
        if (!adjacency.is_boundary() || face_areas[face] == 0)
            continue;
        const auto ids{mesh.faces()[face].node_ids};
        const auto a{mesh.nodes()[ids[0]]}, b{mesh.nodes()[ids[1]]};
        const auto normal{a.x == b.x ? Vector2{a.x == 0 ? -1.0 : 1.0, 0} : Vector2{0, a.y == 1 ? 1.0 : -1.0}};
        const Index side{normal.x < 0 ? 0U : normal.x > 0 ? 1U : normal.y > 0 ? 2U : 3U};
        const auto &condition{bc.condition(mesh.face_boundary_ids()[face])};
        const auto state{ref.state.state(adjacency.owner)};
        const auto numerical{condition.type() == EulerBoundaryConditionType::SlipWall
                                 ? compute_euler_slip_wall_flux(state, normal, gas).flux
                                 : compute_euler_farfield_boundary_flux(state, normal, condition, gas).flux};
        const auto exact{mms_exact_face_flux(a, b, normal)};
        const long double area{std::numbers::pi_v<long double> * (a.y + b.y) * std::hypot(a.x - b.x, a.y - b.y)};
        const MmsComponents densities{numerical.mass, numerical.momentum_x, numerical.momentum_r, numerical.energy};
        std::array<double, 4> error{};
        for (Index n = 0; n < error.size(); ++n)
        {
            const long double defect{area * densities[n] - exact[n]};
            defects[adjacency.owner][n] += defect;
            error[n] = static_cast<double>(defect / area);
        }
        boundary[side].add(static_cast<double>(area), error);
    }
    for (Index i = 0; i < (axis ? 3 : sides.size()); ++i)
        emit_norms("boundary_flux", nx, sides[i], boundary[i].finish());
    return defects;
}

void frozen_diagnostics(const Mesh &mesh, const EulerBoundaryConditions &bc, const Reference &ref, const Index nx,
                        const bool axis, const std::span<const RegionMask> masks)
{
    detail::AxisymmetricEulerSpatialOperator op{mesh, gas, bc};
    op.assemble(ref.state, nullptr, ref.sources);
    const auto boundary_defects{measure_boundary_fluxes(mesh, bc, ref, op.face_areas(), nx, axis)};
    RegionErrors residual, geometric, flux, without_boundary_flux_error;
    long double volume_defect{}, area_defect{}, geometric_sum{};
    MmsComponents residual_sum{};
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto ids{mesh.faces()[face].node_ids};
        const auto a{mesh.nodes()[ids[0]]}, b{mesh.nodes()[ids[1]]};
        const long double exact_area{std::numbers::pi_v<long double> * (a.y + b.y) * std::hypot(a.x - b.x, a.y - b.y)};
        const auto actual{op.face_areas()[face]};
        if (exact_area == 0 && actual != 0)
            throw std::runtime_error("MMS axis face has nonzero area.");
        if (exact_area > 0)
            area_defect = std::max(area_defect, std::abs(actual / exact_area - 1));
    }
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto &mask{masks[cell]};
        const double vol{ref.volumes[cell]};
        volume_defect =
            std::max(volume_defect, std::abs(static_cast<long double>(op.geometry().cell_volumes()[cell]) / vol - 1));
        const auto rates{components(op.residual().state(cell))};
        const long double geometric_rate{op.geometry().cell_radial_source_coefficients()[cell] *
                                         gas.evaluate(ref.state.state(cell)).primitive.pressure};
        geometric_sum += geometric_rate;
        const double source_delta{static_cast<double>((geometric_rate - ref.geometric_source[cell]) / vol)};
        for (Index n = 0; n < equations.size(); ++n)
            residual_sum[n] += rates[n];
        const std::array total{static_cast<double>(rates[0] / vol), static_cast<double>(rates[1] / vol),
                               static_cast<double>(rates[2] / vol), static_cast<double>(rates[3] / vol)};
        residual.add(mask, vol, total);
        geometric.add(mask, vol, {0, 0, source_delta, 0});
        const std::array divergence{total[0], total[1], total[2] - source_delta, total[3]};
        flux.add(mask, vol, divergence);
        auto internal{divergence};
        // Undo the boundary part of -div(F_num - F_exact) for diagnostics only.
        for (Index n = 0; n < internal.size(); ++n)
            internal[n] += static_cast<double>(boundary_defects[cell][n] / vol);
        without_boundary_flux_error.add(mask, vol, internal);
    }
    if (volume_defect > reference_tolerance || area_defect > reference_tolerance)
        throw std::runtime_error("MMS production measures differ from the independent reference.");
    const auto outflow{components(op.boundary_outflow())};
    std::cout << "frozen_balance," << nx;
    for (Index n = 0; n < equations.size(); ++n)
    {
        const auto defect{residual_sum[n] + outflow[n] - (n == 2 ? geometric_sum : 0) - ref.total_source[n]};
        if (std::abs(defect) > balance_tolerance)
            throw std::runtime_error("MMS frozen internal fluxes do not cancel in the global balance.");
        std::cout << ',' << defect;
    }
    std::cout << '\n';
    std::cout << "reference," << nx << ',' << ref.source_oracle_defect << ',' << ref.volume_defect << ','
              << volume_defect;
    for (const auto q : ref.total_source)
        std::cout << ',' << q;
    std::cout << '\n';
    std::cout << "face_area_defect," << nx << ',' << area_defect << '\n';
    residual.report("frozen", nx);
    geometric.report("geometric", nx);
    flux.report("flux_divergence", nx);

    without_boundary_flux_error.report("internal_flux_divergence", nx);
}

ConservativeField run(const Mesh &mesh, const EulerBoundaryConditions &bc, const Reference &ref, const Index nx,
                      const Index steps, const Clock::time_point deadline, const bool rk2,
                      const EulerSpatialDiscretization reconstruction, const EulerReconstructionArguments controls,
                      const bool corner_history = false)
{
    const auto setup_start{Clock::now()};
    const double dt{final_time / steps};
    AxisymmetricEulerSolver solver{
        mesh,
        ref.state,
        gas,
        bc,
        {.cfl = .4,
         .maximum_step_attempts = 1,
         .maximum_steps = steps,
         .collect_timings = rk2,
         .maximum_rejected_steps = 1,
         .time_integrator = rk2 ? EulerTimeIntegrator::SspRk2 : EulerTimeIntegrator::ForwardEuler,
         .spatial_mode = reconstruction,
         .limiter = controls.limiter,
         .positivity = controls.positivity,
         .flux = controls.flux},
        ref.sources};
    const auto production_source{components(solver.additional_source_rate())};
    for (Index n = 0; n < equations.size(); ++n)
        if (std::abs(production_source[n] - ref.total_source[n]) > balance_tolerance)
            throw std::runtime_error("MMS production source sum differs from the independent face reference.");

    MmsComponents outflow_integral{}, geometric_integral{}, max_step_defect{};
    double minimum_density{solver.diagnostics().minimum_density},
        minimum_pressure{solver.diagnostics().minimum_pressure};
    EulerPositivityDiagnostics positivity;
    EulerHllcDiagnostics fallback;
    const double setup_seconds{seconds(setup_start)};
    const auto advance_start{Clock::now()};
    if (corner_history)
        report_mms_corner_history(mesh, ref.state, solver.state(), nx, steps, 0);
    for (Index step = 1; step <= steps; ++step)
    {
        if (Clock::now() >= deadline)
            throw std::runtime_error("MMS reached its fixed wall-time limit.");
        const double target{step * dt};
        const auto &result{solver.step(target)};
        if (result.time != target || result.time_step != dt || result.accepted_steps != step ||
            result.rejected_steps != 0)
            throw std::runtime_error("MMS did not accept exactly the requested fixed step.");
        minimum_density = std::min(minimum_density, result.minimum_density);
        minimum_pressure = std::min(minimum_pressure, result.minimum_pressure);
        positivity.accumulate(result.positivity);
        fallback.accumulate(result.hllc_fallback);
        const auto outflow{components(result.boundary_outflow_rate)}, defect{components(result.balance_error)};
        for (Index n = 0; n < equations.size(); ++n)
        {
            outflow_integral[n] += dt * outflow[n];
            max_step_defect[n] = std::max(max_step_defect[n], std::abs(defect[n]));
        }
        geometric_integral[2] += static_cast<long double>(dt) * result.radial_pressure_source_rate;
        if (corner_history && step % (steps / 32) == 0)
            report_mms_corner_history(mesh, ref.state, solver.state(), nx, steps, result.time);
    }
    const double compute_seconds{seconds(advance_start)};
    const auto post_start{Clock::now()};
    const auto begin{integrate_field(ref.state, ref.volumes)}, end{integrate_field(solver.state(), ref.volumes)};
    for (Index n = 0; n < equations.size(); ++n)
    {
        const long double defect{end[n] - begin[n] + outflow_integral[n] - geometric_integral[n] -
                                 final_time * ref.total_source[n]};
        if (std::abs(defect) > balance_tolerance || max_step_defect[n] > balance_tolerance)
            throw std::runtime_error("MMS conservation check failed.");
        std::cout << "balance," << nx << ',' << steps << ',' << equations[n] << ',' << max_step_defect[n] << ','
                  << defect << ',' << end[n] - begin[n] << ',' << outflow_integral[n] << ',' << geometric_integral[n]
                  << ',' << final_time * ref.total_source[n] << '\n';
    }
    ConservativeField accepted{solver.state()};
    std::cout << "run," << nx << ',' << steps << ',' << dt << ',' << compute_seconds << ',' << seconds(post_start)
              << ',' << minimum_density << ',' << minimum_pressure << ',' << setup_seconds << ','
              << solver.diagnostics().time << ',' << solver.diagnostics().rejected_steps << '\n';
    if (rk2)
    {
        const auto &cost{solver.timings()};
        std::cout << "rk_cost," << nx << ',' << steps << ',' << cost.assembly_seconds << ','
                  << cost.reconstruction_seconds << ',' << cost.boundary_flux_seconds << ',' << cost.time_update_seconds
                  << '\n';
        if (controls.limiter.method != ReconstructionLimiter::None)
            std::cout << "limiter_cost," << nx << ',' << steps << ',' << cost.limiting_seconds << '\n';
        if (controls.positivity != EulerPositivity::None)
            std::cout << "positivity_cost," << nx << ',' << steps << ',' << cost.positivity_seconds << ','
                      << positivity.corrected_cells << ',' << positivity.invalid_face_traces << ','
                      << positivity.invalid_source_traces << ',' << positivity.root_searches << ','
                      << positivity.minimum_coefficient << '\n';
    }
    if (controls.flux.method == EulerNumericalFlux::Hllc)
    {
        std::cout << "hllc_fallback," << nx << ',' << steps;
        for (const auto count : fallback.count)
            std::cout << ',' << count;
        std::cout << '\n';
    }
    return accepted;
}

RegionalNorms study_level(const Index nx, const bool axis, const EulerTubeCells topology,
                          const Index coarse_steps_per_n, const Clock::time_point deadline, const std::string_view mode,
                          const EulerReconstructionArguments controls)
{
    const auto prepare_start{Clock::now()};
    auto fixture{make_axisymmetric_mms_case(nx, axis, topology)};
    const auto built{build_mesh(std::move(fixture.mesh))};
    const auto &mesh{built.mesh};
    const double mesh_seconds{seconds(prepare_start)};
    const bool hybrid{topology == EulerTubeCells::AxialHybrid || topology == EulerTubeCells::AxialHybridReversed};
    const bool history{mode == "corner-history"};
    const bool rk2{mode == "ssprk2" || mode == "ssprk2-axis" || history};
    const auto reconstruction{mode == "ssprk2-axis" || history ? EulerSpatialDiscretization::PolynomialParity
                              : rk2                            ? EulerSpatialDiscretization::Linear
                                                               : EulerSpatialDiscretization::Constant};
    const double h{1.0 / nx};
    const auto masks{region_masks(mesh, h, axis, hybrid, rk2)};
    const auto reference_start{Clock::now()};
    const auto ref{prepare_reference(mesh, axis)};
    const double reference_seconds{seconds(reference_start)};
    const auto frozen_start{Clock::now()};
    const MmsProbe probe{mesh, fixture.boundaries, ref.state, ref.volumes, ref.sources, ref.geometric_source};
    if (mode.starts_with("corner-"))
    {
        if (history)
            (void)run(mesh, fixture.boundaries, ref, nx, coarse_steps_per_n * nx, deadline, rk2, reconstruction,
                      controls, true);
        else
            report_mms_corner_probe(probe, nx, mode);
        return {};
    }
    if (mode == "limiter-frozen")
    {
        report_mms_spatial_probe(probe, nx, axis, false, controls.limiter);
        return {};
    }
    if (mode == "frozen")
        report_mms_frozen_probe(probe, nx);
    else if (mode == "spatial")
        report_mms_spatial_probe(probe, nx, axis, !axis && topology == EulerTubeCells::Quad);
    else if (mode == "standard")
        frozen_diagnostics(mesh, fixture.boundaries, ref, nx, axis, masks);
    const Index triangles{static_cast<Index>(std::ranges::count(mesh.cell_types(), CellType::Triangle))};
    const double mean_size{std::sqrt((axis ? 1.0 : .75) / mesh.cell_count())};
    std::cout << "mesh," << nx << ',' << mesh.cell_count() << ',' << mesh.face_count() << ',' << triangles << ','
              << mesh.cell_count() - triangles << ',' << h << ',' << mean_size << '\n';
    std::cout << "prepare," << nx << ',' << mesh.cell_count() << ',' << mesh_seconds << ',' << reference_seconds << ','
              << seconds(frozen_start) << '\n';

    if (mode == "frozen" || mode == "spatial")
        return {};
    const auto advance = [&](Index steps) {
        if (mode == "exact-boundary")
            return run_mms_exact_boundary(probe, nx, steps, final_time, deadline);
        return run(mesh, fixture.boundaries, ref, nx, steps, deadline, rk2, reconstruction, controls);
    };
    const Index steps{coarse_steps_per_n * nx};
    std::optional<ConservativeField> coarsest;
    if (rk2)
        coarsest.emplace(advance(steps / 2));
    const auto coarse{advance(steps)};
    const auto fine{advance(2 * steps)};
    const auto post_start{Clock::now()};
    RegionErrors solution, temporal, coarser_temporal;
    std::array<double, 4> maxima{};
    std::array<Index, 4> max_cells{};

    struct Peak
    {
        Index cell{invalid_index};
        double value{};
    };

    std::array<std::array<Peak, 4>, region_count> peaks{};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto &mask{masks[cell]};
        const auto error{difference(fine.state(cell), ref.state.state(cell))};
        solution.add(mask, ref.volumes[cell], error);
        for (Index n = 0; n < error.size(); ++n)
            if (std::abs(error[n]) > maxima[n])
            {
                maxima[n] = std::abs(error[n]);
                max_cells[n] = cell;
            }
        temporal.add(mask, ref.volumes[cell], difference(coarse.state(cell), fine.state(cell)));
        if (coarsest.has_value())
        {
            coarser_temporal.add(mask, ref.volumes[cell], difference(coarsest->state(cell), coarse.state(cell)));
            for (Index region = 0; region < regions.size(); ++region)
                if (mask[region])
                    for (Index n = 0; n < error.size(); ++n)
                    {
                        auto &winner{peaks[region][n]};
                        if (winner.cell == invalid_index || std::abs(error[n]) > std::abs(winner.value))
                            winner = {cell, error[n]};
                    }
        }
    }
    for (Index n = 0; n < maxima.size(); ++n)
    {
        const auto center{mesh.cell_centers()[max_cells[n]]};
        std::cout << "maximum," << nx << ',' << equations[n] << ',' << maxima[n] << ',' << center.x << ',' << center.y
                  << ',' << (mesh.cell_types()[max_cells[n]] == CellType::Triangle ? "tri" : "quad");
        for (Index i = 1; i < regions.size(); ++i)
            if (masks[max_cells[n]][i])
                std::cout << ',' << regions[i];
        std::cout << '\n';
    }
    const auto errors{solution.report("error", nx)}, deltas{temporal.report("time_difference", nx)};
    const auto coarse_deltas{coarser_temporal.report("coarser_time_difference", nx)};
    for (Index i = 0; i < regions.size(); ++i)
    {
        const auto &error_norms{errors[i]}, &difference_norms{deltas[i]};
        if (!error_norms || !difference_norms)
            continue;
        std::cout << "region_count," << nx << ',' << regions[i] << ',' << solution.counts[i] << '\n';
        for (Index n = 0; n < equations.size(); ++n)
        {
            const auto &e{(*error_norms)[n]}, &d{(*difference_norms)[n]};
            std::cout << "time_ratio," << nx << ',' << regions[i] << ',' << equations[n];
            for (const auto &[delta, error] :
                 {std::pair{d.l1, e.l1}, std::pair{d.rms, e.rms}, std::pair{d.linf, e.linf}})
            {
                std::cout << ',';
                if (error > 64 * std::numeric_limits<double>::epsilon())
                    std::cout << delta / error;
            }
            std::cout << '\n';
            const auto &old{coarse_deltas[i]};
            if (!old.has_value())
                continue;
            const auto &old_norm{(*old)[n]};
            const std::array comparisons{std::array{old_norm.l1, d.l1, e.l1}, std::array{old_norm.rms, d.rms, e.rms},
                                         std::array{old_norm.linf, d.linf, e.linf}};
            std::array<double, 3> exponents{};
            constexpr double numerical_floor{64 * std::numeric_limits<double>::epsilon()};
            std::cout << "mms_time_order," << nx << ',' << regions[i] << ',' << equations[n];
            for (Index norm = 0; norm < comparisons.size(); ++norm)
            {
                std::cout << ',';
                const auto &v{comparisons[norm]};
                if (v[0] > numerical_floor && v[1] > numerical_floor)
                {
                    exponents[norm] = std::log2(v[0] / v[1]);
                    std::cout << exponents[norm];
                }
            }
            std::cout << "\nrichardson_ratio," << nx << ',' << regions[i] << ',' << equations[n];
            for (Index norm = 0; norm < comparisons.size(); ++norm)
            {
                std::cout << ',';
                const auto &v{comparisons[norm]};
                if (std::abs(exponents[norm] - 2) <= .25 && v[2] > numerical_floor)
                    std::cout << (v[1] / 3) / v[2];
            }
            const auto winner{peaks[i][n]};
            const auto point{mesh.cell_centers()[winner.cell]};
            std::cout << "\nregional_maximum," << nx << ',' << regions[i] << ',' << equations[n] << ',' << winner.value
                      << ',' << point.x << ',' << point.y << '\n';
        }
    }
    std::cout << "norm_seconds," << nx << ',' << seconds(post_start) << std::endl;
    return errors;
}

std::optional<double> order(const double old_error, const double new_error, const Index previous, const Index current)
{
    return observed_order(old_error, new_error, 1.0 / previous, 1.0 / current);
}

void report_orders(const RegionalNorms &previous, const RegionalNorms &current, const Index old_nx, const Index nx)
{
    for (Index i = 0; i < regions.size(); ++i)
    {
        const auto &before{previous[i]}, &after{current[i]};
        if (!before || !after)
            continue;
        for (Index n = 0; n < equations.size(); ++n)
        {
            const auto &a{(*before)[n]}, &b{(*after)[n]};
            std::cout << "order," << nx << ',' << regions[i] << ',' << equations[n];
            for (const auto p :
                 {order(a.l1, b.l1, old_nx, nx), order(a.rms, b.rms, old_nx, nx), order(a.linf, b.linf, old_nx, nx)})
            {
                std::cout << ',';
                if (p)
                    std::cout << *p;
            }
            std::cout << '\n';
        }
    }
}

Index parse_level(const std::string_view token, const bool extended = false)
{
    Index value{};
    const auto result{std::from_chars(token.begin(), token.end(), value)};
    const bool standard{std::ranges::find(levels, value) != levels.end()};
    if (result.ec != std::errc{} || result.ptr != token.end() || !(standard || (extended && value == 128)))
        throw std::invalid_argument(extended ? "MMS levels must be 8, 16, 32, 64 or 128."
                                             : "MMS levels must be 8, 16, 32 or 64.");
    return value;
}

EulerTubeCells parse_topology(const std::string_view token)
{
    if (token == "quad")
        return EulerTubeCells::Quad;
    if (token == "tri")
        return EulerTubeCells::Triangle;
    if (token == "hybrid")
        return EulerTubeCells::AxialHybrid;
    if (token == "tri-reversed")
        return EulerTubeCells::TriangleReversed;
    if (token == "hybrid-reversed")
        return EulerTubeCells::AxialHybridReversed;
    throw std::invalid_argument("Unknown MMS topology.");
}

template <typename Number> Number parse_steady_number(const std::string_view token)
{
    Number value{};
    const auto parsed{std::from_chars(token.data(), token.data() + token.size(), value)};
    if (parsed.ec != std::errc{} || parsed.ptr != token.data() + token.size())
        throw std::invalid_argument("Invalid stationary MMS numeric argument.");
    return value;
}

void report_steady_mms(const Mesh &mesh, const AxisymmetricEulerSteadySolver &solver, const Reference &ref,
                       const std::span<const RegionMask> masks, const Index nx)
{
    RegionErrors errors;
    std::array<double, 4> magnitude{};
    std::array<Index, 4> peaks{};
    std::array<long double, 3> primitive_l1{};
    long double volume{};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto actual{solver.state().state(cell)};
        const auto exact{ref.state.state(cell)};
        const auto error{difference(actual, exact)};
        const auto point{mesh.cell_centers()[cell]};
        errors.add(masks[cell], ref.volumes[cell], error);
        const auto q{gas.evaluate(actual).primitive}, reference{gas.evaluate(exact).primitive};
        const long double weight{ref.volumes[cell]};
        primitive_l1[0] += weight * std::abs(q.velocity_x - reference.velocity_x);
        primitive_l1[1] += weight * std::abs(q.velocity_r - reference.velocity_r);
        primitive_l1[2] += weight * std::abs(q.pressure - reference.pressure);
        volume += weight;
        std::cout << "steady_cell," << cell << ',' << point.x << ',' << point.y << ',' << ref.volumes[cell];
        for (const auto value : components(actual))
            std::cout << ',' << value;
        std::cout << ',';
        for (const bool in_region : masks[cell])
            std::cout << static_cast<int>(in_region);
        std::cout << '\n';
        for (Index k = 0; k < error.size(); ++k)
            if (std::abs(error.at(k)) > std::abs(magnitude.at(k)))
            {
                magnitude.at(k) = error.at(k);
                peaks.at(k) = cell;
            }
    }
    (void)errors.report("steady_error", nx);
    std::cout << "steady_primitive_l1," << primitive_l1[0] / volume << ',' << primitive_l1[1] / volume << ','
              << primitive_l1[2] / volume << '\n';
    for (Index k = 0; k < peaks.size(); ++k)
    {
        const auto p{mesh.cell_centers()[peaks.at(k)]};
        std::cout << "steady_peak," << equations.at(k) << ',' << peaks.at(k) << ',' << p.x << ',' << p.y << ','
                  << magnitude.at(k) << '\n';
    }
}

void report_steady_mms_balance(const Mesh &mesh, const EulerBoundaryConditions &boundaries,
                               const EulerLocalSteadyOptions &options, const AxisymmetricEulerSteadySolver &solver,
                               const Reference &ref)
{
    detail::AxisymmetricEulerSpatialOperator op{mesh,
                                                gas,
                                                boundaries,
                                                options.spatial_mode,
                                                EulerStencilExtent::Automatic,
                                                options.limiter,
                                                options.positivity,
                                                options.flux};
    detail::EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};
    op.assemble_traced(solver.state(), trace, ref.sources);
    MmsComponents residual{}, boundary{};
    long double geometric_source{};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto rate{components(op.residual().state(cell))};
        for (Index k = 0; k < residual.size(); ++k)
            residual.at(k) += rate.at(k);
        geometric_source += trace.cell_radial_sources()[cell];
    }
    for (Index face = 0; face < mesh.face_count(); ++face)
        if (mesh.face_adjacencies()[face].is_boundary())
        {
            const auto flux{components(trace.face_fluxes()[face])};
            for (Index k = 0; k < boundary.size(); ++k)
                boundary.at(k) += flux.at(k);
        }
    const auto &d{solver.diagnostics()};
    const auto forcing{components(solver.additional_source_rate())};
    const auto observed_boundary{components(d.boundary_outflow_rate)};
    for (Index k = 0; k < equations.size(); ++k)
    {
        const auto geometric{k == 2 ? geometric_source : 0.0L};
        const auto signed_balance{boundary.at(k) - ref.total_source.at(k) - geometric};
        const auto closure{residual.at(k) + signed_balance};
        if (std::abs(closure) > balance_tolerance ||
            std::abs(std::abs(signed_balance) - d.stationary_balance.at(k)) > balance_tolerance ||
            std::abs(forcing.at(k) - ref.total_source.at(k)) > balance_tolerance ||
            std::abs(observed_boundary.at(k) - boundary.at(k)) > balance_tolerance ||
            std::abs(geometric_source - d.radial_pressure_source_rate) > balance_tolerance)
            throw std::runtime_error("Stationary MMS ledger does not close on the accepted state.");
        std::cout << "steady_balance," << equations.at(k) << ',' << boundary.at(k) << ',' << ref.total_source.at(k)
                  << ',' << geometric << ',' << signed_balance << ',' << closure << '\n';
    }
}

int steady_mms(const std::span<char *> args, const EulerCheckpointArguments &checkpoint)
{
    if (args.size() != 11)
        throw std::invalid_argument(
            "Usage: cfd_axisymmetric_euler_mms steady annulus|axis N quad|tri|hybrid "
            "constant|linear|parity CFL TOL MAX_ITER WALL_SECONDS exact|perturbed "
            "[--positivity none|contraction] [--limiter none|nishikawa-r3] "
            "[--residual-smoothing none|implicit-jacobi --irs-coefficient EPS --irs-sweeps 2|4] "
            "[--restart FILE | --initialize-from FILE] [--checkpoint NEW_FILE] [--stop-after N] [--timings on|off] "
            "[--steady-method forward-euler|scalar-lusgs|block-lusgs] "
            "[--flux rusanov|hllc|hlle|slau2|ausm-plus-up] [--ausm-reference-mach M] "
            "[--hllc-fallback reject|rusanov|hlle]");
    std::optional<lusgs::SteadyMethod> method;
    std::vector<std::string_view> numerical;
    for (Index i = 0; i < checkpoint.numerical.size(); i += 2)
    {
        const auto key{checkpoint.numerical.at(i)}, value{checkpoint.numerical.at(i + 1)};
        if (key == "--steady-method")
        {
            if (method)
                throw std::invalid_argument("Duplicate experimental steady method.");
            method = lusgs::parse_steady_method(value);
        }
        else
        {
            numerical.push_back(key);
            numerical.push_back(value);
        }
    }
    const auto controls{parse_euler_steady_numerics(numerical, true, true, true)};
    const bool experimental_flux{controls.spatial.flux.method != EulerNumericalFlux::Rusanov};
    if (experimental_flux && (checkpoint.restart || checkpoint.seed || checkpoint.output))
        throw std::invalid_argument("This steady flux experiment does not read or write checkpoints.");
    if (experimental_flux && !method)
        method = lusgs::SteadyMethod::ForwardEuler;
    const bool uses_checkpoint{checkpoint.restart || checkpoint.seed || checkpoint.output ||
                               checkpoint.stop_after != 0};
    const bool scalar{method == lusgs::SteadyMethod::Scalar};
    if (method && (controls.smoothing.method != EulerResidualSmoothing::None ||
                   (!scalar && !experimental_flux && uses_checkpoint)))
        throw std::invalid_argument(
            "All steady experiment methods require no IRS; only Scalar LU-SGS supports continuation.");
    const std::string_view domain{args[2]}, mesh_type{args[4]}, initialization{args[10]};
    if ((domain != "axis" && domain != "annulus") ||
        (mesh_type != "quad" && mesh_type != "tri" && mesh_type != "hybrid") ||
        (initialization != "exact" && initialization != "perturbed"))
        throw std::invalid_argument("Invalid stationary MMS domain, mesh or initialization.");
    if ((checkpoint.restart || checkpoint.seed) && initialization != "exact")
        throw std::invalid_argument(
            "A checkpoint supplies the initial field; use the exact positional form without perturbation.");
    const bool axis{domain == "axis"};
    // Larger runs are restricted to the two methods in the stationary qualification.
    const bool extended{method && method != lusgs::SteadyMethod::BlockCoupled};
    const auto nx{parse_level(args[3], extended)};
    const auto mode{parse_euler_spatial_mode(args[5])};
    const double tolerance{parse_steady_number<double>(args[7])};
    const Index iterations{parse_steady_number<Index>(args[8])};
    const double wall{parse_steady_number<double>(args[9])};
    if (iterations > 100000 || wall > (extended ? 600.0 : 45.0))
        throw std::invalid_argument(extended ? "Stationary MMS limits: at most 100000 iterations and 600 s."
                                             : "Stationary MMS limits: at most 100000 iterations and 45 s.");
    const EulerLocalSteadyOptions options{.cfl = parse_steady_number<double>(args[6]),
                                          .maximum_iterations = iterations,
                                          .check_interval = 25,
                                          .minimum_iterations = std::min<Index>(25, iterations),
                                          .maximum_wall_seconds = wall,
                                          .residual_tolerance = tolerance,
                                          .field_change_tolerance = tolerance,
                                          .flow_change_tolerance = tolerance,
                                          .balance_tolerance = tolerance,
                                          .collect_timings = checkpoint.collect_timings,
                                          .spatial_mode = mode,
                                          .limiter = controls.spatial.limiter,
                                          .positivity = controls.spatial.positivity,
                                          .flux = controls.spatial.flux,
                                          .residual_smoothing = controls.smoothing,
                                          .method = scalar ? EulerLocalSteadyMethod::ScalarLUSGS
                                                           : EulerLocalSteadyMethod::ForwardEulerLocal};
    const auto setup{Clock::now()};
    auto fixture{make_axisymmetric_mms_case(nx, axis, parse_topology(mesh_type))};
    const auto built{build_mesh(std::move(fixture.mesh))};
    const auto &mesh{built.mesh};
    const auto mesh_seconds{seconds(setup)};
    const auto reference_start{Clock::now()};
    const auto ref{prepare_reference(mesh, axis)};
    const auto reference_seconds{seconds(reference_start)};
    const EulerCheckpointModel model{mesh, gas, fixture.boundaries};
    const EulerLocalCheckpointConfiguration configuration{model, options, {}, ref.sources, "stationary Euler MMS"};
    double read_seconds{};
    bool had_observation{};
    std::unique_ptr<lusgs::SteadyExperiment> experiment;
    const auto make_solver = [&]() -> std::unique_ptr<AxisymmetricEulerSteadySolver> {
        const auto read_start{Clock::now()};
        if (checkpoint.restart)
        {
            const auto restored{read_euler_checkpoint(*checkpoint.restart, configuration)};
            had_observation = restored.monitor.observed;
            read_seconds = seconds(read_start);
            return std::make_unique<AxisymmetricEulerSteadySolver>(mesh, restored, gas, fixture.boundaries, options,
                                                                   std::span<const Index>{}, ref.sources);
        }
        auto initial{checkpoint.seed ? read_euler_initial_field(*checkpoint.seed, model)
                                     : ConservativeField{ref.state}};
        if (checkpoint.seed)
            read_seconds = seconds(read_start);
        if (initialization == "perturbed")
            for (Index cell = 0; cell < mesh.cell_count(); ++cell)
            {
                const auto [x, r]{mesh.cell_centers()[cell]};
                const auto s{std::sin(std::numbers::pi * x)};
                auto u{initial.state(cell)};
                u.density *= 1 + .01 * s * std::cos(std::numbers::pi * r);
                u.momentum_x += .01 * s * (1 - r * r);
                u.momentum_r += .008 * s * r * (1 - r * r);
                u.total_energy_density *= 1 + .007 * s;
                initial.set_state(cell, u);
            }
        if (method && (!uses_checkpoint || experimental_flux))
        {
            experiment = std::make_unique<lusgs::SteadyExperiment>(mesh, initial, gas, fixture.boundaries, options,
                                                                   ref.sources, *method);
            return {};
        }
        return std::make_unique<AxisymmetricEulerSteadySolver>(mesh, initial, gas, fixture.boundaries, options,
                                                               std::span<const Index>{}, ref.sources);
    };
    auto masks{region_masks(mesh, 1.0 / nx, axis, mesh_type == "hybrid", true)};
    std::vector<Index> axis_corners;
    // For the annulus use its first ring. For a tube add the axis/external-boundary corners.
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto [x, r]{mesh.cell_centers()[cell]};
        auto &mask{masks[cell]};
        const double inner{axis ? 0. : .25};
        if (!axis)
            mask.at(region_index(Region::axis_row)) = r < inner + 1.0 / nx;
        if (axis && mask.at(region_index(Region::axis_row)) && (x < .125 || x > .875))
            axis_corners.push_back(cell);
        mask.at(region_index(Region::axis_corner_patch)) = axis && r < .125 && (x < .125 || x > .875);
        mask.at(region_index(Region::corner_patch)) = (x < .125 || x > .875) && (r < inner + .125 || r > .875);
    }
    const auto solver_setup{Clock::now()};
    const auto solver_owner{make_solver()};
    const auto solver_setup_seconds{seconds(solver_setup)};
    auto &solver{experiment ? experiment->solver() : *solver_owner};
    std::cout.imbue(std::locale::classic());
    std::cout << std::scientific << std::setprecision(17);
    std::cout << "steady_case," << domain << ',' << nx << ',' << mesh_type << ',' << args[5] << ',' << options.cfl
              << ',' << tolerance << ',' << initialization << ',' << mesh.cell_count() << ',' << seconds(setup) << '\n';
    if (experimental_flux)
        lusgs::report_flux_selection(std::cout, options.flux);
    std::cout << "steady_setup," << mesh_seconds << ',' << reference_seconds << ',' << solver_setup_seconds << ','
              << static_cast<int>(options.collect_timings) << '\n';
    Index interior_faces{}, boundary_faces{}, skipped_faces{};
    const auto revolved_areas{solver.geometry().face_area_vectors()};
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto area{revolved_areas[face]};
        if (area.x == 0 && area.y == 0)
            ++skipped_faces;
        else if (mesh.face_adjacencies()[face].is_boundary())
            ++boundary_faces;
        else
            ++interior_faces;
    }
    std::cout << "steady_faces," << interior_faces << ',' << boundary_faces << ',' << skipped_faces << '\n';
    const auto emit = [&](const EulerLocalSteadyResult &d) {
        std::cout << "steady_check," << d.iteration << ',' << d.observation_iteration << ',' << d.rejected_attempts
                  << ',' << d.step_scale << ',' << d.minimum_density << ',' << d.minimum_pressure;
        for (const auto value : d.maximum_cell_residual)
            std::cout << ',' << value;
        for (const auto value : d.normalized_residual)
            std::cout << ',' << value;
        for (const auto value : d.maximum_cell_change)
            std::cout << ',' << value;
        std::cout << '\n';
        if (!axis_corners.empty())
        {
            std::array<double, 4> peaks{};
            for (const auto cell : axis_corners)
            {
                const auto error{difference(solver.state().state(cell), ref.state.state(cell))};
                for (Index k = 0; k < peaks.size(); ++k)
                    peaks.at(k) = std::max(peaks.at(k), std::abs(error.at(k)));
            }
            std::cout << "steady_axis_corner," << d.observation_iteration;
            for (const auto peak : peaks)
                std::cout << ',' << peak;
            std::cout << '\n';
        }
    };
    const auto start{Clock::now()};
    if (!had_observation)
        emit(solver.observe());
    if (experiment)
        experiment->report_fallback(std::cout);
    auto fallback_iteration{solver.diagnostics().iteration};
    const auto initial_iteration{fallback_iteration};
    if (checkpoint.restart || checkpoint.seed)
        std::cout << "steady_segment," << (checkpoint.restart ? "restart" : "initialize") << ',' << initial_iteration
                  << '\n';
    double min_scale{1.0};
    double min_density{solver.diagnostics().minimum_density}, min_pressure{solver.diagnostics().minimum_pressure};
    auto last_observation{solver.diagnostics().observation_iteration};
    while (solver.diagnostics().status == EulerLocalSteadyStatus::Running &&
           (checkpoint.stop_after == 0 || solver.diagnostics().iteration - initial_iteration < checkpoint.stop_after))
    {
        const auto &result{solver.iterate()};
        if (experiment && fallback_iteration != result.iteration)
        {
            experiment->report_fallback(std::cout);
            fallback_iteration = result.iteration;
        }
        min_scale = std::min(min_scale, result.step_scale);
        min_density = std::min(min_density, result.minimum_density);
        min_pressure = std::min(min_pressure, result.minimum_pressure);
        if (result.observation_iteration != last_observation)
        {
            emit(result);
            last_observation = result.observation_iteration;
        }
    }
    const auto &d{solver.diagnostics()};
    const auto &p{d.positivity};
    const auto &t{solver.timings()};
    const bool paused{d.status == EulerLocalSteadyStatus::Running};
    std::cout << "steady_result," << (paused ? "PAUSED" : to_string(d.status)) << ',' << to_string(d.failure) << ','
              << d.iteration << ',' << d.observation_iteration << ',' << seconds(start) << ',' << d.rejected_attempts
              << ',' << min_scale << ',' << p.corrected_cells << ',' << p.invalid_face_traces << ','
              << p.invalid_source_traces << ',' << p.minimum_coefficient << '\n';
    std::cout << "steady_cost," << t.assembly_seconds << ',' << t.reconstruction_seconds << ',' << t.limiting_seconds
              << ',' << t.positivity_seconds << ',' << t.boundary_flux_seconds << ',' << t.time_update_seconds << '\n';
    if (options.residual_smoothing.method == EulerResidualSmoothing::ImplicitJacobi)
        std::cout << "steady_irs,implicit-jacobi," << options.residual_smoothing.coefficient << ','
                  << options.residual_smoothing.sweeps << '\n';
    if (const auto smoothing_seconds{solver.residual_smoothing_seconds()})
        std::cout << "irs_cost," << *smoothing_seconds << '\n';
    std::cout << "steady_minima," << min_density << ',' << min_pressure << '\n';
    if (experiment && method)
    {
        const auto profile{experiment->statistics()};
        experiment->report_flux_cost(std::cout);
        std::cout << "steady_experiment," << lusgs::steady_method_name(*method) << ',' << experiment->assemblies()
                  << ',' << profile.failed_directions << ',' << profile.minimum_block_rcond << ','
                  << profile.omitted_wall_blocks << ',' << experiment->memory_bytes() << '\n';
        std::cout << "steady_implicit_cost," << profile.preparation_seconds << ',' << profile.factorization_seconds
                  << ',' << profile.forward_seconds << ',' << profile.backward_seconds << ','
                  << experiment->candidate_seconds() << '\n';
    }

    if (checkpoint.output)
    {
        const auto write_start{Clock::now()};
        write_euler_checkpoint(*checkpoint.output, configuration, solver.restart_state());
        std::cout << "steady_checkpoint," << read_seconds << ',' << seconds(write_start) << ','
                  << std::filesystem::file_size(*checkpoint.output) << '\n';
    }
    if (experiment && experiment->has_raw_residual())
    {
        const auto &residual{experiment->raw_residual()};
        const auto volumes{solver.geometry().cell_volumes()};
        std::array<long double, 4> magnitude{};
        std::array<Index, 4> peaks{};
        for (Index cell = 0; cell < mesh.cell_count(); ++cell)
        {
            const auto local{components(residual.state(cell))};
            for (Index k = 0; k < peaks.size(); ++k)
            {
                const long double value{std::abs(local.at(k)) / volumes[cell]};
                if (value > magnitude.at(k))
                {
                    magnitude.at(k) = value;
                    peaks.at(k) = cell;
                }
            }
        }
        for (Index k = 0; k < peaks.size(); ++k)
        {
            const auto cell{peaks.at(k)};
            const auto [x, r]{mesh.cell_centers()[cell]};
            std::cout << "steady_residual_peak," << equations.at(k) << ',' << cell << ',' << x << ',' << r << ','
                      << magnitude.at(k) << '\n';
        }
    }
    if (d.status == EulerLocalSteadyStatus::NumericalFailure)
    {
        if (experiment)
            report_steady_mms(mesh, solver, ref, masks, nx);
        std::cerr << solver.failure_message() << '\n';
        return 2;
    }

    const auto post_start{Clock::now()};
    if (!paused)
        report_steady_mms_balance(mesh, fixture.boundaries, options, solver, ref);
    report_steady_mms(mesh, solver, ref, masks, nx);
    std::cout << "steady_post," << seconds(post_start) << '\n';
    return paused || d.status == EulerLocalSteadyStatus::Converged ? 0 : 3;
}
} // namespace

int main(const int argc, char **argv)
{
    try
    {
        const std::span<char *> arguments{argv, static_cast<Index>(argc)};
        const auto args{positional_euler_arguments(arguments)};
        if (args.size() >= 2 && std::string_view{args[1]} == "steady")
            return steady_mms(args, parse_checkpoint_arguments(arguments.subspan(args.size())));
        const auto controls{parse_euler_reconstruction(arguments.subspan(args.size()), false, false, true)};
        const auto &limiter{controls.limiter};
        if (args.size() < 2 || args.size() > 7 ||
            (std::string_view{args[1]} != "axis" && std::string_view{args[1]} != "annulus"))
            throw std::invalid_argument("Usage: cfd_axisymmetric_euler_mms annulus|axis [max_N "
                                        "[quad|tri|hybrid|tri-reversed|hybrid-reversed [min_N [4|8 "
                                        "[frozen|spatial|exact-boundary|ssprk2|ssprk2-axis|corner-history|"
                                        "corner-parity|corner-corrected|corner-wide|corner-linear|corner-point|"
                                        "corner-fixed|limiter-frozen]]]]] [--limiter none|nishikawa-r3] "
                                        "[--limiter-bounds face|wls|vertex] [--positivity none|contraction] "
                                        "[--flux rusanov|hllc|ausm-plus-up] [--hllc-fallback reject|rusanov] "
                                        "[--ausm-reference-mach M] [--ausm-kp Kp] [--ausm-ku Ku]");
        const bool axis{std::string_view{args[1]} == "axis"};
        const Index maximum{args.size() >= 3 ? parse_level(args[2]) : levels.back()};
        const std::string_view topology_name{args.size() >= 4 ? args[3] : "quad"};
        const auto topology{parse_topology(topology_name)};
        const Index minimum{args.size() >= 5 ? parse_level(args[4]) : levels.front()};
        if (minimum > maximum)
            throw std::invalid_argument("MMS minimum level exceeds the maximum level.");
        const std::string_view step_factor{args.size() >= 6 ? args[5] : topology == EulerTubeCells::Quad ? "4" : "8"};
        if (step_factor != "4" && step_factor != "8")
            throw std::invalid_argument("MMS coarse step count must be 4N or 8N.");
        const Index coarse_steps_per_n{step_factor == "4" ? 4U : 8U};
        const std::string_view mode{args.size() == 7 ? args[6] : "standard"};
        const auto corner_modes{
            std::to_array<std::string_view>({"corner-history", "corner-parity", "corner-corrected", "corner-wide",
                                             "corner-linear", "corner-point", "corner-fixed"})};
        const bool corner{std::ranges::find(corner_modes, mode) != corner_modes.end()};
        if (mode != "standard" && mode != "frozen" && mode != "spatial" && mode != "exact-boundary" &&
            mode != "ssprk2" && mode != "ssprk2-axis" && mode != "limiter-frozen" && !corner)
            throw std::invalid_argument("Unknown MMS diagnostic mode.");
        if (limiter.method != ReconstructionLimiter::None && mode != "ssprk2" && mode != "ssprk2-axis" &&
            mode != "limiter-frozen" && mode != "corner-history")
            throw std::invalid_argument("This MMS mode does not support a reconstruction limiter.");
        if (controls.positivity != EulerPositivity::None && mode != "ssprk2" && mode != "ssprk2-axis" &&
            mode != "corner-history")
            throw std::invalid_argument("MMS positivity requires an evolving reconstructed mode.");
        (void)select_euler_flux(controls.flux);
        if (controls.flux.method == EulerNumericalFlux::Hllc && mode != "ssprk2" && mode != "ssprk2-axis" &&
            mode != "corner-history")
            throw std::invalid_argument("HLLC requires an evolving MMS mode; the frozen decomposition is for Rusanov.");
        if (controls.flux.ausm_plus_up && mode != "ssprk2" && mode != "ssprk2-axis" && mode != "corner-history")
            throw std::invalid_argument("AUSM+-up requires an evolving reconstructed MMS mode.");
        if (corner && (!axis || minimum < 16 || maximum > 32))
            throw std::invalid_argument("Corner probes require a tube at N=16 or N=32.");
        if (mode == "exact-boundary" && (axis || topology != EulerTubeCells::Quad))
            throw std::invalid_argument("Exact boundary evolution is restricted to the QUAD annulus.");
        if (mode == "ssprk2" && axis)
            throw std::invalid_argument("Use ssprk2-axis for an axisymmetric tube with parity reconstruction.");
        if (mode == "ssprk2-axis" && !axis)
            throw std::invalid_argument("Parity SSP-RK2 MMS evolution is restricted to the tube.");
        const auto deadline{Clock::now() + std::chrono::seconds{40}};
        std::cout.imbue(std::locale::classic());
        std::cout << std::scientific << std::setprecision(mode == "standard" ? 10 : 17);
        std::cout << "domain," << args[1] << "\ntopology," << topology_name << '\n';
        if (limiter.method != ReconstructionLimiter::None)
            std::cout << "limiter,nishikawa-r3," << limiter.regularization << ',' << limiter.reference_length << ','
                      << limiter.reference_density << ',' << limiter.reference_speed << ','
                      << euler_limiter_bounds_name(limiter.bounds) << '\n';
        if (controls.positivity != EulerPositivity::None)
            std::cout << "positivity,contraction\n";
        if (controls.flux.method == EulerNumericalFlux::Hllc)
            std::cout << "flux,hllc," << (controls.flux.fallback == EulerHllcFallback::Reject ? "reject" : "rusanov")
                      << '\n';
        if (controls.flux.ausm_plus_up)
        {
            const auto &ausm{*controls.flux.ausm_plus_up};
            std::cout << "flux,ausm-plus-up,reject\n"
                      << "ausm-plus-up," << ausm.reference_mach << ',' << ausm.pressure_diffusion << ','
                      << ausm.velocity_diffusion << '\n';
        }
        RegionalNorms previous{};
        Index old_nx{};
        for (const Index nx : levels)
        {
            if (nx < minimum || nx > maximum)
                continue;
            const auto current{study_level(nx, axis, topology, coarse_steps_per_n, deadline, mode, controls)};
            if (old_nx != 0)
                report_orders(previous, current, old_nx, nx);
            previous = current;
            old_nx = nx;
        }
        return 0;
    }
    catch (const std::exception &error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
