#include "support/AxisymmetricEulerManufactured.hpp"
#include "cfd/compressible/AxisymmetricEulerSolver.hpp"
#include "cfd/compressible/EulerFarfieldBoundaryFlux.hpp"
#include "cfd/compressible/EulerSlipWallFlux.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "support/VerificationStatistics.hpp"
#include "support/VolumeErrorNorms.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <locale>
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
constexpr std::array regions{"all", "interior", "boundary", "axis_row", "axis_strip"};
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

Reference prepare_reference(const Mesh &mesh, const Index nx, const bool axis)
{
    Reference ref{mesh.cell_count()};
    const double h{1.0 / nx}, inner{axis ? 0.0 : .25};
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
        constexpr auto two_pi{2 * std::numbers::pi_v<long double>};
        ref.geometric_source[cell] = two_pi * projection.meridional[4];
        ref.sources[cell] = {
            static_cast<double>(two_pi * source.meridional[0]), static_cast<double>(two_pi * source.meridional[1]),
            static_cast<double>(two_pi * source.meridional[2]), static_cast<double>(two_pi * source.meridional[3])};

        // Use the independent tensor-grid bounds and integrate the exact
        // physical flux without derivatives or reference to production fluxes.
        const double xl{(cell % nx) * h}, xr{xl + h};
        const double rl{inner + (cell / nx) * h}, rr{rl + h};
        const long double exact_volume{std::numbers::pi_v<long double> * h * h * (rl + rr)};
        ref.volume_defect = std::max(ref.volume_defect, std::abs(projection.volume / exact_volume - 1));
        const auto left{mms_exact_face_flux({xl, rl}, {xl, rr}, {-1, 0})};
        const auto right{mms_exact_face_flux({xr, rl}, {xr, rr}, {1, 0})};
        const auto lower{mms_exact_face_flux({xl, rl}, {xr, rl}, {0, -1})};
        const auto upper{mms_exact_face_flux({xl, rr}, {xr, rr}, {0, 1})};
        for (Index n = 0; n < equations.size(); ++n)
        {
            const long double geometric{n == 2 ? ref.geometric_source[cell] : 0};
            const long double oracle{left[n] + right[n] + lower[n] + upper[n] - geometric};
            const long double value{two_pi * source.meridional[n]};
            const long double scale{std::max(exact_volume, std::abs(left[n]) + std::abs(right[n]) + std::abs(lower[n]) +
                                                               std::abs(upper[n]) + geometric)};
            ref.source_oracle_defect = std::max(ref.source_oracle_defect, std::abs(value - oracle) / scale);
            ref.total_source[n] += oracle;
            forcing_magnitude[n] += std::abs(value);
        }
    }
    if (ref.source_oracle_defect > reference_tolerance || ref.volume_defect > reference_tolerance ||
        std::ranges::min(forcing_magnitude) <= 0)
        throw std::runtime_error("MMS reference failed the independent face, volume or source-coverage check.");
    return ref;
}

std::array<bool, regions.size()> region_mask(const Index cell, const Index nx, const Index nr, const bool axis)
{
    const Index i{cell % nx}, j{cell / nx};
    const Index band{nx / 8};
    return {true, i >= band && i < nx - band && j >= band && j < nr - band,
            i == 0 || i + 1 == nx || j + 1 == nr || (!axis && j == 0), axis && j == 0, axis && j < band};
}

void emit_norms(const char *kind, const Index nx, const char *region, const Norms &norm)
{
    for (Index n = 0; n < equations.size(); ++n)
        std::cout << kind << ',' << nx << ',' << region << ',' << equations[n] << ',' << norm[n].l1 << ','
                  << norm[n].rms << ',' << norm[n].linf << '\n';
}

struct RegionErrors
{
    explicit RegionErrors(const bool axis) : count(axis ? regions.size() : 3)
    {
    }

    void add(const std::array<bool, regions.size()> &mask, const double volume, const std::array<double, 4> &error)
    {
        for (Index i = 0; i < count; ++i)
            if (mask[i])
                norms[i].add(volume, error);
    }

    std::array<Norms, regions.size()> report(const char *kind, const Index nx) const
    {
        std::array<Norms, regions.size()> result{};
        for (Index i = 0; i < count; ++i)
        {
            result[i] = norms[i].finish();
            emit_norms(kind, nx, regions[i], result[i]);
        }
        return result;
    }

    Index count;
    std::array<VolumeErrorAccumulator<4>, regions.size()> norms;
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
                        const bool axis)
{
    detail::AxisymmetricEulerSpatialOperator op{mesh, gas, bc};
    op.assemble(ref.state, nullptr, ref.sources);
    const auto boundary_defects{measure_boundary_fluxes(mesh, bc, ref, op.face_areas(), nx, axis)};
    RegionErrors residual{axis}, geometric{axis}, flux{axis}, without_boundary_flux_error{axis};
    const Index nr{mesh.cell_count() / nx};
    long double volume_defect{};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto mask{region_mask(cell, nx, nr, axis)};
        const double vol{ref.volumes[cell]};
        volume_defect =
            std::max(volume_defect, std::abs(static_cast<long double>(op.geometry().cell_volumes()[cell]) / vol - 1));
        const auto rates{components(op.residual().state(cell))};
        const double source_delta{static_cast<double>((op.geometry().cell_radial_source_coefficients()[cell] *
                                                           gas.evaluate(ref.state.state(cell)).primitive.pressure -
                                                       ref.geometric_source[cell]) /
                                                      vol)};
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
    if (volume_defect > reference_tolerance)
        throw std::runtime_error("MMS production volumes differ from the independent projection.");
    std::cout << "reference," << nx << ',' << ref.source_oracle_defect << ',' << ref.volume_defect << ','
              << volume_defect;
    for (const auto q : ref.total_source)
        std::cout << ',' << q;
    std::cout << '\n';
    residual.report("frozen", nx);
    geometric.report("geometric", nx);
    flux.report("flux_divergence", nx);

    without_boundary_flux_error.report("internal_flux_divergence", nx);
}

ConservativeField run(const Mesh &mesh, const EulerBoundaryConditions &bc, const Reference &ref, const Index nx,
                      const Index steps, const Clock::time_point deadline)
{
    const auto setup_start{Clock::now()};
    const double dt{final_time / steps};
    AxisymmetricEulerSolver solver{
        mesh,
        ref.state,
        gas,
        bc,
        {.cfl = .4, .maximum_step_attempts = 1, .maximum_steps = steps, .maximum_rejected_steps = 1},
        ref.sources};
    const auto production_source{components(solver.additional_source_rate())};
    for (Index n = 0; n < equations.size(); ++n)
        if (std::abs(production_source[n] - ref.total_source[n]) > balance_tolerance)
            throw std::runtime_error("MMS production source sum differs from the independent face reference.");

    MmsComponents outflow_integral{}, geometric_integral{}, max_step_defect{};
    const double setup_seconds{seconds(setup_start)};
    const auto advance_start{Clock::now()};
    for (Index step = 1; step <= steps; ++step)
    {
        if (Clock::now() >= deadline)
            throw std::runtime_error("MMS reached its fixed wall-time limit.");
        const double target{step * dt};
        const auto &result{solver.step(target)};
        if (result.time != target || result.time_step != dt || result.accepted_steps != step ||
            result.rejected_steps != 0)
            throw std::runtime_error("MMS did not accept exactly the requested fixed step.");
        const auto outflow{components(result.boundary_outflow_rate)}, defect{components(result.balance_error)};
        for (Index n = 0; n < equations.size(); ++n)
        {
            outflow_integral[n] += dt * outflow[n];
            max_step_defect[n] = std::max(max_step_defect[n], std::abs(defect[n]));
        }
        geometric_integral[2] += static_cast<long double>(dt) * result.radial_pressure_source_rate;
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
              << ',' << solver.diagnostics().minimum_density << ',' << solver.diagnostics().minimum_pressure << ','
              << setup_seconds << '\n';
    return accepted;
}

std::array<Norms, regions.size()> study_level(const Index nx, const bool axis, const Clock::time_point deadline)
{
    const auto prepare_start{Clock::now()};
    auto fixture{make_axisymmetric_mms_case(nx, axis)};
    const auto built{build_mesh(std::move(fixture.mesh))};
    const auto &mesh{built.mesh};
    const auto ref{prepare_reference(mesh, nx, axis)};
    frozen_diagnostics(mesh, fixture.boundaries, ref, nx, axis);
    std::cout << "prepare," << nx << ',' << mesh.cell_count() << ',' << seconds(prepare_start) << '\n';

    const auto coarse{run(mesh, fixture.boundaries, ref, nx, 4 * nx, deadline)};
    const auto fine{run(mesh, fixture.boundaries, ref, nx, 8 * nx, deadline)};
    const auto post_start{Clock::now()};
    RegionErrors solution{axis}, temporal{axis};
    std::array<double, 4> maxima{};
    std::array<Index, 4> max_cells{};
    const Index nr{mesh.cell_count() / nx};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto mask{region_mask(cell, nx, nr, axis)};
        const auto error{difference(fine.state(cell), ref.state.state(cell))};
        solution.add(mask, ref.volumes[cell], error);
        for (Index n = 0; n < error.size(); ++n)
            if (std::abs(error[n]) > maxima[n])
            {
                maxima[n] = std::abs(error[n]);
                max_cells[n] = cell;
            }
        temporal.add(mask, ref.volumes[cell], difference(coarse.state(cell), fine.state(cell)));
    }
    for (Index n = 0; n < maxima.size(); ++n)
    {
        const auto center{mesh.cell_centers()[max_cells[n]]};
        std::cout << "maximum," << nx << ',' << equations[n] << ',' << maxima[n] << ',' << center.x << ',' << center.y
                  << '\n';
    }
    const auto errors{solution.report("error", nx)}, deltas{temporal.report("time_difference", nx)};
    for (Index i = 0; i < solution.count; ++i)
        for (Index n = 0; n < equations.size(); ++n)
        {
            const auto &e{errors[i][n]}, &d{deltas[i][n]};
            std::cout << "time_ratio," << nx << ',' << regions[i] << ',' << equations[n];
            for (const auto [delta, error] :
                 {std::pair{d.l1, e.l1}, std::pair{d.rms, e.rms}, std::pair{d.linf, e.linf}})
            {
                std::cout << ',';
                if (error > 0)
                    std::cout << delta / error;
            }
            std::cout << '\n';
        }
    std::cout << "norm_seconds," << nx << ',' << seconds(post_start) << std::endl;
    return errors;
}

std::optional<double> order(const double old_error, const double new_error, const Index previous, const Index current)
{
    return observed_order(old_error, new_error, 1.0 / previous, 1.0 / current);
}

void report_orders(const std::array<Norms, regions.size()> &previous, const std::array<Norms, regions.size()> &current,
                   const Index old_nx, const Index nx, const bool axis)
{
    for (Index i = 0; i < (axis ? regions.size() : 3); ++i)
        for (Index n = 0; n < equations.size(); ++n)
        {
            const auto &a{previous[i][n]}, &b{current[i][n]};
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
} // namespace

int main(const int argc, char **argv)
{
    try
    {
        if (argc < 2 || argc > 3 || (std::string_view{argv[1]} != "axis" && std::string_view{argv[1]} != "annulus"))
            throw std::invalid_argument("Usage: cfd_axisymmetric_euler_mms annulus|axis [8|16|32|64]");
        const bool axis{std::string_view{argv[1]} == "axis"};
        const auto maximum{argc == 3 ? std::string_view{argv[2]} : std::string_view{"64"}};
        if (maximum != "8" && maximum != "16" && maximum != "32" && maximum != "64")
            throw std::invalid_argument("MMS maximum level must be 8, 16, 32 or 64.");
        const auto deadline{Clock::now() + std::chrono::seconds{40}};
        std::cout.imbue(std::locale::classic());
        std::cout << std::scientific << std::setprecision(10);
        std::cout << "domain," << argv[1] << '\n';
        std::array<Norms, regions.size()> previous{};
        Index old_nx{};
        for (const Index nx : levels)
        {
            const auto current{study_level(nx, axis, deadline)};
            if (old_nx != 0)
                report_orders(previous, current, old_nx, nx, axis);
            previous = current;
            old_nx = nx;
            if (maximum == std::to_string(nx))
                break;
        }
        return 0;
    }
    catch (const std::exception &error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
