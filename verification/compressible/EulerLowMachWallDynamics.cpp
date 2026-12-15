#include "../common/VolumeErrorNorms.hpp"
#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "support/EulerAxialWallFit.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string_view>
#include <tuple>

namespace
{
using namespace cfd;
using namespace cfd::detail;
using namespace cfd::verification;
using namespace cfd::verification::all_mach;

using Clock = std::chrono::steady_clock;

struct Method
{
    std::string_view name;
    EulerNumericalFlux type;
};

constexpr std::array methods{Method{"rusanov", EulerNumericalFlux::Rusanov}, Method{"hllc", EulerNumericalFlux::Hllc},
                             Method{"hlle", EulerNumericalFlux::Hlle}, Method{"slau2", EulerNumericalFlux::Slau2}};

std::string_view name(const Wall mode)
{
    return mode == Wall::Historical ? "historical" : "trace-pressure";
}

double seconds(const Clock::time_point start)
{
    return std::chrono::duration<double>(Clock::now() - start).count();
}

ConservativeState state(const Values &u)
{
    return {static_cast<double>(u.at(0)), static_cast<double>(u.at(1)), static_cast<double>(u.at(2)),
            static_cast<double>(u.at(3))};
}

void local_wall_check()
{
    const CaloricallyPerfectGas gas{all_mach::gamma, 1};
    for (const double un : {-1.0, -.1, -.01, -.001, -.0001, -1e-6, -1e-8, 0.0, 1e-8, 1e-6, .0001, .001, .01, .1, 1.0})
    {
        constexpr Vector2 n{1, 0};
        const auto inside{gas.to_conservative({1, un, .25, static_cast<double>(thermal_pressure)})};
        const auto [primitive, thermo]{gas.evaluate(inside)};
        const auto history{compute_euler_slip_wall_flux(inside, n, gas)};
        const auto projected{wall_flux(Wall::ProjectedTrace, inside, n, gas)};
        const auto direct{wall_flux(Wall::TracePressure, inside, n, gas)};
        const auto tp{gas.evaluate(tangent_state(primitive, n, gas)).primitive};
        const long double a{thermo.sound_speed}, rho{primitive.density}, p{primitive.pressure};
        const long double vn{primitive.velocity_x}, g{gas.gamma()};
        const long double expected{vn >= 0 ? p + rho * vn * ((g + 1) * vn / 4 + std::hypot(a, (g + 1) * vn / 4))
                                           : p * std::pow(1 + .5L * (g - 1) * vn / a, 2 * g / (g - 1))};
        if (std::abs(history.wall_pressure - expected) > 2e-15L ||
            std::abs(projected.momentum_x - direct.momentum_x) > 2e-15 || projected.mass != 0 ||
            projected.energy != 0 || projected.momentum_r != 0 || direct.mass != 0 || direct.energy != 0 ||
            direct.momentum_r != 0 || tp.velocity_x != 0 || tp.velocity_r != primitive.velocity_r ||
            tp.density != primitive.density || std::abs(tp.pressure - primitive.pressure) > 2e-15)
            throw std::runtime_error("Wall pressure or tangent-state invariants failed.");
        const long double delta{history.wall_pressure - p}, linear{rho * a * vn};
        const long double quadratic{rho * (g + 1) * vn * vn / 4};
        std::cout << "law," << un << ',' << history.wall_pressure << ',' << direct.momentum_x << ','
                  << (vn == 0 ? 1 : delta / linear) << ',' << (vn == 0 ? 0 : (delta - linear) / quadratic) << '\n';
    }
}

struct Evolution
{
    Evolution(const Mesh &domain, const EulerBoundaryConditions &boundaries, const Method method, const Wall mode,
              const std::span<const EulerIntegralQuantities> additional = {}, const bool parity = true,
              const AxialFit fit = AxialFit::Historical)
        : wall(mode), sources(additional),
          op(domain, gas, boundaries, parity ? EulerSpatialMode::PolynomialParity : EulerSpatialMode::Constant,
             EulerStencilExtent::Automatic, {},
             parity ? EulerPositivity::ConservativeContraction : EulerPositivity::None, {method.type}),
          prepared(op, fit), trace(domain.face_count(), domain.cell_count()),
          samples(op.geometry(), parity, false, parity), first(domain.cell_count()), second(domain.cell_count()),
          stage(domain.cell_count())
    {
        if (fit != AxialFit::Historical)
            adjustment = [this](const ConservativeField &field, const std::span<ConservativeGradient> slopes) {
                prepared.apply(field, slopes);
            };
        for (Index face = 0; face < domain.face_count(); ++face)
            if (domain.face_adjacencies()[face].is_boundary() &&
                boundaries[domain.face_boundary_ids()[face]] == Boundary::SlipWall)
                wall_faces.push_back(face);
    }

    Evolution(const Evolution &) = delete;
    Evolution &operator=(const Evolution &) = delete;
    Evolution(Evolution &&) = delete;
    Evolution &operator=(Evolution &&) = delete;
    ~Evolution() = default;

    Values assemble(const ConservativeField &current, CellRates &rhs, const double dt)
    {
        auto start{Clock::now()};
        op.assemble_traced(current, trace, sources, adjustment);
        production_time += seconds(start);
        ++assemblies;
        const auto volumes{op.geometry().cell_volumes()};
        const auto &assembly{op.assembly()};
        corrections += assembly.positivity().corrected_cells;
        Values physical{};
        for (Index c = 0; c < current.size(); ++c)
        {
            rhs.at(c) = values(assembly.residual().state(c));
            max_cfl = std::max(max_cfl, dt * assembly.wave_sums()[c] / volumes[c]);
        }
        if (max_cfl > .2)
            throw std::runtime_error("The fixed matched step exceeded the historical acoustic CFL cap.");
        for (const auto &source : sources)
            add_weighted(physical, values(source), 1);
        physical.at(2) += assembly.radial_source();
        add_weighted(physical, values(assembly.boundary_outflow()), -1);

        start = Clock::now();
        if (!adjustment && samples.prepare(current) != assembly.positivity())
            throw std::runtime_error("Dynamical wall trace replay disagrees with production contraction.");
        replay_time += seconds(start);
        start = Clock::now();
        const auto &mesh{op.mesh()};
        for (const Index f : wall_faces)
        {
            const auto cell{mesh.face_adjacencies()[f].owner};
            const auto n{normal_at(mesh, f)};
            WeightedEulerPoint mid;
            Values alternative{};
            for (const auto [point, weight] : samples.face(f, op.face_areas()[f], mid))
            {
                const auto inside{adjustment ? op.reconstruction()->evaluate(cell, current.state(cell),
                                                                             op.reconstructed_gradients()[cell], point)
                                             : samples.evaluate(current, cell, point)};
                wall_defect = std::max(wall_defect, std::abs(normal_speed(gas.evaluate(inside).primitive, n)));
                if (wall == Wall::Historical)
                    continue;
                const auto flux{wall_flux(wall, inside, n, gas)};
                if (flux.mass != 0 || flux.energy != 0)
                    throw std::runtime_error("Experimental wall transferred mass or energy.");
                add_weighted(alternative, values(flux), weight);
            }
            if (wall != Wall::Historical)
            {
                const auto delta{subtract(values(trace.face_fluxes()[f]), alternative)};
                add_weighted(rhs.at(cell), delta, 1);
                add_weighted(physical, delta, 1);
            }
        }
        wall_time += seconds(start);
        Values summed{};
        for (const auto &r : rhs)
            add_weighted(summed, r, 1);
        for (Index k = 0; k < summed.size(); ++k)
            if (std::abs(summed.at(k) - physical.at(k)) > 2e-12L)
                throw std::runtime_error("Discrete conservation ledger disagrees with the assembled rate.");
        return physical;
    }

    void advance(ConservativeField &current, const double end, const Index steps)
    {
        const double dt{end / static_cast<double>(steps)};
        const auto volume{op.geometry().cell_volumes()};
        const auto start{Clock::now()};
        for (Index i = 0; i < steps; ++i)
        {
            const auto rate0{assemble(current, first, dt)};
            for (Index c = 0; c < current.size(); ++c)
            {
                auto value{values(current.state(c))};
                add_weighted(value, first.at(c), dt / volume[c]);
                stage.set_state(c, state(value));
                inspect(stage.state(c));
            }
            const auto rate1{assemble(stage, second, dt)};
            for (Index c = 0; c < current.size(); ++c)
            {
                auto value{values(current.state(c))};
                for (auto &q : value)
                    q *= .5L;
                add_weighted(value, values(stage.state(c)), .5L);
                add_weighted(value, second.at(c), .5L * dt / volume[c]);
                current.set_state(c, state(value));
                inspect(current.state(c));
            }
            add_weighted(ledger, rate0, .5L * dt);
            add_weighted(ledger, rate1, .5L * dt);
        }
        elapsed += seconds(start);
    }

    void inspect(const ConservativeState &u)
    {
        const auto p{gas.evaluate(u).primitive};
        minimum_density = std::min(minimum_density, p.density);
        minimum_pressure = std::min(minimum_pressure, p.pressure);
        radial_max = std::max(radial_max, std::abs(p.velocity_r));
    }

    [[nodiscard]] Values balance(const ConservativeField &initial, const ConservativeField &current) const
    {
        Values error{};
        const auto volumes{op.geometry().cell_volumes()};
        for (Index c = 0; c < current.size(); ++c)
            add_weighted(error, subtract(values(current.state(c)), values(initial.state(c))), volumes[c]);
        return subtract(error, ledger);
    }

    void print(const ConservativeField &initial, const ConservativeField &current) const
    {
        const auto defects{balance(initial, current)};
        for (const auto defect : defects)
        {
            if (std::abs(defect) > 2e-12L)
                throw std::runtime_error("The accepted steps do not close their conservative balance.");
            std::cout << ',' << defect;
        }
        std::cout << ',' << minimum_density << ',' << minimum_pressure << ',' << radial_max << ',' << wall_defect << ','
                  << corrections << ",0," << assemblies << ',' << max_cfl << ',' << production_time << ','
                  << replay_time << ',' << wall_time << ',' << elapsed << '\n';
    }

    Wall wall;
    std::span<const EulerIntegralQuantities> sources;
    CaloricallyPerfectGas gas{all_mach::gamma, 1};
    AxisymmetricEulerSpatialOperator op;
    PreparedAxialWallFit prepared;
    EulerGradientAdjustment adjustment;
    EulerSpatialAssemblyTrace trace;
    Samples samples;
    CellRates first, second;
    ConservativeField stage;
    std::vector<Index> wall_faces;
    Values ledger{};
    Index corrections{}, assemblies{};
    double max_cfl{}, production_time{}, replay_time{}, wall_time{}, elapsed{};
    double minimum_density{std::numeric_limits<double>::infinity()}, minimum_pressure{minimum_density}, radial_max{};
    long double wall_defect{};
};

void field_errors(const Mesh &mesh, const AxisymmetricGeometry &geometry, const ConservativeField &field,
                  const ConservativeField &exact, const CaloricallyPerfectGas &gas, const double u_scale,
                  const double p_scale)
{
    VolumeErrorAccumulator<7> norms;
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto a{field.state(cell)}, b{exact.state(cell)};
        const auto pa{gas.evaluate(a).primitive}, pb{gas.evaluate(b).primitive};
        const std::array error{a.density - b.density,
                               (a.momentum_x - b.momentum_x) / u_scale,
                               (a.momentum_r - b.momentum_r) / u_scale,
                               (a.total_energy_density - b.total_energy_density) / p_scale,
                               (pa.velocity_x - pb.velocity_x) / u_scale,
                               (pa.velocity_r - pb.velocity_r) / u_scale,
                               (pa.pressure - pb.pressure) / p_scale};
        norms.add(geometry.cell_volumes()[cell], error);
    }
    for (const auto value : norms.finish())
        std::cout << ',' << value.rms;
}

void smooth_studies(const Fixture kind, const std::string_view label, const double mach, const double end = .25,
                    const Index steps = 64)
{
    constexpr Index n{8};
    const auto built{build_mesh(make_euler_tube(n, n))};
    const auto &mesh{built.mesh};
    const CaloricallyPerfectGas gas{all_mach::gamma, 1};
    const auto prof{profile_for(kind, mach)};
    const auto bc{boundaries(kind, prof, gas)};
    const Reference ref{mesh, prof, gas};
    for (const auto method : methods)
        for (const auto wall : {Wall::Historical, Wall::TracePressure})
        {
            ConservativeField current{ref.means};
            Evolution run{mesh, bc, method, wall, ref.sources};
            run.advance(current, end, steps);
            std::cout << "evolution," << label << ',' << mach << ',' << n << ',' << method.name << ',' << name(wall)
                      << ',' << end << ',' << steps;
            field_errors(mesh, run.op.geometry(), current, ref.means, gas, mach, mach * mach);
            run.print(ref.means, current);
        }
}

ConservativeField acoustic_field(const Mesh &mesh, const CaloricallyPerfectGas &gas, const double amplitude,
                                 const double time, const bool alternating)
{
    ConservativeField field{mesh.cell_count()};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        if (alternating)
        {
            const auto sign{cell % 2 == 0 ? 1 : -1};
            field.set_state(cell, gas.to_conservative({1, sign * amplitude, 0, static_cast<double>(thermal_pressure)}));
            continue;
        }
        constexpr long double pi{std::numbers::pi_v<long double>};
        const auto exact{integrate_axisymmetric_cell<4>(mesh, cell, [&](const long double x, const long double) {
            const auto perturbation{amplitude * std::cos(pi * x) * std::cos(pi * time)};
            const auto velocity{amplitude * std::sin(pi * x) * std::sin(pi * time)};
            const auto rho{1 + perturbation};
            return Values{rho, rho * velocity, 0,
                          (thermal_pressure + perturbation) / (all_mach::gamma - 1.) + .5L * rho * velocity * velocity};
        })};
        field.set_state(cell, state(exact.volume_average()));
    }
    return field;
}

void acoustic_study(const bool alternating)
{
    constexpr Index nx{32}, nr{2}, steps{512};
    constexpr double amplitude{1.e-6}, end{.5};
    const auto built{build_mesh(make_euler_tube(nx, nr))};
    const auto &mesh{built.mesh};
    const CaloricallyPerfectGas gas{all_mach::gamma, 1};
    const auto bc{boundaries(Fixture::Closed, {}, gas)};
    const auto initial{acoustic_field(mesh, gas, amplitude, 0, alternating)};
    const auto exact{acoustic_field(mesh, gas, alternating ? 0 : amplitude, end, false)};
    const Method method{methods.back()};
    for (const auto wall : {Wall::Historical, Wall::TracePressure})
    {
        ConservativeField current{initial};
        Evolution run{mesh, bc, method, wall, {}, !alternating};
        run.advance(current, end, steps);
        std::cout << "evolution," << (alternating ? "alternating" : "acoustic") << ',' << amplitude << ',' << nx << ','
                  << method.name << ',' << name(wall) << ',' << end << ',' << steps;
        field_errors(mesh, run.op.geometry(), current, exact, gas, amplitude, amplitude);
        run.print(initial, current);
    }
}

constexpr double acoustic_amplitude{1e-6};
constexpr long double pulse_center{.31L}, pulse_radius{.07L};

ConservativeField incident_pulse(const Mesh &mesh)
{
    ConservativeField field{mesh.cell_count()};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto integral{integrate_axisymmetric_cell<4>(mesh, cell, [](const long double x, const long double) {
            const auto s{(x - pulse_center) / pulse_radius};
            const auto p{
                std::abs(s) < 1 ? .5L * acoustic_amplitude * (1 + std::cos(std::numbers::pi_v<long double> * s)) : 0.L};
            return Values{1 + p, -(1 + p) * p, 0,
                          (thermal_pressure + p) / (all_mach::gamma - 1) + .5L * (1 + p) * p * p};
        })};
        field.set_state(cell, state(integral.volume_average()));
    }
    return field;
}

struct PulseMoment
{
    long double energy{}, weighted_time{}, peak{};

    void add(const double t, const long double value)
    {
        energy += value * value;
        weighted_time += value * value * t;
        peak = std::max(peak, std::abs(value));
    }
};

void pulse_reflection(const Mesh &mesh, const EulerBoundaryConditions &bc, const std::string_view label,
                      const Method method, const Wall wall, const AxialFit choice, const Index nx = 32,
                      const bool qualification = false)
{
    const double dt{1. / (32 * static_cast<double>(nx))};
    const Index steps{18 * nx}, probe{nx / 8};
    const auto initial{incident_pulse(mesh)};
    ConservativeField current{initial};
    Evolution run{mesh, bc, method, wall, {}, true, choice};
    PulseMoment incident, reflected;
    const auto x{run.op.reconstruction()->geometry().volume_centers()[probe].x};
    for (Index i = 1; i <= steps; ++i)
    {
        run.advance(current, dt, 1);
        const double t{dt * static_cast<double>(i)};
        const auto primitive{run.gas.evaluate(current.state(probe)).primitive};
        const long double p{primitive.pressure - thermal_pressure};
        constexpr long double window{.105L};
        if (std::abs(t - (pulse_center - x)) < window)
            incident.add(t, p - primitive.velocity_x);
        if (std::abs(t - (pulse_center + x)) < window)
            reflected.add(t, p + primitive.velocity_x);
    }
    if (!(incident.energy > 0) || !(reflected.energy > 0))
        throw std::runtime_error("The pulse did not cross the interior probe in both directions.");
    const auto delay{reflected.weighted_time / reflected.energy - incident.weighted_time / incident.energy - 2 * x};
    std::cout << "reflection,";
    if (qualification)
        std::cout << nx << ',';
    std::cout << label << ',' << std::sqrt(reflected.energy / incident.energy) << ',' << reflected.peak / incident.peak
              << ',' << delay;
    run.print(initial, current);
}

void compatible_acoustics(const Index nx = 32, const std::span<const AxialFit> fits = axial_fits,
                          const bool qualification = false)
{
    constexpr Index nr{2};
    const Index steps{16 * nx};
    constexpr double end{.5};
    const auto built{build_mesh(make_euler_tube(nx, nr))};
    const auto &mesh{built.mesh};
    const CaloricallyPerfectGas gas{all_mach::gamma, 1};
    const auto bc{boundaries(Fixture::Closed, {}, gas)};
    const auto method{methods.back()};
    const auto evaluate = [&](const AxialFit choice, const Wall wall) {
        const auto label{wall == Wall::Historical ? fit_name(choice) : name(wall)};
        for (const bool alternating : {false, true})
        {
            const auto initial{acoustic_field(mesh, gas, acoustic_amplitude, 0, alternating)};
            const auto exact{acoustic_field(mesh, gas, alternating ? 0 : acoustic_amplitude, end, false)};
            ConservativeField current{initial};
            Evolution run{mesh, bc, method, wall, {}, true, choice};
            run.advance(current, end, steps);
            std::cout << "compatible-" << (alternating ? "alternating" : "standing") << ',';
            if (qualification)
                std::cout << nx << ',';
            std::cout << label;
            field_errors(mesh, run.op.geometry(), current, exact, gas, acoustic_amplitude, acoustic_amplitude);
            run.print(initial, current);
        }
        pulse_reflection(mesh, bc, label, method, wall, choice, nx, qualification);
    };
    for (const auto fit : fits)
        evaluate(fit, Wall::Historical);
    if (!qualification)
        evaluate(AxialFit::Historical, Wall::TracePressure);
}

void compatible_corners(const std::span<const AxialFit> fits = axial_fits)
{
    constexpr Index n{8}, steps{128};
    constexpr double amplitude{1e-7}, end{.125};
    const CaloricallyPerfectGas gas{all_mach::gamma, 1};
    const PrimitiveState rest{1, 0, 0, static_cast<double>(thermal_pressure)};
    const auto bc{boundaries(Fixture::Closed, {}, gas)};
    for (const auto type : {EulerTubeCells::Triangle, EulerTubeCells::AxialHybrid})
    {
        const auto built{build_mesh(make_euler_tube(n, n, type))};
        const auto &mesh{built.mesh};
        const ConservativeField equilibrium{mesh.cell_count(), gas.to_conservative(rest)};
        ConservativeField seed{equilibrium};
        for (Index c = 0; c < seed.size(); ++c)
        {
            const auto p{mesh.cell_centers()[c]};
            constexpr double h{1. / static_cast<double>(n)};
            if (p.y < h && (p.x < h || p.x > 1 - h))
                seed.set_state(c, gas.to_conservative({rest.density, 0, amplitude * p.y / h, rest.pressure}));
        }
        for (const auto fit : fits)
        {
            ConservativeField current{seed};
            Evolution run{mesh, bc, methods.back(), Wall::Historical, {}, true, fit};
            run.advance(current, end, steps);
            std::cout << "compatible-corner," << (type == EulerTubeCells::Triangle ? "tri" : "hybrid") << ','
                      << fit_name(fit);
            field_errors(mesh, run.op.geometry(), current, equilibrium, gas, amplitude, amplitude);
            run.print(seed, current);
        }
    }
}

void qualification_mms()
{
    constexpr double end{.125};
    const CaloricallyPerfectGas eos{all_mach::gamma, 1};
    for (const auto &[n, mach, steps] :
         {std::tuple<Index, double, Index>{16, .001, 256}, {16, .001, 512}, {32, .001, 512}, {16, .01, 256}})
    {
        const auto built{build_mesh(make_euler_tube(n, n))};
        const Profile profile{false, mach};
        const auto bc{boundaries(Fixture::Closed, profile, eos)};
        const Reference ref{built.mesh, profile, eos};
        for (const auto fit : {AxialFit::Historical, AxialFit::Soft, AxialFit::MeanVariance})
        {
            ConservativeField current{ref.means};
            Evolution run{built.mesh, bc, methods.back(), Wall::Historical, ref.sources, true, fit};
            run.advance(current, end, steps);
            std::cout << "qualification-mms," << n << ',' << mach << ',' << steps << ',' << fit_name(fit);
            field_errors(built.mesh, run.op.geometry(), current, ref.means, eos, mach, mach * mach);
            run.print(ref.means, current);
        }
    }
}

void compatible_mms()
{
    constexpr double end{.125};
    constexpr Index steps{256};
    const CaloricallyPerfectGas gas{all_mach::gamma, 1};
    for (const Index n : {8, 16})
    {
        const auto built{build_mesh(make_euler_tube(n, n))};
        const auto &mesh{built.mesh};
        for (const double mach : {.01, .001})
        {
            const Profile profile{false, mach};
            const auto bc{boundaries(Fixture::Closed, profile, gas)};
            const Reference ref{mesh, profile, gas};
            for (const auto fit : {AxialFit::Historical, AxialFit::Soft})
            {
                ConservativeField current{ref.means};
                Evolution run{mesh, bc, methods.back(), Wall::Historical, ref.sources, true, fit};
                run.advance(current, end, steps);
                std::cout << "compatible-mms," << n << ',' << mach << ',' << fit_name(fit);
                field_errors(mesh, run.op.geometry(), current, ref.means, gas, mach, mach * mach);
                run.print(ref.means, current);
            }
        }
    }
}

void uniform_check()
{
    const auto built{build_mesh(make_euler_tube(4, 4))};
    const auto &mesh{built.mesh};
    const CaloricallyPerfectGas gas{all_mach::gamma, 1};
    const auto bc{euler_tube_conditions()};
    const auto u{gas.to_conservative({1, .5, 0, 1})};
    const ConservativeField initial{mesh.cell_count(), u};
    for (const auto wall : {Wall::Historical, Wall::TracePressure})
    {
        Evolution run{mesh, bc, methods.back(), wall};
        ConservativeField current{initial};
        run.advance(current, .01, 4);
        for (Index c = 0; c < current.size(); ++c)
            for (const auto defect : subtract(values(current.state(c)), values(u)))
                if (std::abs(defect) > 2e-14)
                    throw std::runtime_error("Uniform tangent state or axis source balance was lost.");
    }
}

} // namespace

int main(const int argc, char **argv)
{
    try
    {
        const std::span args{argv, static_cast<cfd::Index>(argc)};
        if (args.size() != 2)
            throw std::invalid_argument("Expected a wall dynamics experiment selector.");
        const std::string_view task{args[1]};
        std::cout << std::scientific << std::setprecision(17);
        if (task == "local")
        {
            local_wall_check();
            uniform_check();
        }
        else if (task == "smoke")
            smooth_studies(Fixture::Closed, "closed", .01, .03125, 8);
        else if (task == "evolve")
        {
            for (const double mach : {.1, .01, .001})
            {
                smooth_studies(Fixture::Shear, "shear", mach);
                smooth_studies(Fixture::Closed, "closed", mach);
            }
            acoustic_study(false);
            acoustic_study(true);
        }
        else if (task == "compatible")
            compatible_acoustics();
        else if (task == "corners")
            compatible_corners();
        else if (task == "mms")
            compatible_mms();
        else if (task == "qualify-acoustics")
            for (const Index nx : {32, 64})
                compatible_acoustics(nx, qualification_fits, true);
        else if (task == "qualify-corners")
            compatible_corners(qualification_fits);
        else if (task == "qualify-mms")
            qualification_mms();
        else
            throw std::invalid_argument("Expected local, smoke, evolve, compatible, corners, mms, qualify-acoustics, "
                                        "qualify-corners or qualify-mms.");
    }
    catch (const std::exception &error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
