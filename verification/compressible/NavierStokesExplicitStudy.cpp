#include "cfd/compressible/solvers/AxisymmetricNavierStokesSolver.hpp"
#include "cfd/io/VtkWriter.hpp"
#include "support/ViscousWallCases.hpp"

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>

namespace
{
using namespace cfd;
using namespace cfd::verification;
namespace fs = std::filesystem;
constexpr std::array components{&ConservativeState::density, &ConservativeState::momentum_x,
                                &ConservativeState::momentum_r, &ConservativeState::total_energy_density};
constexpr double mu{.03}, k{.05};
const CaloricallyPerfectGas gas(1.5, 1);

struct Manufactured
{
    viscous::Field field;
    ConservativeState derivative;
};

Manufactured manufactured(const Point2 p, const double t, const bool tube)
{
    auto q{wall::field(p, wall::Profile::Manufactured, tube, true)};
    constexpr double speed_slope{1.7}, temperature_slope{-.8};
    const double m{1 + speed_slope * t}, b{1 + temperature_slope * t};
    auto &s{q.sample};
    const auto old{s.value};
    s.value.axial_velocity *= m;
    s.value.radial_velocity *= m;
    s.value.temperature = 3 + b * (old.temperature - 3);
    auto &g{s.velocity_gradient};
    for (auto *v : {&g.axial, &g.radial})
        *v = {m * v->x, m * v->y};
    g.radial_velocity_over_radius *= m;
    s.temperature_gradient = {b * s.temperature_gradient.x, b * s.temperature_gradient.y};
    q.axial_laplacian *= m;
    q.radial_laplacian *= m;
    q.thermal_laplacian *= b;
    q.divergence_x *= m;
    q.divergence_r *= m;
    return {q,
            {0, q.density * speed_slope * old.axial_velocity, q.density * speed_slope * old.radial_velocity,
             q.density * (2 * temperature_slope * (old.temperature - 3) +
                          m * speed_slope *
                              (old.axial_velocity * old.axial_velocity + old.radial_velocity * old.radial_velocity))}};
}

ConservativeField exact_means(const Mesh &mesh, const double time, const bool tube)
{
    ConservativeField field(mesh.cell_count());
    for (Index c = 0; c < mesh.cell_count(); ++c)
    {
        const auto mean{integrate_axisymmetric_cell<4>(mesh, c, [=](long double x, long double r) {
                            const auto v{viscous::conservation(
                                manufactured({static_cast<double>(x), static_cast<double>(r)}, time, tube).field)};
                            return std::array<long double, 4>{v[0], v[1], v[2], v[3]};
                        }).volume_average()};
        field.set_state(c, {static_cast<double>(mean[0]), static_cast<double>(mean[1]), static_cast<double>(mean[2]),
                            static_cast<double>(mean[3])});
    }
    return field;
}

class ManufacturedSource
{
  public:
    ManufacturedSource(const Mesh &mesh, const bool tube)
    {
        for (Index j = 0; j < samples_.size(); ++j)
        {
            const double time{.02 * static_cast<double>(j)};
            auto &values{samples_.at(j)};
            values.resize(mesh.cell_count());
            for (Index c = 0; c < mesh.cell_count(); ++c)
            {
                const auto rhs{integrate_axisymmetric_cell<4>(mesh, c, [=](long double x, long double r) {
                                   const auto m{
                                       manufactured({static_cast<double>(x), static_cast<double>(r)}, time, tube)};
                                   const auto v{viscous::viscous_rate(m.field, mu, k)},
                                       e{viscous::convective_rate(m.field)}, d{m.derivative};
                                   return std::array<long double, 4>{
                                       d.density - e.density, d.momentum_x - e.momentum_x - v.momentum_x,
                                       d.momentum_r - e.momentum_r - v.momentum_r,
                                       d.total_energy_density - e.total_energy_density - v.total_energy_density};
                               }).revolved};
                values[c] = {static_cast<double>(rhs[0]), static_cast<double>(rhs[1]), static_cast<double>(rhs[2]),
                             static_cast<double>(rhs[3])};
            }
        }
    }

    /// The continuous source is cubic in time. Interpolate its four
    /// independent volume integrals exactly to keep stage evaluation inexpensive.
    void operator()(const double time, const std::span<EulerIntegralQuantities> out) const
    {
        const double s{time / .02};
        const std::array w{-(s - 1) * (s - 2) * (s - 3) / 6, s * (s - 2) * (s - 3) / 2, -s * (s - 1) * (s - 3) / 2,
                           s * (s - 1) * (s - 2) / 6};
        constexpr std::array member{&EulerIntegralQuantities::mass, &EulerIntegralQuantities::momentum_x,
                                    &EulerIntegralQuantities::momentum_r, &EulerIntegralQuantities::energy};
        for (Index j = 0; j < w.size(); ++j)
            for (Index c = 0; c < out.size(); ++c)
                for (const auto f : member)
                    out[c].*f += w.at(j) * (samples_.at(j)[c].*f);
    }

  private:
    std::array<std::vector<EulerIntegralQuantities>, 4> samples_;
};

double field_error(const AxisymmetricGeometry &geo, const ConservativeField &a, const ConservativeField &b)
{
    long double e{}, volume{};
    for (Index c = 0; c < a.size(); ++c)
    {
        const auto left{a.state(c)}, right{b.state(c)};
        const auto w{geo.cell_volumes()[c]};
        volume += w;
        for (const auto f : components)
        {
            const double diff{left.*f - right.*f};
            e += w * diff * diff;
        }
    }
    return std::sqrt(static_cast<double>(e / volume));
}

void temporal()
{
    std::cout << "domain,method,steps,accepted,rejected,error_discrete,error_continuous,reference_difference\n";
    for (const bool tube : {true, false})
    {
        const auto mesh{physical::make_mesh(6, {EulerTubeCells::Quad, tube ? 0 : wall::inner_annulus})};
        const AxisymmetricGeometry geo(mesh);
        const auto walls{wall::patches(wall::Profile::Manufactured, tube)};
        const auto initial{exact_means(mesh, 0, tube)};
        constexpr double end{.04};
        const auto exact{exact_means(mesh, end, tube)};
        const ManufacturedSource source(mesh, tube);
        const auto run = [&](const EulerTimeIntegrator time, const Index n) {
            AxisymmetricEulerOptions option;
            option.cfl = .65;
            option.time_integrator = time;
            option.spatial_mode = EulerSpatialDiscretization::PolynomialParity;
            AxisymmetricNavierStokesSolver solver(mesh, initial, gas, wall::convective(tube), {mu, k}, {walls}, option,
                                                  std::cref(source));
            for (Index j = 1; j <= n; ++j)
                (void)solver.advance_to(end * static_cast<double>(j) / static_cast<double>(n));
            const auto d{solver.diagnostics()};
            if (d.accepted_steps != n || d.rejected_steps != 0)
                throw std::runtime_error("Time-order ladder requires identical fixed steps.");
            return ConservativeField(solver.state());
        };
        const auto reference{run(EulerTimeIntegrator::SspRk2, 1024)}, coarse{run(EulerTimeIntegrator::SspRk2, 512)};
        const auto reference_error{field_error(geo, reference, coarse)};
        for (const auto scheme : {EulerTimeIntegrator::ForwardEuler, EulerTimeIntegrator::SspRk2})
            for (const Index n : {8, 16, 32, 64})
            {
                const auto state{run(scheme, n)};
                std::cout << (tube ? "tube" : "annulus") << ','
                          << (scheme == EulerTimeIntegrator::ForwardEuler ? "FE" : "RK2") << ',' << n << ',' << n
                          << ",0," << field_error(geo, state, reference) << ',' << field_error(geo, state, exact) << ','
                          << reference_error << '\n';
            }
    }
}

void write_fields(const fs::path &path, const AxisymmetricNavierStokesSolver &solver, const ConservativeField &rate,
                  const ConstantMolecularTransport transport)
{
    const auto &geo{solver.geometry()};
    const auto &mesh{geo.mesh()};
    const auto &state{solver.state()};
    constexpr std::array names{"density",
                               "pressure",
                               "temperature",
                               "velocity_x",
                               "velocity_r",
                               "Mach",
                               "specific_internal_energy",
                               "specific_total_energy",
                               "energy_rate_per_volume",
                               "dynamic_viscosity",
                               "thermal_conductivity"};
    std::array<std::vector<double>, names.size()> values;
    for (auto &v : values)
        v.resize(state.size());
    for (Index c = 0; c < state.size(); ++c)
    {
        const auto u{state.state(c)};
        const auto q{gas.evaluate(u)};
        const auto p{q.primitive};
        const double speed{std::hypot(p.velocity_x, p.velocity_r)};
        const std::array data{u.density,
                              p.pressure,
                              q.thermodynamics.temperature,
                              p.velocity_x,
                              p.velocity_r,
                              speed / q.thermodynamics.sound_speed,
                              q.thermodynamics.specific_internal_energy,
                              u.total_energy_density / u.density,
                              rate.state(c).total_energy_density / geo.cell_volumes()[c],
                              transport.dynamic_viscosity(),
                              transport.thermal_conductivity()};
        for (Index j = 0; j < data.size(); ++j)
            values.at(j)[c] = data.at(j);
    }
    std::array<VtkCellScalarData, names.size()> arrays{};
    for (Index j = 0; j < names.size(); ++j)
        arrays.at(j) = {names.at(j), values.at(j)};
    write_vtu(mesh, path, {arrays, {}, {}});
}

void boundary_csv(const fs::path &path, const AxisymmetricGeometry &geo, const ConservativeField &state,
                  const bool tube, const std::span<const ViscousWallPatch> patches,
                  const ConstantMolecularTransport transport, const WallNormalGradient wall_rule)
{
    if (transport.dynamic_viscosity() == 0 && transport.thermal_conductivity() == 0)
        return;
    AxisymmetricViscousOperator viscous(geo, transport, {patches, wall_rule});
    const auto &mesh{geo.mesh()};
    detail::AxisymmetricEulerSpatialOperator euler(mesh, gas, wall::convective(tube),
                                                   detail::EulerSpatialMode::PolynomialParity);
    detail::EulerSpatialAssemblyTrace trace(mesh.face_count(), mesh.cell_count());
    ConservativeField result(mesh.cell_count());
    (void)assemble_frozen_compressible(euler, state, &viscous, &result, {}, &trace);
    std::ofstream out(path);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out << std::setprecision(16)
        << "face,patch,x,r,revolved_area,pressure_force_x,pressure_force_r,viscous_force_x,"
           "viscous_force_r,tangential_stress,heat_out,heat_flux_out,imposed_temperature\n";
    for (Index f = 0; f < mesh.face_count(); ++f)
    {
        if (!mesh.face_adjacencies()[f].is_boundary() || viscous.quadrature().face_points(f).empty())
            continue;
        const auto load{viscous.wall_load(f, trace)};
        const auto center{mesh.face_centers()[f]};
        const auto vector{geo.face_area_vectors()[f]};
        const double area{std::hypot(vector.x, vector.y)};
        const auto normal{physical::normal(mesh, f)};
        const auto patch{mesh.face_boundary_ids()[f]};
        out << f << ',' << patch << ',' << center.x << ',' << center.y << ',' << area << ',' << load.pressure_on_fluid.x
            << ',' << load.pressure_on_fluid.y << ',' << load.viscous_on_fluid.x << ',' << load.viscous_on_fluid.y
            << ',' << (normal.x * load.viscous_on_fluid.y - normal.y * load.viscous_on_fluid.x) / area << ','
            << load.heat_out << ',' << load.heat_out / area << ',';
        if (const auto *t{std::get_if<IsothermalWall>(&std::get<NoSlipWall>(patches[patch]).thermal)})
            out << t->temperature;
        out << '\n';
    }
}

void trajectory(const fs::path &directory, const std::string_view name, const bool tube, const bool shear,
                const ConstantMolecularTransport transport,
                const WallNormalGradient wall_rule = WallNormalGradient::PolynomialMoments)
{
    const auto mesh{physical::make_mesh(10, {EulerTubeCells::Quad, tube ? 0 : wall::inner_annulus})};
    auto patches{wall::patches(wall::Profile::LogHeat, tube)};
    if (shear)
    {
        if (!tube)
            patches[0] = NoSlipWall{};
        patches[1] = NoSlipWall{};
    }
    const auto initial = [&] {
        if (shear)
        {
            auto field{exact_means(mesh, 0, tube)};
            for (Index c = 0; c < field.size(); ++c)
            {
                auto u{field.state(c)};
                const auto p{gas.evaluate(u).primitive};
                field.set_state(c, {1, p.velocity_x, p.velocity_r,
                                    6 + .5 * (p.velocity_x * p.velocity_x + p.velocity_r * p.velocity_r)});
            }
            return field;
        }
        ConservativeField field(mesh.cell_count());
        for (Index c = 0; c < field.size(); ++c)
            field.set_state(c, {1, 0, 0, tube ? 6.0 : 6.4});
        return field;
    }();
    AxisymmetricEulerOptions option;
    option.cfl = .5;
    option.collect_timings = true;
    option.time_integrator = EulerTimeIntegrator::SspRk2;
    option.spatial_mode = EulerSpatialDiscretization::PolynomialParity;
    AxisymmetricNavierStokesSolver solver(mesh, initial, gas, wall::convective(tube), transport, {patches, wall_rule},
                                          option);
    const auto path{directory / std::string(name)};
    fs::create_directories(path);
    std::ofstream out(path / "history.csv");
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out << std::setprecision(16);
    out << "time,dt,convective_dt,diffusive_dt,accepted,rejected,mass,total_energy,kinetic,internal,min_T,max_T,heat_"
           "out,"
           "integrated_heat,wall_work,hoop_rate,mass_balance,energy_balance,axial_balance,radial_balance,global_heat_"
           "defect\n";
    double heat{}, maximum_defect{}, diagnostics_s{}, export_s{};
    using Clock = std::chrono::steady_clock;
    const auto initial_energy{solver.diagnostics().integrals.energy};
    Index snapshot{};
    write_fields(path / "state-0.vtu", solver, solver.evaluate_integrated_rate(), transport);
    const auto start{Clock::now()};
    for (const double deadline : {.025, .05, .1})
    {
        while (solver.diagnostics().time < deadline)
        {
            const auto limit{solver.evaluate_step_limit()};
            const auto d{solver.step(deadline)};
            const auto diagnostic_start{Clock::now()};
            const auto diag{solver.transport_diagnostics().last_step};
            heat += d.time_step * diag.viscous_boundary.heat_out;
            double low{std::numeric_limits<double>::infinity()}, high{}, kinetic{};
            for (Index c = 0; c < mesh.cell_count(); ++c)
            {
                const auto u{solver.state().state(c)};
                const auto q{gas.evaluate(u)};
                const auto T{q.thermodynamics.temperature};
                low = std::min(T, low);
                high = std::max(T, high);
                kinetic += .5 * (u.momentum_x * u.momentum_x + u.momentum_r * u.momentum_r) / u.density *
                           solver.geometry().cell_volumes()[c];
            }
            const double defect{d.integrals.energy - initial_energy + heat};
            maximum_defect = std::max(maximum_defect, std::abs(defect));
            out << d.time << ',' << d.time_step << ',' << limit.convective << ',' << limit.diffusive << ','
                << d.accepted_steps << ',' << d.rejected_steps << ',' << d.integrals.mass << ',' << d.integrals.energy
                << ',' << kinetic << ',' << d.integrals.energy - kinetic << ',' << low << ',' << high << ','
                << diag.viscous_boundary.heat_out << ',' << heat << ',' << diag.viscous_boundary.work << ','
                << diag.hoop_source << ',' << d.balance_error.mass << ',' << d.balance_error.energy << ','
                << d.balance_error.momentum_x << ',' << d.balance_error.momentum_r << ',' << defect << '\n';
            diagnostics_s += std::chrono::duration<double>(Clock::now() - diagnostic_start).count();
        }
        const auto export_start{Clock::now()};
        write_fields(path / ("state-" + std::to_string(++snapshot) + ".vtu"), solver, solver.evaluate_integrated_rate(),
                     transport);
        export_s += std::chrono::duration<double>(Clock::now() - export_start).count();
    }
    const auto boundary_start{Clock::now()};
    boundary_csv(path / "walls.csv", solver.geometry(), solver.state(), tube, patches, transport, wall_rule);
    export_s += std::chrono::duration<double>(Clock::now() - boundary_start).count();
    const auto t{solver.transport_timings()};
    const auto e{solver.time_engine_timings()};
    const auto elapsed{std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()};
    std::cout << name << ',' << solver.diagnostics().accepted_steps << ',' << solver.diagnostics().rejected_steps << ','
              << maximum_defect << ',' << elapsed << ',' << t.viscous_assemblies << ',' << t.viscous_seconds << ','
              << t.gradient_seconds << ',' << t.step_limit_seconds << ',' << e.assembly_seconds << ','
              << e.time_update_seconds << ',' << diagnostics_s << ',' << export_s << ','
              << solver.transport_workspace_bytes() << '\n';
}
} // namespace

int main(int argc, char **argv)
try
{
    std::cout << std::setprecision(16);
    if (argc == 2 && std::string_view(argv[1]) == "temporal")
        temporal();
    else if (argc == 3 && std::string_view(argv[1]) == "trajectories")
    {
        const fs::path folder(argv[2]);
        if (fs::exists(folder))
            throw std::invalid_argument("Provide a new trajectory output directory.");
        std::cout << "case,steps,rejected,energy_defect,wall_s,viscous_assemblies,viscous_s,gradient_s,limit_s,"
                     "total_assembly_s,update_s,diagnostics_s,export_s,transport_bytes\n";
        trajectory(folder, "shear-tube", true, true, {.1, .04});
        trajectory(folder, "euler-control", true, true, {0, 0});
        trajectory(folder, "annulus-hot-outer", false, false, {.03, .12});
        trajectory(folder, "tube-hot-outer", true, false, {.03, .12});
        trajectory(folder, "annulus-one-cell", false, false, {.03, .12}, WallNormalGradient::OneCell);
    }
    else
        return 2;
}
catch (const std::exception &error)
{
    std::cerr << "Explicit Navier-Stokes study: " << error.what() << '\n';
    return 1;
}
