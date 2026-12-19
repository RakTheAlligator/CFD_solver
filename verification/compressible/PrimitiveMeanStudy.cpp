#include "cfd/compressible/solvers/AxisymmetricNavierStokesSolver.hpp"
#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"
#include "support/PrimitiveMeanReconstruction.hpp"
#include "support/ViscousWallCases.hpp"

#include <chrono>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <optional>

namespace
{
using namespace cfd;
using namespace cfd::verification;
using namespace cfd::verification::primitive_mean;
using Clock = std::chrono::steady_clock;

constexpr double cv{2};
constexpr std::array<ViscousWallPatch, 4> insulated{ViscousAxis{}, NoSlipWall{}, NoSlipWall{}, NoSlipWall{}};

void require(const bool ok, const std::string_view message)
{
    if (!ok)
        throw std::runtime_error(std::string{message});
}

void near(const double actual, const double expected, const double tolerance = 2e-12)
{
    require(std::isfinite(actual) && std::abs(actual - expected) <= tolerance,
            "A primitive mean or geometric identity failed.");
}

struct Profile
{
    double rho{1}, ux{}, ur{}, t{3};
};

Profile profile(const Index test, const Point2 p)
{
    const auto [x, r]{p};
    switch (test)
    {
    case 0:
        return {1, .2, 0, 3};
    case 1:
        return {1 + .3 * x, .2, 0, 3};
    case 2:
        return {1, 0, 0, 3 + .8 * x * x + .2 * r * r};
    case 3:
        return {1 + .3 * x, 0, 0, 3 + .8 * x};
    case 4:
        return {1, .6 * x, 0, 3};
    case 5:
        return {1 + .3 * x, .6 * x, 0, 3};
    case 6:
        return {1, 0, .4 * r, 3};
    case 7:
        return {1 + .2 * x + .1 * r * r, .2 * x + .1 * r * r, r * (.4 + .1 * x + .1 * r * r), 3 + .3 * x + .2 * r * r};
    case 8:
        return {1 + .2 * x, .1 * x, 0, 3 + (x - .5) * (x - .5) - .1 * r * r};
    case 9:
        return x < .5 ? Profile{.3, 5, 0, 15} : Profile{1, 0, 0, .15};
    default:
        throw std::logic_error("Unknown analytical profile.");
    }
}

struct Reference
{
    ConservativeState conservative;
    PhysicalPrimitives primitive, favre;
    double density_covariance{}, velocity_variance{};
};

template <typename Field> Reference reference(const Mesh &mesh, const Index cell, const Field &field)
{
    const auto s{
        integrate_axisymmetric_cell<9>(mesh, cell, [&](const long double x, const long double r) {
            const auto p{field(Point2{static_cast<double>(x), static_cast<double>(r)})};
            const long double density{p.rho}, ux{p.ux}, ur{p.ur}, t{p.t}, kinetic{density * (ux * ux + ur * ur)};
            return std::array{
                density, density * ux, density * ur, density * t, kinetic, ux, ur, t, cv * density * t + kinetic / 2};
        }).volume_average()};
    const long double ux{s[1] / s[0]}, ur{s[2] / s[0]}, t{s[3] / s[0]};
    return {
        {static_cast<double>(s[0]), static_cast<double>(s[1]), static_cast<double>(s[2]), static_cast<double>(s[8])},
        {static_cast<double>(s[5]), static_cast<double>(s[6]), static_cast<double>(s[7])},
        {static_cast<double>(ux), static_cast<double>(ur), static_cast<double>(t)},
        static_cast<double>(t - s[7]),
        static_cast<double>(s[4] / s[0] - ux * ux - ur * ur)};
}

void controls()
{
    const auto mesh{build_mesh(make_euler_tube(8, 8)).mesh};
    const AxisymmetricGeometry geometry{mesh};
    const CaloricallyPerfectGas gas{1.5, 1};
    Reconstruction op{geometry, gas, true};
    ConservativeField field(mesh.cell_count());
    std::vector<Reference> exact(field.size());
    std::vector<PhysicalPrimitives> means(field.size());
    std::cout << "case,method,status,max_velocity_mean,max_temperature_mean,min_T,max_T\n";
    for (Index test = 0; test < 10; ++test)
    {
        for (Index cell = 0; cell < field.size(); ++cell)
        {
            exact[cell] = reference(mesh, cell, [&](const Point2 p) { return profile(test, p); });
            const auto v{exact[cell]};
            field.set_state(cell, v.conservative);
            const auto d{decode(gas, v.conservative)};
            near(d.axial_velocity, v.favre.axial_velocity);
            near(d.radial_velocity, v.favre.radial_velocity);
            near(d.temperature, v.favre.temperature + v.velocity_variance / (2 * cv));
            near(d.temperature - v.primitive.temperature, v.density_covariance + v.velocity_variance / (2 * cv));
            constexpr double variance_x{1. / (8 * 8 * 12)};
            if (test == 1)
                near(d.temperature, 3);
            if (test == 2)
                near(d.temperature - profile(test, op.centers()[cell]).t,
                     .8 * variance_x + .2 * cell_covariance(mesh, cell, op.centers()[cell]).rr);
            if (test == 3)
                near(v.density_covariance, .3 * .8 * variance_x / v.conservative.density);
            if (test == 4)
                near(v.velocity_variance, .6 * .6 * variance_x);
            if (test == 5)
                near(d.axial_velocity - v.primitive.axial_velocity, .3 * .6 * variance_x / v.conservative.density);
        }

        op.fit(field);
        if (test == 6)
        {
            const auto moments{cell_covariance(mesh, 0, op.centers().front())};
            near(op.centers().front().y, 2. / (3 * 8));
            near(moments.rr, 1. / (18 * 8 * 8));
            near(moments.xr, 0);
            const auto q{op.point_sample(0, field.state(0), {op.centers().front().x, 0})};
            near(q.value.radial_velocity, 0);
            near(q.velocity_gradient.radial_velocity_over_radius, .4);
            require(exact.front().primitive.radial_velocity > 0, "Axis cell mean must retain radial velocity.");
            const auto stress{stokes_stress(q.velocity_gradient, {1, 0})};
            near(stress.hoop_normal, 2 * .4 / 3);
        }

        for (const auto method : methods)
        {
            try
            {
                op.convert(method, field, means);
            }
            catch (const EulerStateAdmissibilityError &)
            {
                require(test == 9, "An experimental method rejected a smooth analytical control.");
                std::cout << test + 1 << ',' << name(method) << ",rejected,,,,\n";
                continue;
            }
            double velocity{}, temperature{}, minimum{std::numeric_limits<double>::infinity()}, maximum{};
            for (Index cell = 0; cell < field.size(); ++cell)
            {
                const auto p{exact[cell].primitive}, q{means[cell]};
                velocity = std::max(
                    velocity, std::hypot(q.axial_velocity - p.axial_velocity, q.radial_velocity - p.radial_velocity));
                temperature = std::max(temperature, std::abs(q.temperature - p.temperature));
                minimum = std::min(minimum, q.temperature);
                maximum = std::max(maximum, q.temperature);
            }
            if (test < 3)
            {
                near(velocity, 0);
                near(temperature, 0);
            }
            if (method == Method::Moments && (test == 4 || test == 6))
                near(temperature, 0);
            std::cout << test + 1 << ',' << name(method) << ",accepted," << velocity << ',' << temperature << ','
                      << minimum << ',' << maximum << '\n';
        }
    }
}

class Input
{
  public:
    Input(const AxisymmetricGeometry &geometry, const bool parity, const CaloricallyPerfectGas gas, const Method method)
        : means_(geometry.mesh().cell_count()), gas_(gas), method_(method)
    {
        if (method_ != Method::Historical)
            reconstruction_.emplace(geometry, gas, parity);
    }

    void fit(const ConservativeField &state)
    {
        if (reconstruction_)
            reconstruction_->fit(state);
    }

    void convert(const ConservativeField &state)
    {
        if (reconstruction_)
            reconstruction_->convert(method_, state, means_);
        else
            decode_physical_primitives(state, gas_, means_);
    }

    [[nodiscard]] std::span<const PhysicalPrimitives> means() const noexcept
    {
        return means_;
    }

    [[nodiscard]] std::size_t extra_bytes() const noexcept
    {
        return reconstruction_ ? reconstruction_->extra_bytes() : 0;
    }

  private:
    std::vector<PhysicalPrimitives> means_;
    CaloricallyPerfectGas gas_;
    Method method_;
    std::optional<Reconstruction> reconstruction_;
};

void diffusion_matrix(const bool skew, const double epsilon)
{
    const auto mesh{physical::make_mesh(5, {skew ? EulerTubeCells::Mixed : EulerTubeCells::Quad, 0, skew ? .18 : 0.,
                                            skew ? 1.5 : 0., skew ? .16 : 0.})};
    const AxisymmetricGeometry geometry{mesh};
    const CaloricallyPerfectGas gas{1.5, 1};
    const ConstantMolecularTransport properties{0, .5};
    const ViscousWallConfiguration walls{insulated, WallNormalGradient::ProjectedOwner};
    const auto boundaries{wall::convective(true)};
    const AxisymmetricEulerOptions options{.cfl = .25};
    const NavierStokesSetup setup{
        mesh, gas, boundaries, properties, walls, options, ViscousTemperatureContract::ConstantTransport};
    ConservativeField field(mesh.cell_count());
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        const auto q{reference(mesh, cell, [](const Point2 p) { return Profile{1 + .4 * p.x, 0, 0, 3}; })};
        field.set_state(cell, q.conservative);
    }
    AxisymmetricNavierStokesSolver solver{setup, field};
    const auto limit{solver.evaluate_step_limit()};
    AxisymmetricViscousOperator op{geometry, properties, walls, ViscousTemperatureContract::ConstantTransport};
    for (const auto method : methods)
    {
        Input input{geometry, true, gas, method};
        std::vector<double> plus(field.size());
        for (Index column = 0; column < field.size(); ++column)
        {
            const double original{field.total_energy_density()[column]};
            const double delta{cv * field.density()[column] * epsilon};
            field.total_energy_density()[column] = original + delta;
            input.fit(field);
            input.convert(field);
            op.assemble_primitives(input.means(), {});
            std::ranges::copy(op.residual().total_energy_density(), plus.begin());
            field.total_energy_density()[column] = original - delta;
            input.fit(field);
            input.convert(field);
            op.assemble_primitives(input.means(), {});
            for (Index row = 0; row < field.size(); ++row)
            {
                const double capacity{cv * field.density()[row] * geometry.cell_volumes()[row]};
                const double d{(plus[row] - op.residual().total_energy_density()[row]) / (2 * epsilon * capacity)};
                std::cout << (skew ? "curved-hybrid" : "tensor-quad") << ',' << name(method) << ',' << epsilon << ','
                          << row << ',' << column << ',' << capacity << ',' << mesh.cell_centers()[row].x << ','
                          << limit.combined << ',' << limit.diffusive << ',' << d << '\n';
            }
            field.total_energy_density()[column] = original;
        }
    }
}

using Components = std::array<double, 4>;

Components components(const ConservativeState u)
{
    return {u.density, u.momentum_x, u.momentum_r, u.total_energy_density};
}

ConservativeState state(const Components &q)
{
    return {q[0], q[1], q[2], q[3]};
}

enum class Flow : std::uint8_t
{
    Annulus,
    Tube,
    Curved,
    Jump
};

ConservativeField trajectory(const Flow flow, const Method method, const bool rk2, const Index split,
                             const ViscousTemperatureContract policy,
                             const ConservativeField *const double_step = nullptr)
{
    const bool tube{flow != Flow::Annulus}, curved{flow == Flow::Curved}, jump{flow == Flow::Jump};
    const auto mesh{physical::make_mesh(8, {curved ? EulerTubeCells::Mixed : EulerTubeCells::Quad, tube ? 0. : .3,
                                            curved ? .18 : 0., curved ? .8 : 0., curved ? .08 : 0.})};
    const AxisymmetricGeometry geometry{mesh};
    const CaloricallyPerfectGas gas{1.5, 1};
    const auto profile_kind{curved || jump ? wall::Profile::Rest : wall::Profile::Manufactured};
    const auto laws{curved || jump ? insulated : wall::patches(profile_kind, tube)};
    const auto boundaries{wall::convective(tube)};
    const ViscousWallConfiguration walls{laws, curved || jump ? WallNormalGradient::ProjectedOwner
                                                              : WallNormalGradient::PolynomialMoments};
    const ConstantMolecularTransport properties{jump ? 0. : .025, .04};
    const AxisymmetricEulerOptions options{.cfl = .2};
    const NavierStokesSetup setup{mesh, gas, boundaries, properties, walls, options, policy};
    ConservativeField accepted(mesh.cell_count()), stage(accepted.size()), candidate(accepted.size());
    ConservativeField first(accepted.size()), second(accepted.size()), trial(accepted.size());
    std::vector<Components> source(accepted.size());
    for (Index cell = 0; cell < accepted.size(); ++cell)
    {
        const auto analytic = [&](const Point2 p) { return wall::field(p, profile_kind, tube, !curved && !jump); };
        const auto q{reference(mesh, cell, [&](const Point2 p) {
            const auto f{analytic(p)};
            const auto w{f.sample.value};
            if (jump)
                return p.x < .5 ? Profile{.3, 0, 0, 15} : Profile{1, 0, 0, .15};
            if (curved)
                return Profile{1, .05 * p.x, 0, 3 + .15 * p.x};
            return Profile{f.density, w.axial_velocity, w.radial_velocity, w.temperature};
        })};
        accepted.set_state(cell, q.conservative);
        if (curved || jump)
            continue;
        const auto integral{integrate_axisymmetric_cell<4>(mesh, cell, [&](const long double x, const long double r) {
            const auto f{analytic({static_cast<double>(x), static_cast<double>(r)})};
            const auto c{components(viscous::convective_rate(f))};
            const auto v{components(
                viscous::viscous_rate(f, properties.dynamic_viscosity(), properties.thermal_conductivity()))};
            return std::array<long double, 4>{-c[0] - v[0], -c[1] - v[1], -c[2] - v[2], -c[3] - v[3]};
        })};
        for (std::size_t i = 0; i < 4; ++i)
            source[cell].at(i) = static_cast<double>(integral.revolved.at(i));
    }
    const ConservativeField initial{accepted};
    detail::AxisymmetricEulerSpatialOperator convection{mesh, gas, boundaries};
    AxisymmetricViscousOperator viscous{geometry, properties, walls, policy};
    Input input{geometry, tube, gas, method};

    const auto assemble = [&](const ConservativeField &u, ConservativeField &out) {
        convection.assemble(u);
        input.fit(u);
        input.convert(u);
        viscous.assemble_primitives(input.means(), {});
        for (Index cell = 0; cell < u.size(); ++cell)
        {
            auto a{components(convection.residual().state(cell))};
            const auto b{components(viscous.residual().state(cell))};
            for (std::size_t j = 0; j < a.size(); ++j)
                a.at(j) += b.at(j) + source[cell].at(j);
            out.set_state(cell, state(a));
        }
        const auto e{convection.boundary_outflow()};
        const auto v{viscous.boundary_flux()};
        Components boundary{-e.mass, -e.momentum_x + v.traction.x,
                            -e.momentum_r + v.traction.y + convection.radial_source(), -e.energy + v.work - v.heat_out};
        for (const auto h : viscous.hoop_sources())
            boundary[2] += h;
        for (const auto &s : source)
            for (std::size_t j = 0; j < s.size(); ++j)
                boundary.at(j) += s.at(j);
        return boundary;
    };
    const auto advance = [&](const ConservativeField &u, const ConservativeField &first_rate,
                             const ConservativeField &second_rate, ConservativeField &out, const double dt,
                             const bool average) {
        for (Index cell = 0; cell < u.size(); ++cell)
        {
            auto q{components(u.state(cell))};
            const auto a{components(first_rate.state(cell))}, b{components(second_rate.state(cell))};
            const double scale{dt / geometry.cell_volumes()[cell]};
            for (std::size_t j = 0; j < q.size(); ++j)
                q.at(j) += scale * (average ? (a.at(j) + b.at(j)) / 2 : a.at(j));
            out.set_state(cell, state(q));
        }
    };
    std::string_view outcome{"complete"};
    Index steps{}, rejected{};
    double time{}, accepted_hoop{};
    ViscousNormalFlux accepted_boundary{};
    constexpr double target{.001};
    const Index count{10 * split};
    const double dt{target / static_cast<double>(count)};
    std::array<long double, 4> integrated{};
    const auto begin{Clock::now()};
    try
    {
        if (!jump)
        {
            AxisymmetricNavierStokesSolver baseline{setup, initial};
            require(dt < baseline.evaluate_step_limit().combined,
                    "Pilot time step must be below historical initial estimate.");
        }
        auto rates{assemble(accepted, first)};
        const auto record_viscous_rates = [&] {
            accepted_boundary = viscous.boundary_flux();
            const auto hoop{viscous.hoop_sources()};
            accepted_hoop = std::accumulate(hoop.begin(), hoop.end(), 0.0);
        };
        record_viscous_rates();
        for (; steps < count; ++steps)
        {
            if (rk2)
            {
                advance(accepted, first, first, stage, dt, false);
                const auto intermediate{assemble(stage, second)};
                advance(accepted, first, second, candidate, dt, true);
                for (std::size_t j = 0; j < rates.size(); ++j)
                    rates.at(j) = (rates.at(j) + intermediate.at(j)) / 2;
            }
            else
                advance(accepted, first, first, candidate, dt, false);
            const auto next{assemble(candidate, trial)};
            record_viscous_rates();
            for (Index cell = 0; cell < accepted.size(); ++cell)
            {
                accepted.set_state(cell, candidate.state(cell));
                first.set_state(cell, trial.state(cell));
            }
            for (std::size_t j = 0; j < integrated.size(); ++j)
                integrated.at(j) += static_cast<long double>(dt) * rates.at(j);
            rates = next;
            time = dt * static_cast<double>(steps + 1);
        }
    }
    catch (const ViscousTemperatureError &)
    {
        outcome = "trace-rejected";
        ++rejected;
    }
    catch (const EulerStateAdmissibilityError &)
    {
        outcome = "state-rejected";
        ++rejected;
    }
    require(jump || outcome == "complete", "A smooth pilot did not reach the common final time.");
    const auto elapsed{std::chrono::duration<double, std::milli>(Clock::now() - begin).count()};
    std::array<long double, 4> change{}, square{};
    std::array<long double, 3> primitive_square{};
    long double total_volume{}, time_difference{};
    double minimum{std::numeric_limits<double>::infinity()};
    for (Index cell = 0; cell < accepted.size(); ++cell)
    {
        const auto before{components(initial.state(cell))}, after{components(accepted.state(cell))};
        const auto p0{decode(gas, initial.state(cell))}, p1{decode(gas, accepted.state(cell))};
        const double volume{geometry.cell_volumes()[cell]};
        if (double_step)
        {
            const long double change_in_energy{after[3] - double_step->total_energy_density()[cell]};
            time_difference += volume * change_in_energy * change_in_energy;
        }
        minimum = std::min(minimum, p1.temperature);
        total_volume += volume;
        for (std::size_t j = 0; j < change.size(); ++j)
        {
            const long double difference{after.at(j) - before.at(j)};
            change.at(j) += volume * difference;
            square.at(j) += volume * difference * difference;
        }
        const std::array delta{p1.axial_velocity - p0.axial_velocity, p1.radial_velocity - p0.radial_velocity,
                               p1.temperature - p0.temperature};
        for (std::size_t j = 0; j < delta.size(); ++j)
            primitive_square.at(j) += volume * delta.at(j) * delta.at(j);
    }
    double balance{};
    for (std::size_t j = 0; j < integrated.size(); ++j)
        balance = std::max(balance, static_cast<double>(std::abs(change.at(j) - integrated.at(j))));
    require(balance < 2e-12, "Pilot accepted trajectory violates the integrated balance.");
    const auto label{flow == Flow::Annulus ? "annulus"
                     : flow == Flow::Tube  ? "tube"
                     : curved              ? "curved-hybrid"
                                           : "jump"};
    std::cout << label << ',' << name(method) << ',' << to_string(policy) << ',' << (rk2 ? "RK2" : "FE") << ',' << split
              << ',' << outcome << ',' << time << ',' << steps << ',' << rejected << ',' << minimum << ',' << balance;
    for (const auto q : square)
        std::cout << ',' << std::sqrt(q / total_volume);
    for (const auto q : primitive_square)
        std::cout << ',' << std::sqrt(q / total_volume);
    std::cout << ',' << accepted_boundary.heat_out << ',' << accepted_boundary.traction.x << ','
              << accepted_boundary.traction.y << ',' << accepted_boundary.work << ',' << accepted_hoop << ',' << elapsed
              << ',';
    if (double_step)
        std::cout << std::sqrt(time_difference / total_volume);
    std::cout << '\n';
    return accepted;
}

void geometry_controls()
{
    const std::array triangle{Point2{0, 0}, Point2{1, 0}, Point2{0, 1}};
    const auto integral{integrate_axisymmetric_cell<3>(
        triangle, [](const long double x, const long double r) { return std::array{x, r, (x - .25L) * (r - .5L)}; })};
    const auto means{integral.volume_average()};
    near(static_cast<double>(means[0]), .25);
    near(static_cast<double>(means[1]), .5);
    near(static_cast<double>(means[2]), -.025);
    near(static_cast<double>(integral.volume), std::numbers::pi / 3);

    auto raw{make_euler_tube(6, 6)};
    const auto original{build_mesh(RawMeshData{raw}).mesh};
    const auto count{raw.cell_types.size()};
    for (Index i = 0, j = count - 1; i < j; ++i, --j)
        std::swap_ranges(raw.cell_nodes.begin() + static_cast<std::ptrdiff_t>(4 * i),
                         raw.cell_nodes.begin() + static_cast<std::ptrdiff_t>(4 * (i + 1)),
                         raw.cell_nodes.begin() + static_cast<std::ptrdiff_t>(4 * j));
    const auto reversed{build_mesh(std::move(raw)).mesh};
    const AxisymmetricGeometry first{original}, second{reversed};
    const CaloricallyPerfectGas gas{1.5, 1};
    ConservativeField a(original.cell_count()), b(reversed.cell_count());
    for (Index cell = 0; cell < a.size(); ++cell)
    {
        const auto w{reference(original, cell, [](const Point2 p) { return profile(7, p); })};
        a.set_state(cell, w.conservative);
        b.set_state(a.size() - 1 - cell, w.conservative);
    }
    for (const auto method : methods)
    {
        Input left{first, true, gas, method}, right{second, true, gas, method};
        left.fit(a);
        right.fit(b);
        left.convert(a);
        right.convert(b);
        for (Index cell = 0; cell < a.size(); ++cell)
        {
            const auto p{left.means()[cell]}, q{right.means()[a.size() - 1 - cell]};
            near(p.axial_velocity, q.axial_velocity);
            near(p.radial_velocity, q.radial_velocity);
            near(p.temperature, q.temperature);
        }
    }
}

void trajectories()
{
    std::cout
        << "case,method,policy,scheme,split,status,time,accepted,rejected,Tmin,balance,rho_L2,mx_L2,mr_L2,E_L2,"
           "ux_proxy_L2,ur_proxy_L2,T_proxy_L2,heat_out,traction_x,traction_r,wall_work,hoop,ms,halved_step_E_L2\n";
    for (const auto method : methods)
    {
        const auto annulus{trajectory(Flow::Annulus, method, true, 1, ViscousTemperatureContract::PositiveTrace)};
        (void)trajectory(Flow::Annulus, method, true, 2, ViscousTemperatureContract::PositiveTrace, &annulus);
        const auto tube{trajectory(Flow::Tube, method, false, 1, ViscousTemperatureContract::PositiveTrace)};
        (void)trajectory(Flow::Tube, method, false, 2, ViscousTemperatureContract::PositiveTrace, &tube);
        trajectory(Flow::Curved, method, true, 1, ViscousTemperatureContract::ConstantTransport);
        for (const auto policy :
             {ViscousTemperatureContract::PositiveTrace, ViscousTemperatureContract::ConstantTransport})
            trajectory(Flow::Jump, method, true, 1, policy);
    }
}

void costs()
{
    const auto mesh{physical::make_mesh(16, {EulerTubeCells::Mixed, 0, .18, .8, .08})};
    const AxisymmetricGeometry geometry{mesh};
    const CaloricallyPerfectGas gas{1.5, 1};
    const ViscousWallConfiguration walls{insulated, WallNormalGradient::ProjectedOwner};
    const ConstantMolecularTransport properties{.025, .04};
    ConservativeField field(mesh.cell_count());
    for (Index cell = 0; cell < field.size(); ++cell)
        field.set_state(cell, reference(mesh, cell, [](const Point2 p) { return profile(7, p); }).conservative);
    std::cout << "repeat,method,cells,faces,prepare_ms,fit_ms,convert_ms,viscous_ms,extra_bytes,workspace_bytes\n";
    for (std::size_t sample = 0; sample < 7; ++sample)
        for (std::size_t i = 0; i < methods.size(); ++i)
        {
            const auto method{methods.at((sample + i) % methods.size())};
            const auto start{Clock::now()};
            Input input{geometry, true, gas, method};
            AxisymmetricViscousOperator op{geometry, properties, walls};
            const auto ready{Clock::now()};
            const auto elapsed = [](const Clock::time_point from, const Clock::time_point to) {
                return std::chrono::duration<double, std::milli>(to - from).count();
            };
            constexpr Index repeats{8};
            double fit{}, convert{}, assemble{};
            for (Index pass = 0; pass < repeats; ++pass)
            {
                const auto t{Clock::now()};
                input.fit(field);
                const auto a{Clock::now()};
                input.convert(field);
                const auto b{Clock::now()};
                op.assemble_primitives(input.means(), {});
                const auto c{Clock::now()};
                fit += elapsed(t, a);
                convert += elapsed(a, b);
                assemble += elapsed(b, c);
            }
            std::cout << sample << ',' << name(method) << ',' << mesh.cell_count() << ',' << mesh.face_count() << ','
                      << elapsed(start, ready) << ',' << fit / repeats << ',' << convert / repeats << ','
                      << assemble / repeats << ',' << input.extra_bytes() << ',' << op.workspace_bytes() << '\n';
        }
}
} // namespace

int main(int argc, char **argv)
try
{
    const std::string_view command{argc == 2 ? argv[1] : ""};
    std::cout << std::setprecision(16);
    if (command == "controls")
    {
        geometry_controls();
        controls();
    }
    else if (command == "matrix")
    {
        std::cout << "family,method,epsilon,row,column,capacity,x,dt_combined,dt_diffusive,value\n";
        for (const double epsilon : {1e-4, 5e-5})
        {
            diffusion_matrix(false, epsilon);
            diffusion_matrix(true, epsilon);
        }
    }
    else if (command == "time")
        trajectories();
    else if (command == "costs")
        costs();
    else
        throw std::invalid_argument("Select controls, matrix, time or costs.");
}
catch (const std::exception &error)
{
    std::cerr << "Primitive mean study: " << error.what() << '\n';
    return 1;
}
