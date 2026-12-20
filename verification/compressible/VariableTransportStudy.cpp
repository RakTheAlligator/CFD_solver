#include "support/VariableTransportCases.hpp"

#include "cfd/compressible/solvers/AxisymmetricNavierStokesSolver.hpp"

#include <chrono>
#include <functional>
#include <iostream>
#include <numeric>

namespace
{
using namespace cfd;
using namespace cfd::verification;
using namespace cfd::verification::variable_transport;
using Clock = std::chrono::steady_clock;

struct Fixture
{
    Fixture(const Index n, const Profile p)
        : mesh(annulus(n)), geometry(mesh), walls(wall_conditions(p)), initial_state(initial(mesh, p)), profile(p)
    {
    }

    Mesh mesh;
    AxisymmetricGeometry geometry;
    std::array<ViscousWallPatch, 4> walls;
    CaloricallyPerfectGas gas{1.5, 1};
    ConservativeField initial_state;
    Profile profile;
};

Vector2 normal(const Mesh &mesh, const Index face)
{
    const auto a{mesh.face_area_vectors()[face]};
    const auto l{mesh.face_lengths()[face]};
    return {a.x / l, a.y / l};
}

PhysicalBoundarySample exact_sample(const Fixture &f, const Index face, const Point2 p)
{
    auto s{field(p, f.profile).sample};
    const auto adj{f.mesh.face_adjacencies()[face]};
    if (!adj.is_boundary())
        return {s, false};
    const auto &wall_data{std::get<NoSlipWall>(f.walls.at(f.mesh.face_boundary_ids()[face]))};
    if (const auto *t{std::get_if<IsothermalWall>(&wall_data.thermal)})
    {
        s.value.temperature = t->temperature;
        return {s, false};
    }
    return {s, true};
}

enum class HoopTemperature : std::uint8_t
{
    Point,
    Center,
    Frozen
};

void exact_samples(Assembly &a, const Fixture &f, const HoopTemperature choice = HoopTemperature::Point)
{
    const AxisymmetricReconstructionGeometry moments{f.geometry};
    const auto centers{moments.volume_centers()};
    a.sampled([&](const Index face, Index, const Point2 p) { return exact_sample(f, face, p); },
              [&](const Index cell, const Point2 p) {
                  auto s{field(p, f.profile).sample};
                  if (choice == HoopTemperature::Center)
                      s.value.temperature = field(centers[cell], f.profile).sample.value.temperature;
                  else if (choice == HoopTemperature::Frozen)
                      s.value.temperature = t0;
                  return s;
              },
              "frozen-reference-samples");
}

Total face_reference(const Fixture &f, const Index face, const Mode mode, const Index panels)
{
    const auto n{normal(f.mesh, face)};
    const auto ids{f.mesh.faces()[face].node_ids};
    const auto a{f.mesh.nodes()[ids[0]]}, b{f.mesh.nodes()[ids[1]]};
    return viscous_wall_plateau::integrate<4>(0, 1, panels, [&](const long double t) {
        const Point2 p{std::lerp(a.x, b.x, static_cast<double>(t)), std::lerp(a.y, b.y, static_cast<double>(t))};
        const auto q{exact_face(field(p, f.profile).sample, n, mode)};
        const auto w{2.L * pi * p.y * f.mesh.face_lengths()[face]};
        return Total{w * q.traction.x, w * q.traction.y, w * q.work, w * q.heat_out};
    });
}

std::array<long double, 5> reference_cell(const Fixture &f, const Index cell, const Mode m, const Index panels)
{
    return tensor<5>(bounds(f.mesh, cell), panels, [&](const Point2 p) {
        const auto q{field(p, f.profile)};
        const auto r{exact_rate(q, m)};
        const auto w{2.L * pi * p.y};
        return std::array{
            w * r[1], w * r[2], w * r[3],
            -2.L * pi * analytical_coefficients(m, q.sample.value.temperature).mu * strain(q.sample).hoop_normal, w};
    });
}

Total flux_values(const ViscousNormalFlux &flux)
{
    return {flux.traction.x, flux.traction.y, flux.work, flux.heat_out};
}

std::vector<bool> first_layer(const Mesh &mesh)
{
    std::vector<bool> wall_cells(mesh.cell_count());
    for (const auto adj : mesh.face_adjacencies())
        if (adj.is_boundary())
            wall_cells[adj.owner] = true;
    return wall_cells;
}

void scatter(Total &dest, const Total &q, const int sign)
{
    dest[1] += sign * q[0];
    dest[2] += sign * q[1];
    dest[3] += sign * (q[2] - q[3]);
}

void check_balance(const Fixture &f, const Assembly &a)
{
    std::vector<Total> ledger(a.hoop.size());
    for (Index cell = 0; cell < a.hoop.size(); ++cell)
        ledger[cell][2] = a.hoop[cell];
    for (Index face = 0; face < a.faces.size(); ++face)
    {
        const auto adj{f.mesh.face_adjacencies()[face]};
        const auto q{flux_values(a.faces[face])};
        scatter(ledger[adj.owner], q, 1);
        if (!adj.is_boundary())
            scatter(ledger[adj.neighbor], q, -1);
        else if (f.mesh.face_boundary_ids()[face] >= 2)
            require(q[3] == 0, "Insulated wall heat must vanish.");
    }
    Total rates{};
    for (Index cell = 0; cell < ledger.size(); ++cell)
    {
        const auto o{components(a.residual.state(cell))};
        for (Index k = 0; k < o.size(); ++k)
        {
            require(std::abs(o.at(k) - ledger[cell].at(k)) < 3e-15, "Paired fluxes disagree with the cell ledger.");
            rates.at(k) += o.at(k);
        }
    }
    Total expected{};
    scatter(expected, flux_values(a.boundary), 1);
    for (const auto source : a.hoop)
        expected[2] += source;
    for (Index k = 0; k < rates.size(); ++k)
        require(std::abs(rates.at(k) - expected.at(k)) < 3e-14, "Viscous global balance failed.");
}

void check_initial_quadrature(const Fixture &f, const Index n)
{
    long double error{};
    for (Index cell = 0; cell < f.mesh.cell_count(); ++cell)
    {
        const auto integral{tensor<4>(bounds(f.mesh, cell), 2, [&](const Point2 p) {
            const auto v{viscous::conservation(field(p, f.profile))};
            const long double w{2.L * pi * p.y};
            return Total{w * v[0], w * v[1], w * v[2], w * v[3]};
        })};
        const auto conservative{components(f.initial_state.state(cell))};
        for (Index k = 0; k < integral.size(); ++k)
            error = std::max(error, std::abs(integral[k] / f.geometry.cell_volumes()[cell] - conservative[k]));
    }
    require(error < 3e-13, "Independent tensor quadrature disagrees with the initial conservative averages.");
    std::clog << "initial-averages " << n << ' ' << static_cast<int>(f.profile) << ' ' << error << '\n';
}

struct Rows
{
    Mode mode;
    Profile profile;
    Index n;

    void print(const std::string_view input, const std::string_view location, const std::string_view region,
               const std::string_view quantity, const Index i, const long double numerical, const long double exact,
               const long double weight) const
    {
        const auto p{profile == Profile::Equilibrium ? "radial-equilibrium" : "smooth"};
        std::cout << p << ',' << name(mode) << ',' << n << ',' << input << ',' << location << ',' << region << ','
                  << quantity << ',' << i << ',' << numerical << ',' << exact << ',' << weight << '\n';
    }
};

void measure(Fixture &f, const Assembly &a, const Rows &rows, const std::string_view input)
{
    constexpr std::array face_names{"traction-x", "traction-r", "work", "heat"};
    const auto near{first_layer(f.mesh)};
    std::vector<Total> assembled(f.mesh.cell_count());
    long double face_delta{}, cell_delta{}, divergence{};
    for (Index face = 0; face < f.mesh.face_count(); ++face)
    {
        const auto adj{f.mesh.face_adjacencies()[face]};
        const auto patch{f.mesh.face_boundary_ids()[face]};
        const auto region{adj.is_boundary() ? (patch == 0   ? "inner"
                                               : patch == 1 ? "outer"
                                                            : "adiabatic")
                                            : (near[adj.owner] || near[adj.neighbor] ? "first-layer" : "core")};
        const auto exact{face_reference(f, face, rows.mode, 2)};
        const auto coarse{face_reference(f, face, rows.mode, 1)};
        const auto approximate{flux_values(a.faces[face])};
        const auto av{f.geometry.face_area_vectors()[face]};
        const auto area{std::hypot(av.x, av.y)};
        for (Index k = 0; k < face_names.size(); ++k)
        {
            face_delta = std::max(face_delta, std::abs(exact[k] - coarse[k]));
            require(std::abs(exact[k] - coarse[k]) < 3e-12, "Reference face quadrature is unconverged.");
            rows.print(input, "face", region, face_names[k], face, approximate[k], exact[k], area);
        }
        scatter(assembled[adj.owner], exact, 1);
        if (!adj.is_boundary())
            scatter(assembled[adj.neighbor], exact, -1);
    }
    constexpr std::array cell_names{"rate-x", "rate-r", "rate-energy", "hoop"};
    for (Index cell = 0; cell < f.mesh.cell_count(); ++cell)
    {
        const auto region{near[cell] ? "first-layer" : "core"};
        const auto ref{reference_cell(f, cell, rows.mode, 2)};
        const auto coarse{reference_cell(f, cell, rows.mode, 1)};
        const auto volume{f.geometry.cell_volumes()[cell]};
        const auto r{a.residual.state(cell)};
        const Total approximate{r.momentum_x, r.momentum_r, r.total_energy_density, a.hoop[cell]};
        assembled[cell][2] += ref[3];
        require(std::abs(volume - ref[4]) / volume < 2e-14, "Reference has the wrong revolution volume.");
        for (Index k = 0; k < cell_names.size(); ++k)
        {
            cell_delta = std::max(cell_delta, std::abs(ref[k] - coarse[k]) / volume);
            require(std::abs(ref[k] - coarse[k]) / volume < 3e-10, "Reference cell quadrature is unconverged.");
            if (k < 3)
            {
                divergence = std::max(divergence, std::abs(ref[k] - assembled[cell][k + 1]) / volume);
                require(divergence < 3e-10, "Analytic divergence fails the integrated face/source identity.");
            }
            rows.print(input, "cell", region, cell_names[k], cell, approximate[k], ref[k], volume);
        }
    }
    check_balance(f, a);
    std::clog << name(rows.mode) << ' ' << rows.n << ' ' << input << " quadrature " << face_delta << ' ' << cell_delta
              << " divergence " << divergence << '\n';
}

void spatial(const bool coarse_only)
{
    std::cout << "case,mode,N,input,location,region,quantity,entity,numerical,reference,weight\n";
    for (const Index n : {8, 16, 32})
    {
        if (coarse_only && n == 32)
            break;
        Fixture f(n, Profile::Smooth);
        check_initial_quadrature(f, n);
        for (const auto mode : {Mode::Constant, Mode::Heat, Mode::Stress, Mode::Both, Mode::HeatOnly, Mode::StressOnly})
        {
            Assembly a{f.geometry, f.walls, laws(mode)};
            a.fitted(f.initial_state, f.gas, "frozen");
            measure(f, a, {mode, f.profile, n}, "fitted");
            if (mode == Mode::Both)
            {
                exact_samples(a, f);
                measure(f, a, {mode, f.profile, n}, "native-exact");
                for (const auto t : {HoopTemperature::Center, HoopTemperature::Frozen})
                {
                    exact_samples(a, f, t);
                    const auto variant{t == HoopTemperature::Center ? "center-hoop" : "frozen-hoop"};
                    for (Index c = 0; c < f.mesh.cell_count(); ++c)
                        Rows{mode, f.profile, n}.print(variant, "cell", "all", "hoop", c, a.hoop[c],
                                                       reference_cell(f, c, mode, 1)[3], f.geometry.cell_volumes()[c]);
                }
            }
        }
        Fixture e(n, Profile::Equilibrium);
        check_initial_quadrature(e, n);
        Assembly a{e.geometry, e.walls, laws(Mode::HeatOnly)};
        a.fitted(e.initial_state, e.gas, "radial-equilibrium");
        measure(e, a, {Mode::HeatOnly, e.profile, n}, "fitted");
        exact_samples(a, e);
        const auto target{pi * k0 * equilibrium_slope() / 3};
        for (Index face = 0; face < e.mesh.face_count(); ++face)
        {
            if (!e.mesh.face_adjacencies()[face].is_boundary())
                continue;
            const auto patch{e.mesh.face_boundary_ids()[face]};
            if (patch < 2)
                require(std::abs(a.faces[face].heat_out - (patch == 0 ? target : -target) / static_cast<double>(n)) <
                            1e-14,
                        "Analytical heat rate does not match the logarithmic witness.");
        }
    }
}

struct StageRates
{
    Total net{};
    StepLimit limit{};
};

class March
{
  public:
    March(const Fixture &f, const Transport transport, const std::span<const EulerIntegralQuantities> source = {})
        : fixture_(f), viscous_(f.geometry, f.walls, transport), euler_(f.mesh, f.gas, wall::convective(false)),
          source_(source), states_{f.initial_state, ConservativeField(f.initial_state.size())},
          stage_(f.initial_state.size()), rate_(f.initial_state.size())
    {
        if (!source_.empty())
        {
            require(source_.size() == accepted().size(), "Pilot source cardinality mismatch.");
            const auto s{detail::sum_additional_sources(source_)};
            integrated_source_ = {s.mass, s.momentum_x, s.momentum_r, s.energy};
        }
    }

    StageRates evaluate(const ConservativeField &u, const std::string_view stage)
    {
        euler_.assemble(u, nullptr, source_);
        viscous_.fitted(u, fixture_.get().gas, stage);
        for (Index cell = 0; cell < u.size(); ++cell)
        {
            const auto a{components(euler_.residual().state(cell))};
            const auto b{components(viscous_.residual.state(cell))};
            Rate r{};
            for (Index k = 0; k < r.size(); ++k)
                r[k] = checked(static_cast<long double>(a[k]) + b[k]);
            rate_.set_state(cell, state(r));
        }
        const auto e{euler_.boundary_outflow()};
        const auto v{viscous_.boundary};
        Total b{-e.mass, -e.momentum_x + static_cast<long double>(v.traction.x),
                -e.momentum_r + static_cast<long double>(v.traction.y) + euler_.radial_source(),
                -e.energy + static_cast<long double>(v.work) - v.heat_out};
        for (const auto h : viscous_.hoop)
            b[2] += h;
        for (Index k = 0; k < b.size(); ++k)
            b[k] += integrated_source_[k];

        return {b, viscous_.step_limit(u, euler_.wave_sums(), cfl)};
    }

    bool attempt(const double dt)
    {
        const auto &current{accepted()};
        auto &trial{states_.at(1 - slot_)};
        const auto a{evaluate(current, "accepted")};
        if (dt > a.limit.combined)
            return reject("accepted step bound");
        StageRates b{};
        try
        {
            update(current, dt, stage_, nullptr);
            b = evaluate(stage_, "SSP-RK2 stage 1");
            if (dt > b.limit.combined)
                return reject("stage 1 step bound");
            update(stage_, dt, trial, &current);
            (void)evaluate(trial, "SSP-RK2 final candidate");
        }
        catch (const ViscousTemperatureError &error)
        {
            return reject(error.what());
        }
        catch (const EulerStateAdmissibilityError &error)
        {
            return reject(error.what());
        }
        slot_ = 1 - slot_;
        for (Index k = 0; k < ledger.size(); ++k)
            ledger[k] += dt * std::midpoint(a.net[k], b.net[k]);
        time += dt;
        ++steps;
        return true;
    }

    [[nodiscard]] const ConservativeField &rate() const
    {
        return rate_;
    }

    [[nodiscard]] const Assembly &viscous() const
    {
        return viscous_;
    }

    [[nodiscard]] const ConservativeField &accepted() const
    {
        return states_.at(slot_);
    }

    Total ledger{};
    double time{};
    Index steps{}, rejections{};
    std::string last_rejection;

  private:
    bool reject(const std::string_view reason)
    {
        last_rejection = reason;
        ++rejections;
        return false;
    }

    void update(const ConservativeField &base, const double dt, ConservativeField &output,
                const ConservativeField *other)
    {
        for (Index cell = 0; cell < output.size(); ++cell)
        {
            const auto u{components(base.state(cell))}, r{components(rate_.state(cell))};
            const auto scale{static_cast<long double>(dt) / fixture_.get().geometry.cell_volumes()[cell]};
            Total trial{};
            Rate result{};
            for (Index k = 0; k < trial.size(); ++k)
            {
                trial[k] = u[k] + scale * r[k];
                result[k] = checked(trial[k]);
            }
            (void)fixture_.get().gas.evaluate(state(result));
            if (other)
            {
                const auto old{components(other->state(cell))};
                for (Index k = 0; k < trial.size(); ++k)
                    result[k] = checked(std::midpoint(static_cast<long double>(old[k]), trial[k]));
                (void)fixture_.get().gas.evaluate(state(result));
            }
            output.set_state(cell, state(result));
        }
    }

    std::reference_wrapper<const Fixture> fixture_;
    Assembly viscous_;
    detail::AxisymmetricEulerSpatialOperator euler_;
    std::span<const EulerIntegralQuantities> source_;
    std::array<ConservativeField, 2> states_;
    Index slot_{};
    ConservativeField stage_, rate_;
    Rate integrated_source_{};
};

double distance(const ConservativeField &a, const ConservativeField &b)
{
    require(a.size() == b.size(), "Fields have different cardinalities.");
    double error{};
    for (Index c = 0; c < a.size(); ++c)
    {
        const auto x{components(a.state(c))}, y{components(b.state(c))};
        for (Index k = 0; k < x.size(); ++k)
            error = std::max(error, std::abs(x[k] - y[k]));
    }
    return error;
}

void constant_reduction()
{
    const Fixture f{6, Profile::Smooth};
    const ConstantMolecularTransport constant{mu0, k0};
    AxisymmetricViscousOperator original(f.geometry, constant, {f.walls, wall_rule});
    original.assemble_conservative(f.initial_state, f.gas, {});
    March fixed{f, laws(Mode::Constant)}, reduced{f, laws(Mode::Reduced)};
    const auto lim{fixed.evaluate(f.initial_state, "fixed").limit};
    const auto reduced_lim{reduced.evaluate(f.initial_state, "reduced").limit};
    for (const auto *m : {&fixed, &reduced})
    {
        const auto &op{m->viscous()};
        require(distance(original.residual(), op.residual) == 0 &&
                    std::ranges::equal(original.face_fluxes(), op.faces) &&
                    std::ranges::equal(original.hoop_sources(), op.hoop) && original.boundary_flux() == op.boundary,
                "The reduced constant path changed viscous arithmetic.");
    }

    AxisymmetricEulerOptions options;
    options.time_integrator = EulerTimeIntegrator::SspRk2;
    AxisymmetricNavierStokesSolver history{f.mesh,   f.initial_state,      f.gas,  wall::convective(false),
                                           constant, {f.walls, wall_rule}, options};
    const auto ref{history.evaluate_step_limit()};
    require(lim.combined == ref.combined && lim.convective == ref.convective && lim.diffusive == ref.diffusive &&
                lim.combined == reduced_lim.combined && lim.convective == reduced_lim.convective &&
                lim.diffusive == reduced_lim.diffusive &&
                distance(fixed.rate(), history.evaluate_integrated_rate()) == 0,
            "The reduced constant full rate or step limit differs from production.");

    double max_history{};
    constexpr double dt{1. / 65536};
    for (Index n = 1; n <= 3; ++n)
    {
        require(fixed.attempt(dt) && reduced.attempt(dt), "The constant short trajectory rejected.");
        (void)history.step(static_cast<double>(n) * dt);
        require(distance(fixed.accepted(), reduced.accepted()) == 0 && fixed.ledger == reduced.ledger,
                "Fixed and reduced-law short histories must be identical.");
        max_history = std::max(max_history, distance(history.state(), fixed.accepted()));
    }
    require(max_history < 2e-14, "The pilot constant history differs from production.");
    std::cout << "constant_reduction,bitwise-viscous-and-full-rates-face-hoop-boundary-and-limits\n"
              << "production_history_max," << max_history << "\n";
}

double bad_coefficient(double)
{
    return -1;
}

double zero_coefficient(double)
{
    return 0;
}

double infinite_coefficient(double)
{
    return std::numeric_limits<double>::infinity();
}

double invalid_coefficient(double)
{
    return std::numeric_limits<double>::quiet_NaN();
}

void guards()
{
    const auto law{laws(Mode::Both).mu};
    constexpr std::array sites{Site::Interior, Site::Isothermal, Site::Hoop};
    for (const auto site : sites)
        for (const auto t :
             {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity(), 0., -1., 1.99, 5.01})
        {
            CallStats stats;
            bool failed{};
            try
            {
                (void)law.at(t, {site, 4, 1, "guard"}, stats);
            }
            catch (const ViscousTemperatureError &e)
            {
                failed = std::string_view(e.what()).find("4, quadrature 1, stage guard, T=") != std::string_view::npos;
            }
            require(failed && stats.count == CallStats{}.count, "Invalid T entered a law or lost its evaluation site.");
        }

    for (const auto fn : {bad_coefficient, zero_coefficient, infinite_coefficient, invalid_coefficient})
    {
        const auto bad{Law::variable("k", 2, 5, fn)};
        CallStats stats;
        bool failed{};
        try
        {
            (void)bad.at(3, {Site::Isothermal, 4, 1, "guard"}, stats);
        }
        catch (const ViscousTemperatureError &)
        {
            throw;
        }
        catch (const std::invalid_argument &)
        {
            failed = true;
        }
        require(failed && stats.count[1] == 1, "Invalid coefficients must be classified as structural.");
    }

    const Fixture f{4, Profile::Smooth};
    Assembly a{f.geometry, f.walls, laws(Mode::Both)};
    a.fitted(f.initial_state, f.gas, "calls");
    const auto interior{static_cast<std::size_t>(Site::Interior)}, iso{static_cast<std::size_t>(Site::Isothermal)};
    const auto adiabatic{static_cast<std::size_t>(Site::Adiabatic)}, hoop{static_cast<std::size_t>(Site::Hoop)};
    require(a.mu_stats.count[interior] > 0 && a.mu_stats.count[iso] == 16 && a.mu_stats.count[adiabatic] == 16 &&
                a.mu_stats.count[hoop] == 16 * a.quadrature().source_points(0).size() &&
                a.k_stats.count[interior] == a.mu_stats.count[interior] && a.k_stats.count[iso] == 16 &&
                a.k_stats.count[adiabatic] == 0 && a.k_stats.count[hoop] == 0,
            "Transport call counts do not match active sites.");
    Assembly k{f.geometry, f.walls, laws(Mode::HeatOnly)}, mu{f.geometry, f.walls, laws(Mode::StressOnly)};
    k.fitted(f.initial_state, f.gas, "k-only");
    mu.fitted(f.initial_state, f.gas, "mu-only");
    require(k.mu_stats.count == CallStats{}.count && mu.k_stats.count == CallStats{}.count &&
                std::ranges::all_of(k.hoop, [](double v) { return v == 0; }),
            "Disabled laws must never be invoked.");
    for (const auto site : sites)
    {
        bool failed{};
        try
        {
            a.sampled(
                [&](const Index face, Index, Point2 p) {
                    auto s{exact_sample(f, face, p)};
                    const auto adj{f.mesh.face_adjacencies()[face]};
                    if ((!adj.is_boundary() && site == Site::Interior) ||
                        (adj.is_boundary() && !s.insulated && site == Site::Isothermal))
                        s.state.value.temperature = std::numeric_limits<double>::quiet_NaN();
                    return s;
                },
                [&](Index, Point2 p) {
                    auto s{field(p, f.profile).sample};
                    if (site == Site::Hoop)
                        s.value.temperature = std::numeric_limits<double>::quiet_NaN();
                    return s;
                },
                "injected-sample");
        }
        catch (const ViscousTemperatureError &e)
        {
            failed = std::string_view(e.what()).find("stage injected-sample") != std::string_view::npos;
        }
        require(failed && a.mu_stats.count[static_cast<std::size_t>(site)] == 0,
                "An invalid assembly sample reached its law.");
    }

    const Fixture rest{4, Profile::Rest};
    std::vector<EulerIntegralQuantities> src(rest.mesh.cell_count());
    for (Index cell = 0; cell < src.size(); ++cell)
        src[cell].energy = 2000 * rest.geometry.cell_volumes()[cell];
    const Transport restrictive{Law::variable("mu", 2, 3.04, viscosity), Law::variable("k", 2, 3.04, conductivity)};
    March attempt(rest, restrictive, src);
    constexpr double step{.00006};
    require(!attempt.attempt(step) && attempt.rejections == 1 && attempt.time == 0 && attempt.ledger == Total{} &&
                distance(attempt.accepted(), rest.initial_state) == 0 &&
                attempt.last_rejection.find("hoop cell") != std::string::npos &&
                attempt.last_rejection.find("SSP-RK2 stage 1") != std::string::npos,
            "A stage-temperature rejection changed accepted data or lost its context.");
    std::cout << "rejected_stage," << attempt.last_rejection << '\n';
    require(attempt.attempt(step / 2) && attempt.time == step / 2 && attempt.steps == 1,
            "The reduced trial should be admissible.");
    std::cout << "retry_dt," << attempt.time << "\nguards,passed\n";
}

void scalar_stability()
{
    const Fixture f{4, Profile::Equilibrium};
    const auto set{laws(Mode::HeatOnly)};
    March m{f, set};
    const auto limit{m.evaluate(f.initial_state, "scalar equilibrium").limit};
    const auto &op{m.viscous()};
    double cell_max{};
    for (Index cell = 0; cell < f.mesh.cell_count(); ++cell)
        cell_max =
            std::max(cell_max, conductivity(f.gas.evaluate(f.initial_state.state(cell)).thermodynamics.temperature));
    require(op.k_stats.maximum == conductivity(4) && op.k_stats.maximum > cell_max,
            "The hot wall must set the step scale.");
    const auto center_limit{limit.diffusive * op.k_stats.maximum / cell_max};
    std::cout << "quantity,row,column,value\n";
    std::cout << "face-k-max,0,0," << op.k_stats.maximum << "\ncenter-k-max,0,0," << cell_max << "\ndiffusive-dt,0,0,"
              << limit.diffusive << "\ncenter-dt,0,0," << center_limit << '\n';
    Assembly a{f.geometry, f.walls, set};
    ConservativeField trial{f.initial_state};
    std::vector<double> up(trial.size());
    constexpr double eps{1. / 65536};
    for (Index j = 0; j < trial.size(); ++j)
    {
        const auto initial_state{f.initial_state.state(j)};
        auto q{initial_state};
        q.total_energy_density += cv * eps;
        trial.set_state(j, q);
        a.fitted(trial, f.gas, "plus-thermal");
        for (Index i = 0; i < trial.size(); ++i)
            up[i] = a.residual.state(i).total_energy_density;
        q = initial_state;
        q.total_energy_density -= cv * eps;
        trial.set_state(j, q);
        a.fitted(trial, f.gas, "minus-thermal");
        for (Index i = 0; i < trial.size(); ++i)
            std::cout << "matrix," << i << ',' << j << ','
                      << (up[i] - a.residual.state(i).total_energy_density) /
                             (2 * eps * cv * f.geometry.cell_volumes()[i])
                      << '\n';
        trial.set_state(j, initial_state);
    }
}

void costs()
{
    const Fixture f{16, Profile::Smooth};
    Assembly constant{f.geometry, f.walls, laws(Mode::Constant)}, variable{f.geometry, f.walls, laws(Mode::Both)};
    std::cout << "batch,mode,seconds_per_assembly\n";
    for (Index batch = 0; batch < 9; ++batch)
        for (const bool first : {true, false})
        {
            const bool changing{first == (batch % 2 != 0)};
            auto &a{changing ? variable : constant};
            constexpr Index repeats{32};
            const auto start{Clock::now()};
            for (Index j = 0; j < repeats; ++j)
                a.fitted(f.initial_state, f.gas, "timed");
            std::cout << batch << ',' << (changing ? "variable" : "constant") << ','
                      << std::chrono::duration<double>(Clock::now() - start).count() / repeats << '\n';
        }
}
} // namespace

int main(const int argc, char **argv)
try
{
    std::cout << std::setprecision(16);
    const std::string_view command{argc == 2 ? argv[1] : ""};
    if (command == "controls")
    {
        guards();
        constant_reduction();
    }
    else if (command == "coarse")
        spatial(true);
    else if (command == "spatial")
        spatial(false);
    else if (command == "stability")
        scalar_stability();
    else if (command == "costs")
        costs();
    else
        throw std::invalid_argument("Select controls, coarse, spatial, stability or costs.");
}
catch (const std::exception &error)
{
    std::cerr << "Variable transport study: " << error.what() << '\n';
    return 1;
}
