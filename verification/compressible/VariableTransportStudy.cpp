#include "support/VariableTransportCases.hpp"

#include "cfd/compressible/solvers/AxisymmetricNavierStokesSolver.hpp"

#include <bit>
#include <chrono>
#include <cstdint>
#include <functional>
#include <iostream>
#include <numeric>
#include <optional>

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

enum class Replacement : std::uint8_t
{
    None,
    Interior,
    Boundary,
    Geometry
};

Rate integrals(const EulerIntegralQuantities &q)
{
    return {q.mass, q.momentum_x, q.momentum_r, q.energy};
}

struct ExactCoupling
{
    ExactCoupling(const Fixture &f, const Mode mode)
        : faces(f.mesh.face_count()), radial(f.mesh.cell_count()), viscous(radial.size()), forcing(radial.size())
    {
        std::vector<Total> discrete_integral(radial.size());
        for (Index face = 0; face < faces.size(); ++face)
        {
            const auto ids{f.mesh.faces()[face].node_ids};
            const auto p0{f.mesh.nodes()[ids[0]]}, p1{f.mesh.nodes()[ids[1]]};
            const auto n{normal(f.mesh, face)};
            faces[face] = viscous_wall_plateau::integrate<4>(0, 1, 2, [&](long double t) {
                const Point2 p{
                    static_cast<double>(std::lerp(static_cast<long double>(p0.x), static_cast<long double>(p1.x), t)),
                    static_cast<double>(std::lerp(static_cast<long double>(p0.y), static_cast<long double>(p1.y), t))};
                const auto q{field(p, f.profile)};
                const auto [u, v, T]{q.sample.value};
                const auto w{2.L * pi * p.y * f.mesh.face_lengths()[face]};
                const auto mass{q.density * (u * n.x + v * n.y)};
                const auto pressure{q.density * T};
                return Total{w * mass, w * (mass * u + pressure * n.x), w * (mass * v + pressure * n.y),
                             w * mass * (3 * T + (u * u + v * v) / 2)};
            });
            const auto a{f.mesh.face_adjacencies()[face]};
            for (Index k = 0; k < 4; ++k)
            {
                discrete_integral[a.owner][k] -= faces[face][k];
                if (!a.is_boundary())
                    discrete_integral[a.neighbor][k] += faces[face][k];
            }
        }
        for (Index cell = 0; cell < forcing.size(); ++cell)
        {
            const auto a{tensor<9>(bounds(f.mesh, cell), 2, [&](Point2 p) {
                const auto q{field(p, f.profile)};
                const auto c{components(viscous::convective_rate(q))}, v{exact_rate(q, mode)};
                const auto w{2.L * pi * p.y};
                return std::array{w * c[0], w * c[1], w * c[2],
                                  w * c[3], w * v[0], w * v[1],
                                  w * v[2], w * v[3], 2.L * pi * q.density * q.sample.value.temperature};
            })};
            radial[cell] = a[8];
            discrete_integral[cell][2] += radial[cell];
            for (Index k = 0; k < 4; ++k)
            {
                viscous[cell][k] = a[k + 4];
                require(std::abs(a[k] - discrete_integral[cell][k]) / f.geometry.cell_volumes()[cell] < 4e-12,
                        "Analytical Euler face/source identity failed.");
            }
            forcing[cell] = {checked(-a[0] - a[4]), checked(-a[1] - a[5]), checked(-a[2] - a[6]),
                             checked(-a[3] - a[7])};
        }
    }

    std::vector<Total> faces;
    std::vector<long double> radial;
    std::vector<Total> viscous;
    std::vector<EulerIntegralQuantities> forcing;
};

/// One analytically replaced Euler term, solely for attribution.
Total replace_euler_term(const Fixture &f, const ExactCoupling &exact, const Replacement choice,
                         const detail::EulerSpatialAssemblyTrace &trace, ConservativeField &rates)
{
    Total net{};
    if (choice == Replacement::Geometry)
    {
        for (Index cell = 0; cell < rates.size(); ++cell)
        {
            const auto delta{exact.radial[cell] - trace.cell_radial_sources()[cell]};
            auto r{rates.state(cell)};
            r.momentum_r = checked(r.momentum_r + delta);
            rates.set_state(cell, r);
            net[2] += delta;
        }
        return net;
    }
    for (Index face = 0; face < exact.faces.size(); ++face)
    {
        const auto a{f.mesh.face_adjacencies()[face]};
        if (a.is_boundary() != (choice == Replacement::Boundary))
            continue;
        const auto measured{integrals(trace.face_fluxes()[face])};
        auto owner{components(rates.state(a.owner))};
        Rate neighbor{};
        if (!a.is_boundary())
            neighbor = components(rates.state(a.neighbor));
        for (Index k = 0; k < 4; ++k)
        {
            const auto delta{measured[k] - exact.faces[face][k]};
            owner[k] = checked(owner[k] + delta);
            if (a.is_boundary())
                net[k] += delta;
            else
                neighbor[k] = checked(neighbor[k] - delta);
        }
        rates.set_state(a.owner, state(owner));
        if (!a.is_boundary())
            rates.set_state(a.neighbor, state(neighbor));
    }
    return net;
}

struct StageRates
{
    Total net{};
    StepLimit limit{};
};

class March
{
  public:
    March(const Fixture &f, const Transport transport, const std::span<const EulerIntegralQuantities> source = {},
          const detail::EulerSpatialMode mode = detail::EulerSpatialMode::Constant,
          const Replacement replacement = Replacement::None, const ExactCoupling *reference = nullptr)
        : fixture_(f), viscous_(f.geometry, f.walls, transport), euler_(f.mesh, f.gas, wall::convective(false), mode),
          replacement_(replacement), reference_(reference), source_(source),
          states_{f.initial_state, ConservativeField(f.initial_state.size())}, stage_(f.initial_state.size()),
          rate_(f.initial_state.size())
    {
        require(replacement_ == Replacement::None || reference_ != nullptr, "Missing analytical substitution data.");
        if (replacement_ != Replacement::None)
            trace_.emplace(f.mesh.face_count(), f.mesh.cell_count());
        if (!source_.empty())
        {
            require(source_.size() == accepted().size(), "Pilot source cardinality mismatch.");
            const auto s{detail::sum_additional_sources(source_)};
            integrated_source_ = {s.mass, s.momentum_x, s.momentum_r, s.energy};
        }
    }

    StageRates evaluate(const ConservativeField &u, const std::string_view stage)
    {
        if (trace_)
            euler_.assemble_traced(u, *trace_, source_);
        else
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
        if (trace_)
        {
            const auto correction{replace_euler_term(fixture_.get(), *reference_, replacement_, *trace_, rate_)};
            for (Index k = 0; k < b.size(); ++k)
                b[k] += correction[k];
        }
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
    Replacement replacement_;
    const ExactCoupling *reference_;
    std::optional<detail::EulerSpatialAssemblyTrace> trace_;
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
    const auto same_double = [](const double a, const double b) {
        return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
    };
    const auto same_field = [&](const ConservativeField &a, const ConservativeField &b) {
        if (a.size() != b.size())
            return false;
        for (Index cell = 0; cell < a.size(); ++cell)
            if (!std::ranges::equal(components(a.state(cell)), components(b.state(cell)), same_double))
                return false;
        return true;
    };
    const auto same_flux = [&](const ViscousNormalFlux &a, const ViscousNormalFlux &b) {
        return same_double(a.traction.x, b.traction.x) && same_double(a.traction.y, b.traction.y) &&
               same_double(a.work, b.work) && same_double(a.heat_out, b.heat_out);
    };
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
        require(same_field(original.residual(), op.residual) &&
                    std::ranges::equal(original.face_fluxes(), op.faces, same_flux) &&
                    std::ranges::equal(original.hoop_sources(), op.hoop, same_double) &&
                    same_flux(original.boundary_flux(), op.boundary),
                "The reduced constant path changed viscous arithmetic.");
    }

    AxisymmetricEulerOptions options;
    options.time_integrator = EulerTimeIntegrator::SspRk2;
    AxisymmetricNavierStokesSolver history{f.mesh,   f.initial_state,      f.gas,  wall::convective(false),
                                           constant, {f.walls, wall_rule}, options};
    const auto ref{history.evaluate_step_limit()};
    const auto same_limit = [&](const auto &a, const auto &b) {
        return same_double(a.combined, b.combined) && same_double(a.convective, b.convective) &&
               same_double(a.diffusive, b.diffusive);
    };
    require(same_limit(lim, ref) && same_limit(lim, reduced_lim) &&
                same_field(fixed.rate(), history.evaluate_integrated_rate()) &&
                same_field(fixed.rate(), reduced.rate()),
            "The reduced constant full rate or step limit differs from production.");

    double max_history{};
    constexpr double dt{1. / 65536};
    for (Index n = 1; n <= 3; ++n)
    {
        require(fixed.attempt(dt) && reduced.attempt(dt), "The constant short trajectory rejected.");
        (void)history.step(static_cast<double>(n) * dt);
        require(same_field(fixed.accepted(), reduced.accepted()) && fixed.ledger == reduced.ledger,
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

bool fixed_wall_band(const Fixture &f, const Index cell)
{
    const auto box{bounds(f.mesh, cell)};
    const double x{std::midpoint(box.lo.x, box.hi.x)}, r{std::midpoint(box.lo.y, box.hi.y)};
    return std::min({x, 1 - x, r - wall::inner_annulus, wall::outer_annulus - r}) < .125;
}

std::string_view replacement_name(const Replacement choice)
{
    constexpr std::array names{"none", "exact-internal", "exact-boundary", "exact-geometry"};
    return names.at(static_cast<std::size_t>(choice));
}

void coupled_split(const Index n)
{
    const Fixture f{n, Profile::Smooth};
    const ExactCoupling ref{f, Mode::Constant};
    detail::AxisymmetricEulerSpatialOperator e{f.mesh, f.gas, wall::convective(false)};
    detail::EulerSpatialAssemblyTrace trace(f.mesh.face_count(), f.mesh.cell_count());
    e.assemble_traced(f.initial_state, trace, ref.forcing);
    Assembly v{f.geometry, f.walls, laws(Mode::Constant)};
    v.fitted(f.initial_state, f.gas, "coupled-frozen");
    using Split = std::array<Total, 5>;
    std::vector<Split> got(f.mesh.cell_count()), exact(got.size());
    for (Index face = 0; face < f.mesh.face_count(); ++face)
    {
        const auto adj{f.mesh.face_adjacencies()[face]};
        const auto q{integrals(trace.face_fluxes()[face])};
        const auto t{adj.is_boundary() ? 1U : 0U};
        for (Index k = 0; k < 4; ++k)
        {
            got[adj.owner][t][k] -= q[k];
            exact[adj.owner][t][k] -= ref.faces[face][k];
            if (!adj.is_boundary())
            {
                got[adj.neighbor][t][k] += q[k];
                exact[adj.neighbor][t][k] += ref.faces[face][k];
            }
        }
    }
    const auto first{first_layer(f.mesh)};
    constexpr std::array terms{"interior", "boundary", "geometry", "forcing", "viscous"};
    constexpr std::array keys{"rho", "mx", "mr", "energy", "T"};
    for (Index cell = 0; cell < got.size(); ++cell)
    {
        got[cell][2][2] = trace.cell_radial_sources()[cell];
        exact[cell][2][2] = ref.radial[cell];
        const auto src{integrals(ref.forcing[cell])};
        const auto visc{components(v.residual.state(cell))};
        const auto assembled{components(e.residual().state(cell))};
        const double volume{f.geometry.cell_volumes()[cell]};
        const auto u{f.gas.evaluate(f.initial_state.state(cell))};
        const auto [rho, ux, ur, p]{u.primitive};
        const double t{u.thermodynamics.temperature};
        const auto project = [&](const Total &rate) {
            return (rate[3] - ux * rate[1] - ur * rate[2] + ((ux * ux + ur * ur) / 2 - cv * t) * rate[0]) / (rho * cv);
        };
        Total accumulated{};
        for (Index k = 0; k < 4; ++k)
        {
            got[cell][3][k] = exact[cell][3][k] = src[k];
            got[cell][4][k] = visc[k];
            exact[cell][4][k] = ref.viscous[cell][k];
            for (const auto &part : got[cell])
                accumulated[k] += part[k];
            require(std::abs(accumulated[k] - assembled[k] - visc[k]) < 3e-15,
                    "Signed coupled trace does not reproduce the assembled residual.");
        }
        const auto emit = [&](const std::string_view reg, const std::string_view term, const Index k,
                              const long double numerical, const long double reference) {
            std::cout << n << ',' << cell << ',' << reg << ',' << term << ',' << keys[k] << ',' << numerical << ','
                      << reference << ',' << volume << '\n';
        };
        const auto region = [&](const std::string_view label) {
            for (Index j = 0; j < terms.size(); ++j)
            {
                for (Index k = 0; k < 4; ++k)
                    emit(label, terms[j], k, got[cell][j][k], exact[cell][j][k]);
                emit(label, terms[j], 4, project(got[cell][j]), project(exact[cell][j]));
            }
            emit(label, "total", 4, project(accumulated), 0);
            for (Index k = 0; k < 4; ++k)
                emit(label, "total", k, accumulated[k], 0);
        };
        region(first[cell] ? "first-layer" : "core");
        if (fixed_wall_band(f, cell))
            region("fixed-band");

        const auto box{bounds(f.mesh, cell)};
        const auto mean{tensor<1>(box, 2,
                                  [&](Point2 q) {
                                      return std::array{2.L * pi * q.y * field(q, f.profile).sample.value.temperature};
                                  })[0] /
                        volume};
        const auto point{field({std::midpoint(box.lo.x, box.hi.x), std::midpoint(box.lo.y, box.hi.y)}, f.profile)
                             .sample.value.temperature};
        emit("reference", "decoded-vs-primitive-mean", 4, t * volume, mean * volume);
        emit("reference", "decoded-vs-point", 4, t * volume, point * volume);
    }
}

using Phase = detail::EulerSpatialMode;

ConservativeField coupled_trial(const Fixture &f, const Index n, const Mode mode, const Phase phase, const Index count,
                                const Replacement choice = Replacement::None)
{
    const ExactCoupling ref{f, mode};
    March m{f, laws(mode), ref.forcing, phase, choice, &ref};
    constexpr double final_time{1. / 1024};
    const auto dt{final_time / static_cast<double>(count)};
    for (Index j = 0; j < count; ++j)
        if (!m.attempt(dt))
            throw std::runtime_error("Coupled trial rejected: " + m.last_rejection);
    require(m.time == final_time, "Coupled comparisons require the common time.");
    const auto first{first_layer(f.mesh)};
    constexpr std::array columns{"rho", "mx", "mr", "energy", "T"};
    constexpr std::array regions{"all", "core", "first-layer", "fixed-band"};
    std::array<std::array<long double, 5>, 4> square{};
    std::array<std::array<double, 5>, 4> maximum{};
    std::array<long double, 4> weight{};
    Total delta{};
    double tmin{std::numeric_limits<double>::infinity()}, tmax{};
    for (Index cell = 0; cell < f.mesh.cell_count(); ++cell)
    {
        const auto u{m.accepted().state(cell)}, a{f.initial_state.state(cell)};
        const auto q{components(u)}, r{components(a)};
        const auto volume{f.geometry.cell_volumes()[cell]};
        const double t{f.gas.evaluate(u).thermodynamics.temperature};
        const double tr{f.gas.evaluate(a).thermodynamics.temperature};
        tmin = std::min(tmin, t);
        tmax = std::max(tmax, t);
        for (Index k = 0; k < 4; ++k)
            delta[k] += volume * (static_cast<long double>(q[k]) - r[k]);
        const std::array present{true, !first[cell], static_cast<bool>(first[cell]), fixed_wall_band(f, cell)};
        for (Index k = 0; k < present.size(); ++k)
            if (present[k])
            {
                weight[k] += volume;
                for (Index j = 0; j < columns.size(); ++j)
                {
                    const double diff{j == 4 ? t - tr : q[j] - r[j]};
                    square[k][j] += static_cast<long double>(volume) * diff * diff;
                    maximum[k][j] = std::max(maximum[k][j], std::abs(diff));
                }
            }
    }
    double balance{};
    for (Index k = 0; k < 4; ++k)
        balance = std::max(balance, static_cast<double>(std::abs(delta[k] - m.ledger[k])));
    require(balance < 2e-13, "Coupled trajectory manufactured balance failed.");
    for (Index k = 0; k < regions.size(); ++k)
        for (Index j = 0; j < columns.size(); ++j)
            std::cout << (f.profile == Profile::Alternate ? "alternate" : "smooth") << ',' << name(mode) << ','
                      << (phase == Phase::Constant ? "constant" : "linear") << ',' << replacement_name(choice) << ','
                      << n << ',' << count << ',' << m.time << ',' << regions[k] << ',' << columns[j] << ','
                      << std::sqrt(square[k][j] / weight[k]) << ',' << maximum[k][j] << ',' << balance << ',' << tmin
                      << ',' << tmax << ',' << m.rejections << "\n";
    return m.accepted();
}

void coupled_runs(const std::string_view command)
{
    std::cout << "case,law,convection,replacement,N,steps,time,region,quantity,L2,Linf,balance,Tmin,Tmax,rejections\n";
    if (command == "coupled-baseline")
    {
        for (const Index n : {8, 16})
        {
            const Fixture f{n, Profile::Smooth};
            (void)coupled_trial(f, n, Mode::Constant, Phase::Constant, 64);
            if (n == 16)
                for (const auto choice : {Replacement::Interior, Replacement::Boundary, Replacement::Geometry})
                    (void)coupled_trial(f, n, Mode::Constant, Phase::Constant, 64, choice);
        }
        return;
    }
    const auto m{command == "coupled-linear" ? Mode::Constant : Mode::Both};
    for (const auto profile : {Profile::Smooth, Profile::Alternate})
    {
        if (m == Mode::Constant && profile == Profile::Alternate)
            continue;
        for (const Index n : {8, 16, 32})
        {
            const Fixture f{n, profile};
            const auto nominal{coupled_trial(f, n, m, Phase::Linear, 64)};
            if (n != 16)
                continue;
            const auto refined{coupled_trial(f, n, m, Phase::Linear, 128)};
            double thermal{};
            for (Index cell = 0; cell < nominal.size(); ++cell)
                thermal = std::max(thermal, std::abs(f.gas.evaluate(nominal.state(cell)).thermodynamics.temperature -
                                                     f.gas.evaluate(refined.state(cell)).thermodynamics.temperature));
            std::cout << (profile == Profile::Alternate ? "alternate" : "smooth") << ',' << name(m)
                      << ",linear,none,16,128," << 1. / 1024 << ",all,half-dt-T,," << thermal << ",,,,\n";
        }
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
    else if (command == "coupled-split")
    {
        std::cout << "N,cell,region,term,quantity,numerical,reference,volume\n";
        coupled_split(8);
        coupled_split(16);
    }
    else if (command == "coupled-baseline" || command == "coupled-linear" || command == "coupled-variable")
        coupled_runs(command);
    else if (command == "costs")
        costs();
    else
        throw std::invalid_argument("Select controls, coarse, spatial, stability, costs or a coupled study.");
}
catch (const std::exception &error)
{
    std::cerr << "Variable transport study: " << error.what() << '\n';
    return 1;
}
