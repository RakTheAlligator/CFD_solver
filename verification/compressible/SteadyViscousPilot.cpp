#include "support/VariableTransportCases.hpp"

#include "cfd/compressible/solvers/AxisymmetricNavierStokesSolver.hpp"

#include <Eigen/Core>
#include <Eigen/LU>

#include <bit>
#include <charconv>
#include <chrono>
#include <concepts>
#include <cstdint>
#include <functional>
#include <iostream>
#include <numeric>
#include <optional>
#include <string>
#include <type_traits>
#include <utility>
#include <variant>

namespace
{
using namespace cfd;
using namespace cfd::verification;
using namespace cfd::verification::variable_transport;
using Clock = std::chrono::steady_clock;
using Vec = Eigen::VectorXd;
constexpr double inner{.65}, outer{1.45}, axial_length{1.2};
constexpr double heat_wall{3.4};
constexpr double viscosity_value{.18}, conductivity_value{.35};
constexpr Index n{4};

enum class Material : std::uint8_t
{
    Historical,
    Constant,
    Reduced,
    HalfSlope,
    FullSlope
};

std::string_view name(const Material m)
{
    constexpr std::array names{"historical", "constant", "reduced", "half-slope", "full-slope"};
    return names.at(static_cast<std::size_t>(m));
}

Transport sampled_transport(const Material m)
{
    if (m == Material::Reduced)
        return laws(Mode::Reduced);
    if (m == Material::FullSlope)
        return laws(Mode::Both);
    require(m == Material::HalfSlope, "Material does not use sampled transport.");
    return {Law::variable("mu", 2, 5, [](double t) { return std::midpoint(mu0, viscosity(t)); }),
            Law::variable("k", 2, 5, [](double t) { return std::midpoint(k0, conductivity(t)); })};
}

Rate analytical_viscosity(const viscous::Field &q, const Material m)
{
    if (m == Material::Historical)
        return components(viscous::viscous_rate(q, viscosity_value, conductivity_value));
    const auto slope{m == Material::FullSlope ? 1. : (m == Material::HalfSlope ? .5 : 0.)};
    const auto mu_derivative{2 * mu0 / 3 * slope}, k_derivative{k0 / 3 * slope};
    const auto delta{q.sample.value.temperature - 3};
    return exact_rate(q, {mu0 + mu_derivative * delta, k0 + k_derivative * delta, mu_derivative, k_derivative});
}

Mesh mesh(const Index size)
{
    auto raw{make_euler_tube(size, size, EulerTubeCells::Quad)};
    for (auto &p : raw.nodes)
        p = {axial_length * p.x, inner + (outer - inner) * p.y};
    return build_mesh(std::move(raw)).mesh;
}

viscous::Field shear(const Point2 p)
{
    const auto [x, r]{p};
    constexpr double velocity{.9};
    const double f{x * (axial_length - x)}, df{axial_length - 2 * x};
    const double g{(r - inner) * (outer - r)}, dg{inner + outer - 2 * r};
    constexpr double ddf{-2}, ddg{-2};
    const double thermal{(heat_wall - 3) / std::log(outer / inner)};
    viscous::Field q{};
    q.sample = {{velocity * f * g, 0, 3 + thermal * std::log(r / inner)},
                {{velocity * df * g, velocity * f * dg}, {}, 0},
                {0, thermal / r}};
    q.axial_laplacian = velocity * (ddf * g + f * (ddg + dg / r));
    q.divergence_x = velocity * ddf * g;
    q.divergence_r = velocity * df * dg;
    return q;
}

struct Fixture
{
    explicit Fixture(const Index size = n, const Material m = Material::Historical)
        : grid(mesh(size)), geometry(grid), material(m),
          properties(m == Material::Historical ? viscosity_value : mu0,
                     m == Material::Historical ? conductivity_value : k0),
          initial_state(grid.cell_count()), sources(grid.cell_count())
    {
        for (Index cell = 0; cell < grid.cell_count(); ++cell)
        {
            const auto v{integrate_axisymmetric_cell<4>(grid, cell, [](long double x, long double r) {
                             const auto q{
                                 viscous::conservation(shear({static_cast<double>(x), static_cast<double>(r)}))};
                             return Total{q[0], q[1], q[2], q[3]};
                         }).volume_average()};
            initial_state.set_state(cell, {checked(v[0]), checked(v[1]), checked(v[2]), checked(1.02L * v[3])});
            const auto s{tensor<4>(bounds(grid, cell), 2, [m](Point2 p) {
                const auto q{shear(p)};
                const auto a{components(viscous::convective_rate(q))};
                const auto b{analytical_viscosity(q, m)};
                const auto w{-2.L * pi * p.y};
                return Total{w * (a[0] + b[0]), w * (a[1] + b[1]), w * (a[2] + b[2]), w * (a[3] + b[3])};
            })};
            sources[cell] = {checked(s[0]), checked(s[1]), checked(s[2]), checked(s[3])};
        }
        // Opposite axial columns have analytically antisymmetric mass forcing.
        // Enforce that symmetry at rounding scale without changing the model.
        for (Index j = 0; j < size; ++j)
            for (Index i = 0; i < size / 2; ++i)
            {
                auto &left{sources[j * size + i].mass};
                auto &right{sources[j * size + size - 1 - i].mass};
                require(std::abs(left + right) < 3e-15, "Mass source is not antisymmetric.");
                left = (left - right) / 2;
                right = -left;
            }
        total_source = detail::sum_additional_sources(sources);
    }

    Mesh grid;
    AxisymmetricGeometry geometry;
    CaloricallyPerfectGas gas{1.5, 1};
    EulerBoundaryConditions boundary{wall::convective(false)};
    std::array<ViscousWallPatch, 4> walls{wall::patches(wall::Profile::LogHeat, false)};
    Material material;
    ConstantMolecularTransport properties;
    ConservativeField initial_state;
    std::vector<EulerIntegralQuantities> sources;
    EulerIntegralQuantities total_source;
};

Eigen::Index index(const Index cell, const Index part)
{
    return static_cast<Eigen::Index>(4 * cell + part);
}

double seconds(const Clock::time_point start)
{
    return std::chrono::duration<double>(Clock::now() - start).count();
}

enum class RateUse : std::uint8_t
{
    Initial,
    Candidate,
    Difference,
    CoefficientBase,
    Count
};

struct RateWork
{
    Index calls{};
    double elapsed{};
};

class MeasureRate
{
  public:
    explicit MeasureRate(RateWork &work) : work_(work)
    {
    }

    MeasureRate(const MeasureRate &) = delete;
    MeasureRate &operator=(const MeasureRate &) = delete;
    MeasureRate(MeasureRate &&) = delete;
    MeasureRate &operator=(MeasureRate &&) = delete;

    ~MeasureRate()
    {
        ++work_.get().calls;
        work_.get().elapsed += seconds(start_);
    }

  private:
    std::reference_wrapper<RateWork> work_;
    Clock::time_point start_{Clock::now()};
};

struct Evaluation
{
    explicit Evaluation(Index cells) : rate(index(cells, 0))
    {
    }

    Vec rate;
    Total integrated_rate{}, boundary_and_source_rate{};
    double closure{}, linf{}, viscous_linf{}, wall_heat{}, wall_traction{};
};

class Residual
{
    using ViscousModel = std::variant<AxisymmetricViscousOperator, Assembly>;

    struct ViscousEvaluation
    {
        std::reference_wrapper<const ConservativeField> rate;
        std::span<const double> hoop;
        ViscousNormalFlux boundary;
    };

    static ViscousModel prepare_viscosity(const Fixture &f)
    {
        if (f.material == Material::Historical || f.material == Material::Constant)
            return ViscousModel{std::in_place_type<AxisymmetricViscousOperator>, f.geometry, f.properties,
                                ViscousWallConfiguration{f.walls, wall_rule}};
        return ViscousModel{std::in_place_type<Assembly>, f.geometry, f.walls, sampled_transport(f.material)};
    }

  public:
    explicit Residual(const Fixture &f) : fixture_(f), euler_(f.grid, f.gas, f.boundary), viscous_(prepare_viscosity(f))
    {
        if (const auto *op{std::get_if<AxisymmetricViscousOperator>(&viscous_)})
            op->require_compatible_walls(f.boundary);
    }

    [[nodiscard]] const Assembly &sampled_viscosity() const
    {
        return std::get<Assembly>(viscous_);
    }

    [[nodiscard]] double sampled_step() const
    {
        return .8 * sampled_viscosity().step_limit(fixture_.get().initial_state, euler_.wave_sums(), .3).combined;
    }

    void evaluate(const ConservativeField &u, Evaluation &result, const RateUse use,
                  const CoefficientSampling sampling = {})
    {
        const MeasureRate timer{work.at(static_cast<std::size_t>(use))};
        ++assemblies;
        const auto &f{fixture_.get()};
        euler_.assemble(u, nullptr, f.sources);
        const auto v{std::visit(
            [&](auto &op) -> ViscousEvaluation {
                if constexpr (std::same_as<std::remove_cvref_t<decltype(op)>, Assembly>)
                {
                    op.fitted(u, f.gas, use == RateUse::Candidate ? "stationary candidate" : "stationary linearization",
                              sampling);
                    return {std::cref(op.residual), op.hoop, op.boundary};
                }
                else
                {
                    require(!sampling.capture && !sampling.frozen, "Constant viscosity has no coefficient samples.");
                    op.assemble_conservative(u, f.gas, {});
                    return {std::cref(op.residual()), op.hoop_sources(), op.boundary_flux()};
                }
            },
            viscous_)};
        result.viscous_linf = 0;
        Total rates{};
        for (Index cell = 0; cell < u.size(); ++cell)
        {
            const auto c{components(euler_.residual().state(cell))};
            const auto d{components(v.rate.get().state(cell))};
            const auto volume{f.geometry.cell_volumes()[cell]};
            for (Index k = 0; k < 4; ++k)
            {
                const auto s{static_cast<long double>(c[k]) + d[k]};
                rates[k] += s;
                result.rate(index(cell, k)) = checked(s / volume);
                result.viscous_linf = std::max(result.viscous_linf, std::abs(d[k] / volume));
            }
        }
        const auto e{euler_.boundary_outflow()};
        const auto p{f.total_source};
        const auto hoop{std::accumulate(v.hoop.begin(), v.hoop.end(), 0.L)};
        const auto b{v.boundary};
        const Total expected{p.mass - e.mass, p.momentum_x - e.momentum_x + static_cast<long double>(b.traction.x),
                             p.momentum_r - e.momentum_r + static_cast<long double>(b.traction.y) +
                                 euler_.radial_source() + hoop,
                             p.energy - e.energy + static_cast<long double>(b.work) - b.heat_out};
        result.integrated_rate = rates;
        result.boundary_and_source_rate = expected;
        result.closure = 0;
        for (Index k = 0; k < 4; ++k)
            result.closure = std::max(result.closure, static_cast<double>(std::abs(rates[k] - expected[k])));
        require(result.closure < 2e-13, "The complete steady residual violates its boundary/source balance.");
        result.linf = result.rate.cwiseAbs().maxCoeff();
        result.wall_heat = b.heat_out;
        result.wall_traction = b.traction.x;
    }

    Index assemblies{};
    std::array<RateWork, static_cast<std::size_t>(RateUse::Count)> work{};

  private:
    std::reference_wrapper<const Fixture> fixture_;
    detail::AxisymmetricEulerSpatialOperator euler_;
    ViscousModel viscous_;
};

long double mass(const Fixture &f, const ConservativeField &u)
{
    long double m{};
    for (Index cell = 0; cell < u.size(); ++cell)
        m += static_cast<long double>(f.geometry.cell_volumes()[cell]) * u.density()[cell];
    return m;
}

class Iterates
{
  public:
    explicit Iterates(const Fixture &f)
        : fixture_(f), fields_{f.initial_state, ConservativeField(f.initial_state.size())},
          records_{Evaluation(f.initial_state.size()), Evaluation(f.initial_state.size())}
    {
    }

    [[nodiscard]] const ConservativeField &state_now() const
    {
        return fields_.at(slot_);
    }

    [[nodiscard]] const Evaluation &evaluation() const
    {
        return records_.at(slot_);
    }

    void initial(Residual &r)
    {
        r.evaluate(state_now(), records_.at(slot_), RateUse::Initial);
    }

    bool attempt(Residual &r, const Vec &increment, const double scale, const bool check_decrease)
    {
        const auto start{Clock::now()};
        const auto &work{r.work.at(static_cast<std::size_t>(RateUse::Candidate))};
        const auto prior{work.elapsed};
        const bool ok{attempt_candidate(r, increment, scale, check_decrease)};
        const auto elapsed{seconds(start)};
        update_seconds += elapsed - (work.elapsed - prior);
        if (!ok)
            rejected_seconds += elapsed;
        return ok;
    }

    Index accepted{}, rejections{};
    double update_seconds{}, rejected_seconds{};
    std::string last_rejection;

  private:
    bool attempt_candidate(Residual &r, const Vec &increment, const double scale, const bool check_decrease)
    {
        const auto &f{fixture_.get()};
        const auto other{1 - slot_};
        auto &trial{fields_.at(other)};
        try
        {
            for (Index cell = 0; cell < trial.size(); ++cell)
            {
                auto values{components(state_now().state(cell))};
                for (Index k = 0; k < 4; ++k)
                    values[k] += scale * increment(index(cell, k));
                const auto u{state(values)};
                (void)f.gas.evaluate(u);
                trial.set_state(cell, u);
            }
            r.evaluate(trial, records_.at(other), RateUse::Candidate);
        }
        catch (const EulerStateAdmissibilityError &)
        {
            ++rejections;
            return false;
        }
        catch (const ViscousTemperatureError &error)
        {
            last_rejection = error.what();
            ++rejections;
            return false;
        }
        if (check_decrease && records_.at(other).linf >= evaluation().linf)
        {
            ++rejections;
            return false;
        }
        slot_ = other;
        ++accepted;
        return true;
    }

    std::reference_wrapper<const Fixture> fixture_;
    std::array<ConservativeField, 2> fields_;
    std::array<Evaluation, 2> records_;
    Index slot_{};
};

double distance(const ConservativeField &a, const ConservativeField &b)
{
    double d{};
    for (Index c = 0; c < a.size(); ++c)
    {
        const auto x{components(a.state(c))}, y{components(b.state(c))};
        for (Index k = 0; k < x.size(); ++k)
            d = std::max(d, std::abs(x[k] - y[k]));
    }
    return d;
}

double explicit_step(const Fixture &f)
{
    if (f.material != Material::Historical && f.material != Material::Constant)
    {
        Residual sampled{f};
        Evaluation initial(f.grid.cell_count());
        sampled.evaluate(f.initial_state, initial, RateUse::Initial);
        return sampled.sampled_step();
    }
    AxisymmetricEulerOptions options;
    options.cfl = .3;
    AxisymmetricNavierStokesSolver solver{f.grid,       f.initial_state,      f.gas,  wall::convective(false),
                                          f.properties, {f.walls, wall_rule}, options};
    return .8 * solver.evaluate_step_limit().combined;
}

void explicit_until(Residual &r, Iterates &u, double &dt, const double tolerance,
                    const Clock::time_point deadline = Clock::time_point::max())
{
    while (u.evaluation().linf > tolerance)
    {
        if (deadline != Clock::time_point::max() &&
            (Clock::now() >= deadline || u.accepted >= 50000 || u.rejections >= 12))
            return;
        require(u.accepted < 50000 && u.rejections < 12,
                "Explicit steady reference did not converge within its guard.");
        if (!u.attempt(r, u.evaluation().rate, dt, false))
            dt /= 2;
    }
}

void print(const Fixture &f, const Iterates &u, const Residual &r, const std::string_view method,
           const double tolerance, const double elapsed, const double build = 0, const double solve = 0)
{
    const auto &q{u.evaluation()};
    const auto m0{mass(f, f.initial_state)};
    const auto drift{std::abs(mass(f, u.state_now()) - m0) / m0};
    require(drift < 2e-13, "The steady pilot changed total mass.");
    std::cout << method << ',' << tolerance << ',' << u.accepted << ',' << r.assemblies << ',' << u.rejections << ','
              << q.linf << ',' << q.closure << ',' << drift << ',' << q.viscous_linf << ',' << q.wall_heat << ','
              << q.wall_traction << ',' << build << ',' << solve << ',' << elapsed << '\n';
}

struct LinearWork
{
    double jacobian{}, solve{};
    double min_rcond{1}, maximum_linear_defect{};
    Index matrices{}, solves{}, lagged_updates{}, stale_refreshes{};
};

enum class Linearization : std::uint8_t
{
    Complete,
    FrozenTransport
};

class ImplicitDirection
{
  public:
    explicit ImplicitDirection(const Fixture &f, const Index maximum_uses = 1,
                               const Linearization mode = Linearization::Complete)
        : fixture_(f), perturbed_(f.grid.cell_count()), plus_(perturbed_.size()), minus_(perturbed_.size()),
          jacobian_(index(perturbed_.size(), 0), index(perturbed_.size(), 0)),
          system_(jacobian_.rows(), jacobian_.cols()), maximum_uses_(maximum_uses), uses_(maximum_uses), mode_(mode)
    {
        if (mode_ == Linearization::FrozenTransport)
            samples_.reserve(f.grid.cell_count() * 16 + f.grid.face_count() * 2);
    }

    void linearize(Residual &r, const ConservativeField &u)
    {
        const auto start{Clock::now()};
        const bool freeze{mode_ == Linearization::FrozenTransport};
        if (freeze)
            r.evaluate(u, plus_, RateUse::CoefficientBase, {&samples_, nullptr});
        const FrozenCoefficients frozen{std::cref(samples_)};
        const CoefficientSampling sampling{nullptr, freeze ? &frozen : nullptr};
        for (Index cell = 0; cell < u.size(); ++cell)
            perturbed_.set_state(cell, u.state(cell));
        for (Index cell = 0; cell < u.size(); ++cell)
        {
            const auto base{components(u.state(cell))};
            for (Index k = 0; k < 4; ++k)
            {
                auto p{base}, m{base};
                const auto eps{1e-5 * std::max(1., std::abs(base[k]))};
                p[k] += eps;
                m[k] -= eps;
                perturbed_.set_state(cell, state(p));
                r.evaluate(perturbed_, plus_, RateUse::Difference, sampling);
                perturbed_.set_state(cell, state(m));
                r.evaluate(perturbed_, minus_, RateUse::Difference, sampling);
                jacobian_.col(index(cell, k)) = (plus_.rate - minus_.rate) / (p[k] - m[k]);
            }
            perturbed_.set_state(cell, u.state(cell));
        }
        work.jacobian += seconds(start);
        ++work.matrices;
        uses_ = 0;
    }

    void prepare(Residual &r, const ConservativeField &u)
    {
        if (uses_ == maximum_uses_)
            linearize(r, u);
    }

    bool refresh_stale_direction(Residual &r, const ConservativeField &u)
    {
        if (uses_ == 0)
            return false;
        linearize(r, u);
        ++work.stale_refreshes;
        return true;
    }

    void accepted()
    {
        if (uses_ > 0)
            ++work.lagged_updates;
        ++uses_;
    }

    [[nodiscard]] Vec apply(const Vec &direction) const
    {
        return jacobian_ * direction;
    }

    Vec solve(const Evaluation &e, const double dt)
    {
        const auto start{Clock::now()};
        const auto volumes{fixture_.get().geometry.cell_volumes()};
        const auto total{std::accumulate(volumes.begin(), volumes.end(), 0.)};
        system_ = -jacobian_;
        system_.diagonal().array() += 1. / dt;
        system_.row(0).setZero();
        for (Index cell = 0; cell < volumes.size(); ++cell)
            system_(0, index(cell, 0)) = volumes[cell] / total;
        Vec rhs{e.rate};
        rhs[0] = 0;
        const Eigen::PartialPivLU<Eigen::MatrixXd> lu{system_};
        const auto rcond{lu.rcond()};
        require(rcond > 1e-12 && std::isfinite(rcond), "Singular pseudo-time mass-constrained matrix.");
        const Vec p{lu.solve(rhs)};
        const auto defect{(system_ * p - rhs).cwiseAbs().maxCoeff() / std::max(1., rhs.cwiseAbs().maxCoeff())};
        require(p.allFinite() && defect < 2e-12, "Dense pseudo-time solve failed its residual check.");
        work.min_rcond = std::min(work.min_rcond, rcond);
        work.maximum_linear_defect = std::max(work.maximum_linear_defect, defect);
        work.solve += seconds(start);
        ++work.solves;
        return p;
    }

    LinearWork work;

  private:
    std::reference_wrapper<const Fixture> fixture_;
    ConservativeField perturbed_;
    Evaluation plus_, minus_;
    Eigen::MatrixXd jacobian_, system_;
    Index maximum_uses_, uses_;
    Linearization mode_;
    CoefficientSamples samples_;
};

void implicit_until(Residual &r, Iterates &u, ImplicitDirection &direction, double &dt, const double tolerance,
                    const Clock::time_point deadline = Clock::time_point::max())
{
    while (u.evaluation().linf > tolerance)
    {
        if (deadline != Clock::time_point::max() &&
            (Clock::now() >= deadline || u.accepted >= 80 || u.rejections >= 40))
            return;
        require(u.accepted < 80 && u.rejections < 40, "Implicit steady prototype did not converge within its guard.");
        direction.prepare(r, u.state_now());
        bool advanced{};
        for (Index trial = 0; trial < 10; ++trial)
        {
            if (Clock::now() >= deadline)
                return;
            const auto p{direction.solve(u.evaluation(), dt)};
            if (u.attempt(r, p, 1, true))
            {
                direction.accepted();
                dt = std::min(5., dt * 4);
                advanced = true;
                break;
            }
            if (!direction.refresh_stale_direction(r, u.state_now()))
                dt /= 4;
        }
        require(advanced, "No admissible and decreasing implicit candidate.");
    }
}

void rejection_control(const Fixture &f)
{
    Residual r{f};
    Iterates u{f};
    u.initial(r);
    const auto accepted{u.state_now()};
    const auto recorded{u.evaluation()};
    Vec impossible{Vec::Zero(index(accepted.size(), 0))};
    impossible[0] = -2 * accepted.density()[0];
    require(!u.attempt(r, impossible, 1, true) && u.accepted == 0 && u.rejections == 1 &&
                distance(u.state_now(), accepted) == 0 && (u.evaluation().rate - recorded.rate).norm() == 0 &&
                u.evaluation().integrated_rate == recorded.integrated_rate &&
                u.evaluation().boundary_and_source_rate == recorded.boundary_and_source_rate,
            "An inadmissible implicit candidate modified the accepted field or residual.");
    require(u.attempt(r, recorded.rate, explicit_step(f), true), "A safe subsequent update must remain available.");
}

void compare(const Index repeats)
{
    const Fixture f;
    const auto base_dt{explicit_step(f)};
    rejection_control(f);
    for (Index sample = 0; sample < repeats; ++sample)
    {
        Residual explicit_residual{f}, implicit_residual{f};
        Iterates explicit_state{f}, implicit_state{f};
        ImplicitDirection direction{f};
        const auto run_explicit = [&] {
            const auto begin{Clock::now()};
            explicit_state.initial(explicit_residual);
            auto dt{base_dt};
            explicit_until(explicit_residual, explicit_state, dt, 1e-9);
            const auto loose_time{seconds(begin)};
            const auto loose{explicit_state.state_now()};
            print(f, explicit_state, explicit_residual, "explicit", 1e-9, loose_time);
            const auto tight_start{Clock::now()};
            explicit_until(explicit_residual, explicit_state, dt, 1e-10);
            print(f, explicit_state, explicit_residual, "explicit", 1e-10, loose_time + seconds(tight_start));
            return loose;
        };
        const auto run_implicit = [&] {
            const auto begin{Clock::now()};
            implicit_state.initial(implicit_residual);
            double dt{20 * base_dt};
            implicit_until(implicit_residual, implicit_state, direction, dt, 1e-9);
            const auto loose_time{seconds(begin)};
            const auto loose{implicit_state.state_now()};
            print(f, implicit_state, implicit_residual, "implicit", 1e-9, loose_time, direction.work.jacobian,
                  direction.work.solve);
            const auto tight_start{Clock::now()};
            implicit_until(implicit_residual, implicit_state, direction, dt, 1e-10);
            print(f, implicit_state, implicit_residual, "implicit", 1e-10, loose_time + seconds(tight_start),
                  direction.work.jacobian, direction.work.solve);
            return loose;
        };
        const auto [e_loose, i_loose] = [&] {
            if (sample % 2 == 0)
                return std::pair{run_explicit(), run_implicit()};
            auto implicit_end{run_implicit()};
            return std::pair{run_explicit(), std::move(implicit_end)};
        }();

        const auto loose{distance(e_loose, i_loose)};
        const auto tight{distance(explicit_state.state_now(), implicit_state.state_now())};
        require(loose < 2e-7 && tight < 2e-7, "Explicit and implicit methods reached distinct discrete states.");
        std::clog << "pair " << sample << " loose " << loose << " tight " << tight << " matrices "
                  << direction.work.matrices << " min-rcond " << direction.work.min_rcond << " linear-defect "
                  << direction.work.maximum_linear_defect << '\n';
    }
}

void reference()
{
    const Fixture f;
    Residual r{f};
    Iterates u{f};
    u.initial(r);
    auto dt{explicit_step(f)};
    std::clog << "initial-full " << u.evaluation().linf << " initial-viscous " << u.evaluation().viscous_linf
              << " initial-balance " << u.evaluation().closure << " explicit-dt " << dt << '\n';
    std::clog << std::setprecision(16);
    constexpr std::array names{"mass", "axial-momentum", "radial-momentum", "energy"};
    for (Index k = 0; k < names.size(); ++k)
        std::clog << "initial " << names[k] << " integrated " << u.evaluation().integrated_rate[k]
                  << " boundary-and-source " << u.evaluation().boundary_and_source_rate[k] << '\n';
    const auto begin{Clock::now()};
    explicit_until(r, u, dt, 1e-9);
    print(f, u, r, "explicit", 1e-9, seconds(begin));
    const ConservativeField loose{u.state_now()};
    explicit_until(r, u, dt, 1e-10);
    print(f, u, r, "explicit", 1e-10, seconds(begin));
    std::clog << "explicit tightening max-state difference " << distance(loose, u.state_now()) << '\n';
}

enum class Method : std::uint8_t
{
    Explicit,
    Fresh,
    Lagged,
    Complete,
    Frozen
};

std::string_view name(const Method method)
{
    constexpr std::array methods{"explicit", "fresh", "lagged", "complete", "frozen"};
    return methods.at(static_cast<std::size_t>(method));
}

struct EndPoint
{
    ConservativeField field;
    bool converged{};
};

using EndPoints = std::array<EndPoint, 2>;
constexpr std::array targets{1e-9, 1e-10};

void benchmark_header()
{
    std::cout << "size,repeat,method,tolerance,status,accepted,rejected,initial_evals,candidate_evals,fd_evals,"
                 "jacobians,linear_solves,complete_rate,balance,mass_drift,initial_seconds,candidate_seconds,"
                 "fd_seconds,jacobian_seconds,solve_seconds,update_seconds,rejected_seconds,prepared_seconds,"
                 "iterate_seconds,total_seconds,dense_matrix_bytes,min_rcond,linear_defect,lagged_updates,"
                 "stale_refreshes,material,coefficient_base_evals,coefficient_base_seconds\n";
}

EndPoints benchmark_run(const Fixture &f, const Index size, const Index sample, const Method method,
                        const double dt_explicit, const double shared_preparation)
{
    const auto setup{Clock::now()};
    Iterates iterates{f};
    Residual residual{f};
    std::optional<ImplicitDirection> direction;
    if (method != Method::Explicit)
        direction.emplace(f, method == Method::Fresh ? 1 : 3,
                          method == Method::Frozen ? Linearization::FrozenTransport : Linearization::Complete);
    const auto prepared{shared_preparation + seconds(setup)};
    const auto start{Clock::now()};
    const auto deadline{start + std::chrono::seconds(method == Method::Explicit ? 8 : 12)};
    iterates.initial(residual);
    auto dt{direction ? 20 * dt_explicit : dt_explicit};

    const auto advance = [&](const double tolerance) {
        const auto tick{Clock::now()};
        if (direction)
            implicit_until(residual, iterates, *direction, dt, tolerance, deadline);
        else
            explicit_until(residual, iterates, dt, tolerance, deadline);
        return seconds(tick);
    };
    auto elapsed{seconds(start)};
    const auto capture = [&](const double tolerance) -> EndPoint {
        elapsed += advance(tolerance);
        const auto &q{iterates.evaluation()};
        const auto &state{iterates.state_now()};
        const auto initial_mass{mass(f, f.initial_state)};
        const auto drift{std::abs(mass(f, state) - initial_mass) / initial_mass};
        const auto work{direction ? direction->work : LinearWork{}};
        const auto &initial{residual.work.at(static_cast<std::size_t>(RateUse::Initial))};
        const auto &candidate{residual.work.at(static_cast<std::size_t>(RateUse::Candidate))};
        const auto &fd{residual.work.at(static_cast<std::size_t>(RateUse::Difference))};
        const auto &samples{residual.work.at(static_cast<std::size_t>(RateUse::CoefficientBase))};
        const auto unknowns{4 * f.grid.cell_count()};
        const auto matrix_bytes{direction ? 3 * unknowns * unknowns * sizeof(double) : 0U};
        const bool converged{q.linf <= tolerance};
        require(drift < 2e-13 && initial.calls == 1 && candidate.calls >= iterates.accepted &&
                    residual.assemblies == initial.calls + candidate.calls + fd.calls + samples.calls,
                "The benchmark changed total mass or lost residual accounting.");
        std::cout << size << ',' << sample << ',' << name(method) << ',' << tolerance << ','
                  << (converged ? "converged" : "guard") << ',' << iterates.accepted << ',' << iterates.rejections
                  << ',' << initial.calls << ',' << candidate.calls << ',' << fd.calls << ',' << work.matrices << ','
                  << work.solves << ',' << q.linf << ',' << q.closure << ',' << drift << ',' << initial.elapsed << ','
                  << candidate.elapsed << ',' << fd.elapsed << ',' << work.jacobian << ',' << work.solve << ','
                  << iterates.update_seconds << ',' << iterates.rejected_seconds << ',' << prepared << ',' << elapsed
                  << ',' << prepared + elapsed << ',' << matrix_bytes << ',' << work.min_rcond << ','
                  << work.maximum_linear_defect << ',' << work.lagged_updates << ',' << work.stale_refreshes << ','
                  << name(f.material) << ',' << samples.calls << ',' << samples.elapsed << '\n';
        return {state, converged};
    };
    return {capture(targets.front()), capture(targets.back())};
}

void compare_endpoints(const Index size, const Index sample, const Method reference, const EndPoints &a,
                       const Method candidate, const EndPoints &b)
{
    for (Index i = 0; i < targets.size(); ++i)
        if (a.at(i).converged && b.at(i).converged)
        {
            const auto delta{distance(a.at(i).field, b.at(i).field)};
            require(delta < 2e-7, "Converged benchmark endpoints disagree.");
            std::clog << size << ',' << sample << ',' << name(reference) << ',' << name(candidate) << ','
                      << targets.at(i) << ',' << delta << '\n';
        }
}

ConservativeField diagnostic_state(const Fixture &f)
{
    ConservativeField result(f.initial_state.size());
    for (Index cell = 0; cell < result.size(); ++cell)
    {
        const auto [rho, ux, ur, p]{f.gas.evaluate(f.initial_state.state(cell)).primitive};
        const auto drift{.01 * static_cast<double>(cell) / static_cast<double>(result.size())};
        // Keep the samples away from zero normal velocity and equal Rusanov wave speeds.
        result.set_state(cell, f.gas.to_conservative({rho, ux + .03 + drift, ur + .03 + drift, p + rho * drift}));
    }
    return result;
}

void offset(const ConservativeField &base, const Vec &direction, const double amplitude, ConservativeField &trial)
{
    for (Index cell = 0; cell < base.size(); ++cell)
    {
        auto u{components(base.state(cell))};
        for (Index k = 0; k < u.size(); ++k)
            u.at(k) += amplitude * direction(index(cell, k));
        trial.set_state(cell, state(u));
    }
}

std::vector<int> convective_branches(const Fixture &f, const ConservativeField &u)
{
    std::vector<int> branches;
    for (Index face = 0; face < f.grid.face_count(); ++face)
    {
        const auto a{f.grid.face_adjacencies()[face]};
        const auto av{f.grid.face_area_vectors()[face]};
        const auto length{f.grid.face_lengths()[face]};
        const auto wave = [&](const Index cell) {
            const auto v{f.gas.evaluate(u.state(cell))};
            const auto norm{(av.x * v.primitive.velocity_x + av.y * v.primitive.velocity_r) / length};
            return std::pair{norm, std::abs(norm) + v.thermodynamics.sound_speed};
        };
        const auto [normal, speed]{wave(a.owner)};
        branches.push_back((normal > 0) - (normal < 0));
        if (!a.is_boundary())
        {
            const auto [other, other_speed]{wave(a.neighbor)};
            branches.push_back((other > 0) - (other < 0));
            branches.push_back((speed > other_speed) - (speed < other_speed));
        }
    }
    return branches;
}

Vec diagnostic_direction(const ConservativeField &base, const Index sample)
{
    Vec v(index(base.size(), 0));
    for (Index cell = 0; cell < base.size(); ++cell)
    {
        const auto a{components(base.state(cell))};
        for (Index k = 0; k < a.size(); ++k)
            v(index(cell, k)) = std::max(1., std::abs(a.at(k))) *
                                std::sin(.37 * static_cast<double>((sample + 1) * (4 * cell + k + 1)));
    }
    return v;
}

double relative_difference(const Vec &a, const Vec &b)
{
    return (a - b).cwiseAbs().maxCoeff() / std::max(1., b.cwiseAbs().maxCoeff());
}

void direction_control()
{
    const Fixture f;
    const auto base{diagnostic_state(f)};
    const auto branch{convective_branches(f, base)};
    require(std::ranges::count(branch, 0) == 0, "Degenerate convective branch in the directional control.");
    Residual residual{f};
    ImplicitDirection jacobian{f, 3};
    jacobian.prepare(residual, base);
    auto field{base};
    Evaluation plus(base.size()), minus(base.size());
    std::cout << "direction,amplitude,relative_error,branch_changes,stale_relative_error,stale_assemblies\n";
    for (Index sample = 0; sample < 3; ++sample)
    {
        const auto v{diagnostic_direction(base, sample)};
        const auto product{jacobian.apply(v)};
        for (const auto h : {2e-4, 5e-5, 1.25e-5})
        {
            offset(base, v, h, field);
            require(convective_branches(f, field) == branch, "Positive directional sample changed flux branch.");
            residual.evaluate(field, plus, RateUse::Difference);
            offset(base, v, -h, field);
            require(convective_branches(f, field) == branch, "Negative directional sample changed flux branch.");
            residual.evaluate(field, minus, RateUse::Difference);
            const Vec reference{(plus.rate - minus.rate) / (2 * h)};
            const auto error{relative_difference(product, reference)};
            require(error < 2e-5, "Jacobian product disagrees with an independent directional difference.");
            std::cout << sample << ',' << h << ',' << error << ",0,,\n";
        }
    }
    // Measure the effect of lagging an actual matrix at a nearby admissible state.
    const auto v{diagnostic_direction(base, 0)};
    auto moved{base};
    offset(base, v, 1e-4, moved);
    require(convective_branches(f, moved) == branch, "The lagged-direction witness changed flux branch.");
    jacobian.accepted();
    const auto before{residual.assemblies};
    jacobian.prepare(residual, moved);
    const auto uses{residual.assemblies - before};
    constexpr double h{2.5e-5};
    offset(moved, v, h, field);
    require(convective_branches(f, field) == branch, "Positive lagged sample changed flux branch.");
    residual.evaluate(field, plus, RateUse::Difference);
    offset(moved, v, -h, field);
    require(convective_branches(f, field) == branch, "Negative lagged sample changed flux branch.");
    residual.evaluate(field, minus, RateUse::Difference);
    const Vec reference{(plus.rate - minus.rate) / (2 * h)};
    const auto stale_error{relative_difference(jacobian.apply(v), reference)};
    require(uses == 0 && jacobian.refresh_stale_direction(residual, moved), "Lagging or refreshing did not occur.");
    const auto fresh_error{relative_difference(jacobian.apply(v), reference)};
    require(fresh_error < 2e-5 && stale_error > fresh_error, "The refreshed product did not recover its accuracy.");
    std::cout << "lag," << h << ',' << fresh_error << ",0," << stale_error << ',' << uses << '\n';
}

void benchmark(const Index size, const Index repeats, const Material material, const std::array<Method, 3> methods)
{
    const auto setup{Clock::now()};
    const Fixture f{size, material};
    const auto dt{explicit_step(f)};
    const auto shared_preparation{seconds(setup)};
    benchmark_header();
    std::clog << std::setprecision(16) << "size,repeat,reference,candidate,tolerance,max_state_difference\n";
    for (Index sample = 0; sample < repeats; ++sample)
    {
        const auto run = [&](Method method) { return benchmark_run(f, size, sample, method, dt, shared_preparation); };
        std::vector<EndPoints> completed;
        completed.reserve(methods.size());
        for (Index i = 0; i < methods.size(); ++i)
            completed.push_back(run(methods.at((sample + i) % methods.size())));
        const auto outcome = [&](const Index i) -> const EndPoints & {
            return completed.at((i + methods.size() - sample % methods.size()) % methods.size());
        };
        const auto &e{outcome(0)}, &d{outcome(1)}, &l{outcome(2)};
        require(d.back().converged && l.back().converged && (size == 12 || e.back().converged),
                "A benchmark prerequisite did not converge within its guard.");
        compare_endpoints(size, sample, methods.at(0), e, methods.at(1), d);
        compare_endpoints(size, sample, methods.at(0), e, methods.at(2), l);
        compare_endpoints(size, sample, methods.at(1), d, methods.at(2), l);
    }
}

void scaling(const Index size, const Index repeats)
{
    benchmark(size, repeats, Material::Historical, {Method::Explicit, Method::Fresh, Method::Lagged});
}

void variable_benchmark(const Index size, const Index repeats, const Material material)
{
    require(size == 4 || size == 6, "Variable transport is qualified on the two small sizes.");
    benchmark(size, repeats, material, {Method::Explicit, Method::Complete, Method::Frozen});
}

bool same_bits(const Vec &a, const Vec &b)
{
    if (a.size() != b.size())
        return false;
    for (Eigen::Index i = 0; i < a.size(); ++i)
        if (std::bit_cast<std::uint64_t>(a(i)) != std::bit_cast<std::uint64_t>(b(i)))
            return false;
    return true;
}

void reduction_control()
{
    const Fixture f{4, Material::Constant}, g{4, Material::Reduced};
    Residual native{f}, reduced{g};
    Iterates a{f}, b{g};
    a.initial(native);
    b.initial(reduced);
    require(same_bits(a.evaluation().rate, b.evaluation().rate), "Constant-law initial reduction differs.");
    for (Index step = 0; step < 3; ++step)
    {
        require(a.attempt(native, a.evaluation().rate, .0005, false) &&
                    b.attempt(reduced, b.evaluation().rate, .0005, false),
                "Constant-law reduction trajectory rejected.");
        require(same_bits(a.evaluation().rate, b.evaluation().rate) && distance(a.state_now(), b.state_now()) == 0 &&
                    a.evaluation().integrated_rate == b.evaluation().integrated_rate &&
                    a.evaluation().boundary_and_source_rate == b.evaluation().boundary_and_source_rate,
                "Constant-law reduction changed the trajectory or ledger.");
    }

    ImplicitDirection full{g}, frozen{g, 1, Linearization::FrozenTransport};
    full.linearize(reduced, b.state_now());
    frozen.linearize(reduced, b.state_now());
    for (Index sample = 0; sample < 3; ++sample)
    {
        const auto v{diagnostic_direction(b.state_now(), sample)};
        require(same_bits(full.apply(v), frozen.apply(v)), "Constant-law reduction changed the Jacobian product.");
    }
    std::cout << "reduction,bitwise-rate-and-products,three-updates-matching-ledger\n";
}

void site_sensitivity(const Material material, const CoefficientSamples &plus, const CoefficientSamples &minus,
                      const double h)
{
    constexpr std::array sites{"interior", "isothermal", "adiabatic", "hoop"};
    std::array<Index, sites.size()> count{};
    std::array<Rate, sites.size()> derivatives{};
    require(plus.size() == minus.size(), "Samples changed size under a directional perturbation.");
    const double slope{material == Material::FullSlope ? 1. : .5};
    for (Index j = 0; j < plus.size(); ++j)
    {
        const auto &p{plus.at(j)}, &m{minus.at(j)};
        require(p.site == m.site && p.entity == m.entity && p.quadrature == m.quadrature,
                "Variable directional quadrature samples do not align.");
        const auto site{static_cast<std::size_t>(p.site)};
        const auto t{(p.temperature - m.temperature) / (2 * h)};
        const auto mu{(p.mu - m.mu) / (2 * h)}, k{(p.k - m.k) / (2 * h)};
        const bool conduction{p.site == Site::Interior || p.site == Site::Isothermal};
        require(std::abs(mu - slope * 2 * mu0 / 3 * t) < 1e-9 &&
                    std::abs(k - (conduction ? slope * k0 / 3 * t : 0)) < 1e-9,
                "Sampled variable coefficient sensitivities disagree with the qualified laws.");
        auto &d{derivatives.at(site)};
        d = {std::max(d.at(0), std::abs(t)), std::max(d.at(1), std::abs(mu)), std::max(d.at(2), std::abs(k)), 0};
        ++count.at(site);
    }
    for (Index j = 0; j < sites.size(); ++j)
    {
        const auto d{derivatives.at(j)};
        require(count.at(j) > 0 && (j == 1 ? d.at(0) == 0 && d.at(1) == 0 : d.at(1) > 0) &&
                    (j == 0 ? d.at(2) > 0 : d.at(2) == 0),
                "A transport quadrature site lost its expected sensitivity.");
        std::clog << "site," << sites.at(j) << ',' << count.at(j) << ',' << d.at(0) << ',' << d.at(1) << ',' << d.at(2)
                  << '\n';
    }
}

void exercise_viscous_terms(const Fixture &f, const Assembly &op)
{
    double internal_heat{}, internal_traction{}, wall_heat{}, wall_traction{}, hoop{};
    for (const auto value : op.hoop)
        hoop = std::max(hoop, std::abs(value));
    for (Index face = 0; face < op.faces.size(); ++face)
    {
        const auto flux{op.faces.at(face)};
        const auto traction{std::hypot(flux.traction.x, flux.traction.y)};
        if (!f.grid.face_adjacencies()[face].is_boundary())
        {
            internal_heat = std::max(internal_heat, std::abs(flux.heat_out));
            internal_traction = std::max(internal_traction, traction);
            continue;
        }
        const auto &wall_data{std::get<NoSlipWall>(f.walls.at(f.grid.face_boundary_ids()[face]))};
        if (std::holds_alternative<AdiabaticWall>(wall_data.thermal))
            require(flux.heat_out == 0, "The adiabatic steady wall delivered heat.");
        wall_heat = std::max(wall_heat, std::abs(flux.heat_out));
        wall_traction = std::max(wall_traction, traction);
    }
    require(internal_heat > 0 && internal_traction > 0 && wall_heat > 0 && wall_traction > 0 && hoop > 0,
            "The variable witness did not exercise all viscous terms.");
    std::clog << "activity,interior_heat,interior_traction,wall_heat,wall_traction,hoop\n"
              << "maxima," << internal_heat << ',' << internal_traction << ',' << wall_heat << ',' << wall_traction
              << ',' << hoop << '\n';
}

void variable_direction_control(const Material material)
{
    const Fixture f{4, material};
    const auto base{diagnostic_state(f)};
    const auto branches{convective_branches(f, base)};
    require(std::ranges::count(branches, 0) == 0, "Degenerate variable directional state.");
    Residual residual{f};
    ImplicitDirection full{f}, frozen{f, 1, Linearization::FrozenTransport};
    full.linearize(residual, base);
    frozen.linearize(residual, base);
    auto field{base};
    Evaluation plus(base.size()), minus(base.size());
    CoefficientSamples anchor, plus_samples, minus_samples;
    residual.evaluate(base, plus, RateUse::CoefficientBase, {&anchor, nullptr});
    exercise_viscous_terms(f, residual.sampled_viscosity());
    const FrozenCoefficients all{std::cref(anchor)}, mu{std::cref(anchor), Freeze::Viscosity},
        k{std::cref(anchor), Freeze::Conductivity};
    std::cout << "direction,amplitude,complete_error,frozen_error,product_difference\n";
    for (Index sample = 0; sample < 3; ++sample)
    {
        const auto v{diagnostic_direction(base, sample)};
        const auto j_full{full.apply(v)}, j_frozen{frozen.apply(v)};
        for (const double h : {2e-4, 5e-5, 1.25e-5})
        {
            const auto difference = [&](const CoefficientSampling p, const CoefficientSampling m) -> Vec {
                offset(base, v, h, field);
                require(convective_branches(f, field) == branches, "Positive variable sample changed flux branch.");
                residual.evaluate(field, plus, RateUse::Difference, p);
                offset(base, v, -h, field);
                require(convective_branches(f, field) == branches, "Negative variable sample changed flux branch.");
                residual.evaluate(field, minus, RateUse::Difference, m);
                return (plus.rate - minus.rate) / (2 * h);
            };
            const auto physical{difference({&plus_samples, nullptr}, {&minus_samples, nullptr})};
            const auto no_sensitivity{difference({nullptr, &all}, {nullptr, &all})};
            const auto ec{relative_difference(j_full, physical)}, ef{relative_difference(j_frozen, no_sensitivity)};
            require(ec < 2e-5 && ef < 2e-5, "A variable Jacobian product disagrees with directional differences.");
            std::cout << sample << ',' << h << ',' << ec << ',' << ef << ',' << relative_difference(j_frozen, j_full)
                      << '\n';
            if (sample == 0 && h == 5e-5)
            {
                site_sensitivity(material, plus_samples, minus_samples, h);
                const Vec only_k{difference({nullptr, &mu}, {nullptr, &mu}) - no_sensitivity};
                const Vec only_mu{difference({nullptr, &k}, {nullptr, &k}) - no_sensitivity};
                const auto error{relative_difference(only_k + only_mu, physical - no_sensitivity)};
                require(error < 1e-8 && only_k.cwiseAbs().maxCoeff() > 0 && only_mu.cwiseAbs().maxCoeff() > 0,
                        "The separate viscosity and conductivity sensitivities do not recover the complete product.");
                std::clog << "products,max_mu,max_k,sum_error\n"
                          << "split," << only_mu.cwiseAbs().maxCoeff() << ',' << only_k.cwiseAbs().maxCoeff() << ','
                          << error << '\n';
            }
        }
    }
}

void variable_rejection_control()
{
    const Fixture f{4, Material::FullSlope};
    Residual r{f};
    Iterates u{f};
    u.initial(r);
    const auto initial{u.state_now()};
    const auto accepted{u.evaluation()};
    Vec cold{Vec::Zero(index(initial.size(), 0))};
    // The gas remains positive, but the first hoop sample falls below the law interval.
    for (Index cell = 0; cell < initial.size(); ++cell)
        cold(index(cell, 3)) = -1.55 * cv * initial.density()[cell];
    require(!u.attempt(r, cold, 1, true) && u.rejections == 1 && u.accepted == 0,
            "The cold implicit trial did not reject.");
    const auto &viscous{r.sampled_viscosity()};
    require(u.last_rejection.find("mu at hoop cell 0, quadrature 0") != std::string::npos &&
                std::ranges::all_of(viscous.mu_stats.count, [](const Index calls) { return calls == 0; }) &&
                std::ranges::all_of(viscous.k_stats.count, [](const Index calls) { return calls == 0; }),
            "An out-of-domain temperature reached a transport callback.");
    require(distance(initial, u.state_now()) == 0 && same_bits(accepted.rate, u.evaluation().rate) &&
                accepted.integrated_rate == u.evaluation().integrated_rate &&
                accepted.boundary_and_source_rate == u.evaluation().boundary_and_source_rate,
            "The rejected variable-transport trial changed the accepted ledger or state.");
    std::clog << "rejected," << u.last_rejection << ",mu_calls=0,k_calls=0\n";
    ImplicitDirection direction{f, 3, Linearization::FrozenTransport};
    direction.prepare(r, u.state_now());
    const auto dt{20 * explicit_step(f) / 4};
    require(u.attempt(r, direction.solve(u.evaluation(), dt), 1, true),
            "An admissible variable step did not recover after reduction.");
    std::clog << "recovered,dt=" << dt << ",rate=" << u.evaluation().linf << ",balance=" << u.evaluation().closure
              << '\n';
}

Material variable_material(const std::string_view input)
{
    require(input == "half" || input == "full", "Select half or full temperature sensitivity.");
    return input == "half" ? Material::HalfSlope : Material::FullSlope;
}

Index benchmark_size(const std::string_view arg)
{
    Index size{};
    const auto [end, error]{std::from_chars(arg.data(), arg.data() + arg.size(), size)};
    require(error == std::errc{} && end == arg.data() + arg.size() &&
                (size == 4 || size == 6 || size == 8 || size == 12),
            "Select a supported benchmark size (4, 6, 8 or 12).");
    return size;
}
} // namespace

int main(const int argc, char **argv)
try
{
    std::cout << std::setprecision(16);
    const std::string_view command{argc > 1 ? argv[1] : ""};
    if (command == "scaling" && argc == 3)
    {
        scaling(benchmark_size(argv[2]), 3);
        return 0;
    }
    if (command == "directions" && argc == 2)
    {
        direction_control();
        return 0;
    }
    if (command == "scaling-controls" && argc == 2)
    {
        direction_control();
        scaling(4, 1);
        return 0;
    }
    if (command == "variable" && argc == 4)
    {
        variable_benchmark(benchmark_size(argv[2]), 3, variable_material(argv[3]));
        return 0;
    }
    if (command == "variable-directions" && argc == 3)
    {
        variable_direction_control(variable_material(argv[2]));
        return 0;
    }
    if (command == "variable-controls" && argc == 2)
    {
        reduction_control();
        variable_direction_control(Material::FullSlope);
        variable_rejection_control();
        variable_benchmark(4, 1, Material::FullSlope);
        return 0;
    }
    require(argc == 2, "Select a pilot command.");
    std::cout << "method,tolerance,iterations,assemblies,rejections,residual,balance,mass_drift,viscous_rate,"
                 "net_wall_heat,net_wall_traction,jacobian_seconds,solve_seconds,wall_seconds\n";
    if (command == "reference")
        reference();
    else if (command == "controls")
        compare(1);
    else if (command == "compare")
        compare(7);
    else
        throw std::invalid_argument("Select reference, controls or compare.");
}
catch (const std::exception &error)
{
    std::cerr << "Stationary viscous pilot: " << error.what() << '\n';
    return 1;
}
