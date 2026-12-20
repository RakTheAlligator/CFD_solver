#include "support/VariableTransportCases.hpp"

#include "cfd/compressible/solvers/AxisymmetricNavierStokesSolver.hpp"

#include <Eigen/Core>
#include <Eigen/LU>

#include <chrono>
#include <functional>
#include <iostream>
#include <numeric>
#include <utility>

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

Mesh mesh()
{
    auto raw{make_euler_tube(n, n, EulerTubeCells::Quad)};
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
    Fixture() : grid(mesh()), geometry(grid), initial_state(grid.cell_count()), sources(grid.cell_count())
    {
        for (Index cell = 0; cell < grid.cell_count(); ++cell)
        {
            const auto v{integrate_axisymmetric_cell<4>(grid, cell, [](long double x, long double r) {
                             const auto q{
                                 viscous::conservation(shear({static_cast<double>(x), static_cast<double>(r)}))};
                             return Total{q[0], q[1], q[2], q[3]};
                         }).volume_average()};
            initial_state.set_state(cell, {checked(v[0]), checked(v[1]), checked(v[2]), checked(1.02L * v[3])});
            const auto s{tensor<4>(bounds(grid, cell), 2, [](Point2 p) {
                const auto q{shear(p)};
                const auto a{components(viscous::convective_rate(q))};
                const auto b{components(viscous::viscous_rate(q, viscosity_value, conductivity_value))};
                const auto w{-2.L * pi * p.y};
                return Total{w * (a[0] + b[0]), w * (a[1] + b[1]), w * (a[2] + b[2]), w * (a[3] + b[3])};
            })};
            sources[cell] = {checked(s[0]), checked(s[1]), checked(s[2]), checked(s[3])};
        }
        // Opposite axial columns have analytically antisymmetric mass forcing.
        // Enforce that symmetry at rounding scale without changing the model.
        for (Index j = 0; j < n; ++j)
            for (Index i = 0; i < n / 2; ++i)
            {
                auto &left{sources[j * n + i].mass};
                auto &right{sources[j * n + n - 1 - i].mass};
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
    ConstantMolecularTransport properties{viscosity_value, conductivity_value};
    ConservativeField initial_state;
    std::vector<EulerIntegralQuantities> sources;
    EulerIntegralQuantities total_source;
};

Eigen::Index index(const Index cell, const Index part)
{
    return static_cast<Eigen::Index>(4 * cell + part);
}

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
  public:
    explicit Residual(const Fixture &f)
        : fixture_(f), euler_(f.grid, f.gas, f.boundary), viscous_(f.geometry, f.properties, {f.walls, wall_rule})
    {
        viscous_.require_compatible_walls(f.boundary);
    }

    void evaluate(const ConservativeField &u, Evaluation &result)
    {
        ++assemblies;
        const auto &f{fixture_.get()};
        euler_.assemble(u, nullptr, f.sources);
        viscous_.assemble_conservative(u, f.gas, {});
        result.viscous_linf = 0;
        Total rates{};
        for (Index cell = 0; cell < u.size(); ++cell)
        {
            const auto c{components(euler_.residual().state(cell))};
            const auto v{components(viscous_.residual().state(cell))};
            const auto volume{f.geometry.cell_volumes()[cell]};
            for (Index k = 0; k < 4; ++k)
            {
                const auto s{static_cast<long double>(c[k]) + v[k]};
                rates[k] += s;
                result.rate(index(cell, k)) = checked(s / volume);
                result.viscous_linf = std::max(result.viscous_linf, std::abs(v[k] / volume));
            }
        }
        const auto e{euler_.boundary_outflow()};
        const auto v{viscous_.boundary_flux()};
        const auto p{f.total_source};
        const auto hoop{std::accumulate(viscous_.hoop_sources().begin(), viscous_.hoop_sources().end(), 0.L)};
        const Total expected{p.mass - e.mass, p.momentum_x - e.momentum_x + static_cast<long double>(v.traction.x),
                             p.momentum_r - e.momentum_r + static_cast<long double>(v.traction.y) +
                                 euler_.radial_source() + hoop,
                             p.energy - e.energy + static_cast<long double>(v.work) - v.heat_out};
        result.integrated_rate = rates;
        result.boundary_and_source_rate = expected;
        result.closure = 0;
        for (Index k = 0; k < 4; ++k)
            result.closure = std::max(result.closure, static_cast<double>(std::abs(rates[k] - expected[k])));
        require(result.closure < 2e-13, "The complete steady residual violates its boundary/source balance.");
        result.linf = result.rate.cwiseAbs().maxCoeff();
        result.wall_heat = v.heat_out;
        result.wall_traction = v.traction.x;
    }

    Index assemblies{};

  private:
    std::reference_wrapper<const Fixture> fixture_;
    detail::AxisymmetricEulerSpatialOperator euler_;
    AxisymmetricViscousOperator viscous_;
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
        r.evaluate(state_now(), records_.at(slot_));
    }

    bool attempt(Residual &r, const Vec &increment, const double scale, const bool check_decrease)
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
            r.evaluate(trial, records_.at(other));
        }
        catch (const EulerStateAdmissibilityError &)
        {
            ++rejections;
            return false;
        }
        catch (const ViscousTemperatureError &)
        {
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

    Index accepted{}, rejections{};

  private:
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

double seconds(const Clock::time_point start)
{
    return std::chrono::duration<double>(Clock::now() - start).count();
}

double explicit_step(const Fixture &f)
{
    AxisymmetricEulerOptions options;
    options.cfl = .3;
    AxisymmetricNavierStokesSolver solver{f.grid,       f.initial_state,      f.gas,  wall::convective(false),
                                          f.properties, {f.walls, wall_rule}, options};
    return .8 * solver.evaluate_step_limit().combined;
}

void explicit_until(Residual &r, Iterates &u, double dt, const double tolerance)
{
    while (u.evaluation().linf > tolerance)
    {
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
    Index matrices{};
};

class ImplicitDirection
{
  public:
    explicit ImplicitDirection(const Fixture &f)
        : fixture_(f), perturbed_(f.grid.cell_count()), plus_(perturbed_.size()), minus_(perturbed_.size()),
          jacobian_(index(perturbed_.size(), 0), index(perturbed_.size(), 0)),
          system_(jacobian_.rows(), jacobian_.cols())
    {
    }

    void linearize(Residual &r, const ConservativeField &u)
    {
        const auto start{Clock::now()};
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
                r.evaluate(perturbed_, plus_);
                perturbed_.set_state(cell, state(m));
                r.evaluate(perturbed_, minus_);
                jacobian_.col(index(cell, k)) = (plus_.rate - minus_.rate) / (p[k] - m[k]);
            }
            perturbed_.set_state(cell, u.state(cell));
        }
        work.jacobian += seconds(start);
        ++work.matrices;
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
        return p;
    }

    LinearWork work;

  private:
    std::reference_wrapper<const Fixture> fixture_;
    ConservativeField perturbed_;
    Evaluation plus_, minus_;
    Eigen::MatrixXd jacobian_, system_;
};

void implicit_until(Residual &r, Iterates &u, ImplicitDirection &direction, double &dt, const double tolerance)
{
    while (u.evaluation().linf > tolerance)
    {
        require(u.accepted < 80 && u.rejections < 40, "Implicit steady prototype did not converge within its guard.");
        direction.linearize(r, u.state_now());
        bool advanced{};
        for (Index trial = 0; trial < 10; ++trial)
        {
            const auto p{direction.solve(u.evaluation(), dt)};
            if (u.attempt(r, p, 1, true))
            {
                dt = std::min(5., dt * 4);
                advanced = true;
                break;
            }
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
            explicit_until(explicit_residual, explicit_state, base_dt, 1e-9);
            const auto loose_time{seconds(begin)};
            const auto loose{explicit_state.state_now()};
            print(f, explicit_state, explicit_residual, "explicit", 1e-9, loose_time);
            const auto tight_start{Clock::now()};
            explicit_until(explicit_residual, explicit_state, base_dt, 1e-10);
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
    const auto dt{explicit_step(f)};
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
} // namespace

int main(const int argc, char **argv)
try
{
    std::cout << std::setprecision(16);
    const std::string_view command{argc == 2 ? argv[1] : ""};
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
