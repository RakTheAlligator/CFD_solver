#include "cfd/compressible/solvers/AxisymmetricSteadyViscousSolver.hpp"
#include "cfd/compressible/solvers/detail/SteadyViscousIteration.hpp"
#include "cfd/configuration/EulerCase.hpp"
#include "support/SteadyAnnulusShear.hpp"
#include "support/VariableTransportCases.hpp"

#include "cfd/compressible/solvers/AxisymmetricNavierStokesSolver.hpp"

#include <Eigen/Core>
#include <Eigen/LU>

#include <bit>
#include <charconv>
#include <chrono>
#include <cmath>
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

enum class Numbering : std::uint8_t
{
    Original,
    Swapped
};

Index cell_number(const Index logical, const Index cells, const Numbering numbering)
{
    if (numbering == Numbering::Original)
        return logical;
    const Index interior{cells / 2 + 1};
    if (logical == 0 || logical == interior)
        return logical == 0 ? interior : 0;
    return logical;
}

Mesh mesh(const Index size, const Numbering numbering)
{
    auto raw{make_euler_tube(size, size, EulerTubeCells::Quad)};
    for (auto &p : raw.nodes)
        p = {axial_length * p.x, inner + (outer - inner) * p.y};
    if (numbering == Numbering::Swapped)
    {
        const auto cells{size * size};
        const auto other{cell_number(0, cells, numbering)};
        require(raw.cell_node_offsets.at(1) == 4 &&
                    raw.cell_node_offsets.at(other + 1) - raw.cell_node_offsets.at(other) == 4,
                "The numbering test requires quadrilaterals.");
        std::swap_ranges(raw.cell_nodes.begin(), raw.cell_nodes.begin() + 4,
                         raw.cell_nodes.begin() + static_cast<std::ptrdiff_t>(raw.cell_node_offsets.at(other)));
    }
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
    explicit Fixture(const Index size = n, const Material m = Material::Historical,
                     const Numbering numbering = Numbering::Original)
        : grid(mesh(size, numbering)), geometry(grid), material(m),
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
                auto &left{sources.at(cell_number(j * size + i, sources.size(), numbering)).mass};
                auto &right{sources.at(cell_number(j * size + size - 1 - i, sources.size(), numbering)).mass};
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

namespace steady = cfd::detail::steady_viscous;
using Clock = steady::Clock;
using Vec = steady::Vec;
using steady::Evaluation;
using steady::implicit_until;
using steady::index;
using steady::Iterates;
using steady::Linearization;
using steady::LinearWork;
using steady::MatrixStorage;
using steady::RateUse;
using steady::seconds;

class ImplicitDirection : public steady::ImplicitDirection
{
  public:
    explicit ImplicitDirection(const Fixture &f, const Index maximum_uses = 1,
                               const Linearization mode = Linearization::Complete,
                               const MatrixStorage storage = MatrixStorage::Dense)
        : steady::ImplicitDirection(f.geometry, f.walls, maximum_uses, mode, storage)
    {
    }
};

class Residual : public steady::ResidualAssembly
{
    using ViscousModel = std::variant<AxisymmetricViscousOperator, Assembly>;

    static ViscousModel prepare_viscosity(const Fixture &f)
    {
        if (f.material == Material::Historical || f.material == Material::Constant)
            return ViscousModel{std::in_place_type<AxisymmetricViscousOperator>, f.geometry, f.properties,
                                ViscousWallConfiguration{f.walls, wall_rule}};
        return ViscousModel{std::in_place_type<Assembly>, f.geometry, f.walls, sampled_transport(f.material)};
    }

  public:
    explicit Residual(const Fixture &f)
        : steady::ResidualAssembly(f.geometry, f.gas, f.boundary, f.sources), fixture_(f),
          viscous_(prepare_viscosity(f))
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
        return .8 * sampled_viscosity().step_limit(fixture_.get().initial_state, waves(), .3).combined;
    }

    void evaluate(const ConservativeField &u, Evaluation &result, const RateUse use,
                  const CoefficientSampling sampling = {})
    {
        const auto &f{fixture_.get()};
        assemble(u, result, use, [&] {
            return std::visit(
                [&](auto &op) -> steady::ViscousEvaluation {
                    if constexpr (std::same_as<std::remove_cvref_t<decltype(op)>, Assembly>)
                    {
                        op.fitted(u, f.gas,
                                  use == RateUse::Candidate ? "stationary candidate" : "stationary linearization",
                                  sampling);
                        return {std::cref(op.residual), op.hoop, op.boundary};
                    }
                    else
                    {
                        require(!sampling.capture && !sampling.frozen,
                                "Constant viscosity has no coefficient samples.");
                        return steady::fitted_viscosity(op, u, f.gas);
                    }
                },
                viscous_);
        });
    }

    auto linearization(const ConservativeField &u, Evaluation &base, const bool freeze)
    {
        if (freeze)
        {
            const auto &grid{fixture_.get().grid};
            samples_.reserve(grid.cell_count() * 16 + grid.face_count() * 2);
            evaluate(u, base, RateUse::CoefficientBase, {&samples_, nullptr});
        }
        return [this, freeze](const ConservativeField &trial, Evaluation &out) {
            const FrozenCoefficients frozen{std::cref(samples_)};
            evaluate(trial, out, RateUse::Difference, {nullptr, freeze ? &frozen : nullptr});
        };
    }

  private:
    std::reference_wrapper<const Fixture> fixture_;
    ViscousModel viscous_;
    CoefficientSamples samples_;
};

long double mass(const Fixture &f, const ConservativeField &u)
{
    long double m{};
    for (Index cell = 0; cell < u.size(); ++cell)
        m += static_cast<long double>(f.geometry.cell_volumes()[cell]) * u.density()[cell];
    return m;
}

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
    return steady::constant_base_step(f.grid, f.initial_state, f.gas, f.boundary, f.properties, f.walls);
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

void rejection_control(const Fixture &f)
{
    Residual r{f};
    Iterates u{f.gas, f.initial_state};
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
        Iterates explicit_state{f.gas, f.initial_state}, implicit_state{f.gas, f.initial_state};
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
                  direction.work.factor + direction.work.solve);
            const auto tight_start{Clock::now()};
            implicit_until(implicit_residual, implicit_state, direction, dt, 1e-10);
            print(f, implicit_state, implicit_residual, "implicit", 1e-10, loose_time + seconds(tight_start),
                  direction.work.jacobian, direction.work.factor + direction.work.solve);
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
    Iterates u{f.gas, f.initial_state};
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
    Frozen,
    Sparse,
    SparseReuseFactors
};

std::string_view name(const Method method)
{
    constexpr std::array methods{"explicit", "fresh", "lagged", "complete", "frozen", "sparse", "sparse-reuse-factors"};
    return methods.at(static_cast<std::size_t>(method));
}

struct EndPoint
{
    ConservativeField field;
    Evaluation evaluation;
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
                 "stale_refreshes,material,coefficient_base_evals,coefficient_base_seconds,factor_seconds,"
                 "structural_entries,cell_colors,scalar_colors,sparse_bytes,peak_factor_entries,factorizations,"
                 "right_hand_sides,residual_assemblies\n";
}

EndPoints benchmark_run(const Fixture &f, const Index size, const Index sample, const Method method,
                        const double dt_explicit, const double shared_preparation)
{
    const auto setup{Clock::now()};
    Iterates iterates{f.gas, f.initial_state};
    Residual residual{f};
    std::optional<ImplicitDirection> direction;
    const auto storage{method == Method::Sparse               ? MatrixStorage::Colored
                       : method == Method::SparseReuseFactors ? MatrixStorage::ColoredReuseFactors
                                                              : MatrixStorage::Dense};
    if (method != Method::Explicit)
        direction.emplace(f, method == Method::Fresh ? 1 : 3,
                          method == Method::Frozen ? Linearization::FrozenTransport : Linearization::Complete, storage);
    const auto prepared{shared_preparation + seconds(setup)};
    const auto start{Clock::now()};
    const auto deadline{
        start + std::chrono::seconds(storage != MatrixStorage::Dense ? 35 : (method == Method::Explicit ? 8 : 12))};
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
        const auto *sparse{direction ? direction->colored_jacobian() : nullptr};
        const auto matrix_bytes{direction && !sparse ? 3 * unknowns * unknowns * sizeof(double) : 0U};
        const auto color_count{sparse ? sparse->groups().size() : 0};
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
                  << name(f.material) << ',' << samples.calls << ',' << samples.elapsed << ',' << work.factor << ','
                  << (sparse ? sparse->nonzeros() : 0) << ',' << color_count << ',' << 4 * color_count << ','
                  << (sparse ? sparse->structural_bytes() : 0) << ',' << work.peak_factor_entries << ','
                  << work.factorizations << ',' << (sparse ? 2 * work.solves : work.solves) << ','
                  << residual.assemblies << '\n';
        return {state, q, converged};
    };
    return {capture(targets.front()), capture(targets.back())};
}

void compare_endpoints(const Index size, const Index sample, const Method reference, const EndPoints &a,
                       const Method candidate, const EndPoints &b)
{
    for (Index i = 0; i < targets.size(); ++i)
        if (a.at(i).converged && b.at(i).converged)
        {
            const auto &x{a.at(i)}, &y{b.at(i)};
            const auto delta{distance(x.field, y.field)};
            const auto rate{(x.evaluation.rate - y.evaluation.rate).cwiseAbs().maxCoeff()};
            long double ledger{};
            for (Index k = 0; k < x.evaluation.integrated_rate.size(); ++k)
                ledger =
                    std::max({ledger, std::abs(x.evaluation.integrated_rate.at(k) - y.evaluation.integrated_rate.at(k)),
                              std::abs(x.evaluation.boundary_and_source_rate.at(k) -
                                       y.evaluation.boundary_and_source_rate.at(k))});
            require(delta < 2e-7 && rate <= 2 * targets.at(i) && ledger < 2e-7,
                    "Converged benchmark endpoints disagree in field, rate or signed ledger.");
            std::clog << size << ',' << sample << ',' << name(reference) << ',' << name(candidate) << ','
                      << targets.at(i) << ',' << delta << ',' << rate << ',' << ledger << '\n';
        }
}

void comparison_header()
{
    std::clog << std::setprecision(16)
              << "size,repeat,reference,candidate,tolerance,max_state_difference,max_rate_difference,"
                 "max_signed_ledger_difference\n";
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
    comparison_header();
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
    Iterates a{f.gas, f.initial_state}, b{g.gas, g.initial_state};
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
    Iterates u{f.gas, f.initial_state};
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

void sparse_pattern_control(const Material material, const Numbering numbering)
{
    const Fixture f{4, material, numbering};
    Residual residual{f};
    ImplicitDirection dense{f, 3};
    ImplicitDirection sparse{f, 3, Linearization::Complete, MatrixStorage::Colored};
    const auto *const pattern{sparse.colored_jacobian()};
    require(pattern != nullptr, "The sparse control requires a colored Jacobian.");
    const auto smooth{diagnostic_state(f)};
    for (const auto *u : {&f.initial_state, &smooth})
    {
        dense.linearize(residual, *u);
        const auto before{residual.assemblies};
        sparse.linearize(residual, *u);
        const auto colored_evals{residual.assemblies - before};
        require(colored_evals == 8 * pattern->groups().size(), "Unexpected colored residual assembly count.");
        const auto dimension{index(u->size(), 0)};
        double omitted{}, shared{};
        Index occupied{};
        for (Eigen::Index col = 0; col < dimension; ++col)
            for (Eigen::Index row = 0; row < dimension; ++row)
            {
                const auto reference{dense.coefficient(row, col)};
                if (!pattern->has_slot(row, col))
                {
                    omitted = std::max(omitted, std::abs(reference));
                    continue;
                }
                occupied += reference != 0;
                shared = std::max(shared, std::abs(sparse.coefficient(row, col) - reference));
            }
        require(omitted < 1e-12 && shared < 5e-10 && occupied > 0,
                "The colored Jacobian misses a dependence or differs from ungrouped columns.");
        Evaluation b(u->size());
        residual.evaluate(*u, b, RateUse::Initial);
        const auto p{dense.solve(b, .1)}, q{sparse.solve(b, .1)};
        const auto defect{relative_difference(p, q)};
        require(defect < 2e-10, "Sparse constrained update disagrees with the matched dense solve.");
        std::cout << name(material) << ',' << (numbering == Numbering::Original ? "original" : "swapped") << ','
                  << (u == &smooth ? "smooth" : "initial") << ',' << pattern->nonzeros() << ',' << occupied << ','
                  << pattern->groups().size() << ',' << colored_evals << ',' << 2 * dimension << ',' << omitted << ','
                  << shared << ',' << defect << '\n';
    }
}

void colored_direction_control(const Material material)
{
    const Fixture f{4, material};
    const auto base{diagnostic_state(f)};
    const auto branches{convective_branches(f, base)};
    require(std::ranges::count(branches, 0) == 0, "Degenerate colored directional state.");
    Residual residual{f};
    ImplicitDirection jacobian{f, 3, Linearization::Complete, MatrixStorage::Colored};
    jacobian.linearize(residual, base);
    auto field{base};
    Evaluation plus(base.size()), minus(base.size());
    const auto local_energy = [&](const Index id) {
        Vec v{Vec::Zero(index(base.size(), 0))};
        v[index(id, 3)] = base.state(id).total_energy_density;
        return v;
    };
    const std::array directions{diagnostic_direction(base, 0), diagnostic_direction(base, 1), local_energy(0),
                                local_energy(5)};
    for (Index d = 0; d < directions.size(); ++d)
    {
        const auto &v{directions.at(d)};
        const auto jv{jacobian.apply(v)};
        for (const auto h : {2e-4, 5e-5, 1.25e-5})
        {
            offset(base, v, h, field);
            require(convective_branches(f, field) == branches, "Positive sparse sample changed flux branch.");
            residual.evaluate(field, plus, RateUse::Difference);
            offset(base, v, -h, field);
            require(convective_branches(f, field) == branches, "Negative sparse sample changed flux branch.");
            residual.evaluate(field, minus, RateUse::Difference);
            const Vec reference{(plus.rate - minus.rate) / (2 * h)};
            const auto error{relative_difference(jv, reference)};
            require(error < 2e-5, "Colored Jacobian differs from a whole residual directional difference.");
            std::clog << "direction," << name(material) << ',' << d << ',' << h << ',' << error << ",0\n";
        }
    }
}

void sparse_rejection_control()
{
    const Fixture f{4, Material::FullSlope};
    Residual residual{f};
    Iterates iterates{f.gas, f.initial_state};
    iterates.initial(residual);
    const auto accepted{iterates.state_now()};
    const auto ledger{iterates.evaluation()};
    ImplicitDirection jacobian{f, 3, Linearization::Complete, MatrixStorage::ColoredReuseFactors};
    jacobian.linearize(residual, accepted);
    const auto v{diagnostic_direction(accepted, 0)};
    const auto product{jacobian.apply(v)};
    const auto dt{5 * explicit_step(f)};
    const auto before_rejection{jacobian.solve(ledger, dt)};

    auto near_limit{accepted};
    Vec cold{Vec::Zero(index(accepted.size(), 0))};
    for (Index cell = 0; cell < accepted.size(); ++cell)
    {
        auto p{f.gas.evaluate(accepted.state(cell)).primitive};
        p.pressure = (2 + 1e-8) * p.density;
        near_limit.set_state(cell, f.gas.to_conservative(p));
        cold[index(cell, 3)] = -1.55 * cv * p.density;
    }
    Evaluation admissible(accepted.size());
    residual.evaluate(near_limit, admissible, RateUse::Initial);
    bool refused{};
    try
    {
        jacobian.linearize(residual, near_limit);
    }
    catch (const ViscousTemperatureError &error)
    {
        refused = true;
        const auto &op{residual.sampled_viscosity()};
        require(std::string_view(error.what()).find("mu at hoop cell 0, quadrature 0") != std::string_view::npos &&
                    op.mu_stats.count.at(static_cast<std::size_t>(Site::Hoop)) == 0 &&
                    op.k_stats.count.at(static_cast<std::size_t>(Site::Hoop)) == 0,
                "A refused colored perturbation reached a transport callback.");
        std::clog << "refused-jacobian," << error.what() << ",mu_calls=0,k_calls=0\n";
    }
    require(refused && jacobian.work.matrices == 1 && same_bits(jacobian.apply(v), product),
            "The refused colored perturbation changed the previously valid Jacobian.");
    require(!iterates.attempt(residual, cold, 1, true) && iterates.rejections == 1 &&
                iterates.last_rejection.find("mu at hoop cell 0, quadrature 0") != std::string::npos,
            "The sparse candidate failed to reject the test temperature.");
    const auto &op{residual.sampled_viscosity()};
    require(op.mu_stats.count.at(static_cast<std::size_t>(Site::Hoop)) == 0 &&
                op.k_stats.count.at(static_cast<std::size_t>(Site::Hoop)) == 0 &&
                distance(iterates.state_now(), accepted) == 0 && same_bits(iterates.evaluation().rate, ledger.rate) &&
                iterates.evaluation().integrated_rate == ledger.integrated_rate &&
                iterates.evaluation().boundary_and_source_rate == ledger.boundary_and_source_rate &&
                same_bits(jacobian.apply(v), product),
            "A rejected sparse candidate changed the accepted transaction.");
    std::clog << "refused-candidate," << iterates.last_rejection << ",mu_calls=0,k_calls=0\n";
    const auto retry{jacobian.solve(iterates.evaluation(), dt)};
    require(same_bits(before_rejection, retry) && jacobian.work.factorizations == 1,
            "The refused Jacobian changed the previously valid numerical factors.");
    require(iterates.attempt(residual, retry, 1, true),
            "The previously valid sparse direction did not recover at the reduced step.");
    std::clog << "recovered," << dt << ',' << iterates.evaluation().linf << ',' << iterates.evaluation().closure
              << '\n';
    (void)jacobian.solve(iterates.evaluation(), dt / 2);
    require(jacobian.work.factorizations == 2, "A new shift reused stale factors.");
    jacobian.linearize(residual, iterates.state_now());
    (void)jacobian.solve(iterates.evaluation(), dt / 2);
    require(jacobian.work.factorizations == 3, "Changed Jacobian values reused stale factors.");
    std::clog << "factor-cache,refusal-kept-factors,shift-and-values-invalidated-factors\n";
}

void sparse_controls()
{
    std::cout << "material,numbering,state,structural_entries,nonzero_sample,cell_colors,colored_evaluations,"
                 "dense_evaluations,max_omitted,max_shared_delta,linear_update_error\n";
    std::clog << std::setprecision(16);
    for (const auto m : {Material::Historical, Material::FullSlope})
    {
        for (const auto numbering : {Numbering::Original, Numbering::Swapped})
            sparse_pattern_control(m, numbering);
        colored_direction_control(m);
    }
    sparse_rejection_control();

    const Fixture f{8, Material::Historical};
    AxisymmetricSteadyViscousSolver shared{f.grid,       f.initial_state, f.gas,    f.boundary,
                                           f.properties, f.walls,         f.sources};
    Residual residual{f};
    Iterates iterates{f.gas, f.initial_state};
    ImplicitDirection direction{f, 3, Linearization::Complete, MatrixStorage::ColoredReuseFactors};
    iterates.initial(residual);
    auto dt{20 * explicit_step(f)};
    for (const Index cap : {1U, 80U})
    {
        shared.advance(1e-10, cap);
        implicit_until(residual, iterates, direction, dt, 1e-10, Clock::time_point::max(), cap);
        const auto d{shared.diagnostics()};
        require(distance(shared.state(), iterates.state_now()) == 0 && d.iterations == iterates.accepted &&
                    d.rejected == iterates.rejections && d.maximum_rate == iterates.evaluation().linf &&
                    d.integrated_rate == iterates.evaluation().integrated_rate &&
                    d.boundary_and_source_rate == iterates.evaluation().boundary_and_source_rate,
                "The shared stationary solver differs on the manufactured witness.");
        for (Index cell = 0; cell < shared.state().size(); ++cell)
        {
            const auto v{shared.normalized_rate(cell)};
            for (Index k = 0; k < v.size(); ++k)
                require(v.at(k) == iterates.evaluation().rate[index(cell, k)],
                        "The shared stationary solver changed a cell residual.");
        }
        std::clog << "shared-constant-witness," << cap << ',' << d.iterations << ',' << d.maximum_rate << '\n';
    }
}

enum class SparseComparison : std::uint8_t
{
    Dense,
    SparseOnly,
    Factorization
};

void sparse_benchmark(const Index size, const Material material, const SparseComparison comparison)
{
    const auto setup{Clock::now()};
    const Fixture f{size, material};
    const auto dt{explicit_step(f)};
    const auto common{seconds(setup)};
    benchmark_header();
    const auto reference{comparison == SparseComparison::Factorization
                             ? Method::Sparse
                             : (material == Material::Historical ? Method::Lagged : Method::Complete)};
    const auto candidate{comparison == SparseComparison::Factorization ? Method::SparseReuseFactors : Method::Sparse};
    comparison_header();
    for (Index sample = 0; sample < 3; ++sample)
    {
        const auto run = [&](const Method m) { return benchmark_run(f, size, sample, m, dt, common); };
        if (comparison == SparseComparison::SparseOnly)
        {
            (void)run(Method::Sparse);
            continue;
        }
        const auto [base, next] = [&] {
            if (sample % 2 == 0)
                return std::pair{run(reference), run(candidate)};
            auto first{run(candidate)};
            return std::pair{run(reference), std::move(first)};
        }();
        compare_endpoints(size, sample, reference, base, candidate, next);
        if (comparison == SparseComparison::Factorization && base.back().converged && next.back().converged)
            require(distance(base.back().field, next.back().field) == 0,
                    "Numerical factor reuse changed the converged field.");
    }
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

Index sparse_size(const std::string_view arg)
{
    Index size{};
    const auto [end, error]{std::from_chars(arg.data(), arg.data() + arg.size(), size)};
    require(error == std::errc{} && end == arg.data() + arg.size() &&
                (size == 4 || size == 8 || size == 12 || size == 24 || size == 36),
            "Select a supported sparse benchmark size (4, 8, 12, 24 or 36).");
    return size;
}

constexpr double conduction_pressure{3.02}, conduction_inner_temperature{3}, conduction_outer_temperature{3.06};
constexpr double conduction_viscosity{.25}, conduction_conductivity{5};

std::array<ViscousWallPatch, 4> conduction_walls(const double inner_temperature, const double outer_temperature)
{
    return {NoSlipWall{IsothermalWall{inner_temperature}}, NoSlipWall{IsothermalWall{outer_temperature}},
            NoSlipWall{AdiabaticWall{}}, NoSlipWall{AdiabaticWall{}}};
}

long double mean_inverse_temperature(const double low, const double high, const Index intervals)
{
    const long double jump{static_cast<long double>(conduction_outer_temperature) - conduction_inner_temperature};
    const auto log_span{std::log(static_cast<long double>(outer) / inner)};
    const auto integrand{[&](const long double r) {
        return r / (conduction_inner_temperature + jump * std::log(r / inner) / log_span);
    }};
    long double sum{integrand(low) + integrand(high)};
    for (Index i = 1; i < intervals; ++i)
        sum += (i % 2 == 0 ? 2 : 4) * integrand(std::lerp(static_cast<long double>(low), static_cast<long double>(high),
                                                          static_cast<long double>(i) / intervals));
    // Divide the Simpson integral of r/T by the meridional integral of r.
    return 2 * sum / (3 * intervals * (static_cast<long double>(low) + high));
}

enum class ConductionProfile : std::uint8_t
{
    Uniform,
    Logarithmic
};

void conduction_equilibrium(const Index side, const ConductionProfile profile)
{
    const auto built{configuration::build_annular_case_mesh({axial_length, inner, outer, side, side})};
    const auto &grid{built.mesh};
    const AxisymmetricGeometry geometry{grid};
    const auto volumes{geometry.cell_volumes()};
    const auto uniform{profile == ConductionProfile::Uniform};
    const CaloricallyPerfectGas gas{1.5, 1};
    const auto walls{uniform ? conduction_walls(conduction_pressure, conduction_pressure)
                             : conduction_walls(conduction_inner_temperature, conduction_outer_temperature)};
    std::vector<long double> inverse_temperature(side, 1.L / conduction_pressure);
    if (!uniform)
    {
        // The annular mesh builder enumerates axial cells within each radial layer.
        const auto radius{[side](const Index layer) {
            return std::lerp(inner, outer, static_cast<double>(layer) / static_cast<double>(side));
        }};
        for (Index layer = 0; layer < side; ++layer)
        {
            const auto low{radius(layer)}, high{radius(layer + 1)};
            const auto refined{mean_inverse_temperature(low, high, 128)};
            require(std::abs(refined - mean_inverse_temperature(low, high, 64)) < 1e-13L,
                    "The analytical volume projection has not converged.");
            inverse_temperature.at(layer) = refined;
        }
    }

    long double mass_at_unit_pressure{}, volume{};
    for (Index cell = 0; cell < grid.cell_count(); ++cell)
    {
        volume += volumes[cell];
        mass_at_unit_pressure += volumes[cell] * inverse_temperature.at(cell / side);
    }
    // R = 1, and the delivered initial field has unit density.
    const auto pressure{uniform ? conduction_pressure : static_cast<double>(volume / mass_at_unit_pressure)};
    const auto energy{pressure / (gas.gamma() - 1)};
    ConservativeField field{grid.cell_count(), gas.to_conservative({1, 0, 0, pressure})};
    if (!uniform)
        for (Index cell = 0; cell < grid.cell_count(); ++cell)
            field.set_state(cell, {static_cast<double>(pressure * inverse_temperature.at(cell / side)), 0, 0, energy});

    const auto convective{wall::convective(false)};
    steady::ConstantResidual residual{
        geometry, gas, convective, {conduction_viscosity, conduction_conductivity}, walls};
    steady::Evaluation full{grid.cell_count()};
    residual.evaluate(field, full, steady::RateUse::Initial);
    detail::AxisymmetricEulerSpatialOperator euler{grid, gas, convective};
    euler.assemble(field);

    std::cout << std::setprecision(std::numeric_limits<double>::max_digits10)
              << "cell,volume,referenceT,rho,rhoRate,rhoUxRate,rhoUrRate,rhoERate,"
                 "eulerRhoRate,eulerRhoUxRate,eulerRhoUrRate,eulerRhoERate\n";
    for (Index cell = 0; cell < grid.cell_count(); ++cell)
    {
        std::cout << cell << ',' << volumes[cell] << ',' << static_cast<double>(1 / inverse_temperature.at(cell / side))
                  << ',' << field.density()[cell];
        for (Index component = 0; component < 4; ++component)
            std::cout << ',' << full.rate(steady::index(cell, component));
        for (const auto rate : components(euler.residual().state(cell)))
            std::cout << ',' << rate / volumes[cell];
        std::cout << '\n';
    }

    std::array<double, 4> wall_heat{};
    const auto face_fluxes{residual.face_fluxes()};
    for (Index face = 0; face < grid.face_count(); ++face)
        if (grid.face_adjacencies()[face].is_boundary())
            wall_heat.at(grid.face_boundary_ids()[face]) += face_fluxes[face].heat_out;
    std::clog << std::setprecision(std::numeric_limits<double>::max_digits10)
              << "pressure,innerWall,outerWall,left,right,closure\n"
              << pressure;
    for (const auto heat : wall_heat)
        std::clog << ',' << heat;
    std::clog << ',' << full.closure << '\n';
}

void physical_annulus(const Index cap)
{
    const auto built{configuration::build_annular_case_mesh({axial_length, inner, outer, 8, 8})};
    const auto &grid{built.mesh};
    const CaloricallyPerfectGas gas{1.5, 1};
    const ConservativeField initial{grid.cell_count(), gas.to_conservative({1, 0, 0, conduction_pressure})};
    const auto walls{conduction_walls(conduction_inner_temperature, conduction_outer_temperature)};
    AxisymmetricSteadyViscousSolver solver{
        grid, initial, gas, wall::convective(false), {conduction_viscosity, conduction_conductivity}, walls};
    constexpr double tolerance{1e-10};
    solver.advance(tolerance, cap);
    const auto d{solver.diagnostics()};
    std::clog << std::setprecision(std::numeric_limits<double>::max_digits10)
              << (d.maximum_rate <= tolerance ? "CONVERGED" : "ITERATION_LIMIT") << ',' << d.iterations << ','
              << d.rejected << ',' << d.maximum_rate << '\n';
    std::cout << std::setprecision(std::numeric_limits<double>::max_digits10)
              << "cell,rho,rhoUx,rhoUr,rhoE,rhoRate,rhoUxRate,rhoUrRate,rhoERate\n";
    for (Index cell = 0; cell < grid.cell_count(); ++cell)
    {
        std::cout << cell;
        for (const auto value : components(solver.state().state(cell)))
            std::cout << ',' << value;
        for (const auto rate : solver.normalized_rate(cell))
            std::cout << ',' << rate;
        std::cout << '\n';
    }
}
} // namespace

int main(const int argc, char **argv)
try
{
    std::cout << std::setprecision(16);
    const std::string_view command{argc > 1 ? argv[1] : ""};
    if (command == "shear-controls" && argc == 2)
    {
        annulus::control();
        return 0;
    }
    if (command == "pressure-annulus" && argc == 4)
    {
        annulus::flow(argv[2], argv[3]);
        return 0;
    }
    if (command == "conduction-equilibrium" && argc == 4)
    {
        const std::string_view size{argv[2]};
        Index side{};
        const auto [end, error]{std::from_chars(size.data(), size.data() + size.size(), side)};
        require(error == std::errc{} && end == size.data() + size.size() && side >= 3 && side <= 36,
                "Select an annular conduction side between 3 and 36 cells.");
        const std::string_view profile{argv[3]};
        require(profile == "uniform" || profile == "logarithmic", "Select uniform or logarithmic equilibrium.");
        conduction_equilibrium(side,
                               profile == "uniform" ? ConductionProfile::Uniform : ConductionProfile::Logarithmic);
        return 0;
    }
    if (command == "physical-annulus" && (argc == 2 || argc == 3))
    {
        Index cap{AxisymmetricSteadyViscousSolver::maximum_iterations};
        if (argc == 3)
        {
            const std::string_view text{argv[2]};
            const auto [end, error]{std::from_chars(text.data(), text.data() + text.size(), cap)};
            require(error == std::errc{} && end == text.data() + text.size() && cap > 0,
                    "Invalid physical annulus iteration cap.");
        }
        physical_annulus(cap);
        return 0;
    }
    if (command == "sparse-controls" && argc == 2)
    {
        sparse_controls();
        return 0;
    }
    if ((command == "sparse-compare" || command == "sparse-only" || command == "sparse-factors") && argc == 4)
    {
        const auto side{sparse_size(argv[2])};
        const auto comparison{command == "sparse-compare"   ? SparseComparison::Dense
                              : command == "sparse-factors" ? SparseComparison::Factorization
                                                            : SparseComparison::SparseOnly};
        require(comparison != SparseComparison::Dense || side <= 12, "Guarded dense comparisons end at 144 cells.");
        const std::string_view transport{argv[3]};
        sparse_benchmark(side, transport == "constant" ? Material::Historical : variable_material(transport),
                         comparison);
        return 0;
    }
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
