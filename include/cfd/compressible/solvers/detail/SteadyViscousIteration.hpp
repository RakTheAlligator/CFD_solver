#pragma once

#include "cfd/compressible/solvers/AxisymmetricNavierStokesSolver.hpp"
#include "cfd/compressible/solvers/detail/SteadyViscousSparse.hpp"
#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"

#include <Eigen/LU>

#include <functional>
#include <optional>

namespace cfd::detail::steady_viscous
{

using Clock = std::chrono::steady_clock;
using Rate = std::array<double, 4>;
using Total = std::array<long double, 4>;

inline Rate field_components(const ConservativeState u)
{
    return {u.density, u.momentum_x, u.momentum_r, u.total_energy_density};
}

inline ConservativeState field_state(const Rate &v)
{
    return {v.at(0), v.at(1), v.at(2), v.at(3)};
}

inline double checked_rate(const long double value)
{
    if (!std::isfinite(value) || std::abs(value) > std::numeric_limits<double>::max())
        throw std::range_error("Variable transport rate exceeds the finite double range.");
    return static_cast<double>(value);
}

inline Eigen::Index index(const Index cell, const Index part)
{
    return static_cast<Eigen::Index>(4 * cell + part);
}

inline double seconds(const Clock::time_point start)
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

struct ViscousEvaluation
{
    std::reference_wrapper<const ConservativeField> rate;
    std::span<const double> hoop;
    ViscousNormalFlux boundary;
};

inline ViscousEvaluation fitted_viscosity(AxisymmetricViscousOperator &op, const ConservativeField &u,
                                          const CaloricallyPerfectGas &gas, ViscousBoundarySamples boundary = {})
{
    op.assemble_conservative(u, gas, boundary);
    return {std::cref(op.residual()), op.hoop_sources(), op.boundary_flux()};
}

/// Borrows geometry and the fixed integrated source span for its lifetime.
/// The spatial operator and accepted-state records have separate storage.
class ResidualAssembly
{
  public:
    ResidualAssembly(const AxisymmetricGeometry &geometry, CaloricallyPerfectGas gas,
                     const EulerBoundaryConditions &boundaries, std::span<const EulerIntegralQuantities> sources = {})
        : geometry_(geometry), sources_(sources), total_source_(sum_additional_sources(sources)),
          euler_(geometry.mesh(), gas, boundaries)
    {
    }

    Index assemblies{};
    std::array<RateWork, static_cast<std::size_t>(RateUse::Count)> work{};

  protected:
    AxisymmetricEulerSpatialOperator &convection()
    {
        return euler_;
    }

    [[nodiscard]] std::span<const double> waves() const
    {
        return euler_.wave_sums();
    }

    template <class Fit>
    void assemble(const ConservativeField &u, Evaluation &result, const RateUse use, Fit fitted,
                  EulerSpatialAssemblyTrace *trace = nullptr)
    {
        const MeasureRate timer{work.at(static_cast<std::size_t>(use))};
        ++assemblies;
        if (trace)
            euler_.assemble_traced(u, *trace, sources_);
        else
            euler_.assemble(u, nullptr, sources_);
        const auto v{fitted()};
        result.viscous_linf = 0;
        Total rates{};
        for (Index cell = 0; cell < u.size(); ++cell)
        {
            const auto c{field_components(euler_.residual().state(cell))};
            const auto d{field_components(v.rate.get().state(cell))};
            const auto volume{geometry_.get().cell_volumes()[cell]};
            for (Index k = 0; k < 4; ++k)
            {
                const auto s{static_cast<long double>(c[k]) + d[k]};
                rates[k] += s;
                result.rate(index(cell, k)) = checked_rate(s / volume);
                result.viscous_linf = std::max(result.viscous_linf, std::abs(d[k] / volume));
            }
        }
        const auto e{euler_.boundary_outflow()};
        const auto p{total_source_};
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

  private:
    std::reference_wrapper<const AxisymmetricGeometry> geometry_;
    std::span<const EulerIntegralQuantities> sources_;
    EulerIntegralQuantities total_source_;
    AxisymmetricEulerSpatialOperator euler_;
};

class ConstantResidual : public ResidualAssembly
{
  public:
    ConstantResidual(const AxisymmetricGeometry &geometry, CaloricallyPerfectGas gas,
                     const EulerBoundaryConditions &convective, ConstantMolecularTransport properties,
                     std::span<const ViscousWallPatch> walls, std::span<const EulerIntegralQuantities> sources = {})
        : ResidualAssembly(geometry, gas, convective, sources), gas_(gas),
          viscous_(geometry, properties, {walls, wall_gradient(walls)})
    {
        viscous_.require_compatible_walls(convective);
        if (viscous_.has_open_boundaries())
            convection().prepare_open_traces();
    }

    [[nodiscard]] bool open() const noexcept
    {
        return viscous_.has_open_boundaries();
    }

    void evaluate(const ConservativeField &u, Evaluation &out, const RateUse use,
                  EulerSpatialAssemblyTrace *trace = nullptr)
    {
        assemble(
            u, out, use,
            [&] {
                const auto open{convection().assembly().open_traces()};
                // PressureOutlet extrapolates supersonic states. Such a port
                // would no longer impose the pressure used by this solve.
                for (const auto &points : open)
                    for (const auto &point : points)
                        if (point.available && !(std::abs(point.normal_mach) < 1))
                            throw EulerBoundaryCompatibilityError("Stationary ports must remain subsonic.");
                return fitted_viscosity(viscous_, u, gas_, {{}, {}, open});
            },
            trace);
    }

    auto linearization(const ConservativeField &, Evaluation &, const bool frozen)
    {
        require(!frozen, "Constant viscosity has no coefficient samples.");
        return [this](const ConservativeField &u, Evaluation &out) { evaluate(u, out, RateUse::Difference); };
    }

    /// The caller must assemble the desired field immediately before reading these values.
    [[nodiscard]] std::span<const ViscousNormalFlux> face_fluxes() const
    {
        return viscous_.face_fluxes();
    }

  private:
    CaloricallyPerfectGas gas_;
    AxisymmetricViscousOperator viscous_;
};

inline double constant_base_step(BorrowedMesh mesh, const ConservativeField &initial, CaloricallyPerfectGas gas,
                                 const EulerBoundaryConditions &convective, ConstantMolecularTransport transport,
                                 std::span<const ViscousWallPatch> walls)
{
    AxisymmetricEulerOptions options;
    options.cfl = .3;
    AxisymmetricNavierStokesSolver solver{mesh,   initial, gas, convective, transport, {walls, wall_gradient(walls)},
                                          options};
    return .8 * solver.evaluate_step_limit().combined;
}

class Iterates
{
  public:
    Iterates(CaloricallyPerfectGas gas, const ConservativeField &initial)
        : gas_(gas), fields_{initial, ConservativeField(initial.size())},
          records_{Evaluation(initial.size()), Evaluation(initial.size())}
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

    template <class Residual> void initial(Residual &r)
    {
        r.evaluate(state_now(), records_.at(slot_), RateUse::Initial);
    }

    template <class Residual>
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
    template <class Residual>
    bool attempt_candidate(Residual &r, const Vec &increment, const double scale, const bool check_decrease)
    {
        const auto other{1 - slot_};
        auto &trial{fields_.at(other)};
        try
        {
            for (Index cell = 0; cell < trial.size(); ++cell)
            {
                auto values{field_components(state_now().state(cell))};
                for (Index k = 0; k < 4; ++k)
                    values[k] += scale * increment(index(cell, k));
                const auto u{field_state(values)};
                (void)gas_.evaluate(u);
                trial.set_state(cell, u);
            }
            r.evaluate(trial, records_.at(other), RateUse::Candidate);
        }
        catch (const EulerStateAdmissibilityError &)
        {
            ++rejections;
            return false;
        }
        catch (const EulerBoundaryCompatibilityError &error)
        {
            last_rejection = error.what();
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

    CaloricallyPerfectGas gas_;
    std::array<ConservativeField, 2> fields_;
    std::array<Evaluation, 2> records_;
    Index slot_{};
};

struct LinearWork
{
    double jacobian{}, solve{}, factor{};
    double min_rcond{1}, maximum_linear_defect{};
    Index matrices{}, solves{}, lagged_updates{}, stale_refreshes{}, peak_factor_entries{}, factorizations{};
};

enum class Linearization : std::uint8_t
{
    Complete,
    FrozenTransport
};

enum class MatrixStorage : std::uint8_t
{
    Dense,
    Colored,
    ColoredReuseFactors
};

class ImplicitDirection
{
  public:
    ImplicitDirection(const AxisymmetricGeometry &geometry, std::span<const ViscousWallPatch> walls,
                      const Index maximum_uses = 1, const Linearization mode = Linearization::Complete,
                      const MatrixStorage storage = MatrixStorage::Dense)
        : geometry_(geometry), perturbed_(geometry.mesh().cell_count()), plus_(perturbed_.size()),
          minus_(perturbed_.size()), jacobian_(storage == MatrixStorage::Dense ? index(perturbed_.size(), 0) : 0,
                                               storage == MatrixStorage::Dense ? index(perturbed_.size(), 0) : 0),
          system_(jacobian_.rows(), jacobian_.cols()), maximum_uses_(maximum_uses), uses_(maximum_uses), mode_(mode),
          closed_(!has_ports(walls))
    {
        if (storage != MatrixStorage::Dense)
        {
            require(mode == Linearization::Complete, "The colored direction requires complete transport derivatives.");
            using Reuse = steady_viscous::FactorizationReuse;
            colored_.emplace(geometry, walls,
                             storage == MatrixStorage::ColoredReuseFactors ? Reuse::SameShift : Reuse::None);
        }
    }

    template <class Residual> void linearize(Residual &r, const ConservativeField &u)
    {
        const auto start{Clock::now()};
        const auto evaluate{r.linearization(u, plus_, mode_ == Linearization::FrozenTransport)};
        for (Index cell = 0; cell < u.size(); ++cell)
            perturbed_.set_state(cell, u.state(cell));
        if (colored_)
        {
            auto &jacobian{*colored_};
            for (const auto &group : jacobian.groups())
                for (Index k = 0; k < 4; ++k)
                    difference(u, group, k, evaluate);
            jacobian.accept_trial_values();
        }
        else
            for (Index cell = 0; cell < u.size(); ++cell)
                for (Index k = 0; k < 4; ++k)
                    difference(u, std::span{&cell, 1}, k, evaluate);
        work.jacobian += seconds(start);
        ++work.matrices;
        uses_ = 0;
    }

    template <class Residual> void prepare(Residual &r, const ConservativeField &u)
    {
        if (uses_ == maximum_uses_)
            linearize(r, u);
    }

    template <class Residual> bool refresh_stale_direction(Residual &r, const ConservativeField &u)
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
        if (colored_)
            return colored_->apply(direction);
        return jacobian_ * direction;
    }

    [[nodiscard]] double coefficient(const Eigen::Index row, const Eigen::Index column) const
    {
        return colored_ ? colored_->coefficient(row, column) : jacobian_(row, column);
    }

    [[nodiscard]] const steady_viscous::ColoredJacobian *colored_jacobian() const
    {
        return colored_ ? &*colored_ : nullptr;
    }

    Vec solve(const Evaluation &e, const double dt)
    {
        if (colored_)
        {
            auto result{colored_->solve(e.rate, dt)};
            work.factor += result.factor_seconds;
            work.solve += result.solve_seconds;
            work.maximum_linear_defect = std::max(work.maximum_linear_defect, result.defect);
            work.peak_factor_entries = std::max(work.peak_factor_entries, result.factor_nonzeros);
            work.factorizations += result.factorized;
            ++work.solves;
            return std::move(result.update);
        }
        const auto start{Clock::now()};
        const auto volumes{geometry_.get().cell_volumes()};
        const auto total{std::accumulate(volumes.begin(), volumes.end(), 0.)};
        system_ = -jacobian_;
        system_.diagonal().array() += 1. / dt;
        Vec rhs{e.rate};
        if (closed_)
        {
            system_.row(0).setZero();
            for (Index cell = 0; cell < volumes.size(); ++cell)
                system_(0, index(cell, 0)) = volumes[cell] / total;
            rhs[0] = 0;
        }
        const Eigen::PartialPivLU<Eigen::MatrixXd> lu{system_};
        const auto factored{Clock::now()};
        const auto rcond{lu.rcond()};
        require(rcond > 1e-12 && std::isfinite(rcond), "Singular implicit pseudo-time matrix.");
        const Vec p{lu.solve(rhs)};
        const auto defect{(system_ * p - rhs).cwiseAbs().maxCoeff() / std::max(1., rhs.cwiseAbs().maxCoeff())};
        require(p.allFinite() && defect < 2e-12, "Dense pseudo-time solve failed its residual check.");
        work.min_rcond = std::min(work.min_rcond, rcond);
        work.maximum_linear_defect = std::max(work.maximum_linear_defect, defect);
        work.factor += std::chrono::duration<double>(factored - start).count();
        work.solve += seconds(factored);
        ++work.factorizations;
        ++work.solves;
        return p;
    }

    LinearWork work;

  private:
    static double step(const double value)
    {
        return 1e-5 * std::max(1., std::abs(value));
    }

    template <class Evaluate>
    void difference(const ConservativeField &u, const std::span<const Index> cells, const Index part,
                    const Evaluate &evaluate)
    {
        const auto displace = [&](const double sign) {
            for (const auto cell : cells)
            {
                auto values{field_components(u.state(cell))};
                auto &v{values.at(part)};
                v += sign * step(v);
                perturbed_.set_state(cell, field_state(values));
            }
        };
        displace(1);
        evaluate(perturbed_, plus_);
        displace(-1);
        evaluate(perturbed_, minus_);
        for (const auto cell : cells)
        {
            const auto source{u.state(cell)};
            const auto value{field_components(source).at(part)};
            const auto eps{step(value)};
            const double dx{(value + eps) - (value - eps)};
            if (colored_)
                colored_->set_trial_column(cell, part, plus_.rate, minus_.rate, dx);
            else
                jacobian_.col(index(cell, part)) = (plus_.rate - minus_.rate) / dx;
            perturbed_.set_state(cell, source);
        }
    }

    std::reference_wrapper<const AxisymmetricGeometry> geometry_;
    ConservativeField perturbed_;
    Evaluation plus_, minus_;
    Eigen::MatrixXd jacobian_, system_;
    Index maximum_uses_, uses_;
    Linearization mode_;
    bool closed_;
    std::optional<steady_viscous::ColoredJacobian> colored_;
};

template <class Residual>
void implicit_until(Residual &r, Iterates &u, ImplicitDirection &direction, double &dt, const double tolerance,
                    const Clock::time_point deadline = Clock::time_point::max(),
                    const std::optional<Index> stop_at = std::nullopt)
{
    while (u.evaluation().linf > tolerance)
    {
        if (stop_at && u.accepted >= *stop_at)
            return;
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

} // namespace cfd::detail::steady_viscous
