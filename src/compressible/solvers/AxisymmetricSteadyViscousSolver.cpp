#include "cfd/compressible/solvers/AxisymmetricSteadyViscousSolver.hpp"

#include "cfd/compressible/solvers/detail/SteadyViscousIteration.hpp"

namespace cfd
{
namespace
{
namespace steady = detail::steady_viscous;

long double integrated_mass(const AxisymmetricGeometry &geometry, const ConservativeField &state)
{
    long double result{};
    for (Index cell = 0; cell < state.size(); ++cell)
        result += static_cast<long double>(geometry.cell_volumes()[cell]) * state.density()[cell];
    return result;
}
} // namespace

struct AxisymmetricSteadyViscousSolver::Workspace
{
    Workspace(BorrowedMesh mesh, const ConservativeField &initial, CaloricallyPerfectGas gas,
              const EulerBoundaryConditions &convective, ConstantMolecularTransport transport,
              std::span<const ViscousWallPatch> walls, std::span<const EulerIntegralQuantities> forcing)
        : geometry(mesh), sources(forcing.begin(), forcing.end()),
          residual(geometry, gas, convective, transport, walls, sources), iterates(gas, initial),
          direction(geometry, walls, 3, steady::Linearization::Complete, steady::MatrixStorage::ColoredReuseFactors),
          sampled(initial.size())
    {
        steady::require(initial.size() == mesh.get().cell_count(), "Invalid stationary initial field cardinality.");
        steady::require(transport.dynamic_viscosity() > 0 && transport.thermal_conductivity() > 0,
                        "The stationary laminar mode requires positive constant transport.");
        using BC = EulerBoundaryConditionType;
        Index inlets{}, outlets{};
        for (Index patch = 0; patch < convective.size(); ++patch)
        {
            const auto &condition{convective.condition(patch)};
            if (condition.type() == BC::TotalConditionsInlet && condition.direction().x == 1 &&
                condition.direction().y == 0)
                ++inlets;
            else if (condition.type() == BC::PressureOutlet)
                ++outlets;
            else
                steady::require(condition.type() == BC::SlipWall, "Unsupported stationary convective boundary.");
        }
        steady::require(inlets == outlets && inlets <= 1, "Stationary flow needs one inlet and one pressure outlet.");
        iterates.initial(residual);
        initial_mass = integrated_mass(geometry, initial);
        dt = 20 * steady::constant_base_step(mesh, initial, gas, convective, transport, walls);
    }

    AxisymmetricGeometry geometry;
    std::vector<EulerIntegralQuantities> sources;
    steady::ConstantResidual residual;
    steady::Iterates iterates;
    steady::ImplicitDirection direction;
    steady::Evaluation sampled;
    long double initial_mass{};
    double dt{};
};

AxisymmetricSteadyViscousSolver::AxisymmetricSteadyViscousSolver(BorrowedMesh mesh, const ConservativeField &initial,
                                                                 CaloricallyPerfectGas gas,
                                                                 const EulerBoundaryConditions &convective,
                                                                 ConstantMolecularTransport transport,
                                                                 std::span<const ViscousWallPatch> walls,
                                                                 std::span<const EulerIntegralQuantities> sources)
    : work_(std::make_unique<Workspace>(mesh, initial, gas, convective, transport, walls, sources))
{
}

AxisymmetricSteadyViscousSolver::~AxisymmetricSteadyViscousSolver() = default;
AxisymmetricSteadyViscousSolver::AxisymmetricSteadyViscousSolver(AxisymmetricSteadyViscousSolver &&) noexcept = default;
AxisymmetricSteadyViscousSolver &AxisymmetricSteadyViscousSolver::operator=(
    AxisymmetricSteadyViscousSolver &&) noexcept = default;

void AxisymmetricSteadyViscousSolver::advance(const double tolerance, const Index iteration_limit)
{
    if (!(tolerance > 0) || !std::isfinite(tolerance) || iteration_limit > maximum_iterations)
        throw std::invalid_argument("Invalid stationary viscous stopping criteria.");
    auto &w{*work_};
    steady::implicit_until(w.residual, w.iterates, w.direction, w.dt, tolerance, steady::Clock::time_point::max(),
                           iteration_limit);
}

const ConservativeField &AxisymmetricSteadyViscousSolver::state() const
{
    return work_->iterates.state_now();
}

SteadyViscousDiagnostics AxisymmetricSteadyViscousSolver::diagnostics() const
{
    const auto &w{*work_};
    const auto &accepted{w.iterates.evaluation()};
    const auto drift{std::abs(integrated_mass(w.geometry, state()) - w.initial_mass) / w.initial_mass};
    return {w.iterates.accepted,
            w.iterates.rejections,
            accepted.linf,
            accepted.closure,
            drift,
            accepted.integrated_rate,
            accepted.boundary_and_source_rate};
}

std::array<double, 4> AxisymmetricSteadyViscousSolver::normalized_rate(const Index cell) const
{
    if (cell >= state().size())
        throw std::out_of_range("Invalid stationary viscous residual cell.");
    const auto &rate{work_->iterates.evaluation().rate};
    return {rate[steady::index(cell, 0)], rate[steady::index(cell, 1)], rate[steady::index(cell, 2)],
            rate[steady::index(cell, 3)]};
}

bool AxisymmetricSteadyViscousSolver::has_open_boundaries() const
{
    return work_->residual.open();
}

std::span<const ViscousNormalFlux> AxisymmetricSteadyViscousSolver::accepted_face_fluxes(
    const std::span<EulerIntegralQuantities> convection)
{
    auto &w{*work_};
    if (convection.empty())
        w.residual.evaluate(state(), w.sampled, steady::RateUse::Initial);
    else
    {
        steady::require(convection.size() == w.geometry.mesh().face_count(), "Invalid stationary flux export size.");
        detail::EulerSpatialAssemblyTrace trace{convection.size(), state().size()};
        w.residual.evaluate(state(), w.sampled, steady::RateUse::Initial, &trace);
        std::ranges::copy(trace.face_fluxes(), convection.begin());
    }
    return w.residual.face_fluxes();
}

} // namespace cfd
