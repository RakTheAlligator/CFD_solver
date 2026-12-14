#pragma once

#include "EulerAllMachReference.hpp"
#include "EulerTube.hpp"
#include "cfd/compressible/boundary/EulerCharacteristicBoundaryFlux.hpp"
#include "cfd/compressible/boundary/EulerFarfieldBoundaryFlux.hpp"
#include "cfd/compressible/boundary/EulerSlipWallFlux.hpp"
#include "cfd/compressible/limiters/detail/AxisymmetricEulerLimiter.hpp"
#include "cfd/compressible/positivity/detail/AxisymmetricEulerPositivity.hpp"
#include "cfd/compressible/reconstruction/detail/AxisymmetricEulerQuadrature.hpp"
#include "cfd/geometry/AxisymmetricGeometry.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <optional>
#include <span>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace cfd::verification::all_mach
{
using detail::AxisymmetricEulerLimiter;
using detail::AxisymmetricEulerPositivity;
using detail::AxisymmetricEulerQuadrature;
using detail::EulerFaceRule;
using detail::WeightedEulerPoint;
using Boundary = EulerBoundaryConditionType;

enum class Fixture : std::uint8_t
{
    Shear,
    Closed,
    Farfield,
    Characteristic
};

inline Fixture fixture(const std::string_view name)
{
    if (name == "shear")
        return Fixture::Shear;
    if (name == "closed")
        return Fixture::Closed;
    if (name == "farfield")
        return Fixture::Farfield;
    if (name == "characteristic")
        return Fixture::Characteristic;
    throw std::invalid_argument("Expected shear, closed, farfield or characteristic.");
}

inline Profile profile_for(const Fixture kind, const double mach)
{
    return {kind == Fixture::Shear, mach, kind == Fixture::Characteristic ? .6L * mach : 0.0L};
}

inline EulerBoundaryConditions boundaries(const Fixture kind, const Profile &profile, const CaloricallyPerfectGas &gas)
{
    if (kind == Fixture::Shear)
        return euler_tube_conditions();
    if (kind == Fixture::Closed)
        return {4, {Boundary::Axis, Boundary::SlipWall, Boundary::SlipWall, Boundary::SlipWall}};
    if (kind == Fixture::Farfield)
    {
        const auto exterior{EulerBoundaryCondition::farfield({1, 0, 0, static_cast<double>(thermal_pressure)})};
        return {4, {Boundary::Axis, Boundary::SlipWall, exterior, exterior}};
    }
    const auto p{static_cast<double>(thermal_pressure)};
    const auto u{static_cast<double>(profile.axial_offset)};
    const double factor{1 + .5 * (gas.gamma() - 1) * u * u}; // a0=1
    return {4,
            {Boundary::Axis, Boundary::SlipWall,
             EulerBoundaryCondition::total_conditions_inlet(p * std::pow(factor, gas.gamma() / (gas.gamma() - 1)),
                                                            factor * p / gas.gas_constant(), {1, 0}),
             EulerBoundaryCondition::pressure_outlet(p)}};
}

inline Values values(const EulerFlux f)
{
    return {f.mass, f.momentum_x, f.momentum_r, f.energy};
}

inline Values values(const EulerIntegralQuantities f)
{
    return {f.mass, f.momentum_x, f.momentum_r, f.energy};
}

inline Values values(const ConservativeState &u)
{
    return {u.density, u.momentum_x, u.momentum_r, u.total_energy_density};
}

inline Values subtract(Values a, const Values &b)
{
    for (Index k = 0; k < a.size(); ++k)
        a.at(k) -= b.at(k);
    return a;
}

inline void add_weighted(Values &output, const Values &sample, const long double weight)
{
    for (Index k = 0; k < output.size(); ++k)
        output.at(k) += weight * sample.at(k);
}

inline Vector2 normal_at(const Mesh &mesh, const Index face)
{
    const auto area{mesh.face_area_vectors()[face]};
    const auto length{mesh.face_lengths()[face]};
    return {area.x / length, area.y / length};
}

inline long double normal_speed(const PrimitiveState &u, const Vector2 n)
{
    return static_cast<long double>(u.velocity_x) * n.x + static_cast<long double>(u.velocity_r) * n.y;
}

inline PrimitiveState point_primitive(const Sample &point)
{
    return {1, static_cast<double>(point.u), static_cast<double>(point.v), static_cast<double>(point.p)};
}

inline EulerFlux traction(const double pressure, const Vector2 n)
{
    return {0, pressure * n.x, pressure * n.y, 0};
}

inline Values analytical_flux(const Sample &q, const Vector2 n)
{
    const long double un{q.u * n.x + q.v * n.y};
    return {un, q.u * un + q.p * n.x, q.v * un + q.p * n.y, (conservative(q).at(3) + q.p) * un};
}

enum class Wall : std::uint8_t
{
    Historical,
    ProjectedTrace,
    TracePressure,
    ExactTrace
};

inline ConservativeState tangent_state(const PrimitiveState &p, const Vector2 n, const CaloricallyPerfectGas &gas)
{
    const auto tangent{-static_cast<long double>(p.velocity_x) * n.y + static_cast<long double>(p.velocity_r) * n.x};
    return gas.to_conservative(
        {p.density, static_cast<double>(-tangent * n.y), static_cast<double>(tangent * n.x), p.pressure});
}

inline EulerFlux wall_flux(const Wall mode, const ConservativeState &inside, const Vector2 n,
                           const CaloricallyPerfectGas &gas)
{
    if (mode == Wall::Historical || mode == Wall::ExactTrace)
        return compute_euler_slip_wall_flux(inside, n, gas).flux;
    const auto p{gas.evaluate(inside).primitive};
    if (mode == Wall::TracePressure)
        return traction(p.pressure, n);
    return compute_euler_slip_wall_flux(tangent_state(p, n, gas), n, gas).flux;
}

struct BoundarySample
{
    EulerFlux flux;
    long double pressure{}, normal{}, tangent{}, wave{};
};

inline BoundarySample historical_sample(const ConservativeState &inside, const Vector2 n,
                                        const EulerBoundaryCondition &bc, const CaloricallyPerfectGas &gas)
{
    if (bc.type() == Boundary::SlipWall)
    {
        const auto result{compute_euler_slip_wall_flux(inside, n, gas)};
        const auto p{gas.evaluate(inside).primitive};
        return {result.flux, result.wall_pressure, 0, -p.velocity_x * n.y + p.velocity_r * n.x,
                result.maximum_wave_speed};
    }
    ConservativeState state{inside};
    EulerFlux flux;
    double wave{};
    if (bc.type() == Boundary::Farfield)
    {
        const auto result{compute_euler_farfield_boundary_flux(inside, n, bc, gas)};
        state = result.boundary_state;
        flux = result.flux;
        wave = result.maximum_wave_speed;
    }
    else if (bc.type() == Boundary::Transmissive)
    {
        const auto result{compute_rusanov_flux(inside, inside, n, gas)};
        flux = result.flux;
        wave = result.maximum_wave_speed;
    }
    else
    {
        const auto result{compute_euler_characteristic_boundary_flux(inside, n, bc, gas)};
        state = result.boundary_state;
        flux = result.flux;
        wave = result.maximum_wave_speed;
    }
    const auto p{gas.evaluate(state).primitive};
    return {flux, p.pressure, normal_speed(p, n), -p.velocity_x * n.y + p.velocity_r * n.x, wave};
}

/// Replay the public fit, limiter and contraction on verification-owned
/// coefficients. Compare the final trace flux with the production face ledger.
class Samples
{
  public:
    Samples(const AxisymmetricGeometry &geometry, const bool parity, const bool limit, const bool contract = false)
        : geometry_(geometry), quadrature_(geometry, EulerFaceRule::GaussTwoPoint), contract_(limit || contract)
    {
        if (!parity)
            return;
        const auto count{geometry.mesh().cell_count()};
        fit_.emplace(geometry, EulerAxisReconstruction::PolynomialParity);
        final_.resize(count);
        if (limit)
        {
            limiter_.emplace(geometry, *fit_, quadrature_,
                             EulerReconstructionLimiterOptions{.method = ReconstructionLimiter::NishikawaR3});
            raw_.resize(count);
            limited_data_.resize(count);
        }
    }

    EulerPositivityDiagnostics prepare(const ConservativeField &field)
    {
        if (!fit_)
            return {};
        fit_->compute_gradients(field, final_);
        if (limiter_)
        {
            std::ranges::copy(final_, raw_.begin());
            limiter_->apply(field, final_);
            std::ranges::copy(final_, limited_data_.begin());
        }
        return contract_ ? AxisymmetricEulerPositivity::apply(geometry_.get().mesh(), *fit_, quadrature_, field, final_)
                         : EulerPositivityDiagnostics{};
    }

    [[nodiscard]] ConservativeState evaluate(const ConservativeField &field, const Index cell, const Point2 point) const
    {
        const auto mean{field.state(cell)};
        return fit_ ? fit_->evaluate(cell, mean, final_.at(cell), point) : mean;
    }

    [[nodiscard]] std::array<ConservativeState, 4> stages(const ConservativeField &field, const Index cell,
                                                          const Point2 point) const
    {
        const auto mean{field.state(cell)}, accepted{evaluate(field, cell, point)};
        if (!fit_ || !limiter_)
            return {mean, accepted, accepted, accepted};
        return {mean, fit_->evaluate(cell, mean, raw_.at(cell), point),
                fit_->evaluate(cell, mean, limited_data_.at(cell), point), accepted};
    }

    [[nodiscard]] std::span<const WeightedEulerPoint> face(const Index index, const double area,
                                                           WeightedEulerPoint &mid) const
    {
        if (fit_)
            return quadrature_.face_points(index);
        mid = {geometry_.get().mesh().face_centers()[index], area};
        return std::span<const WeightedEulerPoint>{&mid, 1};
    }

    [[nodiscard]] std::span<const WeightedEulerPoint> source(const Index cell, WeightedEulerPoint &mid) const
    {
        if (fit_)
            return quadrature_.source_points(cell);
        mid = {geometry_.get().mesh().cell_centers()[cell], geometry_.get().cell_radial_source_coefficients()[cell]};
        return std::span<const WeightedEulerPoint>{&mid, 1};
    }

  private:
    std::reference_wrapper<const AxisymmetricGeometry> geometry_;
    AxisymmetricEulerQuadrature quadrature_;
    bool contract_{};
    std::optional<AxisymmetricEulerReconstruction> fit_;
    std::optional<AxisymmetricEulerLimiter> limiter_;
    std::vector<ConservativeGradient> final_, raw_, limited_data_;
};

} // namespace cfd::verification::all_mach
