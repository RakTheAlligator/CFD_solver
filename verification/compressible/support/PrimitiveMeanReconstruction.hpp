#pragma once

#include "../../common/AxisymmetricCellQuadrature.hpp"
#include "cfd/compressible/reconstruction/AxisymmetricEulerReconstruction.hpp"
#include "cfd/compressible/state/CaloricallyPerfectGas.hpp"
#include "cfd/compressible/viscous/AxisymmetricPhysicalGradients.hpp"
#include "cfd/geometry/AxisymmetricGeometry.hpp"

#include <algorithm>
#include <limits>
#include <string_view>

namespace cfd::verification::primitive_mean
{

enum class Method : std::uint8_t
{
    Historical,
    Moments,
    ConservativeQuadrature,
    PrimitiveMoments
};

inline constexpr std::array methods{Method::Historical, Method::Moments, Method::ConservativeQuadrature,
                                    Method::PrimitiveMoments};

inline std::string_view name(const Method method)
{
    switch (method)
    {
    case Method::Historical:
        return "H";
    case Method::Moments:
        return "A";
    case Method::ConservativeQuadrature:
        return "B";
    case Method::PrimitiveMoments:
        return "C";
    }
    throw std::logic_error("Unknown primitive mean method.");
}

struct Covariance
{
    double xx{}, xr{}, rr{};

    [[nodiscard]] double product(const Vector2 a, const Vector2 b) const noexcept
    {
        return a.x * (xx * b.x + xr * b.y) + a.y * (xr * b.x + rr * b.y);
    }
};

inline Covariance cell_covariance(const Mesh &mesh, const Index cell, const Point2 center)
{
    const auto c{integrate_axisymmetric_cell<3>(mesh, cell, [&](const long double x, const long double r) {
                     const long double dx{x - center.x}, dr{r - center.y};
                     return std::array{dx * dx, dx * dr, dr * dr};
                 }).volume_average()};
    return {static_cast<double>(c[0]), static_cast<double>(c[1]), static_cast<double>(c[2])};
}

inline PhysicalPrimitives decode(const CaloricallyPerfectGas &gas, const ConservativeState u)
{
    const auto w{gas.evaluate(u)};
    return {w.primitive.velocity_x, w.primitive.velocity_r, w.thermodynamics.temperature};
}

struct Derivatives
{
    Vector2 density, axial, radial, temperature;
};

inline Derivatives chain_rule(const ConservativeState u, const ConservativeGradient g, const PhysicalPrimitives w,
                              const double cv)
{
    const double e{cv * w.temperature +
                   (w.axial_velocity * w.axial_velocity + w.radial_velocity * w.radial_velocity) / 2};
    const auto directional = [&](const ConservativeState d) {
        const double ux{(d.momentum_x - w.axial_velocity * d.density) / u.density};
        const double ur{(d.momentum_r - w.radial_velocity * d.density) / u.density};
        const double t{
            ((d.total_energy_density - e * d.density) / u.density - w.axial_velocity * ux - w.radial_velocity * ur) /
            cv};
        return std::array{ux, ur, t};
    };
    const auto x{directional(g.dx)}, r{directional(g.dr)};
    return {{g.dx.density, g.dr.density}, {x[0], r[0]}, {x[1], r[1]}, {x[2], r[2]}};
}

inline PhysicalPrimitives subtract_bias(const ConservativeState u, PhysicalPrimitives w, const Derivatives d,
                                        const Covariance m, const double cv)
{
    w.axial_velocity -= m.product(d.density, d.axial) / u.density;
    w.radial_velocity -= m.product(d.density, d.radial) / u.density;
    w.temperature -= m.product(d.density, d.temperature) / u.density +
                     (m.product(d.axial, d.axial) + m.product(d.radial, d.radial)) / (2 * cv);
    return w;
}

inline void require_admissible_mean(const PhysicalPrimitives w)
{
    if (!std::isfinite(w.axial_velocity) || !std::isfinite(w.radial_velocity) || !std::isfinite(w.temperature) ||
        !(w.temperature > 0))
        throw EulerStateAdmissibilityError("Inadmissible experimental primitive mean.");
}

/// Verification-only preprocessing. H does not construct this workspace. The three
/// experiments share one conservative fit and feed the same downstream physical WLS.
class Reconstruction
{
  public:
    Reconstruction(const AxisymmetricGeometry &geometry, const CaloricallyPerfectGas gas, const bool parity)
        : mesh_(geometry.mesh()), gas_(gas), parity_(parity), cv_(gas.specific_heat_capacities().at_constant_volume),
          fit_(geometry, parity ? EulerAxisReconstruction::PolynomialParity : EulerAxisReconstruction::Unconstrained),
          covariance_(mesh_.get().cell_count()), slopes_(covariance_.size())
    {
        for (Index cell = 0; cell < covariance_.size(); ++cell)
            covariance_[cell] = cell_covariance(mesh_.get(), cell, centers()[cell]);
    }

    [[nodiscard]] std::span<const Point2> centers() const noexcept
    {
        return fit_.geometry().volume_centers();
    }

    void fit(const ConservativeField &state)
    {
        fit_.compute_gradients(state, slopes_);
    }

    [[nodiscard]] PhysicalGradientSample point_sample(const Index cell, const ConservativeState mean,
                                                      const Point2 p) const
    {
        const auto u{point_state(cell, mean, p)};
        const auto q{decode(gas_, u)};
        const auto d{chain_rule(u, fit_.point_gradient(cell, mean, slopes_.at(cell), p), q, cv_)};
        return {q, {d.axial, d.radial, p.y == 0 ? d.radial.y : q.radial_velocity / p.y}, d.temperature};
    }

    /// The caller validates the accepted conservative means through the gas closure.
    /// No fallback is applied. Reject the trial if the prescribed controls fail.
    void convert(const Method method, const ConservativeField &state, std::span<PhysicalPrimitives> result) const
    {
        if (result.size() != slopes_.size() || state.size() != slopes_.size())
            throw std::invalid_argument("Primitive conversion requires matching cell cardinalities.");
        for (Index cell = 0; cell < state.size(); ++cell)
        {
            const auto u{state.state(cell)};
            const auto w{decode(gas_, u)};
            switch (method)
            {
            case Method::Historical:
                result[cell] = w;
                break;
            case Method::Moments: {
                const auto d{chain_rule(u, fit_.point_gradient(cell, u, slopes_[cell], centers()[cell]), w, cv_)};
                result[cell] = subtract_bias(u, w, d, covariance_[cell], cv_);
                break;
            }
            case Method::ConservativeQuadrature:
                result[cell] = quadrature_mean(cell, u);
                break;
            case Method::PrimitiveMoments:
                result[cell] = matched_mean(cell, u);
                break;
            }
            require_admissible_mean(result[cell]);
        }
    }

    [[nodiscard]] std::size_t extra_bytes() const noexcept
    {
        return covariance_.capacity() * sizeof(Covariance) + slopes_.capacity() * sizeof(ConservativeGradient);
    }

  private:
    [[nodiscard]] ConservativeState point_state(const Index cell, const ConservativeState mean, const Point2 p) const
    {
        return fit_.evaluate(cell, mean, slopes_.at(cell), p);
    }

    [[nodiscard]] PhysicalPrimitives quadrature_mean(const Index cell, const ConservativeState mean) const
    {
        const auto w{integrate_axisymmetric_cell<3>(mesh_.get(), cell, [&](const long double x, const long double r) {
                         const auto q{
                             decode(gas_, point_state(cell, mean, {static_cast<double>(x), static_cast<double>(r)}))};
                         return std::array<long double, 3>{q.axial_velocity, q.radial_velocity, q.temperature};
                     }).volume_average()};
        return {static_cast<double>(w[0]), static_cast<double>(w[1]), static_cast<double>(w[2])};
    }

    [[nodiscard]] PhysicalPrimitives matched_mean(const Index cell, const ConservativeState mean) const
    {
        const auto center{centers()[cell]};
        const auto u{point_state(cell, mean, center)};
        const auto w{decode(gas_, u)};
        const auto d{chain_rule(u, fit_.point_gradient(cell, mean, slopes_.at(cell), center), w, cv_)};
        const double scale{parity_ ? 2 * center.y : 1};
        const double radial_ratio{parity_ ? w.radial_velocity / center.y : 0};
        const double radial_factor{parity_ ? center.y : 1};

        // Fix the slopes in the physical parity basis, then solve the two mean
        // momentum constraints followed by the mean total energy constraint.
        enum class Moment : std::uint8_t
        {
            RhoFx,
            RhoFr,
            RhoB,
            RhoF2,
            RhoBFr,
            RhoB2,
            RhoFt,
            Fx,
            Fr,
            B,
            Ft,
            Count
        };

        long double minimum_ft{std::numeric_limits<long double>::infinity()};
        const auto moments{
            integrate_axisymmetric_cell<static_cast<std::size_t>(
                Moment::Count)>(mesh_.get(), cell, [&](const long double x, const long double r) {
                const auto q{point_state(cell, mean, {static_cast<double>(x), static_cast<double>(r)})};
                const long double density{q.density};
                if (!(density > 0))
                    throw EulerStateAdmissibilityError("Inadmissible density in the matched primitive polynomial.");
                const long double dx{x - center.x}, ds{parity_ ? (r - center.y) * (r + center.y) : r - center.y};
                const long double b{parity_ ? r : 1};
                const long double fx{d.axial.x * dx + d.axial.y / scale * ds};
                const long double fr{b * (d.radial.x * dx + (d.radial.y - radial_ratio) / scale * ds) / radial_factor};
                const long double ft{d.temperature.x * dx + d.temperature.y / scale * ds};
                minimum_ft = std::min(minimum_ft, ft);
                return std::array{density * fx,
                                  density * fr,
                                  density * b,
                                  density * (fx * fx + fr * fr),
                                  density * b * fr,
                                  density * b * b,
                                  density * ft,
                                  fx,
                                  fr,
                                  b,
                                  ft};
            }).volume_average()};
        const auto get = [&](const Moment m) { return moments.at(static_cast<std::size_t>(m)); };
        const long double rho{mean.density};
        const long double c_x{(mean.momentum_x - get(Moment::RhoFx)) / rho};
        const long double c_r{(mean.momentum_r - get(Moment::RhoFr)) / get(Moment::RhoB)};
        const long double kinetic{(rho * c_x * c_x + 2 * c_x * get(Moment::RhoFx) + get(Moment::RhoF2) +
                                   2 * c_r * get(Moment::RhoBFr) + c_r * c_r * get(Moment::RhoB2)) /
                                  2};
        const long double c_t{((mean.total_energy_density - kinetic) / cv_ - get(Moment::RhoFt)) / rho};
        if (!(c_t + minimum_ft > 0))
            throw EulerStateAdmissibilityError("Inadmissible temperature in the matched primitive polynomial.");
        return {static_cast<double>(c_x + get(Moment::Fx)), static_cast<double>(c_r * get(Moment::B) + get(Moment::Fr)),
                static_cast<double>(c_t + get(Moment::Ft))};
    }

    BorrowedMesh mesh_;
    CaloricallyPerfectGas gas_;
    bool parity_;
    double cv_;
    AxisymmetricEulerReconstruction fit_;
    std::vector<Covariance> covariance_;
    std::vector<ConservativeGradient> slopes_;
};

} // namespace cfd::verification::primitive_mean
