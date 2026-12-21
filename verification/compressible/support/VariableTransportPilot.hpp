#pragma once

#include "cfd/compressible/viscous/AxisymmetricViscousAssembly.hpp"
#include "cfd/geometry/AxisymmetricGeometry.hpp"
#include "cfd/geometry/AxisymmetricReconstructionGeometry.hpp"
#include "cfd/mesh/Mesh.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string_view>
#include <vector>

namespace cfd::verification::variable_transport
{

using Rate = std::array<double, 4>;
using Total = std::array<long double, 4>;

inline Rate components(const ConservativeState u)
{
    return {u.density, u.momentum_x, u.momentum_r, u.total_energy_density};
}

inline ConservativeState state(const Rate &q)
{
    return {q[0], q[1], q[2], q[3]};
}

inline void require(const bool ok, const std::string_view message)
{
    if (!ok)
        throw std::runtime_error(std::string(message));
}

enum class Site : std::uint8_t
{
    Interior,
    Isothermal,
    Adiabatic,
    Hoop
};

struct Evaluation
{
    Site site;
    Index entity, point;
    std::string_view stage;

    [[nodiscard]] std::string describe(const std::string_view law, const double temperature) const
    {
        constexpr std::array names{"interior face", "isothermal face", "adiabatic face", "hoop cell"};
        std::ostringstream s;
        s << law << " at " << names.at(static_cast<std::size_t>(site)) << ' ' << entity << ", quadrature " << point
          << ", stage " << stage << ", T=" << std::setprecision(17) << temperature;
        return s.str();
    }
};

struct CallStats
{
    std::array<std::size_t, 4> count{};
    double maximum{};
    double minimum{std::numeric_limits<double>::infinity()};
};

class Law
{
  public:
    using Function = double (*)(double);

    static Law fixed(const std::string_view name, const double value)
    {
        if (!std::isfinite(value) || value < 0)
            throw std::invalid_argument("A fixed transport coefficient must be finite and nonnegative.");
        return {name, value, 0, nullptr};
    }

    static Law variable(const std::string_view name, const double low, const double high, const Function evaluate)
    {
        if (!std::isfinite(low) || !std::isfinite(high) || low <= 0 || high < low || !evaluate)
            throw std::invalid_argument("Invalid variable transport law or temperature interval.");
        return {name, low, high, evaluate};
    }

    [[nodiscard]] bool active() const
    {
        return function_ || lower_ > 0;
    }

    [[nodiscard]] double at(const double temperature, const Evaluation &where, CallStats &stats,
                            const double *frozen = nullptr) const
    {
        double value{lower_};
        if (function_)
        {
            if (!std::isfinite(temperature) || temperature <= 0 || temperature < lower_ || temperature > upper_)
                throw ViscousTemperatureError(where.describe(name_, temperature) + " outside law domain");
            if (frozen)
                value = *frozen;
            else
            {
                ++stats.count.at(static_cast<std::size_t>(where.site));
                value = function_(temperature);
            }
            if (!std::isfinite(value) || value <= 0)
                throw std::invalid_argument(where.describe(name_, temperature) + " returned invalid coefficient " +
                                            std::to_string(value));
        }
        stats.maximum = std::max(stats.maximum, value);
        stats.minimum = std::min(stats.minimum, value);
        return value;
    }

  private:
    Law(const std::string_view name, const double lower, const double upper, const Function function)
        : name_(name), lower_(lower), upper_(upper), function_(function)
    {
    }

    std::string_view name_;
    double lower_, upper_;
    Function function_;
};

struct Transport
{
    Law mu, k;
};

struct CoefficientPoint
{
    Site site;
    Index entity, quadrature;
    double temperature, mu, k;
};

using CoefficientSamples = std::vector<CoefficientPoint>;

enum class Freeze : std::uint8_t
{
    Both,
    Viscosity,
    Conductivity
};

struct FrozenCoefficients
{
    std::reference_wrapper<const CoefficientSamples> values;
    Freeze selection{Freeze::Both};
};

struct CoefficientSampling
{
    CoefficientSamples *capture{};
    const FrozenCoefficients *frozen{};
};

inline double checked(const long double value)
{
    if (!std::isfinite(value) || std::abs(value) > std::numeric_limits<double>::max())
        throw std::range_error("Variable transport rate exceeds the finite double range.");
    return static_cast<double>(value);
}

struct IntegratedFlux
{
    long double axial{}, radial{}, work{}, heat{};

    void add(const ViscousNormalFlux &flux, const double w)
    {
        axial += static_cast<long double>(w) * flux.traction.x;
        radial += static_cast<long double>(w) * flux.traction.y;
        work += static_cast<long double>(w) * flux.work;
        heat += static_cast<long double>(w) * flux.heat_out;
    }

    [[nodiscard]] ViscousNormalFlux value() const
    {
        return {{checked(axial), checked(radial)}, checked(work), checked(heat)};
    }

    void scatter(ConservativeField &r, const Index cell, const int sign) const
    {
        const auto old{r.state(cell)};
        r.set_state(cell, {0, checked(old.momentum_x + sign * axial), checked(old.momentum_r + sign * radial),
                           checked(old.total_energy_density + sign * (work - heat))});
    }
};

inline constexpr auto wall_rule{WallNormalGradient::PolynomialMoments};
inline constexpr double cv{2};

/// Historical tensor conductance, including its factor of four on wall faces.
/// This is an empirical scale for the stencil, rather than a spectral bound.
inline std::vector<double> conductance(const AxisymmetricGeometry &geo, const bool momentum)
{
    const auto &mesh{geo.mesh()};
    const AxisymmetricReconstructionGeometry moments(geo);
    const auto centers{moments.volume_centers()};
    std::vector<long double> sums(mesh.cell_count());
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto a{mesh.face_adjacencies()[face]};
        const auto av{geo.face_area_vectors()[face]};
        const auto area{std::hypot(av.x, av.y)};
        const auto p{centers[a.owner]}, q{a.is_boundary() ? mesh.face_centers()[face] : centers[a.neighbor]};
        const auto d{((static_cast<long double>(q.x) - p.x) * av.x + (static_cast<long double>(q.y) - p.y) * av.y) /
                     area};
        require(d > 0 && std::isfinite(d), "The annulus must have positive physical face spacing.");
        const auto g{area / d};
        sums[a.owner] += (a.is_boundary() ? 4 : 1) * g;
        if (!a.is_boundary())
            sums[a.neighbor] += g;
    }
    std::vector<double> result(sums.size());
    for (Index cell = 0; cell < result.size(); ++cell)
    {
        const auto hoop{
            momentum ? static_cast<long double>(geo.cell_radial_source_coefficients()[cell]) / centers[cell].y : 0};
        result[cell] = checked((sums[cell] + hoop) / geo.cell_volumes()[cell]);
    }
    return result;
}

struct StepLimit
{
    double combined, convective, diffusive;
};

/// Frozen, verification-only assembly. Valid output follows a successful call.
class Assembly
{
  public:
    Assembly(const AxisymmetricGeometry &geometry, const std::span<const ViscousWallPatch> patches, Transport laws)
        : geometry_(geometry), laws_(laws), quad_(geometry, detail::EulerFaceRule::GaussTwoPoint),
          gradients_(geometry, PhysicalGradientBasis::Affine), walls_(geometry, quad_, {patches, wall_rule}),
          means_(geometry.mesh().cell_count()), polynomials_(means_.size()),
          scale_(conductance(geometry, laws.mu.active())), residual(means_.size()), faces(geometry.mesh().face_count()),
          hoop(means_.size())
    {
        require(!walls_.has_open(), "The pilot supports closed tensor annuli.");
    }

    [[nodiscard]] const detail::AxisymmetricEulerQuadrature &quadrature() const
    {
        return quad_;
    }

    void fitted(const ConservativeField &u, const CaloricallyPerfectGas &gas, const std::string_view stage,
                const CoefficientSampling sampling = {})
    {
        decode_physical_primitives(u, gas, means_);
        gradients_.fit_into(means_, polynomials_);
        sampled(
            [&](const Index f, const Index j, const Point2 p) {
                const auto a{geometry_.get().mesh().face_adjacencies()[f]};
                if (!a.is_boundary())
                    return PhysicalBoundarySample{gradients_.sample_internal_face(f, p, polynomials_), false};
                return walls_.boundary_sample(f, j, p.y, means_,
                                              gradients_.sample_cell(a.owner, p, polynomials_[a.owner]));
            },
            [&](const Index cell, const Point2 p) { return gradients_.sample_cell(cell, p, polynomials_[cell]); },
            stage, sampling);
    }

    template <class FaceSample, class CellSample>
    void sampled(const FaceSample &face_sample, const CellSample &cell_sample, const std::string_view stage,
                 const CoefficientSampling sampling = {})
    {
        mu_stats = {};
        k_stats = {};
        require(!(sampling.capture && sampling.frozen), "Cannot capture and freeze coefficients in one assembly.");
        if (sampling.capture)
            sampling.capture->clear();
        Index sample{};
        const auto properties_at = [&](const double temperature, const Evaluation &where, const bool heat) {
            const double *mu_value{}, *k_value{};
            if (sampling.frozen)
            {
                const auto &p{sampling.frozen->values.get().at(sample)};
                require(p.site == where.site && p.entity == where.entity && p.quadrature == where.point,
                        "Frozen coefficient sample does not match the quadrature site.");
                if (sampling.frozen->selection != Freeze::Conductivity)
                    mu_value = &p.mu;
                if (sampling.frozen->selection != Freeze::Viscosity)
                    k_value = &p.k;
            }
            const auto mu{laws_.mu.at(temperature, where, mu_stats, mu_value)};
            const auto k{heat ? laws_.k.at(temperature, where, k_stats, k_value) : 0};
            if (sampling.capture)
                sampling.capture->push_back({where.site, where.entity, where.point, temperature, mu, k});
            ++sample;
            return ConstantMolecularTransport{mu, k};
        };
        for (Index cell = 0; cell < hoop.size(); ++cell)
        {
            long double rate{};
            if (laws_.mu.active())
            {
                Index j{};
                for (const auto &[p, w] : quad_.source_points(cell))
                {
                    const auto h{cell_sample(cell, p)};
                    const auto properties{properties_at(h.value.temperature, {Site::Hoop, cell, j++, stage}, false)};
                    rate -= static_cast<long double>(w) * stokes_stress(h.velocity_gradient, properties).hoop_normal;
                }
            }
            hoop[cell] = checked(rate);
            residual.set_state(cell, {0, 0, hoop[cell], 0});
        }

        const auto &mesh{geometry_.get().mesh()};
        IntegratedFlux net{};
        for (Index face = 0; face < faces.size(); ++face)
        {
            const auto a{mesh.face_adjacencies()[face]};
            const auto points{quad_.face_points(face)};
            const auto av{mesh.face_area_vectors()[face]};
            const double length{mesh.face_lengths()[face]};
            const Vector2 normal{av.x / length, av.y / length};
            IntegratedFlux sum{};
            for (Index j = 0; j < points.size(); ++j)
            {
                const auto [p, w]{points[j]};
                const auto [s, insulated]{face_sample(face, j, p)};
                const auto site{!a.is_boundary() ? Site::Interior : (insulated ? Site::Adiabatic : Site::Isothermal)};
                const Evaluation where{site, face, j, stage};
                const auto properties{properties_at(s.value.temperature, where, !insulated)};
                sum.add(project_viscous_flux(
                            stokes_stress(s.velocity_gradient, properties),
                            {s.value.axial_velocity, s.value.radial_velocity},
                            insulated ? Vector2{} : fourier_heat_flux(s.temperature_gradient, properties), normal),
                        w);
            }
            faces[face] = sum.value();
            sum.scatter(residual, a.owner, 1);
            if (a.is_boundary())
                net.add(faces[face], 1);
            else
                sum.scatter(residual, a.neighbor, -1);
        }
        if (sampling.frozen)
            require(sample == sampling.frozen->values.get().size(), "Frozen coefficient sample count mismatch.");
        boundary = net.value();
    }

    [[nodiscard]] StepLimit step_limit(const ConservativeField &u, const std::span<const double> waves,
                                       const double cfl) const
    {
        const auto density{std::ranges::min(u.density())};
        const auto diffusion{std::max(4.L / 3 * mu_stats.maximum, static_cast<long double>(k_stats.maximum) / cv) /
                             density};
        long double convective{}, diffusive{}, combined{};
        for (Index cell = 0; cell < scale_.size(); ++cell)
        {
            const auto c{static_cast<long double>(waves[cell]) / geometry_.get().cell_volumes()[cell]};
            const auto d{diffusion * scale_[cell]};
            convective = std::max(convective, c);
            diffusive = std::max(diffusive, d);
            combined = std::max(combined, c + d);
        }
        return {checked(.85L * cfl / combined), checked(cfl / convective),
                diffusive > 0 ? checked(cfl / diffusive) : std::numeric_limits<double>::infinity()};
    }

  private:
    std::reference_wrapper<const AxisymmetricGeometry> geometry_;
    Transport laws_;
    detail::AxisymmetricEulerQuadrature quad_;
    AxisymmetricPhysicalGradients gradients_;
    AxisymmetricViscousWalls walls_;
    std::vector<PhysicalPrimitives> means_;
    std::vector<PhysicalGradientPolynomial> polynomials_;
    std::vector<double> scale_;

  public:
    ConservativeField residual;
    std::vector<ViscousNormalFlux> faces;
    std::vector<double> hoop;
    ViscousNormalFlux boundary{};
    CallStats mu_stats{}, k_stats{};
};

} // namespace cfd::verification::variable_transport
