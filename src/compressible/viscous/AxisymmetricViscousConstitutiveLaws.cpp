#include "cfd/compressible/viscous/AxisymmetricViscousConstitutiveLaws.hpp"

#include "cfd/compressible/transport/ConstantMolecularTransport.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace cfd
{
namespace
{

struct DeviatoricRates
{
    long double axial, radial, hoop, shear;
};

DeviatoricRates deviatoric_rates(const AxisymmetricVelocityDerivatives &u)
{
    if (!std::isfinite(u.axial.x) || !std::isfinite(u.axial.y) || !std::isfinite(u.radial.x) ||
        !std::isfinite(u.radial.y) || !std::isfinite(u.radial_velocity_over_radius))
        throw std::invalid_argument("Axisymmetric velocity derivatives must be finite.");
    const long double x{u.axial.x}, r{u.radial.y}, hoop{u.radial_velocity_over_radius};
    const long double mean{(x + r + hoop) / 3.0L};
    return {x - mean, r - mean, hoop - mean, static_cast<long double>(u.axial.y) + u.radial.x};
}

double constitutive_value(const long double value)
{
    if (!std::isfinite(value) || std::abs(value) > std::numeric_limits<double>::max())
        throw std::range_error("Viscous constitutive result exceeds the finite double range.");
    const auto result{static_cast<double>(value)};
    if (value != 0.0L && result == 0.0)
        throw std::range_error("Viscous constitutive result underflows to zero.");
    return result;
}

} // namespace

AxisymmetricViscousStress stokes_stress(const AxisymmetricVelocityDerivatives &velocity,
                                        const ConstantMolecularTransport &transport)
{
    const auto rate{deviatoric_rates(velocity)};
    const long double mu{transport.dynamic_viscosity()};
    if (mu == 0.0L)
        return {};
    return {constitutive_value(2 * mu * rate.axial), constitutive_value(2 * mu * rate.radial),
            constitutive_value(2 * mu * rate.hoop), constitutive_value(mu * rate.shear)};
}

double viscous_dissipation(const AxisymmetricVelocityDerivatives &velocity, const ConstantMolecularTransport &transport)
{
    const auto rate{deviatoric_rates(velocity)};
    const long double mu{transport.dynamic_viscosity()};
    if (mu == 0.0L)
        return 0.0;
    return constitutive_value(2 * mu * (rate.axial * rate.axial + rate.radial * rate.radial + rate.hoop * rate.hoop) +
                              mu * rate.shear * rate.shear);
}

Vector2 fourier_heat_flux(const Vector2 temperature_gradient, const ConstantMolecularTransport &transport)
{
    if (!std::isfinite(temperature_gradient.x) || !std::isfinite(temperature_gradient.y))
        throw std::invalid_argument("Temperature derivatives must be finite.");
    const long double minus_k{-static_cast<long double>(transport.thermal_conductivity())};
    if (minus_k == 0.0L)
        return {};
    return {constitutive_value(minus_k * temperature_gradient.x), constitutive_value(minus_k * temperature_gradient.y)};
}

} // namespace cfd
