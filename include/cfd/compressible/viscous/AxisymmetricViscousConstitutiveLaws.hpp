#pragma once

#include "cfd/math/Vector2.hpp"

namespace cfd
{

class ConstantMolecularTransport;

/// Physical x and r derivatives [1/s], including the regular hoop strain.
struct AxisymmetricVelocityDerivatives
{
    Vector2 axial;
    Vector2 radial;
    double radial_velocity_over_radius{};
};

struct AxisymmetricViscousStress
{
    double axial_normal{};  ///< tau_xx [Pa].
    double radial_normal{}; ///< tau_rr [Pa].
    double hoop_normal{};   ///< tau_theta_theta [Pa].
    double axial_radial{};  ///< tau_xr = tau_rx [Pa].
};

/// Stokes hypothesis, zero swirl. Input includes the regular u_r/r at r=0.
[[nodiscard]] AxisymmetricViscousStress stokes_stress(const AxisymmetricVelocityDerivatives &velocity,
                                                      const ConstantMolecularTransport &transport);

/// Local tau:grad(u) [W/m^3], evaluated as a sum of deviatoric squares.
[[nodiscard]] double viscous_dissipation(const AxisymmetricVelocityDerivatives &velocity,
                                         const ConstantMolecularTransport &transport);

/// Physical heat flux [W/m^2], directed from hot to cold.
[[nodiscard]] Vector2 fourier_heat_flux(Vector2 temperature_gradient, const ConstantMolecularTransport &transport);

} // namespace cfd
