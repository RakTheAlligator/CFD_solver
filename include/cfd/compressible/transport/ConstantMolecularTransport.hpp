#pragma once

#include <optional>

namespace cfd
{

/// State-independent molecular transport for the laminar compressible model.
/// The coefficients may vanish independently for sub-operator verification.
class ConstantMolecularTransport
{
  public:
    /// @throws std::invalid_argument Unless both coefficients are finite and nonnegative.
    ConstantMolecularTransport(double dynamic_viscosity, double thermal_conductivity);

    /// Dynamic viscosity [Pa*s].
    [[nodiscard]] double dynamic_viscosity() const noexcept
    {
        return dynamic_viscosity_;
    }

    /// Thermal conductivity [W/(m*K)].
    [[nodiscard]] double thermal_conductivity() const noexcept
    {
        return thermal_conductivity_;
    }

    /// mu/rho [m^2/s]. Density [kg/m^3] must be finite and positive.
    /// @throws std::invalid_argument For invalid density.
    /// @throws std::range_error For an unrepresentable positive result.
    [[nodiscard]] double kinematic_viscosity(double density) const;

    /// k/(rho*c_p) [m^2/s], where c_p is supplied in [J/(kg*K)].
    /// @throws std::invalid_argument Unless rho and c_p are finite and positive.
    /// @throws std::range_error For an unrepresentable positive result.
    [[nodiscard]] double thermal_diffusivity(double density, double specific_heat_at_constant_pressure) const;

    /// mu*c_p/k [dimensionless]. An empty result denotes zero conductivity.
    /// @throws std::invalid_argument Unless c_p is finite and positive.
    /// @throws std::range_error For an unrepresentable positive result.
    [[nodiscard]] std::optional<double> prandtl_number(double specific_heat_at_constant_pressure) const;

  private:
    double dynamic_viscosity_;
    double thermal_conductivity_;
};

} // namespace cfd
