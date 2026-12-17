#include "cfd/compressible/transport/ConstantMolecularTransport.hpp"

#include "../detail/PositiveProductRatio.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace cfd
{
namespace
{

void require_positive(const double value, const char *name)
{
    if (!std::isfinite(value) || !(value > 0.0))
        throw std::invalid_argument(std::string{"Molecular transport: "} + name +
                                    " must be finite and strictly positive.");
}

double checked_positive(const long double value, const char *name)
{
    if (!std::isfinite(value) || value > std::numeric_limits<double>::max())
        throw std::range_error(std::string{"Molecular transport: "} + name + " exceeds the finite double range.");
    const auto result{static_cast<double>(value)};
    if (!(result > 0.0))
        throw std::range_error(std::string{"Molecular transport: "} + name + " underflows to zero.");
    return result;
}

} // namespace

ConstantMolecularTransport::ConstantMolecularTransport(const double dynamic_viscosity,
                                                       const double thermal_conductivity)
    : dynamic_viscosity_(dynamic_viscosity), thermal_conductivity_(thermal_conductivity)
{
    if (!std::isfinite(dynamic_viscosity) || dynamic_viscosity < 0.0 || !std::isfinite(thermal_conductivity) ||
        thermal_conductivity < 0.0)
        throw std::invalid_argument("Molecular transport requires finite nonnegative viscosity and conductivity.");
}

double ConstantMolecularTransport::kinematic_viscosity(const double density) const
{
    require_positive(density, "density");
    if (dynamic_viscosity_ == 0.0)
        return 0.0;
    return checked_positive(static_cast<long double>(dynamic_viscosity_) / density, "kinematic viscosity");
}

double ConstantMolecularTransport::thermal_diffusivity(const double density,
                                                       const double specific_heat_at_constant_pressure) const
{
    require_positive(density, "density");
    require_positive(specific_heat_at_constant_pressure, "specific heat at constant pressure");
    if (thermal_conductivity_ == 0.0)
        return 0.0;
    return checked_positive(
        detail::positive_product_ratio(thermal_conductivity_, 1.0L, density, specific_heat_at_constant_pressure),
        "thermal diffusivity");
}

std::optional<double> ConstantMolecularTransport::prandtl_number(const double specific_heat_at_constant_pressure) const
{
    require_positive(specific_heat_at_constant_pressure, "specific heat at constant pressure");
    if (thermal_conductivity_ == 0.0)
        return std::nullopt;
    if (dynamic_viscosity_ == 0.0)
        return 0.0;
    return checked_positive(detail::positive_product_ratio(dynamic_viscosity_, specific_heat_at_constant_pressure,
                                                           thermal_conductivity_, 1.0L),
                            "Prandtl number");
}

} // namespace cfd
