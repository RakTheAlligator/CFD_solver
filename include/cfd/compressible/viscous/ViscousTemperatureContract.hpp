#pragma once

#include <cstdint>
#include <string_view>

namespace cfd
{

/// Admissibility of reconstructed temperatures during viscous assembly.
enum class ViscousTemperatureContract : std::uint8_t
{
    PositiveTrace,
    ConstantTransport ///< Experimental. Interior and insulated fluxes do not consume the temperature value.
};

[[nodiscard]] constexpr std::string_view to_string(const ViscousTemperatureContract policy) noexcept
{
    switch (policy)
    {
    case ViscousTemperatureContract::PositiveTrace:
        return "PositiveTrace";
    case ViscousTemperatureContract::ConstantTransport:
        return "ConstantTransport";
    }
    return {};
}

} // namespace cfd
