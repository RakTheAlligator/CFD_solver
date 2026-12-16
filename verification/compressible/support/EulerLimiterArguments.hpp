#pragma once

#include "cfd/compressible/fluxes/EulerFlux.hpp"
#include "cfd/compressible/positivity/EulerPositivity.hpp"
#include "cfd/compressible/reconstruction/AxisymmetricEulerReconstruction.hpp"
#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>

namespace cfd::verification
{

inline std::string_view euler_limiter_bounds_name(const EulerLimiterBounds bounds)
{
    switch (bounds)
    {
    case EulerLimiterBounds::FaceNeighbors:
        return "face";
    case EulerLimiterBounds::ReconstructionStencil:
        return "wls";
    case EulerLimiterBounds::VertexNeighbors:
        return "vertex";
    }
    throw std::invalid_argument("Unknown Euler limiter bounds policy.");
}

inline ReconstructionLimiter parse_euler_limiter(const std::string_view value)
{
    if (value == "none")
        return ReconstructionLimiter::None;
    if (value == "nishikawa-r3")
        return ReconstructionLimiter::NishikawaR3;
    if (value == "venkatakrishnan")
        return ReconstructionLimiter::Venkatakrishnan;
    throw std::invalid_argument("Unknown reconstruction limiter: " + std::string{value});
}

inline std::string_view euler_limiter_name(const ReconstructionLimiter method)
{
    switch (method)
    {
    case ReconstructionLimiter::None:
        return "none";
    case ReconstructionLimiter::NishikawaR3:
        return "nishikawa-r3";
    case ReconstructionLimiter::Venkatakrishnan:
        return "venkatakrishnan";
    }
    throw std::invalid_argument("Unknown Euler limiter.");
}

/// Verification pilots keep their positional arguments before the optional limiter switches.
inline std::span<char *> positional_euler_arguments(const std::span<char *> arguments)
{
    const auto first_option{std::ranges::find_if(arguments.subspan(1),
                                                 [](const char *v) { return std::string_view{v}.starts_with("--"); })};
    return arguments.first(static_cast<std::size_t>(first_option - arguments.begin()));
}

struct EulerReconstructionArguments
{
    EulerReconstructionLimiterOptions limiter;
    EulerPositivity positivity{EulerPositivity::None};
    EulerFluxOptions flux{};
};

inline detail::EulerSpatialMode parse_euler_spatial_mode(const std::string_view value)
{
    using Mode = detail::EulerSpatialMode;
    if (value == "constant")
        return Mode::Constant;
    if (value == "linear")
        return Mode::Linear;
    if (value == "parity")
        return Mode::PolynomialParity;
    throw std::invalid_argument("Expected constant, linear or parity Euler reconstruction.");
}

inline bool parse_euler_flux_option(const std::string_view key, const std::string_view value, EulerFluxOptions &flux,
                                    const bool experimental_hlle = false, const bool experimental_slau2 = false,
                                    const bool experimental_ausm = false)
{
    if (key == "--flux")
    {
        if (value == "rusanov")
            flux.method = EulerNumericalFlux::Rusanov;
        else if (value == "hllc")
            flux.method = EulerNumericalFlux::Hllc;
        else if (experimental_hlle && value == "hlle")
            flux.method = EulerNumericalFlux::Hlle;
        else if (experimental_slau2 && value == "slau2")
            flux.method = EulerNumericalFlux::Slau2;
        else if (experimental_ausm && value == "ausm-plus-up")
            flux.method = EulerNumericalFlux::AusmPlusUp;
        else
            throw std::invalid_argument("Unknown Euler flux: " + std::string{value});
        return true;
    }
    if (key == "--hllc-fallback")
    {
        if (value == "reject")
            flux.fallback = EulerHllcFallback::Reject;
        else if (value == "rusanov")
            flux.fallback = EulerHllcFallback::Rusanov;
        else if (experimental_hlle && value == "hlle")
            flux.fallback = EulerHllcFallback::Hlle;
        else
            throw std::invalid_argument("Unknown HLLC fallback: " + std::string{value});
        return true;
    }
    if (experimental_ausm && (key == "--ausm-reference-mach" || key == "--ausm-kp" || key == "--ausm-ku"))
    {
        double x{};
        const auto conversion{std::from_chars(value.begin(), value.end(), x)};
        if (conversion.ec != std::errc{} || conversion.ptr != value.end())
            throw std::invalid_argument("Invalid AUSM+-up parameter: " + std::string{key});
        if (!flux.ausm_plus_up)
            flux.ausm_plus_up.emplace();
        if (key == "--ausm-reference-mach")
            flux.ausm_plus_up->reference_mach = x;
        else if (key == "--ausm-kp")
            flux.ausm_plus_up->pressure_diffusion = x;
        else
            flux.ausm_plus_up->velocity_diffusion = x;
        return true;
    }
    return false;
}

template <typename Argument>
EulerReconstructionArguments parse_euler_reconstruction(const std::span<Argument> arguments,
                                                        const bool experimental_hlle = false,
                                                        const bool experimental_slau2 = false,
                                                        const bool experimental_ausm = false)
{
    EulerReconstructionArguments result;
    auto &limiter{result.limiter};
    bool parameters{};
    if (arguments.size() % 2 != 0)
        throw std::invalid_argument("Each limiter switch requires a value.");
    for (std::size_t i = 0; i < arguments.size(); i += 2)
    {
        const std::string_view key{arguments[i]}, value{arguments[i + 1]};
        if (parse_euler_flux_option(key, value, result.flux, experimental_hlle, experimental_slau2, experimental_ausm))
            continue;
        if (key == "--positivity")
        {
            if (value == "none")
                result.positivity = EulerPositivity::None;
            else if (value == "contraction")
                result.positivity = EulerPositivity::ConservativeContraction;
            else
                throw std::invalid_argument("Unknown Euler positivity mechanism: " + std::string{value});
            continue;
        }
        if (key == "--limiter")
        {
            limiter.method = parse_euler_limiter(value);
            continue;
        }
        if (key == "--limiter-bounds")
        {
            if (value == "face")
                limiter.bounds = EulerLimiterBounds::FaceNeighbors;
            else if (value == "wls")
                limiter.bounds = EulerLimiterBounds::ReconstructionStencil;
            else if (value == "vertex")
                limiter.bounds = EulerLimiterBounds::VertexNeighbors;
            else
                throw std::invalid_argument("Unknown Euler limiter bounds policy: " + std::string{value});
            parameters = true;
            continue;
        }
        double x{};
        const auto conversion{std::from_chars(value.begin(), value.end(), x)};
        if (conversion.ec != std::errc{} || conversion.ptr != value.end() || !std::isfinite(x) ||
            (key == "--limiter-k" ? x < 0 : !(x > 0)))
            throw std::invalid_argument("Invalid numeric limiter parameter: " + std::string{key});
        parameters = true;
        if (key == "--limiter-k")
            limiter.regularization = x;
        else if (key == "--limiter-length")
            limiter.reference_length = x;
        else if (key == "--limiter-density")
            limiter.reference_density = x;
        else if (key == "--limiter-speed")
            limiter.reference_speed = x;
        else
            throw std::invalid_argument("Unknown limiter switch: " + std::string{key});
    }
    if (parameters && limiter.method == ReconstructionLimiter::None)
        throw std::invalid_argument("Limiter parameters require an active limiter.");
    return result;
}

} // namespace cfd::verification
