#pragma once

#include "EulerLimiterArguments.hpp"
#include "EulerRpaExploratory.hpp"

#include <charconv>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace cfd::verification
{
/// Separate the optional RPA pressure flag from the historical positional CLI.
/// Views borrow argv storage; parsing and EOS validation happen before meshing.
struct EulerSteadyArguments
{
    std::vector<std::string_view> positional;
    double ambient_pressure{EulerRpaModel::ambient_pressure};
    bool ambient_pressure_supplied{};
    detail::EulerSpatialMode spatial_mode{detail::EulerSpatialMode::Constant};
    EulerReconstructionArguments numerics{};
};

inline EulerSteadyArguments parse_euler_steady_arguments(const std::span<const std::string_view> arguments)
{
    EulerSteadyArguments result;
    std::vector<std::string_view> numerical_arguments;
    result.positional.reserve(arguments.size());
    for (Index i = 0; i < arguments.size(); ++i)
    {
        const auto key{arguments[i]};
        if (!key.starts_with("--"))
        {
            result.positional.push_back(key);
            continue;
        }
        if (key != "--ambient-pressure")
        {
            if (++i == arguments.size())
                throw std::invalid_argument("Each Euler steady option requires a value.");
            if (key == "--reconstruction")
                result.spatial_mode = parse_euler_spatial_mode(arguments[i]);
            else
            {
                numerical_arguments.push_back(key);
                numerical_arguments.push_back(arguments[i]);
            }
            continue;
        }
        if (result.ambient_pressure_supplied)
            throw std::invalid_argument("--ambient-pressure must not be duplicated.");
        result.ambient_pressure_supplied = true;
        if (++i == arguments.size())
            throw std::invalid_argument("--ambient-pressure requires a value in Pa absolute.");
        try
        {
            const auto token{arguments[i]};
            const auto parsed{std::from_chars(token.data(), token.data() + token.size(), result.ambient_pressure)};
            if (parsed.ec != std::errc{} || parsed.ptr != token.data() + token.size())
                throw std::invalid_argument("Malformed or unrepresentable numeric value.");
            (void)EulerRpaModel::ambient(300, 0, 0, result.ambient_pressure);
        }
        catch (const std::exception &error)
        {
            throw std::invalid_argument(std::string{"--ambient-pressure requires a positive, finite, EOS-"
                                                    "representable pressure in Pa absolute: "} +
                                        error.what());
        }
    }
    if (result.ambient_pressure_supplied && (result.positional.size() < 3 || result.positional[2] != "rpa"))
        throw std::invalid_argument("--ambient-pressure is supported only for CASE=rpa.");
    result.numerics = parse_euler_reconstruction(std::span<const std::string_view>{numerical_arguments});
    return result;
}
} // namespace cfd::verification
