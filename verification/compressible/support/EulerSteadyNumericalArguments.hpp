#pragma once

#include "EulerLimiterArguments.hpp"
#include "cfd/compressible/residual_smoothing/EulerResidualSmoothing.hpp"

#include <charconv>
#include <optional>
#include <vector>

namespace cfd::verification
{
struct EulerSteadyNumericalArguments
{
    EulerReconstructionArguments spatial;
    EulerResidualSmoothingOptions smoothing;
};

inline EulerSteadyNumericalArguments parse_euler_steady_numerics(const std::span<const std::string_view> arguments,
                                                                 const bool experimental_hlle = false,
                                                                 const bool experimental_slau2 = false,
                                                                 const bool experimental_ausm = false)
{
    std::vector<std::string_view> spatial;
    std::optional<EulerResidualSmoothing> method;
    std::optional<double> coefficient;
    std::optional<unsigned> sweeps;
    if (arguments.size() % 2 != 0)
        throw std::invalid_argument("Each steady Euler numerical switch requires a value.");
    const auto parse_number = [](const std::string_view key, const std::string_view value, auto &parameter) {
        if (parameter)
            throw std::invalid_argument("Duplicate option: " + std::string{key});
        const auto parsed{std::from_chars(value.begin(), value.end(), parameter.emplace())};
        if (parsed.ec != std::errc{} || parsed.ptr != value.end())
            throw std::invalid_argument("Malformed numeric value for " + std::string{key});
    };
    for (std::size_t i = 0; i < arguments.size(); i += 2)
    {
        const auto key{arguments[i]}, value{arguments[i + 1]};
        if (key == "--residual-smoothing")
        {
            if (method)
                throw std::invalid_argument("Duplicate --residual-smoothing switch.");
            if (value == "none")
                method = EulerResidualSmoothing::None;
            else if (value == "implicit-jacobi")
                method = EulerResidualSmoothing::ImplicitJacobi;
            else
                throw std::invalid_argument("Expected none or implicit-jacobi for --residual-smoothing.");
        }
        else if (key == "--irs-coefficient")
            parse_number(key, value, coefficient);
        else if (key == "--irs-sweeps")
            parse_number(key, value, sweeps);
        else
        {
            spatial.push_back(key);
            spatial.push_back(value);
        }
    }
    EulerResidualSmoothingOptions smoothing;
    smoothing.method = method.value_or(smoothing.method);
    if (smoothing.method == EulerResidualSmoothing::ImplicitJacobi && !coefficient)
        throw std::invalid_argument("Implicit Jacobi residual smoothing requires --irs-coefficient.");
    if (smoothing.method == EulerResidualSmoothing::None && (coefficient || sweeps))
        throw std::invalid_argument("IRS parameters require --residual-smoothing implicit-jacobi.");
    smoothing.coefficient = coefficient.value_or(smoothing.coefficient);
    smoothing.sweeps = sweeps.value_or(smoothing.sweeps);
    validate_euler_residual_smoothing(smoothing);
    return {parse_euler_reconstruction(std::span<const std::string_view>{spatial}, experimental_hlle,
                                       experimental_slau2, experimental_ausm),
            smoothing};
}
} // namespace cfd::verification
