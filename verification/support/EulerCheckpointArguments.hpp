#pragma once

#include "cfd/mesh/Types.hpp"

#include <charconv>
#include <filesystem>
#include <optional>
#include <span>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace cfd::verification
{
struct EulerCheckpointArguments
{
    std::optional<std::filesystem::path> restart;
    std::optional<std::filesystem::path> seed;
    std::optional<std::filesystem::path> output;
    Index stop_after{};
    bool collect_timings{true};
    std::vector<std::string_view> numerical;
};

inline EulerCheckpointArguments parse_checkpoint_arguments(const std::span<char *> arguments)
{
    EulerCheckpointArguments result;
    bool timings_seen{};
    if (arguments.size() % 2 != 0)
        throw std::invalid_argument("Each Euler checkpoint or numerical switch requires a value.");
    for (Index i = 0; i < arguments.size(); i += 2)
    {
        const std::string_view key{arguments[i]}, value{arguments[i + 1]};
        const auto set_path = [&](std::optional<std::filesystem::path> &path) {
            if (path || value.empty())
                throw std::invalid_argument("Duplicate Euler checkpoint switch or empty path.");
            path.emplace(value);
        };
        if (key == "--restart")
            set_path(result.restart);
        else if (key == "--initialize-from")
            set_path(result.seed);
        else if (key == "--checkpoint")
            set_path(result.output);
        else if (key == "--stop-after")
        {
            if (result.stop_after != 0)
                throw std::invalid_argument("Duplicate Euler checkpoint stop-after count.");
            const auto parsed{std::from_chars(value.data(), value.data() + value.size(), result.stop_after)};
            if (parsed.ec != std::errc{} || parsed.ptr != value.data() + value.size() || result.stop_after == 0)
                throw std::invalid_argument("Euler checkpoint stop-after count must be a positive integer.");
        }
        else if (key == "--timings")
        {
            if (timings_seen || (value != "on" && value != "off"))
                throw std::invalid_argument("Expected one --timings on|off switch.");
            timings_seen = true;
            result.collect_timings = value == "on";
        }
        else
        {
            result.numerical.push_back(key);
            result.numerical.push_back(value);
        }
    }
    if ((result.restart && result.seed) || (result.stop_after != 0 && !result.output))
        throw std::invalid_argument(
            "Select either exact restart or initialization; a controlled stop requires a checkpoint.");
    return result;
}
} // namespace cfd::verification
