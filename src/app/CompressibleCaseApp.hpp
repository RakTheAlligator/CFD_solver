#pragma once

#include <cstdint>
#include <span>

namespace cfd::app
{

enum class CompressibleApplication : std::uint8_t
{
    Euler,
    Common
};

int compressible_case_main(std::span<char *> arguments, CompressibleApplication application);

} // namespace cfd::app
