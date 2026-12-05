#pragma once

#include <filesystem>

namespace cfd::app
{

/// Reserves an independent output directory, including across simultaneous runs.
std::filesystem::path create_simple_run_directory(const std::filesystem::path &results);

/// Points results/latest at a completed run. The caller must finish all outputs first.
void publish_simple_run(const std::filesystem::path &results, const std::filesystem::path &run);

} // namespace cfd::app
