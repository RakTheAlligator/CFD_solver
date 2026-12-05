#include "app/SimpleRunOutput.hpp"

#include <cerrno>
#include <cstdlib>
#include <string>
#include <system_error>

namespace cfd::app
{

std::filesystem::path create_simple_run_directory(const std::filesystem::path &results)
{
    const auto runs{results / "runs"};
    std::filesystem::create_directories(runs);
    std::string pattern{(runs / "run-XXXXXX").string()};
    if (::mkdtemp(pattern.data()) == nullptr)
        throw std::filesystem::filesystem_error("Cannot reserve SIMPLE run directory", runs,
                                                std::error_code{errno, std::generic_category()});
    return pattern;
}

void publish_simple_run(const std::filesystem::path &results, const std::filesystem::path &run)
{
    const auto latest{results / "latest"};
    const auto type{std::filesystem::symlink_status(latest).type()};
    if (type != std::filesystem::file_type::not_found)
    {
        const auto target{type == std::filesystem::file_type::symlink ? std::filesystem::read_symlink(latest)
                                                                      : std::filesystem::path{}};
        if (target.parent_path() != "runs" || !target.filename().string().starts_with("run-"))
            throw std::filesystem::filesystem_error("SIMPLE latest destination belongs to another output", latest,
                                                    std::make_error_code(std::errc::file_exists));
    }

    // Stage on the same filesystem in this run's exclusively owned directory.
    const auto staging{run / ".latest"};
    std::filesystem::create_directory_symlink(std::filesystem::path{"runs"} / run.filename(), staging);
    std::error_code error;
    std::filesystem::rename(staging, latest, error);
    if (error)
    {
        std::error_code cleanup_error;
        std::filesystem::remove(staging, cleanup_error);
        throw std::filesystem::filesystem_error("Cannot publish latest SIMPLE run", staging, latest, error);
    }
}

} // namespace cfd::app
