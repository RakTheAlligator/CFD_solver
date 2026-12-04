#pragma once

#include <filesystem>
#include <stdexcept>

namespace cfd::detail
{

/// Owns an exclusive staging directory on the destination filesystem.
/// Publication policy (replace or no-replace) belongs to the writer.
class PendingOutputFile
{
  public:
    explicit PendingOutputFile(const std::filesystem::path &destination) : directory_(destination)
    {
        directory_ += ".pending";
        if (!std::filesystem::create_directory(directory_))
            throw std::runtime_error("Pending output directory already exists: " + directory_.string());
    }

    PendingOutputFile(const PendingOutputFile &) = delete;
    PendingOutputFile &operator=(const PendingOutputFile &) = delete;
    PendingOutputFile(PendingOutputFile &&) = delete;
    PendingOutputFile &operator=(PendingOutputFile &&) = delete;

    ~PendingOutputFile()
    {
        std::error_code error;
        std::filesystem::remove_all(directory_, error);
    }

    [[nodiscard]] std::filesystem::path payload() const
    {
        return directory_ / "payload";
    }

  private:
    std::filesystem::path directory_;
};

} // namespace cfd::detail
