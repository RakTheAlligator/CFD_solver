#include "EulerCheckpointFormat.hpp"

#include "PendingOutputFile.hpp"

#include <fstream>
#include <limits>
#include <system_error>

#ifdef __linux__
#include <cerrno>
#include <cstdio>
#include <fcntl.h>
#endif

namespace cfd::detail::euler_checkpoint
{

std::string read_payload(const std::filesystem::path &path, const long double maximum_bytes)
{
    std::ifstream file{path, std::ios::binary | std::ios::ate};
    if (!file)
        (void)std::filesystem::file_size(path); // Preserve filesystem errors for unavailable paths.
    const auto size{file.tellg()};
    if (size < 0)
        throw std::runtime_error("Euler checkpoint: read failed.");
    if (static_cast<long double>(size) > maximum_bytes ||
        static_cast<long double>(size) > std::numeric_limits<std::streamsize>::max() ||
        static_cast<long double>(size) > std::string{}.max_size())
        throw std::runtime_error("Euler checkpoint: implausible file size.");
    std::string bytes(static_cast<std::size_t>(size), '\0');
    file.seekg(0);
    file.read(bytes.data(), static_cast<std::streamsize>(bytes.size()));
    if (!file || file.peek() != std::char_traits<char>::eof() || file.bad())
        throw std::runtime_error("Euler checkpoint: read failed or file changed size.");
    const auto footer{bytes.rfind("FNV1A64 ")};
    if (footer == std::string::npos)
        throw std::runtime_error("Euler checkpoint: missing integrity footer.");
    std::istringstream tail{bytes.substr(footer + 8)};
    std::uint64_t expected{};
    get(tail, expected);
    tail >> std::ws;
    if (!tail.eof() || expected != checksum(std::string_view{bytes}.substr(0, footer)))
        throw std::runtime_error("Euler checkpoint: checksum mismatch or trailing content.");
    bytes.resize(footer);
    return bytes;
}

void publish(const std::filesystem::path &path, const std::string_view bytes, const bool replace_existing)
{
    const auto current{std::filesystem::symlink_status(path)};
    if (path.filename().empty() || path.filename() == "." || path.filename() == ".." ||
        (std::filesystem::exists(current) && (!replace_existing || !std::filesystem::is_regular_file(current))))
        throw std::runtime_error(
            "Euler checkpoint: destination must be a new file or an explicitly replaceable regular file.");
    const PendingOutputFile temporary{path};
    const auto name{temporary.payload()};
    std::ofstream out{name, std::ios::binary};
    out.imbue(std::locale::classic());
    out << bytes << "FNV1A64 " << checksum(bytes) << '\n';
    out.close();
    if (!out)
        throw std::runtime_error("Euler checkpoint: write/close failed.");
    if (replace_existing)
        std::filesystem::rename(name, path);
    else
    {
#ifdef __linux__
        if (::renameat2(AT_FDCWD, name.c_str(), AT_FDCWD, path.c_str(), RENAME_NOREPLACE) != 0)
            throw std::filesystem::filesystem_error("Euler checkpoint: atomic no-replace publication failed", name,
                                                    path, std::error_code{errno, std::generic_category()});
#else
        std::filesystem::create_hard_link(name, path);
#endif
    }
}
} // namespace cfd::detail::euler_checkpoint
