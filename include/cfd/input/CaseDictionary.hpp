#pragma once

#include <cstddef>
#include <filesystem>
#include <map>
#include <string>
#include <string_view>
#include <variant>

namespace cfd::input
{

struct DictionaryNumber
{
    double value{};
    std::string spelling;
};

struct DictionaryEntry
{
    std::size_t line{};
    // An empty alternative denotes a block. Keys use slash-separated paths.
    std::variant<std::monostate, DictionaryNumber, std::string> value;
};

struct CaseDictionary
{
    std::string source;
    std::map<std::string, DictionaryEntry, std::less<>> entries;
};

/// Read a FoamFile dictionary with nested blocks and scalar, word or quoted values.
/// The returned source is the exact input used to construct the parsed entries.
[[nodiscard]] CaseDictionary read_case_dictionary(const std::filesystem::path &path, std::string_view object);

struct MeshInput;
/// Pass the captured bytes to the existing mesh reader. The path is used for diagnostics and relative references.
[[nodiscard]] MeshInput read_mesh_dict_source(const std::filesystem::path &path, std::string source);

} // namespace cfd::input
