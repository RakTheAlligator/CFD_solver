#include "cfd/input/OpenFOAMCaseReader.hpp"

#include "cfd/input/CaseDictionary.hpp"
#include "cfd/mesh/Boundary.hpp"
#include "cfd/mesh/Cell.hpp"
#include "cfd/mesh/Mesh.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <limits>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <variant>
#include <vector>

namespace cfd::input
{
namespace
{

enum class TokenKind : std::uint8_t
{
    Word,
    Number,
    QuotedString,
    LeftBrace,
    RightBrace,
    LeftBracket,
    RightBracket,
    Semicolon,
    End
};

struct Token
{
    TokenKind kind{TokenKind::End};
    std::string_view text;
    std::size_t line{1};
    double number{};
};

struct ParsedMeshOptions
{
    MeshGenerationOptions generation;
    AutomaticMeshingOptions automatic;
    BackwardFacingStepMeshingOptions backward_facing_step;
    RpaNozzleMeshingOptions rpa_nozzle;
};

[[nodiscard]]
std::string read_file(const std::filesystem::path &file_path)
{
    std::ifstream input{file_path, std::ios::binary};

    if (!input)
    {
        throw std::runtime_error(file_path.string() + ": Unable to open input file.");
    }

    std::ostringstream buffer;
    buffer << input.rdbuf();

    if (!input.eof() && input.fail())
    {
        throw std::runtime_error(file_path.string() + ": Error while reading input file.");
    }

    return buffer.str();
}

class CaseParser
{
  public:
    explicit CaseParser(const std::filesystem::path &file_path) : CaseParser(file_path, read_file(file_path))
    {
    }

    CaseParser(std::filesystem::path file_path, std::string source)
        : file_path_(std::move(file_path)), source_(std::move(source))
    {
        advance();
    }

    [[nodiscard]] CaseDictionary parse_dictionary(const std::string_view object)
    {
        static_cast<void>(parse_foam_header("dictionary", object));
        CaseDictionary result;
        parse_entries(result, {}, 0);
        result.source = std::move(source_);
        return result;
    }

    [[nodiscard]]
    ControlInput parse_control_dict()
    {
        static_cast<void>(parse_foam_header("dictionary", "controlDict"));

        bool monitoring_seen{};
        bool initialization_seen{};
        std::optional<bool> live_convergence;
        InitializationInput initialization;
        while (current_.kind != TokenKind::End)
        {
            const Token key{take_key("controlDict")};
            if (key.text == "initialization")
            {
                if (initialization_seen)
                {
                    fail(key.line, "Duplicate initialization dictionary.");
                }
                initialization_seen = true;
                expect(TokenKind::LeftBrace, "'{'");
                initialization = parse_initialization();
                expect(TokenKind::RightBrace, "'}'");
                continue;
            }
            if (key.text != "monitoring")
            {
                skip_control_entry(key);
                continue;
            }

            if (monitoring_seen)
            {
                fail(key.line, "Duplicate monitoring dictionary.");
            }
            monitoring_seen = true;

            expect(TokenKind::LeftBrace, "'{'");
            live_convergence = parse_monitoring();
            expect(TokenKind::RightBrace, "'}'");
        }

        return {.live_convergence = live_convergence.value_or(true), .initialization = initialization};
    }

    [[nodiscard]]
    MeshInput parse_mesh_dict()
    {
        static_cast<void>(parse_foam_header("dictionary", "meshDict"));

        GeometryInput geometry{parse_geometry()};
        const bool rpa{std::holds_alternative<RpaNozzleGeometry>(geometry)};
        const auto regions{rpa ? parse_rpa_regions() : RpaRegionLayoutOptions{}};
        ParsedMeshOptions mesh_options{parse_mesh_options(std::holds_alternative<BackwardFacingStepGeometry>(geometry),
                                                          std::holds_alternative<RpaNozzleGeometry>(geometry))};
        mesh_options.rpa_nozzle.regions = regions;

        expect(TokenKind::End, "end of file");

        return {
            .geometry = geometry,
            .generation_options = mesh_options.generation,
            .automatic_meshing = mesh_options.automatic,
            .backward_facing_step_meshing = mesh_options.backward_facing_step,
            .rpa_nozzle_meshing = mesh_options.rpa_nozzle,
        };
    }

    [[nodiscard]]
    ScalarFieldInput parse_scalar_field()
    {
        std::string object_name{parse_foam_header("volScalarField", {})};

        expect_keyword("dimensions");
        expect(TokenKind::LeftBracket, "'['");

        std::array<double, 7> dimensions{};
        for (double &dimension : dimensions)
        {
            dimension = take_number("a dimension exponent").number;
        }

        expect(TokenKind::RightBracket, "']'");
        expect(TokenKind::Semicolon, "';'");

        expect_keyword("internalField");
        const double internal_value{parse_uniform_scalar("internalField")};
        expect(TokenKind::Semicolon, "';'");

        expect_keyword("boundaryField");
        expect(TokenKind::LeftBrace, "'{'");

        std::vector<NamedScalarBoundaryCondition> boundary_conditions;

        while (current_.kind != TokenKind::RightBrace)
        {
            if (current_.kind == TokenKind::End)
            {
                fail_current("Expected a boundary entry or '}'.");
            }

            const Token boundary_name_token{take_word("a boundary name")};
            const std::string boundary_name{boundary_name_token.text};

            const auto duplicate{std::ranges::find_if(
                boundary_conditions, [&boundary_name](const NamedScalarBoundaryCondition &named_condition) {
                    return named_condition.boundary_name == boundary_name;
                })};

            if (duplicate != boundary_conditions.end())
            {
                fail(boundary_name_token.line, "Duplicate boundary entry '" + boundary_name + "'.");
            }

            expect(TokenKind::LeftBrace, "'{'");
            ScalarBoundaryCondition condition{parse_boundary_condition(boundary_name)};
            expect(TokenKind::RightBrace, "'}'");

            boundary_conditions.push_back({
                .boundary_name = boundary_name,
                .condition = condition,
            });
        }

        expect(TokenKind::RightBrace, "'}'");
        expect(TokenKind::End, "end of file");

        return {
            .object_name = std::move(object_name),
            .dimensions = dimensions,
            .internal_value = internal_value,
            .boundary_conditions = std::move(boundary_conditions),
        };
    }

  private:
    void parse_entries(CaseDictionary &result, const std::string &prefix, const unsigned depth)
    {
        if (depth > 16)
            fail_current("Dictionary nesting exceeds 16 blocks.");
        const auto end{depth == 0 ? TokenKind::End : TokenKind::RightBrace};
        while (current_.kind != end)
        {
            const auto key{take_key(prefix.empty() ? "dictionary" : std::string_view{prefix})};
            const auto path{prefix + std::string{key.text}};
            const auto [entry, inserted]{result.entries.try_emplace(path, DictionaryEntry{key.line, {}})};
            if (!inserted)
                fail(key.line, "Duplicate entry '" + path + "'.");
            if (current_.kind == TokenKind::LeftBrace)
            {
                advance();
                parse_entries(result, path + '/', depth + 1);
                expect(TokenKind::RightBrace, "'}'");
                continue;
            }
            if (current_.kind == TokenKind::Number)
            {
                const auto number{take_number(path)};
                entry->second.value = DictionaryNumber{number.number, std::string{number.text}};
            }
            else
                entry->second.value = std::string{take_word("a value for " + path).text};
            expect(TokenKind::Semicolon, "';' after " + path);
        }
    }

    [[noreturn]]
    void fail(const std::size_t line, const std::string &message) const
    {
        throw std::runtime_error(file_path_.string() + ':' + std::to_string(line) + ": " + message);
    }

    [[noreturn]]
    void fail_current(const std::string &message) const
    {
        fail(current_.line, message);
    }

    [[nodiscard]]
    static bool is_word_start(const char character) noexcept
    {
        const auto value{static_cast<unsigned char>(character)};
        return std::isalpha(value) != 0 || character == '_';
    }

    [[nodiscard]]
    static bool is_word_character(const char character) noexcept
    {
        const auto value{static_cast<unsigned char>(character)};
        return std::isalnum(value) != 0 || character == '_' || character == '-' || character == '.';
    }

    [[nodiscard]]
    bool is_number_start() const noexcept
    {
        const char character{source_[position_]};

        if (std::isdigit(static_cast<unsigned char>(character)) != 0)
        {
            return true;
        }

        if (character == '.')
        {
            return position_ + 1 < source_.size() &&
                   std::isdigit(static_cast<unsigned char>(source_[position_ + 1])) != 0;
        }

        if (character != '+' && character != '-')
        {
            return false;
        }

        if (position_ + 1 >= source_.size())
        {
            return false;
        }

        const char next{source_[position_ + 1]};
        return std::isdigit(static_cast<unsigned char>(next)) != 0 ||
               (next == '.' && position_ + 2 < source_.size() &&
                std::isdigit(static_cast<unsigned char>(source_[position_ + 2])) != 0);
    }

    [[nodiscard]]
    bool at_end() const noexcept
    {
        return position_ >= source_.size();
    }

    void skip_ignored()
    {
        while (!at_end())
        {
            const char character{source_[position_]};

            if (std::isspace(static_cast<unsigned char>(character)) != 0)
            {
                if (character == '\n')
                {
                    ++line_;
                }

                ++position_;
                continue;
            }

            if (character != '/' || position_ + 1 >= source_.size())
            {
                return;
            }

            const char next{source_[position_ + 1]};

            if (next == '/')
            {
                position_ += 2;

                while (!at_end() && source_[position_] != '\n')
                {
                    ++position_;
                }

                continue;
            }

            if (next != '*')
            {
                return;
            }

            const std::size_t comment_line{line_};
            position_ += 2;

            while (position_ + 1 < source_.size() && !(source_[position_] == '*' && source_[position_ + 1] == '/'))
            {
                if (source_[position_] == '\n')
                {
                    ++line_;
                }

                ++position_;
            }

            if (position_ + 1 >= source_.size())
            {
                fail(comment_line, "Unterminated block comment.");
            }

            position_ += 2;
        }
    }

    [[nodiscard]]
    Token lex_number()
    {
        const std::size_t start{position_};
        const std::size_t token_line{line_};

        if (source_[position_] == '+' || source_[position_] == '-')
        {
            ++position_;
        }

        while (!at_end() && std::isdigit(static_cast<unsigned char>(source_[position_])) != 0)
        {
            ++position_;
        }

        if (!at_end() && source_[position_] == '.')
        {
            ++position_;

            while (!at_end() && std::isdigit(static_cast<unsigned char>(source_[position_])) != 0)
            {
                ++position_;
            }
        }

        if (!at_end() && (source_[position_] == 'e' || source_[position_] == 'E'))
        {
            ++position_;

            if (!at_end() && (source_[position_] == '+' || source_[position_] == '-'))
            {
                ++position_;
            }

            if (at_end() || std::isdigit(static_cast<unsigned char>(source_[position_])) == 0)
            {
                fail(token_line, "Malformed scalar exponent.");
            }

            while (!at_end() && std::isdigit(static_cast<unsigned char>(source_[position_])) != 0)
            {
                ++position_;
            }
        }

        if (!at_end() && is_word_character(source_[position_]))
        {
            fail(token_line, "Malformed scalar token.");
        }

        const std::string_view text{std::string_view{source_}.substr(start, position_ - start)};
        auto digits{text};
        if (digits.starts_with('+'))
            digits.remove_prefix(1);
        double value{};
        const auto converted{std::from_chars(digits.begin(), digits.end(), value)};
        if (converted.ec != std::errc{} || converted.ptr != digits.end() || !std::isfinite(value))
        {
            fail(token_line, "Scalar values must be finite decimal numbers.");
        }

        return {
            .kind = TokenKind::Number,
            .text = text,
            .line = token_line,
            .number = value,
        };
    }

    [[nodiscard]]
    Token lex_quoted_string()
    {
        const std::size_t token_line{line_};
        ++position_;
        const std::size_t start{position_};

        while (!at_end() && source_[position_] != '"')
        {
            if (source_[position_] == '\n')
            {
                fail(token_line, "Quoted strings may not span lines.");
            }

            if (source_[position_] == '\\')
            {
                fail(token_line, "Escape sequences in quoted strings are unsupported.");
            }

            ++position_;
        }

        if (at_end())
        {
            fail(token_line, "Unterminated quoted string.");
        }

        const std::string_view text{std::string_view{source_}.substr(start, position_ - start)};
        ++position_;

        return {
            .kind = TokenKind::QuotedString,
            .text = text,
            .line = token_line,
        };
    }

    [[nodiscard]]
    Token lex_token()
    {
        skip_ignored();

        if (at_end())
        {
            return {
                .kind = TokenKind::End,
                .text = {},
                .line = line_,
            };
        }

        const std::size_t token_line{line_};
        const char character{source_[position_]};

        switch (character)
        {
        case '{':
            ++position_;
            return {.kind = TokenKind::LeftBrace, .text = "{", .line = token_line};
        case '}':
            ++position_;
            return {.kind = TokenKind::RightBrace, .text = "}", .line = token_line};
        case '[':
            ++position_;
            return {.kind = TokenKind::LeftBracket, .text = "[", .line = token_line};
        case ']':
            ++position_;
            return {.kind = TokenKind::RightBracket, .text = "]", .line = token_line};
        case ';':
            ++position_;
            return {.kind = TokenKind::Semicolon, .text = ";", .line = token_line};
        case '"':
            return lex_quoted_string();
        case '#':
            fail(token_line, "Preprocessing directives are unsupported.");
        case '$':
            fail(token_line, "Variable substitution is unsupported.");
        case '(':
        case ')':
            fail(token_line, "Vector values are unsupported by the scalar-field reader.");
        default:
            break;
        }

        if (is_number_start())
        {
            return lex_number();
        }

        if (!is_word_start(character))
        {
            fail(token_line, "Unsupported character '" + std::string(1, character) + "'.");
        }

        const std::size_t start{position_};
        ++position_;

        while (!at_end() && is_word_character(source_[position_]))
        {
            ++position_;
        }

        return {
            .kind = TokenKind::Word,
            .text = std::string_view{source_}.substr(start, position_ - start),
            .line = token_line,
        };
    }

    void advance()
    {
        current_ = lex_token();
    }

    void expect(const TokenKind kind, const std::string_view description)
    {
        if (current_.kind != kind)
        {
            fail_current("Expected " + std::string(description) + ".");
        }

        advance();
    }

    void expect_keyword(const std::string_view keyword)
    {
        if (current_.kind != TokenKind::Word || current_.text != keyword)
        {
            fail_current("Expected '" + std::string(keyword) + "'.");
        }

        advance();
    }

    [[nodiscard]]
    Token take_word(const std::string_view description)
    {
        if (current_.kind != TokenKind::Word && current_.kind != TokenKind::QuotedString)
        {
            fail_current("Expected " + std::string(description) + ".");
        }

        const Token result{current_};
        advance();
        return result;
    }

    [[nodiscard]]
    Token take_key(const std::string_view dictionary_name)
    {
        if (current_.kind != TokenKind::Word)
        {
            fail_current("Expected an entry name in " + std::string(dictionary_name) + ".");
        }

        const Token result{current_};
        advance();
        return result;
    }

    [[nodiscard]]
    Token take_number(const std::string_view description)
    {
        if (current_.kind != TokenKind::Number)
        {
            fail_current("Expected " + std::string(description) + ".");
        }

        const Token result{current_};
        advance();
        return result;
    }

    [[nodiscard]]
    Token take_boolean(const std::string_view entry_name)
    {
        if (current_.kind != TokenKind::Word || (current_.text != "true" && current_.text != "false"))
        {
            fail_current(std::string(entry_name) + " must be exactly 'true' or 'false'.");
        }

        const Token result{current_};
        advance();
        return result;
    }

    [[nodiscard]]
    Index positive_index(const Token &token, const std::string_view entry_name)
    {
        const auto invalid = [&] { fail(token.line, std::string(entry_name) + " must be a positive integer."); };
        auto digits{token.text};
        if (digits.starts_with('-'))
            invalid();
        if (digits.starts_with('+'))
            digits.remove_prefix(1);

        // Preserve decimal/exponent spellings of exact integers without
        // rounding through the double already stored for scalar entries.
        const auto exponent_start{digits.find_first_of("eE")};
        const auto mantissa{digits.substr(0, exponent_start)};
        Index exponent{};
        bool divide{};
        if (exponent_start != std::string_view::npos)
        {
            auto power{digits.substr(exponent_start + 1)};
            divide = power.starts_with('-');
            if (divide || power.starts_with('+'))
                power.remove_prefix(1);
            const auto result{std::from_chars(power.begin(), power.end(), exponent)};
            if (result.ec != std::errc{} || result.ptr != power.end())
                invalid();
        }

        const auto dot{mantissa.find('.')};
        const Index fractional{dot == std::string_view::npos ? 0 : mantissa.size() - dot - 1};
        const Index digit_count{mantissa.size() - (dot == std::string_view::npos ? 0 : 1)};
        if (divide && exponent > digit_count - fractional)
            invalid();
        Index remove{divide ? fractional + exponent : fractional - std::min(fractional, exponent)};
        Index append{!divide && exponent > fractional ? exponent - fractional : 0};
        if (append > std::numeric_limits<Index>::digits10)
            invalid();
        auto kept{mantissa};
        while (remove != 0)
        {
            if (kept.back() != '.')
            {
                if (kept.back() != '0')
                    invalid();
                --remove;
            }
            kept.remove_suffix(1);
        }
        constexpr Index maximum{invalid_index - 1};
        Index value{};
        const auto push_digit = [&](Index digit) {
            if (value > (maximum - digit) / 10)
                invalid();
            value = 10 * value + digit;
        };
        for (const char digit : kept)
            if (digit != '.')
                push_digit(static_cast<Index>(digit - '0'));
        for (Index k = 0; k < append; ++k)
            push_digit(0);
        if (value == 0)
            invalid();
        return value;
    }

    [[nodiscard]]
    double parse_uniform_scalar(const std::string_view entry_name)
    {
        const Token distribution{take_word("'uniform'")};

        if (distribution.text == "nonuniform")
        {
            fail(distribution.line, "Nonuniform " + std::string(entry_name) + " values are unsupported.");
        }

        if (distribution.text != "uniform")
        {
            fail(distribution.line, "Expected 'uniform' for " + std::string(entry_name) + ".");
        }

        return take_number("a finite scalar value").number;
    }

    void skip_control_dictionary(const Token &key)
    {
        std::size_t brace_depth{};
        while (true)
        {
            if (current_.kind == TokenKind::End)
            {
                fail(key.line, "Unterminated controlDict dictionary '" + std::string(key.text) + "'.");
            }
            if (current_.kind == TokenKind::LeftBrace)
            {
                ++brace_depth;
            }
            else if (current_.kind == TokenKind::RightBrace)
            {
                --brace_depth;
            }
            advance();
            if (brace_depth == 0)
            {
                return;
            }
        }
    }

    void skip_control_entry(const Token &key)
    {
        if (current_.kind == TokenKind::LeftBrace)
        {
            skip_control_dictionary(key);
            return;
        }

        while (current_.kind != TokenKind::Semicolon)
        {
            if (current_.kind == TokenKind::End || current_.kind == TokenKind::RightBrace)
            {
                fail(key.line, "Missing ';' after controlDict entry '" + std::string(key.text) + "'.");
            }
            if (current_.kind == TokenKind::LeftBrace ||
                (current_.kind == TokenKind::Word && current_.text == "monitoring"))
            {
                fail_current("Malformed controlDict entry '" + std::string(key.text) + "'.");
            }
            advance();
        }
        expect(TokenKind::Semicolon, "';'");
    }

    [[nodiscard]]
    InitializationInput parse_initialization()
    {
        std::optional<Token> type;
        std::optional<Index> target;
        while (current_.kind != TokenKind::RightBrace)
        {
            const Token key{take_key("initialization")};
            if (key.text == "type")
            {
                if (type.has_value())
                {
                    fail(key.line, "Duplicate initialization type entry.");
                }
                type = take_word("an initialization type");
            }
            else if (key.text == "targetCoarseCellCount")
            {
                if (target.has_value())
                {
                    fail(key.line, "Duplicate targetCoarseCellCount entry.");
                }
                target = positive_index(take_number("a positive targetCoarseCellCount"), "targetCoarseCellCount");
            }
            else
            {
                fail(key.line, "Unsupported initialization entry '" + std::string{key.text} + "'.");
            }
            expect(TokenKind::Semicolon, "';'");
        }
        if (!type.has_value())
        {
            fail_current("initialization requires type.");
        }
        if (type->text == "zero")
        {
            if (target.has_value())
            {
                fail(type->line, "targetCoarseCellCount is incompatible with initialization type zero.");
            }
            return {.type = InitializationType::Zero, .target_coarse_cell_count = std::nullopt};
        }
        if (type->text != "coarseMesh")
        {
            fail(type->line, "Unsupported initialization type '" + std::string{type->text} + "'.");
        }
        return {.type = InitializationType::CoarseMesh, .target_coarse_cell_count = target};
    }

    [[nodiscard]]
    std::optional<bool> parse_monitoring()
    {
        std::optional<bool> live_convergence;
        while (current_.kind != TokenKind::RightBrace)
        {
            if (current_.kind == TokenKind::End)
            {
                fail_current("Expected a monitoring entry or '}'.");
            }

            const Token key{take_key("monitoring")};
            if (key.text != "liveConvergence")
            {
                fail(key.line, "Unsupported monitoring entry '" + std::string(key.text) + "'.");
            }
            if (live_convergence.has_value())
            {
                fail(key.line, "Duplicate liveConvergence entry.");
            }
            live_convergence = take_boolean("liveConvergence").text == "true";
            expect(TokenKind::Semicolon, "';'");
        }
        return live_convergence;
    }

    [[nodiscard]]
    std::string parse_foam_header(const std::string_view expected_class, const std::string_view expected_object)
    {
        expect_keyword("FoamFile");
        expect(TokenKind::LeftBrace, "'{'");

        std::optional<Token> version;
        std::optional<Token> format;
        std::optional<Token> class_name;
        std::optional<Token> object_name;
        std::optional<Token> location;

        while (current_.kind != TokenKind::RightBrace)
        {
            const Token key{take_key("FoamFile")};

            if (key.text == "version")
            {
                if (version.has_value())
                {
                    fail(key.line, "Duplicate FoamFile version entry.");
                }

                version = take_number("the FoamFile version");
            }
            else if (key.text == "format")
            {
                if (format.has_value())
                {
                    fail(key.line, "Duplicate FoamFile format entry.");
                }

                format = take_word("the FoamFile format");
            }
            else if (key.text == "class")
            {
                if (class_name.has_value())
                {
                    fail(key.line, "Duplicate FoamFile class entry.");
                }

                class_name = take_word("the FoamFile class");
            }
            else if (key.text == "object")
            {
                if (object_name.has_value())
                {
                    fail(key.line, "Duplicate FoamFile object entry.");
                }

                object_name = take_word("the FoamFile object");
            }
            else if (key.text == "location")
            {
                if (location.has_value())
                {
                    fail(key.line, "Duplicate FoamFile location entry.");
                }

                location = take_word("the FoamFile location");
            }
            else
            {
                fail(key.line, "Unsupported FoamFile entry '" + std::string(key.text) + "'.");
            }

            expect(TokenKind::Semicolon, "';'");
        }

        expect(TokenKind::RightBrace, "'}'");

        if (!format.has_value() || !class_name.has_value() || !object_name.has_value())
        {
            fail_current("FoamFile requires format, class, and object entries.");
        }

        if (version.has_value() && version->number != 2.0)
        {
            fail(version->line, "Only FoamFile version 2.0 is supported.");
        }

        if (format->text != "ascii")
        {
            fail(format->line, "Only FoamFile format 'ascii' is supported.");
        }

        if (class_name->text != expected_class)
        {
            fail(class_name->line, "FoamFile class must be '" + std::string(expected_class) + "'.");
        }

        if (!expected_object.empty() && object_name->text != expected_object)
        {
            fail(object_name->line, "FoamFile object must be '" + std::string(expected_object) + "'.");
        }

        return std::string{object_name->text};
    }

    void parse_rpa_geometry_block(RpaNozzleGeometry &geometry, bool engine)
    {
        expect(TokenKind::LeftBrace, "'{'");
        std::map<std::string, Token> values;
        while (current_.kind != TokenKind::RightBrace)
        {
            const auto key{take_key(engine ? "engine" : "box")};
            if (values.contains(std::string{key.text}))
                fail(key.line, "Duplicate RPA geometry key '" + std::string{key.text} + "'.");
            const bool word{key.text == "file" || key.text == "dxfUnits" ||
                            (key.text == "upstreamFactor" && current_.text == "auto")};
            const auto value{word ? take_word("a CAD path/unit or auto") : take_number("a finite RPA geometry factor")};
            expect(TokenKind::Semicolon, "';'");
            values.emplace(std::string{key.text}, value);
            if (engine && key.text == "file")
                geometry.file = std::string{value.text};
            else if (engine && key.text == "dxfUnits")
                geometry.dxf_units = std::string{value.text};
            else if (engine && key.text == "wallThicknessFactor")
                geometry.wall_thickness_factor = value.number;
            else if (engine && key.text == "geometricTolerance")
                geometry.geometric_tolerance = value.number;
            else if (!engine && key.text == "upstreamFactor")
                geometry.upstream_factor = word ? std::nullopt : std::optional<double>{value.number};
            else if (!engine && key.text == "downstreamFactor")
                geometry.downstream_factor = value.number;
            else if (!engine && key.text == "outerRadiusFactor")
                geometry.outer_radius_factor = value.number;
            else
                fail(key.line, "Unsupported RPA geometry key '" + std::string{key.text} + "'.");
            if (!word && !(value.number > 0.0))
                fail(value.line, "RPA geometry factors/tolerance must be positive.");
        }
        expect(TokenKind::RightBrace, "'}'");
        if (engine && geometry.file.empty())
            fail_current("RPA engine requires a nonempty file.");
        if (geometry.dxf_units != "auto" && geometry.dxf_units != "m" && geometry.dxf_units != "mm" &&
            geometry.dxf_units != "cm" && geometry.dxf_units != "in")
            fail_current("Unsupported dxfUnits; use auto, m, mm, cm or in.");
    }

    RpaRegionLayoutOptions parse_rpa_regions()
    {
        RpaRegionLayoutOptions result;
        if (current_.text != "regions")
            return result;
        expect_keyword("regions");
        expect(TokenKind::LeftBrace, "'{'");
        std::map<std::string, Token> seen;
        while (current_.kind != TokenKind::RightBrace)
        {
            const auto key{take_key("regions")};
            if (seen.contains(std::string{key.text}))
                fail(key.line, "Duplicate regions key.");
            const auto value{take_number("a finite region factor")};
            expect(TokenKind::Semicolon, "';'");
            seen.emplace(std::string{key.text}, value);
            if (!(value.number > 0.0))
                fail(value.line, "Region factors must be positive.");
            if (key.text == "bandThicknessFactor")
                result.band_thickness_factor = value.number;
            else if (key.text == "plumeOutletRadiusFactor")
                result.plume_outlet_radius_factor = value.number;
            else if (key.text == "plumeLengthFactor")
                result.plume_length_factor = value.number;
            else if (key.text == "transitionWidthFactor")
                result.transition_width_factor = value.number;
            else
                fail(key.line, "Unsupported regions key '" + std::string{key.text} + "'.");
        }
        expect(TokenKind::RightBrace, "'}'");
        return result;
    }

    ParsedMeshOptions parse_rpa_mesh_options()
    {
        expect_keyword("mesh");
        expect(TokenKind::LeftBrace, "'{'");
        std::map<std::string, Token> values;
        constexpr std::array<std::string_view, 27> allowed{"cellType",
                                                           "baseCellSize",
                                                           "minCellQuality",
                                                           "targetCellBudget",
                                                           "externalSizeField",
                                                           "innerWallLayers",
                                                           "innerWallFirstCellHeight",
                                                           "innerWallLayerCount",
                                                           "innerWallGrowthRate",
                                                           "innerWallThickness",
                                                           "outerWallLayers",
                                                           "outerWallFirstCellHeight",
                                                           "outerWallLayerCount",
                                                           "outerWallGrowthRate",
                                                           "outerWallThickness",
                                                           "engineRadialCells",
                                                           "bandRadialCells",
                                                           "engineAxialSpacingFactor",
                                                           "preserveWallVertices",
                                                           "farfieldCellSize",
                                                           "farfieldInterfaceCellSize",
                                                           "plumeRefinementRadiusFactor",
                                                           "plumeRefinementCellSize",
                                                           "maximumGrowthRate",
                                                           "plumeNearLengthFactor",
                                                           "plumeAxialSpacingFactor",
                                                           "plumeRadialGrowthRate"};
        while (current_.kind != TokenKind::RightBrace)
        {
            const auto key{take_key("mesh")};
            if (std::find(allowed.begin(), allowed.end(), key.text) == allowed.end())
                fail(key.line,
                     "RPA mesh option '" + std::string{key.text} +
                         "' is unsupported/removed; use baseCellSize, minCellQuality and optional wall layers.");
            if (values.contains(std::string{key.text}))
                fail(key.line, "Duplicate RPA mesh key.");
            const auto value{key.text == "cellType" || key.text == "externalSizeField"
                                 ? take_word("a cell type or path")
                             : key.text.ends_with("Layers") || key.text == "preserveWallVertices"
                                 ? take_boolean(key.text)
                                 : take_number("a finite RPA mesh value")};
            expect(TokenKind::Semicolon, "';'");
            values.emplace(std::string{key.text}, value);
        }
        expect(TokenKind::RightBrace, "'}'");
        if (!values.contains("cellType") || !values.contains("baseCellSize"))
            fail_current("RPA mesh requires cellType and baseCellSize.");
        ParsedMeshOptions result;
        const auto &type{values.at("cellType")};
        result.generation.mesh_size = values.at("baseCellSize").number;
        if (!(result.generation.mesh_size > 0.0))
            fail_current("baseCellSize must be positive.");
        if (type.text == "triangle")
            result.generation.cell_type = CellType::Triangle;
        else if (type.text == "quadrilateral" || type.text == "hybrid")
        {
            result.generation.cell_type = CellType::Quadrilateral;
            result.generation.hybrid = type.text == "hybrid";
        }
        else
            fail(type.line, "Unsupported mesh cellType.");
        for (const auto &[key, value] : values)
        {
            if (key == "minCellQuality")
            {
                if (!(value.number > 0.0) || value.number > 1.0)
                    fail(value.line, "minCellQuality must be in (0,1].");
                result.rpa_nozzle.min_cell_quality = value.number;
            }
            else if (key == "targetCellBudget")
                result.rpa_nozzle.target_cell_budget = positive_index(value, key);
            else if (key == "externalSizeField")
                result.rpa_nozzle.external_size_field_file = std::string{value.text};
            else if (key == "engineRadialCells")
                result.rpa_nozzle.engine_radial_cells = positive_index(value, key);
            else if (key == "bandRadialCells")
                result.rpa_nozzle.band_radial_cells = positive_index(value, key);
            else if (key == "preserveWallVertices")
                result.rpa_nozzle.preserve_wall_vertices = value.text == "true";
            else if (key == "engineAxialSpacingFactor" || key == "farfieldCellSize" ||
                     key == "farfieldInterfaceCellSize" || key == "plumeRefinementRadiusFactor" ||
                     key == "plumeRefinementCellSize" || key == "maximumGrowthRate" || key == "plumeNearLengthFactor" ||
                     key == "plumeAxialSpacingFactor" || key == "plumeRadialGrowthRate")
            {
                if (!(value.number > (key == "maximumGrowthRate" ? 1.0 : 0.0)))
                    fail(value.line, "RPA size/spacing factors must be positive; maximumGrowthRate must exceed one.");
                if (key == "engineAxialSpacingFactor")
                    result.rpa_nozzle.engine_axial_spacing_factor = value.number;
                else if (key == "farfieldCellSize")
                    result.rpa_nozzle.farfield_cell_size = value.number;
                else if (key == "farfieldInterfaceCellSize")
                    result.rpa_nozzle.farfield_interface_cell_size = value.number;
                else if (key == "plumeRefinementRadiusFactor")
                    result.rpa_nozzle.plume_refinement_radius_factor = value.number;
                else if (key == "plumeRefinementCellSize")
                    result.rpa_nozzle.plume_refinement_cell_size = value.number;
                else if (key == "plumeNearLengthFactor")
                    result.rpa_nozzle.plume_near_length_factor = value.number;
                else if (key == "plumeAxialSpacingFactor")
                    result.rpa_nozzle.plume_axial_spacing_factor = value.number;
                else if (key == "plumeRadialGrowthRate")
                    result.rpa_nozzle.plume_radial_growth_rate = value.number;
                else
                    result.rpa_nozzle.maximum_growth_rate = value.number;
            }
            else if (key.starts_with("inner") || key.starts_with("outer"))
            {
                auto &layers{key.starts_with("inner") ? result.rpa_nozzle.inner_wall_layers
                                                      : result.rpa_nozzle.outer_wall_layers};
                if (key.ends_with("Layers"))
                    layers.enabled = value.text == "true";
                else if (key.ends_with("FirstCellHeight"))
                    layers.first_cell_height = value.number;
                else if (key.ends_with("LayerCount"))
                    layers.layer_count = positive_index(value, key);
                else if (key.ends_with("GrowthRate"))
                    layers.growth_rate = value.number;
                else if (key.ends_with("Thickness"))
                    layers.thickness = value.number;
            }
        }
        for (const auto *layers : {&result.rpa_nozzle.inner_wall_layers, &result.rpa_nozzle.outer_wall_layers})
            if ((layers->first_cell_height || layers->thickness) && !layers->active())
                fail_current("Physical wall height/thickness requires the corresponding WallLayers true.");
        if (result.rpa_nozzle.plume_refinement_radius_factor.has_value() !=
            result.rpa_nozzle.plume_refinement_cell_size.has_value())
            fail_current("plumeRefinementRadiusFactor and plumeRefinementCellSize must be specified together.");
        if ((!result.rpa_nozzle.plume_near_length_factor &&
             (result.rpa_nozzle.plume_axial_spacing_factor != 1 || result.rpa_nozzle.plume_radial_growth_rate)) ||
            (result.rpa_nozzle.plume_radial_growth_rate &&
             (*result.rpa_nozzle.plume_radial_growth_rate < 1 ||
              *result.rpa_nozzle.plume_radial_growth_rate > result.rpa_nozzle.maximum_growth_rate)))
            fail_current("Multiblock PLUME needs plumeNearLengthFactor and a radial ratio in [1,maximumGrowthRate].");
        return result;
    }

    GeometryInput parse_geometry()
    {
        expect_keyword("geometry");
        expect(TokenKind::LeftBrace, "'{'");

        std::optional<Token> type;
        std::optional<Token> length;
        std::optional<Token> height;
        std::optional<Token> upstream_length;
        std::optional<Token> downstream_length;
        std::optional<Token> channel_height;
        std::optional<Token> step_height;
        RpaNozzleGeometry rpa_geometry;
        bool engine_seen{}, box_seen{};

        while (current_.kind != TokenKind::RightBrace)
        {
            const Token key{take_key("geometry")};

            if (key.text == "type")
            {
                if (type.has_value())
                {
                    fail(key.line, "Duplicate geometry type entry.");
                }

                type = take_word("the geometry type");
            }
            else if (key.text == "engine" || key.text == "box")
            {
                auto &seen{key.text == "engine" ? engine_seen : box_seen};
                if (seen)
                    fail(key.line, "Duplicate RPA geometry dictionary.");
                seen = true;
                parse_rpa_geometry_block(rpa_geometry, key.text == "engine");
                continue;
            }
            else if (key.text == "file" || key.text == "dxfUnits" || key.text == "geometricTolerance" ||
                     key.text == "inletPosition" || key.text == "outerUpstreamLength" || key.text == "wallThickness" ||
                     key.text == "farfieldRadius")
                fail(key.line, "Legacy RPA geometry keys were removed; use geometry.engine and geometry.box factors.");
            else if (key.text == "length")
            {
                if (length.has_value())
                {
                    fail(key.line, "Duplicate geometry length entry.");
                }

                length = take_number("a finite rectangle length");
            }
            else if (key.text == "height")
            {
                if (height.has_value())
                {
                    fail(key.line, "Duplicate geometry height entry.");
                }

                height = take_number("a finite rectangle height");
            }
            else if (key.text == "upstreamLength")
            {
                if (upstream_length.has_value())
                {
                    fail(key.line, "Duplicate geometry upstreamLength entry.");
                }

                upstream_length = take_number("a finite backward-facing-step upstream length");
            }
            else if (key.text == "downstreamLength")
            {
                if (downstream_length.has_value())
                {
                    fail(key.line, "Duplicate geometry downstreamLength entry.");
                }

                downstream_length = take_number("a finite backward-facing-step downstream length");
            }
            else if (key.text == "channelHeight")
            {
                if (channel_height.has_value())
                {
                    fail(key.line, "Duplicate geometry channelHeight entry.");
                }

                channel_height = take_number("a finite backward-facing-step channel height");
            }
            else if (key.text == "stepHeight")
            {
                if (step_height.has_value())
                {
                    fail(key.line, "Duplicate geometry stepHeight entry.");
                }

                step_height = take_number("a finite backward-facing-step step height");
            }
            else
            {
                fail(key.line, "Unsupported geometry entry '" + std::string(key.text) + "'.");
            }

            expect(TokenKind::Semicolon, "';'");
        }

        expect(TokenKind::RightBrace, "'}'");

        if (!type.has_value())
        {
            fail_current("geometry requires a type entry.");
        }

        if (type->text == "rpaNozzle")
        {
            if (!engine_seen)
                fail_current("RPA geometry requires an engine dictionary (legacy flat entries were removed).");
            if (length || height || upstream_length || downstream_length || channel_height || step_height)
                fail_current("RPA geometry uses engine/box factors, not rectangle/BFS or legacy length entries.");
            return rpa_geometry;
        }
        if (engine_seen || box_seen)
            fail_current("engine/box dictionaries require rpaNozzle geometry.");

        if (type->text == "rectangle")
        {
            if (upstream_length.has_value() || downstream_length.has_value() || channel_height.has_value() ||
                step_height.has_value())
            {
                const Token &invalid_entry{upstream_length.has_value()     ? *upstream_length
                                           : downstream_length.has_value() ? *downstream_length
                                           : channel_height.has_value()    ? *channel_height
                                                                           : *step_height};
                fail(invalid_entry.line, "Backward-facing-step entries are invalid for rectangle geometry.");
            }
            if (!length.has_value() || !height.has_value())
            {
                fail_current("Rectangle geometry requires length and height entries.");
            }
            if (length->number <= 0.0)
            {
                fail(length->line, "Rectangle length must be finite and positive.");
            }
            if (height->number <= 0.0)
            {
                fail(height->line, "Rectangle height must be finite and positive.");
            }

            return RectangleGeometry{
                .length = length->number,
                .height = height->number,
            };
        }

        if (type->text == "backwardFacingStep")
        {
            if (length.has_value() || height.has_value())
            {
                const Token &invalid_entry{length.has_value() ? *length : *height};
                fail(invalid_entry.line, "Rectangle entries are invalid for backwardFacingStep geometry.");
            }
            if (!upstream_length.has_value() || !downstream_length.has_value() || !channel_height.has_value() ||
                !step_height.has_value())
            {
                fail_current("backwardFacingStep geometry requires upstreamLength, downstreamLength, channelHeight, "
                             "and stepHeight entries.");
            }
            if (upstream_length->number <= 0.0)
            {
                fail(upstream_length->line, "Backward-facing-step upstreamLength must be finite and positive.");
            }
            if (downstream_length->number <= 0.0)
            {
                fail(downstream_length->line, "Backward-facing-step downstreamLength must be finite and positive.");
            }
            if (channel_height->number <= 0.0)
            {
                fail(channel_height->line, "Backward-facing-step channelHeight must be finite and positive.");
            }
            if (step_height->number <= 0.0 || !(step_height->number < channel_height->number))
            {
                fail(step_height->line,
                     "Backward-facing-step stepHeight must be finite, positive, and less than channelHeight.");
            }

            return BackwardFacingStepGeometry{
                .upstream_length = upstream_length->number,
                .downstream_length = downstream_length->number,
                .channel_height = channel_height->number,
                .step_height = step_height->number,
            };
        }

        fail(type->line, "Unsupported geometry type '" + std::string{type->text} + "'.");
    }

    [[nodiscard]]
    ParsedMeshOptions parse_mesh_options(const bool is_backward_facing_step, const bool is_rpa_nozzle)
    {
        if (is_rpa_nozzle)
            return parse_rpa_mesh_options();
        expect_keyword("mesh");
        expect(TokenKind::LeftBrace, "'{'");

        std::optional<Token> cell_type_name;
        std::optional<Token> mesh_size;
        std::optional<Token> automatic_meshing;
        std::optional<Token> maximum_growth_rate;
        std::optional<Token> wall_refinement_factor;
        std::optional<Token> wall_refinement_layers;
        std::optional<Token> step_refinement_factor;
        std::optional<Token> step_refinement_layers;

        while (current_.kind != TokenKind::RightBrace)
        {
            const Token key{take_key("mesh")};

            if (key.text == "cellType")
            {
                if (cell_type_name.has_value())
                {
                    fail(key.line, "Duplicate mesh cellType entry.");
                }

                cell_type_name = take_word("the mesh cellType");
            }
            else if (key.text == "size")
            {
                if (mesh_size.has_value())
                {
                    fail(key.line, "Duplicate mesh size entry.");
                }

                mesh_size = take_number("a finite mesh size");
            }
            else if (key.text == "automaticMeshing")
            {
                if (automatic_meshing.has_value())
                {
                    fail(key.line, "Duplicate mesh automaticMeshing entry.");
                }

                automatic_meshing = take_boolean("automaticMeshing");
            }
            else if (key.text == "maximumGrowthRate")
            {
                if (maximum_growth_rate.has_value())
                {
                    fail(key.line, "Duplicate mesh maximumGrowthRate entry.");
                }

                maximum_growth_rate = take_number("a finite maximum growth rate");
            }
            else if (key.text == "wallRefinementFactor")
            {
                if (wall_refinement_factor.has_value())
                {
                    fail(key.line, "Duplicate mesh wallRefinementFactor entry.");
                }

                wall_refinement_factor = take_number("a finite wall refinement factor");
            }
            else if (key.text == "wallRefinementLayers")
            {
                if (wall_refinement_layers.has_value())
                {
                    fail(key.line, "Duplicate mesh wallRefinementLayers entry.");
                }

                wall_refinement_layers = take_number("a wall refinement layer count");
            }

            else if (key.text == "stepRefinementFactor")
            {
                if (!is_backward_facing_step)
                {
                    fail(key.line, "stepRefinementFactor is only valid for backwardFacingStep geometry.");
                }
                if (step_refinement_factor.has_value())
                {
                    fail(key.line, "Duplicate mesh stepRefinementFactor entry.");
                }

                step_refinement_factor = take_number("a finite step refinement factor");
            }
            else if (key.text == "stepRefinementLayers")
            {
                if (!is_backward_facing_step)
                {
                    fail(key.line, "stepRefinementLayers is only valid for backwardFacingStep geometry.");
                }
                if (step_refinement_layers.has_value())
                {
                    fail(key.line, "Duplicate mesh stepRefinementLayers entry.");
                }

                step_refinement_layers = take_number("a step refinement layer count");
            }
            else
            {
                fail(key.line, "Unsupported mesh entry '" + std::string(key.text) + "'.");
            }

            expect(TokenKind::Semicolon, "';'");
        }

        expect(TokenKind::RightBrace, "'}'");

        if (!cell_type_name.has_value() || !mesh_size.has_value())
        {
            fail_current("mesh requires cellType and size entries.");
        }

        CellType cell_type{};
        bool hybrid{};
        if (cell_type_name->text == "triangle")
        {
            cell_type = CellType::Triangle;
        }
        else if (cell_type_name->text == "quadrilateral")
        {
            cell_type = CellType::Quadrilateral;
        }
        else if (cell_type_name->text == "hybrid")
        {
            cell_type = CellType::Quadrilateral;
            hybrid = true;
        }
        else
        {
            fail(cell_type_name->line, "Unsupported mesh cellType '" + std::string(cell_type_name->text) + "'.");
        }

        if (mesh_size->number <= 0.0)
        {
            fail(mesh_size->line, "Mesh size must be finite and positive.");
        }

        AutomaticMeshingOptions automatic_options;
        if (automatic_meshing.has_value())
        {
            automatic_options.enabled = automatic_meshing->text == "true";
        }
        if (maximum_growth_rate.has_value())
        {
            if (!(maximum_growth_rate->number > 1.0))
            {
                fail(maximum_growth_rate->line, "maximumGrowthRate must be finite and greater than one.");
            }
            automatic_options.maximum_growth_rate = maximum_growth_rate->number;
        }

        BackwardFacingStepMeshingOptions step_options;
        if (wall_refinement_factor.has_value())
        {
            if (!(wall_refinement_factor->number > 0.0) || wall_refinement_factor->number > 1.0)
            {
                fail(wall_refinement_factor->line, "wallRefinementFactor must be finite and in (0, 1].");
            }
            automatic_options.wall_refinement_factor = wall_refinement_factor->number;
        }
        if (wall_refinement_layers.has_value())
        {
            automatic_options.wall_refinement_layers = positive_index(*wall_refinement_layers, "wallRefinementLayers");
        }
        if (step_refinement_factor.has_value())
        {
            if (!(step_refinement_factor->number > 0.0) || step_refinement_factor->number > 1.0)
            {
                fail(step_refinement_factor->line, "stepRefinementFactor must be finite and in (0, 1].");
            }
            step_options.step_refinement_factor = step_refinement_factor->number;
        }
        if (step_refinement_layers.has_value())
        {
            step_options.step_refinement_layers = positive_index(*step_refinement_layers, "stepRefinementLayers");
        }

        return {
            .generation =
                {
                    .mesh_size = mesh_size->number,
                    .cell_type = cell_type,
                    .hybrid = hybrid,
                },
            .automatic = automatic_options,
            .backward_facing_step = step_options,
            .rpa_nozzle = {},
        };
    }

    [[nodiscard]]
    ScalarBoundaryCondition parse_boundary_condition(const std::string_view boundary_name)
    {
        std::optional<Token> type;
        std::optional<double> value;
        std::optional<double> gradient;

        while (current_.kind != TokenKind::RightBrace)
        {
            const Token key{take_key("boundary '" + std::string(boundary_name) + "'")};

            if (key.text == "type")
            {
                if (type.has_value())
                {
                    fail(key.line, "Duplicate boundary-condition type entry.");
                }

                type = take_word("the boundary-condition type");
            }
            else if (key.text == "value")
            {
                if (value.has_value())
                {
                    fail(key.line, "Duplicate boundary-condition value entry.");
                }

                value = parse_uniform_scalar("boundary value");
            }
            else if (key.text == "gradient")
            {
                if (gradient.has_value())
                {
                    fail(key.line, "Duplicate boundary-condition gradient entry.");
                }

                gradient = parse_uniform_scalar("boundary gradient");
            }
            else
            {
                fail(key.line, "Unsupported boundary-condition entry '" + std::string(key.text) + "'.");
            }

            expect(TokenKind::Semicolon, "';'");
        }

        if (!type.has_value())
        {
            fail_current("Boundary '" + std::string(boundary_name) + "' requires a type entry.");
        }

        if (type->text == "fixedValue")
        {
            if (!value.has_value() || gradient.has_value())
            {
                fail_current("fixedValue requires exactly one uniform value entry.");
            }

            return {ScalarBoundaryConditionType::Dirichlet, *value};
        }

        if (type->text == "zeroGradient")
        {
            if (value.has_value() || gradient.has_value())
            {
                fail_current("zeroGradient does not accept value or gradient entries.");
            }

            return {ScalarBoundaryConditionType::Neumann, 0.0};
        }

        if (type->text == "fixedGradient")
        {
            if (value.has_value() || !gradient.has_value())
            {
                fail_current("fixedGradient requires exactly one uniform gradient entry.");
            }

            return {ScalarBoundaryConditionType::Neumann, *gradient};
        }

        fail(type->line, "Unsupported scalar boundary-condition type '" + std::string(type->text) + "' on boundary '" +
                             std::string(boundary_name) + "'.");
    }

    std::filesystem::path file_path_;
    std::string source_;
    std::size_t position_{};
    std::size_t line_{1};
    Token current_;
};

} // namespace

ControlInput read_control_dict(const std::filesystem::path &file_path)
{
    std::error_code filesystem_error;
    const bool file_exists{std::filesystem::exists(file_path, filesystem_error)};
    if (filesystem_error)
    {
        throw std::runtime_error(file_path.string() + ": Unable to inspect input file: " + filesystem_error.message());
    }
    if (!file_exists)
    {
        return {};
    }

    CaseParser parser{file_path};
    return parser.parse_control_dict();
}

CaseDictionary read_case_dictionary(const std::filesystem::path &path, const std::string_view object)
{
    CaseParser parser{path};
    return parser.parse_dictionary(object);
}

MeshInput read_mesh_dict(const std::filesystem::path &file_path)
{
    return read_mesh_dict_source(file_path, read_file(file_path));
}

MeshInput read_mesh_dict_source(const std::filesystem::path &file_path, std::string source)
{
    CaseParser parser{file_path, std::move(source)};
    MeshInput input{parser.parse_mesh_dict()};
    if (auto *nozzle = std::get_if<RpaNozzleGeometry>(&input.geometry); nozzle && nozzle->file.is_relative())
    {
        const auto directory{file_path.parent_path()};
        const auto case_directory{directory.filename() == "system" ? directory.parent_path() : directory};
        nozzle->file = std::filesystem::absolute(case_directory / nozzle->file).lexically_normal();
    }
    if (auto &field = input.rpa_nozzle_meshing.external_size_field_file; field && field->is_relative())
    {
        const auto directory{file_path.parent_path()};
        *field =
            std::filesystem::absolute((directory.filename() == "system" ? directory.parent_path() : directory) / *field)
                .lexically_normal();
    }
    return input;
}

ScalarFieldInput read_scalar_field(const std::filesystem::path &file_path)
{
    CaseParser parser{file_path};
    return parser.parse_scalar_field();
}

ScalarBoundaryConditions resolve_boundary_conditions(const Mesh &mesh, const ScalarFieldInput &field_input)
{
    const std::span<const BoundaryGroup> boundary_groups{mesh.boundary_groups()};
    std::vector<const ScalarBoundaryCondition *> conditions_by_id(boundary_groups.size(), nullptr);

    for (const NamedScalarBoundaryCondition &named_condition : field_input.boundary_conditions)
    {
        const auto group{std::ranges::find_if(boundary_groups, [&named_condition](const BoundaryGroup &candidate) {
            return candidate.name == named_condition.boundary_name;
        })};

        if (group == boundary_groups.end())
        {
            throw std::invalid_argument("Unknown Mesh boundary '" + named_condition.boundary_name + "'.");
        }

        if (conditions_by_id[group->id] != nullptr)
        {
            throw std::invalid_argument("Duplicate scalar condition for boundary '" + named_condition.boundary_name +
                                        "'.");
        }

        conditions_by_id[group->id] = &named_condition.condition;
    }

    std::vector<ScalarBoundaryCondition> ordered_conditions;
    ordered_conditions.reserve(boundary_groups.size());

    for (const BoundaryGroup &group : boundary_groups)
    {
        const ScalarBoundaryCondition *const condition{conditions_by_id[group.id]};

        if (condition == nullptr)
        {
            throw std::invalid_argument("Missing scalar condition for boundary '" + group.name + "'.");
        }

        ordered_conditions.push_back(*condition);
    }

    return ScalarBoundaryConditions{boundary_groups.size(), std::move(ordered_conditions)};
}

} // namespace cfd::input
