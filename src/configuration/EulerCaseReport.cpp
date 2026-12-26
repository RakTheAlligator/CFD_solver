#include "EulerCaseReport.hpp"

#include "cfd/compressible/viscous/ViscousTemperatureContract.hpp"

#include <array>
#include <charconv>
#include <iomanip>
#include <limits>
#include <locale>
#include <ostream>
#include <ranges>
#include <stdexcept>
#include <type_traits>

namespace cfd::configuration
{
namespace
{
constexpr std::string_view ns_scope{
    "Experimental laminar physical-time scope. Preparation checks initial assembly, including thermal admissibility."};
constexpr std::string_view constant_thermal_scope{
    "Experimental ConstantTransport thermal evaluation. The corrected gradient and Fourier flux are unchanged. "
    "General positivity, monotonicity and wall accuracy remain unqualified."};

std::string_view name(const Qualification status)
{
    switch (status)
    {
    case Qualification::Reference:
        return "Reference";
    case Qualification::Verified:
        return "Verified";
    case Qualification::Experimental:
        return "Experimental";
    case Qualification::Unsupported:
        return "Unsupported";
    }
    return "Unknown";
}

bool modified(const Parameter &p)
{
    return p.active && p.input_line != 0 && !p.required && p.value != p.default_value;
}

void value(std::ostream &out, const ParameterValue &data, const bool json)
{
    std::visit(
        [&](const auto &v) {
            using T = std::remove_cvref_t<decltype(v)>;
            if constexpr (std::is_same_v<T, std::monostate>)
                out << (json ? "null" : "—");
            else if constexpr (std::is_same_v<T, bool>)
                out << (v ? "true" : "false");
            else if constexpr (std::is_same_v<T, std::string>)
            {
                if (json)
                    write_json_string(out, v);
                else
                    out << v;
            }
            else if constexpr (std::is_same_v<T, double>)
            {
                std::array<char, 32> digits{};
                const auto result{std::to_chars(digits.data(), digits.data() + digits.size(), v)};
                if (result.ec != std::errc{})
                    throw std::runtime_error("Unable to format an Euler configuration value.");
                out.write(digits.data(), result.ptr - digits.data());
            }
            else
                out << v;
        },
        data);
}

void key_string(std::ostream &out, const std::string_view key, const std::string_view text)
{
    write_json_string(out, key);
    out << ':';
    write_json_string(out, text);
}

std::string_view origin(const Parameter &p)
{
    if (p.derived)
        return "derived";
    if (p.input_line != 0)
        return "input";
    return p.active ? "default" : "none";
}

bool uses_ignored_input(const Parameter &p)
{
    return !p.active && p.input_line > 0;
}

bool uses_experimental_irs(const Parameter &p)
{
    return p.active && p.key == "residualSmoothing/type" && p.qualification == Qualification::Experimental;
}

constexpr std::string_view irs_qualification{
    "ImplicitJacobi is experimental. Stability and acceleration depend on the mesh, CFL and filter settings. "
    "See docs/AxisymmetricEulerSteadyIRSCampaign.md for the tested configurations."};

bool uses_experimental_scalar_lusgs(const Parameter &p)
{
    return p.active && p.key == "pseudoTime/method" && p.qualification == Qualification::Experimental;
}

constexpr std::string_view scalar_lusgs_qualification{
    "ScalarLUSGS is experimental. The qualified CFL settings depend on the mesh, reconstruction and flow. "
    "See docs/AxisymmetricEulerScalarLuSgsIntegration.md for the tested configurations."};

bool selected(const std::span<const Parameter> parameters, const std::string_view key, const std::string_view choice)
{
    return std::ranges::any_of(parameters, [&](const Parameter &p) {
        const auto *value = std::get_if<std::string>(&p.value);
        return p.active && p.key == key && value != nullptr && *value == choice;
    });
}

constexpr std::string_view wall_reconstruction_qualification{
    "MeanVariance is experimental on uniform axis-touching QUAD tubes with selected axial or cylindrical SlipWalls. "
    "Inclined walls and nonuniform rings are outside the exposed scope. Inclined corner dynamics remain unqualified. "
    "Weak-Mach amplification persists, and limiting or contraction can break an exact wall trace. "
    "Closed steady convergence is unqualified. "
    "See docs/EulerBoundaryCompatibleReconstructionIntegration.md."};

constexpr std::string_view steady_hllc_qualification{
    "Stationary HLLC is experimental with ForwardEulerLocal and no IRS. "
    "See docs/AxisymmetricEulerSteadyHllcIntegration.md for the qualified cases."};

std::string_view flux_qualification(const std::span<const Parameter> parameters)
{
    if (selected(parameters, "convection/flux", "AUSMPlusUp"))
        return "AUSM+-up is experimental with policy Reject and an explicit reference Mach. Steady runs require "
               "ForwardEulerLocal and no IRS. See docs/AxisymmetricEulerAusmPlusUpIntegration.md for the tested "
               "configurations and scientific limits.";
    if (selected(parameters, "convection/flux", "SLAU2"))
        return "SLAU2 is experimental with policy Reject. Steady runs require ForwardEulerLocal and no IRS. "
               "See docs/AxisymmetricEulerSlau2Integration.md for the qualified cases.";
    if (selected(parameters, "convection/flux", "HLLE"))
        return "HLLE is experimental. In steady runs it requires ForwardEulerLocal and no IRS. "
               "See docs/AxisymmetricEulerHlleIntegration.md for the qualified cases.";
    if (selected(parameters, "convection/fallback", "HLLE"))
        return "HLLC with HLLE fallback is experimental and supported for transient runs. "
               "See docs/AxisymmetricEulerHlleIntegration.md for the qualified cases.";
    if (selected(parameters, "solver/regime", "Steady") && selected(parameters, "convection/flux", "HLLC"))
        return steady_hllc_qualification;
    return {};
}
} // namespace

void write_json_string(std::ostream &out, const std::string_view text)
{
    constexpr std::string_view hex{"0123456789abcdef"};
    out.put('"');
    for (const unsigned char ch : text)
    {
        if (ch == '"' || ch == '\\')
            out.put('\\').put(static_cast<char>(ch));
        else if (ch < 32)
            out << "\\u00" << hex.at(ch / 16U) << hex.at(ch % 16U);
        else
            out.put(static_cast<char>(ch));
    }
    out.put('"');
}

void print_euler_parameters(std::ostream &out, const std::span<const Parameter> parameters, const bool catalogue,
                            const ParameterView view)
{
    std::string_view previous;
    for (const auto &p : parameters)
    {
        if (!catalogue &&
            ((view == ParameterView::Active && !p.active) || (view == ParameterView::Modified && !modified(p))))
            continue;
        if (p.file != previous)
        {
            out << '\n' << p.file << '\n';
            previous = p.file;
        }
        out << "  " << std::left << std::setw(39) << p.key;
        if (catalogue)
        {
            if (p.required)
                out << "required";
            else
                value(out, p.default_value, false);
            if (!p.active_when.empty())
                out << " (requires " << p.active_when << ')';
            for (const auto &choice : p.choices)
                out << "  " << choice.name << " [" << name(choice.qualification) << ']';
        }
        else if (!p.active)
            out << "Inactive";
        else
        {
            value(out, p.value, false);
            if (!p.units.empty())
                out << ' ' << p.units;
            out << "  [" << origin(p) << (modified(p) ? ", modified" : "") << ']';
            if (p.qualification == Qualification::Experimental)
                out << "  Experimental";
        }
        out << '\n';
    }
    if (catalogue && std::ranges::none_of(parameters, [](const auto &p) { return p.key == "transport/mu"; }))
        out << '\n' << wall_reconstruction_qualification << '\n';
}

void write_euler_config_json(std::ostream &out, const std::span<const Parameter> parameters,
                             const std::string_view case_name, const PreparedMeshReport *mesh, const bool catalogue)
{
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10) << std::boolalpha;
    out << "{\n\"schemaVersion\":1,";
    key_string(out, "kind", catalogue ? "catalogue" : "resolved");
    out << ',';
    key_string(out, "case", case_name);
    out << ",\n\"build\":{";
    key_string(out, "version", CFD_CASE_VERSION);
    out << ',';
    key_string(out, "configureGitRevision", CFD_CASE_REVISION);
    out << ',';
    key_string(out, "configureGitWorktree", CFD_CASE_GIT_STATE);
    out << ',';
    key_string(out, "configuration", CFD_CASE_BUILD_CONFIGURATION);
    out << ',';
    key_string(out, "compiler", CFD_CASE_COMPILER);
    out << "},\n\"mesh\":";
    if (mesh != nullptr)
    {
        const auto &s{mesh->statistics};
        out << "{\"nodes\":" << mesh->nodes << ",\"cells\":" << mesh->cells << ",\"faces\":" << mesh->faces
            << ",\"triangles\":" << s.triangle_cell_count << ",\"quadrilaterals\":" << s.quadrilateral_cell_count
            << ",\"internalFaces\":" << s.internal_face_count << ",\"boundaryFaces\":" << s.boundary_face_count
            << ",\"meridionalArea\":" << s.total_cell_area << ",\"minimumQuality\":" << s.cell_quality.minimum
            << ",\"meanQuality\":" << s.cell_quality.mean << ',';
        key_string(out, "orderedMeshAndBoundaryFingerprint", mesh->identity);
        out << '}';
    }
    else
        out << "null";
    if (mesh != nullptr && mesh->navier_stokes)
    {
        const auto &p{*mesh->navier_stokes};
        out << ",\n\"initialAssembly\":{\"physicalTime\":" << p.time << ",\"accepted\":" << p.accepted
            << ",\"rejected\":" << p.rejected << ",\"minimumDensity\":" << p.minimum_density
            << ",\"minimumPressure\":" << p.minimum_pressure << ",\"combinedStep\":" << p.combined_step
            << ",\"convectiveStep\":" << p.convective_step << ",\"diffusiveStep\":";
        if (p.diffusive_step)
            out << *p.diffusive_step;
        else
            out << "null";
        out << '}';
    }
    out << ",\n\"warnings\":[";
    const bool ignored_initial_condition{!catalogue && std::ranges::any_of(parameters, uses_ignored_input)};
    if (ignored_initial_condition)
        write_json_string(
            out, "The retained 0/initialConditions entries are inactive because a checkpoint supplies the field.");
    bool has_warning{ignored_initial_condition};
    if (!catalogue && std::ranges::any_of(parameters, uses_experimental_irs))
    {
        if (ignored_initial_condition)
            out << ',';
        write_json_string(out, irs_qualification);
        has_warning = true;
    }
    if (!catalogue && std::ranges::any_of(parameters, uses_experimental_scalar_lusgs))
    {
        if (has_warning)
            out << ',';
        write_json_string(out, scalar_lusgs_qualification);
        has_warning = true;
    }
    const bool laminar{
        selected(parameters, "physics/equations", "NavierStokesLaminar") ||
        (catalogue && std::ranges::any_of(parameters, [](const auto &p) { return p.key == "transport/mu"; }))};
    if ((!laminar && catalogue) || selected(parameters, "boundaryReconstruction/type", "MeanVariance"))
    {
        if (has_warning)
            out << ',';
        write_json_string(out, wall_reconstruction_qualification);
        has_warning = true;
    }
    if (const auto warning{flux_qualification(parameters)}; !catalogue && !warning.empty())
    {
        if (has_warning)
            out << ',';
        write_json_string(out, warning);
        has_warning = true;
    }
    if (laminar)
    {
        if (has_warning)
            out << ',';
        write_json_string(out, ns_scope);
        if (!catalogue && selected(parameters, "viscous/temperatureEvaluation",
                                   to_string(ViscousTemperatureContract::ConstantTransport)))
        {
            out << ',';
            write_json_string(out, constant_thermal_scope);
        }
    }
    out << "],\n\"parameters\":[";
    bool first{true};
    for (const auto &p : parameters)
    {
        out << (first ? "\n{" : ",\n{");
        first = false;
        key_string(out, "file", p.file);
        out << ',';
        key_string(out, "key", p.key);
        out << ',';
        key_string(out, "type", p.type);
        out << ',';
        key_string(out, "description", p.description);
        out << ',';
        key_string(out, "units", p.units);
        out << ',';
        key_string(out, "constraint", p.constraint);
        out << ',';
        key_string(out, "activeWhen", p.active_when);
        out << ',';
        key_string(out, "qualification", name(p.qualification));
        out << ",\"required\":" << p.required << ",\"default\":";
        value(out, p.default_value, true);
        if (!catalogue)
        {
            out << ",\"active\":" << p.active << ",\"modified\":" << modified(p) << ",\"inputLine\":" << p.input_line
                << ',';
            key_string(out, "origin", origin(p));
            out << ",\"value\":";
            value(out, p.value, true);
        }
        out << ",\"choices\":[";
        bool first_choice{true};
        for (const auto &choice : p.choices)
        {
            out << (first_choice ? "{" : ",{");
            first_choice = false;
            key_string(out, "value", choice.name);
            out << ',';
            key_string(out, "qualification", name(choice.qualification));
            out << '}';
        }
        out << "]}";
    }
    out << "\n]}\n";
}

void write_case_summary(std::ostream &out, const std::span<const Parameter> parameters,
                        const std::string_view case_name, const bool laminar, const PreparedMeshReport *mesh,
                        const ParameterView view)
{
    out.imbue(std::locale::classic());
    out << "============================================================\n"
        << (laminar ? " CFD SOLVER — LAMINAR NAVIER–STOKES CASE\n" : " CFD SOLVER — EULER CASE\n") << " " << case_name
        << " | " << CFD_CASE_BUILD_CONFIGURATION << " | " << CFD_CASE_REVISION << " (at configure time)\n"
        << "============================================================\n";
    if (mesh != nullptr)
    {
        out << "Prepared mesh    " << mesh->cells << " cells, " << mesh->faces << " faces, " << mesh->nodes
            << " nodes\nMinimum quality  ";
        value(out, mesh->statistics.cell_quality.minimum, false);
        out << '\n';
    }
    else
        out << "Configuration validated. Mesh and checkpoint compatibility pending preparation.\n";
    if (laminar)
        out << ns_scope << '\n';
    if (selected(parameters, "viscous/temperatureEvaluation", to_string(ViscousTemperatureContract::ConstantTransport)))
        out << constant_thermal_scope << '\n';
    if (mesh != nullptr && mesh->navier_stokes)
    {
        const auto &p{*mesh->navier_stokes};
        out << "Prepared state    t=" << std::setprecision(std::numeric_limits<double>::max_digits10) << p.time
            << " s, accepted=" << p.accepted << ", rejected=" << p.rejected << ", rho_min=" << p.minimum_density
            << ", p_min=" << p.minimum_pressure << '\n'
            << "Step estimates    combined=" << p.combined_step << " s, convective=" << p.convective_step << " s";
        if (p.diffusive_step)
            out << ", diffusive=" << *p.diffusive_step << " s";
        out << '\n';
    }
    if (std::ranges::any_of(parameters, uses_ignored_input))
        out << "The retained uniform initial field is inactive because a checkpoint supplies the field.\n";
    if (std::ranges::any_of(parameters, uses_experimental_irs))
        out << irs_qualification << '\n';
    if (std::ranges::any_of(parameters, uses_experimental_scalar_lusgs))
        out << scalar_lusgs_qualification << '\n';
    if (selected(parameters, "boundaryReconstruction/type", "MeanVariance"))
        out << wall_reconstruction_qualification << '\n';
    if (const auto warning{flux_qualification(parameters)}; !warning.empty())
        out << warning << '\n';
    print_euler_parameters(out, parameters, false, view);
}
} // namespace cfd::configuration
