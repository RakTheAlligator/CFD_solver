#pragma once

#include "cfd/compressible/solvers/AxisymmetricEulerSolver.hpp"
#include "cfd/compressible/solvers/AxisymmetricEulerSteadySolver.hpp"
#include "cfd/input/OpenFOAMCaseReader.hpp"
#include "cfd/mesh/MeshBuilder.hpp"

#include <filesystem>
#include <iosfwd>
#include <variant>

namespace cfd::configuration
{

enum class Qualification : std::uint8_t
{
    Reference,
    Verified,
    Experimental,
    Unsupported
};
enum class StartMethod : std::uint8_t
{
    Uniform,
    Restart,
    InitializeFrom
};

using ParameterValue = std::variant<std::monostate, bool, Index, double, std::string>;

struct ParameterChoice
{
    std::string_view name;
    Qualification qualification;
};

struct Parameter
{
    std::string file, key;
    std::string_view type, description, units, constraint, active_when;
    Qualification qualification;
    std::vector<ParameterChoice> choices;
    ParameterValue value, default_value;
    std::size_t input_line{};
    bool active{}, required{}, derived{};
};

struct InputDocument
{
    std::filesystem::path relative_path;
    std::string source;
};

struct NamedEulerBoundary
{
    std::string name;
    EulerBoundaryCondition condition;
};

struct TransientCaseOptions
{
    AxisymmetricEulerOptions solver;
    double final_time{};
    Index monitor_every{1};
};

struct SteadyViscousCaseOptions
{
    double tolerance{1e-10};
    Index maximum_iterations{80};
    Index monitor_every{1};
};

struct AnnularTensorMesh
{
    double length{}, inner_radius{}, outer_radius{};
    Index axial_cells{}, radial_cells{};
};

struct Initialization
{
    StartMethod method{StartMethod::Uniform};
    PrimitiveState uniform;
    std::filesystem::path checkpoint;
};

struct OutputOptions
{
    bool write_fields{true};
    Index field_every{};
    Index checkpoint_every{};
    bool final_checkpoint{false};
    Index stop_after{}; ///< Accepted steps/iterations in this process only. Zero means no segment cap.
};

struct EulerCaseSettings
{
    input::MeshInput mesh;
    CaloricallyPerfectGas gas;
    std::vector<NamedEulerBoundary> boundaries;
    std::variant<TransientCaseOptions, EulerLocalSteadyOptions, SteadyViscousCaseOptions> solver;
    Initialization initialization;
    OutputOptions output;
    bool uniform_tensor{};
    std::optional<AnnularTensorMesh> annulus{};
};

/// The validated configuration owns the settings used for construction and their read-only presentation.
class EulerCase
{
  public:
    [[nodiscard]] const EulerCaseSettings &settings() const noexcept
    {
        return settings_;
    }

    [[nodiscard]] const std::filesystem::path &directory() const noexcept
    {
        return directory_;
    }

    [[nodiscard]] std::span<const Parameter> parameters() const noexcept
    {
        return parameters_;
    }

    [[nodiscard]] std::span<const InputDocument> inputs() const noexcept
    {
        return inputs_;
    }

  private:
    friend EulerCase read_euler_case(const std::filesystem::path &directory);
    EulerCase(EulerCaseSettings settings, std::filesystem::path directory, std::vector<Parameter> parameters,
              std::vector<InputDocument> inputs);

    EulerCaseSettings settings_;
    std::filesystem::path directory_;
    std::vector<Parameter> parameters_;
    std::vector<InputDocument> inputs_;
};

[[nodiscard]] EulerCase read_euler_case(const std::filesystem::path &directory);
[[nodiscard]] std::vector<Parameter> euler_case_catalogue();
/// Reuse the built-in mesher, separating its r=0 wall edges before topology construction.
[[nodiscard]] MeshBuildResult build_euler_case_mesh(const input::MeshInput &options, bool uniform_tensor = false);
[[nodiscard]] MeshBuildResult build_annular_case_mesh(const AnnularTensorMesh &options);
[[nodiscard]] EulerBoundaryConditions resolve_euler_boundaries(const Mesh &mesh,
                                                               std::span<const NamedEulerBoundary> conditions);

} // namespace cfd::configuration
