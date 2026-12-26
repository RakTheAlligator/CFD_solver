#pragma once

#include "cfd/compressible/transport/ConstantMolecularTransport.hpp"
#include "cfd/compressible/viscous/AxisymmetricViscousWalls.hpp"
#include "cfd/compressible/viscous/ViscousTemperatureContract.hpp"
#include "cfd/configuration/EulerCase.hpp"

namespace cfd::configuration
{

using CompressibleCaseSettings = EulerCaseSettings;

struct EulerModel
{
};

enum class CheckpointSourceModel : std::uint8_t
{
    Euler,
    NavierStokesLaminar
};

struct NavierStokesFieldImport
{
    CheckpointSourceModel source;
    std::vector<NamedEulerBoundary> euler_boundaries;
};

struct LaminarNavierStokesModel
{
    ConstantMolecularTransport transport;
    WallNormalGradient wall_normal_gradient;
    /// Ordered like CompressibleCaseSettings::boundaries before mesh binding.
    std::vector<ViscousWallPatch> patches;
    std::optional<NavierStokesFieldImport> field_import{};
    ViscousTemperatureContract temperature_contract{ViscousTemperatureContract::PositiveTrace};
};

using CompressiblePhysics = std::variant<EulerModel, LaminarNavierStokesModel>;

enum class CompressibleCaseUse : std::uint8_t
{
    Case,
    Verification ///< Also permits an explicitly declared laminar model with both coefficients zero.
};

struct CaseReadTimings
{
    double dictionary_seconds{}; ///< File access and dictionary syntax parsing.
    double resolution_seconds{}; ///< Resolution and semantic validation are performed together.
};

/// Resolved input and its presentation. Model-specific constraints are checked by the reader.
class CompressibleCase
{
  public:
    [[nodiscard]] const CompressibleCaseSettings &settings() const noexcept
    {
        return settings_;
    }

    [[nodiscard]] const CompressiblePhysics &physics() const noexcept
    {
        return physics_;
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

    /// Returns owned laws in boundary ID order. The operator validates geometry and builds stencils at setup.
    [[nodiscard]] std::vector<ViscousWallPatch> resolve_viscous_patches(const Mesh &mesh) const;

  private:
    friend CompressibleCase read_compressible_case(const std::filesystem::path &directory, CompressibleCaseUse use,
                                                   CaseReadTimings *timings);
    CompressibleCase(CompressibleCaseSettings settings, CompressiblePhysics physics, std::filesystem::path directory,
                     std::vector<Parameter> parameters, std::vector<InputDocument> inputs);

    CompressibleCaseSettings settings_;
    CompressiblePhysics physics_;
    std::filesystem::path directory_;
    std::vector<Parameter> parameters_;
    std::vector<InputDocument> inputs_;
};

[[nodiscard]] CompressibleCase read_compressible_case(const std::filesystem::path &directory,
                                                      CompressibleCaseUse use = CompressibleCaseUse::Case,
                                                      CaseReadTimings *timings = nullptr);
/// Catalogue of the same model-specific entries and choices used by the case reader.
[[nodiscard]] std::vector<Parameter> navier_stokes_case_catalogue();

} // namespace cfd::configuration
