#pragma once

#include "cfd/compressible/transport/ConstantMolecularTransport.hpp"
#include "cfd/compressible/viscous/AxisymmetricViscousWalls.hpp"
#include "cfd/configuration/EulerCase.hpp"

namespace cfd::configuration
{

using CompressibleCaseSettings = EulerCaseSettings;

struct EulerModel
{
};

struct LaminarNavierStokesModel
{
    ConstantMolecularTransport transport;
    WallNormalGradient wall_normal_gradient;
    /// Ordered like CompressibleCaseSettings::boundaries before mesh binding.
    std::vector<ViscousWallPatch> patches;
};

using CompressiblePhysics = std::variant<EulerModel, LaminarNavierStokesModel>;

enum class CompressibleCaseUse : std::uint8_t
{
    Case,
    Verification ///< Also permits an explicitly declared laminar model with both coefficients zero.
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
    friend CompressibleCase read_compressible_case(const std::filesystem::path &directory, CompressibleCaseUse use);
    CompressibleCase(CompressibleCaseSettings settings, CompressiblePhysics physics, std::filesystem::path directory,
                     std::vector<Parameter> parameters, std::vector<InputDocument> inputs);

    CompressibleCaseSettings settings_;
    CompressiblePhysics physics_;
    std::filesystem::path directory_;
    std::vector<Parameter> parameters_;
    std::vector<InputDocument> inputs_;
};

/// Internal configuration entry point. The historical Euler application uses read_euler_case.
[[nodiscard]] CompressibleCase read_compressible_case(const std::filesystem::path &directory,
                                                      CompressibleCaseUse use = CompressibleCaseUse::Case);

} // namespace cfd::configuration
