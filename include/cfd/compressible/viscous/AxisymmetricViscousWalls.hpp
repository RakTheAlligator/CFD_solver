#pragma once

#include "cfd/compressible/viscous/AxisymmetricPhysicalGradients.hpp"

#include <array>
#include <span>
#include <variant>
#include <vector>

namespace cfd
{

class AxisymmetricGeometry;
class EulerBoundaryConditions;

namespace detail
{
class AxisymmetricEulerQuadrature;
}

struct ViscousAxis
{
};

struct AdiabaticWall
{
};

struct IsothermalWall
{
    double temperature;
};

struct NoSlipWall
{
    std::variant<AdiabaticWall, IsothermalWall> thermal;
};

using ViscousWallPatch = std::variant<ViscousAxis, NoSlipWall>;

enum class WallNormalGradient : std::uint8_t
{
    OneCell,          ///< Linear Dirichlet formula from a volume mean.
    PolynomialMoments ///< Three normal layers and three tangential strips.
};

struct ViscousWallConfiguration
{
    std::span<const ViscousWallPatch> patches;
    WallNormalGradient normal_gradient{WallNormalGradient::PolynomialMoments};
};

/// Prepared stationary wall gradients for complete axis-aligned tensor QUAD grids.
/// The mesh must stay alive and unchanged. Boundary data and stencils are owned.
class AxisymmetricViscousWalls
{
  public:
    AxisymmetricViscousWalls(const AxisymmetricGeometry &geometry,
                             const detail::AxisymmetricEulerQuadrature &quadrature,
                             ViscousWallConfiguration configuration);

    [[nodiscard]] static PhysicalGradientBasis validate(const Mesh &mesh, ViscousWallConfiguration configuration);
    void require_impermeable(const EulerBoundaryConditions &convective) const;
    [[nodiscard]] bool is_wall(Index face) const noexcept;
    [[nodiscard]] std::size_t storage_bytes() const noexcept;

    /// A solid-face sample in the prepared quadrature order. The owner sample
    /// provides the adiabatic temperature and tangential derivative. Means are
    /// in cell order for this mesh. Stokes hoop strain is zero at a fixed wall.
    [[nodiscard]] PhysicalGradientSample sample(Index face, Index point, std::span<const PhysicalPrimitives> means,
                                                PhysicalGradientSample owner) const;

  private:
    struct Weights
    {
        std::array<double, 9> even{}, radial{};
    };

    struct Wall
    {
        std::array<Index, 9> cells{};
        std::array<Weights, 2> weights;
        Vector2 normal;
        std::variant<AdiabaticWall, IsothermalWall> thermal;
        Index count{};
    };

    BorrowedMesh mesh_;
    std::vector<Index> face_to_wall_;
    std::vector<Wall> walls_;
    std::vector<bool> axes_;
};

} // namespace cfd
