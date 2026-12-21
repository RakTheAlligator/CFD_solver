#pragma once

#include "cfd/compressible/viscous/AxisymmetricPhysicalGradients.hpp"

#include <array>
#include <optional>
#include <span>
#include <variant>
#include <vector>

namespace cfd
{

class AxisymmetricGeometry;
class EulerBoundaryConditions;
enum class EulerBoundaryConditionType : std::uint8_t;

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

enum class ViscousOpenBoundary : std::uint8_t
{
    Inlet,
    Outlet,
    Farfield
};

using ViscousWallPatch = std::variant<ViscousAxis, NoSlipWall, ViscousOpenBoundary>;

/// Model compatibility on a named patch before any geometry-dependent checks.
[[nodiscard]] bool viscous_patch_compatible(EulerBoundaryConditionType convective,
                                            const ViscousWallPatch &viscous) noexcept;

struct PhysicalOpenTrace
{
    PhysicalPrimitives value;
    double normal_mach{}; ///< Normal Mach of the actual Euler trace, outward convention.
};

struct PhysicalBoundarySample
{
    PhysicalGradientSample state;
    bool insulated{};
};

enum class WallNormalGradient : std::uint8_t
{
    OneCell,           ///< Linear Dirichlet formula from a volume mean.
    PolynomialMoments, ///< Three normal layers and three tangential strips.
    ProjectedOwner     ///< Correct the existing owner polynomial along the physical normal.
};

struct ViscousWallConfiguration
{
    std::span<const ViscousWallPatch> patches;
    WallNormalGradient normal_gradient{WallNormalGradient::PolynomialMoments};
};

/// Prepared stationary wall and open gradients on a fixed meridional mesh.
/// The mesh must stay alive and unchanged. Boundary data and stencils are owned.
class AxisymmetricViscousWalls
{
  public:
    AxisymmetricViscousWalls(const AxisymmetricGeometry &geometry,
                             const detail::AxisymmetricEulerQuadrature &quadrature,
                             ViscousWallConfiguration configuration);

    [[nodiscard]] static PhysicalGradientBasis validate(const Mesh &mesh, ViscousWallConfiguration configuration);
    void require_compatible(const EulerBoundaryConditions &convective) const;
    [[nodiscard]] bool is_wall(Index face) const noexcept;
    [[nodiscard]] bool is_open(Index face) const noexcept;

    [[nodiscard]] bool has_open() const noexcept
    {
        return has_open_;
    }

    [[nodiscard]] std::size_t storage_bytes() const noexcept;

    /// State-independent cell inputs to the prepared solid-wall moment fit.
    /// Projected-owner walls have no moment rows. The view borrows this object.
    [[nodiscard]] std::span<const Index> moment_cells(Index face) const;

    [[nodiscard]] std::span<const ViscousWallPatch> patches() const noexcept
    {
        return patches_;
    }

    /// A solid-face sample in the prepared quadrature order. The owner sample
    /// provides the adiabatic temperature and tangential derivative. Means are
    /// in cell order for this mesh. Stokes hoop strain is zero at a fixed wall.
    [[nodiscard]] PhysicalGradientSample sample(Index face, Index point, std::span<const PhysicalPrimitives> means,
                                                PhysicalGradientSample owner) const;

    /// Incoming open traces use a normal Dirichlet correction; outgoing traces
    /// retain tangential gradients and set the three normal derivatives to zero.
    [[nodiscard]] PhysicalBoundarySample boundary_sample(Index face, Index point, double radius,
                                                         std::span<const PhysicalPrimitives> means,
                                                         PhysicalGradientSample owner,
                                                         const PhysicalOpenTrace *open = nullptr) const;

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
        double inverse_distance{};
        std::optional<ViscousOpenBoundary> open;
    };

    BorrowedMesh mesh_;
    std::vector<Index> face_to_wall_;
    std::vector<Wall> walls_;
    std::vector<ViscousWallPatch> patches_;
    bool has_open_{};
};

} // namespace cfd
