#pragma once

#include "cfd/compressible/ConservativeField.hpp"
#include "cfd/geometry/AxisymmetricReconstructionGeometry.hpp"
#include "cfd/math/Vector2.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace cfd
{

/// Conservative slopes in the axial and radial directions.
struct ConservativeGradient
{
    ConservativeState dx{};
    ConservativeState dr{};
};

enum class EulerAxisReconstruction : std::uint8_t
{
    Unconstrained,
    Regular
};

/// Unlimited reconstruction from axisymmetric volume means on a fixed mesh.
///
/// The operator owns its geometry and stencils. All inputs and outputs are in
/// the original cell ordering. Rebuild the operator if the mesh changes.
/// Stencils use real cells only, including near physical boundaries and the axis.
/// This operator supplies neither boundary traces nor positivity guarantees.
class AxisymmetricEulerReconstruction
{
  public:
    /// Precomputes inverse-distance weighted stencils, expanding by one ring
    /// when the first ring cannot resolve the gradient.
    /// The Regular choice enforces parity in cells touching r=0, including
    /// triangles touching it at a vertex. It preserves their volume means.
    explicit AxisymmetricEulerReconstruction(const AxisymmetricGeometry &geometry,
                                             EulerAxisReconstruction axis = EulerAxisReconstruction::Unconstrained);

    [[nodiscard]] const AxisymmetricReconstructionGeometry &geometry() const noexcept
    {
        return geometry_;
    }

    /// Fill a caller-owned workspace without allocation. Wrong cardinalities or
    /// nonfinite means throw std::invalid_argument before writing to the workspace.
    /// Arithmetic overflow throws std::runtime_error and may leave partial output.
    void compute_gradients(const ConservativeField &means, std::span<ConservativeGradient> gradients) const;

    /// Evaluate a conservative point state. The supplied mean and gradient must
    /// belong to this cell. The point can be on a face or inside the cell.
    /// Throws std::out_of_range for an invalid cell, std::invalid_argument for
    /// nonfinite data or negative radius, and std::runtime_error for overflow.
    /// Thermodynamic conversion is a separate operation on the returned state.
    [[nodiscard]] ConservativeState evaluate(Index cell, const ConservativeState &mean,
                                             const ConservativeGradient &gradient, Point2 point) const;

  private:
    struct StencilEntry
    {
        Index cell{invalid_index};
        Vector2 coefficient{};
    };

    AxisymmetricReconstructionGeometry geometry_;
    std::vector<Index> offsets_;
    std::vector<StencilEntry> stencil_;
    std::vector<Index> axis_cells_;
};

} // namespace cfd
