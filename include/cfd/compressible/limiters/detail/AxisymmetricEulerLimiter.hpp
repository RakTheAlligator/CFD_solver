#pragma once

#include "cfd/compressible/reconstruction/AxisymmetricEulerReconstruction.hpp"

#include <array>
#include <span>
#include <vector>

namespace cfd::detail
{

class AxisymmetricEulerQuadrature;

using EulerLimiterValues = std::array<long double, 4>;

/// One component over either flux or source points. The four counts are
/// y < 1, 1 <= y < 2, y >= 2, and zero increment (undefined ratio).
struct EulerLimiterRatios
{
    std::array<Index, 4> count{};
    long double limiting_ratio{}; ///< Ratio at the lowest regularized coefficient.
    double minimum_coefficient{1};
    Index point{invalid_index}; ///< Local index in the corresponding point family.
};

/// Cell envelope in the coordinates being limited, with radial momentum
/// divided by radius for the polynomial parity basis.
struct EulerLimiterCell
{
    EulerLimiterValues lower{}, upper{};
    std::array<double, 4> coefficient{};
    std::array<EulerLimiterRatios, 4> face_ratios{}, source_ratios{};
};

/// Optional experimental hypothesis in the existing limiting coordinates.
/// A factor of one leaves the corresponding interval unchanged.
struct EulerWallBoundSample
{
    Index cell{};
    double axial_factor{1}, radial_factor{1};
};

struct EulerLimiterEnvelope
{
    EulerLimiterValues lower{}, upper{};
};

/// Owns mesh-only support for one limiter on a fixed Euler discretization.
/// Bounds include self and the selected real-cell neighborhood. Every face and geometric-source
/// quadrature point participates. A single factor scales both slopes of each
/// component, leaving the cell mean and the parity of the basis intact.
class AxisymmetricEulerLimiter
{
  public:
    /// Geometry, fit and quadrature must have been constructed for the same mesh.
    AxisymmetricEulerLimiter(const AxisymmetricGeometry &geometry, const AxisymmetricEulerReconstruction &fit,
                             const AxisymmetricEulerQuadrature &quadrature, EulerReconstructionLimiterOptions options,
                             std::span<const EulerWallBoundSample> wall_samples = {});

    /// Verification of envelope construction without modifying any slopes.
    void inspect_bounds(const ConservativeField &field, std::span<EulerLimiterEnvelope> envelopes) const;

    /// Expects gradients of this reconstruction and field in mesh order.
    /// Optional diagnostics must have one record per cell and disjoint storage.
    /// Bad cardinality or overlap is rejected before modification. A failure
    /// due to nonfinite data may leave an incomplete output.
    void apply(const ConservativeField &field, std::span<ConservativeGradient> gradients,
               std::span<EulerLimiterCell> diagnostics = {}) const;

  private:
    struct CellStencil
    {
        Index neighbor_start{}, odd_neighbor_start{}, point_start{}, source_start{};
        EulerLimiterValues epsilon{};
        double inverse_mean_radius{};
    };

    using CoefficientFunction = double (*)(long double, long double, long double);

    [[nodiscard]] EulerLimiterValues mean(const ConservativeField &field, Index cell) const;

    template <bool Enriched, class Visit> void visit_bounds_impl(const ConservativeField &field, Visit visit) const;
    template <class Visit> void visit_bounds(const ConservativeField &field, Visit visit) const;

    CoefficientFunction coefficient_;
    std::vector<EulerWallBoundSample> wall_samples_;
    std::vector<CellStencil> cells_;
    std::vector<Index> neighbors_;
    // Even coordinates first, then the radial-momentum coordinates.
    std::vector<std::array<Vector2, 2>> points_;
};

} // namespace cfd::detail
