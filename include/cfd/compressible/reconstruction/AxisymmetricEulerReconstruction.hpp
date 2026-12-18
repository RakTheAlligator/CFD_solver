#pragma once

#include "cfd/compressible/state/ConservativeField.hpp"
#include "cfd/geometry/AxisymmetricReconstructionGeometry.hpp"
#include "cfd/math/Vector2.hpp"
#include "cfd/numerics/limiters/ReconstructionLimiter.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace cfd
{

namespace detail
{
class AxisymmetricEulerLimiter;
class AxisymmetricEulerPositivity;
} // namespace detail

enum class EulerLimiterBounds : std::uint8_t
{
    FaceNeighbors,         ///< Real cells sharing a face.
    ReconstructionStencil, ///< Real cells used by the fit, separately for each parity.
    VertexNeighbors        ///< Real cells sharing at least one vertex.
};

/// Scales for regularizing conservative increments. The default unit scales
/// suit nondimensional cases. Use physical reference units for dimensional data.
struct EulerReconstructionLimiterOptions
{
    ReconstructionLimiter method{ReconstructionLimiter::None};
    double regularization{0.5};  ///< Dimensionless K, finite and nonnegative.
    double reference_length{1};  ///< m, finite and strictly positive.
    double reference_density{1}; ///< kg/m^3, finite and strictly positive.
    double reference_speed{1};   ///< m/s, finite and strictly positive.
    EulerLimiterBounds bounds{EulerLimiterBounds::VertexNeighbors};
};

/// Physical derivatives for an ordinary linear fit. In polynomial parity mode
/// these are scaled coefficients of the even (x,r^2) basis, applied to m_r/r
/// for the odd component. Use point_gradient() for physical derivatives.
struct ConservativeGradient
{
    ConservativeState dx{};
    ConservativeState dr{};
};

enum class EulerAxisReconstruction : std::uint8_t
{
    Unconstrained,
    Regular,
    PolynomialParity
};

enum class EulerStencilExtent : std::uint8_t
{
    Automatic, ///< Also oversample just-determined parity fits on axis-contact triangles.
    Minimal,   ///< Expand only if the first ring fails the rank/conditioning check.
    TwoRings
};

struct EulerStencilMetrics
{
    Index first_neighbors{}, neighbors{};
    double first_rcond{}, rcond{}; ///< Reciprocal 2-norm condition of the scaled normal matrix.
    double coefficient_l1{};       ///< Sum of the lengths of gradient coefficient vectors.
};

struct EulerReconstructionMetrics
{
    EulerStencilMetrics even{}, odd{}; ///< Odd metrics are populated only in polynomial parity mode.
};

struct EulerParityFit
{
    Point2 center{}; ///< (mean x, mean r^2) with the corresponding parity measure.
    double radial_scale{};
    double xx{}, xr{}, rr{}; ///< Normal matrix of the historical weighted fit.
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
    /// Precomputes inverse-distance weighted stencils. Minimal expands the
    /// direct face neighbors only when needed for rank. Automatic additionally
    /// expands parity fits on triangles touching the axis by a face or vertex
    /// when the first ring has at most two neighbors. TwoRings always expands once.
    /// Throws std::runtime_error if the expanded stencil cannot resolve both directions.
    /// Optional metrics must cover all cells in mesh order and are filled
    /// during construction. The span is not retained.
    /// The Regular choice enforces parity in cells touching r=0, including
    /// triangles touching it at a vertex. It preserves their volume means.
    /// PolynomialParity fits the even fields in (x,r^2) and the radial
    /// momentum divided by r in the same basis with r^2-weighted moments.
    /// This mode uses one basis throughout the mesh.
    explicit AxisymmetricEulerReconstruction(const AxisymmetricGeometry &geometry,
                                             EulerAxisReconstruction axis = EulerAxisReconstruction::Unconstrained,
                                             EulerStencilExtent extent = EulerStencilExtent::Automatic,
                                             std::span<EulerReconstructionMetrics> metrics = {});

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

    /// Physical x and r derivatives of the reconstructed polynomial at point.
    [[nodiscard]] ConservativeGradient point_gradient(Index cell, const ConservativeState &mean,
                                                      const ConservativeGradient &coefficients, Point2 point) const;

    /// Geometry of the real-cell fit for even parity components. For setup of
    /// verification constraints. Requires a valid parity cell.
    [[nodiscard]] EulerParityFit even_parity_fit(Index cell) const;

    /// Geometry of the real-cell fit to m_r/r, with the r-weighted volume measure.
    [[nodiscard]] EulerParityFit odd_parity_fit(Index cell) const;

  private:
    friend class detail::AxisymmetricEulerLimiter;
    friend class detail::AxisymmetricEulerPositivity;

    struct StencilEntry
    {
        Index cell{invalid_index};
        Vector2 coefficient{};
    };

    struct ParityMoments
    {
        Point2 even{}, odd{}; ///< (mean x, mean r^2) with the respective measures.
        double even_scale{}, odd_scale{}, inverse_mean_radius{};
    };

    [[nodiscard]] EulerParityFit parity_fit(Index cell, bool odd) const;

    AxisymmetricReconstructionGeometry geometry_;
    std::vector<Index> offsets_;
    std::vector<StencilEntry> stencil_;
    std::vector<Index> axis_cells_;
    std::vector<ParityMoments> parity_;
    std::vector<Index> odd_offsets_;
    std::vector<StencilEntry> odd_stencil_;
};

} // namespace cfd
