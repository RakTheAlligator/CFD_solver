#pragma once

#include "cfd/compressible/AxisymmetricEulerReconstruction.hpp"
#include "cfd/compressible/EulerPositivity.hpp"

namespace cfd
{
class Mesh;

namespace detail
{
class AxisymmetricEulerQuadrature;

/// Conservative coefficient contraction at the actual flux and pressure-source
/// points. The mesh, quadrature and fit must describe the same cells. Applies
/// to ordinary linear and polynomial parity coefficients. No data are retained.
class AxisymmetricEulerPositivity
{
  public:
    /// Validated admissible means and fresh coefficients from this fit are
    /// expected. On a reference/arithmetic failure the workspace is incomplete.
    [[nodiscard]] static EulerPositivityDiagnostics apply(const Mesh &mesh, const AxisymmetricEulerReconstruction &fit,
                                                          const AxisymmetricEulerQuadrature &quadrature,
                                                          const ConservativeField &means,
                                                          std::span<ConservativeGradient> gradients);
};
} // namespace detail
} // namespace cfd
