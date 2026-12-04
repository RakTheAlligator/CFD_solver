#pragma once

#include "cfd/field/CellScalarView.hpp"

namespace cfd
{

class CellVectorField;
class Mesh;
class ScalarBoundaryConditions;

/// Reconstructs a cell-centered scalar gradient with inverse-distance weighted
/// least squares in two dimensions.
///
/// Each internal-cell and Dirichlet Taylor equation is normalized by its
/// center-to-center or center-to-face distance. Dirichlet values are applied at
/// boundary face centers. Neumann values prescribe the derivative along the
/// outward unit normal.
///
/// @param mesh Validated mesh providing topology and geometry.
/// @param field Cell-centered scalar values; its size must equal the mesh cell
///        count.
/// @param boundary_conditions One condition per mesh boundary group.
/// @param gradient Caller-owned output whose size must equal the mesh cell
///        count.
/// @throws std::invalid_argument If a field or boundary-condition cardinality
///         is incompatible with the mesh, or field and gradient storage overlap.
/// @throws std::runtime_error If a cell stencil cannot resolve a two-dimensional
///         gradient or if the reconstructed gradient is not finite.
/// A numerical failure can leave a partially written gradient workspace.
/// Recompute it successfully before using it.
void compute_least_squares_gradient(const Mesh &mesh, ConstCellScalarView field,
                                    const ScalarBoundaryConditions &boundary_conditions, CellVectorField &gradient);

} // namespace cfd
