#pragma once

#include "cfd/compressible/solvers/AxisymmetricEulerSteadySolver.hpp"

namespace cfd::verification::cdv
{
void report_field(const Mesh &mesh, const ConservativeField &state, const EulerBoundaryConditions &boundaries,
                  const EulerLocalSteadyOptions &options, Index nx, Index nr, bool report_entropy = false);
} // namespace cfd::verification::cdv
