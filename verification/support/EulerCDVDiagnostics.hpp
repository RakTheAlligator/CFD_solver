#pragma once

#include "cfd/compressible/AxisymmetricEulerSteadySolver.hpp"

namespace cfd::verification::cdv
{
void report_field(const Mesh &mesh, const ConservativeField &state, const EulerBoundaryConditions &boundaries,
                  const EulerLocalSteadyOptions &options, Index nx, Index nr);
} // namespace cfd::verification::cdv
