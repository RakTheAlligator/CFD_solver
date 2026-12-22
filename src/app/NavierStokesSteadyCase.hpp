#pragma once

#include "app/CompressibleRunOutput.hpp"
#include "cfd/compressible/solvers/AxisymmetricSteadyViscousSolver.hpp"
#include "cfd/configuration/EulerCase.hpp"

namespace cfd::app
{

case_output::Outcome run_steady_navier_stokes_case(const std::filesystem::path &directory,
                                                   AxisymmetricSteadyViscousSolver &solver, const Mesh &mesh,
                                                   const CaloricallyPerfectGas &gas,
                                                   const configuration::SteadyViscousCaseOptions &options,
                                                   const configuration::OutputOptions &output);

} // namespace cfd::app
