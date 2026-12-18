#pragma once

#include "app/CompressibleRunOutput.hpp"
#include "cfd/configuration/CompressibleCase.hpp"
#include "cfd/io/NavierStokesCheckpoint.hpp"
#include "configuration/EulerCaseReport.hpp"

namespace cfd::app
{

struct NavierStokesCaseRun
{
    NavierStokesContinuation continuation;
    configuration::NavierStokesPreparationReport prepared;
    double construction_seconds{}, initial_assembly_seconds{};
};

NavierStokesCaseRun prepare_navier_stokes_case(const configuration::CompressibleCase &configuration,
                                               const configuration::LaminarNavierStokesModel &physics,
                                               const EulerCheckpointModel &model);

case_output::Outcome run_navier_stokes_case(const std::filesystem::path &directory, NavierStokesCaseRun &run,
                                            const configuration::EulerCaseSettings &settings);
} // namespace cfd::app
