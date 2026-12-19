#pragma once

#include "cfd/compressible/solvers/AxisymmetricNavierStokesSolver.hpp"
#include "cfd/io/EulerCheckpoint.hpp"

namespace cfd
{

/// Caller-owned time targets actually used to clip steps. Ordinary observations
/// and output settings that do not clip a step are independent of this identity.
struct NavierStokesStepTargets
{
    double final_time;
    std::span<const double> physical_stops{};

    [[nodiscard]] double next_target(double time) const;
};

struct NavierStokesCheckpointHistory
{
    EulerIntegralQuantities initial;
    std::array<long double, 4> integrated_outflow{};
    long double integrated_radial_source{}; ///< Euler pressure source plus viscous hoop source.
    Index through_step{};

    /// Call once after each globally accepted step. The ledger contains no trial or partial stage.
    void record_step(const AxisymmetricNavierStokesSolver &solver);
    bool operator==(const NavierStokesCheckpointHistory &) const = default;
};

struct NavierStokesContinuation
{
    AxisymmetricNavierStokesSolver solver;
    NavierStokesCheckpointHistory history;
};

/// Version emitted for the given thermal evaluation policy. Throws for unknown policies.
[[nodiscard]] unsigned navier_stokes_checkpoint_version(ViscousTemperatureContract policy);

/// Laminar checkpoint. Version 1 for PositiveTrace, version 2 for ConstantTransport.
/// Rusanov/Constant, autonomous, explicit physical time.
/// The solver supplies the actual setup and accepted state; the caller supplies
/// the same physical stop sequence it uses in step() and the corresponding ledger.
/// Output uses the same atomic publication policy as Euler.
void write_navier_stokes_checkpoint(const std::filesystem::path &path, const AxisymmetricNavierStokesSolver &solver,
                                    NavierStokesStepTargets targets, const NavierStokesCheckpointHistory &history,
                                    EulerCheckpointPublication publication = EulerCheckpointPublication::NewFile);

/// Restores accepted state and ledger with identical numerical identity, including
/// the thermal evaluation policy, and assembles it before returning.
[[nodiscard]] NavierStokesContinuation restart_navier_stokes(const std::filesystem::path &path,
                                                             const NavierStokesSetup &setup,
                                                             NavierStokesStepTargets targets);

/// New time-zero run from an NS field, with identical physics and possibly
/// different numerics, including thermal evaluation. Includes full initial
/// assembly with the destination policy before returning.
[[nodiscard]] NavierStokesContinuation initialize_navier_stokes(const std::filesystem::path &path,
                                                                const NavierStokesSetup &destination);

/// New time-zero run from an Euler v1/v2 field. The caller supplies the true
/// source convective closures. Both configurations use the destination's
/// ordered mesh and gas. Destination wall and transport choices are explicit.
[[nodiscard]] NavierStokesContinuation initialize_navier_stokes_from_euler(
    const std::filesystem::path &path, const NavierStokesSetup &destination,
    const EulerBoundaryConditions &source_boundaries);

} // namespace cfd
