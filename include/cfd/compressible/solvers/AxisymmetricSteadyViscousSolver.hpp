#pragma once

#include "cfd/compressible/solvers/AxisymmetricNavierStokesSolver.hpp"

#include <memory>

namespace cfd
{

struct SteadyViscousDiagnostics
{
    Index iterations{}, rejected{};
    double maximum_rate{}, closure_error{};
    long double relative_mass_drift{};
    std::array<long double, 4> integrated_rate{}, boundary_and_source_rate{};
};

/// Experimental stationary solver for off-axis tensor QUAD annuli.
/// Uses Constant Rusanov, affine viscous gradients and tensor-moment walls on closed meshes.
/// An axial total inlet paired with a pressure outlet uses projected-owner
/// derivatives and all continuity rows. Relative mass change is then diagnostic.
/// Borrows the fixed mesh and owns the accepted state and prescribed cell-integrated forcing.
class AxisymmetricSteadyViscousSolver
{
  public:
    static constexpr Index maximum_iterations{80};

    AxisymmetricSteadyViscousSolver(BorrowedMesh mesh, const ConservativeField &initial, CaloricallyPerfectGas gas,
                                    const EulerBoundaryConditions &convective, ConstantMolecularTransport transport,
                                    std::span<const ViscousWallPatch> walls,
                                    std::span<const EulerIntegralQuantities> sources = {});
    ~AxisymmetricSteadyViscousSolver();
    AxisymmetricSteadyViscousSolver(const AxisymmetricSteadyViscousSolver &) = delete;
    AxisymmetricSteadyViscousSolver &operator=(const AxisymmetricSteadyViscousSolver &) = delete;
    AxisymmetricSteadyViscousSolver(AxisymmetricSteadyViscousSolver &&) noexcept;
    AxisymmetricSteadyViscousSolver &operator=(AxisymmetricSteadyViscousSolver &&) noexcept;

    /// Advance until the full volume-normalized rate reaches tolerance or the absolute iteration cap.
    /// An unsuccessful direction leaves the last accepted field and diagnostics readable.
    void advance(double tolerance, Index iteration_limit = maximum_iterations);
    [[nodiscard]] const ConservativeField &state() const;
    [[nodiscard]] SteadyViscousDiagnostics diagnostics() const;
    [[nodiscard]] std::array<double, 4> normalized_rate(Index cell) const;
    [[nodiscard]] bool has_open_boundaries() const;
    /// Optional Euler integrals must have one slot per face, owner-outward.
    /// Reassemble from the accepted state. The view is invalidated by a later advance or reassembly.
    [[nodiscard]] std::span<const ViscousNormalFlux> accepted_face_fluxes(
        std::span<EulerIntegralQuantities> convection = {});

  private:
    struct Workspace;
    std::unique_ptr<Workspace> work_;
};

} // namespace cfd
