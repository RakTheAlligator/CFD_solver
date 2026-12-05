#pragma once

#include "cfd/mesh/BorrowedMesh.hpp"

#include "cfd/compressible/EulerBoundaryConditions.hpp"
#include "cfd/compressible/EulerDiagnostics.hpp"
#include "cfd/geometry/AxisymmetricGeometry.hpp"

#include <span>
#include <vector>

namespace cfd::detail
{
struct EulerFieldSummary
{
    double minimum_density{}, maximum_density{}, minimum_pressure{}, maximum_pressure{};
    EulerIntegralQuantities integrals;
};

/// Internal first-order Euler spatial operator. The Mesh must stay alive and
/// unchanged. Owns geometry, BC data and workspace. No time step or state update.
/// R_C is source minus outward integrated flux, with equal and opposite interior
/// face contributions. Spectral sums contain the same face wave speeds as R_C.
/// A successful assemble() replaces all scratch; views expire at the next
/// assembly or move. On failure the scratch is incomplete and must not be read.
class AxisymmetricEulerSpatialOperator
{
  public:
    AxisymmetricEulerSpatialOperator(BorrowedMesh mesh, CaloricallyPerfectGas gas, EulerBoundaryConditions conditions);

    /// An optional source span contains one integrated rate per cell.
    void assemble(const ConservativeField &field, double *boundary_seconds = nullptr,
                  std::span<const EulerIntegralQuantities> additional_cell_sources = {});
    [[nodiscard]] EulerFieldSummary summarize(const ConservativeField &field) const;
    [[nodiscard]] EulerResidualEvaluation summarize_residual() const;

    /// Caller supplies the checked Mesh, a nonzero-area boundary face and matching field.
    void validate_boundary_state(const Mesh &mesh, const ConservativeField &field, Index face) const;

    [[nodiscard]] std::span<const Index> characteristic_faces() const noexcept
    {
        return characteristic_faces_;
    }

    [[nodiscard]] const Mesh &mesh() const
    {
        return mesh_.get();
    }

    [[nodiscard]] const AxisymmetricGeometry &geometry() const noexcept
    {
        return geometry_;
    }

    [[nodiscard]] const CaloricallyPerfectGas &gas() const noexcept
    {
        return gas_;
    }

    [[nodiscard]] const ConservativeField &residual() const noexcept
    {
        return residual_;
    }

    [[nodiscard]] std::span<const double> wave_sums() const noexcept
    {
        return wave_sums_;
    }

    [[nodiscard]] std::span<const double> face_areas() const noexcept
    {
        return face_areas_;
    }

    [[nodiscard]] const EulerIntegralQuantities &boundary_outflow() const noexcept
    {
        return boundary_outflow_;
    }

    [[nodiscard]] double radial_source() const noexcept
    {
        return radial_source_;
    }

  private:
    BorrowedMesh mesh_;
    AxisymmetricGeometry geometry_;
    CaloricallyPerfectGas gas_;
    EulerBoundaryConditions boundary_conditions_;
    ConservativeField residual_;
    std::vector<double> wave_sums_;
    std::vector<double> face_areas_;
    std::vector<double> boundary_group_areas_;
    std::vector<Index> characteristic_faces_;
    EulerIntegralQuantities boundary_outflow_;
    double radial_source_{};
    double mass_flow_in_{};
    double mass_flow_out_{};
};
} // namespace cfd::detail
