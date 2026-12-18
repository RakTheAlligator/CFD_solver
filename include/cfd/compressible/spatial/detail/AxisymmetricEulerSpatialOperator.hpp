#pragma once

#include "cfd/mesh/BorrowedMesh.hpp"

#include "cfd/compressible/EulerDiagnostics.hpp"
#include "cfd/compressible/boundary/EulerBoundaryConditions.hpp"
#include "cfd/compressible/fluxes/EulerFlux.hpp"
#include "cfd/compressible/positivity/EulerPositivity.hpp"
#include "cfd/compressible/reconstruction/AxisymmetricEulerReconstruction.hpp"
#include "cfd/compressible/reconstruction/EulerBoundaryReconstruction.hpp"
#include "cfd/geometry/AxisymmetricGeometry.hpp"

#include <cstdint>
#include <functional>
#include <memory>
#include <span>
#include <vector>

namespace cfd::verification::lusgs
{
class SteadyExperiment;
}

namespace cfd::verification
{
class BoundaryAwareExperiment;
}

namespace cfd
{
class AxisymmetricEulerSolver;
}

namespace cfd::detail
{
using EulerGradientAdjustment = std::function<void(const ConservativeField &, std::span<ConservativeGradient>)>;

struct EulerFieldSummary
{
    double minimum_density{}, maximum_density{}, minimum_pressure{}, maximum_pressure{};
    EulerIntegralQuantities integrals;
};

enum class EulerSpatialMode : std::uint8_t
{
    Constant,
    Linear,
    LinearRegularAxis,
    LinearSurfaceCenter,
    PolynomialParity
};

[[nodiscard]] EulerIntegralQuantities sum_additional_sources(std::span<const EulerIntegralQuantities> sources);

struct EulerHllcFallbackPoint
{
    Index face{}, point{};
    EulerHllcFailure reason{EulerHllcFailure::None};
    EulerNumericalFlux flux{EulerNumericalFlux::Rusanov};
    bool operator==(const EulerHllcFallbackPoint &) const = default;
};

/// One evaluation of the spatial operator, independent of geometry and stage storage.
class NavierStokesTime;

class EulerSpatialAssembly
{
  public:
    explicit EulerSpatialAssembly(Index cell_count) : residual_(cell_count), wave_sums_(cell_count)
    {
    }

    [[nodiscard]] const ConservativeField &residual() const noexcept
    {
        return residual_;
    }

    [[nodiscard]] std::span<const double> wave_sums() const noexcept
    {
        return wave_sums_;
    }

    [[nodiscard]] const EulerIntegralQuantities &boundary_outflow() const noexcept
    {
        return boundary_outflow_;
    }

    [[nodiscard]] double radial_source() const noexcept
    {
        return radial_source_;
    }

    [[nodiscard]] EulerResidualEvaluation summarize_residual() const;

    [[nodiscard]] const EulerPositivityDiagnostics &positivity() const noexcept
    {
        return positivity_;
    }

    [[nodiscard]] const EulerHllcDiagnostics &hllc_fallback() const noexcept
    {
        return hllc_fallback_;
    }

    [[nodiscard]] std::span<const EulerHllcFallbackPoint> hllc_fallback_points() const noexcept
    {
        return hllc_fallback_points_;
    }

    [[nodiscard]] std::span<const std::array<EulerOpenTrace, 2>> open_traces() const noexcept
    {
        return open_traces_;
    }

    [[nodiscard]] std::size_t open_trace_storage_bytes() const noexcept
    {
        return open_traces_.capacity() * sizeof(open_traces_.front());
    }

    [[nodiscard]] Index fallback_workspace_bytes() const noexcept
    {
        return hllc_fallback_points_.capacity() * sizeof(EulerHllcFallbackPoint);
    }

  private:
    ConservativeField residual_;
    std::vector<double> wave_sums_;
    EulerIntegralQuantities boundary_outflow_;
    double radial_source_{};
    double mass_flow_in_{};
    double mass_flow_out_{};
    EulerPositivityDiagnostics positivity_;
    EulerHllcDiagnostics hllc_fallback_;
    std::vector<EulerHllcFallbackPoint> hllc_fallback_points_;
    std::vector<std::array<EulerOpenTrace, 2>> open_traces_;
    friend class AxisymmetricEulerSpatialOperator;
    friend class NavierStokesTime;
};

/// Optional caller-owned snapshot of the actual assembled face and source integrals.
/// Face integrals use the owner normal; axis faces have a zero integral.
class EulerSpatialAssemblyTrace
{
  public:
    EulerSpatialAssemblyTrace(Index face_count, Index cell_count)
        : face_fluxes_(face_count), cell_radial_sources_(cell_count)
    {
    }

    [[nodiscard]] std::span<const EulerIntegralQuantities> face_fluxes() const noexcept
    {
        return face_fluxes_;
    }

    [[nodiscard]] std::span<const double> cell_radial_sources() const noexcept
    {
        return cell_radial_sources_;
    }

    [[nodiscard]] std::span<const EulerHllcFallbackPoint> hllc_fallback_points() const noexcept
    {
        return hllc_fallback_points_;
    }

  private:
    std::vector<EulerIntegralQuantities> face_fluxes_;
    std::vector<double> cell_radial_sources_;
    std::vector<EulerHllcFallbackPoint> hllc_fallback_points_;
    friend class AxisymmetricEulerSpatialOperator;
};

/// Internal Euler spatial operator. The Mesh must stay alive and
/// unchanged. Owns geometry, BC data and workspace. No time step or state update.
/// R_C is source minus outward integrated flux, with equal and opposite interior
/// face contributions. Spectral sums integrate the wave speeds used by R_C.
/// A successful assemble() replaces all scratch; views expire at the next
/// assembly or move. On failure the scratch is incomplete and must not be read.
class AxisymmetricEulerSpatialOperator
{
  public:
    AxisymmetricEulerSpatialOperator(BorrowedMesh mesh, CaloricallyPerfectGas gas, EulerBoundaryConditions conditions,
                                     EulerSpatialMode mode = EulerSpatialMode::Constant,
                                     EulerStencilExtent extent = EulerStencilExtent::Automatic,
                                     EulerReconstructionLimiterOptions limiter = {},
                                     EulerPositivity positivity = EulerPositivity::None, EulerFluxOptions flux = {},
                                     bool collect_hllc_fallback_points = false,
                                     const EulerBoundaryReconstructionOptions &boundary_reconstruction = {});
    AxisymmetricEulerSpatialOperator(const AxisymmetricEulerSpatialOperator &) = delete;
    AxisymmetricEulerSpatialOperator &operator=(const AxisymmetricEulerSpatialOperator &) = delete;
    AxisymmetricEulerSpatialOperator(AxisymmetricEulerSpatialOperator &&) noexcept;
    AxisymmetricEulerSpatialOperator &operator=(AxisymmetricEulerSpatialOperator &&) = delete;
    ~AxisymmetricEulerSpatialOperator();

    [[nodiscard]] Index interior_flux_point_count() const;

    /// Optional storage for the actual open trace at the two shared Gauss points.
    /// Constant Euler states give the same physical trace at both points of a straight edge.
    /// The caller reads the samples after a successful assembly of this buffer.
    void prepare_open_traces(EulerSpatialAssembly &output) const;

    void prepare_open_traces()
    {
        prepare_open_traces(assembly_);
    }

    /// Preallocate configured fallback location ledgers for both exchangeable assemblies.
    void reserve_fallback_points(EulerSpatialAssembly &alternate, Index points);

    /// An optional source span contains one integrated rate per cell.
    void assemble(const ConservativeField &field, double *boundary_seconds = nullptr,
                  std::span<const EulerIntegralQuantities> additional_cell_sources = {},
                  double *reconstruction_seconds = nullptr, double *limiting_seconds = nullptr,
                  double *positivity_seconds = nullptr, double *interior_seconds = nullptr);

    /// Performs the same operation into separate caller-owned storage. On failure
    /// the supplied storage is incomplete; the default assembly remains intact.
    void assemble_into(const ConservativeField &field, EulerSpatialAssembly &output, double *boundary_seconds = nullptr,
                       std::span<const EulerIntegralQuantities> additional_cell_sources = {},
                       double *reconstruction_seconds = nullptr, double *limiting_seconds = nullptr,
                       double *positivity_seconds = nullptr, double *interior_seconds = nullptr);

    /// Also records per-face and per-cell integrals. The trace must match this
    /// mesh and its storage must not overlap the additional source span.
    /// Verification can adjust the fitted coefficients before limiting and
    /// positivity. The callable is invoked synchronously and never retained.
    void assemble_traced(const ConservativeField &field, EulerSpatialAssemblyTrace &trace,
                         std::span<const EulerIntegralQuantities> additional_cell_sources = {},
                         const EulerGradientAdjustment &adjustment = {});

    /// Verification views. Constant mode has no reconstruction. Read the
    /// coefficients only after a successful assembly and before the next one.
    [[nodiscard]] const AxisymmetricEulerReconstruction *reconstruction() const noexcept;
    [[nodiscard]] std::span<const ConservativeGradient> reconstructed_gradients() const noexcept;
    [[nodiscard]] EulerFieldSummary summarize(const ConservativeField &field) const;

    [[nodiscard]] EulerResidualEvaluation summarize_residual() const
    {
        return assembly_.summarize_residual();
    }

    [[nodiscard]] const EulerSpatialAssembly &assembly() const noexcept
    {
        return assembly_;
    }

    /// Constant mode only. Caller supplies a checked Mesh, a nonzero-area boundary
    /// face and matching field. Linear modes validate each point during assembly.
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

    [[nodiscard]] const EulerBoundaryConditions &boundaries() const noexcept
    {
        return boundary_conditions_;
    }

    [[nodiscard]] const CaloricallyPerfectGas &gas() const noexcept
    {
        return gas_;
    }

    [[nodiscard]] const ConservativeField &residual() const noexcept
    {
        return assembly_.residual();
    }

    [[nodiscard]] std::span<const double> wave_sums() const noexcept
    {
        return assembly_.wave_sums();
    }

    [[nodiscard]] std::span<const double> face_areas() const noexcept
    {
        return face_areas_;
    }

    [[nodiscard]] const EulerIntegralQuantities &boundary_outflow() const noexcept
    {
        return assembly_.boundary_outflow();
    }

    [[nodiscard]] double radial_source() const noexcept
    {
        return assembly_.radial_source();
    }

  private:
    friend class cfd::AxisymmetricEulerSolver;
    friend class verification::BoundaryAwareExperiment;
    friend class verification::lusgs::SteadyExperiment;
    struct LinearWorkspace;

    /// Attach an owned verification functor during preparation of a local steady experiment.
    void set_verification_gradient_adjustment(EulerGradientAdjustment adjustment);

    template <bool Linear, bool Traced>
    void assemble_impl(const ConservativeField &field, EulerSpatialAssembly &output, double *boundary_seconds,
                       std::span<const EulerIntegralQuantities> additional_cell_sources,
                       EulerSpatialAssemblyTrace *trace, double *reconstruction_seconds, double *limiting_seconds,
                       double *positivity_seconds, double *interior_seconds,
                       const EulerGradientAdjustment *adjustment = nullptr);

    BorrowedMesh mesh_;
    AxisymmetricGeometry geometry_;
    CaloricallyPerfectGas gas_;
    EulerBoundaryConditions boundary_conditions_;
    EulerSpatialAssembly assembly_;
    std::vector<double> face_areas_;
    std::vector<double> boundary_group_areas_;
    std::vector<Index> characteristic_faces_;
    std::unique_ptr<LinearWorkspace> linear_;
    EulerPositivity positivity_;
    EulerBoundFlux interior_flux_;
    bool collect_hllc_fallback_points_;
};
} // namespace cfd::detail
