#pragma once

#include "cfd/compressible/boundary/EulerBoundaryConditions.hpp"
#include "cfd/compressible/reconstruction/detail/AxisymmetricEulerQuadrature.hpp"
#include "cfd/compressible/state/ConservativeField.hpp"
#include "cfd/compressible/transport/ConstantMolecularTransport.hpp"
#include "cfd/compressible/viscous/AxisymmetricViscousWalls.hpp"

#include <memory>
#include <optional>
#include <span>
#include <stdexcept>

namespace cfd
{

namespace detail
{
class AxisymmetricEulerSpatialOperator;
class EulerSpatialAssemblyTrace;
} // namespace detail

/// A reconstructed physical temperature is inadmissible at a viscous evaluation.
class ViscousTemperatureError : public std::invalid_argument
{
  public:
    using std::invalid_argument::invalid_argument;
};

/// Outward normal traction, mechanical power and Fourier heat flux.
/// The energy component of Fv is work minus heat_out. Mass is identically zero.
/// At a point these quantities are per area. In the assembly ledger they are integrated.
struct ViscousNormalFlux
{
    Vector2 traction;
    double work{};
    double heat_out{};

    [[nodiscard]] bool operator==(const ViscousNormalFlux &other) const noexcept
    {
        return traction.x == other.traction.x && traction.y == other.traction.y && work == other.work &&
               heat_out == other.heat_out;
    }
};

[[nodiscard]] ViscousNormalFlux project_viscous_flux(const AxisymmetricViscousStress &stress, Vector2 velocity,
                                                     Vector2 heat, Vector2 unit_normal);

struct ViscousWallLoad
{
    Vector2 pressure_on_fluid, viscous_on_fluid; ///< Integrated meridional components in newtons.
    double heat_out{};                           ///< Integrated heat leaving the fluid in watts.
};

struct ViscousAssemblyTimings
{
    double decoding{}, fitting{}, faces{}, hoop{};
};

/// Experimental boundary data in mesh/quadrature order. Rows are indexed by face
/// at the surface barycenter. Traces contain one value per non-axis boundary
/// quadrature point. The caller prescribes the velocity used for mechanical work.
struct ViscousBoundarySamples
{
    std::span<const PhysicalPrimitives> rows;
    std::span<const PhysicalPrimitives> traces;
    std::span<const std::array<EulerOpenTrace, 2>> open_traces{}; ///< Euler traces of the same state and quadrature.
};

enum class ViscousTemperatureContract : std::uint8_t
{
    PositiveTrace,
    ConstantTransport ///< Experimental. Interior and insulated fluxes do not consume the temperature value.
};

/// Frozen spatial operator. The original mesh must remain valid.
/// Rates are integrated, in the Euler update convention (source minus total
/// outward flux). A failed assembly invalidates the reuse buffers and ledgers.
class AxisymmetricViscousOperator
{
  public:
    /// An omitted basis enables prescribed exact samples only.
    /// Fully disabled transport constructs no workspace nor quadrature.
    AxisymmetricViscousOperator(const AxisymmetricGeometry &geometry, ConstantMolecularTransport transport,
                                std::optional<PhysicalGradientBasis> basis = std::nullopt,
                                std::span<const PhysicalBoundaryRow> boundary_rows = {},
                                ViscousTemperatureContract temperature = ViscousTemperatureContract::PositiveTrace);
    /// Fitted boundary path. Open patches require the matching Euler trace buffer.
    AxisymmetricViscousOperator(const AxisymmetricGeometry &geometry, ConstantMolecularTransport transport,
                                ViscousWallConfiguration walls,
                                ViscousTemperatureContract temperature = ViscousTemperatureContract::PositiveTrace);
    ~AxisymmetricViscousOperator();
    AxisymmetricViscousOperator(const AxisymmetricViscousOperator &) = delete;
    AxisymmetricViscousOperator &operator=(const AxisymmetricViscousOperator &) = delete;
    AxisymmetricViscousOperator(AxisymmetricViscousOperator &&) = delete;
    AxisymmetricViscousOperator &operator=(AxisymmetricViscousOperator &&) = delete;

    [[nodiscard]] bool active() const noexcept
    {
        return static_cast<bool>(work_);
    }

    [[nodiscard]] bool matches(const Mesh &mesh) const noexcept
    {
        return mesh_.matches(mesh);
    }

    [[nodiscard]] const detail::AxisymmetricEulerQuadrature &quadrature() const;
    [[nodiscard]] Index face_sample_count() const noexcept;
    [[nodiscard]] Index source_sample_count() const noexcept;
    [[nodiscard]] Index boundary_sample_count() const noexcept;
    [[nodiscard]] std::size_t workspace_bytes() const noexcept;

    /// All samples in face/cell order, with no axis-face entries.
    /// Supply cell samples only with nonzero viscosity.
    void assemble_exact(std::span<const PhysicalGradientSample> faces, std::span<const PhysicalGradientSample> source,
                        ViscousAssemblyTimings *timings = nullptr);
    void assemble_primitives(std::span<const PhysicalPrimitives> means, ViscousBoundarySamples boundary,
                             ViscousAssemblyTimings *timings = nullptr);
    void assemble_conservative(const ConservativeField &state, const CaloricallyPerfectGas &gas,
                               ViscousBoundarySamples boundary, ViscousAssemblyTimings *timings = nullptr);

    /// Residual and diagnostics after a successful active assembly. Views expire at the next call.
    [[nodiscard]] const ConservativeField &residual() const;
    [[nodiscard]] std::span<const ViscousNormalFlux> face_fluxes() const;
    [[nodiscard]] std::span<const double> hoop_sources() const;
    [[nodiscard]] ViscousNormalFlux boundary_flux() const;
    [[nodiscard]] bool has_open_boundaries() const noexcept;
    [[nodiscard]] std::span<const ViscousWallPatch> wall_patches() const noexcept;
    void require_compatible_walls(const EulerBoundaryConditions &convective) const;

    /// Read the actual wall force and heat from matching successful assemblies.
    /// The caller supplies the trace of the same state and mesh, with the owner normal.
    [[nodiscard]] ViscousWallLoad wall_load(Index face, const detail::EulerSpatialAssemblyTrace &convective) const;

  private:
    struct Workspace;
    void assemble_fitted(std::span<const PhysicalPrimitives> means, ViscousBoundarySamples boundary,
                         const CaloricallyPerfectGas *gas, ViscousAssemblyTimings *timings);
    [[nodiscard]] Workspace &fitted_workspace();
    [[nodiscard]] const Workspace &assembled_workspace() const;
    template <class FaceSample, class CellSample>
    void assemble_impl(Workspace &w, const FaceSample &face_sample, const CellSample &cell_sample,
                       ViscousAssemblyTimings *timings);

    BorrowedMesh mesh_;
    ConstantMolecularTransport transport_;
    ViscousTemperatureContract temperature_contract_;
    std::unique_ptr<Workspace> work_;
};

/// No active transport returns Euler's original residual by reference.
/// With active transport, evaluate both operators and write into distinct caller storage.
/// Euler diagnostics remain the convective/pressure contributions.
[[nodiscard]] const ConservativeField &assemble_frozen_compressible(detail::AxisymmetricEulerSpatialOperator &euler,
                                                                    const ConservativeField &state,
                                                                    AxisymmetricViscousOperator *viscous = nullptr,
                                                                    ConservativeField *total = nullptr,
                                                                    ViscousBoundarySamples boundary = {},
                                                                    detail::EulerSpatialAssemblyTrace *trace = nullptr);

} // namespace cfd
