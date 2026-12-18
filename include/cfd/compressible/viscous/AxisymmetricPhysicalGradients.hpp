#pragma once

#include "cfd/compressible/viscous/AxisymmetricViscousConstitutiveLaws.hpp"
#include "cfd/geometry/AxisymmetricReconstructionGeometry.hpp"
#include "cfd/mesh/BorrowedMesh.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace cfd
{

class ConservativeField;
class CaloricallyPerfectGas;

struct PhysicalPrimitives
{
    double axial_velocity{}, radial_velocity{}, temperature{};
};

/// Decode cell means through the existing EOS. The results are primitive proxies
/// at volume barycenters. They are generally different from primitive volume means.
void decode_physical_primitives(const ConservativeField &state, const CaloricallyPerfectGas &gas,
                                std::span<PhysicalPrimitives> output);

struct PhysicalGradientSample
{
    PhysicalPrimitives value;
    AxisymmetricVelocityDerivatives velocity_gradient;
    Vector2 temperature_gradient;
};

enum class PhysicalGradientBasis : std::uint8_t
{
    Affine, ///< Positive radial clearance everywhere.
    AxisParity
};

enum class PhysicalGradientWeight : std::uint8_t
{
    Uniform,
    InverseDistance ///< Residual multiplier 1/length, squared in the objective.
};

enum class PhysicalBoundaryRow : std::uint8_t
{
    None,
    Value,
    NormalDerivative
};

struct PhysicalGradientMetrics
{
    Index first_rows{}, rows{};
    double reciprocal_condition{}, odd_reciprocal_condition{};
};

struct PhysicalGradientStorage
{
    std::size_t cell_tables{}, face_tables{}, stencil_entries{};
};

/// Storage prepared by fit_into, in cell order for the same operator and geometry.
struct PhysicalGradientPolynomial
{
    PhysicalPrimitives center;          ///< Odd radial entry is normalized by the mean cell radius in AxisParity.
    Vector2 axial, radial, temperature; ///< Basis coefficients, use sample_cell for physical derivatives.
};

/// Prepared unlimited velocity/temperature WLS on a fixed meridional mesh.
/// Geometry and coefficient tables are owned, mesh connectivity is borrowed.
class AxisymmetricPhysicalGradients
{
  public:
    /// Optional per-face row types apply to non-axis boundary faces only.
    /// Both velocities and temperature use the same row type at a face.
    AxisymmetricPhysicalGradients(const AxisymmetricGeometry &geometry, PhysicalGradientBasis basis,
                                  PhysicalGradientWeight weighting = PhysicalGradientWeight::InverseDistance,
                                  std::span<const PhysicalBoundaryRow> boundary_rows = {});

    /// Inputs are primitive volume means, or explicitly selected proxies in their place.
    /// Boundary data, if configured, give the corresponding values or outward
    /// derivatives at physical surface barycenters in face order.
    /// Input/output storage may not overlap. On arithmetic failure discard the trial output.
    void fit_into(std::span<const PhysicalPrimitives> means, std::span<PhysicalGradientPolynomial> output,
                  std::span<const PhysicalPrimitives> boundary_data = {}) const;

    [[nodiscard]] PhysicalGradientSample sample_cell(Index cell, Point2 point,
                                                     const PhysicalGradientPolynomial &polynomial) const;

    /// Shared internal face gradient. Affine uses a normal correction, AxisParity
    /// uses a two-point correction in the respective moment coordinates.
    /// The point must lie on the given face. Axis and boundary faces use the
    /// cell sampling and independently prescribed boundary contracts.
    [[nodiscard]] PhysicalGradientSample sample_internal_face(
        Index face, Point2 point, std::span<const PhysicalGradientPolynomial> polynomials) const;

    [[nodiscard]] const AxisymmetricReconstructionGeometry &geometry() const noexcept
    {
        return geometry_;
    }

    [[nodiscard]] std::span<const PhysicalGradientMetrics> metrics() const noexcept
    {
        return metrics_;
    }

    /// Capacity-based geometry and coefficient storage owned by the operator.
    [[nodiscard]] PhysicalGradientStorage storage_bytes() const noexcept;

  private:
    struct Centers
    {
        Point2 even, odd;
        double even_scale{}, odd_scale{};
    };

    struct Entry
    {
        Index source{};
        Vector2 even, odd;
        double even_data_factor{}, odd_data_factor{}, odd_center_factor{};
        PhysicalBoundaryRow boundary{};
    };

    struct Face
    {
        Index owner{invalid_index}, neighbor{invalid_index};
        double weight{}, scale{};
        Vector2 even_chord, odd_chord;
        Vector2 even_correction, odd_correction;
    };

    BorrowedMesh mesh_;
    AxisymmetricReconstructionGeometry geometry_;
    PhysicalGradientBasis basis_;
    bool has_boundary_rows_{};
    std::vector<Centers> centers_;
    std::vector<Index> offsets_;
    std::vector<Entry> entries_;
    std::vector<PhysicalGradientMetrics> metrics_;
    std::vector<Face> faces_;
};

} // namespace cfd
