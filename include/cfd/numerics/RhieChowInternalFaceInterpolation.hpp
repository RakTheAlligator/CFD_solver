#pragma once

#include "cfd/mesh/BorrowedMesh.hpp"

#include <vector>

namespace cfd
{

class CellMomentumPressureResponse;
class CellScalarField;
class CellVectorField;
class CellVelocityField;
class FaceFluxField;
class FacePressureResponseField;
class Mesh;

/// Momentum-weighted mass-flux interpolation for internal mesh faces.
///
/// The resulting flux is integrated and follows the Mesh owner orientation.
/// This component handles internal faces only; boundary entries in both output
/// fields are left exactly unchanged for a future boundary-flux component.
///
/// @note The referenced Mesh is not owned and must outlive this object.
/// @note Construction allocates one fixed geometry cache. Repeated valid
///       updates perform no dynamic allocation and copy no field-sized arrays.
class RhieChowInternalFaceInterpolation
{
  public:
    /// Constructs interpolation data for a fixed Mesh and constant density.
    ///
    /// @throws std::invalid_argument If `density` is not finite and strictly
    ///         positive.
    /// @throws std::runtime_error If an internal face has unusable geometry.
    RhieChowInternalFaceInterpolation(BorrowedMesh mesh, double density);

    RhieChowInternalFaceInterpolation(const RhieChowInternalFaceInterpolation &) = delete;
    RhieChowInternalFaceInterpolation &operator=(const RhieChowInternalFaceInterpolation &) = delete;

    RhieChowInternalFaceInterpolation(RhieChowInternalFaceInterpolation &&) noexcept = default;
    RhieChowInternalFaceInterpolation &operator=(RhieChowInternalFaceInterpolation &&) noexcept = delete;

    ~RhieChowInternalFaceInterpolation() = default;

    /// Overwrites mass flux and pressure response on every internal face using
    /// the exact unrelaxed momentum path.
    ///
    /// Boundary entries are left exactly unchanged. All inputs and computed
    /// internal-face results are validated before either output is modified.
    ///
    /// @throws std::invalid_argument If any field cardinality is incompatible
    ///         with the Mesh.
    /// @throws std::runtime_error If a used input or computed face quantity is
    ///         not finite, or a required pressure response is not positive.
    void update_internal_faces(const CellVelocityField &velocity, const CellScalarField &pressure,
                               const CellVectorField &pressure_gradient,
                               const CellMomentumPressureResponse &momentum_response, FaceFluxField &mass_flux,
                               FacePressureResponseField &face_pressure_response) const;

    /// Overwrites mass flux and pressure response with momentum relaxation.
    ///
    /// For `alpha_u < 1`, the naive Rhie-Chow flux receives the additive
    /// Majumdar correction
    /// `(1 - alpha_u) * (F_previous - rho * I(U_previous) . S_f)`.
    /// The face pressure response remains based on the supplied relaxed cell
    /// momentum response. At `alpha_u == 1`, previous values are not used and
    /// the unrelaxed path is preserved exactly.
    void update_internal_faces(const CellVelocityField &velocity, const CellVelocityField &previous_velocity,
                               const CellScalarField &pressure, const CellVectorField &pressure_gradient,
                               const CellMomentumPressureResponse &momentum_response,
                               const FaceFluxField &previous_mass_flux, double momentum_relaxation_factor,
                               FaceFluxField &mass_flux, FacePressureResponseField &face_pressure_response) const;

  private:
    struct InternalFaceGeometry
    {
        double interpolation_weight{};
        double inverse_area_dot_displacement{};
    };

    BorrowedMesh mesh_;
    double density_;
    std::vector<InternalFaceGeometry> internal_face_geometry_;
};

} // namespace cfd
