#pragma once

#include "cfd/compressible/boundary/EulerBoundaryConditions.hpp"
#include "cfd/compressible/pseudo_time/EulerLocalSteadyMethod.hpp"
#include "cfd/compressible/pseudo_time/detail/EulerLuSgs.hpp"
#include "cfd/compressible/state/ConservativeField.hpp"
#include "cfd/geometry/AxisymmetricGeometry.hpp"

#include <array>
#include <functional>
#include <optional>

namespace cfd::detail
{
/// Scalar direction built from accepted means. The flux Jacobian approximation
/// is frozen first-order Rusanov, independently of the physical residual input.
/// The borrowed geometry stays alive and fixed for the lifetime of the direction.
class EulerScalarLuSgs
{
  public:
    EulerScalarLuSgs(const AxisymmetricGeometry &geometry, const EulerBoundaryConditions &boundaries,
                     CaloricallyPerfectGas gas, bool collect_timings);
    EulerScalarLuSgs(AxisymmetricGeometry &&, const EulerBoundaryConditions &, CaloricallyPerfectGas, bool) = delete;

    void compute(const ConservativeField &state, const ConservativeField &integrated_rhs,
                 std::span<const double> local_steps, std::span<std::array<double, 4>> increment);

    [[nodiscard]] const EulerScalarLuSgsTimings &timings() const noexcept
    {
        return timings_;
    }

    [[nodiscard]] Index memory_bytes() const noexcept;

  private:
    struct Face
    {
        Index owner{};
        Index neighbor{};
        Vector2 normal;
        double area{};
        EulerBoundaryConditionType boundary{EulerBoundaryConditionType::Axis};
    };

    void prepare(const ConservativeField &state, const ConservativeField &rhs, std::span<const double> steps);
    void assemble_faces(const ConservativeField &field);
    void solve();

    std::reference_wrapper<const AxisymmetricGeometry> geometry_;
    CaloricallyPerfectGas gas_;
    bool collect_timings_;
    std::vector<Face> faces_;
    std::vector<EvaluatedGasState> evaluated_;
    std::vector<double> scalars_;
    std::vector<lusgs::Vector> work_;
    std::optional<lusgs::ScalarSweeps> sweeps_;
    lusgs::Vector scales_{lusgs::Vector::Ones()};
    EulerScalarLuSgsTimings timings_;
};
} // namespace cfd::detail
