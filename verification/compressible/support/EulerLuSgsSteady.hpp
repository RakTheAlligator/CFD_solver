#pragma once

#include "EulerLuSgs.hpp"

#include "cfd/compressible/pseudo_time/detail/EulerScalarLuSgs.hpp"
#include "cfd/compressible/solvers/AxisymmetricEulerSteadySolver.hpp"

#include <functional>
#include <iosfwd>
#include <optional>
#include <string_view>

namespace cfd::verification::lusgs
{
enum class SteadyMethod : std::uint8_t
{
    ForwardEuler,
    Scalar,
    BlockCoupled,
};

[[nodiscard]] SteadyMethod parse_steady_method(std::string_view text);
[[nodiscard]] std::string_view steady_method_name(SteadyMethod method);

struct FluxExperimentOptions
{
    EulerFluxOptions flux{};
    bool describe{};
    bool profile_interior{};
};

[[nodiscard]] FluxExperimentOptions parse_flux_experiment(std::span<char *const> switches);
void report_flux_selection(std::ostream &out, const EulerFluxOptions &flux);

struct DirectionStatistics
{
    double preparation_seconds{};
    double factorization_seconds{};
    double forward_seconds{};
    double backward_seconds{};
    double minimum_block_rcond{1.0};
    Index omitted_wall_blocks{};
    Index failed_directions{};
};

/// One direction with first-order Rusanov couplings and the accepted assembly's
/// integrated RHS. The geometry and face numbering remain fixed for its lifetime.
class SteadyDirection
{
  public:
    SteadyDirection(const AxisymmetricGeometry &geometry, const EulerBoundaryConditions &boundaries,
                    CaloricallyPerfectGas gas, SteadyMethod method, bool collect_timings);
    SteadyDirection(AxisymmetricGeometry &&, const EulerBoundaryConditions &, CaloricallyPerfectGas, SteadyMethod,
                    bool) = delete;

    void compute(const ConservativeField &state, const ConservativeField &integrated_rhs,
                 std::span<const double> local_steps, std::span<std::array<double, 4>> increment);

    [[nodiscard]] const DirectionStatistics &statistics() const noexcept
    {
        return statistics_;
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
    std::optional<detail::EulerScalarLuSgs> scalar_;
    bool collect_timings_;
    std::vector<Face> faces_;
    std::vector<EvaluatedGasState> evaluated_;
    std::vector<Block> blocks_;
    std::vector<Vector> work_;
    std::optional<BlockLuSgs> sweeps_;
    Vector scales_{Vector::Ones()};
    DirectionStatistics statistics_;
};

/// Verification-only owner of the update policy and its steady solver.
/// All methods use the same candidate assembly and raw residual monitor.
class SteadyExperiment
{
  public:
    SteadyExperiment(BorrowedMesh mesh, const ConservativeField &initial, CaloricallyPerfectGas gas,
                     const EulerBoundaryConditions &boundaries, EulerLocalSteadyOptions options,
                     std::span<const EulerIntegralQuantities> sources, SteadyMethod method,
                     bool profile_interior = false);

    [[nodiscard]] AxisymmetricEulerSteadySolver &solver() noexcept
    {
        return solver_;
    }

    [[nodiscard]] const detail::AxisymmetricEulerSpatialOperator &spatial_operator() const noexcept
    {
        return solver_.spatial_;
    }

    /// Attach an experimental fit before starting a ForwardEulerLocal study.
    void set_reconstruction_adjustment(detail::EulerGradientAdjustment adjustment);

    [[nodiscard]] DirectionStatistics statistics() const noexcept;

    [[nodiscard]] Index assemblies() const noexcept
    {
        return solver_.measured_assemblies_;
    }

    [[nodiscard]] double candidate_seconds() const noexcept
    {
        return solver_.candidate_seconds_;
    }

    [[nodiscard]] bool has_raw_residual() const noexcept
    {
        return solver_.spatial_residual_ready_;
    }

    void report_fallback(std::ostream &out) const;
    void report_flux_cost(std::ostream &out) const;

    /// Access the raw residual of the accepted state after its initial observation.
    [[nodiscard]] const detail::EulerSpatialAssembly &raw_assembly() const;
    [[nodiscard]] const ConservativeField &raw_residual() const;
    [[nodiscard]] Index memory_bytes() const noexcept;

  private:
    AxisymmetricEulerSteadySolver solver_;
    std::optional<SteadyDirection> direction_;
};
} // namespace cfd::verification::lusgs
