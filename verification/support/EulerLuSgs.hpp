#pragma once

#include "cfd/compressible/pseudo_time/detail/EulerLuSgs.hpp"

#include <Eigen/LU>

#include <cstdint>
#include <optional>

namespace cfd::verification::lusgs
{
using detail::lusgs::Block;
using detail::lusgs::CouplingIndex;
using detail::lusgs::FaceBlocks;
using detail::lusgs::FluxJacobians;
using detail::lusgs::frozen_rusanov;
using detail::lusgs::implicit_face_blocks;
using detail::lusgs::normal_flux_jacobian;
using detail::lusgs::pressure_gradient;
using detail::lusgs::Row;
using detail::lusgs::spectral_bound;
using detail::lusgs::Vector;

[[nodiscard]] Block tangent_slip_wall_jacobian(const EvaluatedGasState &state, Vector2 normal, double gamma);
[[nodiscard]] bool wall_is_tangent(const EvaluatedGasState &state, Vector2 normal);

/// Derivative of the integrated radial pressure source (a contribution to dR/dU).
[[nodiscard]] Block pressure_source_jacobian(const Row &gradient, double source_area);
[[nodiscard]] Block pressure_source_jacobian(const ConservativeState &state, double source_area,
                                             const CaloricallyPerfectGas &gas);

/// Derivative per area of the exact slip wall flux at a tangential base state.
[[nodiscard]] Block tangent_slip_wall_jacobian(const ConservativeState &state, Vector2 outward_normal,
                                               const CaloricallyPerfectGas &gas);

enum class DiagonalKind : std::uint8_t
{
    BlockMatrix,
    Scalar,
};

struct Coupling
{
    Index row;
    Index neighbor;
    Block block;
};

/// One paired sweep for P=(D+L)D^{-1}(D+U) in the supplied cell numbering.
/// The diagonal and off-diagonal entries describe M_tau - J_approx.
class BlockLuSgs
{
  public:
    BlockLuSgs(std::span<const Block> diagonals, std::span<const Coupling> couplings);
    BlockLuSgs(Index cells, std::span<const CouplingIndex> topology, DiagonalKind kind);

    /// Map an input-order coupling to the reusable, row-packed sweep storage.
    void set_coupling(Index index, const Block &block);
    /// Return the smallest reciprocal condition estimate in the supplied basis.
    /// The caller sets its minimum acceptable value before applying the sweeps.
    [[nodiscard]] double factor_blocks(std::span<const Block> diagonals);
    void factor_scalars(std::span<const double> diagonals);
    void forward(std::span<Vector> increment) const;
    void backward(std::span<Vector> increment) const;
    [[nodiscard]] Index memory_bytes() const noexcept;

    /// Replace the integrated RHS with the solution of P delta = RHS.
    /// No allocations. The input span must have one finite entry per cell.
    void apply_in_place(std::span<Vector> increment) const;

  private:
    std::optional<detail::lusgs::ScalarSweeps> scalar_;
    std::optional<detail::lusgs::RowCouplings> block_couplings_;
    std::vector<Eigen::PartialPivLU<Block>> diagonal_;
    bool factored_{};
};
} // namespace cfd::verification::lusgs
