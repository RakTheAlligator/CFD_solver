#pragma once

#include "cfd/compressible/state/CaloricallyPerfectGas.hpp"
#include "cfd/math/Vector2.hpp"
#include "cfd/mesh/Types.hpp"

#include <Eigen/Core>

#include <span>
#include <stdexcept>
#include <vector>

namespace cfd::detail::lusgs
{
using Vector = Eigen::Vector4d;
using Row = Eigen::RowVector4d;
using Block = Eigen::Matrix4d;

/// Internal forms reuse the accepted state's EOS evaluation across incident faces.
[[nodiscard]] Row pressure_gradient(const PrimitiveState &primitive, double gamma);
[[nodiscard]] Block normal_flux_jacobian(const ConservativeState &state, const PrimitiveState &primitive,
                                         Vector2 normal, double gamma);
[[nodiscard]] double spectral_bound(const EvaluatedGasState &state, Vector2 normal);

[[nodiscard]] Row pressure_gradient(const ConservativeState &state, const CaloricallyPerfectGas &gas);
[[nodiscard]] Block normal_flux_jacobian(const ConservativeState &state, Vector2 normal,
                                         const CaloricallyPerfectGas &gas);

struct FluxJacobians
{
    Block left;
    Block right;
};

/// Derivatives per unit area with the caller-supplied Rusanov wave speed held fixed.
[[nodiscard]] FluxJacobians frozen_rusanov(const Block &left, const Block &right, double wave_speed);
[[nodiscard]] FluxJacobians frozen_rusanov(const ConservativeState &left, const ConservativeState &right,
                                           Vector2 owner_normal, double wave_speed, const CaloricallyPerfectGas &gas);

struct FaceBlocks
{
    Block owner_owner;
    Block owner_neighbor;
    Block neighbor_owner;
    Block neighbor_neighbor;
};

/// Contribution to M_tau - dR/dU, where R adds sources and subtracts outward fluxes.
[[nodiscard]] FaceBlocks implicit_face_blocks(const FluxJacobians &flux, double revolved_area);

struct CouplingIndex
{
    Index row{};
    Index neighbor{};
};

/// Cell-numbered, row-packed off-diagonal blocks of M_tau - J_approx.
/// Each row preserves the supplied order within its lower and upper parts.
class RowCouplings
{
  public:
    RowCouplings(Index cells, std::span<const CouplingIndex> topology);
    void set_coupling(Index index, const Block &block);
    [[nodiscard]] Index memory_bytes() const noexcept;

    template <typename Solve> void forward(const std::span<Vector> increment, const Solve &solve) const
    {
        validate_rhs_size(increment);
        for (Index row = 0; row < increment.size(); ++row)
        {
            Vector rhs{increment[row]};
            for (Index k = offsets_[row]; k < upper_begin_[row]; ++k)
            {
                const auto &entry{entries_[k]};
                rhs.noalias() -= entry.block * increment[entry.neighbor];
            }
            increment[row] = solve(row, rhs);
        }
    }

    template <typename Solve> void backward(const std::span<Vector> increment, const Solve &solve) const
    {
        validate_rhs_size(increment);
        for (Index row = increment.size(); row > 0;)
        {
            --row;
            if (upper_begin_[row] == offsets_[row + 1])
                continue;
            Vector upper{Vector::Zero()};
            for (Index k = upper_begin_[row]; k < offsets_[row + 1]; ++k)
            {
                const auto &entry{entries_[k]};
                upper.noalias() += entry.block * increment[entry.neighbor];
            }
            increment[row] -= solve(row, upper);
        }
    }

  private:
    struct NeighborBlock
    {
        Index neighbor{};
        Block block{Block::Zero()};
    };

    void validate_rhs_size(std::span<Vector> increment) const;

    std::vector<Index> input_to_entry_;
    std::vector<Index> offsets_;
    std::vector<Index> upper_begin_;
    std::vector<NeighborBlock> entries_;
};

/// One paired sweep solving (D+L)D^{-1}(D+U) delta = RHS.
/// The topology is immutable and the coefficients can be prepared repeatedly.
class ScalarSweeps
{
  public:
    ScalarSweeps(Index cells, std::span<const CouplingIndex> topology);
    void set_coupling(Index index, const Block &block);
    void factor(std::span<const double> diagonals);
    void forward(std::span<Vector> increment) const;
    void backward(std::span<Vector> increment) const;
    [[nodiscard]] Index memory_bytes() const noexcept;

  private:
    RowCouplings couplings_;
    std::vector<double> diagonal_;
    bool factored_{};
};
} // namespace cfd::detail::lusgs
