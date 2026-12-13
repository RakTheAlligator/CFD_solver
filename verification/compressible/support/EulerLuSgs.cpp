#include "EulerLuSgs.hpp"

#include "../../../src/compressible/fluxes/detail/EulerFluxDetail.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace cfd::verification::lusgs
{
namespace
{
Row normal_velocity_row(const double density, const double velocity, const Vector2 normal)
{
    return Row{-velocity, normal.x, normal.y, 0} / density;
}

Block checked_block(const Block &block)
{
    if (!block.allFinite())
        throw std::runtime_error("Euler LU-SGS Jacobian is not finite.");
    return block;
}
} // namespace

Block pressure_source_jacobian(const ConservativeState &state, const double source_area,
                               const CaloricallyPerfectGas &gas)
{
    return pressure_source_jacobian(pressure_gradient(state, gas), source_area);
}

Block pressure_source_jacobian(const Row &gradient, const double source_area)
{
    if (!std::isfinite(source_area) || source_area <= 0)
        throw std::invalid_argument("Integrated pressure source area must be finite and positive.");
    Block jacobian{Block::Zero()};
    jacobian.row(2) = source_area * gradient;
    return checked_block(jacobian);
}

Block tangent_slip_wall_jacobian(const ConservativeState &state, const Vector2 outward_normal,
                                 const CaloricallyPerfectGas &gas)
{
    detail::validate_normal(outward_normal);
    return tangent_slip_wall_jacobian(gas.evaluate(state), outward_normal, gas.gamma());
}

bool wall_is_tangent(const EvaluatedGasState &state, const Vector2 normal)
{
    const auto &q{state.primitive};
    const double scale{std::max({std::abs(q.velocity_x), std::abs(q.velocity_r), state.thermodynamics.sound_speed})};
    return std::abs(detail::normal_velocity(q, normal)) <= 64 * std::numeric_limits<double>::epsilon() * scale;
}

Block tangent_slip_wall_jacobian(const EvaluatedGasState &evaluated, const Vector2 outward_normal, const double gamma)
{
    if (!wall_is_tangent(evaluated, outward_normal))
        throw std::invalid_argument("Slip wall Jacobian requires a tangential base state.");
    const auto &q{evaluated.primitive};
    const double w{static_cast<double>(detail::normal_velocity(q, outward_normal))};
    const double sound{evaluated.thermodynamics.sound_speed};
    const auto dp{pressure_gradient(q, gamma)};
    const auto dw{normal_velocity_row(q.density, w, outward_normal)};
    const Row wall_pressure{dp + (q.density * sound) * dw};
    Block jacobian{Block::Zero()};
    jacobian.row(1) = outward_normal.x * wall_pressure;
    jacobian.row(2) = outward_normal.y * wall_pressure;
    return checked_block(jacobian);
}

namespace
{
std::vector<CouplingIndex> addresses(const std::span<const Coupling> couplings)
{
    std::vector<CouplingIndex> result;
    result.reserve(couplings.size());
    for (const auto &entry : couplings)
        result.push_back({entry.row, entry.neighbor});
    return result;
}
} // namespace

BlockLuSgs::BlockLuSgs(const std::span<const Block> diagonals, const std::span<const Coupling> couplings)
    : BlockLuSgs(diagonals.size(), addresses(couplings), DiagonalKind::BlockMatrix)
{
    (void)factor_blocks(diagonals);
    for (Index i = 0; i < couplings.size(); ++i)
        set_coupling(i, couplings[i].block);
}

BlockLuSgs::BlockLuSgs(const Index cells, const std::span<const CouplingIndex> topology, const DiagonalKind kind)
{
    switch (kind)
    {
    case DiagonalKind::Scalar:
        scalar_.emplace(cells, topology);
        return;
    case DiagonalKind::BlockMatrix:
        block_couplings_.emplace(cells, topology);
        diagonal_.resize(cells);
        return;
    }
    throw std::invalid_argument("Unknown LU-SGS diagonal kind.");
}

void BlockLuSgs::set_coupling(const Index index, const Block &block)
{
    if (scalar_)
        scalar_->set_coupling(index, block);
    else if (block_couplings_)
        block_couplings_->set_coupling(index, block);
    else
        throw std::logic_error("Missing block LU-SGS coupling storage.");
}

double BlockLuSgs::factor_blocks(const std::span<const Block> diagonals)
{
    if (!block_couplings_)
        throw std::logic_error("Block LU-SGS factors need block storage.");
    if (diagonals.size() != diagonal_.size())
        throw std::invalid_argument("Incorrect number of block diagonals.");
    factored_ = false;
    double minimum{1.0};
    for (Index i = 0; i < diagonals.size(); ++i)
    {
        const auto &block{diagonals[i]};
        if (!block.allFinite())
            throw std::invalid_argument("LU-SGS diagonal must be finite.");
        auto &factor{diagonal_[i]};
        factor.compute(block);
        const auto &lu{factor.matrixLU()};
        if (!lu.allFinite() || (lu.diagonal().array() == 0).any())
            throw std::invalid_argument("LU-SGS diagonal must have finite factors and nonzero pivots.");
        const double condition{factor.rcond()};
        if (!std::isfinite(condition) || !(condition > 0))
            throw std::invalid_argument("LU-SGS block reciprocal condition estimate is invalid.");
        minimum = std::min(minimum, condition);
    }
    factored_ = true;
    return minimum;
}

void BlockLuSgs::factor_scalars(const std::span<const double> diagonals)
{
    if (!scalar_)
        throw std::logic_error("Scalar LU-SGS factors need scalar storage.");
    scalar_->factor(diagonals);
}

void BlockLuSgs::apply_in_place(const std::span<Vector> increment) const
{
    forward(increment);
    backward(increment);
}

void BlockLuSgs::forward(const std::span<Vector> increment) const
{
    if (scalar_)
        scalar_->forward(increment);
    else if (factored_ && block_couplings_)
        block_couplings_->forward(
            increment, [this](const Index row, const Vector &rhs) -> Vector { return diagonal_[row].solve(rhs); });
    else
        throw std::logic_error("LU-SGS sweeps require factored diagonals.");
}

void BlockLuSgs::backward(const std::span<Vector> increment) const
{
    if (scalar_)
        scalar_->backward(increment);
    else if (factored_ && block_couplings_)
        block_couplings_->backward(
            increment, [this](const Index row, const Vector &rhs) -> Vector { return diagonal_[row].solve(rhs); });
    else
        throw std::logic_error("LU-SGS sweeps require factored diagonals.");
}

Index BlockLuSgs::memory_bytes() const noexcept
{
    return (scalar_ ? scalar_->memory_bytes() : 0) + (block_couplings_ ? block_couplings_->memory_bytes() : 0) +
           diagonal_.capacity() * sizeof(decltype(diagonal_)::value_type);
}
} // namespace cfd::verification::lusgs
