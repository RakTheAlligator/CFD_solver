#include "cfd/compressible/pseudo_time/detail/EulerLuSgs.hpp"

#include "../fluxes/detail/EulerFluxDetail.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace cfd::detail::lusgs
{
namespace
{
Row pressure_row(const PrimitiveState &primitive, const double gamma)
{
    const double u{primitive.velocity_x}, v{primitive.velocity_r};
    return (gamma - 1) * Row{.5 * (u * u + v * v), -u, -v, 1};
}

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

Row pressure_gradient(const PrimitiveState &primitive, const double gamma)
{
    const auto row{pressure_row(primitive, gamma)};
    if (!row.allFinite())
        throw std::runtime_error("Euler LU-SGS pressure gradient is not finite.");
    return row;
}

Row pressure_gradient(const ConservativeState &state, const CaloricallyPerfectGas &gas)
{
    return pressure_gradient(gas.evaluate(state).primitive, gas.gamma());
}

double spectral_bound(const EvaluatedGasState &state, const Vector2 normal)
{
    return detail::checked_component(std::abs(detail::normal_velocity(state.primitive, normal)) +
                                     state.thermodynamics.sound_speed);
}

Block normal_flux_jacobian(const ConservativeState &state, const Vector2 normal, const CaloricallyPerfectGas &gas)
{
    detail::validate_normal(normal);
    return normal_flux_jacobian(state, gas.evaluate(state).primitive, normal, gas.gamma());
}

Block normal_flux_jacobian(const ConservativeState &state, const PrimitiveState &q, const Vector2 normal,
                           const double gamma)
{
    const double w{static_cast<double>(detail::normal_velocity(q, normal))};
    const auto dw{normal_velocity_row(q.density, w, normal)};
    const auto dp{pressure_row(q, gamma)};
    Block jacobian;
    jacobian.row(0) = Row{0, normal.x, normal.y, 0};
    jacobian.row(1) = state.momentum_x * dw + normal.x * dp;
    jacobian.row(2) = state.momentum_r * dw + normal.y * dp;
    jacobian.row(3) = (state.total_energy_density + q.pressure) * dw + w * dp;
    jacobian(1, 1) += w;
    jacobian(2, 2) += w;
    jacobian(3, 3) += w;
    return checked_block(jacobian);
}

FluxJacobians frozen_rusanov(const ConservativeState &left, const ConservativeState &right, const Vector2 owner_normal,
                             const double wave_speed, const CaloricallyPerfectGas &gas)
{
    return frozen_rusanov(normal_flux_jacobian(left, owner_normal, gas), normal_flux_jacobian(right, owner_normal, gas),
                          wave_speed);
}

FluxJacobians frozen_rusanov(const Block &left, const Block &right, const double wave_speed)
{
    if (!std::isfinite(wave_speed) || wave_speed < 0)
        throw std::invalid_argument("Frozen Rusanov speed must be finite and nonnegative.");
    const Block dissipation{wave_speed * Block::Identity()};
    return {checked_block(.5 * left + .5 * dissipation), checked_block(.5 * right - .5 * dissipation)};
}

FaceBlocks implicit_face_blocks(const FluxJacobians &flux, const double revolved_area)
{
    if (!std::isfinite(revolved_area) || revolved_area < 0)
        throw std::invalid_argument("Revolved face area must be finite and nonnegative.");
    const auto left{checked_block(revolved_area * flux.left)};
    const auto right{checked_block(revolved_area * flux.right)};
    return {left, right, -left, -right};
}

RowCouplings::RowCouplings(const Index cells, const std::span<const CouplingIndex> couplings)
    : input_to_entry_(couplings.size()), offsets_(cells + 1), upper_begin_(cells), entries_(couplings.size())
{
    for (const auto &entry : couplings)
    {
        if (entry.row >= cells || entry.neighbor >= cells || entry.row == entry.neighbor)
            throw std::invalid_argument("Invalid LU-SGS off-diagonal block.");
        ++offsets_[entry.row + 1];
        if (entry.neighbor < entry.row)
            ++upper_begin_[entry.row];
    }
    std::partial_sum(offsets_.begin(), offsets_.end(), offsets_.begin());
    for (Index row = 0; row < cells; ++row)
        upper_begin_[row] += offsets_[row];
    auto lower_cursor{offsets_}, upper_cursor{upper_begin_};
    for (Index i = 0; i < couplings.size(); ++i)
    {
        const auto &entry{couplings[i]};
        auto &cursor{entry.neighbor < entry.row ? lower_cursor : upper_cursor};
        const auto storage{cursor[entry.row]++};
        input_to_entry_[i] = storage;
        entries_[storage].neighbor = entry.neighbor;
    }
}

void RowCouplings::set_coupling(const Index index, const Block &block)
{
    if (!block.allFinite())
        throw std::invalid_argument("LU-SGS off-diagonal block must be finite.");
    entries_[input_to_entry_.at(index)].block = block;
}

void RowCouplings::validate_rhs_size(const std::span<Vector> increment) const
{
    if (increment.size() != upper_begin_.size())
        throw std::invalid_argument("LU-SGS RHS must contain one entry per cell.");
}

Index RowCouplings::memory_bytes() const noexcept
{
    return (input_to_entry_.capacity() + offsets_.capacity() + upper_begin_.capacity()) * sizeof(Index) +
           entries_.capacity() * sizeof(NeighborBlock);
}

ScalarSweeps::ScalarSweeps(const Index cells, const std::span<const CouplingIndex> topology)
    : couplings_(cells, topology), diagonal_(cells)
{
}

void ScalarSweeps::set_coupling(const Index index, const Block &block)
{
    couplings_.set_coupling(index, block);
}

void ScalarSweeps::factor(const std::span<const double> diagonals)
{
    if (diagonals.size() != diagonal_.size())
        throw std::invalid_argument("Incorrect number of scalar diagonals.");
    factored_ = false;
    for (Index i = 0; i < diagonals.size(); ++i)
    {
        const double value{diagonals[i]};
        if (!std::isfinite(value) || !(value > 0))
            throw std::invalid_argument("LU-SGS scalar diagonal must be finite and positive.");
        diagonal_[i] = value;
    }
    factored_ = true;
}

void ScalarSweeps::forward(const std::span<Vector> increment) const
{
    if (!factored_)
        throw std::logic_error("LU-SGS sweeps require factored diagonals.");
    couplings_.forward(increment,
                       [this](const Index row, const Vector &rhs) -> Vector { return rhs / diagonal_[row]; });
}

void ScalarSweeps::backward(const std::span<Vector> increment) const
{
    if (!factored_)
        throw std::logic_error("LU-SGS sweeps require factored diagonals.");
    couplings_.backward(increment,
                        [this](const Index row, const Vector &rhs) -> Vector { return rhs / diagonal_[row]; });
}

Index ScalarSweeps::memory_bytes() const noexcept
{
    return diagonal_.capacity() * sizeof(double) + couplings_.memory_bytes();
}
} // namespace cfd::detail::lusgs
