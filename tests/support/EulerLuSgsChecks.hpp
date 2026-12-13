#pragma once

#include "cfd/compressible/fluxes/EulerFlux.hpp"
#include "compressible/support/EulerLuSgs.hpp"

#include <string_view>

namespace cfd::test::lusgs
{
using verification::lusgs::Block;
using verification::lusgs::Vector;

inline Vector components(const ConservativeState &u)
{
    return {u.density, u.momentum_x, u.momentum_r, u.total_energy_density};
}

inline Vector components(const EulerFlux &f)
{
    return {f.mass, f.momentum_x, f.momentum_r, f.energy};
}

inline ConservativeState state(const Vector &u)
{
    return {u[0], u[1], u[2], u[3]};
}

template <class Function>
Eigen::MatrixXd centered(const Eigen::VectorXd &base, const Eigen::VectorXd &scales, const double step,
                         const Function &evaluate)
{
    Eigen::MatrixXd jacobian(evaluate(base).size(), base.size());
    for (Eigen::Index col = 0; col < base.size(); ++col)
    {
        Eigen::VectorXd plus{base}, minus{base};
        plus[col] += step * scales[col];
        minus[col] -= step * scales[col];
        jacobian.col(col) = (evaluate(plus) - evaluate(minus)) / (2 * step * scales[col]);
    }
    return jacobian;
}

void check_sweep(std::span<const Block> diagonals, std::span<const verification::lusgs::Coupling> couplings,
                 std::string_view label);
void check_meshes();
} // namespace cfd::test::lusgs
