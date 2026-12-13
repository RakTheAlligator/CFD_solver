#pragma once

#include "cfd/compressible/residual_smoothing/EulerResidualSmoothing.hpp"
#include "cfd/compressible/state/ConservativeField.hpp"

#include <array>
#include <span>
#include <vector>

namespace cfd
{
class Mesh;

namespace detail
{
/// Finite Jacobi approximation for the symmetric harmonic-volume face graph.
/// Each call starts from the raw volume rates. No history is carried between updates.
/// The returned direction is for a pseudo-time update. Raw residual diagnostics
/// remain the responsibility of the spatial operator and convergence monitor.
class EulerImplicitResidualSmoothing
{
  public:
    using Components = std::array<double, 4>;

    EulerImplicitResidualSmoothing(const Mesh &mesh, std::span<const double> volumes,
                                   const EulerResidualSmoothingOptions &options);

    /// The input contains integrated rates in mesh cell order.
    void compute(const ConservativeField &residual);

    /// Integrated direction for a valid mesh cell, after compute() succeeds.
    [[nodiscard]] Components integrated(Index cell) const noexcept;

  private:
    struct Link
    {
        Index neighbor;
        double weight;
    };

    std::vector<double> volumes_;
    std::vector<Index> offsets_;
    std::vector<double> base_;
    std::vector<Link> links_;
    std::vector<Components> forcing_, current_, next_;
    unsigned sweeps_;
};
} // namespace detail
} // namespace cfd
