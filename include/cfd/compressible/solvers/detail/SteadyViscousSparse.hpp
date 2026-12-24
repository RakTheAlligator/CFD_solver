#pragma once

#include "cfd/compressible/reconstruction/detail/AxisymmetricEulerQuadrature.hpp"
#include "cfd/compressible/viscous/AxisymmetricViscousWalls.hpp"
#include "cfd/geometry/AxisymmetricGeometry.hpp"
#include "cfd/linear_algebra/detail/EigenCompressedColumns.hpp"
#include "cfd/mesh/Mesh.hpp"

#include <Eigen/Core>
#include <Eigen/SparseLU>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace cfd::detail::steady_viscous
{

inline constexpr auto wall_rule{WallNormalGradient::PolynomialMoments};

inline bool has_ports(std::span<const ViscousWallPatch> patches)
{
    return std::ranges::any_of(patches,
                               [](const auto &patch) { return std::holds_alternative<ViscousOpenBoundary>(patch); });
}

inline WallNormalGradient wall_gradient(std::span<const ViscousWallPatch> patches)
{
    return has_ports(patches) ? WallNormalGradient::ProjectedOwner : wall_rule;
}

inline void require(const bool ok, const std::string_view message)
{
    if (!ok)
        throw std::runtime_error(std::string(message));
}

using Vec = Eigen::VectorXd;
using Sparse = detail::EigenCompressedMatrix;
using SparseIndex = detail::EigenSparseIndex;

inline Eigen::Index component_index(const Index cell, const Index part)
{
    return static_cast<Eigen::Index>(4 * cell + part);
}

inline void unique_cells(std::vector<Index> &cells)
{
    std::ranges::sort(cells);
    cells.erase(std::ranges::unique(cells).begin(), cells.end());
}

/// Dependencies of the pilot's constant-state Euler and affine fitted viscous
/// residual. Conservative means feed four coupled output rows per cell.
inline std::vector<std::vector<Index>> coupled_rows(const AxisymmetricGeometry &geometry,
                                                    const std::span<const ViscousWallPatch> patches)
{
    const auto &mesh{geometry.mesh()};
    const detail::AxisymmetricEulerQuadrature quadrature{geometry, detail::EulerFaceRule::GaussTwoPoint};
    const AxisymmetricViscousWalls walls{geometry, quadrature, {patches, wall_gradient(patches)}};
    require(std::ranges::all_of(mesh.nodes(), [](Point2 p) { return p.y > 0; }),
            "The steady sparse solver requires an off-axis annulus.");
    const AxisymmetricPhysicalGradients fits{geometry, PhysicalGradientBasis::Affine};
    std::vector<std::vector<Index>> adjacent(mesh.cell_count());
    for (const auto &face : mesh.face_adjacencies())
        if (!face.is_boundary())
        {
            adjacent.at(face.owner).push_back(face.neighbor);
            adjacent.at(face.neighbor).push_back(face.owner);
        }

    auto gradient_inputs{adjacent};
    for (Index cell = 0; cell < adjacent.size(); ++cell)
    {
        const auto m{fits.metrics()[cell]};
        auto &inputs{gradient_inputs.at(cell)};
        require(m.first_rows == inputs.size(), "Unexpected viscous affine fit stencil.");
        inputs.push_back(cell);
        if (m.rows != m.first_rows)
            for (const auto near : adjacent.at(cell))
            {
                const auto &second{adjacent.at(near)};
                inputs.insert(inputs.end(), second.begin(), second.end());
            }
        unique_cells(inputs);
        require(inputs.size() == m.rows + 1, "The affine fit row count does not match the structural stencil.");
    }

    auto rows{gradient_inputs}; // Cell decoding, local Euler hoop and fitted viscous hoop.
    const auto append = [&](const Index row, const std::span<const Index> columns) {
        auto &cells{rows.at(row)};
        cells.insert(cells.end(), columns.begin(), columns.end());
    };
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto a{mesh.face_adjacencies()[face]};
        if (a.is_boundary())
        {
            // Constant convective traces depend on the owner. Projected
            // viscous boundary samples also read its existing affine fit.
            if (walls.is_wall(face))
                append(a.owner, walls.moment_cells(face));
        }
        else
        {
            append(a.owner, gradient_inputs.at(a.neighbor));
            append(a.neighbor, gradient_inputs.at(a.owner));
        }
    }
    for (auto &row : rows)
        unique_cells(row);
    return rows;
}

struct SparseSolve
{
    Vec update;
    double factor_seconds{}, solve_seconds{}, defect{};
    Index factor_nonzeros{};
    bool factorized{};
};

enum class FactorizationReuse : std::uint8_t
{
    None,
    SameShift
};

class ColoredJacobian
{
  public:
    ColoredJacobian(const AxisymmetricGeometry &geometry, const std::span<const ViscousWallPatch> patches,
                    const FactorizationReuse reuse)
        : reuse_(reuse)
    {
        const auto rows{coupled_rows(geometry, patches)};
        std::vector<std::vector<Index>> by_column(rows.size());
        for (Index row = 0; row < rows.size(); ++row)
            for (const Index column : rows.at(row))
                by_column.at(column).push_back(row);
        color(rows, by_column);

        constexpr auto max_index{static_cast<Index>(std::numeric_limits<SparseIndex>::max())};
        require(rows.size() <= max_index / 4, "Too many sparse steady unknowns.");
        std::vector<SparseIndex> offsets{0}, indices;
        for (const auto &affected : by_column)
            for (Index k = 0; k < 4; ++k)
            {
                require(affected.size() <= (max_index - indices.size()) / 4, "Too many sparse steady entries.");
                for (const auto cell : affected)
                    for (Index component = 0; component < 4; ++component)
                        indices.push_back(static_cast<SparseIndex>(component_index(cell, component)));
                offsets.push_back(static_cast<SparseIndex>(indices.size()));
            }
        jacobian_ = detail::make_eigen_compressed_columns(offsets, indices);
        auxiliary_ = detail::make_eigen_compressed_columns(offsets, indices);
        pending_.resize(indices.size());
        // A specified outlet pressure fixes the pressure level. Keep all
        // continuity rows and allow mass to enter or leave through the ports.
        if (!has_ports(patches))
        {
            volume_weights_.resize(geometry.cell_volumes().size());
            const auto volumes{geometry.cell_volumes()};
            const auto total{std::accumulate(volumes.begin(), volumes.end(), 0.)};
            require(total > 0 && std::isfinite(total), "The sparse mass constraint needs a positive finite volume.");
            std::ranges::transform(volumes, volume_weights_.begin(), [total](double v) { return v / total; });
            mass_row_rhs_ = Vec::Zero(jacobian_.rows());
            mass_row_rhs_[0] = 1;
        }
        require(auxiliary_.isCompressed() && auxiliary_.cols() > 0,
                "The colored direction requires a nonempty compressed pattern.");
        solver_.analyzePattern(auxiliary_);
    }

    [[nodiscard]] const std::vector<std::vector<Index>> &groups() const noexcept
    {
        return groups_;
    }

    void set_trial_column(const Index cell, const Index component, const Vec &plus, const Vec &minus, const double step)
    {
        const auto column{component_index(cell, component)};
        for (auto slot = jacobian_.outerIndexPtr()[column]; slot < jacobian_.outerIndexPtr()[column + 1]; ++slot)
        {
            const auto row{jacobian_.innerIndexPtr()[slot]};
            pending_.at(static_cast<Index>(slot)) = (plus[row] - minus[row]) / step;
        }
    }

    void accept_trial_values()
    {
        require(std::ranges::all_of(pending_, [](double value) { return std::isfinite(value); }),
                "The colored Jacobian contains a nonfinite value.");
        std::ranges::copy(pending_, jacobian_.valuePtr());
        factor_step_ = 0;
    }

    [[nodiscard]] Vec apply(const Vec &direction) const
    {
        return jacobian_ * direction;
    }

    [[nodiscard]] double coefficient(const Eigen::Index row, const Eigen::Index column) const
    {
        return jacobian_.coeff(row, column);
    }

    [[nodiscard]] bool has_slot(const Eigen::Index row, const Eigen::Index column) const
    {
        return std::binary_search(jacobian_.innerIndexPtr() + jacobian_.outerIndexPtr()[column],
                                  jacobian_.innerIndexPtr() + jacobian_.outerIndexPtr()[column + 1], row);
    }

    [[nodiscard]] Index nonzeros() const
    {
        return static_cast<Index>(jacobian_.nonZeros());
    }

    [[nodiscard]] Index structural_bytes() const
    {
        const auto matrix{nonzeros() * (sizeof(double) + sizeof(SparseIndex)) +
                          (static_cast<Index>(jacobian_.cols()) + 1) * sizeof(SparseIndex)};
        Index colors{groups_.capacity() * sizeof(std::vector<Index>)};
        for (const auto &group : groups_)
            colors += group.capacity() * sizeof(Index);
        return 2 * matrix + pending_.capacity() * sizeof(double) + colors +
               volume_weights_.capacity() * sizeof(double) + static_cast<Index>(mass_row_rhs_.size()) * sizeof(double);
    }

    [[nodiscard]] SparseSolve solve(const Vec &rate, const double dt)
    {
        using Clock = std::chrono::steady_clock;
        require(dt > 0 && std::isfinite(dt), "Sparse pseudo-time requires a positive finite shift step.");
        const bool factorized{reuse_ == FactorizationReuse::None || factor_step_ != dt};
        const auto started{Clock::now()};
        if (factorized)
            factorize(dt);
        const auto factored{Clock::now()};
        Vec rhs{rate};
        if (!volume_weights_.empty())
            rhs[0] = 0;
        Vec update{solver_.solve(rhs)};
        require(solver_.info() == Eigen::Success && update.allFinite(), "Sparse pseudo-time solve failed.");
        if (!volume_weights_.empty())
            enforce_mass(update);
        Vec residual{auxiliary_ * update - rhs};
        if (!volume_weights_.empty())
            residual[0] = static_cast<double>(gauge(update));
        const auto defect{residual.cwiseAbs().maxCoeff() / std::max(1., rhs.cwiseAbs().maxCoeff())};
        require(update.allFinite() && defect < 2e-12, "Sparse implicit update failed its linear defect check.");
        return {std::move(update),
                factorized ? std::chrono::duration<double>(factored - started).count() : 0,
                std::chrono::duration<double>(Clock::now() - factored).count(),
                defect,
                static_cast<Index>(solver_.nnzL() + solver_.nnzU()),
                factorized};
    }

  private:
    [[nodiscard]] long double gauge(const Vec &v) const
    {
        long double sum{};
        for (Index cell = 0; cell < volume_weights_.size(); ++cell)
            sum += static_cast<long double>(volume_weights_.at(cell)) * v[component_index(cell, 0)];
        return sum;
    }

    void enforce_mass(Vec &update)
    {
        const Vec response{solver_.solve(mass_row_rhs_)};
        require(solver_.info() == Eigen::Success && response.allFinite(), "Sparse mass response failed.");
        const auto denominator{gauge(response)};
        require(std::abs(denominator) > 1e-14L && std::isfinite(denominator), "Sparse mass gauge is singular.");
        update -= static_cast<double>(gauge(update) / denominator) * response;
    }

    void factorize(const double dt)
    {
        factor_step_ = 0;
        for (Eigen::Index col = 0; col < jacobian_.cols(); ++col)
            for (SparseIndex slot = jacobian_.outerIndexPtr()[col]; slot < jacobian_.outerIndexPtr()[col + 1]; ++slot)
            {
                const auto row{jacobian_.innerIndexPtr()[slot]};
                const auto shift{row == col ? 1 / dt : 0};
                auxiliary_.valuePtr()[slot] =
                    row == 0 && !volume_weights_.empty() ? (col == 0 ? 1. : 0.) : shift - jacobian_.valuePtr()[slot];
            }
        solver_.factorize(auxiliary_);
        require(solver_.info() == Eigen::Success, "Sparse pseudo-time factorization failed.");
        factor_step_ = dt;
    }

    void color(const std::vector<std::vector<Index>> &rows, const std::vector<std::vector<Index>> &columns)
    {
        std::vector<Index> colors(rows.size(), invalid_index), excluded(rows.size(), invalid_index);
        for (Index col = 0; col < columns.size(); ++col)
        {
            for (const auto row : columns.at(col))
                for (const auto other : rows.at(row))
                    if (colors.at(other) != invalid_index)
                        excluded.at(colors.at(other)) = col;
            const auto available{std::ranges::find_if(excluded, [col](const Index mark) { return mark != col; })};
            const auto selected{static_cast<Index>(available - excluded.begin())};
            require(selected < rows.size(), "The computed coloring exhausted the cell count.");
            colors.at(col) = selected;
            if (selected == groups_.size())
                groups_.emplace_back();
            groups_.at(selected).push_back(col);
        }
        std::vector<Index> visits(rows.size(), invalid_index);
        for (Index g = 0; g < groups_.size(); ++g)
            for (const auto col : groups_.at(g))
                for (const auto row : columns.at(col))
                {
                    require(visits.at(row) != g, "Two same-color columns affect one residual row.");
                    visits.at(row) = g;
                }
    }

    Sparse jacobian_, auxiliary_;
    Eigen::SparseLU<Sparse> solver_;
    std::vector<std::vector<Index>> groups_;
    std::vector<double> pending_, volume_weights_;
    Vec mass_row_rhs_;
    FactorizationReuse reuse_;
    double factor_step_{};
};

} // namespace cfd::detail::steady_viscous
