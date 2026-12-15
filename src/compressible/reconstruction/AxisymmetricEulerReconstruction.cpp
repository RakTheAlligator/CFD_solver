#include "cfd/compressible/reconstruction/AxisymmetricEulerReconstruction.hpp"

#include "cfd/compressible/state/CaloricallyPerfectGas.hpp"
#include "cfd/geometry/AxisymmetricGeometry.hpp"
#include "cfd/mesh/Mesh.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

namespace cfd
{
namespace
{

constexpr std::array components{&ConservativeState::density, &ConservativeState::momentum_x,
                                &ConservativeState::momentum_r, &ConservativeState::total_energy_density};
constexpr std::array even_components{&ConservativeState::density, &ConservativeState::momentum_x,
                                     &ConservativeState::total_energy_density};

bool finite(const ConservativeState &state)
{
    return std::ranges::all_of(components, [&state](auto component) { return std::isfinite(state.*component); });
}

void append_face_neighbors(const Mesh &mesh, const Index center, const Index ring_cell, std::vector<Index> &neighbors)
{
    const auto offsets{mesh.cell_node_offsets()};
    for (const auto face : mesh.cell_faces().subspan(offsets[ring_cell], offsets[ring_cell + 1] - offsets[ring_cell]))
    {
        const auto &adjacency{mesh.face_adjacencies()[face]};
        if (adjacency.is_boundary())
            continue;
        const Index other{adjacency.owner == ring_cell ? adjacency.neighbor : adjacency.owner};
        if (other != center && std::ranges::find(neighbors, other) == neighbors.end())
            neighbors.push_back(other);
    }
}

bool touches_axis(const Mesh &mesh, const Index cell)
{
    const auto offsets{mesh.cell_node_offsets()};
    const auto nodes{mesh.cell_nodes().subspan(offsets[cell], offsets[cell + 1] - offsets[cell])};
    return std::ranges::any_of(nodes, [&mesh](Index node) { return mesh.nodes()[node].y == 0; });
}

struct WeightedRow
{
    Vector2 direction;
    double length;
};

struct NormalMatrix
{
    double xx{}, xr{}, rr{};

    [[nodiscard]] double determinant() const
    {
        return xx * rr - xr * xr;
    }

    [[nodiscard]] bool resolves_gradient() const
    {
        // det(M)/trace(M)^2 is dimensionless and bounds the conditioning of
        // the normalized least-squares system. Reject nearly collinear rows.
        constexpr double min_relative_determinant{1e-8};
        const double trace{xx + rr};
        return determinant() > min_relative_determinant * trace * trace;
    }

    [[nodiscard]] double reciprocal_condition() const
    {
        const double largest{.5 * (xx + rr + std::hypot(xx - rr, 2 * xr))};
        return largest > 0 ? std::max(0., determinant() / (largest * largest)) : 0.;
    }
};

NormalMatrix append_rows(const std::span<const Point2> centers, const Index cell,
                         const std::span<const Index> neighbors, std::vector<WeightedRow> &rows, NormalMatrix matrix,
                         const double radial_scale)
{
    const auto center{centers[cell]};
    for (const auto neighbor : neighbors)
    {
        const auto other{centers[neighbor]};
        const double dx{other.x - center.x}, dr{(other.y - center.y) / radial_scale};
        const double length{std::hypot(dx, dr)};
        if (!(length > 0) || !std::isfinite(length))
            throw std::runtime_error("Invalid least-squares center separation in cell " + std::to_string(cell) + ".");
        const Vector2 direction{dx / length, dr / length};
        rows.push_back({direction, length});
        matrix.xx += direction.x * direction.x;
        matrix.xr += direction.x * direction.y;
        matrix.rr += direction.y * direction.y;
    }
    return matrix;
}

struct WeightedCenters
{
    Point2 even{}, odd{};
};

WeightedCenters parity_centers(const Mesh &mesh, const Index cell, const double even_x)
{
    const auto offsets{mesh.cell_node_offsets()};
    const auto ids{mesh.cell_nodes().subspan(offsets[cell], offsets[cell + 1] - offsets[cell])};
    const auto a{mesh.nodes()[ids.front()]};
    // Product Gauss-3 under the triangle Duffy map integrates degree four
    // radial moments exactly, including the linear Jacobian.
    constexpr long double d{0.387298334620741688517926539978L};
    constexpr std::array points{.5L - d, .5L, .5L + d}, weights{5.L / 18, 4.L / 9, 5.L / 18};
    long double m1{}, m2{}, m3{}, m4{}, x2{};
    for (Index i = 1; i + 1 < ids.size(); ++i)
    {
        const auto b{mesh.nodes()[ids[i]]}, c{mesh.nodes()[ids[i + 1]]};
        const long double bx{static_cast<long double>(b.x) - a.x}, br{static_cast<long double>(b.y) - a.y};
        const long double cx{static_cast<long double>(c.x) - a.x}, cr{static_cast<long double>(c.y) - a.y};
        const auto jac{std::abs(bx * cr - br * cx)};
        for (Index q = 0; q < points.size(); ++q)
            for (Index k = 0; k < points.size(); ++k)
            {
                const auto t{(1 - points[q]) * points[k]};
                const auto r{a.y + points[q] * br + t * cr};
                const auto x{points[q] * bx + t * cx};
                const auto w1{weights[q] * weights[k] * (1 - points[q]) * jac * r};
                const auto w2{w1 * r};
                m1 += w1;
                m2 += w2;
                m3 += w2 * r;
                m4 += w2 * r * r;
                x2 += w2 * x;
            }
    }
    if (!(m1 > 0) || !(m2 > 0))
        throw std::runtime_error("Invalid parity moment measure in cell " + std::to_string(cell) + ".");
    const WeightedCenters centers{{even_x, static_cast<double>(m3 / m1)},
                                  {static_cast<double>(a.x + x2 / m2), static_cast<double>(m4 / m2)}};
    if (!std::isfinite(centers.odd.x) || !(centers.even.y > 0) || !(centers.odd.y > 0) ||
        !std::isfinite(centers.even.y) || !std::isfinite(centers.odd.y))
        throw std::runtime_error("Invalid parity moments in cell " + std::to_string(cell) + ".");
    return centers;
}

} // namespace

AxisymmetricEulerReconstruction::AxisymmetricEulerReconstruction(const AxisymmetricGeometry &geometry,
                                                                 const EulerAxisReconstruction axis,
                                                                 const EulerStencilExtent extent,
                                                                 const std::span<EulerReconstructionMetrics> metrics)
    : geometry_(geometry)
{
    const auto &mesh{geometry.mesh()};
    if (!metrics.empty() && metrics.size() != mesh.cell_count())
        throw std::invalid_argument("Reconstruction metrics must cover all mesh cells.");
    if (extent != EulerStencilExtent::Automatic && extent != EulerStencilExtent::Minimal &&
        extent != EulerStencilExtent::TwoRings)
        throw std::invalid_argument("Unknown Euler stencil extent.");
    std::ranges::fill(metrics, EulerReconstructionMetrics{});
    const auto volume_centers{geometry_.volume_centers()};
    std::vector<Index> neighbors;
    std::vector<WeightedRow> rows;
    const auto build_stencils = [&](const std::span<const Point2> centers, std::vector<Index> &offsets,
                                    std::vector<StencilEntry> &stencil, const bool parity_basis,
                                    EulerStencilMetrics EulerReconstructionMetrics::*family) {
        offsets.reserve(mesh.cell_count() + 1);
        offsets.push_back(0);
        stencil.reserve(mesh.cell_faces().size());
        for (Index cell = 0; cell < mesh.cell_count(); ++cell)
        {
            const double scale{parity_basis ? 2 * std::sqrt(centers[cell].y) : 1};
            neighbors.clear();
            rows.clear();
            append_face_neighbors(mesh, cell, cell, neighbors);
            auto matrix{append_rows(centers, cell, neighbors, rows, {}, scale)};
            const auto first_count{neighbors.size()};
            const auto first_rcond{metrics.empty() ? 0. : matrix.reciprocal_condition()};
            // A just-determined fit on an axis-contact triangle extrapolates
            // along flux-carrying faces without any redundant neighbor data.
            const bool axis_support{extent == EulerStencilExtent::Automatic && parity_basis && first_count <= 2 &&
                                    mesh.cell_types()[cell] == CellType::Triangle && touches_axis(mesh, cell)};
            if (extent == EulerStencilExtent::TwoRings || axis_support || !matrix.resolves_gradient())
            {
                for (Index i = 0; i < first_count; ++i)
                    append_face_neighbors(mesh, cell, neighbors[i], neighbors);
                matrix = append_rows(centers, cell, std::span{neighbors}.subspan(first_count), rows, matrix, scale);
            }
            if (!matrix.resolves_gradient())
                throw std::runtime_error("Insufficient independent least-squares directions in cell " +
                                         std::to_string(cell) + " after two face-neighbor rings.");

            const double det{matrix.determinant()};
            double coefficient_l1{};
            for (Index i = 0; i < rows.size(); ++i)
            {
                const auto [v, length]{rows[i]};
                const Vector2 coefficient{((matrix.rr * v.x - matrix.xr * v.y) / det) / length,
                                          ((matrix.xx * v.y - matrix.xr * v.x) / det) / length};
                if (!std::isfinite(coefficient.x) || !std::isfinite(coefficient.y))
                    throw std::runtime_error("Invalid least-squares coefficient in cell " + std::to_string(cell) + ".");
                stencil.push_back({neighbors[i], coefficient});
                if (!metrics.empty())
                    coefficient_l1 += std::hypot(coefficient.x, coefficient.y);
            }
            if (!metrics.empty())
                metrics[cell].*family = {first_count, neighbors.size(), first_rcond, matrix.reciprocal_condition(),
                                         coefficient_l1};
            offsets.push_back(stencil.size());
        }
    };
    if (axis == EulerAxisReconstruction::PolynomialParity)
    {
        std::vector<Point2> even, odd;
        even.reserve(mesh.cell_count());
        odd.reserve(mesh.cell_count());
        parity_.reserve(mesh.cell_count());
        for (Index cell = 0; cell < mesh.cell_count(); ++cell)
        {
            const auto [ce, co]{parity_centers(mesh, cell, volume_centers[cell].x)};
            const auto inverse_radius{1 / volume_centers[cell].y};
            if (!std::isfinite(inverse_radius))
                throw std::runtime_error("Unrepresentable inverse mean radius in cell " + std::to_string(cell) + ".");
            even.push_back(ce);
            odd.push_back(co);
            parity_.push_back({ce, co, 2 * std::sqrt(ce.y), 2 * std::sqrt(co.y), inverse_radius});
        }
        build_stencils(even, offsets_, stencil_, true, &EulerReconstructionMetrics::even);
        build_stencils(odd, odd_offsets_, odd_stencil_, true, &EulerReconstructionMetrics::odd);
    }
    else
        build_stencils(volume_centers, offsets_, stencil_, false, &EulerReconstructionMetrics::even);
    if (axis == EulerAxisReconstruction::Regular)
        for (Index cell = 0; cell < mesh.cell_count(); ++cell)
            if (touches_axis(mesh, cell))
                axis_cells_.push_back(cell);
}

EulerParityFit AxisymmetricEulerReconstruction::even_parity_fit(const Index cell) const
{
    return parity_fit(cell, false);
}

EulerParityFit AxisymmetricEulerReconstruction::odd_parity_fit(const Index cell) const
{
    return parity_fit(cell, true);
}

EulerParityFit AxisymmetricEulerReconstruction::parity_fit(const Index cell, const bool odd) const
{
    const auto &own{parity_.at(cell)};
    EulerParityFit fit{odd ? own.odd : own.even, odd ? own.odd_scale : own.even_scale};
    const auto &offsets{odd ? odd_offsets_ : offsets_};
    const auto &stencil{odd ? odd_stencil_ : stencil_};
    for (const auto &entry : std::span{stencil}.subspan(offsets[cell], offsets[cell + 1] - offsets[cell]))
    {
        const auto &neighbor{parity_[entry.cell]};
        const auto other{odd ? neighbor.odd : neighbor.even};
        const double x{other.x - fit.center.x}, r{(other.y - fit.center.y) / fit.radial_scale};
        const double length{std::hypot(x, r)};
        const double nx{x / length}, nr{r / length};
        fit.xx += nx * nx;
        fit.xr += nx * nr;
        fit.rr += nr * nr;
    }
    return fit;
}

void AxisymmetricEulerReconstruction::compute_gradients(const ConservativeField &means,
                                                        const std::span<ConservativeGradient> gradients) const
{
    const Index count{geometry_.volume_centers().size()};
    if (means.size() != count || gradients.size() != count)
        throw std::invalid_argument("Reconstruction mean and gradient counts must match the geometry.");
    for (Index cell = 0; cell < count; ++cell)
        if (!finite(means.state(cell)))
            throw std::invalid_argument("Nonfinite conservative reconstruction mean in cell " + std::to_string(cell) +
                                        ".");

    const std::span stencil{stencil_};
    const auto fitted_components{parity_.empty() ? std::span<const decltype(components)::value_type>{components}
                                                 : std::span<const decltype(components)::value_type>{even_components}};
    for (Index cell = 0; cell < count; ++cell)
    {
        const auto mean{means.state(cell)};
        ConservativeGradient gradient{};
        for (const auto &entry : stencil.subspan(offsets_[cell], offsets_[cell + 1] - offsets_[cell]))
        {
            const auto other{means.state(entry.cell)};
            for (const auto component : fitted_components)
            {
                const double difference{other.*component - mean.*component};
                gradient.dx.*component += entry.coefficient.x * difference;
                gradient.dr.*component += entry.coefficient.y * difference;
            }
        }
        if (!parity_.empty())
        {
            const auto own{mean.momentum_r * parity_[cell].inverse_mean_radius};
            const auto odd{
                std::span{odd_stencil_}.subspan(odd_offsets_[cell], odd_offsets_[cell + 1] - odd_offsets_[cell])};
            for (const auto &entry : odd)
            {
                const auto difference{means.momentum_r()[entry.cell] * parity_[entry.cell].inverse_mean_radius - own};
                gradient.dx.momentum_r += entry.coefficient.x * difference;
                gradient.dr.momentum_r += entry.coefficient.y * difference;
            }
        }
        if (!finite(gradient.dx) || !finite(gradient.dr))
            throw EulerStateAdmissibilityError("Nonfinite conservative reconstruction gradient in cell " +
                                               std::to_string(cell) + ".");
        gradients[cell] = gradient;
    }
    for (const auto cell : axis_cells_)
    {
        auto &gradient{gradients[cell]};
        const auto slope{means.momentum_r()[cell] / geometry_.volume_centers()[cell].y};
        if (!std::isfinite(slope))
            throw EulerStateAdmissibilityError("Nonfinite regular-axis reconstruction gradient in cell " +
                                               std::to_string(cell) + ".");
        gradient.dx.momentum_r = 0;
        gradient.dr = {0, 0, slope, 0};
    }
}

ConservativeState AxisymmetricEulerReconstruction::evaluate(const Index cell, const ConservativeState &mean,
                                                            const ConservativeGradient &gradient,
                                                            const Point2 point) const
{
    const auto centers{geometry_.volume_centers()};
    if (cell >= centers.size())
        throw std::out_of_range("Reconstruction cell index is outside the geometry.");
    if (!std::isfinite(point.x) || !std::isfinite(point.y) || point.y < 0 || !finite(mean) || !finite(gradient.dx) ||
        !finite(gradient.dr))
        throw std::invalid_argument("Reconstruction requires finite inputs and a nonnegative evaluation radius.");
    ConservativeState state{};
    if (parity_.empty())
    {
        const auto center{centers[cell]};
        const double dx{point.x - center.x}, dr{point.y - center.y};
        for (const auto component : components)
            state.*component = mean.*component + (gradient.dx.*component * dx + gradient.dr.*component * dr);
    }
    else
    {
        const auto &m{parity_[cell]};
        const double r2{point.y * point.y};
        const double dx{point.x - m.even.x}, dr{(r2 - m.even.y) / m.even_scale};
        for (const auto component : even_components)
            state.*component = mean.*component + (gradient.dx.*component * dx + gradient.dr.*component * dr);
        state.momentum_r =
            point.y * (mean.momentum_r * m.inverse_mean_radius + gradient.dx.momentum_r * (point.x - m.odd.x) +
                       gradient.dr.momentum_r * ((r2 - m.odd.y) / m.odd_scale));
    }
    if (!finite(state))
        throw EulerStateAdmissibilityError("Nonfinite reconstructed conservative point state.");
    return state;
}

ConservativeGradient AxisymmetricEulerReconstruction::point_gradient(const Index cell, const ConservativeState &mean,
                                                                     const ConservativeGradient &coefficients,
                                                                     const Point2 point) const
{
    static_cast<void>(evaluate(cell, mean, coefficients, point));
    if (parity_.empty())
        return coefficients;
    const auto &m{parity_[cell]};
    auto gradient{coefficients};
    for (const auto component : even_components)
        gradient.dr.*component *= 2 * point.y / m.even_scale;
    const auto r2{point.y * point.y};
    const auto factor{mean.momentum_r * m.inverse_mean_radius + coefficients.dx.momentum_r * (point.x - m.odd.x) +
                      coefficients.dr.momentum_r * ((r2 - m.odd.y) / m.odd_scale)};
    gradient.dx.momentum_r *= point.y;
    gradient.dr.momentum_r = factor + coefficients.dr.momentum_r * (2 * r2 / m.odd_scale);
    if (!finite(gradient.dx) || !finite(gradient.dr))
        throw EulerStateAdmissibilityError("Nonfinite reconstructed gradient.");
    return gradient;
}

} // namespace cfd
