#include "cfd/compressible/AxisymmetricEulerReconstruction.hpp"

#include "cfd/compressible/CaloricallyPerfectGas.hpp"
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
};

NormalMatrix append_rows(const std::span<const Point2> centers, const Index cell,
                         const std::span<const Index> neighbors, std::vector<WeightedRow> &rows, NormalMatrix matrix)
{
    const auto center{centers[cell]};
    for (const auto neighbor : neighbors)
    {
        const auto other{centers[neighbor]};
        const double dx{other.x - center.x}, dr{other.y - center.y};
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

} // namespace

AxisymmetricEulerReconstruction::AxisymmetricEulerReconstruction(const AxisymmetricGeometry &geometry,
                                                                 const EulerAxisReconstruction axis)
    : geometry_(geometry)
{
    const auto &mesh{geometry.mesh()};
    const auto volume_centers{geometry_.volume_centers()};
    std::vector<Index> neighbors;
    std::vector<WeightedRow> rows;
    offsets_.reserve(mesh.cell_count() + 1);
    offsets_.push_back(0);
    stencil_.reserve(mesh.cell_faces().size());
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        neighbors.clear();
        rows.clear();
        append_face_neighbors(mesh, cell, cell, neighbors);
        auto matrix{append_rows(volume_centers, cell, neighbors, rows, {})};
        const auto first_count{neighbors.size()};
        if (!matrix.resolves_gradient())
        {
            for (Index i = 0; i < first_count; ++i)
                append_face_neighbors(mesh, cell, neighbors[i], neighbors);
            matrix = append_rows(volume_centers, cell, std::span{neighbors}.subspan(first_count), rows, matrix);
        }
        if (!matrix.resolves_gradient())
            throw std::runtime_error("Insufficient independent least-squares directions in cell " +
                                     std::to_string(cell) + " after two face-neighbor rings.");

        const double det{matrix.determinant()};
        for (Index i = 0; i < rows.size(); ++i)
        {
            const auto [v, length]{rows[i]};
            const Vector2 coefficient{((matrix.rr * v.x - matrix.xr * v.y) / det) / length,
                                      ((matrix.xx * v.y - matrix.xr * v.x) / det) / length};
            if (!std::isfinite(coefficient.x) || !std::isfinite(coefficient.y))
                throw std::runtime_error("Invalid least-squares coefficient in cell " + std::to_string(cell) + ".");
            stencil_.push_back({neighbors[i], coefficient});
        }
        offsets_.push_back(stencil_.size());
    }
    if (axis == EulerAxisReconstruction::Regular)
        for (Index cell = 0; cell < mesh.cell_count(); ++cell)
            if (touches_axis(mesh, cell))
                axis_cells_.push_back(cell);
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
    for (Index cell = 0; cell < count; ++cell)
    {
        const auto mean{means.state(cell)};
        ConservativeGradient gradient{};
        for (const auto &entry : stencil.subspan(offsets_[cell], offsets_[cell + 1] - offsets_[cell]))
        {
            const auto other{means.state(entry.cell)};
            for (const auto component : components)
            {
                const double difference{other.*component - mean.*component};
                gradient.dx.*component += entry.coefficient.x * difference;
                gradient.dr.*component += entry.coefficient.y * difference;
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
    const auto center{centers[cell]};
    const double dx{point.x - center.x}, dr{point.y - center.y};
    for (const auto component : components)
        state.*component = mean.*component + (gradient.dx.*component * dx + gradient.dr.*component * dr);
    if (!finite(state))
        throw EulerStateAdmissibilityError("Nonfinite reconstructed conservative point state.");
    return state;
}

} // namespace cfd
