#include "cfd/compressible/viscous/AxisymmetricViscousWalls.hpp"

#include "cfd/compressible/boundary/EulerBoundaryConditions.hpp"
#include "cfd/compressible/reconstruction/detail/AxisymmetricEulerQuadrature.hpp"
#include "cfd/geometry/AxisymmetricGeometry.hpp"
#include "cfd/mesh/Mesh.hpp"

#include <Eigen/LU>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace cfd
{
namespace
{
using Row = Eigen::Matrix<long double, 1, 3>;
using Matrix = Eigen::Matrix<long double, 3, 3>;

struct Interval
{
    double lower{}, upper{};
};

struct TensorGrid
{
    std::vector<double> x, r;
    std::vector<Index> cells;
    std::vector<std::array<Index, 2>> locations;

    explicit TensorGrid(const Mesh &mesh);

    [[nodiscard]] Index cell(Index ix, Index ir) const
    {
        return cells.at(ix * (r.size() - 1) + ir);
    }
};

std::array<Interval, 2> cell_box(const Mesh &mesh, const Index cell)
{
    const auto offsets{mesh.cell_node_offsets()};
    const auto ids{mesh.cell_nodes().subspan(offsets[cell], offsets[cell + 1] - offsets[cell])};
    if (ids.size() != 4)
        throw std::invalid_argument("Viscous walls require tensor QUAD cells.");
    const auto first{mesh.nodes()[ids.front()]};
    Interval x{first.x, first.x}, r{first.y, first.y};
    for (const auto i : ids)
    {
        const auto p{mesh.nodes()[i]};
        x = {std::min(x.lower, p.x), std::max(x.upper, p.x)};
        r = {std::min(r.lower, p.y), std::max(r.upper, p.y)};
    }
    if (x.lower == x.upper || r.lower == r.upper)
        throw std::invalid_argument("Degenerate viscous wall cell.");
    for (const auto i : ids)
    {
        const auto p{mesh.nodes()[i]};
        if ((p.x != x.lower && p.x != x.upper) || (p.y != r.lower && p.y != r.upper))
            throw std::invalid_argument("Viscous walls require coordinate-aligned rectangles.");
    }
    return {x, r};
}

Index interval_index(const std::vector<double> &edges, const Interval interval)
{
    const auto first{std::ranges::lower_bound(edges, interval.lower)};
    if (first == edges.end() || *first != interval.lower || first + 1 == edges.end() || first[1] != interval.upper)
        throw std::invalid_argument("Viscous wall grid requires matching tensor intervals.");
    return static_cast<Index>(first - edges.begin());
}

TensorGrid::TensorGrid(const Mesh &mesh) : locations(mesh.cell_count())
{
    for (const auto p : mesh.nodes())
    {
        x.push_back(p.x);
        r.push_back(p.y);
    }
    for (auto *axis : {&x, &r})
    {
        std::ranges::sort(*axis);
        axis->erase(std::unique(axis->begin(), axis->end()), axis->end());
    }
    if (x.size() < 2 || r.size() < 2 || (mesh.cell_count() % (r.size() - 1)) != 0 ||
        mesh.cell_count() / (r.size() - 1) != x.size() - 1)
        throw std::invalid_argument("Viscous walls require a complete tensor grid.");
    cells.assign(mesh.cell_count(), invalid_index);
    for (Index c = 0; c < mesh.cell_count(); ++c)
    {
        const auto box{cell_box(mesh, c)};
        const Index i{interval_index(x, box[0])}, j{interval_index(r, box[1])};
        auto &slot{cells.at(i * (r.size() - 1) + j)};
        if (slot != invalid_index)
            throw std::invalid_argument("Multiple cells occupy a viscous wall tensor interval.");
        slot = c;
        locations.at(c) = {i, j};
    }
}

Interval bounds(const std::vector<double> &edges, const Index j)
{
    return {edges.at(j), edges.at(j + 1)};
}

/// Normalized 1D cell average, including the radius measure for a radial interval.
template <class Integrand> Row mean(const Interval interval, const bool radial, const Integrand &integrand)
{
    constexpr std::array points{-0.861136311594052575224L, -0.339981043584856264803L, 0.339981043584856264803L,
                                0.861136311594052575224L};
    constexpr std::array weights{0.347854845137453857373L, 0.652145154862546142627L, 0.652145154862546142627L,
                                 0.347854845137453857373L};
    Row values{Row::Zero()};
    long double denominator{};
    for (Index i = 0; i < points.size(); ++i)
    {
        const long double coordinate{std::lerp(static_cast<long double>(interval.lower),
                                               static_cast<long double>(interval.upper), (1 + points.at(i)) / 2)};
        const long double weight{weights.at(i) * (radial ? coordinate : 1)};
        values += weight * integrand(coordinate);
        denominator += weight;
    }
    return values / denominator;
}

Row weights_for(const Matrix &moment_rows, const Row &functional)
{
    // Solve the transposed system once to store the weights of the requested functional.
    const Eigen::FullPivLU<Matrix> factor(moment_rows.transpose());
    if (!factor.isInvertible() || factor.rcond() < 1e-8L)
        throw std::invalid_argument("Ill-conditioned moment stencil at a viscous wall.");
    return factor.solve(functional.transpose()).transpose();
}

struct Direction
{
    bool radial, upper;
    Index normal_cell, tangent_cell;
    double wall_coordinate;
};

Direction direction(const Mesh &mesh, const TensorGrid &grid, const Index face)
{
    const auto nodes{mesh.faces()[face].node_ids};
    const auto p{mesh.nodes()[nodes[0]]}, q{mesh.nodes()[nodes[1]]};
    const bool radial{p.y == q.y};
    const auto &edges{radial ? grid.r : grid.x};
    const double coordinate{radial ? p.y : p.x};
    const auto l{grid.locations.at(mesh.face_adjacencies()[face].owner)};
    const bool hi{coordinate == edges.back()};
    if ((!hi && coordinate != edges.front()) || (!radial && p.x != q.x) || l.at(radial) != (hi ? edges.size() - 2 : 0))
        throw std::invalid_argument("Viscous walls require boundary faces on the external tensor planes.");
    return {radial, hi, l.at(radial), l.at(!radial), coordinate};
}

Row normal_weights(const std::vector<double> &edges, const Direction d, const Index count)
{
    const auto length{static_cast<long double>(edges.back()) - edges.front()};
    const auto wall{static_cast<long double>(d.wall_coordinate)};
    const auto last{bounds(edges, d.upper ? d.normal_cell - (count - 1) : d.normal_cell + (count - 1))};
    const auto scale{std::abs(static_cast<long double>(d.upper ? last.lower : last.upper) - wall)};
    if (!(scale > 0) || !std::isfinite(length))
        throw std::invalid_argument("Invalid normal spacing at a viscous wall.");
    Matrix rows{Matrix::Zero()};
    for (Index j = 0; j < count; ++j)
        rows.row(static_cast<Eigen::Index>(j)) =
            mean(bounds(edges, d.upper ? d.normal_cell - j : d.normal_cell + j), d.radial, [&](long double coordinate) {
                const auto t{(d.upper ? wall - coordinate : coordinate - wall) / scale};
                return Row{t, t * t, t * t * t};
            });
    if (count == 1)
        return {-1 / (scale * rows(0, 0)), 0, 0};
    return weights_for(rows, {-1 / scale, 0, 0});
}

Row tangential_weights(const std::vector<double> &edges, const Index first, const double point, const bool radial,
                       const bool parity, const bool odd)
{
    const long double rlo{edges.at(first)}, rhi{edges.at(first + 3)};
    const long double center{std::midpoint(rlo, rhi)};
    const auto scaled = [=](const long double y) {
        const long double affine{(y - center) / (rhi - rlo)};
        const long double t{parity ? affine * (y / rhi + center / rhi) : affine};
        const long double amplitude{odd ? y / rhi : 1};
        return Row{amplitude, amplitude * t, amplitude * t * t};
    };
    Matrix rows;
    for (Index j = 0; j < 3; ++j)
        rows.row(static_cast<Eigen::Index>(j)) = mean(bounds(edges, first + j), radial, scaled);
    return weights_for(rows, scaled(point));
}

Vector2 along(const Vector2 n, const double derivative)
{
    return {n.x * derivative, n.y * derivative};
}
} // namespace

PhysicalGradientBasis AxisymmetricViscousWalls::validate(const Mesh &mesh, const ViscousWallConfiguration cfg)
{
    if (cfg.patches.size() != mesh.boundary_groups().size())
        throw std::invalid_argument("Every viscous boundary patch requires an explicit wall or axis law.");
    if (cfg.normal_gradient != WallNormalGradient::OneCell &&
        cfg.normal_gradient != WallNormalGradient::PolynomialMoments)
        throw std::invalid_argument("Unknown viscous wall normal derivative.");
    bool axis{};
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        if (!mesh.face_adjacencies()[face].is_boundary())
            continue;
        const auto &patch{cfg.patches[mesh.face_boundary_ids()[face]]};
        const auto ids{mesh.faces()[face].node_ids};
        const bool on_axis{mesh.nodes()[ids[0]].y == 0 && mesh.nodes()[ids[1]].y == 0};
        if (std::holds_alternative<ViscousAxis>(patch) != on_axis)
            throw std::invalid_argument("Viscous Axis must match the zero-radius faces exactly.");
        axis |= on_axis;
    }
    for (const auto &patch : cfg.patches)
        if (const auto *wall{std::get_if<NoSlipWall>(&patch)})
            if (const auto *t{std::get_if<IsothermalWall>(&wall->thermal)};
                t && (!std::isfinite(t->temperature) || t->temperature <= 0))
                throw std::invalid_argument("Isothermal walls require positive finite absolute temperature.");
    return axis ? PhysicalGradientBasis::AxisParity : PhysicalGradientBasis::Affine;
}

AxisymmetricViscousWalls::AxisymmetricViscousWalls(const AxisymmetricGeometry &geometry,
                                                   const detail::AxisymmetricEulerQuadrature &quadrature,
                                                   const ViscousWallConfiguration cfg)
    : mesh_(geometry.mesh()), face_to_wall_(geometry.mesh().face_count(), invalid_index)
{
    const auto &mesh{mesh_.get()};
    const auto basis{validate(mesh, cfg)};
    axes_.reserve(cfg.patches.size());
    for (const auto &patch : cfg.patches)
        axes_.push_back(std::holds_alternative<ViscousAxis>(patch));
    const TensorGrid grid(mesh);
    const Index n{cfg.normal_gradient == WallNormalGradient::OneCell ? 1U : 3U};
    if (grid.x.size() <= n || grid.r.size() <= n)
        throw std::invalid_argument("Insufficient tensor cells for the selected viscous wall derivative.");
    std::vector<double> corner_temperature(mesh.node_count());
    for (Index f = 0; f < mesh.face_count(); ++f)
    {
        if (!mesh.face_adjacencies()[f].is_boundary() || axes_.at(mesh.face_boundary_ids()[f]))
            continue;
        const auto &condition{std::get<NoSlipWall>(cfg.patches[mesh.face_boundary_ids()[f]])};
        const auto d{direction(mesh, grid, f)};
        const auto &normal{d.radial ? grid.r : grid.x};
        const auto &tangent{d.radial ? grid.x : grid.r};
        const auto nw{normal_weights(normal, d, n)};
        const auto first{n == 1 ? d.tangent_cell
                                : std::min(d.tangent_cell == 0 ? 0 : d.tangent_cell - 1, tangent.size() - 4)};
        const auto points{quadrature.face_points(f)};
        if (points.size() != 2)
            throw std::invalid_argument("Viscous wall gradients require the two-point face rule.");
        Wall wall;
        const double sign{d.upper ? 1.0 : -1.0};
        wall.normal = d.radial ? Vector2{0, sign} : Vector2{sign, 0};
        wall.count = n * n;
        wall.thermal = condition.thermal;
        if (const auto *t{std::get_if<IsothermalWall>(&wall.thermal)})
            for (const auto node : mesh.faces()[f].node_ids)
            {
                auto &record{corner_temperature.at(node)};
                if (record != 0 && record != t->temperature)
                    throw std::invalid_argument("Different isothermal wall temperatures meet at a corner or seam.");
                record = t->temperature;
            }

        for (Index j = 0; j < n; ++j)
            for (Index i = 0; i < n; ++i)
            {
                const Index ni{d.upper ? d.normal_cell - i : d.normal_cell + i}, ti{first + j};
                wall.cells.at(j * n + i) = d.radial ? grid.cell(ti, ni) : grid.cell(ni, ti);
            }

        for (Index p = 0; p < points.size(); ++p)
        {
            const auto &point{points[p].point};
            const double s{d.radial ? point.x : point.y};
            const bool parity{!d.radial && basis == PhysicalGradientBasis::AxisParity};
            const Row even{n == 1 ? Row{1, 0, 0} : tangential_weights(tangent, first, s, !d.radial, parity, false)};
            const Row odd{n == 1 || !parity ? even : tangential_weights(tangent, first, s, true, true, true)};
            auto &w{wall.weights.at(p)};
            for (Index j = 0; j < n; ++j)
                for (Index i = 0; i < n; ++i)
                {
                    w.even.at(j * n + i) =
                        static_cast<double>(even[static_cast<Eigen::Index>(j)] * nw[static_cast<Eigen::Index>(i)]);
                    w.radial.at(j * n + i) =
                        static_cast<double>(odd[static_cast<Eigen::Index>(j)] * nw[static_cast<Eigen::Index>(i)]);
                    if (!std::isfinite(w.even.at(j * n + i)) || !std::isfinite(w.radial.at(j * n + i)))
                        throw std::invalid_argument("Unrepresentable viscous wall derivative coefficient.");
                }
        }
        face_to_wall_.at(f) = walls_.size();
        walls_.push_back(wall);
    }
}

void AxisymmetricViscousWalls::require_impermeable(const EulerBoundaryConditions &convective) const
{
    if (convective.size() != axes_.size())
        throw std::invalid_argument("Convective and viscous patch counts differ.");
    for (Index j = 0; j < axes_.size(); ++j)
        if (convective[j] != (axes_.at(j) ? EulerBoundaryConditionType::Axis : EulerBoundaryConditionType::SlipWall))
            throw std::invalid_argument("Viscous NoSlip requires Euler impermeability and a matching Euler Axis.");
}

bool AxisymmetricViscousWalls::is_wall(const Index face) const noexcept
{
    return face < face_to_wall_.size() && face_to_wall_[face] != invalid_index;
}

std::size_t AxisymmetricViscousWalls::storage_bytes() const noexcept
{
    return face_to_wall_.capacity() * sizeof(Index) + walls_.capacity() * sizeof(Wall) + axes_.capacity() / 8;
}

PhysicalGradientSample AxisymmetricViscousWalls::sample(const Index face, const Index point,
                                                        const std::span<const PhysicalPrimitives> means,
                                                        PhysicalGradientSample owner) const
{
    if (means.size() != mesh_.get().cell_count() || !is_wall(face))
        throw std::invalid_argument("Viscous wall sampling requires solid face and compatible primitive means.");
    const auto &wall{walls_.at(face_to_wall_.at(face))};
    const auto &w{wall.weights.at(point)};
    const auto *temperature{std::get_if<IsothermalWall>(&wall.thermal)};
    double du{}, dv{}, dt{};
    for (Index i = 0; i < wall.count; ++i)
    {
        const auto m{means[wall.cells[i]]};
        du += w.even[i] * m.axial_velocity;
        dv += w.radial[i] * m.radial_velocity;
        if (temperature)
            dt += w.even[i] * (m.temperature - temperature->temperature);
    }
    owner.value.axial_velocity = 0;
    owner.value.radial_velocity = 0;
    owner.velocity_gradient = {along(wall.normal, du), along(wall.normal, dv), 0};
    if (temperature)
    {
        owner.value.temperature = temperature->temperature;
        owner.temperature_gradient = along(wall.normal, dt);
    }
    else if (wall.normal.x == 0)
        owner.temperature_gradient.y = 0;
    else
        owner.temperature_gradient.x = 0;
    return owner;
}

} // namespace cfd
