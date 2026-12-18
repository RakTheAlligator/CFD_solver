#include "cfd/compressible/limiters/detail/AxisymmetricEulerLimiter.hpp"

#include "../../SpansOverlap.hpp"
#include "cfd/compressible/reconstruction/detail/AxisymmetricEulerQuadrature.hpp"
#include "cfd/compressible/state/CaloricallyPerfectGas.hpp"
#include "cfd/geometry/AxisymmetricGeometry.hpp"
#include "cfd/mesh/Mesh.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>
#include <stdexcept>

namespace cfd::detail
{
namespace
{
constexpr std::array components{&ConservativeState::density, &ConservativeState::momentum_x,
                                &ConservativeState::momentum_r, &ConservativeState::total_energy_density};
constexpr Index radial_momentum{2};

auto limiter_function(const ReconstructionLimiter method)
{
    switch (method)
    {
    case ReconstructionLimiter::NishikawaR3:
        return &nishikawa_r3;
    case ReconstructionLimiter::Venkatakrishnan:
        return &capped_venkatakrishnan;
    case ReconstructionLimiter::None:
        break;
    }
    throw std::invalid_argument("Euler limiter workspace requires a supported active method.");
}

EulerLimiterValues reference_scales(const EulerReconstructionLimiterOptions options, const bool parity)
{
    const long double rho{options.reference_density}, speed{options.reference_speed}, length{options.reference_length};
    if (!std::isfinite(options.regularization) || options.regularization < 0 || !std::isfinite(rho) || !(rho > 0) ||
        !std::isfinite(speed) || !(speed > 0) || !std::isfinite(length) || !(length > 0))
        throw std::invalid_argument("Euler limiter requires nonnegative K and positive finite reference scales.");
    const auto momentum{rho * speed};
    return {rho, momentum, parity ? momentum / length : momentum, momentum * speed};
}

/// Reverse the mesh's cell-to-node connectivity at setup time. Distinct cells
/// are collected from this index once, before entering the reconstruction loop.
struct VertexIncidence
{
    std::vector<Index> offsets, cells;
};

VertexIncidence vertex_incidence(const Mesh &mesh)
{
    VertexIncidence incidence{std::vector<Index>(mesh.nodes().size() + 1),
                              std::vector<Index>(mesh.cell_nodes().size())};
    for (const auto node : mesh.cell_nodes())
        ++incidence.offsets[node + 1];
    std::partial_sum(incidence.offsets.begin(), incidence.offsets.end(), incidence.offsets.begin());
    auto next{incidence.offsets};
    const auto offsets{mesh.cell_node_offsets()};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
        for (const auto node : mesh.cell_nodes().subspan(offsets[cell], offsets[cell + 1] - offsets[cell]))
            incidence.cells[next[node]++] = cell;
    return incidence;
}

void record_ratio(EulerLimiterRatios &record, const Index point, const long double allowance,
                  const long double increment, const double coefficient)
{
    const auto magnitude{std::abs(increment)};
    if (magnitude == 0)
    {
        ++record.count[3];
        return;
    }
    // Compare before division. A finite but tiny projection can give a
    // ratio outside the representable range without affecting its bucket.
    const Index bucket{allowance < magnitude ? 0U : allowance - magnitude < magnitude ? 1U : 2U};
    ++record.count[bucket];
    if (record.point == invalid_index || coefficient < record.minimum_coefficient)
    {
        record.minimum_coefficient = coefficient;
        record.limiting_ratio = allowance / magnitude;
        record.point = point;
    }
}
} // namespace

AxisymmetricEulerLimiter::AxisymmetricEulerLimiter(const AxisymmetricGeometry &geometry,
                                                   const AxisymmetricEulerReconstruction &fit,
                                                   const AxisymmetricEulerQuadrature &quadrature,
                                                   const EulerReconstructionLimiterOptions options,
                                                   const std::span<const EulerWallBoundSample> wall_samples)
    : coefficient_(limiter_function(options.method)), wall_samples_(wall_samples.begin(), wall_samples.end())
{
    if (!fit.axis_cells_.empty())
        throw std::invalid_argument(
            "Slope limiting is incompatible with the local regular-axis linear reconstruction.");
    const auto &mesh{geometry.mesh()};
    const auto centers{fit.geometry_.volume_centers()};
    if (centers.size() != mesh.cell_count() || quadrature.cell_count() != mesh.cell_count() ||
        quadrature.face_count() != mesh.face_count())
        throw std::invalid_argument(
            "Euler limiter construction requires the reconstruction and quadrature for this mesh.");
    const bool parity{!fit.parity_.empty()};
    if (!wall_samples_.empty() && (!parity || options.bounds != EulerLimiterBounds::VertexNeighbors))
        throw std::invalid_argument("Experimental wall samples require polynomial parity and Vertex bounds.");
    Index previous{invalid_index};
    const auto factor_valid = [](const double factor) { return factor == 1 || (factor >= -1 && factor <= 0); };
    for (const auto &sample : wall_samples_)
    {
        if (sample.cell >= mesh.cell_count() || (previous != invalid_index && sample.cell <= previous) ||
            !factor_valid(sample.axial_factor) || !factor_valid(sample.radial_factor))
            throw std::invalid_argument("Wall bound samples require unique ascending cells and valid factors.");
        previous = sample.cell;
    }
    const auto scales{reference_scales(options, parity)};
    if (std::ranges::any_of(scales, [](long double scale) { return !std::isfinite(scale) || !(scale > 0); }))
        throw std::invalid_argument("Euler limiter reference scales are not representable.");

    cells_.reserve(mesh.cell_count() + 1);
    neighbors_.reserve(mesh.cell_faces().size());
    const auto offsets{mesh.cell_node_offsets()};
    const auto incidence{options.bounds == EulerLimiterBounds::VertexNeighbors ? vertex_incidence(mesh)
                                                                               : VertexIncidence{}};
    const long double power{options.method == ReconstructionLimiter::Venkatakrishnan ? 3.L / 2 : 4.L / 3};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto h{2 *
                     std::sqrt(static_cast<long double>(mesh.cell_areas()[cell]) / std::numbers::pi_v<long double>)};
        const auto nominal{std::pow((h / options.reference_length) * options.regularization, power)};
        const auto first_neighbor{neighbors_.size()};
        CellStencil data{.neighbor_start = first_neighbor,
                         .odd_neighbor_start = first_neighbor,
                         .point_start = points_.size(),
                         .inverse_mean_radius = parity ? fit.parity_[cell].inverse_mean_radius : 1};
        for (Index k = 0; k < scales.size(); ++k)
        {
            data.epsilon[k] = scales[k] * nominal;
            if (!std::isfinite(data.epsilon[k]) || (options.regularization > 0 && !(data.epsilon[k] > 0)))
                throw std::invalid_argument("Euler limiter regularization is not representable.");
        }
        const auto add_point = [&](const Point2 p) {
            if (parity)
            {
                const auto &m{fit.parity_[cell]};
                const double r2{p.y * p.y};
                points_.push_back({Vector2{p.x - m.even.x, (r2 - m.even.y) / m.even_scale},
                                   Vector2{p.x - m.odd.x, (r2 - m.odd.y) / m.odd_scale}});
            }
            else
            {
                const Vector2 offset{p.x - centers[cell].x, p.y - centers[cell].y};
                points_.push_back({offset, offset});
            }
        };
        const auto face_ids{mesh.cell_faces().subspan(offsets[cell], offsets[cell + 1] - offsets[cell])};
        switch (options.bounds)
        {
        case EulerLimiterBounds::FaceNeighbors:
            for (const auto face : face_ids)
            {
                const auto adjacency{mesh.face_adjacencies()[face]};
                if (!adjacency.is_boundary())
                    neighbors_.push_back(adjacency.owner == cell ? adjacency.neighbor : adjacency.owner);
            }
            break;
        case EulerLimiterBounds::ReconstructionStencil:
            for (const auto &entry :
                 std::span{fit.stencil_}.subspan(fit.offsets_[cell], fit.offsets_[cell + 1] - fit.offsets_[cell]))
                neighbors_.push_back(entry.cell);
            if (parity)
            {
                data.odd_neighbor_start = neighbors_.size();
                for (const auto &entry : std::span{fit.odd_stencil_}.subspan(
                         fit.odd_offsets_[cell], fit.odd_offsets_[cell + 1] - fit.odd_offsets_[cell]))
                    neighbors_.push_back(entry.cell);
            }
            break;
        case EulerLimiterBounds::VertexNeighbors: {
            for (const auto node : mesh.cell_nodes().subspan(offsets[cell], offsets[cell + 1] - offsets[cell]))
                for (const auto neighbor : std::span{incidence.cells}.subspan(
                         incidence.offsets[node], incidence.offsets[node + 1] - incidence.offsets[node]))
                    if (neighbor != cell)
                        neighbors_.push_back(neighbor);
            auto unique{std::span{neighbors_}.subspan(first_neighbor)};
            std::ranges::sort(unique);
            const auto used{std::ranges::unique(unique).begin() - unique.begin()};
            neighbors_.resize(first_neighbor + static_cast<Index>(used));
            break;
        }
        default:
            throw std::invalid_argument("Unknown Euler limiter bounds policy.");
        }

        for (const auto face : face_ids)
            for (const auto &sample : quadrature.face_points(face))
                add_point(sample.point);
        data.source_start = points_.size();
        for (const auto &sample : quadrature.source_points(cell))
            add_point(sample.point);
        cells_.push_back(data);
    }
    cells_.push_back({.neighbor_start = neighbors_.size(), .point_start = points_.size()});
}

EulerLimiterValues AxisymmetricEulerLimiter::mean(const ConservativeField &field, const Index cell) const
{
    const auto u{field.state(cell)};
    EulerLimiterValues result{u.density, u.momentum_x,
                              static_cast<long double>(u.momentum_r) * cells_[cell].inverse_mean_radius,
                              u.total_energy_density};
    if (!std::ranges::all_of(result, [](long double value) { return std::isfinite(value); }))
        throw std::invalid_argument("Euler limiter requires finite conservative means in its limiting coordinates.");
    return result;
}

template <bool Enriched, class Visit>
void AxisymmetricEulerLimiter::visit_bounds_impl(const ConservativeField &field, Visit visit) const
{
    auto wall{wall_samples_.begin()};
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        const auto &stencil{cells_[cell]}, &end{cells_[cell + 1]};
        const auto anchor{mean(field, cell)};
        auto lower{anchor}, upper{anchor};
        const bool separate_odd{stencil.odd_neighbor_start != stencil.neighbor_start};
        const auto end_even{separate_odd ? stencil.odd_neighbor_start : end.neighbor_start};
        for (const auto neighbor :
             std::span{neighbors_}.subspan(stencil.neighbor_start, end_even - stencil.neighbor_start))
        {
            const auto sample{mean(field, neighbor)};
            for (Index k = 0; k < sample.size(); ++k)
            {
                lower[k] = std::min(lower[k], sample[k]);
                upper[k] = std::max(upper[k], sample[k]);
            }
        }
        if (separate_odd)
        {
            lower[radial_momentum] = upper[radial_momentum] = anchor[radial_momentum];
            for (const auto neighbor : std::span{neighbors_}.subspan(stencil.odd_neighbor_start,
                                                                     end.neighbor_start - stencil.odd_neighbor_start))
            {
                const auto value{mean(field, neighbor)[radial_momentum]};
                lower[radial_momentum] = std::min(lower[radial_momentum], value);
                upper[radial_momentum] = std::max(upper[radial_momentum], value);
            }
        }

        if constexpr (Enriched)
            if (wall != wall_samples_.end() && wall->cell == cell)
            {
                for (const auto &[component, factor] : std::array{std::pair{Index{1}, wall->axial_factor},
                                                                  std::pair{radial_momentum, wall->radial_factor}})
                {
                    const auto sample{anchor[component] * factor};
                    lower[component] = std::min(lower[component], sample);
                    upper[component] = std::max(upper[component], sample);
                }
                ++wall;
            }
        visit(cell, anchor, {lower, upper});
    }
}

template <class Visit> void AxisymmetricEulerLimiter::visit_bounds(const ConservativeField &field, Visit visit) const
{
    if (wall_samples_.empty())
        visit_bounds_impl<false>(field, visit);
    else
        visit_bounds_impl<true>(field, visit);
}

void AxisymmetricEulerLimiter::inspect_bounds(const ConservativeField &field,
                                              const std::span<EulerLimiterEnvelope> envelopes) const
{
    if (field.size() != cells_.size() - 1 || envelopes.size() != field.size())
        throw std::invalid_argument("Euler limiter field and envelopes must match mesh cells.");
    for (const auto component : {field.density(), field.momentum_x(), field.momentum_r(), field.total_energy_density()})
        if (storage_overlaps(component, std::span<const EulerLimiterEnvelope>{envelopes}))
            throw std::invalid_argument("Euler limiter field must not overlap its envelopes.");
    visit_bounds(field, [&](const Index cell, const EulerLimiterValues &, const EulerLimiterEnvelope &bounds) {
        envelopes[cell] = bounds;
    });
}

void AxisymmetricEulerLimiter::apply(const ConservativeField &field, const std::span<ConservativeGradient> gradients,
                                     const std::span<EulerLimiterCell> diagnostics) const
{
    if (field.size() != cells_.size() - 1 || field.size() != gradients.size() ||
        (!diagnostics.empty() && diagnostics.size() != field.size()))
        throw std::invalid_argument("Euler limiter field, gradients and diagnostics must match mesh cells.");
    if (storage_overlaps(std::span<const ConservativeGradient>{gradients},
                         std::span<const EulerLimiterCell>{diagnostics}))
        throw std::invalid_argument("Euler limiter diagnostics and gradients must not overlap.");
    for (const auto component : {field.density(), field.momentum_x(), field.momentum_r(), field.total_energy_density()})
        if (storage_overlaps(component, std::span<const ConservativeGradient>{gradients}) ||
            storage_overlaps(component, std::span<const EulerLimiterCell>{diagnostics}))
            throw std::invalid_argument("Euler limiter field must not overlap its outputs.");

    visit_bounds(field, [&](const Index cell, const EulerLimiterValues &anchor, const EulerLimiterEnvelope &bounds) {
        const auto &stencil{cells_[cell]}, &end{cells_[cell + 1]};
        const auto &[lower, upper]{bounds};
        auto &g{gradients[cell]};
        EulerLimiterValues least{}, greatest{};
        EulerLimiterCell *const observation{diagnostics.empty() ? nullptr : &diagnostics[cell]};
        if (observation != nullptr)
            *observation = {.lower = lower, .upper = upper};
        for (Index i = stencil.point_start; i < end.point_start; ++i)
            for (Index k = 0; k < components.size(); ++k)
            {
                const auto [x, r]{points_[i][k == radial_momentum ? 1 : 0]};
                const auto member{components[k]};
                const long double increment{static_cast<long double>(g.dx.*member) * x +
                                            static_cast<long double>(g.dr.*member) * r};
                if (!std::isfinite(increment))
                    throw EulerStateAdmissibilityError("Nonfinite Euler increment at a limiter control point.");
                least[k] = std::min(least[k], increment);
                greatest[k] = std::max(greatest[k], increment);
                if (observation != nullptr)
                {
                    const auto allowance{increment < 0 ? anchor[k] - lower[k] : upper[k] - anchor[k]};
                    const bool source{i >= stencil.source_start};
                    auto &record{source ? observation->source_ratios[k] : observation->face_ratios[k]};
                    const auto point{i - (source ? stencil.source_start : stencil.point_start)};
                    record_ratio(record, point, allowance, increment,
                                 coefficient_(allowance, increment, stencil.epsilon[k]));
                }
            }

        // R3 and the capped Venkatakrishnan function are nonincreasing in
        // |increment| at fixed allowance and epsilon. Each sign needs one call.
        std::array<double, 4> factors{};
        for (Index k = 0; k < factors.size(); ++k)
        {
            factors[k] = std::min(coefficient_(anchor[k] - lower[k], least[k], stencil.epsilon[k]),
                                  coefficient_(upper[k] - anchor[k], greatest[k], stencil.epsilon[k]));
            const auto member{components[k]};
            g.dx.*member *= factors[k];
            g.dr.*member *= factors[k];
        }
        if (observation != nullptr)
            observation->coefficient = factors;
    });
}

} // namespace cfd::detail
