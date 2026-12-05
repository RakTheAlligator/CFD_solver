#include "BackwardFacingStepLayout.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace cfd::detail
{
namespace
{
[[nodiscard]]
int nominal_cell_count(const double length, const double mesh_size)
{
    const double count{std::ceil(length / mesh_size)};
    if (!std::isfinite(count) || count >= static_cast<double>(std::numeric_limits<int>::max()))
    {
        throw std::invalid_argument("Requested mesh resolution exceeds Gmsh's supported transfinite node count.");
    }
    return std::max(1, static_cast<int>(count));
}

struct TransitionSpecification
{
    int cell_count{};
    double growth_rate{};
    double nominal_width{};
};

[[nodiscard]]
TransitionSpecification make_transition_specification(const double mesh_size, const double refinement_factor,
                                                      const Index nominal_layers, const double maximum_growth_rate)
{
    const double minimum_layer_count{std::ceil(std::log(1.0 / refinement_factor) / std::log(maximum_growth_rate))};
    if (!std::isfinite(minimum_layer_count) ||
        minimum_layer_count >= static_cast<double>(std::numeric_limits<int>::max()))
    {
        throw std::invalid_argument("Requested mesh transition exceeds Gmsh's supported transfinite node count.");
    }

    const int cell_count{std::max(static_cast<int>(nominal_layers), static_cast<int>(minimum_layer_count))};
    const double growth_rate{std::pow(1.0 / refinement_factor, 1.0 / static_cast<double>(cell_count))};
    const double nominal_width{growth_rate == 1.0
                                   ? static_cast<double>(cell_count) * refinement_factor * mesh_size
                                   : refinement_factor * mesh_size *
                                         std::expm1(static_cast<double>(cell_count) * std::log(growth_rate)) /
                                         std::expm1(std::log(growth_rate))};
    return {cell_count, growth_rate, nominal_width};
}

void append_uniform_segment(std::vector<AxisSegment> &segments, const double begin, const double end,
                            const double mesh_size)
{
    if (end > begin)
    {
        segments.push_back({begin, end, nominal_cell_count(end - begin, mesh_size), 1.0});
    }
}

[[nodiscard]]
double geometric_series_sum(double first, double ratio, int term_count);

[[nodiscard]]
double relative_transition_width(const TransitionSpecification &transition)
{
    // N refined cells are followed by a bulk cell. Since r^N = 1/factor,
    // the first refined cell is factor times the compatible bulk size and the
    // final transition-to-bulk ratio is r.
    const double first_relative_size{std::pow(transition.growth_rate, -static_cast<double>(transition.cell_count))};
    return geometric_series_sum(first_relative_size, transition.growth_rate, transition.cell_count);
}

[[nodiscard]]
int compatible_uniform_cell_count(const double interval_length, const double mesh_size,
                                  const double transition_relative_width)
{
    const double count{std::ceil(interval_length / mesh_size - transition_relative_width)};
    if (!std::isfinite(count) || count >= static_cast<double>(std::numeric_limits<int>::max()))
    {
        throw std::invalid_argument("Requested mesh resolution exceeds Gmsh's supported transfinite node count.");
    }
    return std::max(0, static_cast<int>(count));
}

void append_one_sided_refined_interval(std::vector<AxisSegment> &segments, const double begin, const double end,
                                       const bool refine_at_begin, const double mesh_size,
                                       const double refinement_factor, const Index nominal_layers,
                                       const double maximum_growth_rate)
{
    if (refinement_factor == 1.0)
    {
        append_uniform_segment(segments, begin, end, mesh_size);
        return;
    }

    const TransitionSpecification transition{
        make_transition_specification(mesh_size, refinement_factor, nominal_layers, maximum_growth_rate)};
    const double interval_length{end - begin};
    const double transition_weight{relative_transition_width(transition)};
    const int uniform_cell_count{compatible_uniform_cell_count(interval_length, mesh_size, transition_weight)};
    const double bulk_cell_size{interval_length / (transition_weight + static_cast<double>(uniform_cell_count))};
    const double width{bulk_cell_size * transition_weight};
    if (refine_at_begin)
    {
        segments.push_back({begin, begin + width, transition.cell_count, transition.growth_rate});
        if (uniform_cell_count > 0)
        {
            segments.push_back({begin + width, end, uniform_cell_count, 1.0});
        }
    }
    else
    {
        if (uniform_cell_count > 0)
        {
            segments.push_back({begin, end - width, uniform_cell_count, 1.0});
        }
        segments.push_back({end - width, end, transition.cell_count, 1.0 / transition.growth_rate});
    }
}

[[nodiscard]]
double geometric_series_sum(const double first, const double ratio, const int term_count)
{
    if (ratio == 1.0)
    {
        return first * static_cast<double>(term_count);
    }
    return first * std::expm1(static_cast<double>(term_count) * std::log(ratio)) / std::expm1(std::log(ratio));
}

void append_two_sided_refined_interval(std::vector<AxisSegment> &segments, const double begin, const double end,
                                       const double mesh_size, const double refinement_factor,
                                       const Index nominal_layers, const double maximum_growth_rate)
{
    if (refinement_factor == 1.0)
    {
        append_uniform_segment(segments, begin, end, mesh_size);
        return;
    }

    const TransitionSpecification transition{
        make_transition_specification(mesh_size, refinement_factor, nominal_layers, maximum_growth_rate)};
    const double interval_length{end - begin};
    const double transition_weight{relative_transition_width(transition)};
    const int uniform_cell_count{compatible_uniform_cell_count(interval_length, mesh_size, 2.0 * transition_weight)};
    const double bulk_cell_size{interval_length / (2.0 * transition_weight + static_cast<double>(uniform_cell_count))};
    const double width{bulk_cell_size * transition_weight};
    segments.push_back({begin, begin + width, transition.cell_count, transition.growth_rate});
    if (uniform_cell_count > 0)
    {
        segments.push_back({begin + width, end - width, uniform_cell_count, 1.0});
    }
    segments.push_back({end - width, end, transition.cell_count, 1.0 / transition.growth_rate});
}

} // namespace

[[nodiscard]]
StreamwiseLayout make_streamwise_layout(const BackwardFacingStepGeometry &geometry,
                                        const MeshGenerationOptions &options,
                                        const AutomaticMeshingOptions &automatic_options,
                                        const BackwardFacingStepMeshingOptions &step_options)
{
    StreamwiseLayout layout;
    const double refinement_factor{
        std::min(automatic_options.wall_refinement_factor, step_options.step_refinement_factor)};
    append_one_sided_refined_interval(layout.segments, 0.0, geometry.upstream_length, false, options.mesh_size,
                                      refinement_factor, step_options.step_refinement_layers,
                                      automatic_options.maximum_growth_rate);

    const double outlet_x{geometry.upstream_length + geometry.downstream_length};
    const AxisSegment &upstream_step_segment{layout.segments.back()};
    const double upstream_first_cell_size{
        (upstream_step_segment.end - upstream_step_segment.begin) /
        geometric_series_sum(1.0, upstream_step_segment.progression, upstream_step_segment.cell_count)};
    const double step_adjacent_cell_size{
        upstream_first_cell_size *
        std::pow(upstream_step_segment.progression, static_cast<double>(upstream_step_segment.cell_count - 1))};
    const double downstream_refinement_factor{std::min(refinement_factor, step_adjacent_cell_size / options.mesh_size)};
    std::vector<AxisSegment> downstream_segments;
    append_one_sided_refined_interval(downstream_segments, geometry.upstream_length, outlet_x, true, options.mesh_size,
                                      downstream_refinement_factor, step_options.step_refinement_layers,
                                      automatic_options.maximum_growth_rate);

    if (refinement_factor == 1.0)
    {
        layout.segments.insert(layout.segments.end(), downstream_segments.begin(), downstream_segments.end());
        layout.downstream_wall_relaxation_end = geometry.upstream_length;
        return layout;
    }

    if (automatic_options.wall_refinement_factor == 1.0)
    {
        layout.segments.insert(layout.segments.end(), downstream_segments.begin(), downstream_segments.end());
        layout.downstream_wall_relaxation_end = geometry.upstream_length;
        return layout;
    }

    const TransitionSpecification wall_transition{
        make_transition_specification(options.mesh_size, automatic_options.wall_refinement_factor,
                                      automatic_options.wall_refinement_layers, automatic_options.maximum_growth_rate)};
    const AxisSegment &downstream_transition{downstream_segments.front()};
    const double transition_width{downstream_transition.end - downstream_transition.begin};
    const double first_cell_size{transition_width / geometric_series_sum(1.0, downstream_transition.progression,
                                                                         downstream_transition.cell_count)};
    const double requested_relaxation_width{std::min(wall_transition.nominal_width, transition_width)};
    // Unit progression uses the uniform-spacing limit of the geometric series.
    const double layer_count_value{std::ceil(
        downstream_transition.progression == 1.0
            ? requested_relaxation_width / first_cell_size
            : std::log1p(requested_relaxation_width * (downstream_transition.progression - 1.0) / first_cell_size) /
                  std::log(downstream_transition.progression))};
    if (!std::isfinite(layer_count_value))
    {
        throw std::invalid_argument("Requested mesh wall relaxation cell count must be finite.");
    }
    const int relaxation_cell_count{
        static_cast<int>(std::clamp(layer_count_value, 1.0, static_cast<double>(downstream_transition.cell_count)))};
    const double relaxation_width{
        geometric_series_sum(first_cell_size, downstream_transition.progression, relaxation_cell_count)};
    layout.downstream_wall_relaxation_end = geometry.upstream_length + relaxation_width;
    layout.segments.push_back({geometry.upstream_length, layout.downstream_wall_relaxation_end, relaxation_cell_count,
                               downstream_transition.progression});

    const int remaining_transition_cells{downstream_transition.cell_count - relaxation_cell_count};
    if (remaining_transition_cells > 0)
    {
        layout.segments.push_back({layout.downstream_wall_relaxation_end, downstream_transition.end,
                                   remaining_transition_cells, downstream_transition.progression});
    }
    layout.segments.insert(layout.segments.end(), std::next(downstream_segments.begin()), downstream_segments.end());
    return layout;
}

[[nodiscard]]
std::vector<AxisSegment> make_wall_normal_segments(const BackwardFacingStepGeometry &geometry,
                                                   const MeshGenerationOptions &options,
                                                   const AutomaticMeshingOptions &automatic_options)
{
    std::vector<AxisSegment> segments;
    append_one_sided_refined_interval(segments, 0.0, geometry.step_height, true, options.mesh_size,
                                      automatic_options.wall_refinement_factor,
                                      automatic_options.wall_refinement_layers, automatic_options.maximum_growth_rate);
    append_two_sided_refined_interval(segments, geometry.step_height, geometry.channel_height, options.mesh_size,
                                      automatic_options.wall_refinement_factor,
                                      automatic_options.wall_refinement_layers, automatic_options.maximum_growth_rate);
    return segments;
}

[[nodiscard]]
std::vector<AxisSegment> make_relaxed_wall_normal_segments(const BackwardFacingStepGeometry &geometry,
                                                           const AutomaticMeshingOptions &automatic_options,
                                                           const std::vector<AxisSegment> &near_step_segments)
{
    std::vector<AxisSegment> relaxed_segments{near_step_segments};
    Index first_upper_segment{};
    while (first_upper_segment < near_step_segments.size() &&
           near_step_segments[first_upper_segment].end <= geometry.step_height)
    {
        ++first_upper_segment;
    }

    int upper_cell_count{};
    for (Index segment_index = first_upper_segment; segment_index < near_step_segments.size(); ++segment_index)
    {
        upper_cell_count += near_step_segments[segment_index].cell_count;
    }
    const double progression{
        automatic_options.wall_refinement_factor == 1.0
            ? 1.0
            : std::pow(automatic_options.wall_refinement_factor, 1.0 / static_cast<double>(upper_cell_count))};
    const double total_weight{geometric_series_sum(1.0, progression, upper_cell_count)};
    const double scale{(geometry.channel_height - geometry.step_height) / total_weight};

    double segment_begin{geometry.step_height};
    int completed_cells{};
    for (Index segment_index = first_upper_segment; segment_index < relaxed_segments.size(); ++segment_index)
    {
        AxisSegment &segment{relaxed_segments[segment_index]};
        const double first_weight{std::pow(progression, static_cast<double>(completed_cells))};
        const double segment_width{scale * geometric_series_sum(first_weight, progression, segment.cell_count)};
        segment.begin = segment_begin;
        segment.end =
            segment_index + 1 == relaxed_segments.size() ? geometry.channel_height : segment_begin + segment_width;
        segment.progression = progression;
        segment_begin = segment.end;
        completed_cells += segment.cell_count;
    }
    return relaxed_segments;
}

[[nodiscard]]
std::vector<double> axis_coordinates(const std::vector<AxisSegment> &segments)
{
    std::vector<double> coordinates;
    coordinates.reserve(segments.size() + 1);
    coordinates.push_back(segments.front().begin);
    for (const AxisSegment &segment : segments)
    {
        coordinates.push_back(segment.end);
    }
    return coordinates;
}

} // namespace cfd::detail
