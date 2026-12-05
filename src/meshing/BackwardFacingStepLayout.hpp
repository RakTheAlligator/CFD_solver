#pragma once

#include "cfd/meshing/GmshMesher.hpp"

#include <vector>

namespace cfd::detail
{

/// One transfinite interval, oriented from begin to end.
struct AxisSegment
{
    double begin{};
    double end{};
    int cell_count{};
    double progression{1.0};
};

struct StreamwiseLayout
{
    std::vector<AxisSegment> segments;
    double downstream_wall_relaxation_end{};
};

[[nodiscard]]
StreamwiseLayout make_streamwise_layout(const BackwardFacingStepGeometry &geometry,
                                        const MeshGenerationOptions &options,
                                        const AutomaticMeshingOptions &automatic_options,
                                        const BackwardFacingStepMeshingOptions &step_options);

[[nodiscard]]
std::vector<AxisSegment> make_wall_normal_segments(const BackwardFacingStepGeometry &geometry,
                                                   const MeshGenerationOptions &options,
                                                   const AutomaticMeshingOptions &automatic_options);

[[nodiscard]]
std::vector<AxisSegment> make_relaxed_wall_normal_segments(const BackwardFacingStepGeometry &geometry,
                                                           const AutomaticMeshingOptions &automatic_options,
                                                           const std::vector<AxisSegment> &near_step_segments);

[[nodiscard]]
std::vector<double> axis_coordinates(const std::vector<AxisSegment> &segments);

} // namespace cfd::detail
