#pragma once

#include "AxisymmetricEulerManufactured.hpp"
#include "cfd/compressible/EulerDiagnostics.hpp"
#include "cfd/compressible/reconstruction/AxisymmetricEulerReconstruction.hpp"
#include "cfd/compressible/state/ConservativeField.hpp"

#include <chrono>
#include <functional>
#include <optional>
#include <span>
#include <string_view>

namespace cfd::verification
{

struct MmsProbe
{
    std::reference_wrapper<const Mesh> mesh;
    std::reference_wrapper<const EulerBoundaryConditions> boundaries;
    std::reference_wrapper<const ConservativeField> state;
    std::span<const double> volumes;
    std::span<const EulerIntegralQuantities> sources;
    std::span<const long double> geometric_source;
};

void report_mms_frozen_probe(const MmsProbe &probe, Index nx);
void report_mms_spatial_probe(const MmsProbe &probe, Index nx, bool axis, bool include_surface_center,
                              std::optional<EulerReconstructionLimiterOptions> limiter_probe = std::nullopt);
void report_mms_corner_probe(const MmsProbe &probe, Index nx, std::string_view mode);
void report_mms_corner_history(const Mesh &mesh, const ConservativeField &reference, const ConservativeField &state,
                               Index nx, Index steps, double time);
ConservativeField run_mms_exact_boundary(const MmsProbe &probe, Index nx, Index steps, double final_time,
                                         std::chrono::steady_clock::time_point deadline);

} // namespace cfd::verification
