#pragma once

#include "EulerGeometricWallCases.hpp"
#include "cfd/compressible/limiters/detail/AxisymmetricEulerLimiter.hpp"
#include "cfd/compressible/solvers/AxisymmetricEulerSolver.hpp"

namespace cfd::verification
{
enum class BoundaryEnvelope : std::uint8_t
{
    Unlimited,
    Vertex,
    WallPoint,
    ReflectedMean
};
inline constexpr std::array wall_envelopes{BoundaryEnvelope::Vertex, BoundaryEnvelope::WallPoint,
                                           BoundaryEnvelope::ReflectedMean};

inline double outer_cylinder_reflection(const long double wall, const long double planar_radius,
                                        const long double volume_radius)
{
    const auto c{planar_radius / wall}, v{volume_radius / wall};
    return static_cast<double>(-c * (2 - v) / (4 - 4 * c + c * v));
}

inline std::vector<detail::EulerWallBoundSample> wall_bound_samples(const detail::AxisymmetricEulerSpatialOperator &op,
                                                                    const BoundaryEnvelope choice)
{
    std::vector<detail::EulerWallBoundSample> samples;
    if (choice == BoundaryEnvelope::Unlimited || choice == BoundaryEnvelope::Vertex)
        return samples;
    const auto &mesh{op.mesh()};
    const auto moments{op.reconstruction()->geometry().volume_centers()};
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        if (!all_mach::slip_face(op, face))
            continue;
        const auto [i, j]{mesh.faces()[face].node_ids};
        const auto a{mesh.nodes()[i]}, b{mesh.nodes()[j]};
        const auto cell{mesh.face_adjacencies()[face].owner};
        if (a.x == b.x)
            samples.push_back({.cell = cell, .axial_factor = choice == BoundaryEnvelope::WallPoint ? 0. : -1.});
        else if (a.y == b.y && a.y > 0 && mesh.face_area_vectors()[face].y > 0)
        {
            const double factor{choice == BoundaryEnvelope::WallPoint
                                    ? 0.
                                    : outer_cylinder_reflection(a.y, mesh.cell_centers()[cell].y, moments[cell].y)};
            samples.push_back({.cell = cell, .radial_factor = factor});
        }
    }
    std::ranges::sort(samples, {}, &detail::EulerWallBoundSample::cell);
    Index used{};
    for (const auto sample : samples)
    {
        if (used == 0 || samples.at(used - 1).cell != sample.cell)
        {
            samples.at(used) = sample;
            ++used;
        }
        else
        {
            auto &existing{samples.at(used - 1)};
            existing.axial_factor = std::min(existing.axial_factor, sample.axial_factor);
            existing.radial_factor = std::min(existing.radial_factor, sample.radial_factor);
        }
    }
    samples.resize(used);
    return samples;
}

/// The research driver exposes accepted states and steps without an experimental checkpoint format.
class BoundaryAwareExperiment
{
  public:
    BoundaryAwareExperiment(const Mesh &mesh, const ConservativeField &initial, const EulerBoundaryConditions &bc,
                            const EulerNumericalFlux flux, const BoundaryEnvelope bounds,
                            const std::span<const EulerIntegralQuantities> sources = {},
                            const bool mean_variance = false)
        : solver_(mesh, initial, all_mach::wall_gas, bc,
                  {.cfl = .35,
                   .maximum_steps = 3000,
                   .time_integrator = EulerTimeIntegrator::SspRk2,
                   .spatial_mode = EulerSpatialDiscretization::PolynomialParity,
                   .positivity = EulerPositivity::ConservativeContraction,
                   .flux = {flux}},
                  sources)
    {
        auto &op{solver_.spatial_};
        if (bounds != BoundaryEnvelope::Unlimited)
        {
            const detail::AxisymmetricEulerQuadrature rule{op.geometry(), detail::EulerFaceRule::GaussTwoPoint};
            limiter_.emplace(op.geometry(), *op.reconstruction(), rule,
                             EulerReconstructionLimiterOptions{.method = ReconstructionLimiter::NishikawaR3},
                             wall_bound_samples(op, bounds));
        }
        if (mean_variance)
        {
            const auto faces{detail::qualified_wall_faces(
                mesh, bc, {EulerBoundaryReconstruction::MeanVariance, {"left", "right", "wall"}}, false)};
            wall_.emplace(mesh, *op.reconstruction(), faces);
        }
        if (limiter_ || wall_)
            op.set_verification_gradient_adjustment([this](const auto &field, auto slopes) {
                if (wall_)
                    wall_->apply(field, slopes);
                if (limiter_)
                    limiter_->apply(field, slopes);
            });
    }

    BoundaryAwareExperiment(const BoundaryAwareExperiment &) = delete;
    BoundaryAwareExperiment &operator=(const BoundaryAwareExperiment &) = delete;
    BoundaryAwareExperiment(BoundaryAwareExperiment &&) = delete;
    BoundaryAwareExperiment &operator=(BoundaryAwareExperiment &&) = delete;
    ~BoundaryAwareExperiment() = default;

    [[nodiscard]] const ConservativeField &state() const noexcept
    {
        return solver_.state();
    }

    [[nodiscard]] const AxisymmetricEulerResult &diagnostics() const noexcept
    {
        return solver_.diagnostics();
    }

    [[nodiscard]] std::span<const double> volumes() const noexcept
    {
        return solver_.geometry().cell_volumes();
    }

    const AxisymmetricEulerResult &step(const double end)
    {
        return solver_.step(end);
    }

  private:
    AxisymmetricEulerSolver solver_;
    std::optional<detail::AxisymmetricEulerLimiter> limiter_;
    std::optional<detail::PreparedGeometricWallFit> wall_;
};
} // namespace cfd::verification
