#include "cfd/compressible/pseudo_time/detail/EulerScalarLuSgs.hpp"

#include "cfd/mesh/Mesh.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>

namespace cfd::detail
{
namespace
{
using namespace lusgs;
using Clock = std::chrono::steady_clock;
using Boundary = EulerBoundaryConditionType;

Clock::time_point tick(const bool timings)
{
    return timings ? Clock::now() : Clock::time_point{};
}

void accumulate_time(double &seconds, const Clock::time_point start)
{
    if (start != Clock::time_point{})
        seconds += std::chrono::duration<double>(Clock::now() - start).count();
}

Vector values(const ConservativeState &u)
{
    return {u.density, u.momentum_x, u.momentum_r, u.total_energy_density};
}
} // namespace

EulerScalarLuSgs::EulerScalarLuSgs(const AxisymmetricGeometry &geometry, const EulerBoundaryConditions &boundaries,
                                   const CaloricallyPerfectGas gas, const bool collect_timings)
    : geometry_(geometry), gas_(gas), collect_timings_(collect_timings)
{
    const auto &mesh{geometry_.get().mesh()};
    evaluated_.resize(mesh.cell_count());
    work_.resize(mesh.cell_count());
    scalars_.resize(mesh.cell_count());
    faces_.reserve(mesh.face_count());
    std::vector<CouplingIndex> topology;
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto surface{geometry_.get().face_area_vectors()[face]};
        const double area{std::hypot(surface.x, surface.y)};
        if (area == 0)
            continue;
        const auto [i, j]{mesh.face_adjacencies()[face]};
        const auto meridional{mesh.face_area_vectors()[face]};
        const double length{mesh.face_lengths()[face]};
        const auto boundary{j == invalid_index ? boundaries.condition(mesh.face_boundary_ids()[face]).type()
                                               : Boundary::Axis};
        faces_.push_back({i, j, {meridional.x / length, meridional.y / length}, area, boundary});
        if (j != invalid_index)
        {
            topology.push_back({i, j});
            topology.push_back({j, i});
        }
    }
    sweeps_.emplace(mesh.cell_count(), topology);
}

void EulerScalarLuSgs::prepare(const ConservativeField &field, const ConservativeField &rhs,
                               const std::span<const double> steps)
{
    double speed_scale{};
    for (Index i = 0; i < field.size(); ++i)
    {
        auto &q{evaluated_[i]};
        q = gas_.evaluate(field.state(i));
        speed_scale = std::max({speed_scale, q.thermodynamics.sound_speed, std::abs(q.primitive.velocity_x),
                                std::abs(q.primitive.velocity_r)});
    }
    scales_ = Vector{1., speed_scale, speed_scale, speed_scale * speed_scale};
    if (!scales_.allFinite() || !(scales_.minCoeff() > 0) || !scales_.cwiseInverse().allFinite())
        throw std::runtime_error("Nonrepresentable LU-SGS conservative variable scales.");
    for (Index i = 0; i < field.size(); ++i)
    {
        const double mass{geometry_.get().cell_volumes()[i] / steps[i]};
        if (!std::isfinite(mass) || !(mass > 0))
            throw std::runtime_error("Nonrepresentable LU-SGS pseudo-time diagonal.");
        scalars_[i] = mass;
        work_[i] = values(rhs.state(i)).cwiseQuotient(scales_);
        if (!work_[i].allFinite())
            throw std::runtime_error("Nonfinite scaled right-hand side in LU-SGS.");
    }
    assemble_faces(field);
}

void EulerScalarLuSgs::assemble_faces(const ConservativeField &field)
{
    const Vector inverse{scales_.cwiseInverse()};
    const auto inv{inverse.asDiagonal()};
    const auto scale{scales_.asDiagonal()};
    if (!sweeps_)
        throw std::logic_error("Missing initialized LU-SGS sweep storage.");
    auto &sweeps{*sweeps_};
    Index next_coupling{};
    for (const auto &face : faces_)
    {
        const auto [i, j, normal, area, boundary]{face};
        const auto &left{evaluated_[i]};
        const auto q_i{field.state(i)};
        if (j != invalid_index)
        {
            const auto &right{evaluated_[j]};
            const double lambda{std::max(spectral_bound(left, normal), spectral_bound(right, normal))};
            const auto flux{frozen_rusanov(normal_flux_jacobian(q_i, left.primitive, normal, gas_.gamma()),
                                           normal_flux_jacobian(field.state(j), right.primitive, normal, gas_.gamma()),
                                           lambda)};
            const auto entries{implicit_face_blocks(flux, area)};
            sweeps.set_coupling(next_coupling++, inv * entries.owner_neighbor * scale);
            sweeps.set_coupling(next_coupling++, inv * entries.neighbor_owner * scale);
            scalars_[i] += .5 * area * lambda;
            scalars_[j] += .5 * area * lambda;
        }
        else if (boundary == Boundary::SlipWall)
            scalars_[i] += .5 * area * spectral_bound(left, normal);
        // Farfield and the other characteristic traces enter the raw residual and mass matrix only.
    }
}

void EulerScalarLuSgs::solve()
{
    if (!sweeps_)
        throw std::logic_error("Missing initialized LU-SGS sweep storage.");
    auto &sweeps{*sweeps_};
    const auto factorization{tick(collect_timings_)};
    sweeps.factor(scalars_);
    accumulate_time(timings_.factorization_seconds, factorization);
    const auto forward{tick(collect_timings_)};
    sweeps.forward(work_);
    accumulate_time(timings_.forward_seconds, forward);
    const auto backward{tick(collect_timings_)};
    sweeps.backward(work_);
    accumulate_time(timings_.backward_seconds, backward);
}

void EulerScalarLuSgs::compute(const ConservativeField &field, const ConservativeField &rhs,
                               const std::span<const double> steps, const std::span<std::array<double, 4>> increment)
{
    const auto n{geometry_.get().cell_volumes().size()};
    if (field.size() != n || rhs.size() != n || steps.size() != n || increment.size() != n)
        throw std::invalid_argument("Incorrect LU-SGS workspace cardinality.");

    try
    {
        const auto start{tick(collect_timings_)};
        prepare(field, rhs, steps);
        accumulate_time(timings_.preparation_seconds, start);
        solve();
        for (Index i = 0; i < n; ++i)
        {
            const Vector delta{work_[i].cwiseProduct(scales_)};
            if (!delta.allFinite())
                throw std::runtime_error("Nonfinite conservative update from steady direction.");
            increment[i] = {delta[0], delta[1], delta[2], delta[3]};
        }
    }
    catch (const std::invalid_argument &error)
    {
        throw std::runtime_error(error.what());
    }
}

Index EulerScalarLuSgs::memory_bytes() const noexcept
{
    return faces_.capacity() * sizeof(Face) + evaluated_.capacity() * sizeof(EvaluatedGasState) +
           scalars_.capacity() * sizeof(double) + work_.capacity() * sizeof(Vector) +
           (sweeps_ ? sweeps_->memory_bytes() : 0);
}

} // namespace cfd::detail
