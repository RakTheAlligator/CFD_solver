#include "cfd/compressible/residual_smoothing/detail/EulerImplicitResidualSmoothing.hpp"

#include "cfd/mesh/Mesh.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace cfd
{
void validate_euler_residual_smoothing(const EulerResidualSmoothingOptions &options)
{
    switch (options.method)
    {
    case EulerResidualSmoothing::None:
        return;
    case EulerResidualSmoothing::ImplicitJacobi:
        if (std::isfinite(options.coefficient) && options.coefficient >= 0.0 && options.coefficient <= 1.0 &&
            (options.sweeps == 2 || options.sweeps == 4))
            return;
        throw std::invalid_argument(
            "Euler implicit residual smoothing requires a coefficient in [0, 1] and two or four sweeps.");
    }
    throw std::invalid_argument("Unknown Euler residual smoothing method.");
}

namespace detail
{
EulerImplicitResidualSmoothing::EulerImplicitResidualSmoothing(const Mesh &mesh, const std::span<const double> volumes,
                                                               const EulerResidualSmoothingOptions &options)
    : volumes_(volumes.begin(), volumes.end()), offsets_(volumes.size() + 1), base_(volumes.size(), 1),
      forcing_(volumes.size()), current_(volumes.size()), next_(volumes.size()), sweeps_(options.sweeps)
{
    validate_euler_residual_smoothing(options);
    if (options.method != EulerResidualSmoothing::ImplicitJacobi || options.coefficient == 0.0)
        throw std::invalid_argument("Euler implicit residual smoothing workspace requires active smoothing.");
    if (volumes.size() != mesh.cell_count() ||
        std::ranges::any_of(volumes, [](const double volume) { return !std::isfinite(volume) || volume <= 0.0; }))
        throw std::invalid_argument("Euler implicit residual smoothing requires a positive finite volume per cell.");

    const auto faces{mesh.face_adjacencies()};
    for (const auto &face : faces)
        if (!face.is_boundary())
        {
            ++offsets_[face.owner + 1];
            ++offsets_[face.neighbor + 1];
        }
    std::partial_sum(offsets_.begin(), offsets_.end(), offsets_.begin());
    links_.resize(offsets_.back());
    auto cursor{offsets_};
    const auto add = [&](const Index cell, const Index other, const double conductance) {
        const double weight{options.coefficient * (conductance / volumes_[cell])};
        links_[cursor[cell]++] = {other, weight};
        base_[cell] += weight;
    };
    for (const auto &face : faces)
        if (!face.is_boundary())
        {
            const auto [low, high]{std::minmax(volumes_[face.owner], volumes_[face.neighbor])};
            const double conductance{low * (2 / (1 + low / high))};
            add(face.owner, face.neighbor, conductance);
            add(face.neighbor, face.owner, conductance);
        }
    for (Index cell = 0; cell < volumes_.size(); ++cell)
    {
        base_[cell] = 1 / base_[cell];
        for (Index link = offsets_[cell]; link < offsets_[cell + 1]; ++link)
            links_[link].weight *= base_[cell];
    }
}

void EulerImplicitResidualSmoothing::compute(const ConservativeField &residual)
{
    if (residual.size() != volumes_.size())
        throw std::invalid_argument("Euler implicit residual smoothing residual cardinality mismatch.");
    for (Index cell = 0; cell < volumes_.size(); ++cell)
    {
        const auto r{residual.state(cell)};
        const Components integrated_rates{r.density, r.momentum_x, r.momentum_r, r.total_energy_density};
        for (Index field = 0; field < integrated_rates.size(); ++field)
        {
            current_[cell][field] = integrated_rates[field] / volumes_[cell];
            forcing_[cell][field] = current_[cell][field] * base_[cell];
        }
    }
    for (unsigned sweep = 0; sweep < sweeps_; ++sweep)
    {
        for (Index cell = 0; cell < volumes_.size(); ++cell)
        {
            auto value{forcing_[cell]};
            for (Index link = offsets_[cell]; link < offsets_[cell + 1]; ++link)
            {
                const auto &[neighbor, weight]{links_[link]};
                for (Index field = 0; field < value.size(); ++field)
                    value[field] += weight * current_[neighbor][field];
            }
            next_[cell] = value;
        }
        current_.swap(next_);
    }
}

EulerImplicitResidualSmoothing::Components EulerImplicitResidualSmoothing::integrated(const Index cell) const noexcept
{
    auto direction{current_[cell]};
    for (double &value : direction)
        value *= volumes_[cell];
    return direction;
}
} // namespace detail
} // namespace cfd
