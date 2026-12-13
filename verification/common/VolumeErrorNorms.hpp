#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace cfd::verification
{

struct VolumeErrorNorms
{
    double l1{}, rms{}, linf{};
};

template <std::size_t Components> class VolumeErrorAccumulator
{
  public:
    void add(const double weight, const std::array<double, Components> &errors)
    {
        if (!std::isfinite(weight) || !(weight > 0))
            throw std::runtime_error("Volume error norms require finite positive volumes.");
        for (const double error : errors)
            if (!std::isfinite(error))
                throw std::runtime_error("Volume error norm encountered a nonfinite error.");
        volume_ += weight;
        for (std::size_t n = 0; n < Components; ++n)
        {
            absolute_[n] += weight * std::abs(static_cast<long double>(errors[n]));
            squared_[n] += weight * static_cast<long double>(errors[n]) * errors[n];
            maximum_[n] = std::max(maximum_[n], std::abs(errors[n]));
        }
    }

    [[nodiscard]] std::array<VolumeErrorNorms, Components> finish() const
    {
        if (!std::isfinite(volume_) || !(volume_ > 0))
            throw std::runtime_error("Volume error norms require a finite positive total volume.");
        std::array<VolumeErrorNorms, Components> result{};
        for (std::size_t n = 0; n < Components; ++n)
        {
            result[n] = {static_cast<double>(absolute_[n] / volume_),
                         static_cast<double>(std::sqrt(squared_[n] / volume_)), maximum_[n]};
            if (!std::isfinite(result[n].l1) || !std::isfinite(result[n].rms))
                throw std::runtime_error("Volume error norm is not representable.");
        }
        return result;
    }

  private:
    long double volume_{};
    std::array<long double, Components> absolute_{}, squared_{};
    std::array<double, Components> maximum_{};
};

} // namespace cfd::verification
