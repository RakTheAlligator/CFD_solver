#pragma once

#include "cfd/compressible/state/CaloricallyPerfectGas.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>

namespace cfd::verification
{
/// Reusable storage for cell-centred Euler visualization. Reads the accepted
/// conservative field through the production EOS. No fluxes or residuals.
struct EulerPrimitiveOutput
{
    explicit EulerPrimitiveOutput(Index cells)
        : pressure(cells), temperature(cells), velocity_x(cells), velocity_r(cells), mach(cells)
    {
    }

    void evaluate(const ConservativeField &field, const CaloricallyPerfectGas &gas)
    {
        if (field.size() != pressure.size())
            throw std::invalid_argument("Euler primitive output requires one value per cell.");
        for (Index cell = 0; cell < field.size(); ++cell)
        {
            const auto value{gas.evaluate(field.state(cell))};
            pressure[cell] = value.primitive.pressure;
            temperature[cell] = value.thermodynamics.temperature;
            velocity_x[cell] = value.primitive.velocity_x;
            velocity_r[cell] = value.primitive.velocity_r;
            mach[cell] = std::hypot(velocity_x[cell], velocity_r[cell]) / value.thermodynamics.sound_speed;
        }
    }

    std::vector<double> pressure, temperature, velocity_x, velocity_r, mach;
};
} // namespace cfd::verification
