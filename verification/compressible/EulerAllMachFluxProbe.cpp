#include "cfd/compressible/fluxes/EulerFlux.hpp"

#include <array>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>

namespace
{
using namespace cfd;

std::istream &read_state(std::istream &input, ConservativeState &state)
{
    return input >> state.density >> state.momentum_x >> state.momentum_r >> state.total_energy_density;
}

void emit(const std::string_view label, const std::string_view method, const EulerFlux &f, const double speed)
{
    std::cout << label << ',' << method << ',' << f.mass << ',' << f.momentum_x << ',' << f.momentum_r << ','
              << f.energy << ',' << speed;
}

void probe(const std::string_view label, const ConservativeState &left, const ConservativeState &right,
           const Vector2 normal, const CaloricallyPerfectGas &gas, const std::optional<EulerAusmPlusUp> &ausm)
{
    const std::array methods{EulerNumericalFlux::Rusanov, EulerNumericalFlux::Hllc, EulerNumericalFlux::Hlle};
    constexpr std::array names{"rusanov", "hllc", "hlle"};
    for (std::size_t i = 0; i < methods.size(); ++i)
    {
        try
        {
            const auto result{select_euler_flux({methods.at(i)})(left, right, normal, gas)};
            emit(label, names.at(i), result.flux, result.maximum_wave_speed);
            std::cout << '\n';
        }
        catch (const std::runtime_error &error)
        {
            std::cout << label << ',' << names.at(i) << ",rejected," << error.what() << '\n';
        }
    }
    EulerSlau2Interface interface;
    const auto result{compute_slau2_flux(left, right, normal, gas, &interface)};
    emit(label, "slau2", result.flux, result.maximum_wave_speed);
    for (const auto value : {interface.sound_speed, interface.left_mach, interface.right_mach, interface.rms_speed,
                             interface.chi, interface.expansion, interface.left_pressure_split,
                             interface.right_pressure_split, interface.mass_flux, interface.pressure})
        std::cout << ',' << value;
    std::cout << '\n';
    if (ausm)
    {
        try
        {
            EulerAusmPlusUpInterface point;
            const auto flux{(*ausm)(left, right, normal, gas, &point)};
            emit(label, "ausm-plus-up", flux.flux, flux.maximum_wave_speed);
            for (const auto value :
                 {point.sound_speed, point.left_mach, point.right_mach, point.mach_squared_mean, point.scaled_mach,
                  point.speed_scale, point.left_mass_split, point.right_mass_split, point.left_pressure_split,
                  point.right_pressure_split, point.pressure_correction, point.velocity_correction, point.face_mach,
                  point.mass_flux, point.pressure, point.left_pressure_bias, point.right_pressure_bias})
                std::cout << ',' << value;
            std::cout << '\n';
        }
        catch (const EulerAusmPlusUpModelError &error)
        {
            std::cout << label << ",ausm-plus-up,rejected," << error.what() << '\n';
        }
    }
}
} // namespace

int main(const int argc, char **argv)
{
    try
    {
        std::cout << std::scientific << std::setprecision(std::numeric_limits<long double>::max_digits10);
        const std::span args{argv, static_cast<std::size_t>(argc)};
        const bool ausm_enabled{args.size() == 2 && std::string_view{args[1]} == "ausm-plus-up"};
        if (args.size() != 1 && !ausm_enabled)
            throw std::invalid_argument("Usage: cfd_euler_all_mach_flux_probe [ausm-plus-up]");
        std::string label;
        while (std::cin >> label)
        {
            double gamma{};
            Vector2 normal;
            ConservativeState left, right;
            std::cin >> gamma >> normal.x >> normal.y;
            read_state(read_state(std::cin, left), right);
            std::optional<EulerAusmPlusUp> ausm;
            if (ausm_enabled)
            {
                EulerAusmPlusUpOptions options;
                std::cin >> options.reference_mach >> options.pressure_diffusion >> options.velocity_diffusion;
                if (std::cin)
                    ausm.emplace(options);
            }
            if (!std::cin)
                throw std::invalid_argument("Expected a label, gamma, unit normal and two conservative states.");
            probe(label, left, right, normal, CaloricallyPerfectGas{gamma, 1}, ausm);
        }
        if (!std::cin.eof())
            throw std::runtime_error("Unable to read the Euler flux probe input.");
    }
    catch (const std::exception &error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
