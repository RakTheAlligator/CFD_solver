#include "cfd/compressible/boundary/EulerFarfieldBoundaryFlux.hpp"

#include <array>
#include <bit>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <typeinfo>
#include <vector>

namespace
{
using namespace cfd;
using Clock = std::chrono::steady_clock;

struct Sample
{
    ConservativeState interior;
    Vector2 normal;
    EulerBoundaryCondition exterior;
};

constexpr double gamma{1.4};
const CaloricallyPerfectGas gas{gamma, 1.0};

std::vector<Sample> synthetic_samples()
{
    std::vector<Sample> samples;
    const auto add = [&](const PrimitiveState left, const PrimitiveState right, const Vector2 normal = {1, 0}) {
        samples.push_back({gas.to_conservative(left), normal, EulerBoundaryCondition::farfield(right)});
    };
    add({1, 0, 0, 1}, {1, 0, 0, 1});
    add({1, -.4, .11, 1}, {1.02, -.3, -.02, .99});
    add({1, .4, .02, 1}, {1.02, .35, -.03, 1.01});
    add({1, 8, .2, 1}, {.9, 8, -.7, .8});
    add({1, -8, .2, 1}, {.9, -8, -.7, 1.2});
    add({1, 0, .6, 1}, {3, 0, -.4, 1});
    add({1, 1, .1, 1}, {1, -1, .2, 1});
    add({1, -1, .1, 1}, {1, 1, .2, 1});
    add({1, 0, 0, 1}, {.125, 0, 0, .1});
    add({1, 2, 0, 1}, {1, 0, 0, 100});
    add({1, 0, 0, 1.0e4}, {1, 0, 0, 1.0e-4});
    add({1, 0, 0, 1.0e-4}, {1, 0, 0, 1.0e4});
    const double separation_speed{2 * std::sqrt(gamma) / (gamma - 1) * (1 - 1.0e-7)};
    add({1, -separation_speed, 0, 1}, {1, separation_speed, 0, 1});
    add({1, .3, -.7, 1}, {2, -.1, .1, .8}, {.6, .8});
    add({2, -.1, .1, .8}, {1, .3, -.7, 1}, {-.6, -.8});
    add({1, .3, 1.1, 1.4}, {.9, -.1, .11, .8}, {5.0 / 13, 12.0 / 13});
    return samples;
}

std::vector<Sample> read_samples(const char *filename)
{
    std::ifstream input{filename};
    if (!input)
        throw std::runtime_error("Cannot open the MMS trace file.");
    std::vector<Sample> samples;
    ConservativeState interior;
    PrimitiveState exterior;
    Vector2 normal;
    while (input >> interior.density)
    {
        if (!(input >> interior.momentum_x >> interior.momentum_r >> interior.total_energy_density >>
              exterior.density >> exterior.velocity_x >> exterior.velocity_r >> exterior.pressure >> normal.x >>
              normal.y))
            throw std::runtime_error("Incomplete MMS trace record.");
        samples.push_back({interior, normal, EulerBoundaryCondition::farfield(exterior)});
    }
    if (!input.eof() || samples.empty())
        throw std::runtime_error("Invalid or empty MMS trace file.");
    return samples;
}

double elapsed(const Clock::time_point start)
{
    return std::chrono::duration<double>(Clock::now() - start).count();
}

EulerFarfieldBoundaryFluxResult evaluate(const Sample &sample)
{
    return compute_euler_farfield_boundary_flux(sample.interior, sample.normal, sample.exterior, gas);
}

void benchmark(const std::string_view name, const std::vector<Sample> &samples, const unsigned batches,
               const unsigned repetitions)
{
    const auto evaluate_batches = [&](const unsigned count) {
        double checksum{};
        for (unsigned batch = 0; batch < count; ++batch)
            for (const auto &sample : samples)
            {
                const auto result{evaluate(sample)};
                checksum += result.flux.mass + result.flux.energy + result.maximum_wave_speed;
            }
        return checksum;
    };
    const auto warmup{Clock::now()};
    const double check{evaluate_batches(2)};
    std::cout << "warmup," << name << ',' << elapsed(warmup) << ',' << check << '\n';
    for (unsigned rep = 0; rep < repetitions; ++rep)
    {
        const auto start{Clock::now()};
        const double checksum{evaluate_batches(batches)};
        const double seconds{elapsed(start)};
        std::cout << "timing," << name << ',' << rep << ',' << batches * samples.size() << ',' << seconds << ','
                  << checksum << '\n';
    }
}

void print_bits(const std::string_view name, const std::vector<Sample> &samples)
{
    std::cout << std::hex;
    unsigned index{};
    for (const auto &sample : samples)
    {
        std::cout << "bits," << name << ',' << index++;
        try
        {
            const auto result{evaluate(sample)};
            const auto u{result.boundary_state};
            const auto f{result.flux};
            const std::array values{
                u.density,    u.momentum_x, u.momentum_r, u.total_energy_density, f.mass,
                f.momentum_x, f.momentum_r, f.energy,     result.normal_mach,     result.maximum_wave_speed};
            for (const auto value : values)
                std::cout << ',' << std::bit_cast<std::uint64_t>(value);
            std::cout << ',' << static_cast<unsigned>(result.regime) << '\n';
        }
        catch (const std::exception &error)
        {
            std::cout << ',' << typeid(error).name() << ',' << error.what() << '\n';
        }
    }
    std::cout << std::dec;
}

void add_contract_samples(std::vector<Sample> &samples)
{
    const auto good{gas.to_conservative({1, 0, 0, 1})};
    const auto farfield{EulerBoundaryCondition::farfield({1, 0, 0, 1})};
    samples.push_back({good, {2, 0}, farfield});
    samples.push_back({good, {1, 0}, EulerBoundaryCondition::pressure_outlet(1)});
    samples.push_back({{}, {1, 0}, farfield});
    samples.push_back({gas.to_conservative({1, -6, 0, 1}), {1, 0}, EulerBoundaryCondition::farfield({1, 6, 0, 1})});
    samples.push_back({good, {1, 0}, EulerBoundaryCondition::farfield({1.0e-308, 0, 0, 1.0e308})});
    for (const double scale : {1.0e-200, 1.0e200, std::numeric_limits<double>::denorm_min()})
    {
        const PrimitiveState rest{1, 0, 0, scale};
        samples.push_back({gas.to_conservative(rest), {1, 0}, EulerBoundaryCondition::farfield(rest)});
    }
    // Sweep pressure ratios and both normal directions through the wave switch.
    for (int i = -120; i <= 120; ++i)
    {
        const double p{std::pow(10.0, i / 12.0)};
        const double u{0.25 * std::sqrt(gamma * p)};
        const auto sample{gas.to_conservative({1.0, u, .07, p})};
        const auto exterior{EulerBoundaryCondition::farfield({.99, -.1, -.03, 1.0 / p})};
        samples.push_back({sample, {.6, .8}, exterior});
        samples.push_back({sample, {-.6, -.8}, exterior});
    }
}

unsigned count(const char *argument)
{
    const std::string_view token{argument};
    unsigned value{};
    const auto parsed{std::from_chars(token.begin(), token.end(), value)};
    if (parsed.ec != std::errc{} || parsed.ptr != token.end() || value == 0)
        throw std::invalid_argument("Expected a positive batch or repetition count.");
    return value;
}
} // namespace

int main(int argc, char **argv)
{
    try
    {
        const auto start{Clock::now()};
        if (argc == 2 || argc == 3)
        {
            if (std::string_view{argv[1]} != "bits")
                throw std::invalid_argument("Expected bits [MMS], or time BATCHES REPS [MMS].");
            auto samples{synthetic_samples()};
            add_contract_samples(samples);
            print_bits("synthetic", samples);
            if (argc == 3)
                print_bits("mms", read_samples(argv[2]));
        }
        else if ((argc == 4 || argc == 5) && std::string_view{argv[1]} == "time")
        {
            const auto samples{synthetic_samples()};
            const auto mms{argc == 5 ? read_samples(argv[4]) : std::vector<Sample>{}};
            std::cout << std::setprecision(17) << "setup," << elapsed(start) << '\n';
            benchmark("synthetic", samples, count(argv[2]), count(argv[3]));
            if (!mms.empty())
                benchmark("mms", mms, count(argv[2]), count(argv[3]));
        }
        else
            throw std::invalid_argument("Expected bits [MMS], or time BATCHES REPS [MMS].");
    }
    catch (const std::exception &error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
