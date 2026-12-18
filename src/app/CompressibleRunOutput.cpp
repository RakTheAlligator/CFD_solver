#include "app/CompressibleRunOutput.hpp"

#include "cfd/io/VtkWriter.hpp"

namespace cfd::app::case_output
{
namespace fs = std::filesystem;

void fields(const fs::path &run, const Mesh &mesh, const ConservativeField &state, const std::string &name,
            const CaloricallyPerfectGas *const gas)
{
    std::array<VtkCellScalarData, 8> scalars{{{"rho", state.density()},
                                              {"rhoUx", state.momentum_x()},
                                              {"rhoUr", state.momentum_r()},
                                              {"rhoE", state.total_energy_density()}}};
    std::array<std::vector<double>, 4> primitives;
    std::span<const VtkCellScalarData> data{scalars.data(), 4};
    if (gas != nullptr)
    {
        auto &[x, r, pressure, temperature]{primitives};
        for (auto &values : primitives)
            values.reserve(state.size());
        for (Index cell = 0; cell < state.size(); ++cell)
        {
            const auto v{gas->evaluate(state.state(cell))};
            x.push_back(v.primitive.velocity_x);
            r.push_back(v.primitive.velocity_r);
            pressure.push_back(v.primitive.pressure);
            temperature.push_back(v.thermodynamics.temperature);
        }
        scalars.at(4) = {"Ux", x};
        scalars.at(5) = {"Ur", r};
        scalars.at(6) = {"p", pressure};
        scalars.at(7) = {"T", temperature};
        data = scalars;
    }
    const auto folder{run / "fields"};
    fs::create_directory(folder);
    write_vtu(mesh, folder / (name + ".vtu"), {.scalars = data});
}

fs::path checkpoint(const fs::path &run, const std::string &name)
{
    const auto folder{run / "checkpoints"};
    fs::create_directory(folder);
    return folder / (name + ".chk");
}

std::ofstream csv(const fs::path &run, const std::string_view filename, const std::string_view header)
{
    const auto folder{run / "convergence"};
    fs::create_directory(folder);
    std::ofstream out{folder / filename};
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<long double>::max_digits10) << header << '\n';
    return out;
}

std::array<double, 4> components(const EulerIntegralQuantities &q)
{
    return {q.mass, q.momentum_x, q.momentum_r, q.energy};
}

bool scheduled(const Index accepted, const Index every)
{
    return every != 0 && accepted % every == 0;
}

} // namespace cfd::app::case_output
