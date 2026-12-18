#pragma once

#include "cfd/compressible/solvers/AxisymmetricEulerSolver.hpp"
#include "io/PendingOutputFile.hpp"

#include <filesystem>
#include <fstream>
#include <iomanip>
#include <locale>

namespace cfd::app::case_output
{

struct Outcome
{
    std::string_view status;
    Index accepted{};
    Index rejected{};
    std::optional<double> time{};
    std::string reason{};
    std::optional<EulerHllcDiagnostics> transient_fallback{};
    std::optional<Index> transient_hllc_evaluations{};
};

template <class Writer> void write_text(const std::filesystem::path &path, Writer write)
{
    const detail::PendingOutputFile pending{path};
    const auto payload{pending.payload()};
    std::ofstream out{payload, std::ios::binary};
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<long double>::max_digits10);
    write(out);
    out.close();
    std::filesystem::rename(payload, path);
}

void fields(const std::filesystem::path &run, const Mesh &mesh, const ConservativeField &state, const std::string &name,
            const CaloricallyPerfectGas *gas = nullptr);
std::filesystem::path checkpoint(const std::filesystem::path &run, const std::string &name);
std::ofstream csv(const std::filesystem::path &run, std::string_view filename, std::string_view header);
std::array<double, 4> components(const EulerIntegralQuantities &quantities);
bool scheduled(Index accepted, Index every);

} // namespace cfd::app::case_output
