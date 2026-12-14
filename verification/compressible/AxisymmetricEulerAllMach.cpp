#include "../common/VolumeErrorNorms.hpp"
#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "support/EulerAllMachReference.hpp"
#include "support/EulerTube.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace
{
using namespace cfd;
using namespace cfd::detail;
using namespace cfd::verification;

using namespace cfd::verification::all_mach;
using cfd::verification::all_mach::gamma;

struct Norms
{
    void add(const Index term, const double volume, const Values &values, const bool axis, const long double mach)
    {
        const long double dynamic_energy{values.at(3) - h0 * values.at(0)};
        const auto errors{std::array{static_cast<double>(values.at(0) / (volume * mach)),
                                     static_cast<double>(values.at(1) / (volume * mach * mach)),
                                     static_cast<double>(values.at(2) / (volume * mach * mach)),
                                     static_cast<double>(values.at(3) / (volume * h0 * mach)),
                                     static_cast<double>(dynamic_energy / (volume * mach * mach * mach))}};
        all.at(term).add(volume, errors);
        if (axis)
            near_axis.at(term).add(volume, errors);
    }

    std::array<VolumeErrorAccumulator<5>, 4> all, near_axis;
};

void print_norms(const Norms &norms, const std::string_view profile, const long double mach, const Index n,
                 const std::string_view method, const std::string_view reconstruction)
{
    constexpr std::array terms{"total", "interior", "boundary", "geometric"};
    constexpr std::array quantities{"mass", "axial", "radial", "energy", "dynamic-energy"};
    for (Index k = 0; k < terms.size(); ++k)
    {
        const auto all{norms.all.at(k).finish()}, axis{norms.near_axis.at(k).finish()};
        for (Index j = 0; j < quantities.size(); ++j)
        {
            const auto print = [&](const std::string_view region, const VolumeErrorNorms &q) {
                std::cout << "norm," << profile << ',' << mach << ',' << n << ',' << method << ',' << reconstruction
                          << ',' << region << ',' << terms.at(k) << ',' << quantities.at(j) << ',' << q.l1 << ','
                          << q.rms << ',' << q.linf << '\n';
            };
            print("all", all.at(j));
            print("axis-row", axis.at(j));
        }
    }
}

void probe(const std::string_view name, const Profile &profile, const Index n,
           const std::optional<double> ausm_reference)
{
    const auto built{build_mesh(make_euler_tube(n, n))};
    const auto &mesh{built.mesh};
    const CaloricallyPerfectGas gas{gamma, 1};
    const Reference ref{mesh, profile, gas};
    std::cout << "reference," << name << ',' << profile.mach << ',' << n << ',' << ref.exact_balance << ','
              << ref.projection_pressure / (profile.mach * profile.mach) << ',' << ref.projection_roundoff << '\n';
    constexpr std::array methods{EulerNumericalFlux::Rusanov, EulerNumericalFlux::Hllc, EulerNumericalFlux::Hlle,
                                 EulerNumericalFlux::Slau2, EulerNumericalFlux::AusmPlusUp};
    constexpr std::array names{"rusanov", "hllc", "hlle", "slau2", "ausm-plus-up"};
    using Boundary = EulerBoundaryConditionType;
    const auto bc{profile.shear ? euler_tube_conditions()
                                : EulerBoundaryConditions{
                                      4, {Boundary::Axis, Boundary::SlipWall, Boundary::SlipWall, Boundary::SlipWall}}};
    for (const auto mode : {EulerSpatialMode::Constant, EulerSpatialMode::PolynomialParity})
    {
        for (Index i = 0; i < methods.size(); ++i)
        {
            EulerFluxOptions flux{methods.at(i)};
            if (flux.method == EulerNumericalFlux::AusmPlusUp)
            {
                if (!ausm_reference)
                    continue;
                flux.ausm_plus_up = EulerAusmPlusUpOptions{*ausm_reference};
            }
            AxisymmetricEulerSpatialOperator op{
                mesh, gas, bc, mode, EulerStencilExtent::Automatic, {}, EulerPositivity::None, flux};
            EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};
            op.assemble_traced(ref.means, trace, ref.sources);
            CellRates interior(mesh.cell_count()), boundary(mesh.cell_count());
            for (Index face = 0; face < mesh.face_count(); ++face)
            {
                const auto q{trace.face_fluxes()[face]};
                Values error{q.mass, q.momentum_x, q.momentum_r, q.energy};
                for (Index k = 0; k < error.size(); ++k)
                    error.at(k) -= ref.faces[face].at(k);
                const auto adjacency{mesh.face_adjacencies()[face]};
                accumulate_face(adjacency.is_boundary() ? boundary : interior, adjacency, error);
            }
            Norms norms;
            for (Index cell = 0; cell < mesh.cell_count(); ++cell)
            {
                const auto state{op.assembly().residual().state(cell)};
                const Values total{state.density, state.momentum_x, state.momentum_r, state.total_energy_density};
                const Values geometric{0, 0, trace.cell_radial_sources()[cell] - ref.geometric[cell], 0};
                const double volume{op.geometry().cell_volumes()[cell]};
                const bool on_axis{mesh.cell_centers()[cell].y < 1. / static_cast<double>(n)};
                const std::array contributions{total, interior[cell], boundary[cell], geometric};
                for (Index k = 0; k < total.size(); ++k)
                    if (std::abs(total.at(k) - interior[cell].at(k) - boundary[cell].at(k) - geometric.at(k)) > 1e-14L)
                        throw std::runtime_error("Flux and source diagnostics do not close the frozen residual.");
                for (Index term = 0; term < contributions.size(); ++term)
                    norms.add(term, volume, contributions.at(term), on_axis, profile.mach);
            }
            print_norms(norms, name, profile.mach, n, names.at(i),
                        mode == EulerSpatialMode::Constant ? "constant" : "parity");
        }
    }
}

template <typename T> T number(const std::string_view text)
{
    T result{};
    const auto parsed{std::from_chars(text.data(), text.data() + text.size(), result)};
    if (parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size())
        throw std::invalid_argument("Invalid all-Mach pilot argument.");
    return result;
}
} // namespace

int main(const int argc, char **argv)
{
    try
    {
        const std::span args{argv, static_cast<cfd::Index>(argc)};
        if (args.size() != 4 && args.size() != 5)
            throw std::invalid_argument(
                "Usage: cfd_axisymmetric_euler_all_mach shear|mms Mach cells_per_direction [ausm_reference_mach]");
        const std::string_view name{args[1]};
        const auto mach{number<double>(args[2])};
        const auto n{number<cfd::Index>(args[3])};
        if ((name != "shear" && name != "mms") || !(mach >= 1e-4 && mach <= .3) || n < 4 || n > 64)
            throw std::invalid_argument("Expected shear or mms, 1e-4 <= Mach <= .3 and 4 to 64 cells per direction.");
        std::cout << std::scientific << std::setprecision(17);
        std::optional<double> ausm_reference;
        if (args.size() == 5)
            ausm_reference = number<double>(args[4]);
        probe(name, {name == "shear", mach}, n, ausm_reference);
    }
    catch (const std::exception &error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
