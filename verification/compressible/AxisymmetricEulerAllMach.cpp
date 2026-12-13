#include "../common/AxisymmetricCellQuadrature.hpp"
#include "../common/VolumeErrorNorms.hpp"
#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "support/EulerTube.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace
{
using namespace cfd;
using namespace cfd::detail;
using namespace cfd::verification;

constexpr double gamma{1.4};
constexpr long double thermal_pressure{1.0L / gamma}, h0{1.0L / (gamma - 1.0L)};
using Values = std::array<long double, 4>;
using CellRates = std::vector<Values>;

struct Sample
{
    long double u{}, v{}, p{}, ux{}, ur{}, vx{}, vr{}, px{}, pr{};
};

struct Profile
{
    bool shear{};
    long double mach{};

    Sample evaluate(const long double x, const long double r) const
    {
        const long double s{r * r};
        if (shear)
            return {.u = .5L * mach * (1 + s), .p = thermal_pressure, .ur = mach * r};

        // Psi = M A(x) r^2 (1-r^2)^2. These expressions already incorporate
        // the removable 1/r in both velocity components.
        const long double a{8 * x * x * (1 - x) * (1 - x)}, ax{16 * x * (1 - x) * (1 - 2 * x)},
            axx{16 * (1 - 6 * x + 6 * x * x)};
        const long double g{1 - s}, h{g * (1 - 3 * s)}, mx{mach * mach};
        return {2 * mach * a * h,
                -mach * ax * r * g * g,
                thermal_pressure + mx * x * (1 - x) * (1 + s),
                2 * mach * ax * h,
                4 * mach * a * r * (-4 + 6 * s),
                -mach * axx * r * g * g,
                -mach * ax * (g * g - 4 * s * g),
                mx * (1 - 2 * x) * (1 + s),
                2 * mx * x * (1 - x) * r};
    }
};

Values conservative(const Sample &q)
{
    return {1, q.u, q.v, q.p / (gamma - 1.0L) + (q.u * q.u + q.v * q.v) / 2};
}

Values forcing(const Sample &q)
{
    // At rho=1 and zero axisymmetric divergence, the remaining convective
    // rates are material acceleration and velocity dotted into grad(E+p).
    const long double ax{q.u * q.ux + q.v * q.ur}, ar{q.u * q.vx + q.v * q.vr};
    const long double energy{q.u * ax + q.v * ar + gamma / (gamma - 1.0L) * (q.u * q.px + q.v * q.pr)};
    return {0, ax + q.px, ar + q.pr, energy};
}

Values physical_integral(const Mesh &mesh, const Index face, const Profile &profile)
{
    const auto [i, j]{mesh.faces()[face].node_ids};
    const auto a{mesh.nodes()[i]}, b{mesh.nodes()[j]};
    const auto area{mesh.face_area_vectors()[face]};
    Values integral{};
    for (Index k = 0; k < axisymmetric_quadrature::nodes.size(); ++k)
    {
        const long double t{(1 + axisymmetric_quadrature::nodes.at(k)) / 2};
        const long double x{std::lerp(static_cast<long double>(a.x), static_cast<long double>(b.x), t)};
        const long double r{std::lerp(static_cast<long double>(a.y), static_cast<long double>(b.y), t)};
        const auto q{profile.evaluate(x, r)};
        const long double un_area{q.u * area.x + q.v * area.y};
        const long double weight{std::numbers::pi_v<long double> * r * axisymmetric_quadrature::weights.at(k)};
        integral.at(0) += weight * un_area;
        integral.at(1) += weight * (q.u * un_area + q.p * area.x);
        integral.at(2) += weight * (q.v * un_area + q.p * area.y);
        integral.at(3) += weight * (conservative(q).at(3) + q.p) * un_area;
    }
    return integral;
}

void accumulate_face(CellRates &values, const FaceAdjacency adjacency, const Values &flux)
{
    for (Index k = 0; k < flux.size(); ++k)
    {
        values[adjacency.owner].at(k) -= flux.at(k);
        if (!adjacency.is_boundary())
            values[adjacency.neighbor].at(k) += flux.at(k);
    }
}

struct Reference
{
    explicit Reference(const Mesh &mesh, const Profile &profile, const CaloricallyPerfectGas &gas)
        : means(mesh.cell_count()), sources(mesh.cell_count()), geometric(mesh.cell_count()), faces(mesh.face_count())
    {
        CellRates closure(mesh.cell_count());
        for (Index cell = 0; cell < mesh.cell_count(); ++cell)
        {
            // Integrate state, force and pressure with the same independent
            // quadrature pass and retain their distinct geometric measures.
            const auto integrals{integrate_axisymmetric_cell<8>(mesh, cell, [&](long double x, long double r) {
                const auto q{profile.evaluate(x, r)};
                const auto state{conservative(q)}, source{forcing(q)};
                return std::array{state.at(0),  state.at(1),  state.at(2),  state.at(3),
                                  source.at(1), source.at(2), source.at(3), q.p};
            })};
            const auto mean{integrals.volume_average()};
            means.set_state(cell, {static_cast<double>(mean.at(0)), static_cast<double>(mean.at(1)),
                                   static_cast<double>(mean.at(2)), static_cast<double>(mean.at(3))});
            const auto &volume{integrals.revolved};
            sources[cell] = {0, static_cast<double>(volume.at(4)), static_cast<double>(volume.at(5)),
                             static_cast<double>(volume.at(6))};
            geometric[cell] = 2 * std::numbers::pi_v<long double> * integrals.meridional.at(7);
            closure[cell] = {0, volume.at(4), volume.at(5) + geometric[cell], volume.at(6)};
            const auto mean_state{means.state(cell)};
            const long double pressure_error{gas.evaluate(mean_state).primitive.pressure - mean.at(7)};
            const long double covariance{(gamma - 1.0L) * (mean.at(3) - mean.at(7) / (gamma - 1.0L) -
                                                           (mean.at(1) * mean.at(1) + mean.at(2) * mean.at(2)) / 2)};
            projection_pressure = std::max(projection_pressure, std::abs(pressure_error));
            projection_roundoff = std::max(projection_roundoff, std::abs(pressure_error - covariance));
        }
        for (Index face = 0; face < mesh.face_count(); ++face)
        {
            faces[face] = physical_integral(mesh, face, profile);
            accumulate_face(closure, mesh.face_adjacencies()[face], faces[face]);
        }
        for (const auto &row : closure)
            for (const auto q : row)
                exact_balance = std::max(exact_balance, std::abs(q));
        if (exact_balance > 1e-14L)
            throw std::runtime_error(
                "Analytical cell forcing does not match the independently integrated flux and source.");
    }

    ConservativeField means;
    std::vector<EulerIntegralQuantities> sources;
    std::vector<long double> geometric;
    std::vector<Values> faces;
    long double exact_balance{}, projection_pressure{}, projection_roundoff{};
};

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

void probe(const std::string_view name, const Profile &profile, const Index n)
{
    const auto built{build_mesh(make_euler_tube(n, n))};
    const auto &mesh{built.mesh};
    const CaloricallyPerfectGas gas{gamma, 1};
    const Reference ref{mesh, profile, gas};
    std::cout << "reference," << name << ',' << profile.mach << ',' << n << ',' << ref.exact_balance << ','
              << ref.projection_pressure / (profile.mach * profile.mach) << ',' << ref.projection_roundoff << '\n';
    constexpr std::array methods{EulerNumericalFlux::Rusanov, EulerNumericalFlux::Hllc, EulerNumericalFlux::Hlle,
                                 EulerNumericalFlux::Slau2};
    constexpr std::array names{"rusanov", "hllc", "hlle", "slau2"};
    using Boundary = EulerBoundaryConditionType;
    const auto bc{profile.shear ? euler_tube_conditions()
                                : EulerBoundaryConditions{
                                      4, {Boundary::Axis, Boundary::SlipWall, Boundary::SlipWall, Boundary::SlipWall}}};
    for (const auto mode : {EulerSpatialMode::Constant, EulerSpatialMode::PolynomialParity})
    {
        for (Index i = 0; i < methods.size(); ++i)
        {
            AxisymmetricEulerSpatialOperator op{
                mesh, gas, bc, mode, EulerStencilExtent::Automatic, {}, EulerPositivity::None, {methods.at(i)}};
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
        if (args.size() != 4)
            throw std::invalid_argument("Usage: cfd_axisymmetric_euler_all_mach shear|mms Mach cells_per_direction");
        const std::string_view name{args[1]};
        const auto mach{number<double>(args[2])};
        const auto n{number<cfd::Index>(args[3])};
        if ((name != "shear" && name != "mms") || !(mach >= 1e-4 && mach <= .3) || n < 4 || n > 64)
            throw std::invalid_argument("Expected shear or mms, 1e-4 <= Mach <= .3 and 4 to 64 cells per direction.");
        std::cout << std::scientific << std::setprecision(17);
        probe(name, {name == "shear", mach}, n);
    }
    catch (const std::exception &error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
