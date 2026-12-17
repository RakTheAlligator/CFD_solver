#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"
#include "support/ViscousAssemblyCases.hpp"

#include <algorithm>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string_view>

namespace
{
using namespace cfd;
using namespace cfd::verification;
using namespace cfd::verification::viscous;

struct Norm
{
    double sum{}, square{}, maximum{}, weight{};

    void add(const double error, const double w)
    {
        sum += w * error;
        square += w * error * error;
        maximum = std::max(maximum, error);
        weight += w;
    }
};

constexpr double viscosity{0.25}, conductivity{0.5};
constexpr std::array components{&ConservativeState::density, &ConservativeState::momentum_x,
                                &ConservativeState::momentum_r, &ConservativeState::total_energy_density};
constexpr std::array names{"mass", "axial", "radial", "energy"};
constexpr std::array region_names{"all", "interior", "wall", "first-ring", "corner"};

std::size_t region(const Mesh &mesh, const Index cell)
{
    Index walls{};
    bool axis{};
    const auto offsets{mesh.cell_node_offsets()};
    for (const auto face : mesh.cell_faces().subspan(offsets[cell], offsets[cell + 1] - offsets[cell]))
        walls += mesh.face_adjacencies()[face].is_boundary();
    for (const auto node : mesh.cell_nodes().subspan(offsets[cell], offsets[cell + 1] - offsets[cell]))
        axis |= mesh.nodes()[node].y == 0;
    if (walls >= 2)
        return 4;
    if (axis)
        return 3;
    return walls == 0 ? 1 : 2;
}

void emit(const std::string_view family, const Index n, const std::string_view mode, const std::string_view place,
          const std::string_view variable, const Norm &norm)
{
    if (norm.weight > 0)
        std::cout << family << ',' << n << ',' << mode << ',' << place << ',' << variable << ','
                  << norm.sum / norm.weight << ',' << std::sqrt(norm.square / norm.weight) << ',' << norm.maximum
                  << '\n';
}

struct Reference
{
    ConservativeState viscous, total;
    double hoop{};
};

Reference exact_rates(const Mesh &mesh, const Index cell, const Case kind)
{
    const auto q{integrate_axisymmetric_cell<8>(mesh, cell, [kind](long double x, long double r) {
        const auto value{field({static_cast<double>(x), static_cast<double>(r)}, kind)};
        const auto v{viscous_rate(value, viscosity, conductivity)}, c{convective_rate(value)};
        const auto g{value.sample.velocity_gradient};
        const double hoop{g.radial_velocity_over_radius};
        const double stress{(2 * viscosity / 3) * (2 * hoop - g.axial.x - g.radial.y)};
        return std::array<long double, 8>{
            v.momentum_x, v.momentum_r, v.total_energy_density, c.density,
            c.momentum_x, c.momentum_r, c.total_energy_density, -2 * std::numbers::pi_v<long double> * stress};
    })};
    const auto avg{q.volume_average()};
    return {{0, static_cast<double>(avg[0]), static_cast<double>(avg[1]), static_cast<double>(avg[2])},
            {static_cast<double>(avg[3]), static_cast<double>(avg[4] + avg[0]), static_cast<double>(avg[5] + avg[1]),
             static_cast<double>(avg[6] + avg[2])},
            static_cast<double>(q.meridional[7] / q.volume)};
}

void rate_errors(const std::string_view family, const Index n, const AxisymmetricGeometry &geometry,
                 const AxisymmetricViscousOperator &op, const std::span<const Reference> reference,
                 const std::string_view mode, const ConservativeField &computed, const bool coupled = false)
{
    const auto &mesh{geometry.mesh()};
    std::array<std::array<Norm, 6>, region_names.size()> norms{};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const double volume{geometry.cell_volumes()[cell]};
        const auto ref{reference[cell]};
        const auto exact{coupled ? ref.total : ref.viscous};
        const auto state{computed.state(cell)};
        for (const auto r : {std::size_t{}, region(mesh, cell)})
        {
            for (std::size_t i = 0; i < components.size(); ++i)
            {
                const auto k{components.at(i)};
                norms.at(r).at(i).add(std::abs(state.*k / volume - exact.*k), volume);
            }
            if (!coupled)
            {
                const double source{op.hoop_sources()[cell] / volume};
                norms.at(r).at(4).add(std::abs(source - ref.hoop), volume);
                norms.at(r).at(5).add(
                    std::abs(state.momentum_r / volume - source - (ref.viscous.momentum_r - ref.hoop)), volume);
            }
        }
    }
    for (std::size_t r = 0; r < norms.size(); ++r)
    {
        for (std::size_t k = 0; k < names.size(); ++k)
            emit(family, n, mode, region_names.at(r), names.at(k), norms.at(r).at(k));
        emit(family, n, mode, region_names.at(r), "hoop", norms.at(r).at(4));
        emit(family, n, mode, region_names.at(r), "radial-face", norms.at(r).at(5));
    }
}

ViscousNormalFlux independent_face(const Mesh &mesh, const Index face, const Case kind)
{
    const auto ids{mesh.faces()[face].node_ids};
    const auto a{mesh.nodes()[ids[0]]}, b{mesh.nodes()[ids[1]]};
    const auto n{physical::normal(mesh, face)};
    ViscousNormalFlux result{};
    for (std::size_t i = 0; i < axisymmetric_quadrature::nodes.size(); ++i)
    {
        const auto t{static_cast<double>((1 + axisymmetric_quadrature::nodes.at(i)) / 2)};
        const Point2 p{std::lerp(a.x, b.x, t), std::lerp(a.y, b.y, t)};
        const auto q{field(p, kind).sample};
        const auto g{q.velocity_gradient};
        const double div{g.axial.x + g.radial.y + g.radial_velocity_over_radius};
        const double shear{viscosity * (g.axial.y + g.radial.x)};
        const double tx{n.x * (2 * viscosity * (g.axial.x - div / 3)) + n.y * shear};
        const double tr{n.y * (2 * viscosity * (g.radial.y - div / 3)) + n.x * shear};
        const double w{static_cast<double>(axisymmetric_quadrature::weights.at(i)) * std::numbers::pi *
                       mesh.face_lengths()[face] * p.y};
        result.traction.x += w * tx;
        result.traction.y += w * tr;
        result.work += w * (q.value.axial_velocity * tx + q.value.radial_velocity * tr);
        result.heat_out -= w * conductivity * physical::dot(q.temperature_gradient, n);
    }
    return result;
}

void face_errors(const std::string_view family, const Index n, const AxisymmetricGeometry &geometry,
                 const AxisymmetricViscousOperator &op, const std::string_view mode, const Case kind)
{
    const auto &mesh{geometry.mesh()};
    std::array<std::array<Norm, 4>, 2> norms{};
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto vector{geometry.face_area_vectors()[face]};
        const double area{std::hypot(vector.x, vector.y)};
        if (area == 0)
            continue;
        const auto a{op.face_fluxes()[face]}, b{independent_face(mesh, face, kind)};
        auto &target{norms.at(static_cast<std::size_t>(mesh.face_adjacencies()[face].is_boundary()))};
        target[0].add(std::hypot(a.traction.x - b.traction.x, a.traction.y - b.traction.y) / area, area);
        target[1].add(std::abs(a.work - b.work) / area, area);
        target[2].add(std::abs(a.heat_out - b.heat_out) / area, area);
        target[3].add(std::abs((a.work - a.heat_out) - (b.work - b.heat_out)) / area, area);
    }
    for (std::size_t r = 0; r < norms.size(); ++r)
    {
        const auto place{r == 0 ? "inner-face" : "wall-face"};
        constexpr std::array quantities{"traction", "work", "heat", "normal-energy"};
        for (std::size_t k = 0; k < quantities.size(); ++k)
            emit(family, n, mode, place, quantities.at(k), norms.at(r).at(k));
    }
}

void sample(const std::string_view family, const Index n, const physical::Grid grid, const Case kind)
{
    const auto mesh{physical::make_mesh(n, grid)};
    const AxisymmetricGeometry geo(mesh);
    const auto rows{physical::boundary_rows(geo, PhysicalBoundaryRow::Value)};
    const auto basis{grid.inner_radius == 0 ? PhysicalGradientBasis::AxisParity : PhysicalGradientBasis::Affine};
    AxisymmetricViscousOperator op(geo, {viscosity, conductivity}, basis, rows);
    const PrescribedData q(geo, op, kind);
    std::vector<Reference> rates(mesh.cell_count());
    for (Index c = 0; c < mesh.cell_count(); ++c)
        rates[c] = exact_rates(mesh, c, kind);
    op.assemble_exact(q.faces, q.sources);
    rate_errors(family, n, geo, op, rates, "exact", op.residual());
    face_errors(family, n, geo, op, "exact", kind);
    op.assemble_primitives(q.means, q.boundary());
    rate_errors(family, n, geo, op, rates, "primitive", op.residual());
    face_errors(family, n, geo, op, "primitive", kind);
    op.assemble_conservative(q.conservative, {1.5, 1}, q.boundary());
    rate_errors(family, n, geo, op, rates, "proxy", op.residual());
    face_errors(family, n, geo, op, "proxy", kind);
    if (kind == Case::Manufactured)
    {
        using Type = EulerBoundaryConditionType;
        const Type inner{grid.inner_radius == 0 ? Type::Axis : Type::Transmissive};
        detail::AxisymmetricEulerSpatialOperator euler(
            mesh, {1.5, 1}, {4, {inner, Type::Transmissive, Type::Transmissive, Type::Transmissive}},
            detail::EulerSpatialMode::PolynomialParity);
        ConservativeField total(mesh.cell_count());
        const auto &assembled{assemble_frozen_compressible(euler, q.conservative, &op, &total, q.boundary())};
        rate_errors(family, n, geo, op, rates, "coupled", assembled, true);
    }
}

void study()
{
    std::cout << "family,N,mode,region,quantity,L1,L2,Linf\n";
    for (const Index n : {8, 16, 32, 64})
    {
        sample("annulus", n, {EulerTubeCells::Quad, 0.3}, Case::Manufactured);
        sample("tube", n, {EulerTubeCells::Quad}, Case::Manufactured);
        sample("log-conduction", n, {EulerTubeCells::Quad, 0.3}, Case::AnnularHeat);
    }
    sample("tri-control", 16, {EulerTubeCells::Triangle}, Case::Manufactured);
    sample("hybrid-control", 16, {EulerTubeCells::Mixed, 0, .12}, Case::Manufactured);
}

void costs()
{
    using Clock = std::chrono::steady_clock;
    const auto seconds = [](const Clock::time_point start) {
        return std::chrono::duration<double>(Clock::now() - start).count();
    };
    std::cout << "N,repeat,mode,setup_s,decode_s,fit_s,face_s,hoop_s,viscous_s,total_s,bytes,checksum\n";
    for (const Index n : {16, 48})
    {
        const auto mesh{physical::make_mesh(n, {EulerTubeCells::Quad})};
        const AxisymmetricGeometry geo(mesh);
        const auto rows{physical::boundary_rows(geo, PhysicalBoundaryRow::Value)};
        const auto basis{PhysicalGradientBasis::AxisParity};
        const AxisymmetricViscousOperator spec(geo, {viscosity, conductivity});
        const PrescribedData q(geo, spec, Case::Manufactured);
        detail::AxisymmetricEulerSpatialOperator euler(mesh, {1.5, 1}, euler_tube_conditions(),
                                                       detail::EulerSpatialMode::PolynomialParity);
        ConservativeField total(mesh.cell_count());
        constexpr std::array modes{"euler", "disabled", "stress", "heat", "full"};
        for (std::size_t repeat = 0; repeat < 5; ++repeat)
            for (std::size_t i = 0; i < modes.size(); ++i)
            {
                const auto mode{std::string_view(modes.at((i + repeat) % modes.size()))};
                const auto start{Clock::now()};
                AxisymmetricViscousOperator op(geo,
                                               {mode == "stress" || mode == "full" ? viscosity : 0,
                                                mode == "heat" || mode == "full" ? conductivity : 0},
                                               basis, rows);
                const double setup{seconds(start)};
                ViscousAssemblyTimings split{}, sum{};
                double viscous{}, total_time{}, checksum{};
                constexpr Index iterations{25};
                for (Index j = 0; j < iterations; ++j)
                {
                    if (op.active())
                    {
                        const auto a{Clock::now()};
                        op.assemble_conservative(q.conservative, euler.gas(), q.boundary(), &split);
                        viscous += seconds(a);
                        sum.decoding += split.decoding;
                        sum.fitting += split.fitting;
                        sum.faces += split.faces;
                        sum.hoop += split.hoop;
                    }
                    const auto b{Clock::now()};
                    const auto &rate{mode == "euler" ? (euler.assemble(q.conservative), euler.residual())
                                                     : assemble_frozen_compressible(euler, q.conservative, &op, &total,
                                                                                    q.boundary())};
                    total_time += seconds(b);
                    checksum += rate.state(j % mesh.cell_count()).total_energy_density;
                }
                std::cout << n << ',' << repeat << ',' << mode << ',' << setup << ',' << sum.decoding / iterations
                          << ',' << sum.fitting / iterations << ',' << sum.faces / iterations << ','
                          << sum.hoop / iterations << ',' << viscous / iterations << ',' << total_time / iterations
                          << ',' << op.workspace_bytes() << ',' << checksum << '\n';
            }
    }
}
} // namespace

int main(int argc, char **argv)
{
    try
    {
        std::cout << std::setprecision(16);
        const auto mode{std::string_view(argc == 2 ? argv[1] : "")};
        if (mode == "study")
            study();
        else if (mode == "costs")
            costs();
        else
            throw std::invalid_argument("Select study or costs.");
    }
    catch (const std::exception &error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
