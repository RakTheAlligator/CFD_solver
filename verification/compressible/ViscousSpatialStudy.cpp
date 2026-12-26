#include "support/PrimitiveMeanReconstruction.hpp"
#include "support/ViscousWallPlateau.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <tuple>

namespace
{
using namespace cfd;
using namespace cfd::verification;
using namespace cfd::verification::viscous_spatial;
using primitive_mean::Method;
using Clock = std::chrono::steady_clock;

constexpr double pi{std::numbers::pi};
constexpr auto policy{ViscousTemperatureContract::PositiveTrace};
constexpr auto wall_gradient{WallNormalGradient::ProjectedOwner};
using Rate = std::array<double, 3>;
using Zones = std::array<std::string_view, 8>;

void require(const bool ok, const std::string_view reason)
{
    if (!ok)
        throw std::runtime_error(std::string{reason});
}

double length(const Vector2 u)
{
    return std::hypot(u.x, u.y);
}

Vector2 subtract(const Vector2 a, const Vector2 b)
{
    return {a.x - b.x, a.y - b.y};
}

Rate components(const ConservativeState u)
{
    return {u.momentum_x, u.momentum_r, u.total_energy_density};
}

Rate outward_viscous(const ViscousNormalFlux f)
{
    return {f.traction.x, f.traction.y, f.work - f.heat_out};
}

struct Norm
{
    long double square{}, weight{};
    double maximum{};
    Index count{};

    void add(const double error, const double w)
    {
        require(std::isfinite(error) && w > 0, "Invalid norm sample.");
        square += static_cast<long double>(error) * error * w;
        weight += w;
        maximum = std::max(maximum, std::abs(error));
        ++count;
    }
};

struct Measures
{
    std::map<std::tuple<std::string_view, std::string_view, std::string_view>, Norm> values;

    void add(const std::string_view kind, const Zones &regions, const std::string_view quantity, const double error,
             const double weight)
    {
        for (const auto region : regions)
            if (!region.empty())
                values[{kind, region, quantity}].add(error, weight);
    }

    void write(const Grid &grid, const Index level, const std::string_view method) const
    {
        for (const auto &[key, norm] : values)
        {
            const auto [kind, region, quantity]{key};
            std::cout << grid.name << ',' << level << ',' << method << ',' << kind << ',' << region << ',' << quantity
                      << ',' << norm.count << ',' << norm.weight << ',' << std::sqrt(norm.square / norm.weight) << ','
                      << norm.maximum << '\n';
        }
    }
};

struct CellReference
{
    PhysicalPrimitives mean;
    Rate residual{};
    double hoop{};
    double split_mean_difference{};
    double split_rate_difference{};
    double volume_error{};
};

class Fixture
{
  public:
    Fixture(const Grid settings, const Index n)
        : grid(settings), mesh(build(grid, n)), geometry(mesh),
          patches(wall::patches(wall::Profile::Manufactured, !grid.annulus)),
          op(geometry, transport, {patches, wall_gradient}, policy),
          gradients(geometry, grid.annulus ? PhysicalGradientBasis::Affine : PhysicalGradientBasis::AxisParity),
          walls(geometry, op.quadrature(), {patches, wall_gradient}), conservative(mesh.cell_count()),
          cells(mesh.cell_count()), faces(mesh.face_count()), axis(mesh.cell_count()), solid(axis.size()),
          corner(axis.size()), mixed(axis.size())
    {
        // Bit masks identify vertices shared by two boundary patches, including axis/end intersections.
        std::vector<unsigned> nodes(mesh.node_count());
        for (Index face = 0; face < mesh.face_count(); ++face)
        {
            const auto adj{mesh.face_adjacencies()[face]};
            if (adj.is_boundary())
            {
                const auto patch{mesh.face_boundary_ids()[face]};
                if (grid.annulus || patch != 0)
                    solid[adj.owner] = true;
                for (const auto node : mesh.faces()[face].node_ids)
                    nodes.at(node) |= 1U << patch;
            }
            else if (mesh.cell_types()[adj.owner] != mesh.cell_types()[adj.neighbor])
                mixed[adj.owner] = mixed[adj.neighbor] = true;

            for (const auto [point, weight] : op.quadrature().face_points(face))
                exact_faces.push_back(exact(grid, point).sample);
            faces[face] = face_reference(face);
        }
        const auto offsets{mesh.cell_node_offsets()};
        for (Index cell = 0; cell < cells.size(); ++cell)
        {
            const auto vertices{mesh.cell_nodes().subspan(offsets[cell], offsets[cell + 1] - offsets[cell])};
            for (const auto node : vertices)
            {
                axis[cell] = axis[cell] || mesh.nodes()[node].y == 0;
                corner[cell] = corner[cell] || std::popcount(nodes.at(node)) > 1;
            }
            for (const auto [point, weight] : op.quadrature().source_points(cell))
                exact_sources.push_back(exact(grid, point).sample);
            fill_cell(cell, vertices);
        }
    }

    [[nodiscard]] Zones cell_regions(const Index cell) const
    {
        const auto p{gradients.geometry().volume_centers()[cell]};
        const double inner{wall_radius(grid, p.x, false)}, outer{wall_radius(grid, p.x, true)};
        const bool fixed_wall{std::min({p.x, 1 - p.x, outer - p.y, grid.annulus ? p.y - inner : 1.}) < .125};
        return {"all",
                !axis[cell] && !solid[cell] && !corner[cell] && !mixed[cell] ? "core" : "",
                axis[cell] ? "axis-layer" : "",
                solid[cell] ? "wall-layer" : "",
                corner[cell] ? "corner" : "",
                mixed[cell] ? "interface-layer" : "",
                fixed_wall ? "fixed-wall-band" : "",
                !grid.annulus && p.y < .125 ? "fixed-axis-band" : ""};
    }

    [[nodiscard]] Zones face_regions(const Index face) const
    {
        const auto a{mesh.face_adjacencies()[face]};
        if (a.is_boundary())
        {
            const auto patch{mesh.face_boundary_ids()[face]};
            if (patch == 0 && !grid.annulus)
                return {"axis-line"};
            return {"wall", patch < 2 ? "isothermal" : "adiabatic", patch == 0 ? "inner-wall" : "",
                    patch == 1 ? "outer-wall" : "", corner[a.owner] ? "wall-corner" : ""};
        }
        const bool near_axis{axis[a.owner] || axis[a.neighbor]};
        const bool interface{mesh.cell_types()[a.owner] != mesh.cell_types()[a.neighbor]};
        return {"internal", near_axis ? "near-axis" : "", interface ? "interface" : "",
                !near_axis && !interface && !solid[a.owner] && !solid[a.neighbor] ? "core-faces" : ""};
    }

    Grid grid;
    Mesh mesh;
    AxisymmetricGeometry geometry;
    CaloricallyPerfectGas gas{1.5, 1};
    ConstantMolecularTransport transport{viscosity, conductivity};
    std::array<ViscousWallPatch, 4> patches;
    AxisymmetricViscousOperator op;
    AxisymmetricPhysicalGradients gradients;
    AxisymmetricViscousWalls walls;
    ConservativeField conservative;
    std::vector<CellReference> cells;
    std::vector<ViscousNormalFlux> faces;
    std::vector<PhysicalGradientSample> exact_faces, exact_sources;
    std::vector<bool> axis, solid, corner, mixed;

  private:
    [[nodiscard]] ViscousNormalFlux face_reference(const Index face) const
    {
        const auto ids{mesh.faces()[face].node_ids};
        const auto a{mesh.nodes()[ids[0]]}, b{mesh.nodes()[ids[1]]};
        const auto normal{physical::normal(mesh, face)};
        ViscousNormalFlux result{};
        for (Index i = 0; i < axisymmetric_quadrature::nodes.size(); ++i)
        {
            const auto t{static_cast<double>((1 + axisymmetric_quadrature::nodes.at(i)) / 2)};
            const Point2 p{std::lerp(a.x, b.x, t), std::lerp(a.y, b.y, t)};
            const auto f{exact_flux(exact(grid, p).sample, normal)};
            const auto w{static_cast<double>(axisymmetric_quadrature::weights.at(i)) * pi * p.y *
                         mesh.face_lengths()[face]};
            result.traction.x += w * f.traction.x;
            result.traction.y += w * f.traction.y;
            result.work += w * f.work;
            result.heat_out += w * f.heat_out;
        }
        return result;
    }

    void fill_cell(const Index cell, const std::span<const Index> vertices)
    {
        constexpr std::size_t count{11};
        const auto integrand = [&](const long double x, const long double r) {
            const auto q{exact(grid, {static_cast<double>(x), static_cast<double>(r)})};
            const auto u{q.sample.value};
            const auto v{viscous::viscous_rate(q, viscosity, conductivity)};
            const long double rho{q.density};
            return std::array<long double, count>{
                rho,
                rho * u.axial_velocity,
                rho * u.radial_velocity,
                rho * (2 * u.temperature +
                       .5L * (u.axial_velocity * u.axial_velocity + u.radial_velocity * u.radial_velocity)),
                u.axial_velocity,
                u.radial_velocity,
                u.temperature,
                v.momentum_x,
                v.momentum_r,
                v.total_energy_density,
                exact_hoop(q.sample)};
        };
        const auto data{integrate_axisymmetric_cell<count>(mesh, cell, integrand)};
        const auto v{data.volume_average()};
        conservative.set_state(cell, {static_cast<double>(v[0]), static_cast<double>(v[1]), static_cast<double>(v[2]),
                                      static_cast<double>(v[3])});
        auto &reference{cells.at(cell)};
        reference.mean = {static_cast<double>(v[4]), static_cast<double>(v[5]), static_cast<double>(v[6])};
        reference.residual = {static_cast<double>(data.revolved[7]), static_cast<double>(data.revolved[8]),
                              static_cast<double>(data.revolved[9])};
        reference.hoop = static_cast<double>(-2 * pi * data.meridional[10]);
        reference.volume_error =
            static_cast<double>(std::abs(data.volume - geometry.cell_volumes()[cell]) / data.volume);

        // Independently subdivide via a centroid fan rather than the diagonal used by the main cell rule.
        std::array<long double, count> divided{};
        long double sum_volume{};
        for (Index j = 0; j < vertices.size(); ++j)
        {
            const std::array triangle{mesh.cell_centers()[cell], mesh.nodes()[vertices[j]],
                                      mesh.nodes()[vertices[(j + 1) % vertices.size()]]};
            const auto piece{integrate_axisymmetric_cell<count>(triangle, integrand)};
            sum_volume += piece.volume;
            for (Index k = 0; k < count; ++k)
                divided.at(k) += piece.revolved.at(k);
        }
        for (Index k = 0; k < 10; ++k)
        {
            auto &error{k < 7 ? reference.split_mean_difference : reference.split_rate_difference};
            error = std::max(error, static_cast<double>(std::abs(v.at(k) - divided.at(k) / sum_volume)));
        }
    }
};

/// Reuses one mean array and the additional NS-8B fit for A. H calls the historical EOS decoder.
class Inputs
{
  public:
    explicit Inputs(const Fixture &fixture)
        : gas_(fixture.gas), reconstruction_(fixture.geometry, gas_, !fixture.grid.annulus),
          means_(fixture.mesh.cell_count())
    {
    }

    [[nodiscard]] std::span<const PhysicalPrimitives> fill(const Method method, const ConservativeField &u)
    {
        if (method == Method::Historical)
            decode_physical_primitives(u, gas_, means_);
        else
        {
            require(method == Method::Moments, "NS-8C supports only H and A.");
            reconstruction_.fit(u);
            reconstruction_.convert(method, u, means_);
        }
        return means_;
    }

  private:
    CaloricallyPerfectGas gas_;
    primitive_mean::Reconstruction reconstruction_;
    std::vector<PhysicalPrimitives> means_;
};

struct Conservation
{
    double local{}, global{}, adiabatic{}, axis_flux{};
};

Conservation check_scatter(const Fixture &f, const std::span<const ViscousNormalFlux> fluxes,
                           const std::span<const Rate> assigned, const std::span<const double> hoop)
{
    std::vector<std::array<long double, 3>> assembled(f.mesh.cell_count());
    std::array<long double, 3> net{}, boundary{};
    Conservation check;
    for (Index cell = 0; cell < hoop.size(); ++cell)
    {
        assembled[cell][1] = hoop[cell];
        boundary[1] += hoop[cell];
    }
    for (Index face = 0; face < fluxes.size(); ++face)
    {
        const auto adj{f.mesh.face_adjacencies()[face]};
        const auto q{outward_viscous(fluxes[face])};
        for (Index k = 0; k < q.size(); ++k)
        {
            assembled[adj.owner].at(k) += q.at(k);
            if (adj.is_boundary())
                boundary.at(k) += q.at(k);
            else
                assembled[adj.neighbor].at(k) -= q.at(k);
        }
        if (adj.is_boundary() && f.mesh.face_boundary_ids()[face] >= 2)
            check.adiabatic = std::max(check.adiabatic, std::abs(fluxes[face].heat_out));
        if (f.op.quadrature().face_points(face).empty())
            check.axis_flux = std::max({check.axis_flux, length(fluxes[face].traction), std::abs(fluxes[face].work),
                                        std::abs(fluxes[face].heat_out)});
    }
    for (Index cell = 0; cell < assigned.size(); ++cell)
        for (Index k = 0; k < boundary.size(); ++k)
        {
            net.at(k) += assigned[cell].at(k);
            check.local =
                std::max(check.local, static_cast<double>(std::abs(assembled[cell].at(k) - assigned[cell].at(k)) /
                                                          f.geometry.cell_volumes()[cell]));
        }
    for (Index k = 0; k < net.size(); ++k)
        check.global = std::max(check.global, static_cast<double>(std::abs(net.at(k) - boundary.at(k))));
    return check;
}

void gradient_errors(const Fixture &f, const Index face, const double weight, const PhysicalGradientSample &q,
                     const PhysicalGradientSample &truth, Measures &table)
{
    const Zones zones{f.face_regions(face)};
    const Vector2 n{physical::normal(f.mesh, face)}, t{-n.y, n.x};
    const auto grad{subtract(q.temperature_gradient, truth.temperature_gradient)};
    const auto u{subtract(q.velocity_gradient.axial, truth.velocity_gradient.axial)};
    const auto v{subtract(q.velocity_gradient.radial, truth.velocity_gradient.radial)};
    table.add("face", zones, "T-normal", physical::dot(grad, n), weight);
    table.add("face", zones, "T-tangent", physical::dot(grad, t), weight);
    table.add("face", zones, "velocity-normal", std::hypot(physical::dot(u, n), physical::dot(v, n)), weight);
    table.add("face", zones, "velocity-tangent", std::hypot(physical::dot(u, t), physical::dot(v, t)), weight);
}

void measure_faces(const Fixture &f, const AxisymmetricViscousOperator &op,
                   const std::span<const PhysicalPrimitives> input, Measures &table,
                   const std::span<const ViscousNormalFlux> native_reference)
{
    std::vector<PhysicalGradientPolynomial> polynomials(input.size());
    if (!input.empty())
        f.gradients.fit_into(input, polynomials);
    for (Index face = 0; face < f.mesh.face_count(); ++face)
    {
        const auto adj{f.mesh.face_adjacencies()[face]};
        const auto points{op.quadrature().face_points(face)};
        const auto zones{f.face_regions(face)};
        if (points.empty())
        {
            if (!input.empty())
            {
                const auto p{f.mesh.face_centers()[face]};
                const auto q{f.gradients.sample_cell(adj.owner, p, polynomials[adj.owner])};
                const auto expected{exact(f.grid, p).sample};
                require(q.value.radial_velocity == 0, "Reconstructed radial trace must vanish on the axis.");
                table.add("axis", zones, "radial-trace", q.value.radial_velocity, f.mesh.face_lengths()[face]);
                table.add("axis", zones, "hoop-strain",
                          q.velocity_gradient.radial_velocity_over_radius -
                              expected.velocity_gradient.radial_velocity_over_radius,
                          f.mesh.face_lengths()[face]);
            }
            continue;
        }
        const auto exact_rate{f.faces[face]}, measured{op.face_fluxes()[face]};
        const double area{length(f.geometry.face_area_vectors()[face])};
        table.add("face", zones, "heat", (measured.heat_out - exact_rate.heat_out) / area, area);
        if (!native_reference.empty())
            table.add("face", zones, "heat-vs-native", (measured.heat_out - native_reference[face].heat_out) / area,
                      area);
        table.add("face", zones, "traction", length(subtract(measured.traction, exact_rate.traction)) / area, area);
        table.add("face", zones, "work", (measured.work - exact_rate.work) / area, area);
        if (input.empty())
            continue;
        const auto n{physical::normal(f.mesh, face)};
        for (Index j = 0; j < points.size(); ++j)
        {
            const auto [p, w]{points[j]};
            const auto truth{exact(f.grid, p).sample};
            const auto owner{f.gradients.sample_cell(adj.owner, p, polynomials[adj.owner])};
            auto q{owner};
            if (adj.is_boundary())
            {
                q = f.walls.boundary_sample(face, j, p.y, input, owner).state;
                table.add("face", zones, "uncorrected-T-normal",
                          physical::dot(subtract(owner.temperature_gradient, truth.temperature_gradient), n), w);
                table.add("face", zones, "wall-exact-T-mismatch", q.value.temperature - truth.value.temperature, w);
                table.add("face", zones, "wall-exact-speed",
                          std::hypot(truth.value.axial_velocity, truth.value.radial_velocity), w);
            }
            else
            {
                q = f.gradients.sample_internal_face(face, p, polynomials);
                const auto neighbor{f.gradients.sample_cell(adj.neighbor, p, polynomials[adj.neighbor])};
                const Vector2 average{(owner.temperature_gradient.x + neighbor.temperature_gradient.x) / 2,
                                      (owner.temperature_gradient.y + neighbor.temperature_gradient.y) / 2};
                table.add("face", zones, "uncorrected-T-normal",
                          physical::dot(subtract(average, truth.temperature_gradient), n), w);
            }
            gradient_errors(f, face, w, q, truth, table);
        }
    }
}

void measure(const Fixture &f, const AxisymmetricViscousOperator &op, const Index n, const std::string_view label,
             const std::span<const PhysicalPrimitives> input = {},
             const std::span<const ViscousNormalFlux> native_reference = {})
{
    Measures table;
    std::vector<Rate> rates(f.cells.size());
    for (Index cell = 0; cell < f.cells.size(); ++cell)
    {
        const auto zones{f.cell_regions(cell)};
        const auto volume{f.geometry.cell_volumes()[cell]};
        const auto r{op.residual().state(cell)};
        const auto &truth{f.cells[cell]};
        rates[cell] = components(r);
        require(r.density == 0, "Viscous mass rate must be zero.");
        constexpr std::array residual_names{"axial-rate", "radial-rate", "energy-rate"};
        for (Index k = 0; k < residual_names.size(); ++k)
            table.add("cell", zones, residual_names.at(k), (rates[cell].at(k) - truth.residual.at(k)) / volume, volume);
        table.add("cell", zones, "hoop-rate", (op.hoop_sources()[cell] - truth.hoop) / volume, volume);
        if (!input.empty())
        {
            const auto m{input[cell]}, a{truth.mean};
            table.add("cell", zones, "input-T", m.temperature - a.temperature, volume);
            table.add("cell", zones, "input-velocity",
                      std::hypot(m.axial_velocity - a.axial_velocity, m.radial_velocity - a.radial_velocity), volume);
        }
    }
    measure_faces(f, op, input, table, native_reference);
    const auto proof{check_scatter(f, op.face_fluxes(), rates, op.hoop_sources())};
    require(proof.local < 5e-10 && proof.global < 1e-12 && proof.axis_flux == 0,
            "Viscous shared-face signs or balances disagree with independent accumulation.");
    if (!input.empty())
        require(proof.adiabatic == 0 && op.boundary_flux().work == 0,
                "A stationary insulated wall has no heat or work.");
    table.add("balance", {"all"}, "max-local-scatter", proof.local, 1);
    table.add("balance", {"all"}, "global", proof.global, 1);
    table.add("balance", {"all"}, "adiabatic-heat-max", proof.adiabatic, 1);
    table.add("balance", {"all"}, "axis-flux-max", proof.axis_flux, 1);
    table.write(f.grid, n, label);
}

enum class ReferenceSubstitution : std::uint8_t
{
    Walls,
    Interface,
    Hoop
};

/// Postprocess the M ledger. The production samples and the assembled residual are left untouched.
void substitute(const Fixture &f, const Index n, const ReferenceSubstitution location)
{
    std::vector<Rate> modified(f.cells.size());
    for (Index cell = 0; cell < modified.size(); ++cell)
    {
        modified[cell] = components(f.op.residual().state(cell));
        if (location == ReferenceSubstitution::Hoop)
            modified[cell][1] += f.cells[cell].hoop - f.op.hoop_sources()[cell];
    }
    if (location != ReferenceSubstitution::Hoop)
        for (Index face = 0; face < f.mesh.face_count(); ++face)
        {
            const auto adj{f.mesh.face_adjacencies()[face]};
            const bool replace{location == ReferenceSubstitution::Walls
                                   ? adj.is_boundary()
                                   : !adj.is_boundary() &&
                                         f.mesh.cell_types()[adj.owner] != f.mesh.cell_types()[adj.neighbor]};
            if (!replace)
                continue;
            const auto reference{outward_viscous(f.faces[face])}, current{outward_viscous(f.op.face_fluxes()[face])};
            for (Index k = 0; k < reference.size(); ++k)
            {
                const double change{reference.at(k) - current.at(k)};
                modified[adj.owner].at(k) += change;
                if (!adj.is_boundary())
                    modified[adj.neighbor].at(k) -= change;
            }
        }
    Measures errors;
    for (Index cell = 0; cell < modified.size(); ++cell)
    {
        const auto zones{f.cell_regions(cell)};
        const double volume{f.geometry.cell_volumes()[cell]};
        const auto exact_rate{f.cells[cell].residual};
        errors.add("cell", zones, "energy-rate", (modified[cell][2] - exact_rate[2]) / volume, volume);
        errors.add("cell", zones, "radial-rate", (modified[cell][1] - exact_rate[1]) / volume, volume);
    }
    const auto tag{location == ReferenceSubstitution::Walls       ? "M-exact-walls"
                   : location == ReferenceSubstitution::Interface ? "M-exact-interface"
                                                                  : "M-exact-hoop"};
    errors.write(f.grid, n, tag);
}

void compare_references(const Fixture &f, const Index n)
{
    std::vector<Rate> rates;
    std::vector<double> hoop;
    Measures table;
    for (const auto &cell : f.cells)
    {
        rates.push_back(cell.residual);
        hoop.push_back(cell.hoop);
        table.add("reference", {"all"}, "subdivision-mean", cell.split_mean_difference, 1);
        table.add("reference", {"all"}, "subdivision-rate", cell.split_rate_difference, 1);
        table.add("reference", {"all"}, "volume-relative", cell.volume_error, 1);
    }
    const auto proof{check_scatter(f, f.faces, rates, hoop)};
    require(proof.local < 3e-10 && proof.global < 1e-12,
            "Independent analytical divergence and boundary integrals disagree.");
    table.add("reference", {"all"}, "analytic-divergence", proof.local, 1);
    table.write(f.grid, n, "Qref");
}

constexpr std::array wall_comparisons{"analytic-native-heat", "analytic-discrete-heat", "analytic-discrete-full",
                                      "analytic-chord-trace-heat", "prototype-heat"};
using WallComparisons = std::array<long double, wall_comparisons.size()>;

struct WallTable
{
    std::string_view family, input;
    Index divisions;

    void row(const std::string_view location, const Index id, const std::string_view region,
             const std::string_view quantity, const long double weight, const long double value) const
    {
        require(weight > 0 && std::isfinite(value), "Nonfinite or unweighted wall diagnostic.");
        std::cout << family << ',' << divisions << ',' << input << ',' << location << ',' << id << ',' << region << ','
                  << quantity << ',' << weight << ',' << value << '\n';
    }
};

WallComparisons wall_face(const Fixture &f, const Index face, const std::span<const PhysicalPrimitives> means,
                          const PhysicalGradientPolynomial &owner_fit, const WallTable &table)
{
    using namespace viscous_wall_plateau;
    const auto adj{f.mesh.face_adjacencies()[face]};
    const auto patch{f.mesh.face_boundary_ids()[face]};
    const bool isothermal{patch < 2};
    const std::string_view region{patch == 0 ? "inner" : patch == 1 ? "outer" : "adiabatic"};
    const auto n{physical::normal(f.mesh, face)};
    const auto center{f.gradients.geometry().volume_centers()[adj.owner]};
    const auto middle{f.mesh.face_centers()[face]};
    const double distance{std::fma(n.x, middle.x - center.x, n.y * (middle.y - center.y))};
    const auto &condition{std::get<NoSlipWall>(f.patches.at(patch))};
    const double wall_t{isothermal ? std::get<IsothermalWall>(condition.thermal).temperature : 0};
    require(distance > 0, "Wall plateau requires a positive projected distance.");
    const double area{length(f.geometry.face_area_vectors()[face])};
    const auto ids{f.mesh.faces()[face].node_ids};
    const auto a{f.mesh.nodes()[ids[0]]}, b{f.mesh.nodes()[ids[1]]};
    const auto measured{f.op.face_fluxes()[face]};
    const auto reference{chord(f.grid, a, b, n, 4)}, coarse{chord(f.grid, a, b, n, 1)};
    const auto physical_reference{f.grid.annulus && isothermal ? arc(f.grid, a, b, patch == 1, 4)
                                                               : ArcIntegral{reference}};
    const auto physical_coarse{f.grid.annulus && isothermal ? arc(f.grid, a, b, patch == 1, 1) : ArcIntegral{coarse}};
    std::optional<QuadraticNormalFit> prototype;
    if (isothermal)
        prototype.emplace(f.mesh, adj.owner, a, b, n);
    long double native_heat{}, trace_heat{}, sampled_heat{}, prototype_heat{};
    const auto points{f.op.quadrature().face_points(face)};
    for (Index q = 0; q < points.size(); ++q)
    {
        const auto [p, weight]{points[q]};
        const auto owner{f.gradients.sample_cell(adj.owner, p, owner_fit)};
        const auto state{f.walls.boundary_sample(face, q, p.y, means, owner)};
        const auto truth{exact(f.grid, p).sample};
        const double g{physical::dot(state.state.temperature_gradient, n)};
        const double exact_g{physical::dot(truth.temperature_gradient, n)};
        const double trace_g{isothermal ? g + (truth.value.temperature - wall_t) / distance : g};
        require(state.insulated == !isothermal, "Unexpected wall projection or thermal mode.");
        const Vector2 tangent{-n.y, n.x};
        const double prototype_g{
            prototype ? prototype->derivative(p, wall_t, physical::dot(tangent, owner.temperature_gradient), means)
                      : 0};
        sampled_heat += isothermal ? -conductivity * g * weight : 0;
        native_heat += -conductivity * exact_g * weight;
        trace_heat += isothermal ? -conductivity * trace_g * weight : 0;
        prototype_heat -= conductivity * prototype_g * weight;
        const auto point = [&](const std::string_view quantity, const double value) {
            table.row("point", face, region, quantity, weight, value);
        };
        point("x", p.x);
        point("r", p.y);
        point("historical-normal", g);
        point("analytic-normal", exact_g);
        point("analytic-chord-trace-normal", trace_g);
        point("prototype-normal", prototype_g);
        point("projected-distance", distance);
        if (isothermal)
            point("analytic-chord-temperature-minus-wall", truth.value.temperature - wall_t);
    }

    require(std::abs(sampled_heat - measured.heat_out) < 3e-14 && measured.work == 0 &&
                (isothermal || measured.heat_out == 0),
            "The sampled closure must reproduce the historical heat and enforce zero stationary work.");
    require(std::abs(reference.area - area) < 3e-13 && std::abs(reference.heat_out - f.faces[face].heat_out) < 3e-14 &&
                std::abs(reference.work - f.faces[face].work) < 3e-14,
            "The independent chord rule must reproduce the NS-8C wall integral.");
    const auto curved{physical_reference.wall};
    const auto cap_rate{curved.work - curved.heat_out - (reference.work - reference.heat_out)};
    require(std::abs(cap_rate - physical_reference.cap_energy) < 3e-14,
            "The arc-minus-chord flux must balance the analytical rate in the swept cap.");
    const auto record = [&](const std::string_view quantity, const long double value) {
        table.row("face", face, region, quantity, area, value);
    };
    record("normal-x", n.x);
    record("normal-r", n.y);
    record("historical-heat", measured.heat_out);
    record("analytic-native-heat", native_heat);
    record("analytic-discrete-heat", reference.heat_out);
    record("analytic-physical-heat", curved.heat_out);
    record("analytic-chord-trace-heat", trace_heat);
    record("prototype-heat", prototype_heat);
    record("analytic-discrete-work", reference.work);
    record("analytic-physical-work", curved.work);
    record("physical-area", curved.area);
    record("discrete-quadrature-change", reference.heat_out - coarse.heat_out);
    record("discrete-work-quadrature-change", reference.work - coarse.work);
    record("physical-quadrature-change", curved.heat_out - physical_coarse.wall.heat_out);
    record("cap-rate-quadrature-change", physical_reference.cap_energy - physical_coarse.cap_energy);
    record("cap-rate-balance", cap_rate - physical_reference.cap_energy);
    record("cap-rate", physical_reference.cap_energy);
    record("cap-volume", physical_reference.cap_volume);
    require(std::abs(reference.heat_out - coarse.heat_out) < 3e-14 &&
                std::abs(curved.heat_out - physical_coarse.wall.heat_out) < 3e-14 &&
                std::abs(physical_reference.cap_energy - physical_coarse.cap_energy) < 3e-14,
            "High-order wall or cap quadrature is unconverged.");
    if (isothermal)
    {
        const auto volume{f.geometry.cell_volumes()[adj.owner]};
        const auto exact_rate{f.cells[adj.owner].residual[2]};
        record("owner-volume-discrete", volume);
        record("owner-volume-physical", volume + physical_reference.cap_volume);
        record("owner-exact-rate-discrete", exact_rate / volume);
        record("owner-exact-rate-physical",
               (exact_rate + physical_reference.cap_energy) / (volume + physical_reference.cap_volume));
    }
    require(isothermal || prototype_heat == 0, "Prototype must retain exactly zero adiabatic heat.");
    return {measured.heat_out - native_heat, measured.heat_out - reference.heat_out,
            measured.heat_out + reference.work - reference.heat_out, measured.heat_out - trace_heat,
            measured.heat_out - prototype_heat};
}

void wall_plateau_case(Fixture &f, const std::span<const PhysicalPrimitives> means, const WallTable &table)
{
    f.op.assemble_primitives(means, {});
    std::vector<PhysicalGradientPolynomial> polynomials(means.size());
    f.gradients.fit_into(means, polynomials);
    std::vector<WallComparisons> changes(means.size());
    std::vector<bool> isot(f.mesh.cell_count());
    long double face_heat{}, prototype_face_heat{};
    for (Index face = 0; face < f.mesh.face_count(); ++face)
    {
        const auto adj{f.mesh.face_adjacencies()[face]};
        if (!adj.is_boundary() || !f.walls.is_wall(face))
            continue;
        const auto d{wall_face(f, face, means, polynomials[adj.owner], table)};
        for (Index j = 0; j < d.size(); ++j)
            changes[adj.owner].at(j) += d.at(j);
        isot[adj.owner] = isot[adj.owner] || f.mesh.face_boundary_ids()[face] < 2;
        face_heat += f.op.face_fluxes()[face].heat_out;
        prototype_face_heat += f.op.face_fluxes()[face].heat_out - d.back();
    }
    long double cell_energy{}, prototype_energy{};
    for (Index cell = 0; cell < means.size(); ++cell)
    {
        const auto volume{f.geometry.cell_volumes()[cell]};
        const auto rate{f.op.residual().state(cell).total_energy_density};
        const auto error{rate - f.cells[cell].residual[2]};
        cell_energy += rate;
        prototype_energy += rate + changes[cell].back();
        const auto zones{f.cell_regions(cell)};
        for (const auto region : {"wall-layer", "fixed-wall-band", "isothermal-layer"})
        {
            if (std::string_view{region} == "isothermal-layer" ? !isot[cell]
                                                               : std::ranges::find(zones, region) == zones.end())
                continue;
            table.row("cell", cell, region, "historical", volume, error / volume);
            for (Index j = 0; j < wall_comparisons.size(); ++j)
                table.row("cell", cell, region, wall_comparisons.at(j), volume, (error + changes[cell].at(j)) / volume);
        }
    }
    require(std::abs(face_heat - f.op.boundary_flux().heat_out) < 2e-14 && std::abs(cell_energy + face_heat) < 2e-14,
            "The historical global energy rate must balance the integrated wall heat.");
    table.row("balance", 0, "domain", "historical", 1, cell_energy + face_heat);
    require(std::abs(prototype_energy + prototype_face_heat) < 2e-14,
            "The prototype global energy rate must balance the integrated wall heat.");
    table.row("balance", 0, "domain", "prototype", 1, prototype_energy + prototype_face_heat);
}

void check_wall_quadratic_fit()
{
    const auto mesh{viscous_spatial::build(grids.front(), 4)};
    std::vector<PhysicalPrimitives> means(mesh.cell_count());
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto center{mesh.cell_centers()[cell]};
        const double lo{center.y - .125}, hi{center.y + .125};
        const double radial{(2. / 3) * (hi * hi + hi * lo + lo * lo) / (hi + lo)};
        const double radial2{(hi * hi + lo * lo) / 2};
        means[cell].temperature = 3.3 - .2 * radial - .1 * radial2 + .2 * center.x;
    }
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto adj{mesh.face_adjacencies()[face]};
        if (!adj.is_boundary() || mesh.face_boundary_ids()[face] != 1)
            continue;
        const auto ids{mesh.faces()[face].node_ids};
        const auto a{mesh.nodes()[ids[0]]}, b{mesh.nodes()[ids[1]]};
        const Point2 p{std::lerp(a.x, b.x, .7), 1};
        const auto n{physical::normal(mesh, face)};
        const viscous_wall_plateau::QuadraticNormalFit fit(mesh, adj.owner, a, b, n);
        require(std::abs(fit.derivative(p, 3 + .2 * p.x, -.2, means) + .4) < 2e-13,
                "The wall prototype must preserve a quadratic normal profile with a tangential slope.");
    }
}

void wall_plateau()
{
    check_wall_quadratic_fit();
    std::cout << "family,N,input,location,entity,region,quantity,weight,value\n";
    for (const auto &grid : {grids.front(), grids.at(4)})
        for (const Index n : {8, 16, 32})
        {
            Fixture f{grid, n};
            std::vector<PhysicalPrimitives> means(f.cells.size());
            decode_physical_primitives(f.conservative, f.gas, means);
            wall_plateau_case(f, means, {grid.name, "H", n});
            for (Index cell = 0; cell < f.cells.size(); ++cell)
                means[cell] = f.cells[cell].mean;
            wall_plateau_case(f, means, {grid.name, "M", n});
        }
}

using WallNormals = std::array<double, 2>;

WallNormals isothermal_normals(const Fixture &f, const Index face, const std::span<const PhysicalPrimitives> means,
                               const PhysicalGradientPolynomial &owner_fit)
{
    const auto adj{f.mesh.face_adjacencies()[face]};
    const auto n{physical::normal(f.mesh, face)};
    const auto points{f.op.quadrature().face_points(face)};
    require(points.size() == 2 && f.walls.is_wall(face), "Two-point isothermal witness requires a solid face.");
    WallNormals result{};
    for (Index q = 0; q < points.size(); ++q)
    {
        const auto p{points[q].point};
        const auto owner{f.gradients.sample_cell(adj.owner, p, owner_fit)};
        const auto wall{f.walls.boundary_sample(face, q, p.y, means, owner)};
        require(!wall.insulated && wall.state.value.temperature == 3,
                "The witness requires the original Dirichlet law.");
        result.at(q) = physical::dot(wall.state.temperature_gradient, n);
    }
    return result;
}

bool isothermal_face(const Fixture &f, const Index face)
{
    return f.mesh.face_adjacencies()[face].is_boundary() && f.walls.is_wall(face) &&
           f.mesh.face_boundary_ids()[face] < 2;
}

double wall_heat(const Fixture &f, const Index face, const WallNormals g)
{
    const auto points{f.op.quadrature().face_points(face)};
    return -conductivity * (g[0] * points[0].weight + g[1] * points[1].weight);
}

/// Two positive perturbations check the local affine action on the admitted
/// branch. Store the support at the two points even if it cancels in the face sum.
void wall_impulses(const Fixture &f, const Index divisions)
{
    const WallTable table{f.grid.name, "impulse", divisions};
    std::vector<PhysicalPrimitives> means(f.cells.size(), {0, 0, 3});
    std::vector<PhysicalGradientPolynomial> fit(means.size());
    f.gradients.fit_into(means, fit);
    for (Index face = 0; face < f.mesh.face_count(); ++face)
        if (isothermal_face(f, face))
        {
            const auto owner{f.mesh.face_adjacencies()[face].owner};
            require(isothermal_normals(f, face, means, fit[owner]) == WallNormals{}, "Constant thermal wall flux.");
        }
    for (unsigned scale : {16U, 32U})
        for (Index cell = 0; cell < means.size(); ++cell)
        {
            means[cell].temperature += 1. / scale;
            f.gradients.fit_into(means, fit);
            for (Index face = 0; face < f.mesh.face_count(); ++face)
            {
                if (!isothermal_face(f, face))
                    continue;
                const auto owner{f.mesh.face_adjacencies()[face].owner};
                auto g{isothermal_normals(f, face, means, fit[owner])};
                for (auto &v : g)
                    v *= scale;
                if (g == WallNormals{})
                    continue;
                const auto label{scale == 16 ? "impulse-16" : "impulse-32"};
                // The weight column stores the cell ID plus one for these rows.
                table.row(label, face, "stencil", "g0", cell + 1, g[0]);
                table.row(label, face, "stencil", "g1", cell + 1, g[1]);
                table.row(label, face, "stencil", "Q", cell + 1, wall_heat(f, face, g));
            }
            means[cell].temperature = 3;
        }
}

struct TubeTrace
{
    int radial_power;

    [[nodiscard]] static double envelope(const double x)
    {
        return .1 * (1 + .4 * std::cos(2 * pi * x));
    }

    [[nodiscard]] static double envelope_mean(const double a, const double b)
    {
        return .1 + .04 * (std::sin(2 * pi * b) - std::sin(2 * pi * a)) / (2 * pi * (b - a));
    }

    [[nodiscard]] double radial_derivative(const double x) const
    {
        return -radial_power * envelope(x);
    }

    [[nodiscard]] double mean_radial_derivative(const double a, const double b) const
    {
        return -radial_power * envelope_mean(a, b);
    }

    void means(const Fixture &f, std::span<PhysicalPrimitives> values, const bool historical) const
    {
        const auto offsets{f.mesh.cell_node_offsets()};
        ConservativeField state(values.size());
        for (Index cell = 0; cell < values.size(); ++cell)
        {
            const auto ids{f.mesh.cell_nodes().subspan(offsets[cell], offsets[cell + 1] - offsets[cell])};
            const auto a{f.mesh.nodes()[ids[0]]}, c{f.mesh.nodes()[ids[2]]};
            const double moment{2 * (std::pow(c.y, radial_power + 2) - std::pow(a.y, radial_power + 2)) /
                                ((radial_power + 2) * (c.y * c.y - a.y * a.y))};
            const double t{3 + envelope_mean(a.x, c.x) * (1 - moment)};
            values[cell] = {0, 0, t};
            state.set_state(cell, f.gas.to_conservative({1, 0, 0, t}));
        }
        // With rho=1 and zero velocities, pressure is T for the fixture gas.
        if (historical)
            decode_physical_primitives(state, f.gas, values);
    }
};

void wall_identity_case(Fixture &f, const Index divisions, const std::optional<TubeTrace> tube = std::nullopt)
{
    std::vector<PhysicalPrimitives> means(f.cells.size());
    std::vector<PhysicalGradientPolynomial> fit(f.cells.size());
    const auto offsets{f.mesh.cell_node_offsets()};
    for (const bool historical : {false, true})
    {
        const WallTable table{f.grid.name, historical ? "H" : "M", divisions};
        if (tube)
            tube->means(f, means, historical);
        else if (historical)
            decode_physical_primitives(f.conservative, f.gas, means);
        else
            for (Index cell = 0; cell < means.size(); ++cell)
                means[cell] = f.cells[cell].mean;
        f.op.assemble_primitives(means, {});
        f.gradients.fit_into(means, fit);
        for (Index cell = 0; cell < means.size(); ++cell)
        {
            const auto v{f.geometry.cell_volumes()[cell]};
            const auto p{f.gradients.geometry().volume_centers()[cell]};
            const auto r2{integrate_axisymmetric_cell<1>(f.mesh, cell, [](long double, long double r) {
                              return std::array{r * r};
                          }).volume_average()[0]};
            table.row("cell", cell, "data", "temperature", v, means[cell].temperature);
            table.row("cell", cell, "data", "mean-x", v, p.x);
            table.row("cell", cell, "data", "mean-r", v, p.y);
            table.row("cell", cell, "data", "mean-rr", v, r2);
            const auto ids{f.mesh.cell_nodes().subspan(offsets[cell], offsets[cell + 1] - offsets[cell])};
            for (Index j = 0; j < ids.size(); ++j)
            {
                const auto q{f.mesh.nodes()[ids[j]]};
                table.row("node-x", cell, "data", "vertex", j + 1, q.x);
                table.row("node-r", cell, "data", "vertex", j + 1, q.y);
            }
        }
        long double rate_sum{}, heat_sum{};
        for (Index cell = 0; cell < means.size(); ++cell)
            rate_sum += f.op.residual().state(cell).total_energy_density;
        for (Index face = 0; face < f.mesh.face_count(); ++face)
        {
            if (!f.walls.is_wall(face))
                continue;
            const auto flux{f.op.face_fluxes()[face]};
            require(flux.work == 0, "A stationary wall must have zero work.");
            heat_sum += flux.heat_out;
            if (!isothermal_face(f, face))
            {
                require(flux.heat_out == 0, "An adiabatic wall must have zero heat.");
                continue;
            }
            const auto cell{f.mesh.face_adjacencies()[face].owner};
            const auto n{physical::normal(f.mesh, face)};
            const auto points{f.op.quadrature().face_points(face)};
            const double area{length(f.geometry.face_area_vectors()[face])};
            const std::string_view patch{f.mesh.face_boundary_ids()[face] == 0 ? "inner" : "outer"};
            const auto g{isothermal_normals(f, face, means, fit[cell])};
            const auto ids{f.mesh.faces()[face].node_ids};
            const auto a{f.mesh.nodes()[ids[0]]}, b{f.mesh.nodes()[ids[1]]};
            const double analytic_heat{tube ? -conductivity * area * tube->mean_radial_derivative(a.x, b.x)
                                            : f.faces[face].heat_out};
            const auto qh{f.op.face_fluxes()[face].heat_out};
            const double volume{f.geometry.cell_volumes()[cell]};
            require(std::abs(wall_heat(f, face, g) - qh) < 3e-14, "Recovered heat differs from the production ledger.");
            const auto face_value = [&](const std::string_view what, const double value) {
                table.row("face", face, patch, what, area, value);
            };
            face_value("owner", static_cast<double>(cell));
            face_value("nx", n.x);
            face_value("nr", n.y);
            face_value("length", f.mesh.face_lengths()[face]);
            face_value("distance",
                       physical::dot(n, {points[0].point.x - f.gradients.geometry().volume_centers()[cell].x,
                                         points[0].point.y - f.gradients.geometry().volume_centers()[cell].y}));
            face_value("owner-volume", volume);
            face_value("Q-historical", qh);
            face_value("Q-reference", analytic_heat);
            face_value("R-wall-integrated", -qh);
            face_value("R-wall-normalized", -qh / volume);
            face_value("R-wall-error-normalized", (analytic_heat - qh) / volume);
            if (!tube)
            {
                const auto rate{f.op.residual().state(cell).total_energy_density};
                face_value("R-cell-normalized", rate / volume);
                face_value("R-cell-reference", f.cells[cell].residual[2] / volume);
            }
            for (Index j = 0; j < points.size(); ++j)
            {
                const auto p{points[j].point};
                const auto q{tube ? tube->radial_derivative(p.x)
                                  : physical::dot(exact(f.grid, p).sample.temperature_gradient, n)};
                const auto region{j == 0 ? "q0" : "q1"};
                table.row("point", face, region, "x", points[j].weight, p.x);
                table.row("point", face, region, "r", points[j].weight, p.y);
                table.row("point", face, region, "historical-normal", points[j].weight, g.at(j));
                table.row("point", face, region, "reference-normal", points[j].weight, q);
            }
        }
        require(std::abs(rate_sum + heat_sum) < 3e-14L, "Wall identity fixture energy balance.");
        table.row("balance", 0, "domain", "energy", 1, rate_sum + heat_sum);
    }
}

void wall_identity()
{
    std::cout << "family,N,input,location,entity,region,quantity,weight,value\n";
    for (const auto &grid : {grids.front(), grids.at(4)})
    {
        Fixture f{grid, 8};
        wall_identity_case(f, 8);
        wall_impulses(f, 8);
    }
    Fixture fine{grids.at(4), 32};
    wall_identity_case(fine, 32);
    constexpr Grid stretched{"tube-trace-stretched", EulerTubeCells::Quad, 0, 1.7};
    Fixture f{stretched, 8};
    wall_identity_case(f, 8, TubeTrace{2});
    constexpr Grid higher{"tube-quartic-stretched", EulerTubeCells::Quad, 0, 1.7};
    Fixture g{higher, 8};
    wall_identity_case(g, 8, TubeTrace{4});
}

void wall_thermal_geometry()
{
    std::cout << "family,N,input,location,entity,region,quantity,weight,value\n";
    constexpr Index n{6};
    Fixture f{grids.at(4), n};
    wall_identity_case(f, n);
    wall_impulses(f, n);
}

enum class FluxPart : std::uint8_t
{
    RingRing,
    RingCross,
    RingEnd,
    Band,
    Transition,
    Halo,
    Other,
    Wall,
    Hoop,
    Count
};

constexpr unsigned bit(const FluxPart part)
{
    return 1U << static_cast<unsigned>(part);
}

struct LedgerReplacement
{
    std::string_view name;
    unsigned parts{};
};

constexpr auto near_axis_faces{bit(FluxPart::RingRing) | bit(FluxPart::RingCross) | bit(FluxPart::RingEnd)};
constexpr auto exact_parts{bit(FluxPart::Count) - 1};
constexpr std::array axis_replacements{
    LedgerReplacement{"historical", 0},
    LedgerReplacement{"exact-hoop", bit(FluxPart::Hoop)},
    LedgerReplacement{"exact-ring-ring", bit(FluxPart::RingRing)},
    LedgerReplacement{"exact-ring-cross", bit(FluxPart::RingCross)},
    LedgerReplacement{"exact-ring-end", bit(FluxPart::RingEnd)},
    LedgerReplacement{"exact-ring-faces", near_axis_faces},
    LedgerReplacement{"exact-ring-plus-hoop", near_axis_faces | bit(FluxPart::Hoop)},
    LedgerReplacement{"exact-band-plus-hoop", near_axis_faces | bit(FluxPart::Band) | bit(FluxPart::Hoop)},
    LedgerReplacement{"exact-all", exact_parts},
};
constexpr std::array hybrid_replacements{
    LedgerReplacement{"historical", 0},
    LedgerReplacement{"exact-transition", bit(FluxPart::Transition)},
    LedgerReplacement{"exact-interface-halo", bit(FluxPart::Halo)},
    LedgerReplacement{"exact-other-internal", bit(FluxPart::Other)},
    LedgerReplacement{"exact-walls", bit(FluxPart::Wall)},
    LedgerReplacement{"exact-all-internal", bit(FluxPart::Transition) | bit(FluxPart::Halo) | bit(FluxPart::Other)},
    LedgerReplacement{"exact-all", exact_parts},
};

FluxPart classify_flux(const Fixture &f, const Index face, const bool axis_study)
{
    const auto adj{f.mesh.face_adjacencies()[face]};
    const auto owner{adj.owner};
    const auto &centers{f.gradients.geometry().volume_centers()};
    if (adj.is_boundary())
    {
        if (axis_study && f.axis[owner])
            return FluxPart::RingEnd;
        if (axis_study && centers[owner].y < .125)
            return FluxPart::Band;
        return FluxPart::Wall;
    }
    const auto neighbor{adj.neighbor};
    if (axis_study)
    {
        if (f.axis[owner] && f.axis[neighbor])
            return FluxPart::RingRing;
        if (f.axis[owner] || f.axis[neighbor])
            return FluxPart::RingCross;
        if (std::min(centers[owner].y, centers[neighbor].y) < .125)
            return FluxPart::Band;
    }
    else
    {
        if (f.mesh.cell_types()[owner] != f.mesh.cell_types()[neighbor])
            return FluxPart::Transition;
        if (f.mixed[owner] || f.mixed[neighbor])
            return FluxPart::Halo;
    }
    return FluxPart::Other;
}

void check_axis_trace(const Fixture &f, const std::span<const PhysicalPrimitives> means)
{
    std::vector<PhysicalGradientPolynomial> fit(means.size());
    f.gradients.fit_into(means, fit);
    for (Index face = 0; face < f.mesh.face_count(); ++face)
    {
        const auto adj{f.mesh.face_adjacencies()[face]};
        if (!adj.is_boundary() || f.mesh.face_boundary_ids()[face] != 0)
            continue;
        const auto p{f.mesh.face_centers()[face]};
        const auto exact_axis{exact(f.grid, p).sample};
        const auto discrete_axis{f.gradients.sample_cell(adj.owner, p, fit[adj.owner])};
        const auto plus{exact(f.grid, {p.x, .03125}).sample}, minus{exact(f.grid, {p.x, -.03125}).sample};
        require(p.y == 0 && exact_axis.value.radial_velocity == 0 && discrete_axis.value.radial_velocity == 0 &&
                    exact_axis.temperature_gradient.y == 0 && discrete_axis.temperature_gradient.y == 0 &&
                    exact_axis.velocity_gradient.axial.y == 0 && discrete_axis.velocity_gradient.axial.y == 0 &&
                    exact_axis.velocity_gradient.radial_velocity_over_radius == exact_axis.velocity_gradient.radial.y &&
                    discrete_axis.velocity_gradient.radial_velocity_over_radius ==
                        discrete_axis.velocity_gradient.radial.y &&
                    plus.value.temperature == minus.value.temperature &&
                    plus.value.axial_velocity == minus.value.axial_velocity &&
                    plus.value.radial_velocity == -minus.value.radial_velocity &&
                    f.op.quadrature().face_points(face).empty() && f.faces[face] == ViscousNormalFlux{} &&
                    f.op.face_fluxes()[face] == ViscousNormalFlux{},
                "Axis trace, parity, hoop limit or zero measure failed.");
    }
}

void local_ledger(Fixture &f, const Index divisions, const bool axis_study, const bool historical)
{
    std::vector<PhysicalPrimitives> means(f.cells.size());
    if (historical)
        decode_physical_primitives(f.conservative, f.gas, means);
    else
        for (Index cell = 0; cell < means.size(); ++cell)
            means[cell] = f.cells[cell].mean;
    f.op.assemble_primitives(means, {});
    if (axis_study)
        check_axis_trace(f, means);

    constexpr auto count{static_cast<std::size_t>(FluxPart::Count)};
    using LocalRate = std::array<long double, 2>;
    std::vector<std::array<LocalRate, count>> changes(f.cells.size());
    std::array<LocalRate, count> boundary{};
    for (Index face = 0; face < f.mesh.face_count(); ++face)
    {
        const auto adj{f.mesh.face_adjacencies()[face]};
        const auto part{static_cast<std::size_t>(classify_flux(f, face, axis_study))};
        const auto ref{outward_viscous(f.faces[face])}, observed{outward_viscous(f.op.face_fluxes()[face])};
        for (Index k = 0; k < LocalRate{}.size(); ++k)
        {
            const long double delta{static_cast<long double>(ref.at(k + 1)) - observed.at(k + 1)};
            changes[adj.owner].at(part).at(k) += delta;
            if (adj.is_boundary())
                boundary.at(part).at(k) += delta;
            else
                changes[adj.neighbor].at(part).at(k) -= delta;
        }
    }
    const auto h{static_cast<std::size_t>(FluxPart::Hoop)};
    for (Index cell = 0; cell < f.cells.size(); ++cell)
    {
        const auto source{static_cast<long double>(f.cells[cell].hoop) - f.op.hoop_sources()[cell]};
        changes[cell].at(h)[0] = source;
        boundary.at(h)[0] += source;
    }

    std::array<LocalRate, count> accumulated{};
    const auto modes{axis_study ? std::span<const LedgerReplacement>{axis_replacements}
                                : std::span<const LedgerReplacement>{hybrid_replacements}};
    const WallTable table{f.grid.name, historical ? "H" : "M", divisions};
    long double witness_error{};
    for (Index cell = 0; cell < f.cells.size(); ++cell)
    {
        const auto &truth{f.cells[cell]};
        require(truth.volume_error < 2e-14 && truth.split_rate_difference < 3e-13,
                "The local reference and revolved volume must agree after independent subdivision.");
        const auto volume{f.geometry.cell_volumes()[cell]};
        const auto observed{components(f.op.residual().state(cell))};
        const auto zones{f.cell_regions(cell)};
        for (Index k = 0; k < LocalRate{}.size(); ++k)
        {
            for (std::size_t j = 0; j < count; ++j)
                accumulated.at(j).at(k) += changes[cell].at(j).at(k);
            for (const auto [label, parts] : modes)
            {
                long double error{static_cast<long double>(observed.at(k + 1)) - truth.residual.at(k + 1)};
                for (std::size_t j = 0; j < count; ++j)
                    if ((parts & (1U << j)) != 0)
                        error += changes[cell].at(j).at(k);
                if (parts == exact_parts)
                    witness_error = std::max(witness_error, std::abs(error / volume));
                for (const auto region : zones)
                    if (region == "axis-layer" || region == "fixed-axis-band" || region == "interface-layer" ||
                        region == "core" || region == "wall-layer" || region == "corner")
                        table.row(k == 0 ? "radial" : "energy", cell, region, label, volume, error / volume);
            }
        }
        const auto center{f.gradients.geometry().volume_centers()[cell]};
        table.row("cell", cell, "geometry", "x", volume, center.x);
        table.row("cell", cell, "geometry", "r", volume, center.y);
    }
    require(witness_error < 3e-10L, "Analytical faces and source do not close against the independent cell rates.");
    constexpr std::array labels{"ring-ring",      "ring-cross",     "ring-end",   "band", "transition",
                                "interface-halo", "other-internal", "other-wall", "hoop"};
    for (std::size_t j = 0; j < count; ++j)
        for (Index k = 0; k < LocalRate{}.size(); ++k)
        {
            const auto defect{accumulated.at(j).at(k) - boundary.at(j).at(k)};
            require(std::abs(defect) < 3e-14, "Shared internal flux replacements must cancel over the domain.");
            table.row(k == 0 ? "radial-balance" : "energy-balance", j, "domain", labels.at(j), 1, defect);
        }
}

void exit_regions()
{
    std::cout << "family,N,input,location,entity,region,quantity,weight,value\n";
    constexpr Grid deformed_quad{"annulus-quad-skew", EulerTubeCells::Quad, .16, 0, .14, true};
    for (const auto &grid : {grids.at(1), grids.at(3), grids.at(2), grids.at(6), grids.at(7), deformed_quad})
        for (const Index n : {8, 16, 32})
        {
            Fixture f{grid, n};
            const bool axis_study{grid.topology == EulerTubeCells::Triangle};
            for (const bool historical : {false, true})
                local_ledger(f, n, axis_study, historical);
        }
}

void study()
{
    std::cout << "family,N,method,location,region,quantity,count,weight,L2,Linf\n";
    for (const auto &grid : grids)
        for (const Index n : {8, 16, 32})
        {
            Fixture f{grid, n};
            compare_references(f, n);
            AxisymmetricViscousOperator analytical{f.geometry, f.transport, std::nullopt, {}, policy};
            analytical.assemble_exact(f.exact_faces, f.exact_sources);
            measure(f, analytical, n, "G");
            Inputs inputs{f};
            for (const auto method : {Method::Historical, Method::Moments})
            {
                const auto values{inputs.fill(method, f.conservative)};
                f.op.assemble_primitives(values, {});
                measure(f, f.op, n, primitive_mean::name(method), values, analytical.face_fluxes());
            }
            std::vector<PhysicalPrimitives> exact_means;
            exact_means.reserve(f.cells.size());
            for (const auto &cell : f.cells)
                exact_means.push_back(cell.mean);
            f.op.assemble_primitives(exact_means, {});
            measure(f, f.op, n, "M", exact_means, analytical.face_fluxes());
            if (grid.name == "annulus-quad" || grid.name == "annulus-hybrid-skew" || grid.name == "tube-tri-stretched")
                substitute(f, n, ReferenceSubstitution::Walls);
            if (grid.topology == EulerTubeCells::AxialHybrid)
                substitute(f, n, ReferenceSubstitution::Interface);
            if (grid.name == "tube-tri-stretched")
                substitute(f, n, ReferenceSubstitution::Hoop);
        }
}

void geometry()
{
    std::cout << "family,N,cells,tri,quad,faces,interfaces,h_meridional,h_min,h_max,max_aspect,max_angle_deg,"
                 "rms_angle_deg,max_wall_chord_deviation,curvature,stretch,skew,min_WLS_rcond\n";
    for (const auto &grid : grids)
        for (const Index n : {8, 16, 32})
        {
            const auto mesh{build(grid, n)};
            const AxisymmetricGeometry metric{mesh};
            const AxisymmetricPhysicalGradients fit{metric, grid.annulus ? PhysicalGradientBasis::Affine
                                                                         : PhysicalGradientBasis::AxisParity};
            double area{}, min_h{1}, max_h{}, max_aspect{}, min_condition{1};
            const auto offsets{mesh.cell_node_offsets()};
            Index triangles{};
            for (Index cell = 0; cell < mesh.cell_count(); ++cell)
            {
                const double a{mesh.cell_areas()[cell]};
                area += a;
                min_h = std::min(min_h, std::sqrt(a));
                max_h = std::max(max_h, std::sqrt(a));
                triangles += mesh.cell_types()[cell] == CellType::Triangle;
                const auto m{fit.metrics()[cell]};
                min_condition = std::min(min_condition, m.reciprocal_condition);
                if (!grid.annulus)
                    min_condition = std::min(min_condition, m.odd_reciprocal_condition);
                for (const auto face : mesh.cell_faces().subspan(offsets[cell], offsets[cell + 1] - offsets[cell]))
                {
                    const auto ds{mesh.face_lengths()[face]};
                    max_aspect = std::max(max_aspect, ds * ds / a);
                }
            }
            double max_angle{}, angle_square{}, face_area{}, chord{};
            Index interfaces{};
            for (Index face = 0; face < mesh.face_count(); ++face)
            {
                const auto a{mesh.face_adjacencies()[face]};
                if (a.is_boundary())
                {
                    const auto boundary{mesh.face_boundary_ids()[face]};
                    if (boundary < 2)
                    {
                        const auto m{mesh.face_centers()[face]};
                        chord = std::max(chord, std::abs(m.y - wall_radius(grid, m.x, boundary == 1)));
                    }
                    continue;
                }
                interfaces += mesh.cell_types()[a.owner] != mesh.cell_types()[a.neighbor];
                const auto p{fit.geometry().volume_centers()[a.owner]}, q{fit.geometry().volume_centers()[a.neighbor]};
                const Vector2 d{q.x - p.x, q.y - p.y};
                const auto a_f{length(metric.face_area_vectors()[face])};
                const double cosine{std::abs(physical::dot(physical::normal(mesh, face), d)) / length(d)};
                const double theta{std::acos(std::min(cosine, 1.0)) * 180 / pi};
                max_angle = std::max(max_angle, theta);
                angle_square += a_f * theta * theta;
                face_area += a_f;
            }
            std::cout << grid.name << ',' << n << ',' << mesh.cell_count() << ',' << triangles << ','
                      << mesh.cell_count() - triangles << ',' << mesh.face_count() << ',' << interfaces << ','
                      << std::sqrt(area / static_cast<double>(mesh.cell_count())) << ',' << min_h << ',' << max_h << ','
                      << max_aspect << ',' << max_angle << ',' << std::sqrt(angle_square / face_area) << ',' << chord
                      << ',' << grid.curvature << ',' << grid.stretch << ',' << grid.skew << ',' << min_condition
                      << '\n';
        }
}

Rate boundary_rate(const Fixture &f)
{
    auto q{outward_viscous(f.op.boundary_flux())};
    const auto hoop{f.op.hoop_sources()};
    q[1] += std::accumulate(hoop.begin(), hoop.end(), 0.0);
    for (const auto &cell : f.cells)
        for (Index k = 0; k < q.size(); ++k)
            q.at(k) -= cell.residual.at(k);
    return q;
}

struct Evolution
{
    ConservativeField field;
    Index steps{};
    double time{};
    Rate closure{};
    std::string_view status{"complete"};
};

Evolution march(Fixture &f, const Method method, const double end, const Index steps)
{
    Inputs inputs{f};
    Evolution run{f.conservative};
    ConservativeField stage(f.mesh.cell_count()), candidate(f.mesh.cell_count());
    std::vector<Rate> first(f.mesh.cell_count());
    const double dt{end / static_cast<double>(steps)};
    const auto assemble = [&](const ConservativeField &u) { f.op.assemble_primitives(inputs.fill(method, u), {}); };
    const auto proposal = [&](ConservativeField &out, const bool combine) {
        for (Index cell = 0; cell < run.field.size(); ++cell)
        {
            auto u{run.field.state(cell)};
            auto direction{components(f.op.residual().state(cell))};
            const auto exact_rate{f.cells[cell].residual};
            for (Index k = 0; k < direction.size(); ++k)
            {
                direction.at(k) -= exact_rate.at(k);
                if (combine)
                    direction.at(k) = (first[cell].at(k) + direction.at(k)) / 2;
                else
                    first[cell].at(k) = direction.at(k);
            }
            const double scale{dt / f.geometry.cell_volumes()[cell]};
            u.momentum_x += scale * direction[0];
            u.momentum_r += scale * direction[1];
            u.total_energy_density += scale * direction[2];
            out.set_state(cell, u);
        }
    };
    std::array<long double, 3> integrated{};
    try
    {
        assemble(run.field);
        for (; run.steps < steps; ++run.steps)
        {
            const auto b0{boundary_rate(f)};
            proposal(stage, false);
            assemble(stage);
            const auto b1{boundary_rate(f)};
            proposal(candidate, true);
            assemble(candidate);
            for (Index cell = 0; cell < candidate.size(); ++cell)
                run.field.set_state(cell, candidate.state(cell));
            for (Index k = 0; k < integrated.size(); ++k)
                integrated.at(k) += static_cast<long double>(dt) * (b0.at(k) + b1.at(k)) / 2;
            run.time = static_cast<double>(run.steps + 1) * dt;
        }
    }
    catch (const ViscousTemperatureError &)
    {
        run.status = "trace-rejected";
    }
    catch (const EulerStateAdmissibilityError &)
    {
        run.status = "state-rejected";
    }
    std::array<long double, 3> change{};
    for (Index cell = 0; cell < run.field.size(); ++cell)
    {
        const auto initial{components(f.conservative.state(cell))}, last{components(run.field.state(cell))};
        for (Index k = 0; k < change.size(); ++k)
            change.at(k) += static_cast<long double>(f.geometry.cell_volumes()[cell]) * (last.at(k) - initial.at(k));
        require(run.field.density()[cell] == f.conservative.density()[cell], "Viscous-only evolution changed density.");
    }
    for (Index k = 0; k < change.size(); ++k)
        run.closure.at(k) = static_cast<double>(change.at(k) - integrated.at(k));
    require(std::ranges::all_of(run.closure, [](const double q) { return std::abs(q) < 2e-12; }),
            "The accepted-state viscous trajectory violates its balance.");
    return run;
}

void trajectory_errors(const Fixture &f, const Evolution &a, const ConservativeField &b, const Index n,
                       const std::string_view label, const Index steps)
{
    Measures norms;
    double min_temperature{std::numeric_limits<double>::infinity()}, max_temperature{};
    for (Index cell = 0; cell < a.field.size(); ++cell)
    {
        const auto u{components(a.field.state(cell))}, v{components(b.state(cell))};
        const auto q{primitive_mean::decode(f.gas, a.field.state(cell))},
            p{primitive_mean::decode(f.gas, b.state(cell))};
        min_temperature = std::min(min_temperature, q.temperature);
        max_temperature = std::max(max_temperature, q.temperature);
        const auto zones{f.cell_regions(cell)};
        const auto vol{f.geometry.cell_volumes()[cell]};
        norms.add("trajectory", zones, "temperature", q.temperature - p.temperature, vol);
        norms.add("trajectory", zones, "energy", u[2] - v[2], vol);
        norms.add("trajectory", zones, "momentum", std::hypot(u[0] - v[0], u[1] - v[1]), vol);
    }
    for (const auto &[key, norm] : norms.values)
    {
        const auto &[location, region, field]{key};
        const double balance{std::max({std::abs(a.closure[0]), std::abs(a.closure[1]), std::abs(a.closure[2])})};
        std::cout << f.grid.name << ',' << n << ',' << label << ',' << region << ',' << field << ',' << steps << ','
                  << a.steps << ',' << (a.status == "complete" ? 0 : 1) << ',' << a.status << ',' << a.time << ','
                  << std::sqrt(norm.square / norm.weight) << ',' << norm.maximum << ',' << min_temperature << ','
                  << max_temperature << ',' << balance << '\n';
    }
}

void trajectories()
{
    std::cout
        << "family,N,comparison,region,quantity,requested,steps,rejections,status,time,L2,Linf,Tmin,Tmax,balance\n";
    constexpr Index n{16};
    constexpr double end{.0002};
    for (const auto &grid : grids)
    {
        if (grid.name != "annulus-quad" && grid.name != "tube-tri-stretched" && grid.name != "annulus-hybrid-skew")
            continue;
        Fixture f{grid, n};
        const Index steps{grid.name == "tube-tri-stretched" ? 16U : 8U};
        const auto h0{march(f, Method::Historical, end, steps)}, h1{march(f, Method::Historical, end, 2 * steps)};
        const auto a0{march(f, Method::Moments, end, steps)}, a1{march(f, Method::Moments, end, 2 * steps)};
        trajectory_errors(f, h1, f.conservative, n, "H-exact", 2 * steps);
        trajectory_errors(f, a1, f.conservative, n, "A-exact", 2 * steps);
        if (h0.steps == steps && h1.steps == 2 * steps)
            trajectory_errors(f, h1, h0.field, n, "H-step", 2 * steps);
        if (a0.steps == steps && a1.steps == 2 * steps)
            trajectory_errors(f, a1, a0.field, n, "A-step", 2 * steps);
        if (a1.steps == 2 * steps && h1.steps == 2 * steps)
            trajectory_errors(f, a1, h1.field, n, "A-H", 2 * steps);
    }
}

void costs()
{
    constexpr Index n{32};
    constexpr Index repetitions{20};
    const auto &grid{grids.back()};
    Fixture f{grid, n};
    Inputs inputs{f};
    for (const auto method : {Method::Historical, Method::Moments})
        f.op.assemble_primitives(inputs.fill(method, f.conservative), {});
    std::cout << "batch,method,cells,faces,ms_per_call,observable\n";
    for (Index k = 0; k < 9; ++k)
        for (const auto method : k % 2 == 0 ? std::array{Method::Historical, Method::Moments}
                                            : std::array{Method::Moments, Method::Historical})
        {
            double observable{};
            const auto start{Clock::now()};
            for (Index j = 0; j < repetitions; ++j)
            {
                f.op.assemble_primitives(inputs.fill(method, f.conservative), {});
                observable += f.op.boundary_flux().heat_out;
            }
            const auto elapsed{std::chrono::duration<double, std::milli>(Clock::now() - start).count()};
            std::cout << k << ',' << primitive_mean::name(method) << ',' << f.mesh.cell_count() << ','
                      << f.mesh.face_count() << ',' << elapsed / repetitions << ',' << observable << '\n';
        }
}

void symbolic_samples()
{
    std::cout << "x,r,rho,u,v,T,ux,ur,vx,vr,hoop,Tx,Tr,visc_x,visc_r,visc_E\n";
    for (const auto x : {.13, .32, .59, .81})
        for (const auto r : {.31, .45, .78, 1.19})
        {
            const auto q{curved({x, r}, .16)};
            const auto &s{q.sample};
            const auto &d{s.velocity_gradient};
            const auto y{viscous::viscous_rate(q, viscosity, conductivity)};
            std::cout << x << ',' << r << ',' << q.density << ',' << s.value.axial_velocity << ','
                      << s.value.radial_velocity << ',' << s.value.temperature << ',' << d.axial.x << ',' << d.axial.y
                      << ',' << d.radial.x << ',' << d.radial.y << ',' << d.radial_velocity_over_radius << ','
                      << s.temperature_gradient.x << ',' << s.temperature_gradient.y << ',' << y.momentum_x << ','
                      << y.momentum_r << ',' << y.total_energy_density << '\n';
        }
}

void controls()
{
    for (const auto &grid : {grids.front(), grids.back()})
    {
        constexpr Index n{6};
        Fixture f{grid, n};
        compare_references(f, n);
        for (const auto &cell : f.cells)
            require(cell.split_mean_difference < 3e-13 && cell.split_rate_difference < 3e-13 &&
                        cell.volume_error < 2e-14,
                    "Independent quadrature subdivision or revolved volume mismatch.");
        Inputs inputs{f};
        for (const auto method : {Method::Historical, Method::Moments})
        {
            const auto input{inputs.fill(method, f.conservative)};
            f.op.assemble_primitives(input, {});
            measure(f, f.op, n, primitive_mean::name(method), input);
            require(std::abs(f.op.boundary_flux().heat_out) > 1e-4, "Manufactured walls need a resolvable heat flux.");
            if (method == Method::Historical)
            {
                const auto rates{f.op.residual()};
                const auto faces{f.op.face_fluxes()};
                const std::vector<ViscousNormalFlux> fitted(faces.begin(), faces.end());
                f.op.assemble_conservative(f.conservative, f.gas, {});
                require(std::ranges::equal(fitted, f.op.face_fluxes()),
                        "Historical face flux differs from production.");
                for (Index cell = 0; cell < rates.size(); ++cell)
                    require(components(rates.state(cell)) == components(f.op.residual().state(cell)),
                            "Historical cell rate differs from production.");
            }
        }
    }
}
} // namespace

int main(const int argc, char **argv)
try
{
    std::cout << std::setprecision(16);
    const std::string_view command{argc == 2 ? argv[1] : ""};
    if (command == "study")
        study();
    else if (command == "exit-regions")
        exit_regions();
    else if (command == "wall-thermal-geometry")
        wall_thermal_geometry();
    else if (command == "wall-identity")
        wall_identity();
    else if (command == "wall-plateau")
        wall_plateau();
    else if (command == "geometry")
        geometry();
    else if (command == "time")
        trajectories();
    else if (command == "costs")
        costs();
    else if (command == "symbolic-samples")
        symbolic_samples();
    else if (command == "controls")
        controls();
    else
        throw std::invalid_argument(
            "Select controls, study, wall-plateau, wall-identity, wall-thermal-geometry, exit-regions, geometry, "
            "time, costs or symbolic-samples.");
}
catch (const std::exception &error)
{
    std::cerr << "Viscous spatial study: " << error.what() << '\n';
    return 1;
}
