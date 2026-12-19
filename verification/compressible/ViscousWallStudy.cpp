#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"
#include "support/PrimitiveMeanReconstruction.hpp"
#include "support/ViscousWallCases.hpp"

#include <algorithm>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>

namespace
{
using namespace cfd;
using namespace cfd::verification;
using namespace cfd::verification::wall;

struct Norm
{
    double one{}, two{}, inf{}, weight{};

    void add(const double difference, const double w)
    {
        const auto magnitude{std::abs(difference)};
        one += w * magnitude;
        two += w * magnitude * magnitude;
        inf = std::max(inf, magnitude);
        weight += w;
    }
};

struct Run
{
    std::string_view family;
    Index n;
    Profile profile;
    bool tube, variable_density;
    double stretch{};
};

enum class Region : std::uint8_t
{
    Whole,
    Interior,
    FirstRing,
    Wall,
    Corner
};

Region region(const Mesh &mesh, const Index c)
{
    const auto offsets{mesh.cell_node_offsets()};
    const auto start{offsets[c]}, length{offsets[c + 1] - start};
    Index boundary_count{};
    for (const auto f : mesh.cell_faces().subspan(start, length))
        boundary_count += mesh.face_adjacencies()[f].is_boundary();
    if (boundary_count >= 2)
        return Region::Corner;
    for (const auto node : mesh.cell_nodes().subspan(start, length))
        if (mesh.nodes()[node].y == 0)
            return Region::FirstRing;
    return boundary_count == 0 ? Region::Interior : Region::Wall;
}

void emit(const Run run, const std::string_view mode, const std::string_view data, const std::string_view where,
          const std::string_view quantity, const Norm &norm)
{
    if (norm.weight > 0)
        std::cout << run.family << ',' << run.n << ',' << mode << ',' << data << ',' << where << ',' << quantity << ','
                  << norm.one / norm.weight << ',' << std::sqrt(norm.two / norm.weight) << ',' << norm.inf << '\n';
}

struct CaseData
{
    Run run;
    Mesh mesh;
    AxisymmetricGeometry geometry;
    double mu;
    std::array<ViscousWallPatch, 4> laws;
    std::vector<PhysicalBoundaryRow> rows;
    AxisymmetricViscousOperator exact;
    Data data;
    std::vector<PhysicalPrimitives> decoded;
    std::vector<std::array<double, 8>> reference;

    explicit CaseData(Run setup)
        : run(setup),
          mesh(physical::make_mesh(run.n, {EulerTubeCells::Quad, run.tube ? 0 : inner_annulus, 0, run.stretch})),
          geometry(mesh), mu(run.profile == Profile::Manufactured ? viscosity : 0),
          laws(patches(run.profile, run.tube)), rows(physical::boundary_rows(geometry, PhysicalBoundaryRow::Value)),
          exact(geometry, {mu, conductivity}), data(geometry, exact, run.profile, run.tube, run.variable_density),
          decoded(mesh.cell_count()), reference(mesh.cell_count())
    {
        decode_physical_primitives(data.conservative, {1.5, 1}, decoded);
        for (Index c = 0; c < mesh.cell_count(); ++c)
        {
            const auto v{integrate_axisymmetric_cell<8>(mesh, c, [&](long double x, long double r) {
                             const auto f{local({static_cast<double>(x), static_cast<double>(r)})};
                             const auto g{viscous::viscous_rate(f, mu, conductivity)}, e{viscous::convective_rate(f)};
                             return std::array<long double, 8>{0,
                                                               g.momentum_x,
                                                               g.momentum_r,
                                                               g.total_energy_density,
                                                               e.density,
                                                               e.momentum_x + g.momentum_x,
                                                               e.momentum_r + g.momentum_r,
                                                               e.total_energy_density + g.total_energy_density};
                         }).volume_average()};
            for (Index j = 0; j < v.size(); ++j)
                reference[c].at(j) = static_cast<double>(v.at(j));
        }
    }

    [[nodiscard]] viscous::Field local(const Point2 p) const
    {
        return field(p, run.profile, run.tube, run.variable_density);
    }

    [[nodiscard]] PhysicalGradientBasis basis() const noexcept
    {
        return run.tube ? PhysicalGradientBasis::AxisParity : PhysicalGradientBasis::Affine;
    }
};

void rate_errors(const CaseData &c, const ConservativeField &computed, const std::string_view mode,
                 const std::string_view data, const bool coupled = false)
{
    constexpr std::array positions{"all", "interior", "first-ring", "wall", "corner"};
    constexpr std::array fields{"mass", "axial", "radial", "energy"};
    constexpr std::array integrated_fields{"mass-integrated", "axial-integrated", "radial-integrated",
                                           "energy-integrated"};
    std::array<std::array<Norm, 8>, 5> norms{};
    for (Index j = 0; j < c.mesh.cell_count(); ++j)
    {
        const auto v{computed.state(j)};
        const std::array values{v.density, v.momentum_x, v.momentum_r, v.total_energy_density};
        const double volume{c.geometry.cell_volumes()[j]};
        for (const auto r : {Index{}, static_cast<Index>(region(c.mesh, j))})
            for (Index k = 0; k < values.size(); ++k)
            {
                const auto error{values.at(k) / volume - c.reference[j].at(k + (coupled ? 4 : 0))};
                norms.at(r).at(k).add(error, volume);
                norms.at(r).at(k + 4).add(error * volume, volume);
            }
    }
    for (Index r = 0; r < positions.size(); ++r)
        for (Index k = 0; k < fields.size(); ++k)
        {
            emit(c.run, mode, data, positions.at(r), fields.at(k), norms.at(r).at(k));
            emit(c.run, mode, data, positions.at(r), integrated_fields.at(k), norms.at(r).at(k + 4));
        }
}

/// Independent degree-17 line integration and reference stress/flux columns.
ViscousNormalFlux reference_face(const CaseData &c, const Index f)
{
    const auto ids{c.mesh.faces()[f].node_ids};
    const auto p{c.mesh.nodes()[ids[0]]}, q{c.mesh.nodes()[ids[1]]};
    const auto n{physical::normal(c.mesh, f)};
    ViscousNormalFlux total{};
    for (Index j = 0; j < axisymmetric_quadrature::nodes.size(); ++j)
    {
        const auto t{static_cast<double>((1 + axisymmetric_quadrature::nodes.at(j)) / 2)};
        const Point2 point{std::lerp(p.x, q.x, t), std::lerp(p.y, q.y, t)};
        const auto s{c.local(point).sample};
        const auto g{s.velocity_gradient};
        const double div{g.axial.x + g.radial.y + g.radial_velocity_over_radius};
        const double shear{c.mu * (g.axial.y + g.radial.x)};
        const double tx{2 * c.mu * (g.axial.x - div / 3) * n.x + shear * n.y};
        const double tr{shear * n.x + 2 * c.mu * (g.radial.y - div / 3) * n.y};
        const auto w{static_cast<double>(axisymmetric_quadrature::weights.at(j)) * std::numbers::pi * point.y *
                     c.mesh.face_lengths()[f]};
        total.traction.x += tx * w;
        total.traction.y += tr * w;
        total.work += (s.value.axial_velocity * tx + s.value.radial_velocity * tr) * w;
        total.heat_out -= conductivity * physical::dot(s.temperature_gradient, n) * w;
    }
    return total;
}

void face_errors(const CaseData &c, const AxisymmetricViscousOperator &op, const std::string_view mode,
                 const std::string_view data, const std::span<const PhysicalPrimitives> means,
                 const AxisymmetricViscousWalls *wall, const bool use_rows)
{
    const AxisymmetricPhysicalGradients gradients(c.geometry, c.basis(), PhysicalGradientWeight::InverseDistance,
                                                  use_rows ? std::span<const PhysicalBoundaryRow>{c.rows}
                                                           : std::span<const PhysicalBoundaryRow>{});
    std::vector<PhysicalGradientPolynomial> polynomials(means.size());
    if (!means.empty())
        gradients.fit_into(means, polynomials,
                           use_rows ? std::span<const PhysicalPrimitives>{c.data.rows}
                                    : std::span<const PhysicalPrimitives>{});
    std::array<Norm, 10> norms{};
    for (Index f = 0; f < c.mesh.face_count(); ++f)
    {
        const auto adj{c.mesh.face_adjacencies()[f]};
        const auto points{op.quadrature().face_points(f)};
        if (points.empty())
            continue;
        const double area{std::hypot(c.geometry.face_area_vectors()[f].x, c.geometry.face_area_vectors()[f].y)};
        const auto actual{op.face_fluxes()[f]}, expected{reference_face(c, f)};
        const double heat{(actual.heat_out - expected.heat_out) / area};
        if (!adj.is_boundary())
        {
            norms[0].add(heat, area);
            continue;
        }
        norms[1].add(heat, area);
        norms[2].add(
            std::hypot(actual.traction.x - expected.traction.x, actual.traction.y - expected.traction.y) / area, area);
        norms[3].add(actual.work - expected.work, area);
        norms[4].add(heat, area);
        if (c.mesh.face_boundary_ids()[f] <= 1)
            norms[5].add(heat, area);
        if (means.empty())
            continue;
        const auto n{physical::normal(c.mesh, f)};
        const Vector2 t{-n.y, n.x};
        for (Index p = 0; p < points.size(); ++p)
        {
            const auto [point, w]{points[p]};
            const auto exact{c.local(point).sample};
            auto value{gradients.sample_cell(adj.owner, point, polynomials[adj.owner])};
            if (wall)
                value = wall->sample(f, p, means, value);
            const Vector2 delta{value.temperature_gradient.x - exact.temperature_gradient.x,
                                value.temperature_gradient.y - exact.temperature_gradient.y};
            const Vector2 u{value.velocity_gradient.axial.x - exact.velocity_gradient.axial.x,
                            value.velocity_gradient.axial.y - exact.velocity_gradient.axial.y};
            const Vector2 v{value.velocity_gradient.radial.x - exact.velocity_gradient.radial.x,
                            value.velocity_gradient.radial.y - exact.velocity_gradient.radial.y};
            norms[6].add(physical::dot(n, delta), w);
            norms[7].add(physical::dot(t, delta), w);
            norms[8].add(std::hypot(physical::dot(n, u), physical::dot(n, v)), w);
            norms[9].add(value.velocity_gradient.radial_velocity_over_radius -
                             exact.velocity_gradient.radial_velocity_over_radius,
                         w);
        }
    }
    emit(c.run, mode, data, "inner-faces", "heat", norms[0]);
    constexpr std::array names{"heat",
                               "traction",
                               "work-integrated",
                               "normal-heat-flux",
                               "radial-heat-flux",
                               "temperature-normal",
                               "temperature-tangent",
                               "velocity-normal",
                               "hoop-strain"};
    for (Index k = 0; k < names.size(); ++k)
        emit(c.run, mode, data, "solid-faces", names.at(k), norms.at(k + 1));
}

void errors(const CaseData &c, const AxisymmetricViscousOperator &op, const std::string_view mode,
            const std::string_view label, const std::span<const PhysicalPrimitives> means,
            const AxisymmetricViscousWalls *wall = nullptr, const bool rows = false)
{
    face_errors(c, op, mode, label, means, wall, rows);
    rate_errors(c, op.residual(), mode, label);
}

void frozen(const Run run)
{
    CaseData c(run);
    c.exact.assemble_exact(c.data.exact_faces, c.data.exact_sources);
    errors(c, c.exact, "exact", "exact", {});
    AxisymmetricViscousOperator wls(c.geometry, {c.mu, conductivity}, c.basis(), c.rows);
    AxisymmetricViscousOperator bare(c.geometry, {c.mu, conductivity}, c.basis());
    for (const auto mode : {WallNormalGradient::OneCell, WallNormalGradient::PolynomialMoments})
    {
        const ViscousWallConfiguration cfg{c.laws, mode};
        AxisymmetricViscousOperator op(c.geometry, {c.mu, conductivity}, cfg);
        const AxisymmetricViscousWalls wall(c.geometry, op.quadrature(), cfg);
        const std::string_view method{mode == WallNormalGradient::OneCell ? "one-cell" : "moments"};
        const auto measure = [&](std::string_view label, std::span<const PhysicalPrimitives> means) {
            op.assemble_primitives(means, {});
            errors(c, op, method, label, means, &wall);
            if (mode == WallNormalGradient::OneCell)
            {
                wls.assemble_primitives(means, c.data.boundary());
                errors(c, wls, "WLS-rows", label, means, nullptr, true);
                bare.assemble_primitives(means, {{}, c.data.traces});
                errors(c, bare, "WLS-interior", label, means);
            }
        };
        measure("means", c.data.means);
        measure("decoded", c.decoded);
        if (run.profile == Profile::Manufactured && mode == WallNormalGradient::PolynomialMoments)
        {
            measure("centers", c.data.centers);
            auto thermal_proxy{c.data.means}, velocity_proxy{c.decoded};
            for (Index j = 0; j < c.mesh.cell_count(); ++j)
            {
                thermal_proxy[j].temperature = c.decoded[j].temperature;
                velocity_proxy[j].temperature = c.data.means[j].temperature;
            }
            measure("only-decoded-T", thermal_proxy);
            measure("only-decoded-velocity", velocity_proxy);
            detail::AxisymmetricEulerSpatialOperator euler(c.mesh, {1.5, 1}, convective(run.tube),
                                                           detail::EulerSpatialMode::PolynomialParity);
            ConservativeField total(c.mesh.cell_count());
            detail::EulerSpatialAssemblyTrace trace(c.mesh.face_count(), c.mesh.cell_count());
            const auto &combined{assemble_frozen_compressible(euler, c.data.conservative, &op, &total, {}, &trace)};
            rate_errors(c, combined, "coupled", "decoded", true);
            long double energy{}, mass{}, axial{}, radial{}, hoop{};
            for (Index j = 0; j < c.mesh.cell_count(); ++j)
            {
                const auto r{combined.state(j)};
                energy += r.total_energy_density;
                mass += r.density;
                axial += r.momentum_x;
                radial += r.momentum_r;
                hoop += op.hoop_sources()[j];
            }
            const auto v{op.boundary_flux()};
            const auto e{euler.boundary_outflow()};
            const auto check = [&](const std::string_view name, const long double defect) {
                Norm norm;
                norm.add(static_cast<double>(defect), 1);
                emit(run, "coupled", "decoded", "balance", name, norm);
            };
            check("energy", energy + e.energy - v.work + v.heat_out);
            check("mass", mass + e.mass);
            check("axial", axial + e.momentum_x - v.traction.x);
            check("radial", radial + e.momentum_r - v.traction.y - hoop - euler.radial_source());
        }
    }
}

void mean_identity(const CaseData &c)
{
    constexpr std::array names{"density-weighted-u",        "density-weighted-v",         "temperature-density-part",
                               "temperature-variance-part", "temperature-total-identity", "point-center-temperature"};
    std::array<Norm, 6> ring{}, all{};
    for (Index j = 0; j < c.mesh.cell_count(); ++j)
    {
        const auto real{c.data.means[j]}, decoded{c.decoded[j]};
        const auto means{
            integrate_axisymmetric_cell<5>(c.mesh, j, [&](long double x, long double r) {
                const auto state{c.local({static_cast<double>(x), static_cast<double>(r)})};
                const auto q{state.sample.value};
                const long double rho{state.density};
                return std::array<long double, 5>{
                    rho, rho * (q.axial_velocity - real.axial_velocity),
                    rho * (q.radial_velocity - real.radial_velocity), rho * (q.temperature - real.temperature),
                    rho * ((q.axial_velocity - decoded.axial_velocity) * (q.axial_velocity - decoded.axial_velocity) +
                           (q.radial_velocity - decoded.radial_velocity) *
                               (q.radial_velocity - decoded.radial_velocity))};
            }).volume_average()};
        const auto weighted_t{means[3] / means[0]}, var{means[4] / (4 * means[0])};
        const std::array<long double, 6> terms{means[1] / means[0],
                                               means[2] / means[0],
                                               weighted_t,
                                               var,
                                               decoded.temperature - real.temperature - weighted_t - var,
                                               c.data.centers[j].temperature - real.temperature};
        const auto volume{c.geometry.cell_volumes()[j]};
        for (Index k = 0; k < terms.size(); ++k)
        {
            all.at(k).add(static_cast<double>(terms.at(k)), volume);
            if (region(c.mesh, j) == Region::FirstRing)
                ring.at(k).add(static_cast<double>(terms.at(k)), volume);
        }
    }
    for (Index k = 0; k < names.size(); ++k)
    {
        emit(c.run, "identity", "all", "all", names.at(k), all.at(k));
        emit(c.run, "identity", "all", "first-ring", names.at(k), ring.at(k));
    }
}

void primitive_fit_errors(const CaseData &c, const AxisymmetricViscousOperator &op, const std::string_view label,
                          const std::span<const PhysicalPrimitives> means)
{
    const AxisymmetricPhysicalGradients gradients(c.geometry, c.basis());
    std::vector<PhysicalGradientPolynomial> polynomials(means.size());
    gradients.fit_into(means, polynomials);
    constexpr std::array names{"mean-ux", "mean-ur", "mean-T", "point-T",
                               "grad-ux", "grad-ur", "grad-T", "hoop-strain"};
    constexpr std::array places{"all", "interior", "first-ring", "wall", "corner"};
    std::array<std::array<Norm, names.size()>, places.size()> cell_errors{};
    const auto distance = [](const Vector2 a, const Vector2 b) { return std::hypot(a.x - b.x, a.y - b.y); };
    for (Index cell = 0; cell < c.mesh.cell_count(); ++cell)
    {
        const auto center{gradients.geometry().volume_centers()[cell]};
        const auto q{gradients.sample_cell(cell, center, polynomials[cell])}, exact{c.local(center).sample};
        const auto w{means[cell]}, m{c.data.means[cell]};
        const auto u{q.velocity_gradient}, v{exact.velocity_gradient};
        const std::array errors{w.axial_velocity - m.axial_velocity,
                                w.radial_velocity - m.radial_velocity,
                                w.temperature - m.temperature,
                                q.value.temperature - exact.value.temperature,
                                distance(u.axial, v.axial),
                                distance(u.radial, v.radial),
                                distance(q.temperature_gradient, exact.temperature_gradient),
                                u.radial_velocity_over_radius - v.radial_velocity_over_radius};
        for (const auto i : {Index{}, static_cast<Index>(region(c.mesh, cell))})
            for (Index k = 0; k < errors.size(); ++k)
                cell_errors.at(i).at(k).add(errors.at(k), c.geometry.cell_volumes()[cell]);
    }
    for (Index i = 0; i < places.size(); ++i)
        for (Index k = 0; k < names.size(); ++k)
            emit(c.run, "cell-fit", label, places.at(i), names.at(k), cell_errors.at(i).at(k));

    constexpr std::array face_names{"point-T", "full-grad-T", "normal-T",   "uncorrected-normal-T",
                                    "stress",  "traction",    "hoop-stress"};
    std::array<std::array<Norm, face_names.size()>, 2> face_errors{};
    const ConstantMolecularTransport properties{c.mu, conductivity};
    for (Index face = 0; face < c.mesh.face_count(); ++face)
    {
        const auto a{c.mesh.face_adjacencies()[face]};
        if (a.is_boundary())
            continue;
        const auto n{physical::normal(c.mesh, face)};
        const bool near_axis{region(c.mesh, a.owner) == Region::FirstRing ||
                             region(c.mesh, a.neighbor) == Region::FirstRing};
        for (const auto [point, weight] : op.quadrature().face_points(face))
        {
            const auto v{c.local(point).sample};
            const auto u{gradients.sample_internal_face(face, point, polynomials)};
            const auto p{gradients.sample_cell(a.owner, point, polynomials[a.owner])};
            const auto q{gradients.sample_cell(a.neighbor, point, polynomials[a.neighbor])};
            const auto normal = [&](const PhysicalGradientSample &s) {
                return physical::dot(s.temperature_gradient, n);
            };
            const auto su{stokes_stress(u.velocity_gradient, properties)},
                sv{stokes_stress(v.velocity_gradient, properties)};
            const auto du{su.axial_normal - sv.axial_normal}, dr{su.radial_normal - sv.radial_normal};
            const auto ds{su.axial_radial - sv.axial_radial}, dh{su.hoop_normal - sv.hoop_normal};
            const std::array errors{u.value.temperature - v.value.temperature,
                                    distance(u.temperature_gradient, v.temperature_gradient),
                                    normal(u) - normal(v),
                                    (normal(p) + normal(q)) / 2 - normal(v),
                                    std::hypot(std::hypot(du, dr), std::hypot(dh, std::sqrt(2.) * ds)),
                                    std::hypot(du * n.x + ds * n.y, ds * n.x + dr * n.y),
                                    dh};
            for (Index k = 0; k < errors.size(); ++k)
            {
                face_errors[0].at(k).add(errors.at(k), weight);
                if (near_axis)
                    face_errors[1].at(k).add(errors.at(k), weight);
            }
        }
    }
    for (Index i = 0; i < face_errors.size(); ++i)
        for (Index k = 0; k < face_names.size(); ++k)
            emit(c.run, "face-fit", label, i == 0 ? "inner-faces" : "near-axis-faces", face_names.at(k),
                 face_errors.at(i).at(k));

    Norm hoop;
    for (Index cell = 0; cell < c.mesh.cell_count(); ++cell)
    {
        const double volume{c.geometry.cell_volumes()[cell]};
        hoop.add((op.hoop_sources()[cell] - c.exact.hoop_sources()[cell]) / volume, volume);
    }
    emit(c.run, "same-quadrature", label, "all", "hoop-source", hoop);
}

void primitive_means(const Run run)
{
    CaseData c(run);
    c.exact.assemble_exact(c.data.exact_faces, c.data.exact_sources);
    errors(c, c.exact, "exact", "G", {});
    const bool projected{run.stretch != 0};
    const ViscousWallConfiguration cfg{c.laws, projected ? WallNormalGradient::ProjectedOwner
                                                         : WallNormalGradient::PolynomialMoments};
    AxisymmetricViscousOperator op(c.geometry, {c.mu, conductivity}, cfg);
    const AxisymmetricViscousWalls wall(c.geometry, op.quadrature(), cfg);
    primitive_mean::Reconstruction reconstruct{c.geometry, {1.5, 1}, run.tube};
    reconstruct.fit(c.data.conservative);
    std::vector<PhysicalPrimitives> data(c.mesh.cell_count()), favre(data.size());
    for (Index cell = 0; cell < c.mesh.cell_count(); ++cell)
    {
        const auto temperature{integrate_axisymmetric_cell<1>(
                                   c.mesh, cell,
                                   [&](const long double x, const long double r) {
                                       const auto q{c.local({static_cast<double>(x), static_cast<double>(r)})};
                                       return std::array<long double, 1>{q.density * q.sample.value.temperature};
                                   })
                                   .volume_average()
                                   .front()};
        favre[cell] = {c.decoded[cell].axial_velocity, c.decoded[cell].radial_velocity,
                       static_cast<double>(temperature / c.data.conservative.density()[cell])};
    }
    const auto measure = [&](const std::string_view name, const std::span<const PhysicalPrimitives> means) {
        op.assemble_primitives(means, {});
        errors(c, op, projected ? "projected-owner" : "moments", name, means, &wall);
        primitive_fit_errors(c, op, name, means);
    };
    measure("P", c.data.centers);
    measure("M", c.data.means);
    measure("F", favre);
    measure("C-decoded", c.decoded);
    for (const auto method : primitive_mean::methods)
    {
        reconstruct.convert(method, c.data.conservative, data);
        measure(primitive_mean::name(method), data);
    }
    mean_identity(c);
}

void primitive_study()
{
    std::cout << "family,N,method,data,region,quantity,L1,L2,Linf\n";
    for (const Index n : {16, 32})
        frozen({"annulus-wls-witness", n, Profile::Manufactured, false, true});
    for (const Index n : {8, 16, 32, 64})
        primitive_means({"annulus-mms", n, Profile::Manufactured, false, true});
    for (const Index n : {8, 16, 32})
        primitive_means({"tube-mms", n, Profile::Manufactured, true, true});
    primitive_means({"tube-stretched", 16, Profile::Manufactured, true, true, 1.0});
    primitive_means({"annulus-log", 16, Profile::LogHeat, false, false});
}

void study()
{
    std::cout << "family,N,method,data,region,quantity,L1,L2,Linf\n";
    for (const Index n : {8, 16, 32, 64})
    {
        frozen({"annulus-log", n, Profile::LogHeat, false, false});
        frozen({"tube-heat", n, Profile::TubeHeat, true, false});
        frozen({"annulus-mms", n, Profile::Manufactured, false, true});
        frozen({"tube-mms", n, Profile::Manufactured, true, true});
        mean_identity(CaseData({"tube-mms", n, Profile::Manufactured, true, true}));
        const Run rho_constant{"tube-constant-rho", n, Profile::Manufactured, true, false};
        frozen(rho_constant);
        mean_identity(CaseData(rho_constant));
    }
    for (const Index n : {16, 32})
        frozen({"tube-stretched", n, Profile::Manufactured, true, true, 1.0});
}

void costs()
{
    using Clock = std::chrono::steady_clock;
    const auto time = [](const auto since) { return std::chrono::duration<double>(Clock::now() - since).count(); };
    std::cout << "N,repeat,method,setup_s,wall_setup_s,wall_sample_s,load_s,viscous_s,face_s,coupled_s,bytes,wall_"
                 "bytes,checksum\n";
    for (const Index n : {16, 48})
    {
        const CaseData c({"tube-mms", n, Profile::Manufactured, true, true});
        detail::AxisymmetricEulerSpatialOperator euler(c.mesh, {1.5, 1}, convective(true),
                                                       detail::EulerSpatialMode::PolynomialParity);
        detail::EulerSpatialAssemblyTrace trace(c.mesh.face_count(), c.mesh.cell_count());
        ConservativeField total(c.mesh.cell_count());
        constexpr std::array modes{WallNormalGradient::OneCell, WallNormalGradient::PolynomialMoments};
        for (Index repeat = 0; repeat < 5; ++repeat)
            for (Index i = 0; i < modes.size(); ++i)
            {
                const auto mode{modes.at((i + repeat) % modes.size())};
                const ViscousWallConfiguration cfg{c.laws, mode};
                auto start{Clock::now()};
                AxisymmetricViscousOperator op(c.geometry, {c.mu, conductivity}, cfg);
                const double setup{time(start)};
                start = Clock::now();
                const AxisymmetricViscousWalls walls(c.geometry, op.quadrature(), cfg);
                const double wall_setup{time(start)};
                const PhysicalGradientSample owner{{0, 0, 3}, {}, {0, .2}};
                double sample_seconds{}, load_seconds{}, viscous_seconds{}, face_seconds{}, coupled_seconds{},
                    checksum{};
                constexpr Index iterations{25};
                for (Index j = 0; j < iterations; ++j)
                {
                    start = Clock::now();
                    for (Index f = 0; f < c.mesh.face_count(); ++f)
                        if (walls.is_wall(f))
                            for (Index p = 0; p < 2; ++p)
                                checksum += walls.sample(f, p, c.decoded, owner).velocity_gradient.axial.x;
                    sample_seconds += time(start);
                    ViscousAssemblyTimings split{};
                    start = Clock::now();
                    op.assemble_conservative(c.data.conservative, euler.gas(), {}, &split);
                    viscous_seconds += time(start);
                    face_seconds += split.faces;
                    start = Clock::now();
                    const auto &r{assemble_frozen_compressible(euler, c.data.conservative, &op, &total, {}, &trace)};
                    coupled_seconds += time(start);
                    checksum += r.state(0).momentum_r;
                    start = Clock::now();
                    for (Index f = 0; f < c.mesh.face_count(); ++f)
                        if (walls.is_wall(f))
                            checksum += op.wall_load(f, trace).heat_out;
                    load_seconds += time(start);
                }
                std::cout << n << ',' << repeat << ',' << (mode == WallNormalGradient::OneCell ? "one-cell" : "moments")
                          << ',' << setup << ',' << wall_setup << ',' << sample_seconds / iterations << ','
                          << load_seconds / iterations << ',' << viscous_seconds / iterations << ','
                          << face_seconds / iterations << ',' << coupled_seconds / iterations << ','
                          << op.workspace_bytes() << ',' << walls.storage_bytes() << ',' << checksum << '\n';
            }
    }
}
} // namespace

int main(int argc, char **argv)
try
{
    if (argc != 2)
        return 2;
    std::cout << std::setprecision(16);
    const std::string_view command{argv[1]};
    if (command == "study")
        study();
    else if (command == "primitive-means")
        primitive_study();
    else if (command == "costs")
        costs();
    else
        return 2;
}

catch (const std::exception &error)
{
    std::cerr << "Viscous wall study: " << error.what() << '\n';
    return 1;
}
