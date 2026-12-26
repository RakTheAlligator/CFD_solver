#include "support/PhysicalGradientCases.hpp"
#include "support/PrimitiveMeanReconstruction.hpp"

#include "cfd/compressible/transport/ConstantMolecularTransport.hpp"
#include "cfd/geometry/FiniteVolumeFaceGeometry.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <span>
#include <string_view>

namespace
{
using namespace cfd;
using namespace cfd::verification::physical;
using cfd::verification::EulerTubeCells;

struct Family
{
    std::string_view name;
    Grid grid;
};

constexpr std::array families{
    Family{"orthogonal-quad", {EulerTubeCells::Quad, 0.3, 0, 0, 0}},
    Family{"stretched-quad", {EulerTubeCells::Quad, 0.3, 0, 4, 0}},
    Family{"skew-quad", {EulerTubeCells::Quad, 0.3, 0.55, 1, 0}},
    Family{"axis-quad", {EulerTubeCells::Quad, 0, 0, 0, 0}},
    Family{"axis-tri", {EulerTubeCells::Triangle, 0, 0, 0, 0}},
    Family{"axis-hybrid", {EulerTubeCells::Mixed, 0, 0.12, 0, 0}},
    Family{"curved-hybrid", {EulerTubeCells::Mixed, 0, 0.18, 1.5, 0.16}},
    Family{"stretched-curved-tri", {EulerTubeCells::Triangle, 0, 0.14, 5, 0.22}},
};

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

enum class Region : std::uint8_t
{
    Cells,
    AxisCells,
    CornerCells,
    InternalFaces,
    NearAxisFaces,
    Walls,
    AxisLine,
    MixedInterface
};

constexpr std::array region_names{"cells",           "axis-cells", "corner-cells", "internal-faces",
                                  "near-axis-faces", "wall-faces", "axis-line",    "tri-quad-interfaces"};
constexpr std::array quantity_names{"grad-ux",   "grad-ur",  "grad-T", "hoop-rate", "normal-ux",
                                    "normal-ur", "normal-T", "stress", "heat"};
using NormTable = std::array<std::array<Norm, quantity_names.size()>, region_names.size()>;

Vector2 subtract(const Vector2 a, const Vector2 b)
{
    return {a.x - b.x, a.y - b.y};
}

double norm(const Vector2 a)
{
    return std::hypot(a.x, a.y);
}

void record_errors(NormTable &table, const Region region, const double weight, const PhysicalGradientSample &computed,
                   const PhysicalGradientSample &expected, const Vector2 n = {})
{
    const ConstantMolecularTransport transport{0.25, 0.5};
    const Vector2 dx{subtract(computed.velocity_gradient.axial, expected.velocity_gradient.axial)};
    const Vector2 dr{subtract(computed.velocity_gradient.radial, expected.velocity_gradient.radial)};
    const Vector2 dT{subtract(computed.temperature_gradient, expected.temperature_gradient)};
    const auto a{stokes_stress(computed.velocity_gradient, transport)},
        b{stokes_stress(expected.velocity_gradient, transport)};
    const double stress{
        std::hypot(std::hypot(a.axial_normal - b.axial_normal, a.radial_normal - b.radial_normal),
                   std::hypot(a.hoop_normal - b.hoop_normal, std::sqrt(2.) * (a.axial_radial - b.axial_radial)))};
    const auto heat{norm(subtract(fourier_heat_flux(computed.temperature_gradient, transport),
                                  fourier_heat_flux(expected.temperature_gradient, transport)))};
    const std::array errors{norm(dx),
                            norm(dr),
                            norm(dT),
                            std::abs(computed.velocity_gradient.radial_velocity_over_radius -
                                     expected.velocity_gradient.radial_velocity_over_radius),
                            std::abs(dot(n, dx)),
                            std::abs(dot(n, dr)),
                            std::abs(dot(n, dT)),
                            stress,
                            heat};
    auto &norms{table.at(static_cast<std::size_t>(region))};
    for (std::size_t i = 0; i < errors.size(); ++i)
        norms.at(i).add(errors.at(i), weight);
}

enum class Input : std::uint8_t
{
    ExactPrimitive,
    ConservativeProxy,
    PlanarCenter
};

std::string_view input_name(const Input input)
{
    switch (input)
    {
    case Input::ExactPrimitive:
        return "primitive-mean";
    case Input::ConservativeProxy:
        return "conservative-proxy";
    case Input::PlanarCenter:
        return "planar-center";
    }
    throw std::logic_error("Unknown study input.");
}

void study_sample(const Family &family, const Index level, const Mesh &mesh, const AxisymmetricGeometry &geometry,
                  const AxisymmetricPhysicalGradients &gradient, const std::span<const PhysicalBoundaryRow> rows,
                  const Profile profile, const Input input, const std::string_view weights,
                  const std::span<const PhysicalPrimitives> experimental = {},
                  const std::string_view experimental_name = {}, const bool mixed_interfaces = false)
{
    const auto boundary_data{boundary_values(mesh, gradient, rows, profile)};
    const auto centers{gradient.geometry().volume_centers()};
    std::vector<PhysicalPrimitives> means(mesh.cell_count());
    double conversion_square{};
    if (input == Input::ConservativeProxy)
    {
        ConservativeField state(mesh.cell_count());
        for (Index cell = 0; cell < mesh.cell_count(); ++cell)
            set_exact_conservative_mean(mesh, cell, profile, state);
        decode_physical_primitives(state, CaloricallyPerfectGas{1.5, 1.0}, means);
    }
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto mean{analytical_mean(mesh, cell, profile)};
        if (!experimental.empty())
            means[cell] = experimental[cell];
        else if (input == Input::ExactPrimitive)
            means[cell] = mean;
        else if (input == Input::PlanarCenter)
            means[cell] = exact(mesh.cell_centers()[cell], profile).value;
        const double err{std::hypot(means[cell].axial_velocity - mean.axial_velocity,
                                    means[cell].radial_velocity - mean.radial_velocity,
                                    means[cell].temperature - mean.temperature)};
        conversion_square += geometry.cell_volumes()[cell] * err * err;
    }
    std::vector<PhysicalGradientPolynomial> polynomials(mesh.cell_count());
    gradient.fit_into(means, polynomials, boundary_data);
    const auto axis{family.grid.inner_radius == 0};
    std::vector<bool> axis_contact(mesh.cell_count()), corner(mesh.cell_count());
    const auto offsets{mesh.cell_node_offsets()};
    for (Index c = 0; c < mesh.cell_count(); ++c)
    {
        const auto node_ids{mesh.cell_nodes().subspan(offsets[c], offsets[c + 1] - offsets[c])};
        axis_contact[c] = std::ranges::any_of(node_ids, [&](Index id) { return mesh.nodes()[id].y == 0; });
        if (axis_contact[c])
            for (const Index face : mesh.cell_faces().subspan(offsets[c], offsets[c + 1] - offsets[c]))
                if (rows[face] != PhysicalBoundaryRow::None)
                    corner[c] = true;
    }
    NormTable table{};
    for (Index c = 0; c < mesh.cell_count(); ++c)
    {
        const auto q{gradient.sample_cell(c, centers[c], polynomials[c])}, ref{exact(centers[c], profile)};
        record_errors(table, Region::Cells, geometry.cell_volumes()[c], q, ref);
        if (axis_contact[c])
            record_errors(table, Region::AxisCells, geometry.cell_volumes()[c], q, ref);
        if (corner[c])
            record_errors(table, Region::CornerCells, geometry.cell_volumes()[c], q, ref);
    }
    for (Index f = 0; f < mesh.face_count(); ++f)
    {
        const auto [owner, neighbor]{mesh.face_adjacencies()[f]};
        const auto surface{gradient.geometry().surface_centers()[f]};
        const auto n{normal(mesh, f)};
        if (!surface)
        {
            const auto p{mesh.face_centers()[f]};
            record_errors(table, Region::AxisLine, mesh.face_lengths()[f],
                          gradient.sample_cell(owner, p, polynomials[owner]), exact(p, profile), n);
            continue;
        }
        const auto ref{exact(*surface, profile)};
        const double area{norm(geometry.face_area_vectors()[f])};
        if (neighbor == invalid_index)
            record_errors(table, Region::Walls, area, gradient.sample_cell(owner, *surface, polynomials[owner]), ref,
                          n);
        else
        {
            const auto q{gradient.sample_internal_face(f, *surface, polynomials)};
            record_errors(table, Region::InternalFaces, area, q, ref, n);
            if (axis && (axis_contact[owner] || axis_contact[neighbor]))
                record_errors(table, Region::NearAxisFaces, area, q, ref, n);
            if (mixed_interfaces && mesh.cell_types()[owner] != mesh.cell_types()[neighbor])
                record_errors(table, Region::MixedInterface, area, q, ref, n);
        }
    }
    double volume{}, min_even{1}, min_odd{1};
    Index expanded{};
    for (const auto m : gradient.metrics())
    {
        min_even = std::min(min_even, m.reciprocal_condition);
        min_odd = std::min(min_odd, m.odd_reciprocal_condition);
        expanded += m.rows > m.first_rows;
    }
    for (const double v : geometry.cell_volumes())
        volume += v;
    const auto label{profile == Profile::Smooth      ? "smooth"
                     : profile == Profile::Quadratic ? "quadratic"
                                                     : "exact-basis"};
    for (std::size_t i = 0; i < table.size(); ++i)
        for (std::size_t j = 0; j < quantity_names.size(); ++j)
        {
            const auto e{table.at(i).at(j)};
            if (e.weight == 0 || (i <= static_cast<std::size_t>(Region::CornerCells) && j >= 4 && j <= 6))
                continue;
            std::cout << family.name << ',' << level << ',' << label << ','
                      << (experimental.empty() ? input_name(input) : experimental_name) << ',' << weights << ','
                      << region_names.at(i) << ',' << quantity_names.at(j) << ',' << e.sum / e.weight << ','
                      << std::sqrt(e.square / e.weight) << ',' << e.maximum << ',' << e.weight << ','
                      << std::sqrt(conversion_square / volume) << ',' << min_even << ',' << min_odd << ',' << expanded
                      << '\n';
        }
}

void study()
{
    std::cout << "family,N,profile,input,weights,region,quantity,L1,L2,Linf,weight,primitive_input_L2,rcond,odd_rcond,"
                 "expanded\n";
    for (const auto &family : families)
        for (const Index n : {8, 16, 32})
        {
            const auto mesh{make_mesh(n, family.grid)};
            const AxisymmetricGeometry geometry{mesh};
            const auto rows{boundary_rows(geometry, PhysicalBoundaryRow::Value)};
            const auto parity{family.grid.inner_radius == 0};
            const auto basis{parity ? PhysicalGradientBasis::AxisParity : PhysicalGradientBasis::Affine};
            for (const auto weight : {PhysicalGradientWeight::Uniform, PhysicalGradientWeight::InverseDistance})
            {
                const AxisymmetricPhysicalGradients gradient{geometry, basis, weight, rows};
                const auto label{weight == PhysicalGradientWeight::Uniform ? "uniform" : "inverse-length"};
                study_sample(family, n, mesh, geometry, gradient, rows, parity ? Profile::Parity : Profile::Affine,
                             Input::ExactPrimitive, label);
                study_sample(family, n, mesh, geometry, gradient, rows, Profile::Quadratic, Input::ExactPrimitive,
                             label);
                for (const auto input : {Input::ExactPrimitive, Input::ConservativeProxy, Input::PlanarCenter})
                    study_sample(family, n, mesh, geometry, gradient, rows, Profile::Smooth, input, label);
            }
        }
}

void primitive_study()
{
    using namespace cfd::verification::primitive_mean;
    std::cout << "family,N,profile,input,weights,region,quantity,L1,L2,Linf,weight,primitive_input_L2,rcond,odd_rcond,"
                 "expanded\n";
    for (const auto &family : families)
    {
        if (family.name != "skew-quad" && family.name != "axis-hybrid" && family.name != "stretched-curved-tri")
            continue;
        const bool parity{family.grid.inner_radius == 0};
        const auto basis{parity ? PhysicalGradientBasis::AxisParity : PhysicalGradientBasis::Affine};
        for (const Index n : {8, 16, 32})
        {
            const auto mesh{make_mesh(n, family.grid)};
            const AxisymmetricGeometry geometry{mesh};
            const auto rows{boundary_rows(geometry, PhysicalBoundaryRow::Value)};
            const AxisymmetricPhysicalGradients gradient{geometry, basis, PhysicalGradientWeight::InverseDistance,
                                                         rows};
            constexpr auto profile{Profile::Smooth};
            constexpr auto weight{"inverse-length"};
            for (const auto input : {Input::ExactPrimitive, Input::ConservativeProxy})
                study_sample(family, n, mesh, geometry, gradient, rows, profile, input, weight, {}, {}, true);
            Reconstruction reconstruct{geometry, {1.5, 1}, parity};
            ConservativeField state{mesh.cell_count()};
            std::vector<PhysicalPrimitives> data(mesh.cell_count());
            for (Index cell = 0; cell < mesh.cell_count(); ++cell)
                set_exact_conservative_mean(mesh, cell, profile, state);
            reconstruct.fit(state);
            for (const auto method : {Method::Moments, Method::ConservativeQuadrature, Method::PrimitiveMoments})
            {
                reconstruct.convert(method, state, data);
                study_sample(family, n, mesh, geometry, gradient, rows, profile, Input::ExactPrimitive, weight, data,
                             name(method), true);
            }
        }
    }
}

enum class ScalarProfile : std::uint8_t
{
    Constant,
    Affine,
    Quadratic,
    Alternating,
    Smooth
};

std::array<double, 3> scalar_field(const Point2 p, const ScalarProfile type, const bool parity)
{
    switch (type)
    {
    case ScalarProfile::Constant:
        return {3, 0, 0};
    case ScalarProfile::Affine:
        return parity ? std::array{3 + p.x + 0.4 * p.y * p.y, 1., 0.8 * p.y} : std::array{3 + p.x + 0.4 * p.y, 1., 0.4};
    case ScalarProfile::Quadratic:
        return {3 + p.x * p.x + 0.2 * p.y * p.y, 2 * p.x, 0.4 * p.y};
    case ScalarProfile::Alternating:
        break;
    case ScalarProfile::Smooth: {
        const double argument{p.x + (parity ? p.y * p.y : p.y)};
        const double derivative{std::cos(argument)};
        return {3 + std::sin(argument), derivative, parity ? 2 * p.y * derivative : derivative};
    }
    }
    throw std::logic_error("Alternating mode only has discrete values.");
}

void diffusion_profile(const Family &family, const Mesh &mesh, const AxisymmetricGeometry &geometry,
                       const AxisymmetricPhysicalGradients &gradient, const ScalarProfile type)
{
    const auto centers{gradient.geometry().volume_centers()};
    const bool parity{family.grid.inner_radius == 0};
    std::vector<PhysicalPrimitives> means(mesh.cell_count());
    for (Index c = 0; c < mesh.cell_count(); ++c)
    {
        if (type == ScalarProfile::Alternating)
            means[c].temperature = 3 + (c % 16 % 2 == 0 ? 1 : -1);
        else
            means[c].temperature =
                static_cast<double>(cfd::verification::integrate_axisymmetric_cell<1>(
                                        mesh, c,
                                        [type, parity](long double x, long double r) {
                                            return std::array<long double, 1>{scalar_field(
                                                {static_cast<double>(x), static_cast<double>(r)}, type, parity)[0]};
                                        })
                                        .volume_average()[0]);
    }
    std::vector<PhysicalGradientPolynomial> polynomials(mesh.cell_count());
    gradient.fit_into(means, polynomials);
    const std::array<std::string_view, 5> labels{"arithmetic", "projected", "chord",
                                                 parity ? "parity-moment" : "normal", "alpha-damped"};
    std::array<Norm, labels.size()> normal_errors{};
    std::array<double, labels.size()> energy{};
    double conductance_sum{};
    double minimum_cosine{1};
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto [p, q]{mesh.face_adjacencies()[face]};
        if (q == invalid_index ||
            (type == ScalarProfile::Alternating && (p % 16 < 2 || p % 16 >= 14 || q % 16 < 2 || q % 16 >= 14)))
            continue;
        const auto surface{gradient.geometry().surface_centers()[face]};
        if (!surface)
            throw std::runtime_error("Internal diffusion face has no surface barycenter.");
        const auto point{*surface};
        const auto n{normal(mesh, face)};
        const auto left{gradient.sample_cell(p, point, polynomials[p])},
            right{gradient.sample_cell(q, point, polynomials[q])};
        const auto g_p{left.temperature_gradient}, g_q{right.temperature_gradient};
        const auto projection{compute_internal_face_interpolation_geometry(
            face, centers[p], centers[q], point, mesh.face_area_vectors()[face], mesh.face_lengths()[face])};
        const auto d{projection.owner_to_neighbor};
        const double nd{dot(n, d)}, d2{dot(d, d)}, jump{means[q].temperature - means[p].temperature};
        minimum_cosine = std::min(minimum_cosine, nd / norm(d));
        const double area{norm(geometry.face_area_vectors()[face])};
        const Vector2 avg{(g_p.x + g_q.x) / 2, (g_p.y + g_q.y) / 2};
        const Vector2 proj{std::lerp(g_p.x, g_q.x, projection.neighbor_weight),
                           std::lerp(g_p.y, g_q.y, projection.neighbor_weight)};
        const double face_jump{right.value.temperature - left.value.temperature};
        const std::array derivatives{
            dot(avg, n), dot(proj, n), dot(proj, n) + (jump - dot(proj, d)) * nd / d2,
            dot(gradient.sample_internal_face(face, point, polynomials).temperature_gradient, n),
            dot(avg, n) + (4. / 3.) * face_jump / nd};
        conductance_sum += area * jump * jump / nd;
        for (std::size_t i = 0; i < labels.size(); ++i)
        {
            energy.at(i) -= area * jump * derivatives.at(i);
            if (type != ScalarProfile::Alternating)
            {
                const auto ref{scalar_field(point, type, parity)};
                normal_errors.at(i).add(std::abs(derivatives.at(i) - dot(n, {ref[1], ref[2]})), area);
            }
        }
    }
    constexpr std::array profiles{"constant", "affine", "quadratic", "alternating", "smooth"};
    for (std::size_t i = 0; i < labels.size(); ++i)
    {
        const auto e{normal_errors.at(i)};
        std::cout << family.name << ',' << profiles.at(static_cast<std::size_t>(type)) << ',' << labels.at(i) << ','
                  << (e.weight > 0 ? std::sqrt(e.square / e.weight) : 0) << ',' << e.maximum << ',' << energy.at(i)
                  << ',' << conductance_sum << ',' << minimum_cosine << '\n';
    }
}

void diffusion()
{
    std::cout << "family,profile,method,L2,Linf,integrated_energy_rate,two_point_scale,min_projection_cos\n";
    for (const auto &family : std::span{families}.first(4))
    {
        const auto mesh{make_mesh(16, family.grid)};
        const AxisymmetricGeometry geometry{mesh};
        const auto basis{family.grid.inner_radius == 0 ? PhysicalGradientBasis::AxisParity
                                                       : PhysicalGradientBasis::Affine};
        const AxisymmetricPhysicalGradients gradient{geometry, basis};
        for (const auto profile : {ScalarProfile::Constant, ScalarProfile::Affine, ScalarProfile::Quadratic,
                                   ScalarProfile::Alternating, ScalarProfile::Smooth})
            diffusion_profile(family, mesh, geometry, gradient, profile);
    }
}
} // namespace

int main(int argc, char **argv)
{
    try
    {
        std::cout << std::setprecision(16);
        const std::string_view mode{argc == 2 ? argv[1] : ""};
        if (mode == "study")
            study();
        else if (mode == "diffusion")
            diffusion();
        else if (mode == "primitive-means")
            primitive_study();
        else
            throw std::invalid_argument("Select study, diffusion or primitive-means.");
    }
    catch (const std::exception &error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
