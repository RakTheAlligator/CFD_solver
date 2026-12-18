#include "cfd/compressible/viscous/AxisymmetricPhysicalGradients.hpp"

#include "../../SpansOverlap.hpp"
#include "cfd/compressible/state/CaloricallyPerfectGas.hpp"
#include "cfd/geometry/AxisymmetricGeometry.hpp"
#include "cfd/geometry/FiniteVolumeFaceGeometry.hpp"
#include "cfd/mesh/Mesh.hpp"

#include <Eigen/QR>

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

namespace cfd
{
namespace
{

constexpr auto basis_fields{std::array{&PhysicalGradientPolynomial::axial, &PhysicalGradientPolynomial::radial,
                                       &PhysicalGradientPolynomial::temperature}};
constexpr auto values{std::array{&PhysicalPrimitives::axial_velocity, &PhysicalPrimitives::radial_velocity,
                                 &PhysicalPrimitives::temperature}};

bool finite(const PhysicalPrimitives &value)
{
    return std::ranges::all_of(values, [&](auto field) { return std::isfinite(value.*field); });
}

double dot(const Vector2 a, const Vector2 b)
{
    return a.x * b.x + a.y * b.y;
}

Vector2 scaled(const Vector2 a, const double s)
{
    return {s * a.x, s * a.y};
}

Vector2 difference(const Point2 a, const Point2 b, const double radial_scale)
{
    return {a.x - b.x, (a.y - b.y) / radial_scale};
}

Vector2 add(const Vector2 a, const Vector2 b)
{
    return {a.x + b.x, a.y + b.y};
}

Vector2 blend(const Vector2 a, const Vector2 b, const double weight)
{
    return {std::lerp(a.x, b.x, weight), std::lerp(a.y, b.y, weight)};
}

Vector2 unit_normal(const Mesh &mesh, const Index face)
{
    return scaled(mesh.face_area_vectors()[face], 1 / mesh.face_lengths()[face]);
}

double radius_squared(const double radius)
{
    const double result{radius * radius};
    if (!std::isfinite(result))
        throw std::runtime_error("Physical gradient basis radius squared is not representable.");
    return result;
}

void append_neighbors(const Mesh &mesh, const Index home, const Index cell, std::vector<Index> &neighbors)
{
    const auto offsets{mesh.cell_node_offsets()};
    for (const auto face : mesh.cell_faces().subspan(offsets[cell], offsets[cell + 1] - offsets[cell]))
    {
        const auto adjacency{mesh.face_adjacencies()[face]};
        if (adjacency.is_boundary())
            continue;
        const Index other{adjacency.owner == cell ? adjacency.neighbor : adjacency.owner};
        if (other != home && std::ranges::find(neighbors, other) == neighbors.end())
            neighbors.push_back(other);
    }
}

using RowMatrix = Eigen::Matrix<double, Eigen::Dynamic, 2>;

// Geometry only. Solve A*P = Q*R once and map the unweighted differences to slopes.
double fit_weights(const std::span<const Vector2> rows, const PhysicalGradientWeight weighting,
                   std::vector<Vector2> &weights)
{
    if (rows.size() < 2)
        return 0.0;
    double longest{};
    for (const auto row : rows)
        longest = std::max(longest, std::hypot(row.x, row.y));
    if (!(longest > 0) || !std::isfinite(longest))
        return 0.0;
    const auto count{static_cast<Eigen::Index>(rows.size())};
    RowMatrix matrix(count, 2);
    Eigen::VectorXd factors(count);
    for (Eigen::Index i = 0; i < count; ++i)
    {
        const auto row{rows[static_cast<std::size_t>(i)]};
        const double length{weighting == PhysicalGradientWeight::Uniform ? longest : std::hypot(row.x, row.y)};
        if (!(length > 0) || !std::isfinite(length))
            return 0.0;
        matrix.row(i) << row.x / length, row.y / length;
        factors(i) = 1 / length;
    }
    const Eigen::ColPivHouseholderQR<RowMatrix> qr(matrix);
    const Eigen::Matrix2d r{qr.matrixR().topLeftCorner<2, 2>().triangularView<Eigen::Upper>()};
    const double largest{0.5 * (std::hypot(r(0, 0) + r(1, 1), r(0, 1)) + std::hypot(r(0, 0) - r(1, 1), r(0, 1)))};
    const double rcond{std::abs(r(0, 0) * r(1, 1)) / (largest * largest)};
    // Bounds amplification of perturbations in the scaled two-column system.
    if (!(rcond >= 1.0e-8))
        return 0.0;
    const RowMatrix q{qr.householderQ() * RowMatrix::Identity(count, 2)};
    const Eigen::Matrix<double, 2, Eigen::Dynamic> map{qr.colsPermutation() *
                                                       r.triangularView<Eigen::Upper>().solve(q.transpose())};
    weights.clear();
    for (Eigen::Index i = 0; i < count; ++i)
    {
        const Vector2 coefficient{map(0, i) * factors(i), map(1, i) * factors(i)};
        if (!std::isfinite(coefficient.x) || !std::isfinite(coefficient.y))
            return 0.0;
        weights.push_back(coefficient);
    }
    return rcond;
}

Vector2 chord_correction(const Vector2 chord)
{
    const double length{std::hypot(chord.x, chord.y)};
    if (!(length > 0) || !std::isfinite(length) || !std::isfinite(1 / length))
        throw std::runtime_error("Physical face gradient has an unusable moment separation.");
    return scaled(scaled(chord, 1 / length), 1 / length);
}

void check_sample(const PhysicalGradientSample &sample)
{
    const auto &u{sample.velocity_gradient};
    if (!finite(sample.value) || !std::isfinite(u.axial.x) || !std::isfinite(u.axial.y) || !std::isfinite(u.radial.x) ||
        !std::isfinite(u.radial.y) || !std::isfinite(u.radial_velocity_over_radius) ||
        !std::isfinite(sample.temperature_gradient.x) || !std::isfinite(sample.temperature_gradient.y))
        throw std::runtime_error("Nonfinite physical-gradient sample.");
}

} // namespace

void decode_physical_primitives(const ConservativeField &state, const CaloricallyPerfectGas &gas,
                                const std::span<PhysicalPrimitives> output)
{
    const std::span<const PhysicalPrimitives> target{output};
    if (output.size() != state.size())
        throw std::invalid_argument("Physical primitive output must match the conservative field.");
    for (const auto component : {state.density(), state.momentum_x(), state.momentum_r(), state.total_energy_density()})
        if (detail::storage_overlaps(component, target))
            throw std::invalid_argument("Physical primitive output overlaps the conservative field.");
    for (Index cell = 0; cell < state.size(); ++cell)
    {
        const auto value{gas.evaluate(state.state(cell))};
        output[cell] = {value.primitive.velocity_x, value.primitive.velocity_r, value.thermodynamics.temperature};
    }
}

AxisymmetricPhysicalGradients::AxisymmetricPhysicalGradients(const AxisymmetricGeometry &geometry,
                                                             const PhysicalGradientBasis basis,
                                                             const PhysicalGradientWeight weighting,
                                                             const std::span<const PhysicalBoundaryRow> boundary_rows)
    : mesh_(geometry.mesh()), geometry_(geometry), basis_(basis)
{
    const auto &mesh{mesh_.get()};
    const bool parity{basis == PhysicalGradientBasis::AxisParity};
    if ((!parity && basis != PhysicalGradientBasis::Affine) ||
        (weighting != PhysicalGradientWeight::Uniform && weighting != PhysicalGradientWeight::InverseDistance) ||
        (!boundary_rows.empty() && boundary_rows.size() != mesh.face_count()))
        throw std::invalid_argument("Invalid physical gradient options or face row cardinality.");
    if (!parity && std::ranges::any_of(mesh.nodes(), [](const Point2 p) { return p.y == 0; }))
        throw std::invalid_argument("Physical gradients require AxisParity on an axis-contact mesh.");
    centers_.reserve(mesh.cell_count());
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const Point2 center{geometry_.volume_centers()[cell]};
        if (parity)
        {
            const auto [even, odd]{axisymmetric_parity_centers(mesh, cell, center.x)};
            centers_.push_back({even, odd, 2 * std::sqrt(even.y), 2 * std::sqrt(odd.y)});
        }
        else
            centers_.push_back({center, center, 1, 1});
    }

    faces_.resize(mesh.face_count());
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto adjacency{mesh.face_adjacencies()[face]};
        const auto surface{geometry_.surface_centers()[face]};
        const auto type{boundary_rows.empty() ? PhysicalBoundaryRow::None : boundary_rows[face]};
        if (type != PhysicalBoundaryRow::None)
        {
            if (!adjacency.is_boundary() || !surface ||
                (type != PhysicalBoundaryRow::Value && type != PhysicalBoundaryRow::NormalDerivative))
                throw std::invalid_argument("Physical boundary row requires a non-axis boundary face and valid type.");
            has_boundary_rows_ = true;
        }
        if (adjacency.is_boundary())
            continue;
        if (!surface)
            throw std::invalid_argument("An internal physical-gradient face requires a positive revolved area.");
        const auto [owner, neighbor]{adjacency};
        const auto &p{centers_[owner]};
        const auto &n{centers_[neighbor]};
        const auto projection{compute_internal_face_interpolation_geometry(
            face, geometry_.volume_centers()[owner], geometry_.volume_centers()[neighbor], surface.value(),
            mesh.face_area_vectors()[face], mesh.face_lengths()[face])};
        const double scale{parity ? 2 * surface.value().y : 1};
        const auto even{difference(n.even, p.even, scale)}, odd{difference(n.odd, p.odd, scale)};
        const auto normal{unit_normal(mesh, face)};
        const auto even_correction{parity ? chord_correction(even) : scaled(normal, 1 / dot(normal, even))};
        if (!std::isfinite(even_correction.x) || !std::isfinite(even_correction.y))
            throw std::runtime_error("Physical face normal correction is unrepresentable.");
        faces_[face] = {owner,
                        neighbor,
                        projection.neighbor_weight,
                        scale,
                        even,
                        odd,
                        even_correction,
                        parity ? chord_correction(odd) : even_correction};
    }

    std::vector<Index> neighbors;
    std::vector<Vector2> even_rows, odd_rows, even_weights, odd_weights;
    std::vector<Entry> rows;
    offsets_.reserve(mesh.cell_count() + 1);
    offsets_.push_back(0);
    metrics_.reserve(mesh.cell_count());
    entries_.reserve(mesh.cell_faces().size());
    const auto cell_offsets{mesh.cell_node_offsets()};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto &center{centers_[cell]};
        rows.clear();
        even_rows.clear();
        odd_rows.clear();
        neighbors.clear();
        append_neighbors(mesh, cell, cell, neighbors);
        const auto append_real_rows = [&](const std::span<const Index> cells) {
            for (const auto other : cells)
            {
                const auto &next{centers_[other]};
                even_rows.push_back(difference(next.even, center.even, center.even_scale));
                odd_rows.push_back(difference(next.odd, center.odd, center.odd_scale));
                rows.push_back({other, {}, {}, 1, 1, 1, PhysicalBoundaryRow::None});
            }
        };
        append_real_rows(neighbors);
        if (has_boundary_rows_)
            for (const auto face :
                 mesh.cell_faces().subspan(cell_offsets[cell], cell_offsets[cell + 1] - cell_offsets[cell]))
            {
                const auto type{boundary_rows[face]};
                if (type == PhysicalBoundaryRow::None)
                    continue;
                const auto surface{geometry_.surface_centers()[face]};
                if (!surface)
                    throw std::logic_error("A prepared physical boundary row requires a surface barycenter.");
                const Point2 p{*surface};
                const auto barycenter{geometry_.volume_centers()[cell]};
                const double r{p.y};
                const Point2 point{p.x, parity ? radius_squared(r) : r};
                auto even{difference(point, center.even, center.even_scale)};
                auto odd{difference(point, center.odd, center.odd_scale)};
                double factor{1}, odd_factor{parity ? 1 / r : 1}, odd_center{1};
                if (type == PhysicalBoundaryRow::NormalDerivative)
                {
                    const auto n{unit_normal(mesh, face)};
                    const double length{std::hypot(p.x - barycenter.x, r - barycenter.y)};
                    factor = length;
                    odd_factor *= length;
                    odd_center = parity ? n.y * odd_factor : 0;
                    even = scaled({n.x, parity ? n.y * (2 * r / center.even_scale) : n.y}, length);
                    odd = parity ? add(scaled({n.x, n.y * (2 * r / center.odd_scale)}, length), scaled(odd, odd_center))
                                 : even;
                }
                if (!std::isfinite(odd_factor) || !std::isfinite(odd_center))
                    throw std::runtime_error("Unrepresentable physical boundary data scale.");
                even_rows.push_back(even);
                odd_rows.push_back(odd);
                rows.push_back({face, {}, {}, factor, odd_factor, odd_center, type});
            }
        const Index first_count{rows.size()}, first_neighbors{neighbors.size()};
        const auto fit = [&] {
            const double even{fit_weights(even_rows, weighting, even_weights)};
            const double odd{parity ? fit_weights(odd_rows, weighting, odd_weights) : even};
            return PhysicalGradientMetrics{first_count, rows.size(), even, odd};
        };
        auto metric{fit()};
        if (metric.reciprocal_condition == 0 || metric.odd_reciprocal_condition == 0)
        {
            for (Index i = 0; i < first_neighbors; ++i)
                append_neighbors(mesh, cell, neighbors[i], neighbors);
            append_real_rows(std::span{neighbors}.subspan(first_neighbors));
            metric = fit();
        }
        if (metric.reciprocal_condition == 0 || metric.odd_reciprocal_condition == 0)
            throw std::runtime_error("Physical gradient rank or conditioning failure in cell " + std::to_string(cell) +
                                     " after two face-neighbor rings.");
        for (Index i = 0; i < rows.size(); ++i)
        {
            rows[i].even = even_weights[i];
            rows[i].odd = parity ? odd_weights[i] : even_weights[i];
            entries_.push_back(rows[i]);
        }
        offsets_.push_back(entries_.size());
        metrics_.push_back(metric);
    }
}

void AxisymmetricPhysicalGradients::fit_into(const std::span<const PhysicalPrimitives> means,
                                             const std::span<PhysicalGradientPolynomial> output,
                                             const std::span<const PhysicalPrimitives> boundary_data) const
{
    const auto &mesh{mesh_.get()};
    const std::span<const PhysicalGradientPolynomial> target{output};
    if (means.size() != centers_.size() || output.size() != centers_.size() ||
        boundary_data.size() != (has_boundary_rows_ ? mesh.face_count() : 0) ||
        detail::storage_overlaps(means, target) || detail::storage_overlaps(boundary_data, target))
        throw std::invalid_argument("Invalid or overlapping physical gradient field views.");
    if (!std::ranges::all_of(means, [](const PhysicalPrimitives &q) { return finite(q) && q.temperature > 0; }) ||
        !std::ranges::all_of(boundary_data, finite))
        throw std::invalid_argument("Physical gradients require finite inputs and positive cell temperatures.");
    const bool parity{basis_ == PhysicalGradientBasis::AxisParity};
    for (Index cell = 0; cell < means.size(); ++cell)
    {
        output[cell] = {means[cell], {}, {}, {}};
        if (parity)
            output[cell].center.radial_velocity /= geometry_.volume_centers()[cell].y;
    }
    for (Index cell = 0; cell < means.size(); ++cell)
    {
        auto &polynomial{output[cell]};
        const auto center{polynomial.center};
        const auto entries{std::span{entries_}.subspan(offsets_[cell], offsets_[cell + 1] - offsets_[cell])};
        for (const auto &entry : entries)
        {
            const auto q{entry.boundary == PhysicalBoundaryRow::None ? output[entry.source].center
                                                                     : boundary_data[entry.source]};
            const double base{entry.boundary == PhysicalBoundaryRow::NormalDerivative ? 0. : 1.};
            polynomial.axial = add(polynomial.axial, scaled(entry.even, entry.even_data_factor * q.axial_velocity -
                                                                            base * center.axial_velocity));
            polynomial.radial =
                add(polynomial.radial, scaled(entry.odd, entry.odd_data_factor * q.radial_velocity -
                                                             entry.odd_center_factor * center.radial_velocity));
            polynomial.temperature =
                add(polynomial.temperature,
                    scaled(entry.even, entry.even_data_factor * q.temperature - base * center.temperature));
        }
        for (const auto field : basis_fields)
        {
            const auto slope{polynomial.*field};
            if (!std::isfinite(slope.x) || !std::isfinite(slope.y))
                throw std::runtime_error("Physical gradient fit produced a nonfinite coefficient.");
        }
    }
}

PhysicalGradientSample AxisymmetricPhysicalGradients::sample_cell(const Index cell, const Point2 point,
                                                                  const PhysicalGradientPolynomial &p) const
{
    (void)mesh_.get();
    const auto &center{centers_.at(cell)};
    const bool parity{basis_ == PhysicalGradientBasis::AxisParity};
    if (!std::isfinite(point.x) || !std::isfinite(point.y) || point.y < 0 || (!parity && point.y == 0))
        throw std::invalid_argument("Invalid physical gradient sample point.");
    const double r{point.y};
    const Point2 coordinate{point.x, parity ? radius_squared(r) : r};
    const auto even{difference(coordinate, center.even, center.even_scale)};
    const auto odd{difference(coordinate, center.odd, center.odd_scale)};
    const double even_chain{parity ? 2 * r / center.even_scale : 1};
    const double odd_chain{parity ? 2 * r / center.odd_scale : 1};
    const double q{p.center.radial_velocity + dot(p.radial, odd)};
    const PhysicalGradientSample sample{{p.center.axial_velocity + dot(p.axial, even), parity ? r * q : q,
                                         p.center.temperature + dot(p.temperature, even)},
                                        {{p.axial.x, even_chain * p.axial.y},
                                         parity ? Vector2{r * p.radial.x, q + r * odd_chain * p.radial.y} : p.radial,
                                         parity ? q : q / r},
                                        {p.temperature.x, even_chain * p.temperature.y}};
    check_sample(sample);
    return sample;
}

PhysicalGradientSample AxisymmetricPhysicalGradients::sample_internal_face(
    const Index face, const Point2 point, const std::span<const PhysicalGradientPolynomial> polynomials) const
{
    const auto &f{faces_.at(face)};
    if (f.neighbor == invalid_index || polynomials.size() != centers_.size())
        throw std::invalid_argument("Physical face gradient requires an internal face and matching cell polynomials.");
    const auto &left{polynomials[f.owner]};
    const auto &right{polynomials[f.neighbor]};
    const auto p{sample_cell(f.owner, point, left)}, n{sample_cell(f.neighbor, point, right)};
    const bool parity{basis_ == PhysicalGradientBasis::AxisParity};
    const double r{point.y};
    const auto correct = [&](const Vector2 a, const Vector2 b, const double jump, const bool odd) {
        const auto &owner{centers_[f.owner]};
        const auto &neighbor{centers_[f.neighbor]};
        const auto first{Vector2{a.x, a.y * f.scale / (odd ? owner.odd_scale : owner.even_scale)}};
        const auto second{Vector2{b.x, b.y * f.scale / (odd ? neighbor.odd_scale : neighbor.even_scale)}};
        const auto base{blend(first, second, f.weight)};
        const auto chord{odd ? f.odd_chord : f.even_chord};
        const auto correction{odd ? f.odd_correction : f.even_correction};
        const auto gradient{add(base, scaled(correction, jump - dot(base, chord)))};
        return Vector2{gradient.x, parity ? (2 * r / f.scale) * gradient.y : gradient.y};
    };
    const auto ux{correct(left.axial, right.axial, right.center.axial_velocity - left.center.axial_velocity, false)};
    const auto ur{correct(left.radial, right.radial, right.center.radial_velocity - left.center.radial_velocity, true)};
    const auto temperature{
        correct(left.temperature, right.temperature, right.center.temperature - left.center.temperature, false)};
    const double ratio{std::lerp(p.velocity_gradient.radial_velocity_over_radius,
                                 n.velocity_gradient.radial_velocity_over_radius, f.weight)};
    const PhysicalGradientSample sample{{std::lerp(p.value.axial_velocity, n.value.axial_velocity, f.weight),
                                         std::lerp(p.value.radial_velocity, n.value.radial_velocity, f.weight),
                                         std::lerp(p.value.temperature, n.value.temperature, f.weight)},
                                        {ux, parity ? Vector2{r * ur.x, ratio + r * ur.y} : ur, ratio},
                                        temperature};
    check_sample(sample);
    return sample;
}

PhysicalGradientStorage AxisymmetricPhysicalGradients::storage_bytes() const noexcept
{
    return {centers_.capacity() * sizeof(Centers) + offsets_.capacity() * sizeof(Index) +
                metrics_.capacity() * sizeof(PhysicalGradientMetrics) + geometry_.volume_storage_bytes(),
            faces_.capacity() * sizeof(Face) + geometry_.surface_storage_bytes(), entries_.capacity() * sizeof(Entry)};
}

} // namespace cfd
