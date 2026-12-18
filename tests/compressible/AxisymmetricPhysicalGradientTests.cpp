#include "../support/TestUtils.hpp"
#include "cfd/geometry/AxisymmetricGeometry.hpp"
#include "compressible/support/PhysicalGradientCases.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <vector>

namespace
{
using namespace cfd;
using namespace cfd::verification::physical;
using cfd::test::require;
using cfd::test::require_near;
using cfd::test::require_throws;
using cfd::verification::EulerTubeCells;

void compare(const PhysicalGradientSample &a, const PhysicalGradientSample &b)
{
    constexpr double tol{3e-12};
    require_near(a.value.axial_velocity, b.value.axial_velocity, tol, "Axial velocity.");
    require_near(a.value.radial_velocity, b.value.radial_velocity, tol, "Radial velocity.");
    require_near(a.value.temperature, b.value.temperature, tol, "Temperature.");
    require_near(a.velocity_gradient.axial.x, b.velocity_gradient.axial.x, tol, "Axial velocity x derivative.");
    require_near(a.velocity_gradient.axial.y, b.velocity_gradient.axial.y, tol, "Axial velocity r derivative.");
    require_near(a.velocity_gradient.radial.x, b.velocity_gradient.radial.x, tol, "Radial velocity x derivative.");
    require_near(a.velocity_gradient.radial.y, b.velocity_gradient.radial.y, tol, "Radial velocity r derivative.");
    require_near(a.velocity_gradient.radial_velocity_over_radius, b.velocity_gradient.radial_velocity_over_radius, tol,
                 "Hoop strain.");
    require_near(a.temperature_gradient.x, b.temperature_gradient.x, tol, "Temperature x derivative.");
    require_near(a.temperature_gradient.y, b.temperature_gradient.y, tol, "Temperature r derivative.");
}

void check_polynomial(const Grid &grid, const PhysicalGradientBasis basis, const Profile profile,
                      const PhysicalBoundaryRow boundary)
{
    const auto mesh{make_mesh(5, grid)};
    const AxisymmetricGeometry geometry{mesh};
    const auto rows{boundary_rows(geometry, boundary)};
    const AxisymmetricPhysicalGradients gradient{geometry, basis, PhysicalGradientWeight::InverseDistance, rows};
    std::vector<PhysicalPrimitives> means(mesh.cell_count());
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
        means[cell] = analytical_mean(mesh, cell, profile);
    const auto boundary_data{boundary_values(mesh, gradient, rows, profile)};
    std::vector<PhysicalGradientPolynomial> polynomials(mesh.cell_count());
    gradient.fit_into(means, polynomials, boundary_data);
    const auto faces{mesh.faces()};
    for (Index face = 0; face < faces.size(); ++face)
    {
        const auto [owner, neighbor]{mesh.face_adjacencies()[face]};
        const auto vertices{faces[face].node_ids};
        const auto a{mesh.nodes()[vertices[0]]}, b{mesh.nodes()[vertices[1]]};
        for (const double t : {0.21132486540518712, 0.7886751345948129})
        {
            const Point2 p{std::lerp(a.x, b.x, t), std::lerp(a.y, b.y, t)};
            const auto reference{exact(p, profile)};
            const auto actual{neighbor == invalid_index ? gradient.sample_cell(owner, p, polynomials[owner])
                                                        : gradient.sample_internal_face(face, p, polynomials)};
            compare(actual, reference);
            if (p.y == 0)
                require(actual.value.radial_velocity == 0 && actual.velocity_gradient.axial.y == 0 &&
                            actual.temperature_gradient.y == 0 &&
                            actual.velocity_gradient.radial_velocity_over_radius == actual.velocity_gradient.radial.y,
                        "Axis limits must hold exactly, including the radial quotient.");
        }
    }
}

void test_revolved_polynomials_and_walls()
{
    for (const auto topology : {EulerTubeCells::Quad, EulerTubeCells::Triangle, EulerTubeCells::Mixed})
        for (const auto boundary : {PhysicalBoundaryRow::Value, PhysicalBoundaryRow::NormalDerivative})
        {
            check_polynomial({topology, 0.3, 0.25, 0.8, 0.05}, PhysicalGradientBasis::Affine, Profile::Affine,
                             boundary);
            check_polynomial({topology, 0, 0.18, 1.0, 0.04}, PhysicalGradientBasis::AxisParity, Profile::Parity,
                             boundary);
        }
    check_polynomial({EulerTubeCells::Mixed, 0, 0, 0, 0}, PhysicalGradientBasis::AxisParity, Profile::Constant,
                     PhysicalBoundaryRow::Value);
}

void test_invalid_stencils_points_and_views()
{
    auto mesh{make_mesh(1, {EulerTubeCells::Quad})};
    const AxisymmetricGeometry geometry{mesh};
    require_throws<std::invalid_argument>(
        [&] { (void)AxisymmetricPhysicalGradients{geometry, PhysicalGradientBasis::Affine}; },
        "An affine fit cannot supply axis limits.");
    require_throws<std::runtime_error>(
        [&] { (void)AxisymmetricPhysicalGradients{geometry, PhysicalGradientBasis::AxisParity}; },
        "A rank-deficient fit must fail.");
    const auto rows{boundary_rows(geometry, PhysicalBoundaryRow::Value)};
    const AxisymmetricPhysicalGradients gradient{geometry, PhysicalGradientBasis::AxisParity,
                                                 PhysicalGradientWeight::Uniform, rows};
    std::array<PhysicalGradientPolynomial, 1> output{{{{4, 5, 6}, {}, {}, {}}}};
    std::array<PhysicalPrimitives, 1> bad{{{0, 0, 0}}};
    const auto bc{boundary_values(mesh, gradient, rows, Profile::Constant)};
    require_throws<std::invalid_argument>([&] { gradient.fit_into(bad, output, bc); }, "Zero temperature accepted.");
    require(output[0].center.temperature == 6, "Input rejection changed output.");
    const std::span<const PhysicalPrimitives> overlapping{&output[0].center, 1};
    require_throws<std::invalid_argument>([&] { gradient.fit_into(overlapping, output, bc); },
                                          "Overlapping views accepted.");
    require_throws<std::invalid_argument>([&] { (void)gradient.sample_internal_face(0, {0.5, 0}, output); },
                                          "Boundary face accepted as internal.");
    require_throws<std::invalid_argument>([&] { (void)gradient.sample_cell(0, {0, -1}, output[0]); },
                                          "Negative radius.");
    require_throws<std::invalid_argument>(
        [&] { (void)gradient.sample_cell(0, {0, std::numeric_limits<double>::quiet_NaN()}, output[0]); },
        "Nonfinite radius.");
    const auto moved{std::move(mesh)};
    require_throws<std::exception>([&] { (void)gradient.sample_cell(0, {0.5, 0}, output[0]); },
                                   "Moved mesh borrow still used.");
    require(moved.cell_count() == 1, "Unexpected mesh cardinality.");
}

void test_primitive_proxy()
{
    const auto mesh{make_mesh(1, {EulerTubeCells::Quad})};
    ConservativeField field(mesh.cell_count());
    set_exact_conservative_mean(mesh, 0, Profile::Parity, field);
    std::array<PhysicalPrimitives, 1> proxy;
    decode_physical_primitives(field, CaloricallyPerfectGas{1.5, 1.0}, proxy);
    const auto actual_mean{analytical_mean(mesh, 0, Profile::Parity)};
    require(std::abs(proxy[0].radial_velocity - actual_mean.radial_velocity) > 1e-4,
            "Velocity proxy must exercise covariance.");
    require(std::abs(proxy[0].temperature - actual_mean.temperature) > 1e-4,
            "Temperature proxy must exercise covariance.");
    require_throws<std::invalid_argument>(
        [&] { decode_physical_primitives(field, CaloricallyPerfectGas{1.5, 1.0}, {}); },
        "A wrong output size must be rejected before decoding.");
}

void test_two_ring_expansion()
{
    const auto mesh{make_mesh(4, {EulerTubeCells::Triangle})};
    const AxisymmetricGeometry geometry{mesh};
    const AxisymmetricPhysicalGradients gradient{geometry, PhysicalGradientBasis::AxisParity};
    require(std::ranges::any_of(gradient.metrics(), [](const auto metric) { return metric.rows > metric.first_rows; }),
            "An underdetermined corner must use the explicitly expanded stencil.");
    std::vector<PhysicalPrimitives> means(mesh.cell_count());
    std::vector<PhysicalGradientPolynomial> polynomials(mesh.cell_count());
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
        means[cell] = analytical_mean(mesh, cell, Profile::Parity);
    gradient.fit_into(means, polynomials);
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto point{gradient.geometry().volume_centers()[cell]};
        compare(gradient.sample_cell(cell, point, polynomials[cell]), exact(point, Profile::Parity));
    }
}
} // namespace

int main()
{
    int failures{};
    failures +=
        cfd::test::run_test("affine and parity moments at Gauss points and walls", test_revolved_polynomials_and_walls);
    failures += cfd::test::run_test("fit/domain/view contracts", test_invalid_stencils_points_and_views);
    failures += cfd::test::run_test("primitive proxy from analytical conservative mean", test_primitive_proxy);
    failures += cfd::test::run_test("two-ring expansion at an underdetermined corner", test_two_ring_expansion);
    return cfd::test::finish_tests(failures, "axisymmetric physical gradients");
}
