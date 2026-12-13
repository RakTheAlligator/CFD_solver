#include "../support/MeshFixtures.hpp"
#include "../support/TestUtils.hpp"
#include "cfd/compressible/reconstruction/AxisymmetricEulerReconstruction.hpp"
#include "cfd/geometry/AxisymmetricGeometry.hpp"
#include "cfd/mesh/Mesh.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "common/VolumeErrorNorms.hpp"
#include "compressible/support/AxisymmetricEulerManufactured.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

namespace
{

using namespace cfd;
using namespace cfd::verification;
using cfd::test::require;
using cfd::test::require_near;
using cfd::test::require_throws;
using cfd::test::require_throws_with_message;
constexpr double tolerance{2e-13};
constexpr auto pi{std::numbers::pi_v<long double>};
constexpr std::array topologies{std::pair{"quad", EulerTubeCells::Quad}, std::pair{"tri", EulerTubeCells::Triangle},
                                std::pair{"tri-reversed", EulerTubeCells::TriangleReversed},
                                std::pair{"hybrid", EulerTubeCells::AxialHybrid},
                                std::pair{"hybrid-reversed", EulerTubeCells::AxialHybridReversed}};

ConservativeState state(const MmsComponents &q)
{
    return {static_cast<double>(q[0]), static_cast<double>(q[1]), static_cast<double>(q[2]), static_cast<double>(q[3])};
}

MmsComponents values(const ConservativeState &u)
{
    return {u.density, u.momentum_x, u.momentum_r, u.total_energy_density};
}

template <typename Field> ConservativeField project(const Mesh &mesh, const Field &field)
{
    ConservativeField means{mesh.cell_count()};
    for (Index cell = 0; cell < means.size(); ++cell)
        means.set_state(cell, state(integrate_axisymmetric_cell<4>(mesh, cell, field).volume_average()));
    return means;
}

struct FaceSample
{
    Point2 point;
    double area_weight{};
};

std::array<FaceSample, 2> face_samples(const Mesh &mesh, const Index face)
{
    const auto ids{mesh.faces()[face].node_ids};
    const auto a{mesh.nodes()[ids[0]]}, b{mesh.nodes()[ids[1]]};
    const double ds{mesh.face_lengths()[face] / 2};
    const double offset{1 / (2 * std::sqrt(3.0))};
    const auto sample = [&](const double s) {
        const Point2 point{std::lerp(a.x, b.x, s), std::lerp(a.y, b.y, s)};
        return FaceSample{point, static_cast<double>(2 * pi * point.y * ds)};
    };
    return {sample(.5 - offset), sample(.5 + offset)};
}

void check_geometry(const Mesh &mesh, const AxisymmetricGeometry &geometry,
                    const AxisymmetricReconstructionGeometry &moments)
{
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto integral{integrate_axisymmetric_cell<3>(mesh, cell, [](const long double x, const long double r) {
            return std::array{x, r, 1 + .2L * x + .3L * r};
        })};
        const auto center{moments.volume_centers()[cell]};
        const auto planar{mesh.cell_centers()[cell]};
        const auto reference{integral.volume_average()};
        require_near(center.x, static_cast<double>(reference[0]), tolerance, "Axial volume center");
        require_near(center.y, static_cast<double>(reference[1]), tolerance, "Radial volume center");
        require_near(planar.x, static_cast<double>(integral.meridional[0] / integral.area), tolerance,
                     "Axial planar center");
        require_near(planar.y, static_cast<double>(integral.meridional[1] / integral.area), tolerance,
                     "Radial planar center");
        const double affine_pressure_integral{geometry.cell_radial_source_coefficients()[cell] *
                                              (1 + .2 * planar.x + .3 * planar.y)};
        require_near(affine_pressure_integral, static_cast<double>(2 * pi * integral.meridional[2]), tolerance,
                     "Affine pressure source moment");
    }

    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto [a, b]{face_samples(mesh, face)};
        const auto &center{moments.surface_centers()[face]};
        const double area{a.area_weight + b.area_weight};
        require(center.has_value() == (area > 0), "Weighted face center exists exactly off axis");
        if (center.has_value())
        {
            require_near(center->x, (a.area_weight * a.point.x + b.area_weight * b.point.x) / area, tolerance,
                         "Axial revolution-face center");
            require_near(center->y, (a.area_weight * a.point.y + b.area_weight * b.point.y) / area, tolerance,
                         "Radial revolution-face center");
        }
    }
}

struct ReproductionError
{
    double gradient{}, point{}, mean{};
};

template <typename Field>
ReproductionError check_affine(const Mesh &mesh, const AxisymmetricEulerReconstruction &reconstruction,
                               const ConservativeField &means, const Field &field, const MmsComponents &expected_dx,
                               const MmsComponents &expected_dr, const double allowed_error)
{
    ReproductionError error{};
    const auto check = [](const MmsComponents &actual, const MmsComponents &expected, const double allowed,
                          double &max_error) {
        for (Index k = 0; k < actual.size(); ++k)
        {
            const auto abs_error{std::abs(actual[k] - expected[k])};
            const auto scale{std::max({1.0L, std::abs(actual[k]), std::abs(expected[k])})};
            require(std::isfinite(abs_error) && abs_error <= allowed * scale,
                    "Constant/affine reconstruction mismatch");
            max_error = std::max(max_error, static_cast<double>(abs_error));
        }
    };
    std::vector<ConservativeGradient> gradients(means.size());
    reconstruction.compute_gradients(means, gradients);
    for (Index cell = 0; cell < means.size(); ++cell)
    {
        const auto mean{means.state(cell)};
        const auto &gradient{gradients[cell]};
        check(values(gradient.dx), expected_dx, allowed_error, error.gradient);
        check(values(gradient.dr), expected_dr, allowed_error, error.gradient);
        const auto evaluate = [&](const long double x, const long double r) {
            return values(
                reconstruction.evaluate(cell, mean, gradient, {static_cast<double>(x), static_cast<double>(r)}));
        };
        const auto offsets{mesh.cell_node_offsets()};
        for (const auto face : mesh.cell_faces().subspan(offsets[cell], offsets[cell + 1] - offsets[cell]))
            for (const auto &sample : face_samples(mesh, face))
                check(evaluate(sample.point.x, sample.point.y), field(sample.point.x, sample.point.y), allowed_error,
                      error.point);
        const auto projected{integrate_axisymmetric_cell<4>(mesh, cell, evaluate).volume_average()};
        check(projected, values(mean), tolerance, error.mean);
    }
    return error;
}

void test_geometry_and_affine()
{
    constexpr MmsComponents intercept{1, .3L, 0, 3}, dx{.2L, -.1L, .4L, .1L}, dr{.3L, .25L, -.2L, .4L};
    constexpr ConservativeState constant_state{1, .25, 0, 3};
    const auto affine_field = [&](const long double x, const long double r) {
        MmsComponents u{};
        for (Index k = 0; k < u.size(); ++k)
            u[k] = intercept[k] + dx[k] * x + dr[k] * r;
        return u;
    };
    for (const auto &[name, topology] : topologies)
    {
        for (const bool axis : {false, true})
        {
            constexpr Index n{8};
            const auto built{build_mesh(make_axisymmetric_mms_case(n, axis, topology).mesh)};
            const auto &mesh{built.mesh};
            const AxisymmetricGeometry geometry{mesh};
            const AxisymmetricEulerReconstruction reconstruction{geometry};
            check_geometry(mesh, geometry, reconstruction.geometry());
            const ConservativeField constant_means{mesh.cell_count(), constant_state};
            const auto constant{check_affine(
                mesh, reconstruction, constant_means, [&](long double, long double) { return values(constant_state); },
                {}, {}, 0)};
            for (const auto mode : {EulerAxisReconstruction::Regular, EulerAxisReconstruction::PolynomialParity})
            {
                const AxisymmetricEulerReconstruction with_parity{geometry, mode};
                (void)check_affine(
                    mesh, with_parity, constant_means, [&](long double, long double) { return values(constant_state); },
                    {}, {}, 0);
            }
            const auto affine{
                check_affine(mesh, reconstruction, project(mesh, affine_field), affine_field, dx, dr, tolerance)};
            std::cout << "reproduction," << name << ',' << axis << ',' << constant.gradient << ',' << constant.point
                      << ',' << constant.mean << ',' << affine.gradient << ',' << affine.point << ',' << affine.mean
                      << '\n';
        }
    }
    auto skewed{make_euler_tube(8, 8, EulerTubeCells::AxialHybrid)};
    for (auto &point : skewed.nodes)
    {
        const auto [x, r]{point};
        point = {x + .18 * r + .07 * x * r, r * (1 + .12 * x)};
    }
    const auto built{build_mesh(std::move(skewed))};
    const AxisymmetricGeometry geometry{built.mesh};
    const AxisymmetricEulerReconstruction reconstruction{geometry};
    check_geometry(built.mesh, geometry, reconstruction.geometry());
    const auto skewed_affine{
        check_affine(built.mesh, reconstruction, project(built.mesh, affine_field), affine_field, dx, dr, tolerance)};
    std::cout << "reproduction,skewed-hybrid,1,,,," << skewed_affine.gradient << ',' << skewed_affine.point << ','
              << skewed_affine.mean << '\n';
}

MmsComponents regular_field(const long double x, const long double r)
{
    return {1 + .2L * x + .3L * r * r, .3L + .1L * x * x + .2L * r * r, .4L * r, 3 + .14L * x + .11L * r * r};
}

std::array<double, 4> difference(const MmsComponents &a, const MmsComponents &b)
{
    return {static_cast<double>(a[0] - b[0]), static_cast<double>(a[1] - b[1]), static_cast<double>(a[2] - b[2]),
            static_cast<double>(a[3] - b[3])};
}

double max_abs(const std::array<double, 4> &v)
{
    return std::abs(std::ranges::max(v, {}, [](double x) { return std::abs(x); }));
}

void test_first_row()
{
    for (const auto &[name, topology] : topologies)
    {
        for (const Index n : {8, 16, 32})
        {
            const double resolution{static_cast<double>(n)};
            const auto built{build_mesh(make_axisymmetric_mms_case(n, true, topology).mesh)};
            const auto &mesh{built.mesh};
            const AxisymmetricGeometry geometry{mesh};
            const AxisymmetricEulerReconstruction reconstruction{geometry};
            const auto means{project(mesh, regular_field)};
            std::vector<ConservativeGradient> gradients(means.size());
            reconstruction.compute_gradients(means, gradients);
            double max_gradient_error{}, max_value_error{}, max_even_derivative{}, max_axis_shift{};
            for (Index cell = 0; cell < means.size(); ++cell)
            {
                const auto center{reconstruction.geometry().volume_centers()[cell]};
                if (center.y >= 1.0 / resolution)
                    continue;
                const auto &gradient{gradients[cell]};
                max_gradient_error = std::max(
                    {max_gradient_error, max_abs(difference(values(gradient.dx), {.2L, .2L * center.x, 0, .14L})),
                     max_abs(difference(values(gradient.dr), {.6L * center.y, .4L * center.y, .4L, .22L * center.y}))});
                const auto trace{reconstruction.evaluate(cell, means.state(cell), gradient, {center.x, 0})};
                max_value_error =
                    std::max(max_value_error, max_abs(difference(values(trace), regular_field(center.x, 0))));
                max_even_derivative = std::max(max_even_derivative, std::abs(gradient.dr.density));
                max_axis_shift = std::max(max_axis_shift, center.y - mesh.cell_centers()[cell].y);
                require_near(gradient.dx.momentum_r, 0, tolerance, "Odd linear axial derivative");
                require_near(gradient.dr.momentum_r, .4, tolerance, "Odd linear radial derivative");
                require_near(trace.momentum_r, 0, tolerance, "Odd linear trace at the axis");
            }
            require_near(resolution * max_axis_shift, 1.0 / 6, tolerance, "First-row centroid shift");
            std::cout << "axis," << name << ',' << n << ',' << max_gradient_error << ',' << max_value_error << ','
                      << max_even_derivative << ',' << max_axis_shift << '\n';
        }
    }
}

struct ErrorStudy
{
    VolumeErrorAccumulator<4> constant, linear, gradient;
};

MmsComponents mms_field(const long double x, const long double r)
{
    return mms_conservative(mms_primitive(x, r));
}

ConservativeGradient mms_gradient(const Point2 center)
{
    // The MMS conservative components have x-degree <= 3 and r-degree <= 8.
    // Use a degree-eight centered differentiation formula in long double.
    constexpr std::array weights{4 / 5.0L, -1 / 5.0L, 4 / 105.0L, -1 / 280.0L};
    constexpr long double step{1.0L / 128};
    MmsComponents dx{}, dr{};
    for (Index i = 0; i < weights.size(); ++i)
    {
        const long double h{step * (i + 1)};
        const auto xl{mms_field(center.x - h, center.y)}, xr{mms_field(center.x + h, center.y)};
        const auto rl{mms_field(center.x, center.y - h)}, rr{mms_field(center.x, center.y + h)};
        for (Index k = 0; k < dx.size(); ++k)
        {
            dx[k] += weights[i] * (xr[k] - xl[k]) / step;
            dr[k] += weights[i] * (rr[k] - rl[k]) / step;
        }
    }
    return {state(dx), state(dr)};
}

std::array<VolumeErrorNorms, 4> study_mesh(const Index n, const bool axis, const EulerTubeCells topology,
                                           const std::string_view name)
{
    const auto built{build_mesh(make_axisymmetric_mms_case(n, axis, topology).mesh)};
    const auto &mesh{built.mesh};
    const AxisymmetricGeometry geometry{mesh};
    const AxisymmetricEulerReconstruction reconstruction{geometry};
    const auto centers{reconstruction.geometry().volume_centers()};
    const auto means{project(mesh, mms_field)};
    std::vector<ConservativeGradient> gradients(means.size());
    reconstruction.compute_gradients(means, gradients);
    ErrorStudy all{}, boundary{}, interface{}, first_row{};
    bool has_interface{};
    double max_odd_trace{};
    for (Index cell = 0; cell < means.size(); ++cell)
    {
        const auto mean{means.state(cell)};
        const auto exact_gradient{mms_gradient(centers[cell])};
        const auto dx{difference(values(gradients[cell].dx), values(exact_gradient.dx))};
        const auto dr{difference(values(gradients[cell].dr), values(exact_gradient.dr))};
        std::array<double, 4> gradient_error{};
        for (Index k = 0; k < gradient_error.size(); ++k)
            gradient_error[k] = std::hypot(dx[k], dr[k]);
        const auto offsets{mesh.cell_node_offsets()};
        const auto faces{mesh.cell_faces().subspan(offsets[cell], offsets[cell + 1] - offsets[cell])};
        const auto crosses_interface = [&](const Index face) {
            const auto [a, b]{mesh.face_adjacencies()[face]};
            return b != invalid_index && mesh.cell_types()[a] != mesh.cell_types()[b];
        };
        const auto on_boundary = [&](const Index face) { return mesh.face_adjacencies()[face].is_boundary(); };
        const bool at_interface{std::ranges::any_of(faces, crosses_interface)};
        has_interface = has_interface || at_interface;
        const std::array regions{&all, std::ranges::any_of(faces, on_boundary) ? &boundary : nullptr,
                                 at_interface ? &interface : nullptr,
                                 axis && centers[cell].y < 1.0 / static_cast<double>(n) ? &first_row : nullptr};
        for (auto *region : regions)
            if (region != nullptr)
                region->gradient.add(geometry.cell_volumes()[cell], gradient_error);
        for (const auto face : faces)
        {
            for (const auto &[point, area_weight] : face_samples(mesh, face))
            {
                const auto linear{reconstruction.evaluate(cell, mean, gradients[cell], point)};
                if (area_weight == 0)
                {
                    max_odd_trace = std::max(max_odd_trace, std::abs(linear.momentum_r));
                    continue;
                }
                const auto exact{mms_field(point.x, point.y)};
                const auto constant_error{difference(values(mean), exact)},
                    linear_error{difference(values(linear), exact)};
                for (auto *region : regions)
                    if (region != nullptr)
                    {
                        region->constant.add(area_weight, constant_error);
                        region->linear.add(area_weight, linear_error);
                    }
            }
        }
    }
    if (axis)
        std::cout << "mms_axis_trace," << name << ',' << n << ',' << max_odd_trace << '\n';
    for (const auto &[region, study] : {std::pair{"all", &all}, std::pair{"boundary", &boundary},
                                        std::pair{"interface", has_interface ? &interface : nullptr},
                                        std::pair{"axis_row", axis ? &first_row : nullptr}})
    {
        if (study == nullptr)
            continue;
        const auto constant{study->constant.finish()}, linear{study->linear.finish()},
            gradient{study->gradient.finish()};
        for (Index k = 0; k < constant.size(); ++k)
        {
            std::cout << "mms," << name << ',' << axis << ',' << n << ',' << region << ',' << k << ','
                      << constant[k].rms << ',' << linear[k].rms << ',' << gradient[k].rms << ',' << constant[k].linf
                      << ',' << linear[k].linf << ',' << gradient[k].linf << '\n';
            require(linear[k].rms < constant[k].rms, "Linear face reconstruction must improve the MMS error");
        }
    }
    return all.linear.finish();
}

void test_nonaffine_convergence()
{
    for (const auto &[name, topology] : topologies)
        for (const bool axis : {false, true})
        {
            study_mesh(8, axis, topology, name);
            const auto medium{study_mesh(16, axis, topology, name)};
            const auto fine{study_mesh(32, axis, topology, name)};
            for (Index k = 0; k < fine.size(); ++k)
                require(medium[k].rms / fine[k].rms > std::pow(2.0, 1.8),
                        "Expected near-second-order global MMS face values on the finer pair.");
        }
}

void test_invalid_inputs()
{
    const auto require_bad_stencil = [](RawMeshData raw) {
        const auto built{build_mesh(std::move(raw))};
        const AxisymmetricGeometry geometry{built.mesh};
        require_throws_with_message<std::runtime_error>([&] { (void)AxisymmetricEulerReconstruction{geometry}; },
                                                        "cell 0", "Ill-conditioned stencil must fail explicitly.");
    };
    require_bad_stencil(cfd::test::make_single_quadrilateral_raw_mesh());
    require_bad_stencil(make_euler_tube(4, 1));
    auto skewed{make_euler_tube(4, 4)};
    for (auto &point : skewed.nodes)
    {
        point.x += point.y;
        point.y = .25 + 1e-5 * point.y;
    }
    require_bad_stencil(std::move(skewed));

    const auto built{build_mesh(make_euler_tube(4, 4))};
    const AxisymmetricGeometry geometry{built.mesh};
    ConservativeField means{built.mesh.cell_count(), {1, .2, 0, 3}};
    std::vector<ConservativeGradient> gradients(means.size(), {{5, 0, 0, 0}, {}});
    for (const auto mode : {EulerAxisReconstruction::Unconstrained, EulerAxisReconstruction::Regular,
                            EulerAxisReconstruction::PolynomialParity})
    {
        const AxisymmetricEulerReconstruction reconstruction{geometry, mode};
        require_throws<std::invalid_argument>(
            [&] { reconstruction.compute_gradients(ConservativeField{1}, gradients); }, "Mean size mismatch");
        require_throws<std::invalid_argument>([&] { reconstruction.compute_gradients(means, {}); },
                                              "Gradient size mismatch");
        means.momentum_x().back() = std::numeric_limits<double>::quiet_NaN();
        require_throws<std::invalid_argument>([&] { reconstruction.compute_gradients(means, gradients); },
                                              "Nonfinite input");
        require(gradients.front().dx.density == 5, "Invalid input must precede workspace writes");
        means.momentum_x().back() = .2;
    }

    const AxisymmetricEulerReconstruction reconstruction{geometry};
    means.density().front() = -std::numeric_limits<double>::max();
    means.density()[1] = std::numeric_limits<double>::max();
    require_throws<std::runtime_error>([&] { reconstruction.compute_gradients(means, gradients); },
                                       "Gradient overflow");
    require_throws<std::out_of_range>([&] { (void)reconstruction.evaluate(means.size(), {}, {}, {}); }, "Invalid cell");
    require_throws<std::invalid_argument>([&] { (void)reconstruction.evaluate(0, {}, {}, {0, -.1}); },
                                          "Negative radius");
    const double inf{std::numeric_limits<double>::infinity()};
    require_throws<std::invalid_argument>([&] { (void)reconstruction.evaluate(0, {}, {}, {inf, 0}); },
                                          "Nonfinite point");
    require_throws<std::invalid_argument>([&] { (void)reconstruction.evaluate(0, {}, {{inf, 0, 0, 0}, {}}, {}); },
                                          "Nonfinite gradient");
}

} // namespace

int main()
{
    std::cout << std::scientific << std::setprecision(12);
    using cfd::test::run_test;
    const int geometry{run_test("Independent moments and affine reproduction", test_geometry_and_affine)};
    const int axis{run_test("Regular fields in the first axis row", test_first_row)};
    const int mms{run_test("Frozen MMS point and gradient convergence", test_nonaffine_convergence)};
    const int robustness{run_test("Invalid inputs and deficient stencils", test_invalid_inputs)};
    return cfd::test::finish_tests(geometry + axis + mms + robustness, "Axisymmetric Euler reconstruction");
}
