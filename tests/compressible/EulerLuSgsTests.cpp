#include "../support/EulerLuSgsChecks.hpp"
#include "../support/TestUtils.hpp"
#include "cfd/compressible/boundary/EulerSlipWallFlux.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

namespace cfd::test::lusgs
{
using namespace verification::lusgs;

namespace
{
constexpr std::array steps{2e-3, 5e-4, 1.25e-4, 1e-6};

Vector state_scales(const ConservativeState &u, const CaloricallyPerfectGas &gas)
{
    const double a{gas.evaluate(u).thermodynamics.sound_speed}, rho{u.density};
    return {rho, rho * a, rho * a, rho * a * a};
}

void check_physical()
{
    struct Probe
    {
        double gamma{};
        double gas_constant{};
        PrimitiveState q;
        Vector2 normal;
    };

    const std::array probes{
        Probe{1.4, 287, {1.1, 0, 0, 1.0}, {1, 0}},
        Probe{1.4, 287, {1.2, .24, -.35, 1.3}, {.6, .8}},
        Probe{1.67, 2077, {.16, 1580, 720, 78000}, {.8, .6}},
        Probe{1.21, 410, {2e-8, -4.1, 1.3, 2e-9}, {.8, -.6}},
    };
    const Vector direction{.4, -.6, .3, .7};
    std::array<double, steps.size()> errors{};
    double product_error{};
    for (const auto &[gamma, gas_constant, q, normal] : probes)
    {
        const CaloricallyPerfectGas gas{gamma, gas_constant};
        const auto u{gas.to_conservative(q)};
        const auto base{components(u)};
        const auto scales{state_scales(u, gas)};
        const double a{gas.evaluate(u).thermodynamics.sound_speed};
        const Vector out{a * scales};
        const Block matrix{normal_flux_jacobian(u, normal, gas)};
        const auto flux = [&](const Vector &v) {
            return components(compute_physical_euler_flux(state(v), normal, gas));
        };
        std::array<double, steps.size()> local{};
        for (Index k = 0; k < steps.size(); ++k)
        {
            const Block fd{centered(base, scales, steps[k], flux)};
            local[k] = (out.cwiseInverse().asDiagonal() * (fd - matrix) * scales.asDiagonal()).cwiseAbs().maxCoeff();
            errors[k] = std::max(errors[k], local[k]);
        }
        const Block scaled{scales.cwiseInverse().asDiagonal() * matrix * scales.asDiagonal() / a};
        const double magnitude{std::max(1.0, scaled.cwiseAbs().maxCoeff())};
        require(local[2] < .02 * local[0] && local.back() < 2e-7 && local.back() / magnitude < 2e-8,
                "Physical flux multiscale finite differences");
        const Vector perturbation{scales.cwiseProduct(direction)};
        const Vector numerical{(flux(base + steps.back() * perturbation) - flux(base - steps.back() * perturbation)) /
                               (2 * steps.back())};
        product_error =
            std::max(product_error, ((matrix * perturbation - numerical).cwiseQuotient(out)).cwiseAbs().maxCoeff());
        // Test the analytic characteristic polynomial without a separate eigensolver.
        const double w{q.velocity_x * normal.x + q.velocity_r * normal.y};
        for (const double offset : {-1.0, -.3, 0.0, .45, 1.0})
        {
            const double lambda{w / a + offset};
            require_near((scaled - lambda * Block::Identity()).determinant(), offset * offset * (offset * offset - 1),
                         2e-11, "Normalized characteristic polynomial");
        }
    }
    require(product_error < 2e-7, "Physical flux independent Jacobian-vector product");
    std::cout << "physical_fd_max";
    for (const double error : errors)
        std::cout << ',' << error;
    std::cout << "\nphysical_jv_max," << product_error << '\n';
}

Row wave_gradient(const ConservativeState &u, const Vector2 n, const CaloricallyPerfectGas &gas)
{
    const auto [q, properties]{gas.evaluate(u)};
    const double w{q.velocity_x * n.x + q.velocity_r * n.y};
    const Row dw{Row{-w, n.x, n.y, 0} / q.density};
    return std::copysign(1., w) * dw +
           .5 * properties.sound_speed * (pressure_gradient(u, gas) / q.pressure - Row{1 / q.density, 0, 0, 0});
}

void check_faces()
{
    const CaloricallyPerfectGas gas{1.4, 287};
    const Vector2 normal{.6, .8};
    const auto fast{gas.to_conservative({.85, 1.4, .25, 1.25})};
    const auto slow{gas.to_conservative({1.17, .15, -.4, .72})};
    constexpr double area{2.37};
    using Pair = Eigen::Matrix<double, 8, 1>;
    using FaceMatrix = Eigen::Matrix<double, 8, 8>;
    double worst_frozen{}, worst_exact{}, worst_face{};
    for (const bool left_active : {true, false})
    {
        const auto left{left_active ? fast : slow}, right{left_active ? slow : fast};
        const double wave{compute_rusanov_flux(left, right, normal, gas).maximum_wave_speed};
        const auto frozen{frozen_rusanov(left, right, normal, wave, gas)};
        const Vector jump{components(right) - components(left)};
        Eigen::Matrix<double, 4, 8> frozen_matrix, exact_matrix;
        frozen_matrix << frozen.left, frozen.right;
        exact_matrix = frozen_matrix;
        if (left_active)
            exact_matrix.leftCols<4>() -= .5 * jump * wave_gradient(left, normal, gas);
        else
            exact_matrix.rightCols<4>() -= .5 * jump * wave_gradient(right, normal, gas);
        require((frozen_matrix - exact_matrix).norm() > .1, "Frozen and live Rusanov derivatives must differ");
        const auto blocks{implicit_face_blocks(frozen, area)};
        FaceMatrix assembled;
        assembled << blocks.owner_owner, blocks.owner_neighbor, blocks.neighbor_owner, blocks.neighbor_neighbor;
        require((assembled.topRows<4>() + assembled.bottomRows<4>()).isZero(0),
                "Exact cancellation of internal blocks");
        const auto reversed{implicit_face_blocks(frozen_rusanov(right, left, {-normal.x, -normal.y}, wave, gas), area)};
        require((reversed.owner_owner - blocks.neighbor_neighbor).isZero(0) &&
                    (reversed.owner_neighbor - blocks.neighbor_owner).isZero(0),
                "Swapping face ownership and normal changes only block positions");

        Pair base;
        base << components(left), components(right);
        const auto frozen_flux = [&](const Pair &v) -> Vector {
            const Vector fl{components(compute_physical_euler_flux(state(v.head<4>()), normal, gas))};
            const Vector fr{components(compute_physical_euler_flux(state(v.tail<4>()), normal, gas))};
            return .5 * (fl + fr - wave * (v.tail<4>() - v.head<4>()));
        };
        const auto live_flux = [&](const Pair &v) {
            return components(compute_rusanov_flux(state(v.head<4>()), state(v.tail<4>()), normal, gas).flux);
        };
        const auto signed_face = [&](const Pair &v) {
            Pair contribution;
            const Vector integrated{area * frozen_flux(v)};
            contribution << integrated, -integrated;
            return contribution;
        };
        for (const double step : steps)
        {
            const double ferror{
                (frozen_matrix - centered(base, Pair::Ones(), step, frozen_flux)).cwiseAbs().maxCoeff()};
            const double eerror{(exact_matrix - centered(base, Pair::Ones(), step, live_flux)).cwiseAbs().maxCoeff()};
            const double error{(assembled - centered(base, Pair::Ones(), step, signed_face)).cwiseAbs().maxCoeff()};
            const double tolerance{10 * step * step + 3e-9};
            require(ferror < tolerance && eerror < tolerance && error < area * tolerance,
                    "Rusanov face finite differences");
            if (step == steps.back())
            {
                worst_frozen = std::max(worst_frozen, ferror);
                worst_exact = std::max(worst_exact, eerror);
                worst_face = std::max(worst_face, error);
            }
        }
    }
    const auto wall{gas.to_conservative({1.2, -.8, .6, .91})};
    const Block tangent{tangent_slip_wall_jacobian(wall, normal, gas)};
    const auto wall_flux = [&](const Vector &u) {
        return components(compute_euler_slip_wall_flux(state(u), normal, gas).flux);
    };
    const auto pressure_source = [&](const Vector &u) {
        return Vector{0, 0, area * gas.evaluate(state(u)).primitive.pressure, 0};
    };
    double wall_error{}, source_error{};
    for (const double step : steps)
    {
        wall_error = (tangent - centered(components(wall), Vector::Ones(), step, wall_flux)).cwiseAbs().maxCoeff();
        source_error = (pressure_source_jacobian(wall, area, gas) -
                        centered(components(wall), Vector::Ones(), step, pressure_source))
                           .cwiseAbs()
                           .maxCoeff();
        require(wall_error < 3 * step * step + 3e-9 && source_error < 3 * step * step + 3e-9,
                "Tangential wall derivative across both wave branches and integrated pressure Jacobian");
    }
    require_throws<std::invalid_argument>([&] { (void)tangent_slip_wall_jacobian(fast, normal, gas); },
                                          "The tangential wall formula must reject a non-tangential base");
    std::cout << "face_final_frozen,live,integrated,wall,source," << worst_frozen << ',' << worst_exact << ','
              << worst_face << ',' << wall_error << ',' << source_error << '\n';
}

void check_artificial()
{
    Block coupling{Block::Zero()};
    coupling(0, 3) = 1.1;
    coupling(2, 1) = -.41;
    const Block cross{.6 * Block::Identity() - coupling.transpose()};
    const std::array<Block, 3> diagonals{3 * Block::Identity() + coupling, 4 * Block::Identity() + cross,
                                         5 * Block::Identity() - 3 * coupling.transpose()};
    const std::array entries{Coupling{2, 1, cross}, Coupling{0, 1, -cross}, Coupling{1, 0, coupling},
                             Coupling{1, 2, cross + coupling}, Coupling{2, 1, .2 * coupling}};
    check_sweep(diagonals, entries, "artificial");
    const std::array<Block, 1> singular{Block::Zero()};
    require_throws<std::invalid_argument>([&] { (void)BlockLuSgs{singular, {}}; }, "Reject singular LU-SGS diagonal");
    const std::array invalid{Coupling{0, diagonals.size(), coupling}};
    require_throws<std::invalid_argument>([&] { (void)BlockLuSgs{diagonals, invalid}; }, "Reject invalid column index");
    auto nonfinite{diagonals};
    nonfinite.front()(2, 2) = std::numeric_limits<double>::quiet_NaN();
    require_throws<std::invalid_argument>([&] { (void)BlockLuSgs{nonfinite, {}}; }, "Reject nonfinite LU-SGS diagonal");
    require_throws<std::invalid_argument>([&] { BlockLuSgs{diagonals, entries}.apply_in_place({}); },
                                          "Reject incorrect RHS cardinality");
}
} // namespace

void check_sweep(const std::span<const Block> diagonals, const std::span<const Coupling> couplings,
                 const std::string_view label)
{
    const auto size{static_cast<Eigen::Index>(4 * diagonals.size())};
    Eigen::MatrixXd d{Eigen::MatrixXd::Zero(size, size)}, l{d}, u{d};
    std::vector<Coupling> lower;
    for (Index i = 0; i < diagonals.size(); ++i)
    {
        const auto row{static_cast<Eigen::Index>(4 * i)};
        d.block<4, 4>(row, row) = diagonals[i];
    }
    for (const auto &entry : couplings)
    {
        const auto row{static_cast<Eigen::Index>(4 * entry.row)}, col{static_cast<Eigen::Index>(4 * entry.neighbor)};
        (row > col ? l : u).block<4, 4>(row, col) += entry.block;
        if (row > col)
            lower.push_back(entry);
    }
    const Eigen::MatrixXd a{d + l + u};
    const Eigen::MatrixXd normalized_upper{d.fullPivLu().solve(u)};
    const Eigen::MatrixXd p{(d + l) * (Eigen::MatrixXd::Identity(size, size) + normalized_upper)};
    const Eigen::VectorXd rhs{Eigen::VectorXd::LinSpaced(size, -.81, 1.42)};
    std::vector<Vector> forward(diagonals.size()), paired(diagonals.size());
    for (Index i = 0; i < diagonals.size(); ++i)
        forward[i] = rhs.segment<4>(static_cast<Eigen::Index>(4 * i));
    paired = forward;
    BlockLuSgs{diagonals, lower}.apply_in_place(forward);
    BlockLuSgs{diagonals, couplings}.apply_in_place(paired);
    Eigen::VectorXd dense_y(size), dense_x(size);
    for (Index i = 0; i < forward.size(); ++i)
    {
        const auto row{static_cast<Eigen::Index>(4 * i)};
        dense_y.segment<4>(row) = forward[i];
        dense_x.segment<4>(row) = paired[i];
    }
    const double forward_error{(dense_y - (d + l).fullPivLu().solve(rhs)).norm()};
    const double backward_error{(dense_x - (d + u).fullPivLu().solve(d * dense_y)).norm()};
    const double product_defect{(p * dense_x - rhs).norm() / rhs.norm()};
    const double a_defect{(a * dense_x - rhs).norm() / rhs.norm()};
    const double matrix_gap{(p - a).norm() / a.norm()};
    const double exact_gap{(dense_x - a.fullPivLu().solve(rhs)).norm()};
    require(forward_error < 1e-11 && backward_error < 1e-11 && product_defect < 1e-12,
            "Paired sweeps must agree with independent dense solves");
    require((p - a - l * normalized_upper).norm() < 1e-12 && matrix_gap > 1e-6 && exact_gap > 1e-6 && a_defect > 1e-6,
            "Factorization defect and difference from an exact solve of A");
    std::cout << "sweep," << label << ',' << forward_error << ',' << backward_error << ',' << product_defect << ','
              << a_defect << ',' << matrix_gap << ',' << exact_gap << '\n';
}
} // namespace cfd::test::lusgs

int main()
{
    try
    {
        std::cout << std::scientific << std::setprecision(9);
        cfd::test::lusgs::check_physical();
        cfd::test::lusgs::check_faces();
        cfd::test::lusgs::check_artificial();
        cfd::test::lusgs::check_meshes();
    }
    catch (const std::exception &error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
