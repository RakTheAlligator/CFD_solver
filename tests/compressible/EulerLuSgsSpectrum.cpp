#include "../support/EulerLuSgsChecks.hpp"
#include "../support/TestUtils.hpp"
#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"
#include "cfd/mesh/Mesh.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "compressible/support/EulerLuSgsSteady.hpp"
#include "compressible/support/EulerTube.hpp"

#include <Eigen/Eigenvalues>

#include <cmath>
#include <cstdint>
#include <iostream>
#include <numbers>
#include <string_view>
#include <utility>
#include <vector>

namespace cfd::test::lusgs
{
namespace
{
using namespace verification;
using namespace verification::lusgs;

struct FirstOrderBlocks
{
    std::vector<Block> flux_diagonals;
    std::vector<double> scalar_flux_diagonals;
    std::vector<Block> sources;
    std::vector<Coupling> couplings;
};

FirstOrderBlocks linearize(const detail::AxisymmetricEulerSpatialOperator &op, const ConservativeState &u,
                           const CaloricallyPerfectGas &gas, const bool farfield)
{
    const auto &mesh{op.mesh()};
    const auto &geometry{op.geometry()};
    const auto n{mesh.cell_count()};
    FirstOrderBlocks blocks{std::vector<Block>(n, Block::Zero()), std::vector<double>(n), std::vector<Block>(n), {}};
    std::vector<Vector2> signed_face_area(n);
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto [i, j]{mesh.face_adjacencies()[face]};
        const auto surface{geometry.face_area_vectors()[face]};
        const double area{std::hypot(surface.x, surface.y)};
        if (area == 0)
            continue;
        signed_face_area[i].x += surface.x;
        signed_face_area[i].y += surface.y;
        const auto planar{mesh.face_area_vectors()[face]};
        const double length{mesh.face_lengths()[face]};
        const Vector2 normal{planar.x / length, planar.y / length};
        if (j != invalid_index)
        {
            signed_face_area[j].x -= surface.x;
            signed_face_area[j].y -= surface.y;
            const double lambda{compute_rusanov_flux(u, u, normal, gas).maximum_wave_speed};
            const auto implicit{implicit_face_blocks(frozen_rusanov(u, u, normal, lambda, gas), area)};
            blocks.flux_diagonals[i] += implicit.owner_owner;
            blocks.flux_diagonals[j] += implicit.neighbor_neighbor;
            blocks.couplings.push_back({i, j, implicit.owner_neighbor});
            blocks.couplings.push_back({j, i, implicit.neighbor_owner});
            blocks.scalar_flux_diagonals[i] += .5 * area * lambda;
            blocks.scalar_flux_diagonals[j] += .5 * area * lambda;
        }
        else if (mesh.face_boundary_ids()[face] == 1)
        {
            blocks.flux_diagonals[i] += area * tangent_slip_wall_jacobian(u, normal, gas);
            blocks.scalar_flux_diagonals[i] += .5 * area * compute_rusanov_flux(u, u, normal, gas).maximum_wave_speed;
        }
        else if (!farfield)
            blocks.flux_diagonals[i] += area * normal_flux_jacobian(u, normal, gas);
    }
    for (Index i = 0; i < n; ++i)
    {
        const double geometric_coefficient{2 * std::numbers::pi * mesh.cell_areas()[i]};
        require(std::abs(signed_face_area[i].x) < 3e-14, "Axial areas sum to zero");
        require_near(signed_face_area[i].y, geometric_coefficient, 3e-14, "Axisymmetric surface identity");
        require_near(geometry.cell_radial_source_coefficients()[i], geometric_coefficient, 3e-14,
                     "Geometry source pressure area");
        blocks.sources[i] = pressure_source_jacobian(u, geometric_coefficient, gas);
    }
    return blocks;
}

Eigen::VectorXd values(const ConservativeField &field)
{
    Eigen::VectorXd v(static_cast<Eigen::Index>(4 * field.size()));
    for (Index i = 0; i < field.size(); ++i)
        v.segment<4>(static_cast<Eigen::Index>(4 * i)) = components(field.state(i));
    return v;
}

Eigen::MatrixXd residual_jacobian(detail::AxisymmetricEulerSpatialOperator &op, const ConservativeState &u)
{
    ConservativeField field{op.mesh().cell_count(), u};
    const Eigen::VectorXd base{values(field)};
    op.assemble(field);
    require(values(op.assembly().residual()).norm() < 3e-14, "Uniform axial state is stationary");
    const auto evaluate = [&](const Eigen::VectorXd &v) {
        for (Index i = 0; i < field.size(); ++i)
            field.set_state(i, state(v.segment<4>(static_cast<Eigen::Index>(4 * i))));
        op.assemble(field);
        return values(op.assembly().residual());
    };
    const Eigen::VectorXd scales{Eigen::VectorXd::Ones(base.size())};
    const Eigen::MatrixXd coarse{centered(base, scales, 2e-5, evaluate)};
    const Eigen::MatrixXd fine{centered(base, scales, 5e-6, evaluate)};
    require((coarse - fine).norm() / fine.norm() < 6e-5, "Raw residual Jacobian is resolved with two perturbations");
    op.assemble(ConservativeField{field.size(), u});
    return fine;
}

void check_balance(const FirstOrderBlocks &blocks, const Eigen::MatrixXd &raw, const CaloricallyPerfectGas &gas,
                   const std::string_view label)
{
    const auto size{raw.rows()};
    Eigen::MatrixXd approximate{Eigen::MatrixXd::Zero(size, size)};
    const Vector pressure_increment{0, 0, 0, 1 / (gas.gamma() - 1)};
    const Vector axial_increment{.17, .41, 0, -.2};
    const auto n{blocks.sources.size()};
    Eigen::VectorXd pressure(size), axial(size), missing_source(size);
    for (Index i = 0; i < n; ++i)
    {
        const auto row{static_cast<Eigen::Index>(4 * i)};
        approximate.block<4, 4>(row, row) = blocks.sources[i] - blocks.flux_diagonals[i];
        pressure.segment<4>(row) = pressure_increment;
        axial.segment<4>(row) = axial_increment;
        missing_source.segment<4>(row) = -blocks.sources[i] * pressure_increment;
    }
    for (const auto &coupling : blocks.couplings)
        approximate.block<4, 4>(static_cast<Eigen::Index>(4 * coupling.row),
                                static_cast<Eigen::Index>(4 * coupling.neighbor)) -= coupling.block;
    const double balance{(approximate * pressure).norm()};
    require(balance < 3e-14 && (approximate * axial).norm() < 3e-14,
            "Implicit flux and source must cancel for compatible uniform perturbations");
    require((raw * pressure).norm() < 1e-8 && (raw * axial).norm() < 1e-8,
            "Finite differences of the raw operator also preserve uniform balance");
    require(missing_source.norm() > 1, "Deleting the source Jacobian breaks the pressure balance of the approximation");
    const double relative_jacobian_error{(approximate - raw).norm() / raw.norm()};
    require(relative_jacobian_error < 8e-6, "Assembled Jacobian sign and blocks must match the raw constant operator");
    std::cout << "balance," << label << ',' << balance << ',' << (raw * pressure).norm() << ',' << missing_source.norm()
              << ',' << relative_jacobian_error << '\n';
}

enum class Diagonal : std::uint8_t
{
    Scalar,
    BlockExplicitSource,
    BlockImplicitSource,
};

std::string_view name(const Diagonal diagonal)
{
    switch (diagonal)
    {
    case Diagonal::Scalar:
        return "scalar";
    case Diagonal::BlockExplicitSource:
        return "block-explicit-source";
    case Diagonal::BlockImplicitSource:
        return "block-implicit-source";
    }
    throw std::logic_error("Invalid diagonal.");
}

void check_spectrum(const FirstOrderBlocks &blocks, const Eigen::MatrixXd &raw, std::span<const double> wave_sums,
                    const std::string_view label)
{
    const auto n{blocks.sources.size()};
    std::vector<Block> diagonal(n);
    std::vector<Vector> increment(n);
    std::cout << "spectrum_columns,mesh,pseudo_cfl,diagonal,order,alpha,rho\n";
    for (const double cfl : {.5, 2., 8.})
        for (const auto type : {Diagonal::Scalar, Diagonal::BlockExplicitSource, Diagonal::BlockImplicitSource})
            for (const bool reversed : {false, true})
            {
                const auto index = [&](const Index i) { return reversed ? n - 1 - i : i; };
                const auto offset = [](const Index i) { return static_cast<Eigen::Index>(4 * i); };
                for (Index i = 0; i < n; ++i)
                {
                    diagonal[index(i)] = (wave_sums[i] / cfl) * Block::Identity();
                    if (type == Diagonal::Scalar)
                        diagonal[index(i)].diagonal().array() += blocks.scalar_flux_diagonals[i];
                    else
                    {
                        diagonal[index(i)] += blocks.flux_diagonals[i];
                        if (type == Diagonal::BlockImplicitSource)
                            diagonal[index(i)] -= blocks.sources[i];
                    }
                }
                std::vector<Coupling> couplings;
                couplings.reserve(blocks.couplings.size());
                for (const auto &entry : blocks.couplings)
                    couplings.push_back({index(entry.row), index(entry.neighbor), entry.block});
                if (cfl == 2 && type == Diagonal::BlockImplicitSource && !reversed)
                    check_sweep(diagonal, couplings, label);

                const BlockLuSgs pair{diagonal, couplings};
                Eigen::MatrixXd preconditioned(raw.rows(), raw.cols());
                for (Eigen::Index col = 0; col < raw.cols(); ++col)
                {
                    for (Index i = 0; i < n; ++i)
                        increment[index(i)] = raw.block<4, 1>(offset(i), col);
                    pair.apply_in_place(increment);
                    for (Index i = 0; i < n; ++i)
                        preconditioned.block<4, 1>(offset(i), col) = increment[index(i)];
                }
                const Eigen::EigenSolver<Eigen::MatrixXd> spectrum{preconditioned, false};
                require(spectrum.info() == Eigen::Success, "Small dense eigensolve converges");
                const auto &eigenvalues{spectrum.eigenvalues()};
                for (const double alpha : {1., .5})
                {
                    const double radius{(1 + alpha * eigenvalues.array()).abs().maxCoeff()};
                    require(std::isfinite(radius), "Iteration radius must be finite");
                    std::cout << "spectrum," << label << ',' << cfl << ',' << name(type) << ','
                              << (reversed ? "reversed" : "natural") << ',' << alpha << ',' << radius << '\n';
                }
            }
}

void check_experimental_direction(const FirstOrderBlocks &blocks, const detail::AxisymmetricEulerSpatialOperator &op,
                                  const ConservativeState &u, const CaloricallyPerfectGas &gas)
{
    const auto n{op.mesh().cell_count()};
    const auto size{static_cast<Eigen::Index>(4 * n)};
    const auto volumes{op.geometry().cell_volumes()};
    const auto waves{op.assembly().wave_sums()};
    const ConservativeField field{n, u}, zero{n};
    ConservativeField rhs{n};
    std::vector<std::array<double, 4>> output(n);
    std::vector<double> dt(n);
    Eigen::VectorXd b{Eigen::VectorXd::LinSpaced(size, -.8, 1.4)};
    const auto offset = [](const Index i) { return static_cast<Eigen::Index>(4 * i); };
    for (Index i = 0; i < n; ++i)
    {
        dt[i] = 2 * volumes[i] / waves[i];
        rhs.set_state(i, state(b.segment<4>(offset(i))));
    }
    const auto exterior{EulerBoundaryCondition::farfield(gas.evaluate(u).primitive)};
    using Bc = EulerBoundaryConditionType;
    const EulerBoundaryConditions boundaries{4, {Bc::Axis, Bc::SlipWall, exterior, exterior}};
    for (const auto method : {SteadyMethod::Scalar, SteadyMethod::BlockCoupled})
    {
        const bool scalar{method == SteadyMethod::Scalar};
        Eigen::MatrixXd d{Eigen::MatrixXd::Zero(size, size)}, l{d}, upper{d};
        for (Index i = 0; i < n; ++i)
        {
            Block diag{(waves[i] / 2) * Block::Identity()};
            if (scalar)
                diag.diagonal().array() += blocks.scalar_flux_diagonals[i];
            else
                diag += blocks.flux_diagonals[i] - blocks.sources[i];
            d.block<4, 4>(offset(i), offset(i)) = diag;
        }
        for (const auto &entry : blocks.couplings)
            (entry.row > entry.neighbor ? l : upper).block<4, 4>(offset(entry.row), offset(entry.neighbor)) +=
                entry.block;
        const Eigen::MatrixXd p{(d + l) * (Eigen::MatrixXd::Identity(size, size) + d.fullPivLu().solve(upper))};
        SteadyDirection direction{op.geometry(), boundaries, gas, method, false};
        direction.compute(field, rhs, dt, output);
        Eigen::VectorXd actual(size);
        for (Index i = 0; i < n; ++i)
            actual.segment<4>(offset(i)) = Eigen::Map<const Vector>{output[i].data()};
        require((actual - p.fullPivLu().solve(b)).norm() < 2e-12 * (1 + actual.norm()),
                "Prototype mesh sweep agrees with the independent phase-one assembled matrix");
        direction.compute(field, zero, dt, output);
        for (const auto &delta : output)
            require(Eigen::Map<const Vector>{delta.data()}.isZero(0), "Zero residual yields an exactly zero direction");
        for (auto &step : dt)
            step *= 1e-9;
        direction.compute(field, rhs, dt, output);
        for (Index i = 0; i < n; ++i)
        {
            const Vector expected{(dt[i] / volumes[i]) * b.segment<4>(offset(i))};
            require((Eigen::Map<const Vector>{output[i].data()} - expected).norm() < 2e-8 * expected.norm(),
                    "Small local pseudo-steps tend to Forward Euler");
            dt[i] *= 1e9;
        }
    }
}

} // namespace

void check_meshes()
{
    using Type = EulerBoundaryConditionType;
    const CaloricallyPerfectGas gas{1.4, 287};
    const PrimitiveState q{1.0, .35, 0, 1.0};
    const auto u{gas.to_conservative(q)};
    const auto exterior{EulerBoundaryCondition::farfield(q)};
    for (const auto topology : {EulerTubeCells::Quad, EulerTubeCells::AxialHybrid})
    {
        const bool quad{topology == EulerTubeCells::Quad};
        const std::string_view label{quad ? "quad" : "thin-skew-hybrid"};
        auto mesh_data{make_euler_tube(3, 2, topology)};
        if (!quad)
            for (auto &point : mesh_data.nodes)
            {
                if (point.y == .5)
                    point.y = .04;
                if (point.x > 0 && point.x < 1)
                    point.x += .1 * point.y;
            }
        const auto built{build_mesh(std::move(mesh_data))};
        detail::AxisymmetricEulerSpatialOperator transmissive{built.mesh, gas, euler_tube_conditions()};
        check_balance(linearize(transmissive, u, gas, false), residual_jacobian(transmissive, u), gas, label);
        detail::AxisymmetricEulerSpatialOperator farfield{
            built.mesh, gas, {4, {Type::Axis, Type::SlipWall, exterior, exterior}}};
        const Eigen::MatrixXd raw{residual_jacobian(farfield, u)};
        const auto blocks{linearize(farfield, u, gas, true)};
        const auto &geometry{farfield.geometry()};
        double max_ratio{};
        for (Index i = 0; i < built.mesh.cell_count(); ++i)
            max_ratio = std::max(max_ratio, geometry.cell_radial_source_coefficients()[i] / geometry.cell_volumes()[i]);
        std::cout << "max_source_over_volume," << label << ',' << max_ratio << '\n';
        check_experimental_direction(blocks, farfield, u, gas);
        check_spectrum(blocks, raw, farfield.assembly().wave_sums(), label);
    }
}
} // namespace cfd::test::lusgs
