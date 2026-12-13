#include "../support/TestUtils.hpp"
#include "compressible/support/EulerRpaExploratory.hpp"
#include "compressible/support/EulerRpaInitialization.hpp"
#include "compressible/support/EulerSteadyArguments.hpp"

#include "cfd/geometry/AxisymmetricGeometry.hpp"

#include <array>
#include <bit>
#include <cstdint>
#include <limits>

namespace
{
using cfd::test::require;
using cfd::test::require_near;
using cfd::test::require_throws;
using Model = cfd::verification::EulerRpaModel;

std::array<std::uint64_t, 4> bits(const cfd::ConservativeState &state)
{
    return {std::bit_cast<std::uint64_t>(state.density), std::bit_cast<std::uint64_t>(state.momentum_x),
            std::bit_cast<std::uint64_t>(state.momentum_r), std::bit_cast<std::uint64_t>(state.total_energy_density)};
}

cfd::MeshBuildResult nozzle(const bool named_wall = true)
{
    auto raw{cfd::verification::make_euler_tube(4, 2)};
    if (named_wall)
        raw.boundary_groups[1].name = "inner_wall"; // Deliberately not boundary ID 2.
    for (auto &point : raw.nodes)
        point.y *= .1 + .2 * std::abs(point.x - .5);
    return cfd::build_mesh(std::move(raw));
}

void test_quasi1d_geometry_totals_branches_and_exterior()
{
    const auto built{nozzle()};
    const auto &mesh{built.mesh};
    const cfd::AxisymmetricGeometry geometry{mesh};
    const std::array<cfd::Index, 8> regions{2, 1, 1, 1, 3, 4, 1, 5};
    for (const double gamma : {1.4, Model::gamma})
    {
        const cfd::CaloricallyPerfectGas gas{gamma, Model::gas_constant};
        const double p0{Model::total_pressure()}, t0{Model::total_temperature()};
        cfd::ConservativeField field{mesh.cell_count()};
        for (cfd::Index cell = 0; cell < field.size(); ++cell)
            field.set_state(cell, gas.to_conservative({1 + .1 * static_cast<double>(cell), 2, -3, 10000}));
        const cfd::ConservativeField original{field};
        const auto result{cfd::verification::initialize_rpa_quasi1d(mesh, regions, gas, p0, t0, field)};
        require_near(result.throat_x, .5, 0, "Minimum wall radius at known throat plane.");
        require_near(result.throat_radius, .1, 0, "Known throat radius.");
        require_near(result.critical_area, .01 * std::numbers::pi, 2e-15, "Disk throat area.");
        double section_area{};
        for (cfd::Index face = 0; face < mesh.face_count(); ++face)
        {
            const auto nodes{mesh.faces()[face].node_ids};
            if (mesh.nodes()[nodes[0]].x == .5 && mesh.nodes()[nodes[1]].x == .5)
            {
                const auto surface{geometry.face_area_vectors()[face]};
                section_area += std::hypot(surface.x, surface.y);
            }
        }
        require_near(result.critical_area, section_area, 2e-15, "Actual revolved throat section.");
        // Independent sonic state: critical flow = rho_star * sound_speed_star * disk area.
        const double tstar{2 * t0 / (gamma + 1)}, pstar{p0 * std::pow(tstar / t0, gamma / (gamma - 1))};
        const double expected_flow{(pstar / (gas.gas_constant() * tstar)) *
                                   std::sqrt(gamma * gas.gas_constant() * tstar) * (.01 * std::numbers::pi)};
        require_near(result.critical_mass_flow, expected_flow, 3e-14, "Critical flow from independent sonic state.");
        bool subsonic{}, supersonic{};
        for (cfd::Index cell = 0; cell < field.size(); ++cell)
        {
            if (regions.at(cell) != 1)
            {
                require(bits(field.state(cell)) == bits(original.state(cell)), "Exterior conservative bits changed.");
                continue;
            }
            const auto value{gas.evaluate(field.state(cell))};
            const auto &p{value.primitive};
            const double t{value.thermodynamics.temperature}, mach{p.velocity_x / value.thermodynamics.sound_speed};
            const double x{mesh.cell_centers()[cell].x};
            require(p.density > 0 && p.pressure > 0 && t > 0 && p.velocity_r == 0, "Admissible axial state.");
            require(std::isfinite(field.state(cell).total_energy_density), "Finite conservative energy.");
            if (x < .5)
            {
                require(mach > 0 && mach < 1, "Upstream branch must be subsonic.");
                subsonic = true;
            }
            else
            {
                require(mach > 1, "Downstream branch must be supersonic.");
                supersonic = true;
            }
            const double theta{1 + (gamma - 1) * mach * mach / 2};
            require_near(t + p.velocity_x * p.velocity_x / (2 * gamma * gas.gas_constant() / (gamma - 1)), t0, 3e-14,
                         "Total enthalpy / temperature.");
            require_near(p.pressure * std::pow(theta, gamma / (gamma - 1)), p0, 3e-14, "Total pressure.");
            const double radius{.1 + .2 * std::abs(x - .5)}, area{std::numbers::pi * radius * radius};
            const double area_ratio{std::pow(2 * theta / (gamma + 1), (gamma + 1) / (2 * (gamma - 1))) / mach};
            require_near(area / (.01 * std::numbers::pi), area_ratio, 3e-14, "Area-Mach equation, both branches.");
            require_near(field.state(cell).momentum_x * area, expected_flow, 3e-14, "Analytical axial mass flow.");
        }
        require(subsonic && supersonic, "Both branches must be exercised.");
    }
}

void test_uniform_historical_state_is_bit_exact()
{
    auto raw{cfd::verification::make_euler_tube(4, 1)};
    for (auto &point : raw.nodes)
    {
        point.x *= 2;
        point.y *= .02;
    }
    const auto built{cfd::build_mesh(std::move(raw))};
    const cfd::RpaNozzleDomain domain{.inner_wall = {{0, .1}, {.5, .05}, {1, .1}},
                                      .outer_wall = {{0, .12}, {1, .12}},
                                      .curve_junctions = {},
                                      .throat = {.5, .05},
                                      .downstream_x = 2,
                                      .farfield_radius = 1};
    const cfd::RpaRegionLayout layout{domain, {.band_thickness_factor = .5, .plume_outlet_radius_factor = 6}};
    const auto ambient{Model::ambient(300, 0, 0)};
    const cfd::CaloricallyPerfectGas gas{Model::gamma, Model::gas_constant};
    cfd::ConservativeField field{4};
    std::array<double, 4> regions{};
    require(cfd::verification::initialize_rpa(built.mesh, layout, ambient, field, regions) == 2,
            "Historical partition must be retained.");
    for (cfd::Index cell = 0; cell < field.size(); ++cell)
    {
        const auto expected{gas.to_conservative(cell < 2 ? Model::hot() : ambient)};
        require(bits(field.state(cell)) == bits(expected), "Historical uniform conservative state changed.");
        require(regions.at(cell) == (cell < 2 ? 1 : 3), "Historical region label changed.");
    }
}

void test_ambient_cli_and_historical_arguments()
{
    using cfd::verification::parse_euler_steady_arguments;
    const std::array<std::string_view, 10> historical{"driver", "steady", "rpa", "new output",       ".5",
                                                      "100000", "20",     "110", "case with spaces", "quasi1d"};
    const auto old{parse_euler_steady_arguments(historical)};
    require(std::ranges::equal(old.positional, historical) && !old.ambient_pressure_supplied,
            "Historical positional arguments must be retained verbatim.");
    const cfd::CaloricallyPerfectGas gas{Model::gamma, Model::gas_constant};
    const auto expected{gas.to_conservative({1e-4 / (414.2 * 300), 0, 0, 1e-4})};
    require(bits(gas.to_conservative(Model::ambient(300, 0, 0, old.ambient_pressure))) == bits(expected),
            "No-option ambient must retain historical conservative bits.");
    for (const cfd::Index size : {cfd::Index{8}, cfd::Index{9}, cfd::Index{10}})
        require(std::ranges::equal(parse_euler_steady_arguments(std::span{historical}.first(size)).positional,
                                   std::span{historical}.first(size)),
                "Legacy required/case/initialization positional forms.");
    std::vector<std::string_view> args(historical.begin(), historical.end());
    args.insert(args.end(), {"--ambient-pressure", "1000"});
    const auto parsed{parse_euler_steady_arguments(args)};
    require(parsed.ambient_pressure == 1000 && parsed.ambient_pressure_supplied &&
                std::ranges::equal(parsed.positional, historical),
            "Explicit pressure must not change the historical options.");
    for (const std::string_view valid : {"1e-310", "1e-200", "1e200"})
    {
        args.back() = valid;
        const auto pressure{parse_euler_steady_arguments(args).ambient_pressure};
        require(pressure > 0 && std::isfinite(pressure), "Representable small/large EOS states accepted.");
    }
    for (const std::string_view invalid : {"0", "-1", "nan", "inf", "-inf", "1000Pa", "", "1e-9999", "1e9999",
                                           "4.9406564584124654e-324", "1.7976931348623157e308"})
    {
        args.back() = invalid;
        require_throws<std::invalid_argument>([&] { (void)parse_euler_steady_arguments(args); },
                                              "Malformed/nonfinite/nonpositive/unrepresentable ambient.");
    }
    args.back() = "1000";
    args.insert(args.end(), {"--ambient-pressure", "1000"});
    require_throws<std::invalid_argument>([&] { (void)parse_euler_steady_arguments(args); }, "Duplicate option.");
    args.resize(historical.size() + 1);
    require_throws<std::invalid_argument>([&] { (void)parse_euler_steady_arguments(args); }, "Missing pressure.");
    args.push_back("1000");
    args[2] = "tube";
    require_throws<std::invalid_argument>([&] { (void)parse_euler_steady_arguments(args); }, "RPA-only flag.");
}

void test_ambient_pressure_all_regions_farfields_and_engine_bits()
{
    const cfd::CaloricallyPerfectGas gas{Model::gamma, Model::gas_constant};
    const auto ambient{Model::ambient(300, 0, 0, 1000)};
    require_near(ambient.density, 1000 / (414.2 * 300), 1e-15, "Ambient density from independent ideal gas law.");
    const auto evaluated{gas.evaluate(gas.to_conservative(ambient))};
    require_near(evaluated.primitive.pressure, 1000, 2e-15, "Selected absolute pressure.");
    require_near(evaluated.thermodynamics.temperature, 300, 2e-15, "Exterior temperature.");
    require(ambient.velocity_x == 0 && ambient.velocity_r == 0, "Stationary ambient.");
    const std::array<cfd::BoundaryGroup, 8> groups{{{0, "inlet"},
                                                    {1, "axis"},
                                                    {2, "inner_wall"},
                                                    {3, "outer_wall"},
                                                    {4, "nozzle_lip"},
                                                    {5, "farfield_upstream"},
                                                    {6, "farfield_radial"},
                                                    {7, "farfield_downstream"}}};
    const auto conditions{cfd::verification::rpa_euler_conditions(groups, ambient)};
    for (cfd::Index id = 5; id < 8; ++id)
    {
        require(conditions[id] == cfd::EulerBoundaryConditionType::Farfield, "Do not replace Farfield by outlet.");
        require(bits(gas.to_conservative(conditions.condition(id).prescribed_state())) ==
                    bits(gas.to_conservative(ambient)),
                "All three Farfields must use the same selected reservoir.");
    }
    // Tiny disconnected probe cells exercise each actual geometric region, without any Euler advancement.
    const cfd::RpaNozzleDomain domain{.inner_wall = {{0, .1}, {.5, .05}, {1, .1}},
                                      .outer_wall = {{0, .12}, {1, .12}},
                                      .curve_junctions = {},
                                      .throat = {.5, .05},
                                      .downstream_x = 2,
                                      .farfield_radius = 1};
    const cfd::RpaRegionLayout layout{domain, {.band_thickness_factor = .5, .plume_outlet_radius_factor = 6}};
    cfd::RawMeshData raw;
    raw.boundary_groups = {{0, "probe"}};
    raw.cell_node_offsets = {0};
    for (const cfd::Point2 center : {cfd::Point2{.25, .01}, {.25, .13}, {1.5, .1}, {.25, .25}, {.25, .9}})
    {
        const auto n{raw.nodes.size()};
        raw.nodes.insert(raw.nodes.end(), {{center.x - .001, center.y - .001},
                                           {center.x + .001, center.y - .001},
                                           {center.x + .001, center.y + .001},
                                           {center.x - .001, center.y + .001}});
        raw.cell_nodes.insert(raw.cell_nodes.end(), {n, n + 1, n + 2, n + 3});
        raw.cell_node_offsets.push_back(raw.cell_nodes.size());
        raw.cell_types.push_back(cfd::CellType::Quadrilateral);
        for (cfd::Index j = 0; j < 4; ++j)
            raw.boundary_edges.push_back({{n + j, n + (j + 1) % 4}, 0});
    }
    const auto probes{cfd::build_mesh(std::move(raw))};
    cfd::ConservativeField field{5};
    std::array<double, 5> labels{};
    (void)cfd::verification::initialize_rpa(probes.mesh, layout, ambient, field, labels);
    for (cfd::Index cell = 0; cell < 5; ++cell)
    {
        require(labels.at(cell) == static_cast<double>(cell + 1), "All five actual geometric regions exercised.");
        require(bits(field.state(cell)) == bits(gas.to_conservative(cell == 0 ? Model::hot() : ambient)),
                "Every exterior region must use the selected ambient.");
    }
    const auto built{nozzle()};
    const std::array<cfd::Index, 8> regions{2, 1, 1, 1, 3, 4, 1, 5};
    cfd::ConservativeField old{8, gas.to_conservative(Model::ambient(300, 0, 0))};
    cfd::ConservativeField selected{8, gas.to_conservative(ambient)};
    for (auto *state : {&old, &selected})
        (void)cfd::verification::initialize_rpa_quasi1d(built.mesh, regions, gas, Model::total_pressure(),
                                                        Model::total_temperature(), *state);
    for (cfd::Index cell = 0; cell < 8; ++cell)
        require(bits(selected.state(cell)) ==
                    (regions.at(cell) == 1 ? bits(old.state(cell)) : bits(gas.to_conservative(ambient))),
                "Quasi1D ENGINE bits independent of ambient; exterior preserved.");
}

void test_invalid_initialization_inputs()
{
    const auto built{nozzle()}, unnamed{nozzle(false)};
    const cfd::CaloricallyPerfectGas gas{Model::gamma, Model::gas_constant};
    const std::array<cfd::Index, 8> regions{1, 1, 1, 1, 2, 3, 4, 5};
    cfd::ConservativeField field{8, gas.to_conservative(Model::ambient(300, 0, 0))};
    for (const double invalid :
         {0.0, -1.0, std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()})
    {
        require_throws<std::invalid_argument>(
            [&] { (void)cfd::verification::initialize_rpa_quasi1d(built.mesh, regions, gas, invalid, 300, field); },
            "Invalid total pressure.");
        require_throws<std::invalid_argument>(
            [&] { (void)cfd::verification::initialize_rpa_quasi1d(built.mesh, regions, gas, 1e6, invalid, field); },
            "Invalid total temperature.");
    }
    require_throws<std::invalid_argument>(
        [&] {
            (void)cfd::verification::initialize_rpa_quasi1d(built.mesh, std::span{regions}.first(7), gas, 1e6, 300,
                                                            field);
        },
        "Invalid region cardinality.");
    cfd::ConservativeField short_field{7};
    require_throws<std::invalid_argument>(
        [&] { (void)cfd::verification::initialize_rpa_quasi1d(built.mesh, regions, gas, 1e6, 300, short_field); },
        "Invalid field cardinality.");
    require_throws<std::invalid_argument>(
        [&] { (void)cfd::verification::initialize_rpa_quasi1d(unnamed.mesh, regions, gas, 1e6, 300, field); },
        "Missing wall name.");
    const std::array<cfd::Index, 8> exterior{2, 2, 3, 3, 4, 4, 5, 5};
    require_throws<std::invalid_argument>(
        [&] { (void)cfd::verification::initialize_rpa_quasi1d(built.mesh, exterior, gas, 1e6, 300, field); },
        "No Engine cells.");
}
} // namespace

int main()
{
    int failures{};
    failures +=
        cfd::test::run_test("ambient pressure CLI and legacy arguments", test_ambient_cli_and_historical_arguments);
    failures += cfd::test::run_test("ambient regions/BC and unchanged quasi1D ENGINE",
                                    test_ambient_pressure_all_regions_farfields_and_engine_bits);
    failures += cfd::test::run_test("quasi1d geometry, totals, branches and exterior",
                                    test_quasi1d_geometry_totals_branches_and_exterior);
    failures += cfd::test::run_test("uniform historical conservative bits", test_uniform_historical_state_is_bit_exact);
    failures += cfd::test::run_test("invalid quasi1d data", test_invalid_initialization_inputs);
    return cfd::test::finish_tests(failures, "RPA initialization");
}
