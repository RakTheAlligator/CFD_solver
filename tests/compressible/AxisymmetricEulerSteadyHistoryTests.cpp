#include "../support/TestUtils.hpp"
#include "cfd/compressible/solvers/AxisymmetricEulerSteadySolver.hpp"
#include "cfd/io/VtkWriter.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "compressible/support/EulerTube.hpp"

#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <sstream>

namespace
{
using cfd::test::require;
using Status = cfd::EulerLocalSteadyStatus;
using Type = cfd::EulerBoundaryConditionType;
const cfd::CaloricallyPerfectGas gas{1.4, 1};

auto bits(const cfd::ConservativeState &u)
{
    return std::array{std::bit_cast<std::uint64_t>(u.density), std::bit_cast<std::uint64_t>(u.momentum_x),
                      std::bit_cast<std::uint64_t>(u.momentum_r), std::bit_cast<std::uint64_t>(u.total_energy_density)};
}

void require_same_bits(const cfd::ConservativeField &a, const cfd::ConservativeField &b)
{
    require(a.size() == b.size(), "Snapshot changed field cardinality.");
    for (cfd::Index cell = 0; cell < a.size(); ++cell)
        require(bits(a.state(cell)) == bits(b.state(cell)), "Snapshot changed conservative bits.");
}

class TemporaryDirectory
{
  public:
    TemporaryDirectory()
    {
        const auto token{std::chrono::steady_clock::now().time_since_epoch().count()};
        for (int attempt = 0; attempt < 64; ++attempt)
        {
            path_ = std::filesystem::temp_directory_path() /
                    ("cfd_steady_history_" + std::to_string(token) + "_" + std::to_string(attempt));
            if (std::filesystem::create_directory(path_))
                return;
        }
        throw std::runtime_error("Cannot create steady-history test directory.");
    }

    ~TemporaryDirectory()
    {
        std::error_code ignored;
        std::filesystem::remove_all(path_, ignored);
    }

    TemporaryDirectory(const TemporaryDirectory &) = delete;
    TemporaryDirectory &operator=(const TemporaryDirectory &) = delete;
    TemporaryDirectory(TemporaryDirectory &&) = delete;
    TemporaryDirectory &operator=(TemporaryDirectory &&) = delete;

    const std::filesystem::path &path() const noexcept
    {
        return path_;
    }

  private:
    std::filesystem::path path_;
};

cfd::ConservativeField save_and_read(const cfd::Mesh &mesh, const cfd::ConservativeField &state,
                                     const std::filesystem::path &path)
{
    const std::array names{"rho", "rho_ux", "rho_ur", "rhoE"};
    const std::array scalars{cfd::VtkCellScalarData{names[0], state.density()},
                             cfd::VtkCellScalarData{names[1], state.momentum_x()},
                             cfd::VtkCellScalarData{names[2], state.momentum_r()},
                             cfd::VtkCellScalarData{names[3], state.total_energy_density()}};
    cfd::write_vtu(mesh, path, {.scalars = scalars});
    const auto text{cfd::test::read_text_file(path)};
    cfd::ConservativeField restored{state.size()};
    const std::array components{restored.density(), restored.momentum_x(), restored.momentum_r(),
                                restored.total_energy_density()};
    for (cfd::Index k = 0; k < names.size(); ++k)
    {
        const auto tag{text.find(std::string{"Name=\""} + names.at(k) + '"')};
        require(tag != std::string::npos, "Missing conservative array in snapshot.");
        const auto begin{text.find('>', tag)}, end{text.find("</DataArray>", begin)};
        require(begin != std::string::npos && end != std::string::npos, "Malformed snapshot array.");
        std::istringstream values{text.substr(begin + 1, end - begin - 1)};
        for (auto &value : components.at(k))
            require(static_cast<bool>(values >> value), "Truncated conservative snapshot.");
    }
    require_same_bits(state, restored);
    return restored;
}

cfd::EulerLocalSteadyOptions options()
{
    cfd::EulerLocalSteadyOptions o;
    o.maximum_iterations = 500;
    o.minimum_iterations = 1;
    o.check_interval = 1;
    o.consecutive_checks = 3;
    o.maximum_wall_seconds = 5;
    return o; // All residual/change/balance tolerances and the reduction factor retain their defaults.
}

void test_snapshot_preserves_nontrivial_conservative_bits()
{
    const auto built{cfd::build_mesh(cfd::verification::make_euler_tube(2, 1))};
    cfd::ConservativeField field{2};
    field.set_state(0, {std::nextafter(1.0, 2.0), -.1234567890123456, -0.0, 3.141592653589793});
    field.set_state(1, {2, 1e-200, -1e-180, 1e200});
    for (cfd::Index cell = 0; cell < field.size(); ++cell)
        (void)gas.evaluate(field.state(cell));
    const cfd::ConservativeField before{field};
    const TemporaryDirectory directory;
    const auto restored{save_and_read(built.mesh, field, directory.path() / "conservatives.vtu")};
    require_same_bits(field, restored);
    require_same_bits(field, before);
}

void test_snapshots_preserve_one_continuous_monitor()
{
    const auto built{cfd::build_mesh(cfd::verification::make_euler_tube(1, 1))};
    const cfd::ConservativeField initial{1, gas.to_conservative({1, 0, 0, 1})};
    auto o{options()};
    o.check_interval = 2;
    cfd::AxisymmetricEulerSteadySolver reference{built.mesh, initial, gas, cfd::verification::euler_tube_conditions(),
                                                 o};
    cfd::AxisymmetricEulerSteadySolver saved{built.mesh, initial, gas, cfd::verification::euler_tube_conditions(), o};
    reference.observe();
    saved.observe();
    const TemporaryDirectory directory;
    for (cfd::Index iteration = 1; iteration <= 6; ++iteration)
    {
        const auto a{reference.iterate()}, b{saved.iterate()};
        const cfd::ConservativeField before{saved.state()};
        (void)save_and_read(built.mesh, saved.state(), directory.path() / "saved.vtu");
        require_same_bits(before, saved.state());
        require_same_bits(reference.state(), saved.state());
        require(saved.diagnostics().observation_iteration == b.observation_iteration &&
                    saved.diagnostics().residual_reduction == b.residual_reduction &&
                    saved.diagnostics().status == b.status,
                "Saving must not observe, reset, or advance the monitor.");
        require(a.status == b.status && a.observation_iteration == b.observation_iteration,
                "Snapshots changed the observation/confirmation schedule.");
        require(b.status == (iteration == 6 ? Status::Converged : Status::Running),
                "Three distinct passing checks at 2,4,6 are required, including when saved at odd steps.");
    }
}

void test_restoring_conservatives_does_not_restore_confirmations()
{
    const auto built{cfd::build_mesh(cfd::verification::make_euler_tube(1, 1))};
    const cfd::ConservativeField initial{1, gas.to_conservative({1, 0, 0, 1})};
    const auto o{options()};
    cfd::AxisymmetricEulerSteadySolver continuous{built.mesh, initial, gas, cfd::verification::euler_tube_conditions(),
                                                  o};
    require(continuous.observe().status == Status::Running, "Initial check cannot converge.");
    continuous.iterate();
    require(continuous.iterate().status == Status::Running, "Two confirmations cannot satisfy three checks.");
    const TemporaryDirectory directory;
    const auto field{save_and_read(built.mesh, continuous.state(), directory.path() / "restart.vtu")};
    cfd::AxisymmetricEulerSteadySolver restarted{built.mesh, field, gas, cfd::verification::euler_tube_conditions(), o};
    require_same_bits(continuous.state(), restarted.state());
    require(restarted.observe().status == Status::Running, "Valid restored field is not restored history.");
    for (int repeat = 0; repeat < 5; ++repeat)
        require(restarted.observe().status == Status::Running, "Repeated observation must not fabricate checks.");
    require(continuous.iterate().status == Status::Converged, "Continuous monitor lost its confirmations.");
    require(restarted.iterate().status == Status::Running, "First new check cannot borrow old confirmations.");
    require(restarted.iterate().status == Status::Running, "Second new check is still insufficient.");
    require(restarted.iterate().status == Status::Converged, "Third new distinct check must converge.");
}

void test_restarting_redefines_reduction_and_can_delay_convergence()
{
    const auto built{cfd::build_mesh(cfd::verification::make_euler_tube(1, 1))};
    const cfd::PrimitiveState exact{1, 2, 0, 1};
    const cfd::ConservativeField initial{1, gas.to_conservative({1.05, 2, 0, 1})};
    const cfd::EulerBoundaryConditions bc{
        4, {Type::Axis, Type::SlipWall, cfd::EulerBoundaryCondition::supersonic_inlet(exact), Type::SupersonicOutlet}};
    auto o{options()};
    o.cfl = .5;
    o.reference_density = 1e4; // Synthetic physical scale; convergence tolerances are unchanged.
    cfd::AxisymmetricEulerSteadySolver continuous{built.mesh, initial, gas, bc, o};
    const auto first{continuous.observe()};
    while (continuous.diagnostics().status == Status::Running &&
           continuous.diagnostics().maximum_cell_residual[3] > 1e-6)
        continuous.iterate();
    const auto cut{continuous.diagnostics()};
    require(cut.status == Status::Running && cut.maximum_cell_residual[3] > o.residual_tolerance,
            "Fixture must restart while energy remains unresolved.");
    cfd::AxisymmetricEulerSteadySolver restarted{built.mesh, continuous.state(), gas, bc, o};
    const auto fresh{restarted.observe()};
    require(fresh.maximum_cell_residual == cut.maximum_cell_residual,
            "Same field/geometry must produce the same residual.");
    require(fresh.residual_reduction[3] == 1, "A fresh execution must start with a unit reduction ratio.");
    cfd::test::require_near(cut.residual_reduction[3], cut.maximum_cell_residual[3] / first.maximum_cell_residual[3],
                            2e-15, "Continuous reduction must keep the original reference.");
    while (continuous.diagnostics().status == Status::Running)
    {
        continuous.iterate();
        restarted.iterate();
        require_same_bits(continuous.state(), restarted.state());
    }
    require(continuous.diagnostics().status == Status::Converged, "Synthetic continuous solve must converge.");
    const auto delayed{restarted.diagnostics()};
    require(delayed.status == Status::Running && delayed.maximum_cell_residual[3] <= o.residual_tolerance &&
                delayed.residual_reduction[3] > o.residual_reduction,
            "Reset must still reject insufficient relative reduction even after the absolute test passes.");
    for (cfd::Index k = 0; k < 4; ++k)
        require(delayed.normalized_residual.at(k) <= o.residual_tolerance &&
                    delayed.maximum_cell_residual.at(k) <= o.residual_tolerance &&
                    delayed.stationary_balance.at(k) <= o.balance_tolerance &&
                    delayed.field_change.at(k) <= o.field_change_tolerance &&
                    delayed.maximum_cell_change.at(k) <= o.field_change_tolerance,
                "Fixture must isolate the reduction gate from the other per-equation tests.");
    for (const auto &region : restarted.regional_residuals())
        for (const auto residual : region.normalized_residual)
            require(residual <= o.residual_tolerance, "Fixture must pass every regional test.");
    require(delayed.flow_change <= o.flow_change_tolerance, "Fixture must pass the flow-stability test.");
    require(restarted.solve().status == Status::Converged, "Fixed fresh reference must eventually allow convergence.");
    std::cout << "Synthetic reduction: original convergence=" << continuous.diagnostics().iteration
              << ", restart at=" << cut.iteration
              << ", resumed total=" << cut.iteration + restarted.diagnostics().iteration << '\n';
}

void test_snapshots_preserve_stagnation_history_but_field_restart_does_not()
{
    const auto built{cfd::build_mesh(cfd::verification::make_euler_tube(2, 1))};
    cfd::ConservativeField field{2, gas.to_conservative({1, 0, 0, 1})};
    field.set_state(1, gas.to_conservative({2, 0, 0, 1}));
    auto o{options()};
    o.cfl = 1e-200; // Representable steps, but no representable field change: a true residual plateau.
    o.stagnation_checks = 2;
    cfd::AxisymmetricEulerSteadySolver reference{built.mesh, field, gas, cfd::verification::euler_tube_conditions(), o};
    cfd::AxisymmetricEulerSteadySolver saved{built.mesh, field, gas, cfd::verification::euler_tube_conditions(), o};
    reference.observe();
    saved.observe();
    const TemporaryDirectory directory;
    for (int iteration = 0; iteration < 6; ++iteration)
    {
        require(reference.iterate().status == Status::Running, "Stagnation must require complete windows.");
        require(saved.iterate().status == Status::Running, "Snapshots must not fabricate a terminal result.");
        (void)save_and_read(built.mesh, saved.state(), directory.path() / "plateau.vtu");
    }
    const cfd::ConservativeField accepted{saved.state()};
    cfd::AxisymmetricEulerSteadySolver restarted{built.mesh, accepted, gas, cfd::verification::euler_tube_conditions(),
                                                 o};
    restarted.observe();
    require(reference.solve().status == Status::Stagnated && saved.solve().status == Status::Stagnated &&
                reference.diagnostics().iteration == 8 && saved.diagnostics().iteration == 8,
            "Saving must preserve the reference window and all unproductive-window counters.");
    require(restarted.solve().status == Status::Stagnated && restarted.diagnostics().iteration == 8,
            "A field-only restart must rebuild its own stagnation windows.");
    require_same_bits(field, restarted.state());
    require(restarted.diagnostics().maximum_cell_residual[0] > o.residual_tolerance,
            "A valid constant field in time with unresolved residual must never converge.");
}
} // namespace

int main()
{
    int failures{};
    failures += cfd::test::run_test("Conservative snapshots preserve nontrivial double bits",
                                    test_snapshot_preserves_nontrivial_conservative_bits);
    failures += cfd::test::run_test("Snapshots retain one continuous steady monitor",
                                    test_snapshots_preserve_one_continuous_monitor);
    failures += cfd::test::run_test("Conservative restart does not restore confirmations",
                                    test_restoring_conservatives_does_not_restore_confirmations);
    failures += cfd::test::run_test("Steady reduction reference reset can delay convergence",
                                    test_restarting_redefines_reduction_and_can_delay_convergence);
    failures += cfd::test::run_test("Snapshots preserve stagnation windows, field-only restart resets them",
                                    test_snapshots_preserve_stagnation_history_but_field_restart_does_not);
    return cfd::test::finish_tests(failures, "steady monitor history");
}
