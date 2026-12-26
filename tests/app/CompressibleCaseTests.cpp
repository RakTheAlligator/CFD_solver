#include "cfd/compressible/solvers/AxisymmetricNavierStokesSolver.hpp"
#include "cfd/configuration/CompressibleCase.hpp"
#include "support/TestUtils.hpp"

#include <algorithm>
#include <array>
#include <cstdlib>
#include <fstream>
#include <span>
#include <tuple>

namespace
{
using namespace cfd;
using namespace cfd::configuration;
using cfd::test::read_text_file;
using cfd::test::require;
using cfd::test::require_throws_with_message;
namespace fs = std::filesystem;

class TestCaseDirectory
{
  public:
    explicit TestCaseDirectory(const fs::path &source)
    {
        auto pattern{(fs::temp_directory_path() / "cfd-compressible-case.XXXXXX").string()};
        if (mkdtemp(pattern.data()) == nullptr)
            throw std::runtime_error("Unable to create isolated case fixture.");
        path_ = pattern;
        try
        {
            fs::copy(source, path_, fs::copy_options::recursive);
        }
        catch (...)
        {
            remove();
            throw;
        }
    }

    ~TestCaseDirectory()
    {
        remove();
    }

    TestCaseDirectory(const TestCaseDirectory &) = delete;
    TestCaseDirectory &operator=(const TestCaseDirectory &) = delete;
    TestCaseDirectory(TestCaseDirectory &&) = delete;
    TestCaseDirectory &operator=(TestCaseDirectory &&) = delete;

    [[nodiscard]] const fs::path &path() const noexcept
    {
        return path_;
    }

    void replace(const fs::path &file, std::string_view from, std::string_view to) const
    {
        auto text{read_text_file(path_ / file)};
        const auto position{text.find(from)};
        require(position != std::string::npos, "Fixture edit target not found.");
        text.replace(position, from.size(), to);
        std::ofstream out(path_ / file);
        out.exceptions(std::ios::failbit | std::ios::badbit);
        out << text;
    }

  private:
    void remove() const noexcept
    {
        std::error_code error;
        fs::remove_all(path_, error);
    }

    fs::path path_;
};

const fs::path fixtures{CFD_COMPRESSIBLE_CASE_FIXTURES};
const fs::path thermo{"constant/thermophysicalProperties"};
const fs::path bc_file{"constant/boundaryConditions"};
const fs::path schemes{"system/fvSchemes"};
const fs::path solution{"system/fvSolution"};

void require_parameter_match(const Parameter &a, const Parameter &b)
{
    require(std::tie(a.file, a.key, a.type, a.description, a.units, a.constraint, a.active_when, a.qualification,
                     a.value, a.default_value, a.input_line, a.active, a.required, a.derived) ==
                std::tie(b.file, b.key, b.type, b.description, b.units, b.constraint, b.active_when, b.qualification,
                         b.value, b.default_value, b.input_line, b.active, b.required, b.derived),
            "Resolved parameter metadata or value differs for " + a.key);
    require(std::ranges::equal(a.choices, b.choices,
                               [](const auto &left, const auto &right) {
                                   return left.name == right.name && left.qualification == right.qualification;
                               }),
            "Resolved choices differ for " + a.key);
}

void equal_transient_fields(const ConservativeField &a, const ConservativeField &b)
{
    require(std::ranges::equal(a.density(), b.density()), "Density changed.");
    require(std::ranges::equal(a.momentum_x(), b.momentum_x()), "Axial momentum changed.");
    require(std::ranges::equal(a.momentum_r(), b.momentum_r()), "Radial momentum changed.");
    require(std::ranges::equal(a.total_energy_density(), b.total_energy_density()), "Total energy changed.");
}

void check_euler()
{
    const TestCaseDirectory input{CFD_EULER_TRANSIENT_CASE};
    input.replace(thermo, "equations Euler;", "");
    const auto legacy{read_euler_case(input.path())};
    const auto common{read_compressible_case(input.path())};
    require(std::holds_alternative<EulerModel>(common.physics()), "An omitted equations key must select Euler.");
    require(legacy.settings().gas.gamma() == common.settings().gas.gamma() &&
                legacy.settings().gas.gas_constant() == common.settings().gas.gas_constant(),
            "Euler gas settings changed.");
    require(legacy.parameters().size() == common.parameters().size(), "Different number of Euler parameters.");
    for (const auto &p : legacy.parameters())
    {
        const auto rows{common.parameters()};
        const auto match{std::ranges::find_if(
            rows, [&](const auto &candidate) { return candidate.key == p.key && candidate.file == p.file; })};
        require(match != rows.end(), "Missing shared Euler parameter.");
        // The common inspector advertises the experimental physical model at its own entry point.
        if (p.key == "physics/equations")
            require(p.value == match->value && p.default_value == match->default_value && match->input_line == 0,
                    "The default Euler physics changed.");
        else
            require_parameter_match(p, *match);
    }
    require(!legacy.settings().uniform_tensor && common.settings().output.final_checkpoint,
            "Euler case defaults changed.");
    const auto mesh{build_euler_case_mesh(common.settings().mesh, common.settings().uniform_tensor).mesh};
    require_throws_with_message<std::invalid_argument>([&] { (void)common.resolve_viscous_patches(mesh); },
                                                       "Euler cases have no viscous",
                                                       "Viscous setup is inactive in Euler.");
}

void check_euler_methods()
{
    const fs::path transient_case{CFD_EULER_TRANSIENT_CASE};
    using Flux = EulerNumericalFlux;
    constexpr std::array candidates{std::pair{"Rusanov", Flux::Rusanov}, std::pair{"HLLC", Flux::Hllc},
                                    std::pair{"HLLE", Flux::Hlle}, std::pair{"SLAU2", Flux::Slau2},
                                    std::pair{"AUSMPlusUp", Flux::AusmPlusUp}};
    for (const auto &[name, flux] : candidates)
    {
        const TestCaseDirectory input{transient_case};
        std::string selection{"flux " + std::string{name} + ";"};
        if (flux == Flux::AusmPlusUp)
            selection += " referenceMach 0.1;";
        input.replace(schemes, "flux HLLC;", selection);
        if (flux != Flux::Hllc)
            input.replace(schemes, "fallback Rusanov;", "");
        input.replace(solution, "SSP-RK2", "ForwardEuler");
        const auto config{read_compressible_case(input.path())};
        const auto &options{std::get<TransientCaseOptions>(config.settings().solver).solver};
        require(options.flux.method == flux && options.time_integrator == EulerTimeIntegrator::ForwardEuler &&
                    options.limiter.method == ReconstructionLimiter::NishikawaR3 &&
                    options.positivity == EulerPositivity::ConservativeContraction,
                "The common reader changed a historical convective or time choice.");
    }

    const TestCaseDirectory steady{transient_case.parent_path() / "eulerTubeSteady"};
    const auto plain{read_compressible_case(steady.path())};
    require(std::get<EulerLocalSteadyOptions>(plain.settings().solver).method ==
                EulerLocalSteadyMethod::ForwardEulerLocal,
            "The historical default steady direction changed.");
    steady.replace(solution, "CFL 0.5;", "method ScalarLUSGS; CFL 2;");
    const auto lusgs{read_compressible_case(steady.path())};
    require(std::get<EulerLocalSteadyOptions>(lusgs.settings().solver).method == EulerLocalSteadyMethod::ScalarLUSGS,
            "The common reader must retain ScalarLUSGS for Euler.");
    steady.replace(solution, "method ScalarLUSGS; CFL 2;", "CFL 0.5;");
    steady.replace(solution, "solver { regime Steady; }",
                   "solver { regime Steady; } residualSmoothing { type ImplicitJacobi; coefficient 0.17; sweeps 2; }");
    const auto irs{read_compressible_case(steady.path())};
    const auto &steady_options{std::get<EulerLocalSteadyOptions>(irs.settings().solver)};
    require(steady_options.residual_smoothing.method == EulerResidualSmoothing::ImplicitJacobi &&
                steady_options.residual_smoothing.coefficient == .17,
            "The common reader must retain Euler IRS settings.");

    const TestCaseDirectory parity{transient_case};
    parity.replace(schemes, "flux HLLC;\n    fallback Rusanov;", "flux Rusanov;");
    parity.replace(schemes, "convection", "boundaryReconstruction { type MeanVariance; patches \"wall\"; } convection");
    parity.replace("system/meshDict", "size 0.12;", "size 0.12; uniformTensor true;");
    const auto mean_variance{read_compressible_case(parity.path())};
    require(std::get<TransientCaseOptions>(mean_variance.settings().solver).solver.boundary_reconstruction.type ==
                EulerBoundaryReconstruction::MeanVariance,
            "The common reader must retain Euler MeanVariance.");
}

void exercise_solver(const CompressibleCase &config, const bool open, const bool zero_transport = false)
{
    const auto &s{config.settings()};
    const auto &physics{std::get<LaminarNavierStokesModel>(config.physics())};
    const auto &time{std::get<TransientCaseOptions>(s.solver)};
    const auto mesh{build_euler_case_mesh(s.mesh, s.uniform_tensor).mesh};
    const auto walls{config.resolve_viscous_patches(mesh)};
    const auto bcs{resolve_euler_boundaries(mesh, s.boundaries)};
    for (const auto &group : mesh.boundary_groups())
    {
        const auto &patch{walls.at(group.id)};
        require(viscous_patch_compatible(bcs[group.id], patch), "Incorrect patch grouping.");
        if (group.name == "axis")
            require(std::holds_alternative<ViscousAxis>(patch), "Expected regular axis in ID order.");
        if (group.name == "inlet" && !open)
            require(std::get<IsothermalWall>(std::get<NoSlipWall>(patch).thermal).temperature == 320,
                    "Lost isothermal boundary data.");
        if (group.name == "outlet" && open)
            require(std::get<ViscousOpenBoundary>(patch) == ViscousOpenBoundary::Outlet, "Lost open outlet law.");
    }
    const ConservativeField initial{mesh.cell_count(), s.gas.to_conservative(s.initialization.uniform)};
    const NavierStokesSetup setup{mesh,
                                  s.gas,
                                  bcs,
                                  physics.transport,
                                  {walls, physics.wall_normal_gradient},
                                  time.solver,
                                  physics.temperature_contract};
    AxisymmetricNavierStokesSolver solver{setup, initial};
    const auto limit{solver.evaluate_step_limit()};
    const auto &accepted{solver.step(time.final_time)};
    require(accepted.accepted_steps == 1 && accepted.time == time.final_time && accepted.rejected_steps == 0,
            "The resolved options did not produce the configured short step.");
    if (zero_transport)
    {
        AxisymmetricEulerSolver euler{mesh, initial, s.gas, bcs, time.solver};
        require(euler.step(time.final_time) == accepted && std::isinf(limit.diffusive) &&
                    solver.transport_workspace_bytes() == 0,
                "The zero-transport control changed the Euler path.");
        equal_transient_fields(euler.state(), solver.state());
    }
    else
        require(std::isfinite(limit.diffusive) && limit.diffusive > 0 && solver.transport_workspace_bytes() > 0,
                "Molecular transport was not activated.");
}

void check_closed_configuration()
{
    const auto config{read_compressible_case(fixtures / "closed")};
    const auto again{read_compressible_case(fixtures / "closed")};
    require(std::ranges::equal(config.parameters(), again.parameters(),
                               [](const auto &first, const auto &second) {
                                   require_parameter_match(first, second);
                                   return true;
                               }),
            "The resolved NS records must be deterministic and independent.");
    const auto &physics{std::get<LaminarNavierStokesModel>(config.physics())};
    require(physics.transport.dynamic_viscosity() == 0.002 && physics.transport.thermal_conductivity() == .05 &&
                physics.wall_normal_gradient == WallNormalGradient::PolynomialMoments &&
                config.settings().gas.gamma() == 1.33 && config.settings().gas.gas_constant() == 290 &&
                std::get<TransientCaseOptions>(config.settings().solver).solver.time_integrator ==
                    EulerTimeIntegrator::SspRk2,
            "Lost the selected model, gas or numerical settings.");
    exercise_solver(config, false);
    require_throws_with_message<std::runtime_error>([&] { (void)read_euler_case(config.directory()); }, "viscous",
                                                    "The Euler entry must reject NS.");
}

void install_open_case(const fs::path &directory)
{
    fs::copy_file(fixtures / "open/fvSchemes", directory / schemes, fs::copy_options::overwrite_existing);
    fs::copy_file(fixtures / "open/boundaryConditions", directory / bc_file, fs::copy_options::overwrite_existing);
}

void check_open_configuration()
{
    const TestCaseDirectory input{fixtures / "closed"};
    install_open_case(input.path());
    input.replace(solution, "SSP-RK2", "ForwardEuler");
    input.replace(thermo, "k 0.05", "k 0");
    const auto config{read_compressible_case(input.path())};
    const auto &physics{std::get<LaminarNavierStokesModel>(config.physics())};
    require(
        physics.wall_normal_gradient == WallNormalGradient::ProjectedOwner &&
            physics.transport.dynamic_viscosity() == 0.002 && physics.transport.thermal_conductivity() == 0 &&
            !physics.transport.prandtl_number(config.settings().gas.specific_heat_capacities().at_constant_pressure) &&
            std::get<TransientCaseOptions>(config.settings().solver).solver.time_integrator ==
                EulerTimeIntegrator::ForwardEuler,
        "Lost open-case data or the zero-conductivity contract.");
    exercise_solver(config, true);

    input.replace(bc_file, "type PressureOutlet; pressure 101325; viscous { mechanical Outlet; }",
                  "type Farfield; state { density 1.2; velocityX 0.8; velocityR 0; pressure 101325; } "
                  "viscous { mechanical Farfield; }");
    const auto farfield{read_compressible_case(input.path())};
    const auto &s{farfield.settings()};
    const auto grid{build_euler_case_mesh(s.mesh, s.uniform_tensor).mesh};
    const auto patches{farfield.resolve_viscous_patches(grid)};
    for (const auto &group : grid.boundary_groups())
        if (group.name == "outlet")
            require(std::get<ViscousOpenBoundary>(patches.at(group.id)) == ViscousOpenBoundary::Farfield,
                    "Farfield must preserve the paired viscous law.");
}

void check_transport_control()
{
    const TestCaseDirectory input{fixtures / "closed"};
    input.replace(thermo, "mu 0.002", "mu 0");
    const auto heat_only{read_compressible_case(input.path())};
    require(std::get<LaminarNavierStokesModel>(heat_only.physics()).transport.thermal_conductivity() == .05,
            "Conduction must remain independent of viscosity.");
    exercise_solver(heat_only, false);
    input.replace(thermo, "k 0.05", "k 0");
    require_throws_with_message<std::runtime_error>([&] { (void)read_compressible_case(input.path()); },
                                                    "explicit verification profile",
                                                    "Zero transport is reserved for explicit verification.");
    exercise_solver(read_compressible_case(input.path(), CompressibleCaseUse::Verification), false, true);
    input.replace(schemes, "viscous {", "viscous { temperatureEvaluation ConstantTransport;");
    require_throws_with_message<std::runtime_error>(
        [&] { (void)read_compressible_case(input.path(), CompressibleCaseUse::Verification); },
        "active molecular transport", "ConstantTransport is an admissibility policy for active viscous assembly.");
}

void check_geometry_preparation()
{
    const auto prepare = [](const fs::path &directory) {
        const auto config{read_compressible_case(directory)};
        const auto &s{config.settings()};
        const auto &physics{std::get<LaminarNavierStokesModel>(config.physics())};
        const auto mesh{build_euler_case_mesh(s.mesh, s.uniform_tensor).mesh};
        const auto walls{config.resolve_viscous_patches(mesh)};
        const auto bcs{resolve_euler_boundaries(mesh, s.boundaries)};
        const ConservativeField initial{mesh.cell_count(), s.gas.to_conservative(s.initialization.uniform)};
        const AxisymmetricNavierStokesSolver solver{mesh,
                                                    initial,
                                                    s.gas,
                                                    bcs,
                                                    physics.transport,
                                                    {walls, physics.wall_normal_gradient},
                                                    std::get<TransientCaseOptions>(s.solver).solver};
        (void)solver;
    };

    const TestCaseDirectory open{fixtures / "closed"};
    install_open_case(open.path());
    open.replace(bc_file, "directionR 0;", "directionR 0.1;");
    require_throws_with_message<std::invalid_argument>([&] { prepare(open.path()); }, "regular where it meets the axis",
                                                       "The prepared axis corner must reject prescribed radial flow.");

    const TestCaseDirectory solid{fixtures / "closed"};
    solid.replace(bc_file, "thermal Adiabatic;", "thermal Isothermal; temperature 330;");
    require_throws_with_message<std::invalid_argument>([&] { prepare(solid.path()); }, "corner or seam",
                                                       "The prepared corner must reject inconsistent temperatures.");
}

struct InvalidInput
{
    fs::path file;
    std::string_view before, after, diagnostic;
};

void check_rejections()
{
    const std::array invalid{
        InvalidInput{thermo, "NavierStokesLaminar", "Other", "physics/equations"},
        InvalidInput{thermo, "model Constant", "model Sutherland", "transport/model"},
        InvalidInput{thermo, "mu 0.002", "mu -1", "transport/mu"},
        InvalidInput{thermo, "k 0.05", "k -1", "transport/k"},
        InvalidInput{thermo, "k 0.05", "k nan", "transport/k"},
        InvalidInput{thermo, "k 0.05;", "", "required parameter is missing"},
        InvalidInput{thermo, "mu 0.002;", "mu 0.002; mu 0.003;", "Duplicate"},
        InvalidInput{thermo, "k 0.05;", "k 0.05; diffusion 3;", "unknown parameter or block"},
        InvalidInput{thermo, "NavierStokesLaminar", "Euler", "unknown parameter or block"},
        InvalidInput{bc_file, "temperature 320", "temperature 0", "strictly positive"},
        InvalidInput{bc_file, "temperature 320", "temperature inf", "temperature"},
        InvalidInput{bc_file, "thermal Isothermal", "thermal Adiabatic", "parameter is inactive"},
        InvalidInput{bc_file, "mechanical Axis;", "mechanical NoSlip; thermal Adiabatic;", "incompatible"},
        InvalidInput{bc_file, "mechanical Axis;", "mechanical Axis; thermal Adiabatic;", "parameter is inactive"},
        InvalidInput{bc_file, "mechanical Axis;", "mechanical Farfield;", "incompatible"},
        InvalidInput{bc_file, "mechanical Axis;", "", "required parameter is missing"},
        InvalidInput{solution, "regime Transient", "regime Steady", "solver/regime"},
        InvalidInput{solution, "solver { regime Transient; }",
                     "solver { regime Transient; } residualSmoothing { type ImplicitJacobi; }",
                     "parameter is inactive"},
        InvalidInput{schemes, "flux Rusanov", "flux HLLE", "convection/flux"},
        InvalidInput{schemes, "reconstruction Constant", "reconstruction AxisParity", "convection/reconstruction"},
        InvalidInput{schemes, "wallNormalGradient PolynomialMoments",
                     "wallNormalGradient PolynomialMoments; fake Option", "unknown parameter or block"},
        InvalidInput{"system/meshDict", "uniformTensor true", "uniformTensor false", "require a uniform tensor"},
        InvalidInput{"system/controlDict", "type Uniform", "type InitializeFrom", "initialization/file"},
        InvalidInput{"system/controlDict", "type Uniform", "type Restart", "initialization/file"},
        InvalidInput{"system/controlDict", "initialization { type Uniform; }",
                     "initialization { type Uniform; } output { stopAfter 2; }", "output/stopAfter"},
    };
    for (const auto &scenario : invalid)
    {
        const TestCaseDirectory input{fixtures / "closed"};
        input.replace(scenario.file, scenario.before, scenario.after);
        require_throws_with_message<std::runtime_error>(
            [&] { (void)read_compressible_case(input.path()); }, scenario.diagnostic,
            "Expected invalid configuration for " + std::string{scenario.after});
    }
    const TestCaseDirectory open{fixtures / "closed"};
    install_open_case(open.path());
    open.replace(schemes, "ProjectedOwner", "OneCell");
    require_throws_with_message<std::runtime_error>([&] { (void)read_compressible_case(open.path()); },
                                                    "require ProjectedOwner",
                                                    "A tensor-normal wall method must reject open viscous boundaries.");
}
} // namespace

int main()
{
    const int failures{test::run_test("Historical Euler defaults and shared settings", check_euler) +
                       test::run_test("Historical Euler method catalogue", check_euler_methods) +
                       test::run_test("Closed laminar case and deterministic resolution", check_closed_configuration) +
                       test::run_test("Open laminar case and ForwardEuler", check_open_configuration) +
                       test::run_test("Independent transport and zero-transport control", check_transport_control) +
                       test::run_test("Mesh-dependent preparation", check_geometry_preparation) +
                       test::run_test("Invalid configurations", check_rejections)};
    return test::finish_tests(failures, "compressible configuration");
}
