#include "cfd/compressible/solvers/AxisymmetricEulerSolver.hpp"
#include "support/EulerGeometricWallCases.hpp"

#include <iomanip>

namespace
{
using namespace cfd;
using namespace cfd::verification;
using namespace cfd::verification::all_mach;

void closed_mms(const EulerNumericalFlux flux, const double mach)
{
    constexpr Index n{16}, steps{256};
    constexpr double end{.125};
    const auto built{wall_mesh(n, n)};
    const auto &mesh{built.mesh};
    const Reference ref{mesh, Profile{false, mach}, wall_gas};
    for (const auto type : {EulerBoundaryReconstruction::None, EulerBoundaryReconstruction::MeanVariance})
    {
        AxisymmetricEulerOptions options{.time_integrator = EulerTimeIntegrator::SspRk2,
                                         .spatial_mode = EulerSpatialDiscretization::PolynomialParity,
                                         .positivity = EulerPositivity::ConservativeContraction,
                                         .flux = {flux}};
        if (type == EulerBoundaryReconstruction::MeanVariance)
            options.boundary_reconstruction = {type, {"left", "right", "wall"}};
        AxisymmetricEulerSolver run{mesh, ref.means, wall_gas, wall_boundaries(), options, ref.sources};
        const auto initial{values(run.diagnostics().integrals)};
        Values integrated{};
        EulerPositivityDiagnostics contraction;
        for (Index step = 1; step <= steps; ++step)
        {
            const double target{end * static_cast<double>(step) / steps};
            const auto &d{run.step(target)};
            require_wall(d.time == target && d.accepted_steps == step && d.rejected_steps == 0,
                         "The native step failed the shared fixed time sequence.");
            contraction.accumulate(d.positivity);
            Values rate{};
            for (const auto &source : ref.sources)
                add_weighted(rate, values(source), 1);
            add_weighted(rate, values(d.boundary_outflow_rate), -1);
            rate[2] += d.radial_pressure_source_rate;
            add_weighted(integrated, rate, d.time_step);
        }
        const auto defect{subtract(subtract(values(run.diagnostics().integrals), initial), integrated)};
        require_wall(maximum_absolute(defect) < 2e-12L, "The native SSP-RK2 ledger did not close.");
        const auto volumes{run.geometry().cell_volumes()};
        long double v{};
        std::array<long double, 3> errors{};
        for (Index c = 0; c < run.state().size(); ++c)
        {
            const auto q{wall_gas.evaluate(run.state().state(c)).primitive};
            const auto e{wall_gas.evaluate(ref.means.state(c)).primitive};
            const std::array d{(q.pressure - e.pressure) / (mach * mach), (q.velocity_x - e.velocity_x) / mach,
                               (q.velocity_r - e.velocity_r) / mach};
            for (Index k = 0; k < d.size(); ++k)
                errors.at(k) += volumes[c] * d.at(k) * d.at(k);
            v += volumes[c];
        }
        std::cout << "mms," << static_cast<int>(flux) << ',' << mach << ',' << static_cast<int>(type);
        for (const auto squared : errors)
            std::cout << ',' << std::sqrt(squared / v);
        std::cout << ',' << contraction.corrected_cells;
        print_values(defect);
        std::cout << '\n';
    }
}
} // namespace

int main()
try
{
    std::cout << std::scientific << std::setprecision(17);
    for (const auto flux : {EulerNumericalFlux::Slau2, EulerNumericalFlux::Rusanov})
        for (const auto mach : {.001, .01})
            closed_mms(flux, mach);
}
catch (const std::exception &error)
{
    std::cerr << error.what() << '\n';
    return 1;
}
