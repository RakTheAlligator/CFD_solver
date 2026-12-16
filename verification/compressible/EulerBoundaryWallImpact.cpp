#include "support/EulerBoundaryAwareBounds.hpp"

#include <iomanip>
#include <numbers>

namespace
{
using namespace cfd;
using namespace cfd::detail;
using namespace cfd::verification;
using namespace cfd::verification::all_mach;

void impact()
{
    constexpr Index nx{8}, nr{16}, steps{256};
    constexpr double end{.0625};
    const auto built{wall_mesh(nx, nr)};
    const auto &mesh{built.mesh};
    const auto bc{euler_tube_conditions()};
    ConservativeField field{mesh.cell_count()};
    for (Index cell = 0; cell < field.size(); ++cell)
        field.set_state(cell, wall_gas.to_conservative({1, 0, mesh.cell_centers()[cell].y > .75 ? .6 : 0., 1}));
    for (const auto bounds : wall_envelopes)
    {
        BoundaryAwareExperiment experiment{mesh, field, bc, EulerNumericalFlux::Hlle, bounds};
        AxisymmetricEulerSpatialOperator op{mesh,
                                            wall_gas,
                                            bc,
                                            EulerSpatialMode::PolynomialParity,
                                            EulerStencilExtent::Automatic,
                                            {},
                                            EulerPositivity::ConservativeContraction,
                                            {EulerNumericalFlux::Hlle}};
        const AxisymmetricEulerQuadrature rule{op.geometry(), EulerFaceRule::GaussTwoPoint};
        const AxisymmetricEulerLimiter limiter{op.geometry(),
                                               *op.reconstruction(),
                                               rule,
                                               {.method = ReconstructionLimiter::NishikawaR3},
                                               wall_bound_samples(op, bounds)};
        const EulerGradientAdjustment hook{
            [&limiter](const auto &means, auto slopes) { limiter.apply(means, slopes); }};
        EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};
        std::vector<Index> wall_faces;
        for (Index f = 0; f < mesh.face_count(); ++f)
            if (slip_face(op, f))
                wall_faces.push_back(f);
        const auto initial{values(experiment.diagnostics().integrals)};
        Values integrated{};
        double minimum_density{1}, minimum_pressure{1};
        long double step_defect{};
        Index corrections{};
        const auto id{static_cast<int>(bounds)};
        for (Index i = 0; i <= steps; ++i)
        {
            const auto time{end * static_cast<double>(i) / steps};
            if (i != 0)
            {
                const auto &d{experiment.step(time)};
                require_wall(d.time == time && d.accepted_steps == i, "Impact comparison requires matched steps.");
                auto net{values(d.boundary_outflow_rate)};
                for (auto &entry : net)
                    entry = -entry;
                net[2] += d.radial_pressure_source_rate;
                add_weighted(integrated, net, d.time_step);
                minimum_density = std::min(minimum_density, d.minimum_density);
                minimum_pressure = std::min(minimum_pressure, d.minimum_pressure);
                step_defect = std::max(step_defect, maximum_absolute(values(d.balance_error)));
                corrections += d.positivity.corrected_cells;
            }
            op.assemble_traced(experiment.state(), trace, {}, hook);
            long double traction{};
            for (const auto face : wall_faces)
                traction += trace.face_fluxes()[face].momentum_r;
            const auto pw{traction / (2 * std::numbers::pi_v<long double>)};
            std::cout << "wall," << id << ',' << time << ',' << pw << '\n';
            if (i % 16 != 0)
                continue;
            std::array<Values, nr> rings{};
            std::array<long double, nr> volumes{};
            for (Index c = 0; c < mesh.cell_count(); ++c)
            {
                const auto ring{static_cast<Index>(mesh.cell_centers()[c].y * nr)};
                const auto volume{experiment.volumes()[c]};
                add_weighted(rings.at(ring), values(experiment.state().state(c)), volume);
                volumes.at(ring) += volume;
            }
            for (Index r = 0; r < nr; ++r)
            {
                std::cout << "ring," << id << ',' << time << ',' << r;
                for (const auto v : rings.at(r))
                    std::cout << ',' << v / volumes.at(r);
                std::cout << '\n';
            }
        }
        const auto &result{experiment.diagnostics()};
        const auto defect{subtract(subtract(values(result.integrals), initial), integrated)};
        require_wall(maximum_absolute(defect) < 2e-12 && step_defect < 2e-12 && minimum_density > 0 &&
                         minimum_pressure > 0,
                     "A wall impact failed admissibility or conservative balance.");
        std::cout << "impact," << id << ',' << result.accepted_steps << ',' << result.rejected_steps << ','
                  << minimum_density << ',' << minimum_pressure << ',' << corrections << ',' << step_defect;
        print_values(defect);
        std::cout << '\n';
    }
}
} // namespace

int main()
try
{
    std::cout << std::scientific << std::setprecision(17);
    impact();
}
catch (const std::exception &error)
{
    std::cerr << error.what() << '\n';
    return 1;
}
