#include "../common/VolumeErrorNorms.hpp"
#include "support/EulerBoundaryAwareMms.hpp"

#include <iomanip>

namespace
{
using namespace cfd;
using namespace cfd::detail;
using namespace cfd::verification;
using namespace cfd::verification::all_mach;
constexpr std::array policies{BoundaryEnvelope::Unlimited, BoundaryEnvelope::Vertex, BoundaryEnvelope::WallPoint,
                              BoundaryEnvelope::ReflectedMean};

void advance(BoundaryAwareExperiment &run, const double end, const Index steps,
             const std::span<const EulerIntegralQuantities> sources = {})
{
    const auto initial{values(run.diagnostics().integrals)};
    Values fixed{}, integrated{};
    for (const auto &source : sources)
        add_weighted(fixed, values(source), 1);
    auto density{run.diagnostics().minimum_density}, pressure{run.diagnostics().minimum_pressure};
    EulerPositivityDiagnostics repairs;
    long double maximum_step_defect{};
    Index substeps{};
    for (Index i = 1; i <= steps; ++i)
    {
        const auto next{end * static_cast<double>(i) / static_cast<double>(steps)};
        while (run.diagnostics().time < next)
        {
            const auto &d{run.step(next)};
            substeps += static_cast<Index>(d.time != next);
            auto rate{subtract(fixed, values(d.boundary_outflow_rate))};
            rate[2] += d.radial_pressure_source_rate;
            add_weighted(integrated, rate, d.time_step);
            density = std::min(density, d.minimum_density);
            pressure = std::min(pressure, d.minimum_pressure);
            repairs.accumulate(d.positivity);
            maximum_step_defect = std::max(maximum_step_defect, maximum_absolute(values(d.balance_error)));
        }
    }
    const auto &d{run.diagnostics()};
    const auto error{subtract(subtract(values(d.integrals), initial), integrated)};
    require_wall(d.time == end && density > 0 && pressure > 0 &&
                     std::max(maximum_step_defect, maximum_absolute(error)) < 2e-12L,
                 "Trajectory did not complete with admissible means and conservative balance.");
    std::cout << "run," << d.time << ',' << d.accepted_steps << ',' << d.rejected_steps << ',' << substeps << ','
              << density << ',' << pressure << ',' << repairs.corrected_cells << ',' << repairs.invalid_face_traces
              << ',' << repairs.invalid_source_traces << ',' << maximum_step_defect;
    print_values(error);
    std::cout << '\n';
}

void mms(const BoundaryMmsFixture fixture, const Index steps)
{
    auto input{make_axisymmetric_mms_case(fixture.n, fixture.axis, fixture.elements)};
    const auto built{build_mesh(std::move(input.mesh))};
    const auto &mesh{built.mesh};
    const auto [means, sources]{boundary_mms_data(mesh)};
    for (const auto policy : policies)
    {
        std::cout << "mms," << fixture.name << ',' << fixture.n << ',' << steps << ',' << static_cast<int>(policy)
                  << '\n';
        BoundaryAwareExperiment run{mesh, means, input.boundaries, EulerNumericalFlux::Rusanov, policy, sources};
        advance(run, .0625, steps, sources);
        require_wall(run.diagnostics().accepted_steps == steps, "Native MMS violated the matched time sequence.");
        std::array<VolumeErrorAccumulator<4>, region_names.size()> norms;
        std::array<Index, region_names.size()> counts{};
        for (Index c = 0; c < means.size(); ++c)
        {
            const auto e{subtract(values(run.state().state(c)), values(means.state(c)))};
            const std::array diff{static_cast<double>(e[0]), static_cast<double>(e[1]), static_cast<double>(e[2]),
                                  static_cast<double>(e[3])};
            const auto mask{regions(mesh.cell_centers()[c], fixture)};
            for (Index group = 0; group < mask.size(); ++group)
                if (mask.at(group))
                {
                    ++counts.at(group);
                    norms.at(group).add(run.volumes()[c], diff);
                }
        }
        for (Index group = 0; group < counts.size(); ++group)
            if (counts.at(group) != 0)
            {
                const auto error{norms.at(group).finish()};
                for (Index field = 0; field < error.size(); ++field)
                    std::cout << "error," << fixture.name << ',' << fixture.n << ',' << steps << ','
                              << static_cast<int>(policy) << ',' << region_names.at(group) << ',' << field << ','
                              << error[field].l1 << ',' << error[field].rms << ',' << error[field].linf << '\n';
            }
    }
}

void jump(const std::string_view problem, const EulerTubeCells elements, const EulerNumericalFlux flux,
          const bool seeded)
{
    constexpr Index nx{80}, nr{4}, steps{400};
    constexpr double end{.05};
    const auto built{wall_mesh(nx, nr, WallShape::Tube, elements)};
    const auto &mesh{built.mesh};
    PrimitiveState left{1, 0, 0, 1}, right{.125, 0, 0, .1};
    if (problem == "lax")
    {
        left = {.445, .698, 0, 3.528};
        right = {.5, 0, 0, .571};
    }
    if (problem == "double-near-vacuum")
    {
        left = {1, -3.70, 0, .4};
        right = {1, 3.70, 0, .4};
    }
    ConservativeField initial{mesh.cell_count()};
    for (Index cell = 0; cell < initial.size(); ++cell)
    {
        const auto [x, r]{mesh.cell_centers()[cell]};
        auto primitive{x < .5 ? left : right};
        if (seeded && x > .5 && x < .5 + 2. / nx)
            primitive.velocity_r = .01 * r * (1 - r * r);
        initial.set_state(cell, wall_gas.to_conservative(primitive));
    }
    const auto bc{euler_tube_conditions()};
    for (const auto policy : wall_envelopes)
    {
        std::cout << "shock," << problem << ',' << static_cast<int>(elements) << ',' << static_cast<int>(flux) << ','
                  << seeded << ',' << static_cast<int>(policy) << ',' << nx << ',' << nr << '\n';
        BoundaryAwareExperiment run{mesh, initial, bc, flux, policy};
        advance(run, end, steps);
        const auto nodes{mesh.cell_nodes()};
        const auto offsets{mesh.cell_node_offsets()};
        double radial_max{};
        for (Index c = 0; c < initial.size(); ++c)
        {
            const auto state{run.state().state(c)};
            const auto primitive{wall_gas.evaluate(state).primitive};
            radial_max = std::max(radial_max, std::abs(primitive.velocity_r));
            const auto center{mesh.cell_centers()[c]};
            std::cout << "cell," << end << ',' << c << ',' << center.x << ',' << center.y << ',' << run.volumes()[c];
            print_values(values(state));
            for (const auto node : nodes.subspan(offsets[c], offsets[c + 1] - offsets[c]))
                std::cout << ',' << mesh.nodes()[node].x << ',' << mesh.nodes()[node].y;
            std::cout << '\n';
        }
        if (problem == "sod" && elements == EulerTubeCells::Quad)
            require_wall(radial_max < 2e-12, "Sod QUAD radial-invariance gate failed.");
    }
}

void radial_impact()
{
    const auto built{wall_mesh(8, 16)};
    const auto &mesh{built.mesh};
    const auto bc{euler_tube_conditions()};
    ConservativeField field{mesh.cell_count()};
    for (Index cell = 0; cell < field.size(); ++cell)
    {
        const auto radius{mesh.cell_centers()[cell].y};
        field.set_state(cell, wall_gas.to_conservative({1, 0, radius > .75 ? .6 : 0., 1}));
    }
    std::optional<ConservativeField> baseline;
    for (const auto policy : wall_envelopes)
    {
        std::cout << "impact," << static_cast<int>(policy) << '\n';
        BoundaryAwareExperiment run{mesh, field, bc, EulerNumericalFlux::Hlle, policy};
        advance(run, .0625, 256);
        if (policy == BoundaryEnvelope::Vertex)
            baseline.emplace(run.state());
        if (!baseline)
            throw std::logic_error("The wall impact requires the Vertex reference first.");
        const auto &reference{*baseline};
        VolumeErrorAccumulator<3> difference;
        double max_axial{};
        for (Index cell = 0; cell < field.size(); ++cell)
        {
            const auto v{wall_gas.evaluate(reference.state(cell)).primitive};
            const auto u{wall_gas.evaluate(run.state().state(cell)).primitive};
            difference.add(run.volumes()[cell],
                           {u.density - v.density, u.velocity_r - v.velocity_r, u.pressure - v.pressure});
            max_axial = std::max(max_axial, std::abs(u.velocity_x));
        }
        std::cout << "impact-difference," << static_cast<int>(policy);
        for (const auto norm : difference.finish())
            std::cout << ',' << norm.rms;
        std::cout << ',' << max_axial << '\n';
    }
}

void closed()
{
    const auto built{wall_mesh(8, 8)};
    const auto &mesh{built.mesh};
    const Profile profile{false, .001};
    const Reference ref{mesh, profile, wall_gas};
    const auto bc{wall_boundaries()};
    for (const auto policy : policies)
    {
        std::cout << "closed," << static_cast<int>(policy) << '\n';
        BoundaryAwareExperiment run{mesh, ref.means, bc, EulerNumericalFlux::Slau2, policy, ref.sources, true};
        advance(run, .0625, 128, ref.sources);
        VolumeErrorAccumulator<3> errors;
        for (Index c = 0; c < run.state().size(); ++c)
        {
            const auto q{wall_gas.evaluate(run.state().state(c)).primitive};
            const auto initial{wall_gas.evaluate(ref.means.state(c)).primitive};
            errors.add(run.volumes()[c],
                       {(q.pressure - initial.pressure) / 1e-6, (q.velocity_x - initial.velocity_x) / .001,
                        (q.velocity_r - initial.velocity_r) / .001});
        }
        std::cout << "closed-error," << static_cast<int>(policy);
        for (const auto error : errors.finish())
            std::cout << ',' << error.rms;
        std::cout << '\n';
    }
}
} // namespace

int main(const int argc, char **argv)
try
{
    const std::span args{argv, static_cast<std::size_t>(argc)};
    if (args.size() != 2)
        throw std::invalid_argument("Expected shocks, smooth, closed, or impact.");
    std::cout << std::scientific << std::setprecision(17);
    const std::string_view mode{args[1]};
    if (mode == "shocks")
    {
        jump("sod", EulerTubeCells::Quad, EulerNumericalFlux::Rusanov, false);
        jump("sod", EulerTubeCells::AxialHybrid, EulerNumericalFlux::Rusanov, false);
        jump("lax", EulerTubeCells::Quad, EulerNumericalFlux::Rusanov, false);
        jump("double-near-vacuum", EulerTubeCells::Quad, EulerNumericalFlux::Hlle, false);
        jump("double-near-vacuum", EulerTubeCells::AxialHybrid, EulerNumericalFlux::Hlle, true);
    }
    else if (mode == "smooth")
    {
        for (const auto fixture : boundary_mms_cases)
            mms(fixture, (fixture.elements == EulerTubeCells::Quad ? 2 : 8) * fixture.n);
        mms(boundary_mms_cases[2], 4 * boundary_mms_cases[2].n);
    }
    else if (mode == "closed")
        closed();
    else if (mode == "impact")
        radial_impact();
    else
        throw std::invalid_argument("Unknown BoundaryAware trajectory selector.");
}
catch (const std::exception &error)
{
    std::cerr << error.what() << '\n';
    return 1;
}
