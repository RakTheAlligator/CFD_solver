#include "../common/VolumeErrorNorms.hpp"
#include "support/EulerBoundaryAwareMms.hpp"

#include <iomanip>

namespace
{
using namespace cfd;
using namespace cfd::detail;
using namespace cfd::verification;
using namespace cfd::verification::all_mach;
constexpr Index radial{2};

void test_reflection()
{
    // Independently integrate physical m_r' and the reduced anchor in the
    // reflected cylindrical measure, using the existing high-order oracle.
    const std::array<Point2, 3> triangle{{{0, .4}, {.5, 1}, {0, 1}}};
    const auto real{
        integrate_axisymmetric_cell<2>(triangle, [](long double, long double r) { return std::array{r, r * r}; })};
    const std::array<Point2, 3> reflected{{{0, 1.6}, {.5, 1}, {0, 1}}};
    const auto virtual_cell{
        integrate_axisymmetric_cell<2>(reflected, [](long double, long double r) { return std::array{-(2 - r), r}; })};
    const auto ratio{virtual_cell.revolved[0] / virtual_cell.revolved[1]};
    require_wall(std::abs(outer_cylinder_reflection(1, real.meridional[0] / real.area, real.revolved[0] / real.volume) -
                          ratio) < 2e-15L,
                 "Cylindrical reflection used the wrong virtual-cell measure.");
    std::cout << "virtual-moment," << ratio << ',' << real.volume << ',' << virtual_cell.volume << '\n';
}

void test_affine()
{
    const auto built{wall_mesh(8, 4)};
    const auto &mesh{built.mesh};
    const EulerBoundaryConditions bc{4,
                                     {Boundary::Axis, Boundary::SlipWall, Boundary::SlipWall, Boundary::Transmissive}};
    const AxisymmetricEulerSpatialOperator op{mesh, wall_gas, bc, EulerSpatialMode::PolynomialParity};
    const auto &fit{*op.reconstruction()};
    const AxisymmetricEulerQuadrature rule{op.geometry(), EulerFaceRule::GaussTwoPoint};
    const auto means{wall_means(
        mesh, [](const long double x, const long double) -> Values { return {1 + x, .2L * x, 0, 2 + x / 5}; })};
    const EulerReconstructionLimiterOptions controls{.method = ReconstructionLimiter::NishikawaR3, .regularization = 0};
    std::vector<ConservativeGradient> slopes(mesh.cell_count());
    std::vector<EulerLimiterCell> diagnostics(mesh.cell_count());
    for (const auto policy : wall_envelopes)
    {
        AxisymmetricEulerLimiter limiter{op.geometry(), fit, rule, controls, wall_bound_samples(op, policy)};
        fit.compute_gradients(means, slopes);
        limiter.apply(means, slopes, diagnostics);
        const auto factor{diagnostics.front().coefficient[1]};
        const auto expected{policy == BoundaryEnvelope::Vertex      ? 0.
                            : policy == BoundaryEnvelope::WallPoint ? 5. / 6
                                                                    : 1.};
        require_wall(std::abs(factor - expected) < 2e-13 && diagnostics.front().coefficient[0] == 0,
                     "Affine normal momentum or unchanged density limiter coefficient disagrees with the oracle.");
        std::cout << "affine," << static_cast<int>(policy) << ',' << factor << ',' << diagnostics.front().coefficient[0]
                  << ',' << diagnostics.front().face_ratios[1].limiting_ratio << '\n';
        for (Index cell = 0; cell < means.size(); ++cell)
        {
            const auto u{means.state(cell)};
            const auto integral{
                integrate_axisymmetric_cell<4>(mesh, cell, [&](const long double x, const long double r) {
                    return values(
                        fit.evaluate(cell, u, slopes[cell], {static_cast<double>(x), static_cast<double>(r)}));
                })};
            require_wall(maximum_absolute(subtract(integral.volume_average(), values(u))) < 2e-13L,
                         "Limiting changed a conservative mean.");
            const auto axis{fit.evaluate(cell, u, slopes[cell], {mesh.cell_centers()[cell].x, 0})};
            require_wall(axis.momentum_r == 0, "Limiting changed the radial axis trace.");
        }
    }
}

void test_uniform_and_axial()
{
    const auto built{wall_mesh(8, 4)};
    const auto &mesh{built.mesh};
    const auto bc{wall_boundaries()};
    const ConservativeField rest{mesh.cell_count(), wall_gas.to_conservative({1, 0, 0, 1})};
    const auto axial{wall_means(
        mesh, [](const long double x, const long double) -> Values { return {1 + .3L * x, .2L * x, 0, 2 + .2L * x}; })};
    for (const auto policy : wall_envelopes)
    {
        AxisymmetricEulerSpatialOperator op{mesh, wall_gas, bc, EulerSpatialMode::PolynomialParity};
        EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};
        const AxisymmetricEulerQuadrature rule{op.geometry(), EulerFaceRule::GaussTwoPoint};
        const AxisymmetricEulerLimiter limiter{op.geometry(),
                                               *op.reconstruction(),
                                               rule,
                                               {.method = ReconstructionLimiter::NishikawaR3},
                                               wall_bound_samples(op, policy)};
        const EulerGradientAdjustment hook{
            [&limiter](const auto &field, auto slopes) { limiter.apply(field, slopes); }};
        op.assemble_traced(rest, trace, {}, hook);
        for (Index cell = 0; cell < rest.size(); ++cell)
            require_wall(maximum_absolute(values(op.residual().state(cell))) < 2e-13L, "Closed rest balance changed.");
        op.assemble_traced(axial, trace, {}, hook);
        // Axial-end R3 factors can vary by ring through the boundary-independent
        // geometry scale on unequal rings. Here the uniform QUAD rings share it.
        for (Index cell = 0; cell < axial.size(); ++cell)
            require_wall(std::abs(op.residual().state(cell).momentum_r / op.geometry().cell_volumes()[cell]) < 2e-12,
                         "Axial radial invariance changed.");
    }
}

void test_wall_interaction()
{
    const auto built{wall_mesh(8, 8)};
    const auto &mesh{built.mesh};
    const auto bc{wall_boundaries()};
    const auto faces{
        qualified_wall_faces(mesh, bc, {EulerBoundaryReconstruction::MeanVariance, {"left", "right", "wall"}}, false)};
    const ConservativeField field{mesh.cell_count(), {1, .8, 0, .43}};
    for (const auto policy : {BoundaryEnvelope::Unlimited, BoundaryEnvelope::Vertex, BoundaryEnvelope::WallPoint,
                              BoundaryEnvelope::ReflectedMean})
    {
        AxisymmetricEulerSpatialOperator op{mesh,
                                            wall_gas,
                                            bc,
                                            EulerSpatialMode::PolynomialParity,
                                            EulerStencilExtent::Automatic,
                                            {},
                                            EulerPositivity::ConservativeContraction};
        const auto &fit{*op.reconstruction()};
        const AxisymmetricEulerQuadrature rule{op.geometry(), EulerFaceRule::GaussTwoPoint};
        const AxisymmetricEulerLimiter limiter{
            op.geometry(), fit, rule, {.method = ReconstructionLimiter::NishikawaR3}, wall_bound_samples(op, policy)};
        const PreparedGeometricWallFit wall{mesh, fit, faces};
        EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};
        const auto trace_max = [&](const std::span<const ConservativeGradient> slopes) {
            double maximum{};
            for (const auto face : faces)
            {
                const auto n{normal_at(mesh, face)};
                const auto cell{mesh.face_adjacencies()[face].owner};
                for (const auto &point : rule.face_points(face))
                {
                    const auto q{fit.evaluate(cell, field.state(cell), slopes[cell], point.point)};
                    maximum = std::max(maximum, std::abs(n.x * q.momentum_x + n.y * q.momentum_r));
                }
            }
            return maximum;
        };
        double wall_only{}, after_limiting{};
        const EulerGradientAdjustment hook{[&](const auto &state, auto slopes) {
            wall.apply(state, slopes);
            wall_only = trace_max(slopes);
            if (policy != BoundaryEnvelope::Unlimited)
                limiter.apply(state, slopes);
            after_limiting = trace_max(slopes);
        }};
        op.assemble_traced(field, trace, {}, hook);
        const auto slopes{op.reconstructed_gradients()};
        const auto repairs{op.assembly().positivity().corrected_cells};
        const auto final{trace_max(slopes)};
        if (policy == BoundaryEnvelope::Unlimited)
            require_wall(repairs > 0 && std::abs(final - after_limiting) > 1e-3,
                         "Stress control must demonstrate changed wall traces under active contraction.");
        for (Index cell = 0; cell < field.size(); ++cell)
        {
            const auto u{field.state(cell)};
            const auto average{
                integrate_axisymmetric_cell<4>(mesh, cell, [&](const long double x, const long double r) {
                    const auto q{fit.evaluate(cell, u, slopes[cell], {static_cast<double>(x), static_cast<double>(r)})};
                    return values(q);
                }).volume_average()};
            require_wall(maximum_absolute(subtract(average, values(u))) < 2e-13L &&
                             fit.evaluate(cell, u, slopes[cell], {0, 0}).momentum_r == 0,
                         "Wall limiting and contraction must preserve the means and zero axis trace.");
        }
        std::cout << "interaction," << static_cast<int>(policy) << ',' << wall_only << ',' << after_limiting << ','
                  << final << ',' << repairs << '\n';
    }
}

struct LimitRecord
{
    Index cells{}, limited{}, samples{}, unsaturated{}, below_one{};
    std::array<Index, 4> coefficient_bins{};
    double minimum{1};
    long double stretch{};

    void add(const double coefficient, const EulerLimiterRatios &ratios, const long double widening)
    {
        ++cells;
        limited += coefficient < 1.;
        const Index bin{coefficient < .5 ? 0U : coefficient < .9 ? 1U : coefficient < 1 ? 2U : 3U};
        ++coefficient_bins.at(bin);
        minimum = std::min(minimum, coefficient);
        samples += ratios.count[0] + ratios.count[1] + ratios.count[2];
        below_one += ratios.count[0];
        unsaturated += ratios.count[0] + ratios.count[1];
        stretch = std::max(stretch, widening);
    }
};

void dump_point(const std::string_view tag, const BoundaryEnvelope policy, const double k, const Index cell,
                const AxisymmetricEulerReconstruction &fit, const ConservativeState mean, const ConservativeGradient g,
                const Point2 p, const Index component, const std::string_view family, const EulerLimiterCell &d,
                const EulerLimiterRatios &ratio)
{
    const auto anchor{values(mean)};
    const auto q{values(fit.evaluate(cell, mean, g, p))};
    if (component == radial && p.y == 0)
        return;
    const auto average{component == radial ? anchor[component] / fit.geometry().volume_centers()[cell].y
                                           : anchor[component]};
    const auto value{component == radial ? q[component] / p.y : q[component]};
    std::cout << "point," << tag << ',' << static_cast<int>(policy) << ',' << k << ',' << cell << ',' << component
              << ',' << p.x << ',' << p.y << ',' << average << ',' << d.lower[component] << ',' << d.upper[component]
              << ',' << value << ',' << value - average << ',' << ratio.limiting_ratio << ','
              << ratio.minimum_coefficient << ',' << d.coefficient[component] << ',' << family << '\n';
}

void frozen(const BoundaryMmsFixture fixture, const double k)
{
    auto input{make_axisymmetric_mms_case(fixture.n, fixture.axis, fixture.elements)};
    const auto built{build_mesh(std::move(input.mesh))};
    const auto &mesh{built.mesh};
    const auto [means, sources]{boundary_mms_data(mesh)};
    const EulerReconstructionLimiterOptions controls{.method = ReconstructionLimiter::NishikawaR3, .regularization = k};
    std::vector<EulerLimiterCell> reference(mesh.cell_count());
    for (const auto policy : {BoundaryEnvelope::Unlimited, BoundaryEnvelope::Vertex, BoundaryEnvelope::WallPoint,
                              BoundaryEnvelope::ReflectedMean})
    {
        AxisymmetricEulerSpatialOperator op{mesh,
                                            wall_gas,
                                            input.boundaries,
                                            EulerSpatialMode::PolynomialParity,
                                            EulerStencilExtent::Automatic,
                                            {},
                                            EulerPositivity::ConservativeContraction};
        EulerSpatialAssemblyTrace traces{mesh.face_count(), mesh.cell_count()};
        const AxisymmetricEulerQuadrature rule{op.geometry(), EulerFaceRule::GaussTwoPoint};
        const auto samples{wall_bound_samples(op, policy)};
        const AxisymmetricEulerLimiter limiter{op.geometry(), *op.reconstruction(), rule, controls, samples};
        std::vector<EulerLimiterCell> data(mesh.cell_count());
        const EulerGradientAdjustment hook{[&](const auto &field, auto slopes) { limiter.apply(field, slopes, data); }};
        if (policy == BoundaryEnvelope::Unlimited)
            op.assemble_traced(means, traces, sources);
        else
            op.assemble_traced(means, traces, sources, hook);
        if (policy == BoundaryEnvelope::Vertex)
            reference = data;
        const auto volumes{op.geometry().cell_volumes()};
        const auto &fit{*op.reconstruction()};
        std::vector<ConservativeGradient> raw(mesh.cell_count());
        fit.compute_gradients(means, raw);
        std::array<VolumeErrorAccumulator<4>, region_names.size()> trace_norms, rate_norms;
        std::array<Index, region_names.size()> count{};
        std::array<std::array<std::array<LimitRecord, 2>, 4>, region_names.size()> records{};
        const auto offsets{mesh.cell_node_offsets()};
        for (Index cell = 0; cell < means.size(); ++cell)
        {
            const auto center{mesh.cell_centers()[cell]};
            const auto mask{regions(center, fixture)};
            std::array<double, 4> trace_error{};
            const auto &d{data[cell]};
            const auto selected_point = [&](const Index component) {
                return policy != BoundaryEnvelope::Unlimited && fixture.n == 16 && mask[4] &&
                       ((component == radial && center.x > .46 && center.x < .54) ||
                        (component == 3 && center.x > .94));
            };
            Index point{};
            for (const auto face : mesh.cell_faces().subspan(offsets[cell], offsets[cell + 1] - offsets[cell]))
                for (const auto &sample : rule.face_points(face))
                {
                    const auto p{sample.point};
                    const auto analytical{mms_conservative(mms_primitive(p.x, p.y))};
                    const auto q{values(fit.evaluate(cell, means.state(cell), op.reconstructed_gradients()[cell], p))};
                    for (Index c = 0; c < trace_error.size(); ++c)
                    {
                        trace_error.at(c) =
                            std::max(trace_error.at(c), static_cast<double>(std::abs(q[c] - analytical[c])));
                        if (selected_point(c) && d.face_ratios[c].point == point)
                            dump_point(fixture.name, policy, k, cell, fit, means.state(cell), raw[cell], p, c, "face",
                                       d, d.face_ratios[c]);
                    }
                    ++point;
                }
            const auto source_points{rule.source_points(cell)};
            for (const Index c : {radial, Index{3}})
                if (const auto &ratio{d.source_ratios[c]}; selected_point(c) && ratio.point != invalid_index)
                    dump_point(fixture.name, policy, k, cell, fit, means.state(cell), raw[cell],
                               source_points[ratio.point].point, c, "source", d, ratio);
            const auto residual{values(op.residual().state(cell))};
            std::array<double, 4> rates{};
            for (Index c = 0; c < rates.size(); ++c)
                rates.at(c) = static_cast<double>(residual.at(c) / volumes[cell]);
            if (policy != BoundaryEnvelope::Unlimited)
            {
                const auto &original{reference[cell]};
                for (const Index c : {Index{0}, Index{3}})
                    require_wall(d.coefficient[c] == original.coefficient[c] && d.lower[c] == original.lower[c] &&
                                     d.upper[c] == original.upper[c],
                                 "Wall samples changed an even scalar interval.");
                if (!mask[1])
                    require_wall(d.coefficient == original.coefficient, "The frozen interior limiter changed.");
            }
            for (Index i = 0; i < mask.size(); ++i)
            {
                if (!mask.at(i))
                    continue;
                ++count.at(i);
                trace_norms.at(i).add(volumes[cell], trace_error);
                rate_norms.at(i).add(volumes[cell], rates);
                if (policy == BoundaryEnvelope::Unlimited)
                    continue;
                for (Index c = 0; c < rates.size(); ++c)
                {
                    const auto width{(d.upper[c] - d.lower[c]) - (reference[cell].upper[c] - reference[cell].lower[c])};
                    records.at(i).at(c)[0].add(d.coefficient[c], d.face_ratios[c], width);
                    records.at(i).at(c)[1].add(d.coefficient[c], d.source_ratios[c], width);
                }
            }
        }
        for (Index i = 0; i < count.size(); ++i)
        {
            if (count.at(i) == 0)
                continue;
            const auto t{trace_norms.at(i).finish()}, r{rate_norms.at(i).finish()};
            for (Index c = 0; c < t.size(); ++c)
            {
                std::cout << "frozen," << fixture.name << ',' << fixture.n << ',' << k << ','
                          << static_cast<int>(policy) << ',' << region_names.at(i) << ',' << c << ',' << t[c].l1 << ','
                          << t[c].rms << ',' << t[c].linf << ',' << r[c].l1 << ',' << r[c].rms << ',' << r[c].linf
                          << '\n';
                if (policy == BoundaryEnvelope::Unlimited)
                    continue;
                std::cout << "coefficient-bins," << fixture.name << ',' << fixture.n << ',' << k << ','
                          << static_cast<int>(policy) << ',' << region_names.at(i) << ',' << c;
                for (const auto count_at_scale : records.at(i).at(c).front().coefficient_bins)
                    std::cout << ',' << count_at_scale;
                std::cout << '\n';
                for (Index family = 0; family < 2; ++family)
                {
                    const auto stat{records.at(i).at(c).at(family)};
                    std::cout << "limit," << fixture.name << ',' << fixture.n << ',' << k << ','
                              << static_cast<int>(policy) << ',' << region_names.at(i) << ',' << c << ',' << family
                              << ',' << stat.cells << ',' << stat.limited << ',' << stat.samples << ','
                              << stat.unsaturated << ',' << stat.below_one << ',' << stat.minimum << ',' << stat.stretch
                              << '\n';
                }
            }
        }
        std::cout << "corrections," << fixture.name << ',' << fixture.n << ',' << k << ',' << static_cast<int>(policy)
                  << ',' << samples.size() << ',' << op.assembly().positivity().corrected_cells << '\n';
    }
}
} // namespace

int main(const int argc, char **argv)
try
{
    const std::span args{argv, static_cast<std::size_t>(argc)};
    std::cout << std::scientific << std::setprecision(17);
    if (args.size() == 1)
    {
        test_reflection();
        test_affine();
        test_uniform_and_axial();
        test_wall_interaction();
    }
    else if (args.size() == 2 && std::string_view{args[1]} == "frozen")
    {
        for (const auto fixture : boundary_mms_cases)
            frozen(fixture, .5);
        frozen(boundary_mms_cases[2], 0);
        frozen(boundary_mms_cases[4], 0);
    }
    else
        throw std::invalid_argument("Expected no argument or frozen.");
}
catch (const std::exception &error)
{
    std::cerr << error.what() << '\n';
    return 1;
}
