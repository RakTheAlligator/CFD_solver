#include "../common/VolumeErrorNorms.hpp"
#include "support/EulerBoundaryCornerReference.hpp"

#include <iomanip>

namespace
{
using namespace cfd;
using namespace cfd::detail;
using namespace cfd::verification;
using namespace cfd::verification::wall_bounds;
using namespace cfd::verification::all_mach;

enum class Envelope : std::uint8_t
{
    Unlimited,
    Vertex,
    WallPoint,
    ReflectedMean,
    Exact
};
constexpr std::array envelopes{Envelope::Unlimited, Envelope::Vertex, Envelope::WallPoint, Envelope::ReflectedMean,
                               Envelope::Exact};

BoundaryEnvelope phase_one(const Envelope mode)
{
    switch (mode)
    {
    case Envelope::Unlimited:
    case Envelope::Exact:
        return BoundaryEnvelope::Unlimited;
    case Envelope::Vertex:
        return BoundaryEnvelope::Vertex;
    case Envelope::WallPoint:
        return BoundaryEnvelope::WallPoint;
    case Envelope::ReflectedMean:
        return BoundaryEnvelope::ReflectedMean;
    }
    throw std::invalid_argument("Unknown diagnostic envelope.");
}

void reverse_numbering(RawMeshData &raw)
{
    const auto reverse_node = [size = raw.nodes.size()](Index id) { return size - 1 - id; };
    std::ranges::reverse(raw.nodes);
    for (auto &id : raw.cell_nodes)
        id = reverse_node(id);
    for (auto &edge : raw.boundary_edges)
    {
        edge.node_ids = {reverse_node(edge.node_ids[1]), reverse_node(edge.node_ids[0])};
        edge.boundary_id = raw.boundary_groups.size() - 1 - edge.boundary_id;
    }
    std::ranges::reverse(raw.boundary_edges);
    std::ranges::reverse(raw.boundary_groups);
    for (Index b = 0; b < raw.boundary_groups.size(); ++b)
        raw.boundary_groups[b].id = b;

    auto offsets{raw.cell_node_offsets};
    auto nodes{raw.cell_nodes};
    raw.cell_node_offsets.assign(1, 0);
    raw.cell_nodes.clear();
    for (Index next = raw.cell_types.size(); next > 0; --next)
    {
        auto row{std::span{nodes}.subspan(offsets[next - 1], offsets[next] - offsets[next - 1])};
        std::ranges::rotate(row, row.begin() + 1);
        raw.cell_nodes.insert(raw.cell_nodes.end(), row.begin(), row.end());
        raw.cell_node_offsets.push_back(raw.cell_nodes.size());
    }
    std::ranges::reverse(raw.cell_types);
}

MmsCase corner_case(const Index n, const EulerTubeCells elements, const bool reversed = false,
                    const bool open_farfield = true)
{
    auto raw{make_euler_tube(n, n, elements)};
    std::vector<EulerBoundaryCondition> bc{Boundary::Axis, Boundary::SlipWall, Boundary::SlipWall,
                                           Boundary::Transmissive};
    bool first{true};
    if (open_farfield)
        for (auto &edge : raw.boundary_edges)
        {
            if (edge.boundary_id != 3)
                continue;
            const auto center{AxisymmetricReconstructionGeometry::surface_center(raw.nodes[edge.node_ids[0]],
                                                                                 raw.nodes[edge.node_ids[1]])};
            if (!center)
                throw std::logic_error("The open manufactured face must have positive revolved area.");
            const auto condition{EulerBoundaryCondition::farfield(
                wall_gas.evaluate(conservative_state(field(center->x, center->y))).primitive)};
            if (first)
            {
                bc.back() = condition;
                first = false;
            }
            else
            {
                edge.boundary_id = bc.size();
                raw.boundary_groups.push_back({edge.boundary_id, "open_" + std::to_string(edge.boundary_id)});
                bc.push_back(condition);
            }
        }
    if (reversed)
    {
        reverse_numbering(raw);
        std::ranges::reverse(bc);
    }
    return {std::move(raw), EulerBoundaryConditions{bc.size(), std::move(bc)}};
}

constexpr std::array region_labels{"all",       "interior",  "boundary",      "axial-wall", "cylinder", "axis",
                                   "interface", "axis-wall", "cylinder-wall", "wall-open",  "axis-open"};

auto corner_regions(const Point2 p, const Index n, const EulerTubeCells type)
{
    const double h{1. / static_cast<double>(n)};
    const bool left{p.x < h}, right{p.x > 1 - h}, axis{p.y < h}, wall{p.y > 1 - h};
    const bool boundary{left || right || axis || wall};
    return std::array{true,
                      !boundary,
                      boundary,
                      left,
                      wall,
                      axis,
                      type == EulerTubeCells::AxialHybrid && std::abs(p.x - .5) < h,
                      left && axis,
                      left && wall,
                      right && wall,
                      right && axis};
}

/// Compare the two hand-off points in the gradient hook and the final assembly polynomial.
struct FrozenResult
{
    CellRates residual;
    std::vector<std::array<double, 4>> factors;
};

FrozenResult frozen(const Mesh &mesh, const EulerBoundaryConditions &bc, const CornerReference &reference,
                    const Index n, const EulerTubeCells elements, const Envelope envelope, const double k,
                    const bool wall_fit, const EulerNumericalFlux flux_type, const bool report)
{
    const EulerBoundaryReconstructionOptions mv{EulerBoundaryReconstruction::MeanVariance, {"left", "wall"}};
    const double h{1. / n};
    AxisymmetricEulerSpatialOperator op{mesh,
                                        wall_gas,
                                        bc,
                                        EulerSpatialMode::PolynomialParity,
                                        EulerStencilExtent::Automatic,
                                        {},
                                        EulerPositivity::ConservativeContraction,
                                        {flux_type}};
    const auto &fit{*op.reconstruction()};
    std::optional<PreparedGeometricWallFit> prepared;
    if (wall_fit)
        prepared.emplace(mesh, fit, qualified_wall_faces(mesh, bc, mv, false));
    const AxisymmetricEulerQuadrature rule{op.geometry(), EulerFaceRule::GaussTwoPoint};
    const AxisymmetricEulerLimiter limiter{op.geometry(),
                                           fit,
                                           rule,
                                           {.method = ReconstructionLimiter::NishikawaR3, .regularization = k},
                                           wall_bound_samples(op, phase_one(envelope))};
    const auto size{mesh.cell_count()};
    std::vector<ConservativeGradient> fitted(size), limited(size);
    std::vector<EulerLimiterCell> diagnostics(size);
    std::vector<EulerLimiterEnvelope> exact(size);
    for (Index c = 0; c < size; ++c)
        exact[c] = exact_envelope(mesh, c, h);
    FrozenResult result{CellRates(size), std::vector<std::array<double, 4>>(size, {1, 1, 1, 1})};
    EulerSpatialAssemblyTrace trace{mesh.face_count(), size};
    const EulerGradientAdjustment hook{[&](const auto &means, auto slopes) {
        if (prepared)
            prepared->apply(means, slopes);
        std::ranges::copy(slopes, fitted.begin());
        if (envelope == Envelope::Exact)
        {
            for (Index c = 0; c < size; ++c)
            {
                result.factors[c] = diagnostic_factors(mesh, fit, rule, c, means.state(c), slopes[c], exact[c], k);
                if (k == 0 && !wall_fit && elements == EulerTubeCells::Quad && mesh.cell_centers()[c].x < h)
                    require_wall(std::abs(result.factors[c][1] - 5. / 6) < 3e-13,
                                 "Exact endpoint with y=1 must retain the R3 slope contraction.");
                diagnostics[c] = {.lower = exact[c].lower, .upper = exact[c].upper};
                scale(slopes[c], result.factors[c]);
            }
        }
        else if (envelope != Envelope::Unlimited)
        {
            limiter.apply(means, slopes, diagnostics);
            for (Index c = 0; c < size; ++c)
            {
                const auto &d{diagnostics[c]};
                result.factors[c] = d.coefficient;
                const auto oracle{
                    diagnostic_factors(mesh, fit, rule, c, means.state(c), fitted[c], {d.lower, d.upper}, k)};
                for (Index i = 0; i < oracle.size(); ++i)
                    require_wall(std::abs(oracle[i] - d.coefficient[i]) < 3e-11,
                                 "Independent per-point coefficient disagrees with the production limiter.");
            }
        }
        std::ranges::copy(slopes, limited.begin());
    }};
    op.assemble_traced(reference.means, trace, reference.force, hook);
    const auto final{op.reconstructed_gradients()};
    const auto volumes{op.geometry().cell_volumes()};
    const auto areas{mesh.face_area_vectors()};

    // Signed defect classes with the owner convention of the actual face ledger.
    constexpr std::array terms{"rate", "internal", "axial-wall", "cylinder", "open", "source"};
    std::array<CellRates, terms.size()> defects;
    for (auto &column : defects)
        column.resize(size);
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto adjacency{mesh.face_adjacencies()[face]};
        const auto i{!adjacency.is_boundary() ? Index{1}
                     : !slip_face(op, face)   ? Index{4}
                     : areas[face].x != 0     ? Index{2}
                                              : Index{3}};
        accumulate_face(defects.at(i), adjacency, subtract(values(trace.face_fluxes()[face]), reference.faces[face]));
    }
    std::array<std::array<VolumeErrorAccumulator<4>, terms.size()>, region_labels.size()> rate_norms;
    std::array<std::array<VolumeErrorAccumulator<7>, 3>, region_labels.size()> face_norms;
    std::array<std::array<std::array<std::array<Index, 4>, 2>, 4>, region_labels.size()> ratios{};
    std::array<Index, region_labels.size()> counts{};
    for (Index c = 0; c < size; ++c)
    {
        const auto u{reference.means.state(c)};
        const auto mask{corner_regions(mesh.cell_centers()[c], n, elements)};
        auto &summed{defects.front()[c]};
        const auto residual{values(op.residual().state(c))};
        defects.back()[c][radial_momentum] = trace.cell_radial_sources()[c] - reference.geometric[c];
        for (Index term = 1; term < terms.size(); ++term)
            add_weighted(summed, defects.at(term)[c], 1);
        require_wall(maximum_absolute(subtract(summed, residual)) < 4e-14L,
                     "Signed face/source defects do not close the native ledger.");
        for (Index i = 0; i < residual.size(); ++i)
            result.residual[c][i] = residual[i] / volumes[c];

        std::array<std::array<double, 7>, 3> point_errors{};
        visit_control_points(mesh, rule, c, [&](const Point2 p, const bool source) {
            const auto v{field(p.x, p.y)};
            const auto q{wall_gas.evaluate(conservative_state(v)).primitive};
            const std::array stages{fitted[c], limited[c], final[c]};
            for (Index stage = 0; stage < stages.size(); ++stage)
            {
                const auto sample{fit.evaluate(c, u, stages[stage], p)};
                const auto mu{values(sample)};
                const long double ux{mu[1] / mu[0]}, ur{mu[2] / mu[0]};
                std::array difference{
                    mu[0] - v[0],      mu[1] - v[1],     mu[2] - v[2], mu[3] - v[3], pressure(mu) - q.pressure,
                    ux - q.velocity_x, ur - q.velocity_r};
                for (Index i = 0; i < difference.size(); ++i)
                    point_errors[stage][i] =
                        std::max(point_errors[stage][i], static_cast<double>(std::abs(difference[i])));
            }
            if (envelope == Envelope::Unlimited)
                return;
            const auto &d{diagnostics[c]};
            const auto delta{increment(fit, c, fitted[c], p)};
            const auto anchor{coordinates(u, fit.geometry().volume_centers()[c].y)};
            for (Index i = 0; i < delta.size(); ++i)
            {
                const auto b{std::abs(delta[i])};
                const auto a{delta[i] < 0 ? anchor[i] - d.lower[i] : d.upper[i] - anchor[i]};
                const Index bin{b < 1e-14L ? 3U : a < b ? 0U : a < 2 * b ? 1U : 2U};
                for (Index g = 0; g < mask.size(); ++g)
                    if (mask[g])
                        ++ratios[g][i][static_cast<Index>(source)][bin];
                if (report && n == 8 && (mask[7] || mask[8] || mask[9]))
                {
                    std::cout << "point," << c << ',' << p.x << ',' << p.y << ',' << source << ',' << i << ','
                              << anchor[i] << ',' << d.lower[i] << ',' << d.upper[i] << ',' << delta[i] << ','
                              << (b > 1e-14L ? a / b : -1) << ',' << result.factors[c][i] << ','
                              << coordinates(fit.evaluate(c, u, limited[c], p), p.y)[i] << ','
                              << coordinates(fit.evaluate(c, u, final[c], p), p.y)[i] << ','
                              << coordinates(conservative_state(v), p.y)[i] << '\n';
                }
            }
        });
        if (mask[5])
            require_wall(fit.evaluate(c, u, final[c], {mesh.cell_centers()[c].x, 0}).momentum_r == 0,
                         "A corner reconstruction lost the axis trace.");
        for (Index g = 0; g < mask.size(); ++g)
            if (mask[g])
            {
                ++counts[g];
                for (Index t = 0; t < terms.size(); ++t)
                {
                    std::array<double, 4> rate{};
                    for (Index i = 0; i < rate.size(); ++i)
                        rate[i] = static_cast<double>(defects[t][c][i] / volumes[c]);
                    rate_norms[g][t].add(volumes[c], rate);
                }
                for (Index stage = 0; stage < point_errors.size(); ++stage)
                    face_norms[g][stage].add(volumes[c], point_errors[stage]);
            }
        if (report && n == 8 && (mask[7] || mask[8] || mask[9]))
        {
            std::cout << "signed," << c << ',' << mask[7] << ',' << mask[8] << ',' << mask[9] << ','
                      << mesh.cell_centers()[c].x << ',' << mesh.cell_centers()[c].y;
            for (const auto &d : defects)
                print_values(d[c]);
            std::cout << '\n';
        }
    }
    if (report)
    {
        for (Index g = 0; g < counts.size(); ++g)
        {
            if (counts[g] == 0)
                continue;
            const auto report_norms = [&](const std::string_view kind, const auto part, const auto &accumulator) {
                const auto norms{accumulator.finish()};
                for (Index i = 0; i < norms.size(); ++i)
                    std::cout << kind << ',' << region_labels[g] << ',' << part << ',' << i << ',' << norms[i].l1 << ','
                              << norms[i].rms << ',' << norms[i].linf << '\n';
            };
            for (Index t = 0; t < terms.size(); ++t)
                report_norms("defect", terms[t], rate_norms[g][t]);
            for (Index stage = 0; stage < 3; ++stage)
                report_norms("trace", stage, face_norms[g][stage]);
            if (envelope != Envelope::Unlimited)
                for (Index i = 0; i < 4; ++i)
                    for (Index family = 0; family < 2; ++family)
                    {
                        std::cout << "ratios," << region_labels[g] << ',' << i << ',' << family;
                        for (const auto count : ratios[g][i][family])
                            std::cout << ',' << count;
                        std::cout << '\n';
                    }
        }
        std::cout << "repairs," << op.assembly().positivity().corrected_cells << '\n';
    }
    return result;
}

void run_frozen(const Index n, const EulerTubeCells cells, const double k, const bool mv,
                const EulerNumericalFlux flux_type, const bool permute, const bool farfield = true)
{
    auto input{corner_case(n, cells, false, farfield)};
    const auto mesh{build_mesh(std::move(input.mesh))};
    const CornerReference reference{mesh.mesh};
    for (const auto envelope : envelopes)
    {
        std::cout << "case," << n << ',' << static_cast<int>(cells) << ',' << k << ',' << mv << ','
                  << static_cast<int>(flux_type) << ',' << static_cast<int>(envelope) << ',' << farfield << '\n';
        const auto native{frozen(mesh.mesh, input.boundaries, reference, n, cells, envelope, k, mv, flux_type, true)};
        if (!permute)
            continue;
        auto reversed{corner_case(n, cells, true, farfield)};
        const auto renumbered{build_mesh(std::move(reversed.mesh))};
        const CornerReference other_reference{renumbered.mesh};
        const auto other{
            frozen(renumbered.mesh, reversed.boundaries, other_reference, n, cells, envelope, k, mv, flux_type, false)};
        long double rate{}, coefficients{};
        for (Index c = 0; c < native.residual.size(); ++c)
        {
            const auto d{native.residual.size() - 1 - c};
            rate = std::max(rate, maximum_absolute(subtract(native.residual[c], other.residual[d])));
            for (Index f = 0; f < 4; ++f)
                coefficients = std::max(coefficients,
                                        std::abs(static_cast<long double>(native.factors[c][f]) - other.factors[d][f]));
        }
        std::cout << "permuted," << rate << ',' << coefficients << '\n';
        require_wall(rate < 2e-10L && coefficients < 2e-9L, "Reordering changed the frozen corner result.");
    }
}

enum class Polynomial : std::uint8_t
{
    Constant,
    AffineParity,
    SmoothExtremum
};

Values polynomial(const Polynomial choice, const long double x, const long double r)
{
    if (choice == Polynomial::Constant)
        return {1, 0, 0, 3};
    const auto s{r * r};
    if (choice == Polynomial::AffineParity)
        return {1 + .1L * x + .08L * s, .3L * x, .024L * r * (1 - s), 3 + .12L * x + .1L * s};
    const auto distance{x - .06L};
    return {1 + .2L * distance * distance + .01L * s, .3L * x + .12L * x * x, r * (1 - s) * (.024L + .005L * (1 - s)),
            3 + .08L * x * x + .1L * s};
}

void polynomial_controls()
{
    const auto built{wall_mesh(8, 8)};
    const auto &mesh{built.mesh};
    const AxisymmetricEulerSpatialOperator op{mesh, wall_gas, wall_boundaries(), EulerSpatialMode::PolynomialParity};
    const auto &fit{*op.reconstruction()};
    const AxisymmetricEulerQuadrature rule{op.geometry(), EulerFaceRule::GaussTwoPoint};
    std::vector<ConservativeGradient> raw(mesh.cell_count()), limited(mesh.cell_count());
    for (const auto kind : {Polynomial::Constant, Polynomial::AffineParity, Polynomial::SmoothExtremum})
    {
        const auto means{wall_means(mesh, [kind](const auto x, const auto r) { return polynomial(kind, x, r); })};
        fit.compute_gradients(means, raw);
        for (const auto policy : wall_envelopes)
        {
            const AxisymmetricEulerLimiter limiter{op.geometry(),
                                                   fit,
                                                   rule,
                                                   {.method = ReconstructionLimiter::NishikawaR3},
                                                   wall_bound_samples(op, policy)};
            limited = raw;
            limiter.apply(means, limited);
            long double reproduction{}, integral_error{}, first_density_raw{}, first_density_limited{};
            for (Index c = 0; c < mesh.cell_count(); ++c)
            {
                const auto u{means.state(c)};
                const auto average{
                    integrate_axisymmetric_cell<4>(mesh, c, [&](const long double x, const long double r) {
                        return values(fit.evaluate(c, u, limited[c], {static_cast<double>(x), static_cast<double>(r)}));
                    }).volume_average()};
                integral_error = std::max(integral_error, maximum_absolute(subtract(average, values(u))));
                require_wall(fit.evaluate(c, u, limited[c], {mesh.cell_centers()[c].x, 0}).momentum_r == 0,
                             "Polynomial probe lost axis parity.");
                visit_control_points(mesh, rule, c, [&](const Point2 p, bool) {
                    const auto exact{polynomial(kind, p.x, p.y)};
                    const auto fit_error{subtract(values(fit.evaluate(c, u, raw[c], p)), exact)};
                    const auto q{fit.evaluate(c, u, limited[c], p)};
                    static_cast<void>(wall_gas.evaluate(q));
                    reproduction = std::max(reproduction, maximum_absolute(fit_error));
                    if (mesh.cell_centers()[c].x < .125)
                    {
                        first_density_raw = std::max(first_density_raw, std::abs(fit_error[0]));
                        first_density_limited = std::max(first_density_limited, std::abs(q.density - exact[0]));
                    }
                    if (kind == Polynomial::Constant)
                        require_wall(maximum_absolute(subtract(values(q), exact)) < 3e-13L,
                                     "Limiter altered the constant reference.");
                });
            }
            require_wall(integral_error < 3e-13L && (kind == Polynomial::SmoothExtremum || reproduction < 3e-13L),
                         "Polynomial reproduction or conservative mean oracle failed.");
            std::cout << "polynomial," << static_cast<int>(kind) << ',' << static_cast<int>(policy) << ','
                      << reproduction << ',' << integral_error << ',' << first_density_raw << ','
                      << first_density_limited << '\n';
        }
    }

    // Even point extension across the cylindrical wall is not equality
    // of volume means. Both domains have positive physical radius.
    const std::array<Point2, 4> interior{{{0, .75}, {.125, .75}, {.125, 1}, {0, 1}}};
    const std::array<Point2, 4> exterior{{{0, 1}, {.125, 1}, {.125, 1.25}, {0, 1.25}}};
    const auto a{integrate_axisymmetric_cell<1>(interior, [](auto, const auto r) { return std::array{r * r}; })
                     .volume_average()
                     .front()};
    const auto b{
        integrate_axisymmetric_cell<1>(exterior, [](auto, const auto r) { return std::array{(2 - r) * (2 - r)}; })
            .volume_average()
            .front()};
    require_wall(std::abs(a - .78125L) < 3e-14L && std::abs(b - 659.L / 864) < 3e-14L,
                 "Reflected even mean disagrees with direct integration.");
    std::cout << "cylinder-even," << a << ',' << b << '\n';
}

void smooth(const Index n)
{
    constexpr auto type{EulerTubeCells::AxialHybrid};
    const Index steps{8 * n};
    constexpr double end{.0625};
    auto input{corner_case(n, type)};
    const auto built{build_mesh(std::move(input.mesh))};
    const auto &mesh{built.mesh};
    const CornerReference ref{mesh};
    for (const auto envelope : {BoundaryEnvelope::Unlimited, BoundaryEnvelope::Vertex, BoundaryEnvelope::WallPoint,
                                BoundaryEnvelope::ReflectedMean})
    {
        BoundaryAwareExperiment experiment{mesh,     ref.means, input.boundaries, EulerNumericalFlux::Rusanov,
                                           envelope, ref.force};
        long double balance{};
        for (Index i = 1; i <= steps; ++i)
        {
            const auto &step{experiment.step(end * static_cast<double>(i) / steps)};
            balance = std::max(balance, maximum_absolute(values(step.balance_error)));
        }
        const auto &info{experiment.diagnostics()};
        std::cout << "evolved-case," << n << ',' << static_cast<int>(envelope) << ',' << info.time << ','
                  << info.accepted_steps << ',' << info.rejected_steps << ',' << balance << '\n';
        require_wall(info.time == end && info.accepted_steps == steps && balance < 2e-12L, "Unmatched corner MMS.");
        std::array<VolumeErrorAccumulator<4>, region_labels.size()> norms;
        std::array<Index, region_labels.size()> counts{};
        for (Index c = 0; c < mesh.cell_count(); ++c)
        {
            const auto delta{subtract(values(experiment.state().state(c)), values(ref.means.state(c)))};
            std::array<double, 4> error{};
            std::ranges::transform(delta, error.begin(), [](const auto v) { return static_cast<double>(v); });
            const auto mask{corner_regions(mesh.cell_centers()[c], n, type)};
            for (Index g = 0; g < mask.size(); ++g)
                if (mask[g])
                {
                    ++counts[g];
                    norms[g].add(experiment.volumes()[c], error);
                }
        }
        for (Index g = 0; g < region_labels.size(); ++g)
            if (counts[g] != 0)
            {
                const auto row{norms[g].finish()};
                for (Index i = 0; i < row.size(); ++i)
                    std::cout << "evolved," << static_cast<int>(envelope) << ',' << region_labels[g] << ',' << i << ','
                              << row[i].l1 << ',' << row[i].rms << ',' << row[i].linf << '\n';
            }
    }
}
} // namespace

int main(int argc, char **argv)
try
{
    const std::span args{argv, static_cast<std::size_t>(argc)};
    std::cout << std::scientific << std::setprecision(17);
    const std::string_view mode{args.size() == 2 ? args[1] : ""};
    if (mode == "local")
    {
        polynomial_controls();
        for (const auto cells : {EulerTubeCells::Quad, EulerTubeCells::Triangle, EulerTubeCells::AxialHybrid})
            run_frozen(8, cells, .5, false, EulerNumericalFlux::Rusanov, true);
    }
    else if (mode == "frozen")
    {
        for (const auto n : {8U, 16U})
            for (const auto cells : {EulerTubeCells::Quad, EulerTubeCells::Triangle, EulerTubeCells::AxialHybrid})
                run_frozen(n, cells, .5, false, EulerNumericalFlux::Rusanov, false);
        run_frozen(16, EulerTubeCells::Quad, 0, false, EulerNumericalFlux::Rusanov, false);
        for (const auto flux : {EulerNumericalFlux::Rusanov, EulerNumericalFlux::Slau2})
            for (const bool mv : {false, true})
                run_frozen(16, EulerTubeCells::Quad, .5, mv, flux, false, false);
    }
    else if (mode == "smooth")
        for (const auto n : {8U, 16U})
            smooth(n);
    else
        throw std::invalid_argument("Expected local, frozen or smooth.");
}
catch (const std::exception &error)
{
    std::cerr << error.what() << '\n';
    return 1;
}
