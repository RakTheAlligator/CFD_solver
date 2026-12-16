#include "support/EulerBoundaryCornerReference.hpp"
#include "support/EulerLimiterArguments.hpp"

#include <iomanip>

namespace
{
using namespace cfd;
using namespace cfd::detail;
using namespace cfd::verification;
using namespace cfd::verification::all_mach;

constexpr std::array methods{ReconstructionLimiter::NishikawaR3, ReconstructionLimiter::Venkatakrishnan};

void scalar_curves()
{
    const auto write = [](const long double a, const long double b, const long double e) {
        std::cout << "scalar," << a << ',' << b << ',' << e << ',' << venkatakrishnan(a, b, e) << ','
                  << capped_venkatakrishnan(a, b, e) << ',' << nishikawa_r3(a, b, e) << '\n';
    };
    for (const auto epsilon : {0.L, .2L, 1.L, 4.L})
        for (Index i = 0; i <= 192; ++i)
        {
            const long double ratio{static_cast<long double>(i) / 32};
            write(ratio, i % 2 == 0 ? 1.L : -1.L, epsilon);
        }
    for (const auto center : {0.L, 1.L, 2.L})
    {
        write(center, 0.L, 0.L);
        write(std::nextafter(center, 3.L), 1.L, 0.L);
        if (center != 0)
            write(std::nextafter(center, 0.L), -1.L, 0.L);
    }
    for (const long double magnitude :
         {1e-300L, 1e300L, std::numeric_limits<long double>::denorm_min(), std::numeric_limits<long double>::max()})
        for (const auto a : {0.L, magnitude / 2, magnitude})
            write(a, -magnitude, magnitude);
    write(1.L, std::numeric_limits<long double>::denorm_min(), 0.L);
    write(1e-200L, 1e200L, 0.L);
}

struct Units
{
    double length{1}, density{1}, speed{1};
};

std::vector<EulerLimiterCell> change_units(const ReconstructionLimiter method, const Units units,
                                           const double axial_aspect = 1, const double reference_density_factor = 1)
{
    auto input{make_euler_tube(8, 4)};
    for (auto &point : input.nodes)
    {
        point.x *= units.length * axial_aspect;
        point.y *= units.length;
    }
    const auto built{build_mesh(std::move(input))};
    const auto &mesh{built.mesh};
    const AxisymmetricEulerSpatialOperator op{mesh, wall_gas, euler_tube_conditions(),
                                              EulerSpatialMode::PolynomialParity};
    const auto &fit{*op.reconstruction()};
    const AxisymmetricEulerQuadrature rule{op.geometry(), EulerFaceRule::GaussTwoPoint};
    const auto state{wall_means(mesh, [&](const long double x, const long double r) {
        auto q{wall_bounds::field(x / (units.length * axial_aspect), r / units.length)};
        q[0] *= units.density;
        q[1] *= units.density * units.speed;
        q[2] *= units.density * units.speed;
        q[3] *= units.density * units.speed * units.speed;
        return q;
    })};
    std::vector<ConservativeGradient> slopes(state.size());
    std::vector<EulerLimiterCell> diagnostics(state.size());
    const auto power{method == ReconstructionLimiter::Venkatakrishnan ? 2. / 3 : 3. / 4};
    const AxisymmetricEulerLimiter limiter{op.geometry(),
                                           fit,
                                           rule,
                                           {.method = method,
                                            .regularization = .5 * std::pow(reference_density_factor, -power),
                                            .reference_length = units.length,
                                            .reference_density = units.density * reference_density_factor,
                                            .reference_speed = units.speed}};
    fit.compute_gradients(state, slopes);
    limiter.apply(state, slopes, diagnostics);
    for (Index cell = 0; cell < state.size(); ++cell)
    {
        const auto mean{state.state(cell)};
        const auto average{
            integrate_axisymmetric_cell<4>(mesh, cell, [&](const long double x, const long double r) {
                return values(fit.evaluate(cell, mean, slopes[cell], {static_cast<double>(x), static_cast<double>(r)}));
            }).volume_average()};
        const auto scale{std::max(1.L, maximum_absolute(values(mean)))};
        require_wall(maximum_absolute(subtract(average, values(mean))) < 4e-13L * scale &&
                         fit.evaluate(cell, mean, slopes[cell], {mesh.cell_centers()[cell].x, 0}).momentum_r == 0,
                     "The slope limiter must retain means and parity.");
    }
    return diagnostics;
}

double delta(const std::vector<EulerLimiterCell> &a, const std::vector<EulerLimiterCell> &b)
{
    double error{};
    for (Index cell = 0; cell < a.size(); ++cell)
        for (Index k = 0; k < 4; ++k)
            error = std::max(error, std::abs(a.at(cell).coefficient.at(k) - b.at(cell).coefficient.at(k)));
    return error;
}

void unit_controls()
{
    for (const auto method : methods)
    {
        const auto basic{change_units(method, {})};
        const auto millimetres{change_units(method, {1000, 1, 1000})};
        const auto changed_density{change_units(method, {1000, .001, 1000})};
        const auto scaled_reference{change_units(method, {}, 1, 8)};
        const auto elongated{change_units(method, {}, 100)};
        const auto d1{delta(basic, millimetres)}, d2{delta(basic, changed_density)}, d3{delta(basic, scaled_reference)},
            d4{delta(basic, elongated)};
        require_wall(std::max({d1, d2, d3}) < 7e-12, "Equivalent units/reference settings changed the cell factors.");
        std::cout << "units," << euler_limiter_name(method) << ',' << d1 << ',' << d2 << ',' << d3 << ',' << d4 << '\n';
    }
}

void smooth_polynomials()
{
    const auto built{wall_mesh(8, 8)};
    const auto &mesh{built.mesh};
    const AxisymmetricEulerSpatialOperator op{mesh, wall_gas, wall_boundaries(), EulerSpatialMode::PolynomialParity};
    const auto &fit{*op.reconstruction()};
    const AxisymmetricEulerQuadrature rule{op.geometry(), EulerFaceRule::GaussTwoPoint};
    std::vector<ConservativeGradient> original(mesh.cell_count()), slopes(mesh.cell_count());
    std::vector<EulerLimiterCell> diagnostics(mesh.cell_count());
    constexpr std::array fields{"constant", "affine", "quadratic-extremum", "weak-extremum"};
    for (Index shape = 0; shape < fields.size(); ++shape)
    {
        const auto analytical = [shape](const long double x, const long double r) -> Values {
            if (shape == 0)
                return {1, 0, 0, 3};
            if (shape == 1)
                return {1 + .1L * x + .08L * r * r, .32L * x, .024L * r * (1 - r * r), 3 + .1L * r * r};
            const long double a{shape == 2 ? .2L : 1e-8L};
            return {1 + a * (x - .06L) * (x - .06L), a * x, a * r * (1 - r * r), 3 + a * r * r};
        };
        const auto state{wall_means(mesh, analytical)};
        fit.compute_gradients(state, original);
        for (const double k : {0., .5})
            for (const auto envelope :
                 {BoundaryEnvelope::Vertex, BoundaryEnvelope::WallPoint, BoundaryEnvelope::ReflectedMean})
                for (const auto method : {ReconstructionLimiter::None, ReconstructionLimiter::NishikawaR3,
                                          ReconstructionLimiter::Venkatakrishnan})
                {
                    slopes = original;
                    if (method != ReconstructionLimiter::None)
                    {
                        const AxisymmetricEulerLimiter limiter{op.geometry(),
                                                               fit,
                                                               rule,
                                                               {.method = method, .regularization = k},
                                                               wall_bound_samples(op, envelope)};
                        limiter.apply(state, slopes, diagnostics);
                    }
                    long double maximum{}, density{};
                    for (Index cell = 0; cell < state.size(); ++cell)
                        if (mesh.cell_centers()[cell].x < .125)
                            wall_bounds::visit_control_points(mesh, rule, cell, [&](const Point2 p, bool) {
                                const auto error{
                                    subtract(values(fit.evaluate(cell, state.state(cell), slopes[cell], p)),
                                             analytical(p.x, p.y))};
                                maximum = std::max(maximum, maximum_absolute(error));
                                density = std::max(density, std::abs(error.front()));
                            });
                    if (shape == 0)
                        require_wall(maximum < 1e-14L, "A constant state changed.");
                    const auto ax{method == ReconstructionLimiter::None ? 1. : diagnostics.front().coefficient[1]};
                    if (shape == 1 && k == 0 && envelope == BoundaryEnvelope::WallPoint)
                    {
                        const auto expected{method == ReconstructionLimiter::NishikawaR3       ? 5. / 6
                                            : method == ReconstructionLimiter::Venkatakrishnan ? .75
                                                                                               : 1.};
                        require_wall(std::abs(ax - expected) < 3e-13,
                                     "Compatible affine wall trace must have y=1 and the analytical factor.");
                    }
                    std::cout << "polynomial," << fields.at(shape) << ',' << k << ',' << static_cast<int>(envelope)
                              << ',' << euler_limiter_name(method) << ',' << maximum << ',' << density << ',' << ax
                              << '\n';
                }
    }
}

void wall_contraction()
{
    const auto built{wall_mesh(8, 8)};
    const auto &mesh{built.mesh};
    const auto bc{wall_boundaries()};
    const auto walls{
        qualified_wall_faces(mesh, bc, {EulerBoundaryReconstruction::MeanVariance, {"left", "right", "wall"}}, false)};
    const ConservativeField state{mesh.cell_count(), {1, .8, 0, .43}};
    for (const auto method :
         {ReconstructionLimiter::None, ReconstructionLimiter::NishikawaR3, ReconstructionLimiter::Venkatakrishnan})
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
        const PreparedGeometricWallFit prepared{mesh, fit, walls};
        const AxisymmetricEulerLimiter limiter{
            op.geometry(),
            fit,
            rule,
            {.method = method == ReconstructionLimiter::None ? ReconstructionLimiter::NishikawaR3 : method}};
        std::vector<EulerLimiterCell> data(mesh.cell_count());
        const auto wall_max = [&](const std::span<const ConservativeGradient> slopes) {
            double maximum{};
            for (const auto face : walls)
            {
                const auto n{normal_at(mesh, face)};
                const auto cell{mesh.face_adjacencies()[face].owner};
                for (const auto &point : rule.face_points(face))
                {
                    const auto q{fit.evaluate(cell, state.state(cell), slopes[cell], point.point)};
                    maximum = std::max(maximum, std::abs(n.x * q.momentum_x + n.y * q.momentum_r));
                }
            }
            return maximum;
        };
        double before{}, limited{};
        const EulerGradientAdjustment hook{[&](const auto &field, auto slopes) {
            prepared.apply(field, slopes);
            before = wall_max(slopes);
            if (method != ReconstructionLimiter::None)
                limiter.apply(field, slopes, data);
            limited = wall_max(slopes);
        }};
        EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};
        op.assemble_traced(state, trace, {}, hook);
        const auto &repairs{op.assembly().positivity()};
        const auto slopes{op.reconstructed_gradients()};
        for (Index cell = 0; cell < mesh.cell_count(); ++cell)
        {
            const auto u{state.state(cell)};
            const auto q{integrate_axisymmetric_cell<4>(mesh, cell, [&](const long double x, const long double r) {
                             return values(
                                 fit.evaluate(cell, u, slopes[cell], {static_cast<double>(x), static_cast<double>(r)}));
                         }).volume_average()};
            require_wall(maximum_absolute(subtract(q, values(u))) < 4e-13L &&
                             fit.evaluate(cell, u, slopes[cell], {0, 0}).momentum_r == 0,
                         "Wall stress must preserve mean and axis parity.");
        }
        auto minimum{1.};
        if (method != ReconstructionLimiter::None)
            for (const auto &entry : data)
                minimum = std::min(minimum, entry.coefficient[1]);
        std::cout << "wall," << euler_limiter_name(method) << ',' << before << ',' << limited << ',' << wall_max(slopes)
                  << ',' << minimum << ',' << repairs.corrected_cells << ',' << repairs.minimum_coefficient << '\n';
    }
}
} // namespace

int main(int argc, char **argv)
try
{
    const std::span args{argv, static_cast<std::size_t>(argc)};
    std::cout << std::scientific << std::setprecision(std::numeric_limits<long double>::max_digits10);
    if (args.size() == 2 && std::string_view{args[1]} == "scalar")
        scalar_curves();
    else if (args.size() == 1)
    {
        unit_controls();
        smooth_polynomials();
        wall_contraction();
    }
    else
        throw std::invalid_argument("Expected no argument or scalar.");
}
catch (const std::exception &error)
{
    std::cerr << error.what() << '\n';
    return 1;
}
