#include "support/EulerGeometricWallCases.hpp"

#include <iomanip>

namespace
{
using namespace cfd;
using namespace cfd::detail;
using namespace cfd::verification;
using namespace cfd::verification::all_mach;
constexpr auto pi{std::numbers::pi_v<long double>};
constexpr long double amplitude{1e-6L};

Sample smooth(const WallShape shape, const long double mach, const long double x, const long double r)
{
    if (shape == WallShape::Tube)
        return Profile{false, mach}.evaluate(x, r);
    // Stream function M A(x) r^2 (R(x)^2-r^2), tangent to r=R(x).
    const long double a{x - 1}, b{2.4L - x}, envelope{2 * a * a * b * b}, derivative{4 * a * b * (b - a)};
    const long double radius{x / 2}, r2{r * r};
    return {.u = 2 * mach * envelope * (radius * radius - 2 * r2),
            .v = -mach * r * (derivative * (radius * radius - r2) + envelope * radius),
            .p = thermal_pressure + mach * mach * a * b * (1 + r2)};
}

Values exact_face(const Mesh &mesh, const Index face, const WallShape shape, const long double mach)
{
    const auto [i, j]{mesh.faces()[face].node_ids};
    const auto a{mesh.nodes()[i]}, b{mesh.nodes()[j]};
    const auto n{normal_at(mesh, face)};
    const auto length{mesh.face_lengths()[face]};
    Values out{};
    for (Index k = 0; k < axisymmetric_quadrature::nodes.size(); ++k)
    {
        const auto t{(1 + axisymmetric_quadrature::nodes.at(k)) / 2};
        const auto x{std::lerp(static_cast<long double>(a.x), static_cast<long double>(b.x), t)};
        const auto r{std::lerp(static_cast<long double>(a.y), static_cast<long double>(b.y), t)};
        add_weighted(out, analytical_flux(smooth(shape, mach, x, r), n),
                     pi * r * length * axisymmetric_quadrature::weights.at(k));
    }
    return out;
}

struct MomentumNorm
{
    std::array<long double, 2> sums{};

    void add(const Values &value, const double volume)
    {
        sums[0] += value[1] * value[1] / volume;
        sums[1] += value[2] * value[2] / volume;
    }

    void print(const long double volume, const long double mach) const
    {
        for (const auto sum : sums)
            std::cout << ',' << std::sqrt(sum / volume) / (mach * mach);
    }
};

void frozen(const WallShape shape, const long double mach, const EulerNumericalFlux flux, const WallFit fit,
            const bool limited)
{
    constexpr Index n{16};
    const auto built{wall_mesh(n, n, shape)};
    const auto &mesh{built.mesh};
    const auto means{wall_means(
        mesh, [&](const long double x, const long double r) { return conservative(smooth(shape, mach, x, r)); })};
    const EulerReconstructionLimiterOptions limiter{.method = limited ? ReconstructionLimiter::NishikawaR3
                                                                      : ReconstructionLimiter::None};
    GeometricWallExperiment run{mesh, wall_boundaries(), fit, flux, EulerPositivity::ConservativeContraction, limiter};
    run.assemble(means);
    const auto &op{run.op};
    const AxisymmetricEulerQuadrature rule{op.geometry(), EulerFaceRule::GaussTwoPoint};
    std::vector<Index> wall_count(mesh.cell_count());
    for (Index face = 0; face < mesh.face_count(); ++face)
        if (slip_face(op, face))
            ++wall_count.at(mesh.face_adjacencies()[face].owner);

    enum class Group : std::uint8_t
    {
        Axial,
        Cylinder,
        Incline,
        Corner,
        Interior,
        Source,
        GroupCount
    };

    std::array<CellRates, static_cast<Index>(Group::GroupCount)> rate;
    for (auto &row : rate)
        row.resize(mesh.cell_count());
    std::array<long double, static_cast<Index>(Group::Interior)> area{}, wall_normal2{}, wall_tangent2{};
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto adjacent{mesh.face_adjacencies()[face]};
        const auto numerical{values(run.trace.face_fluxes()[face])};
        auto group{Group::Interior};
        if (adjacent.is_boundary())
        {
            require_wall(numerical[0] == 0 && numerical[3] == 0, "The frozen wall transported mass or energy.");
            if (!slip_face(op, face))
                continue;
            const auto normal{normal_at(mesh, face)};
            group = wall_count.at(adjacent.owner) > 1 ? Group::Corner
                    : normal.y == 0                   ? Group::Axial
                    : normal.x == 0                   ? Group::Cylinder
                                                      : Group::Incline;
            const auto cell{adjacent.owner};
            for (const auto &point : rule.face_points(face))
            {
                const auto q{op.reconstruction()->evaluate(cell, means.state(cell), op.reconstructed_gradients()[cell],
                                                           point.point)};
                const auto prim{wall_gas.evaluate(q).primitive};
                const auto exact{smooth(shape, mach, point.point.x, point.point.y)};
                const auto un{normal_speed(prim, normal)};
                const auto ut{-(prim.velocity_x - exact.u) * normal.y + (prim.velocity_r - exact.v) * normal.x};
                area.at(static_cast<Index>(group)) += point.weight;
                wall_normal2.at(static_cast<Index>(group)) += point.weight * un * un;
                wall_tangent2.at(static_cast<Index>(group)) += point.weight * ut * ut;
            }
        }
        accumulate_face(rate.at(static_cast<Index>(group)), adjacent,
                        subtract(numerical, exact_face(mesh, face, shape, mach)));
    }
    MomentumNorm total;
    std::array<MomentumNorm, static_cast<Index>(Group::GroupCount)> norms;
    long double volume{};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto exact{integrate_axisymmetric_cell<1>(mesh, cell, [&](const long double x, const long double r) {
            return std::array{smooth(shape, mach, x, r).p};
        })};
        rate.at(static_cast<Index>(Group::Source)).at(cell)[2] =
            run.trace.cell_radial_sources()[cell] - 2 * pi * exact.meridional[0];
        const auto v{op.geometry().cell_volumes()[cell]};
        Values all{};
        volume += v;
        for (Index group = 0; group < rate.size(); ++group)
        {
            const auto &q{rate.at(group).at(cell)};
            norms.at(group).add(q, v);
            add_weighted(all, q, 1);
        }
        total.add(all, v);
    }
    auto physical{values(op.boundary_outflow())};
    physical[2] -= op.radial_source();
    add_weighted(physical, sum_rates(op.residual()), 1);
    require_wall(maximum_absolute(physical) < 2e-12L, "The frozen physical face ledger did not close.");
    std::cout << "frozen," << static_cast<int>(shape) << ',' << mach << ',' << static_cast<int>(flux) << ','
              << name(fit) << ',' << limited << ',' << op.assembly().positivity().corrected_cells;
    total.print(volume, mach);
    for (const auto &norm : norms)
        norm.print(volume, mach);
    for (Index k = 0; k < area.size(); ++k)
    {
        std::cout << ',' << area.at(k);
        std::cout << ',' << (area.at(k) > 0 ? std::sqrt(wall_normal2.at(k) / area.at(k)) / mach : 0);
        std::cout << ',' << (area.at(k) > 0 ? std::sqrt(wall_tangent2.at(k) / area.at(k)) / mach : 0);
    }
    std::cout << '\n';
}

enum class Acoustic : std::uint8_t
{
    Axial,
    Radial,
    ConePulse,
    AlternatingAxial,
    AlternatingRadial
};

bool alternating(const Acoustic mode)
{
    return mode == Acoustic::AlternatingAxial || mode == Acoustic::AlternatingRadial;
}

Values acoustic_reference(const Acoustic mode, const long double x, const long double r, const long double t)
{
    long double pressure{}, ux{}, ur{};
    if (mode == Acoustic::Axial)
    {
        pressure = std::cos(pi * x) * std::cos(pi * t);
        ux = std::sin(pi * x) * std::sin(pi * t);
    }
    else if (mode == Acoustic::Radial)
    {
        constexpr long double k{3.8317059702075123156L}; // First positive zero of J1.
        pressure = std::cyl_bessel_j(0.L, k * r) * std::cos(k * t);
        ur = std::cyl_bessel_j(1.L, k * r) * std::sin(k * t);
    }
    else if (mode == Acoustic::ConePulse)
    {
        // Spherical velocity potential phi=F(s-t)/s, c0=rho0=1.
        constexpr long double center{1.65L}, half_width{.18L};
        const long double s{std::hypot(x, r)}, z{(s - t - center) / half_width};
        if (std::abs(z) < 1)
        {
            const long double bump{1 - z * z}, value{half_width * bump * bump * bump * bump};
            const long double derivative{-8 * z * bump * bump * bump};
            pressure = derivative / s;
            const auto u{derivative / s - value / (s * s)};
            ux = u * x / s;
            ur = u * r / s;
        }
    }
    const auto density{1 + amplitude * pressure};
    return {density, density * amplitude * ux, density * amplitude * ur,
            (thermal_pressure + amplitude * pressure) / (all_mach::gamma - 1) +
                .5L * density * amplitude * amplitude * (ux * ux + ur * ur)};
}

struct AcousticBalance
{
    Values rates{};
    double cfl{};
};

void euler_rate(GeometricWallExperiment &run, const ConservativeField &state, const double dt, AcousticBalance &diag)
{
    run.assemble(state);
    const auto volume{run.op.geometry().cell_volumes()};
    for (Index cell = 0; cell < state.size(); ++cell)
        diag.cfl = std::max(diag.cfl, dt * run.op.wave_sums()[cell] / volume[cell]);
    require_wall(diag.cfl < .2, "Acoustic comparison exceeded its fixed sequence CFL cap.");
    Values physical{};
    add_weighted(physical, values(run.op.boundary_outflow()), -1);
    physical[2] += run.op.radial_source();
    require_wall(maximum_absolute(subtract(physical, sum_rates(run.op.residual()))) < 2e-12L,
                 "Closed acoustic residual did not balance; internal faces must cancel.");
    add_weighted(diag.rates, physical, .5L * dt);
}

void euler_stage(ConservativeField &to, const ConservativeField &from, const AxisymmetricEulerSpatialOperator &op,
                 const double dt)
{
    const auto volume{op.geometry().cell_volumes()};
    for (Index cell = 0; cell < to.size(); ++cell)
    {
        auto q{values(from.state(cell))};
        add_weighted(q, values(op.residual().state(cell)), static_cast<long double>(dt) / volume[cell]);
        const auto next{conservative_state(q)};
        static_cast<void>(wall_gas.evaluate(next));
        to.set_state(cell, next);
    }
}

std::array<long double, 3> signal(const Acoustic mode, const PrimitiveState q)
{
    // Project velocity onto axial/radial directions for the cylinder, and
    // onto wall-normal/tangential directions for the cone.
    const Vector2 n{mode == Acoustic::ConePulse                                         ? -1 / std::sqrt(5.)
                    : (mode == Acoustic::Radial || mode == Acoustic::AlternatingRadial) ? 0.
                                                                                        : 1.,
                    mode == Acoustic::ConePulse                                         ? 2 / std::sqrt(5.)
                    : (mode == Acoustic::Radial || mode == Acoustic::AlternatingRadial) ? 1.
                                                                                        : 0.};
    return {(q.pressure - thermal_pressure) / amplitude, (q.velocity_x * n.x + q.velocity_r * n.y) / amplitude,
            (-q.velocity_x * n.y + q.velocity_r * n.x) / amplitude};
}

struct TimeFit
{
    long double gg{}, gd{}, dd{}, gy{}, dy{};

    void add(const long double target, const long double derivative, const long double measured, const double v)
    {
        gg += v * target * target;
        gd += v * target * derivative;
        dd += v * derivative * derivative;
        gy += v * target * measured;
        dy += v * derivative * measured;
    }

    std::pair<long double, long double> estimate() const
    {
        const long double det{gg * dd - gd * gd};
        require_wall(det > 0, "The linear phase and amplitude fit is underdetermined.");
        const auto gain{(gy * dd - dy * gd) / det};
        require_wall(gain > 0, "The acoustic comparison cannot estimate a small time shift.");
        return {gain, (gy * gd - dy * gg) / (det * gain)};
    }
};

void acoustic(const Acoustic mode, const WallFit choice, const bool finer = false)
{
    const bool axial{mode == Acoustic::Axial || mode == Acoustic::AlternatingAxial};
    const bool cone{mode == Acoustic::ConePulse};
    const Index nx{cone ? (finer ? 40U : 20U) : axial ? 32U : 3U}, nr{cone ? (finer ? 20U : 10U) : axial ? 2U : 24U};
    const double end{cone ? .12 : .5};
    const Index steps{cone ? (finer ? 256U : 128U) : 512U};
    const double dt{end / static_cast<double>(steps)};
    const auto built{wall_mesh(nx, nr, cone ? WallShape::Cone : WallShape::Tube)};
    const auto &mesh{built.mesh};
    const auto reference = [&](const long double t) {
        return wall_means(mesh,
                          [&](const long double x, const long double r) { return acoustic_reference(mode, x, r, t); });
    };
    auto field{reference(0)};
    if (alternating(mode))
        for (Index c = 0; c < field.size(); ++c)
        {
            const Index parity{axial ? c % nx : c / nx};
            const auto r{mesh.cell_centers()[c].y};
            const double u{static_cast<double>(amplitude) * (parity % 2 == 0 ? 1 : -1)};
            field.set_state(c, wall_gas.to_conservative({1, axial ? u : 0., axial ? 0. : 4 * u * r * (1 - r),
                                                         static_cast<double>(thermal_pressure)}));
        }
    GeometricWallExperiment run{mesh, wall_boundaries(), choice};
    const auto volume{run.op.geometry().cell_volumes()};
    const auto initial{sum_rates(field, volume)};
    ConservativeField stage{mesh.cell_count()}, second{mesh.cell_count()};
    AcousticBalance ledger;
    for (Index step = 0; step < steps; ++step)
    {
        euler_rate(run, field, dt, ledger);
        euler_stage(stage, field, run.op, dt);
        euler_rate(run, stage, dt, ledger);
        euler_stage(second, stage, run.op, dt);
        for (Index cell = 0; cell < field.size(); ++cell)
        {
            Values q{};
            add_weighted(q, values(field.state(cell)), .5L);
            add_weighted(q, values(second.state(cell)), .5L);
            const auto value{conservative_state(q)};
            static_cast<void>(wall_gas.evaluate(value));
            field.set_state(cell, value);
        }
    }
    const auto balance{subtract(subtract(sum_rates(field, volume), initial), ledger.rates)};
    require_wall(maximum_absolute(balance) < 2e-12L, "The accepted acoustic RK stages did not close their ledger.");
    constexpr long double epsilon{1e-4L};
    const auto exact{reference(end)}, before{reference(end - epsilon)}, after{reference(end + epsilon)};
    long double v{};
    std::array<long double, 3> rms{};
    TimeFit time_fit;
    for (Index c = 0; c < field.size(); ++c)
    {
        const auto measured{signal(mode, wall_gas.evaluate(field.state(c)).primitive)};
        const auto analytical{signal(mode, wall_gas.evaluate(exact.state(c)).primitive)};
        const auto earlier{signal(mode, wall_gas.evaluate(before.state(c)).primitive)};
        const auto later{signal(mode, wall_gas.evaluate(after.state(c)).primitive)};
        for (Index k = 0; k < rms.size(); ++k)
        {
            const auto e{measured.at(k) - analytical.at(k)};
            rms.at(k) += volume[c] * e * e;
            if (!alternating(mode))
                time_fit.add(analytical.at(k), (later.at(k) - earlier.at(k)) / (2 * epsilon), measured.at(k),
                             volume[c]);
        }
        v += volume[c];
    }
    const auto [gain, delay]{alternating(mode) ? std::pair{0.L, 0.L} : time_fit.estimate()};
    std::cout << "acoustic," << static_cast<int>(mode) << ',' << name(choice) << ',' << nx << ',' << nr;
    for (const auto e : rms)
        std::cout << ',' << std::sqrt(e / v);
    std::cout << ',' << gain << ',' << delay << ',' << ledger.cfl;
    print_values(balance);
    std::cout << '\n';
}
} // namespace

int main(const int argc, const char *const *argv)
try
{
    if (argc != 2)
        throw std::invalid_argument("Expected frozen, acoustics, cone-fine, integrated or interactions.");
    std::cout << std::scientific << std::setprecision(17);
    const std::string_view mode{argv[1]};
    if (mode == "frozen")
        for (const auto geometry : {WallShape::Tube, WallShape::Cone})
            for (const auto mach : {.001L, .01L})
                for (const auto flux : {EulerNumericalFlux::Slau2, EulerNumericalFlux::Rusanov})
                    for (const auto fit : wall_fits)
                        frozen(geometry, mach, flux, fit, false);
    else if (mode == "interactions")
        for (const auto geometry : {WallShape::Tube, WallShape::Cone})
            frozen(geometry, .001L, EulerNumericalFlux::Slau2, WallFit::Geometric, true);
    else if (mode == "integrated")
    {
        frozen(WallShape::Tube, .001L, EulerNumericalFlux::Slau2, WallFit::Integrated, false);
        frozen(WallShape::Tube, .001L, EulerNumericalFlux::Rusanov, WallFit::Integrated, false);
        for (const auto item :
             {Acoustic::Axial, Acoustic::AlternatingAxial, Acoustic::Radial, Acoustic::AlternatingRadial})
            acoustic(item, WallFit::Integrated);
    }
    else if (mode == "cone-fine")
        for (const auto fit : wall_fits)
            acoustic(Acoustic::ConePulse, fit, true);
    else if (mode == "acoustics")
        for (const auto item : {Acoustic::Axial, Acoustic::AlternatingAxial, Acoustic::Radial,
                                Acoustic::AlternatingRadial, Acoustic::ConePulse})
            for (const auto fit : wall_fits)
                acoustic(item, fit);
    else
        throw std::invalid_argument("Unknown geometric wall study.");
}
catch (const std::exception &error)
{
    std::cerr << error.what() << '\n';
    return 1;
}
