#include "cfd/io/NavierStokesCheckpoint.hpp"
#include "support/NavierStokesOpenCases.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <string_view>

namespace
{
using namespace cfd;
using namespace cfd::verification;
using Contract = ViscousTemperatureContract;
using Clock = std::chrono::steady_clock;

constexpr double k{1};

const CaloricallyPerfectGas &reference_gas()
{
    static const CaloricallyPerfectGas gas{1.5, .5}; // Unit cv for the scalar comparison at unit density.
    return gas;
}

constexpr std::array<ViscousWallPatch, 4> axis_walls{ViscousAxis{}, NoSlipWall{}, NoSlipWall{}, NoSlipWall{}};

enum class Profile : std::uint8_t
{
    Uniform,
    Axial,
    Affine,
    Even,
    Smooth,
    NearMinimum,
    Log,
    Jump,
    StrongJump,
    Alternating
};

struct Field
{
    double temperature{};
    Vector2 gradient{};
    double laplacian{};
};

Field exact(const Point2 p, const Profile profile)
{
    const auto [x, r]{p};
    switch (profile)
    {
    case Profile::Uniform:
        return {4};
    case Profile::Axial:
        return {4 + .4 * x, {.4, 0}};
    case Profile::Affine:
        return {4 + .4 * x - .3 * r, {.4, -.3}, -.3 / r};
    case Profile::Even:
        return {4 + .6 * r * r, {0, 1.2 * r}, 2.4};
    case Profile::Smooth: {
        constexpr double a{2 * std::numbers::pi};
        const double cx{std::cos(a * x)}, cr{std::cos(a * r)}, sr{std::sin(a * r)};
        return {4 + cx * cr,
                {-a * std::sin(a * x) * cr, -a * cx * sr},
                -2 * a * a * cx * cr - (r > 0 ? a * cx * sr / r : a * a * cx)};
    }
    case Profile::Log:
        return {4 + std::log(r), {0, 1 / r}};
    case Profile::NearMinimum:
        return {5 + 2e4 * (x - .5) * (x - .5), {4e4 * (x - .5), 0}, 4e4};
    case Profile::Jump:
        return {p.x < .5 ? 3343.5658 : 300};
    case Profile::StrongJump:
        return {p.x < .375 ? 5000. : 5.};
    case Profile::Alternating:
        break;
    }
    throw std::logic_error("The alternating input is defined on cells.");
}

void check(const bool valid, const std::string_view message)
{
    if (!valid)
        throw std::runtime_error(std::string{message});
}

bool identical(const double lhs, const double rhs)
{
    return std::bit_cast<std::uint64_t>(lhs) == std::bit_cast<std::uint64_t>(rhs);
}

void equal_fields(const ConservativeField &a, const ConservativeField &b)
{
    check(a.size() == b.size(), "Field cardinality changed");
    for (Index cell = 0; cell < a.size(); ++cell)
    {
        const auto x{a.state(cell)}, y{b.state(cell)};
        check(identical(x.density, y.density) && identical(x.momentum_x, y.momentum_x) &&
                  identical(x.momentum_r, y.momentum_r) && identical(x.total_energy_density, y.total_energy_density),
              "Accepted fields or residuals differ in bits");
    }
}

template <class Test> void refuses(Test test, const std::string_view fragment)
{
    try
    {
        test();
    }
    catch (const std::exception &error)
    {
        check(std::string_view{error.what()}.find(fragment) != std::string_view::npos, error.what());
        return;
    }
    throw std::runtime_error("Expected a rejection");
}

struct Frozen
{
    AxisymmetricGeometry geometry;
    AxisymmetricPhysicalGradients gradients;
    detail::AxisymmetricEulerQuadrature quadrature;
    std::vector<PhysicalPrimitives> means;
    std::vector<PhysicalGradientPolynomial> polynomials;
    std::vector<double> lower, theta;

    Frozen(const Mesh &grid, const PhysicalGradientBasis basis)
        : geometry(grid), gradients(geometry, basis), quadrature(geometry, detail::EulerFaceRule::GaussTwoPoint),
          means(grid.cell_count()), polynomials(means.size()), lower(means.size()), theta(means.size())
    {
    }

    [[nodiscard]] const Mesh &mesh() const
    {
        return geometry.mesh();
    }

    void set(const Profile profile)
    {
        for (Index i = 0; i < means.size(); ++i)
        {
            const auto p{gradients.geometry().volume_centers()[i]};
            if (profile == Profile::Jump || profile == Profile::StrongJump)
                means.at(i).temperature = exact(p, profile).temperature;
            else if (profile == Profile::Alternating)
                means.at(i).temperature = i % 2 == 0 ? 5 : 3;
            else
                means.at(i).temperature = static_cast<double>(
                    integrate_axisymmetric_cell<1>(
                        mesh(), i,
                        [profile](long double x, long double r) {
                            return std::array<long double, 1>{
                                exact({static_cast<double>(x), static_cast<double>(r)}, profile).temperature};
                        })
                        .volume_average()
                        .front());
        }
    }

    void fit()
    {
        gradients.fit_into(means, polynomials);
    }

    // Pilot B. Constrain only cells with a nonpositive extrapolation, using a
    // floor from strictly positive adjacent proxies. Apply one contraction to
    // the whole temperature polynomial before the face correction.
    Index contract()
    {
        for (Index c = 0; c < means.size(); ++c)
            lower.at(c) = means.at(c).temperature;
        std::ranges::fill(theta, 1.);
        for (const auto adj : mesh().face_adjacencies())
            if (!adj.is_boundary())
            {
                lower.at(adj.owner) = std::min(lower.at(adj.owner), means.at(adj.neighbor).temperature);
                lower.at(adj.neighbor) = std::min(lower.at(adj.neighbor), means.at(adj.owner).temperature);
            }
        for (Index face = 0; face < mesh().face_count(); ++face)
        {
            const auto adj{mesh().face_adjacencies()[face]};
            for (const auto q : quadrature.face_points(face))
                for (const auto c : {adj.owner, adj.neighbor})
                    if (c != invalid_index)
                    {
                        const auto t{gradients.sample_cell(c, q.point, polynomials.at(c)).value.temperature};
                        if (t <= 0)
                        {
                            const long double mean{means.at(c).temperature};
                            const auto bound{static_cast<double>((mean - lower.at(c)) / (mean - t))};
                            theta.at(c) = std::min(theta.at(c), std::nextafter(bound, 0.));
                        }
                    }
        }
        Index count{};
        for (Index c = 0; c < means.size(); ++c)
            if (theta.at(c) != 1)
            {
                auto &coefficients{polynomials.at(c).temperature};
                coefficients.x *= theta.at(c);
                coefficients.y *= theta.at(c);
                ++count;
            }
        return count;
    }

    PhysicalGradientSample sample(const Index face, const Point2 p) const
    {
        const auto adj{mesh().face_adjacencies()[face]};
        return adj.is_boundary() ? gradients.sample_cell(adj.owner, p, polynomials.at(adj.owner))
                                 : gradients.sample_internal_face(face, p, polynomials);
    }

    std::vector<double> insulated_rate() const
    {
        std::vector<double> result(means.size());
        for (Index face = 0; face < mesh().face_count(); ++face)
        {
            const auto adj{mesh().face_adjacencies()[face]};
            if (adj.is_boundary())
                continue;
            const auto normal{physical::normal(mesh(), face)};
            for (const auto q : quadrature.face_points(face))
            {
                const double outward{-k * physical::dot(sample(face, q.point).temperature_gradient, normal) * q.weight};
                result.at(adj.owner) -= outward;
                result.at(adj.neighbor) += outward;
            }
        }
        return result;
    }
};

enum class Region : std::uint8_t
{
    All,
    Interior,
    Boundary,
    Corner,
    FirstRing,
    MixedInterface,
    Count
};

constexpr std::array regions{"all", "interior", "boundary", "corner", "first-ring", "tri-quad"};

struct CellLocation
{
    bool axis{}, corner{};
    std::size_t nodes{};
};

std::vector<CellLocation> cell_locations(const Mesh &mesh)
{
    std::vector<CellLocation> cells(mesh.cell_count());
    const auto offsets{mesh.cell_node_offsets()};
    for (Index c = 0; c < mesh.cell_count(); ++c)
    {
        const auto size{offsets[c + 1] - offsets[c]};
        const auto faces{mesh.cell_faces().subspan(offsets[c], size)};
        const auto nodes{mesh.cell_nodes().subspan(offsets[c], size)};
        cells.at(c) = {
            std::ranges::any_of(nodes, [&](Index n) { return mesh.nodes()[n].y == 0; }),
            std::ranges::count_if(faces, [&](Index f) { return mesh.face_adjacencies()[f].is_boundary(); }) >= 2, size};
    }
    return cells;
}

struct Norm
{
    long double absolute{}, square{}, weight{};
    double maximum{};

    void add(const double error, const double w)
    {
        absolute += std::abs(error) * w;
        square += static_cast<long double>(error) * error * w;
        weight += w;
        maximum = std::max(maximum, std::abs(error));
    }
};

using Norms = std::array<Norm, regions.size()>;

void add(Norms &norm, const std::array<bool, regions.size()> &selected, double error, double weight)
{
    for (std::size_t i = 0; i < norm.size(); ++i)
        if (selected.at(i))
            norm.at(i).add(error, weight);
}

double exact_heat(const Mesh &mesh, const Index face, const Profile profile)
{
    const auto nodes{mesh.faces()[face].node_ids};
    const auto a{mesh.nodes()[nodes[0]]}, b{mesh.nodes()[nodes[1]]};
    const auto n{physical::normal(mesh, face)};
    long double result{};
    for (std::size_t i = 0; i < axisymmetric_quadrature::nodes.size(); ++i)
    {
        const auto t{static_cast<double>((1 + axisymmetric_quadrature::nodes.at(i)) / 2)};
        const Point2 p{std::lerp(a.x, b.x, t), std::lerp(a.y, b.y, t)};
        result -= k * physical::dot(exact(p, profile).gradient, n) * axisymmetric_quadrature::weights.at(i) *
                  std::numbers::pi_v<long double> * mesh.face_lengths()[face] * p.y;
    }
    return static_cast<double>(result);
}

void smooth_case(Frozen &f, const Index n, const std::string_view family, const Profile profile,
                 const std::string_view field)
{
    f.set(profile);
    f.fit();
    check(f.contract() == 0, "Pilot B must be inactive on smooth positive reference data");
    const auto &mesh{f.mesh()};
    const auto locations{cell_locations(mesh)};
    std::array<Norms, 7> norms{};
    constexpr std::array labels{"trace",
                                "gradient",
                                "normal",
                                "integrated_flux_per_area",
                                "quadrature_flux_per_area",
                                "energy_rate",
                                "energy_rate_exact_boundary"};
    std::vector<double> integrated(mesh.cell_count()), exact_boundary(mesh.cell_count());
    double minimum{std::numeric_limits<double>::infinity()};
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        const auto points{f.quadrature.face_points(face)};
        if (points.empty())
            continue;
        const auto adj{mesh.face_adjacencies()[face]};
        const auto owner{locations.at(adj.owner)};
        const auto neighbor{adj.is_boundary() ? CellLocation{} : locations.at(adj.neighbor)};
        const std::array selected{true,
                                  !adj.is_boundary(),
                                  adj.is_boundary(),
                                  owner.corner || neighbor.corner,
                                  owner.axis || neighbor.axis,
                                  !adj.is_boundary() && owner.nodes != neighbor.nodes};
        const auto normal{physical::normal(mesh, face)};
        double numerical{}, quadrature{}, area{};
        for (const auto q : points)
        {
            const auto s{f.sample(face, q.point)};
            const auto ref{exact(q.point, profile)};
            const double grad{physical::dot(s.temperature_gradient, normal)};
            const double true_grad{physical::dot(ref.gradient, normal)};
            minimum = std::min(minimum, s.value.temperature);
            add(norms.at(0), selected, s.value.temperature - ref.temperature, q.weight);
            add(norms.at(1), selected,
                std::hypot(s.temperature_gradient.x - ref.gradient.x, s.temperature_gradient.y - ref.gradient.y),
                q.weight);
            add(norms.at(2), selected, grad - true_grad, q.weight);
            numerical -= k * grad * q.weight;
            quadrature -= k * true_grad * q.weight;
            area += q.weight;
        }
        const double analytic{exact_heat(mesh, face, profile)};
        add(norms.at(3), selected, (numerical - analytic) / area, area);
        add(norms.at(4), selected, (quadrature - analytic) / area, area);
        integrated.at(adj.owner) -= numerical;
        exact_boundary.at(adj.owner) -= adj.is_boundary() ? analytic : numerical;
        if (!adj.is_boundary())
        {
            integrated.at(adj.neighbor) += numerical;
            exact_boundary.at(adj.neighbor) += numerical;
        }
    }
    check(minimum > 0, "Smooth reference produced a nonpositive trace");
    for (Index c = 0; c < mesh.cell_count(); ++c)
    {
        const auto p{locations.at(c)};
        const auto &volume{f.geometry.cell_volumes()[c]};
        const auto v{integrate_axisymmetric_cell<1>(
                         mesh, c,
                         [profile](long double x, long double r) {
                             return std::array<long double, 1>{
                                 k * exact({static_cast<double>(x), static_cast<double>(r)}, profile).laplacian};
                         })
                         .volume_average()
                         .front()};
        const auto offsets{mesh.cell_node_offsets()};
        const auto faces{mesh.cell_faces().subspan(offsets[c], p.nodes)};
        const bool exterior{
            std::ranges::any_of(faces, [&](Index id) { return mesh.face_adjacencies()[id].is_boundary(); })};
        const std::array selected{true, !exterior, exterior, p.corner, p.axis, false};
        add(norms.at(5), selected, integrated.at(c) / volume - static_cast<double>(v), volume);
        add(norms.at(6), selected, exact_boundary.at(c) / volume - static_cast<double>(v), volume);
    }
    for (std::size_t i = 0; i < norms.size(); ++i)
        for (std::size_t j = 0; j < regions.size(); ++j)
            if (const auto &v{norms.at(i).at(j)}; v.weight > 0)
            {
                const auto l2{std::sqrt(v.square / v.weight)};
                if (profile == Profile::Uniform || profile == Profile::Axial || profile == Profile::Affine ||
                    profile == Profile::Even)
                    check(l2 < 2e-8, "Affine/parity exactness failed");
                std::cout << family << ',' << field << ',' << n << ',' << regions.at(j) << ',' << labels.at(i) << ','
                          << v.absolute / v.weight << ',' << l2 << ',' << v.maximum << ',' << minimum << '\n';
            }
}

void smooth()
{
    std::cout << "grid,field,n,region,quantity,L1,L2,Linf,min_trace\n";
    for (const Index n : {8, 16, 32})
    {
        const auto tube{physical::make_mesh(n, {})};
        Frozen a{tube, PhysicalGradientBasis::AxisParity};
        smooth_case(a, n, "tube-quad", Profile::Smooth, "extrema");
        smooth_case(a, n, "tube-quad", Profile::Even, "even");
        const auto annulus{physical::make_mesh(n, {.inner_radius = .3})};
        Frozen b{annulus, PhysicalGradientBasis::Affine};
        smooth_case(b, n, "annulus-quad", Profile::Log, "log");
        const auto deformed{physical::make_mesh(n, {.skew = .28, .stretch = .55, .curve = .05})};
        Frozen c{deformed, PhysicalGradientBasis::AxisParity};
        smooth_case(c, n, "oblique-quad", Profile::Smooth, "extrema");
        const auto tri{physical::make_mesh(n, {EulerTubeCells::Triangle, .3, .18, .4, .04})};
        Frozen d{tri, PhysicalGradientBasis::Affine};
        smooth_case(d, n, "annulus-tri", Profile::Log, "log");
        const auto hybrid{physical::make_mesh(n, {EulerTubeCells::Mixed, 0, .28, .6, .06})};
        Frozen e{hybrid, PhysicalGradientBasis::AxisParity};
        smooth_case(e, n, "oblique-hybrid", Profile::Smooth, "extrema");
        if (n == 8)
        {
            smooth_case(a, n, "tube-quad", Profile::Uniform, "uniform");
            smooth_case(a, n, "tube-quad", Profile::Axial, "axial");
            smooth_case(b, n, "annulus-quad", Profile::Affine, "affine");
        }
    }
}

struct JumpResult
{
    double minimum{std::numeric_limits<double>::infinity()}, maximum{};
    Index negatives{};
};

JumpResult summarize(const Frozen &f)
{
    JumpResult result;
    for (Index face = 0; face < f.mesh().face_count(); ++face)
        for (const auto q : f.quadrature.face_points(face))
        {
            const double t{f.sample(face, q.point).value.temperature};
            result.minimum = std::min(result.minimum, t);
            result.maximum = std::max(result.maximum, t);
            result.negatives += t <= 0;
        }
    return result;
}

void jump_case(Frozen &f, const Profile profile, const std::string_view name, const bool write_faces)
{
    f.set(profile);
    f.fit();
    const auto unbounded{summarize(f)};
    const auto raw{f.polynomials};
    const auto rates{f.insulated_rate()};
    const auto activated{f.contract()};
    const auto limited{summarize(f)};
    check(limited.minimum > 0, "Variant B must have positive controlled traces");
    const auto limited_rates{f.insulated_rate()};
    double delta{}, max_mean_error{};
    for (Index c = 0; c < f.means.size(); ++c)
    {
        delta = std::max(delta, std::abs(limited_rates.at(c) - rates.at(c)));
        const auto integral{
            integrate_axisymmetric_cell<1>(f.mesh(), c,
                                           [&](long double x, long double r) {
                                               return std::array<long double, 1>{
                                                   f.gradients
                                                       .sample_cell(c, {static_cast<double>(x), static_cast<double>(r)},
                                                                    f.polynomials.at(c))
                                                       .value.temperature};
                                           })
                .volume_average()
                .front()};
        max_mean_error = std::max(max_mean_error, std::abs(static_cast<double>(integral) - f.means.at(c).temperature));
    }
    const auto total = [](std::span<const double> v) { return std::accumulate(v.begin(), v.end(), 0.L); };
    const auto scale{
        std::accumulate(rates.begin(), rates.end(), 1.L, [](long double t, double v) { return t + std::abs(v); })};
    check(std::abs(total(rates)) <= 2e-13L * scale && std::abs(total(limited_rates)) <= 2e-13L * scale,
          "Internal fluxes must cancel globally");
    const double hot{std::ranges::max(f.means, {}, &PhysicalPrimitives::temperature).temperature};
    check(max_mean_error < 2e-13 * hot, "Pilot B must preserve the primitive polynomial mean");
    if (profile == Profile::Jump && write_faces)
    {
        check(unbounded.negatives > 0 && activated > 0, "The reduced warm/cold fixture must reproduce the defect");
        check(delta < 1e-8 * hot, "Axis-aligned chord correction should preserve this 1-D heat flux");
    }
    std::cerr << name << ',' << unbounded.minimum << ',' << unbounded.maximum << ',' << unbounded.negatives << ','
              << limited.minimum << ',' << limited.maximum << ',' << activated << ',' << delta << ',' << total(rates)
              << ',' << total(limited_rates) << ',' << max_mean_error << '\n';
    if (!write_faces)
        return;

    std::cout << "face,owner,neighbor,x,r,nx,nr,area_weight,T_owner,T_neighbor,rcond_owner,rcond_neighbor,"
                 "left_trace,right_trace,trace_H,trace_B,grad_x_H,grad_r_H,grad_x_B,grad_r_B,q_H,q_B\n";
    for (Index face = 0; face < f.mesh().face_count(); ++face)
    {
        const auto adj{f.mesh().face_adjacencies()[face]};
        if (adj.is_boundary())
            continue;
        const auto normal{physical::normal(f.mesh(), face)};
        const auto metrics{f.gradients.metrics()};
        for (const auto q : f.quadrature.face_points(face))
        {
            const auto left{f.gradients.sample_cell(adj.owner, q.point, raw.at(adj.owner))};
            const auto right{f.gradients.sample_cell(adj.neighbor, q.point, raw.at(adj.neighbor))};
            const auto historic{f.gradients.sample_internal_face(face, q.point, raw)};
            const auto bound{f.sample(face, q.point)};
            std::cout << face << ',' << adj.owner << ',' << adj.neighbor << ',' << q.point.x << ',' << q.point.y << ','
                      << normal.x << ',' << normal.y << ',' << q.weight << ',' << f.means.at(adj.owner).temperature
                      << ',' << f.means.at(adj.neighbor).temperature << ',' << metrics[adj.owner].reciprocal_condition
                      << ',' << metrics[adj.neighbor].reciprocal_condition << ',' << left.value.temperature << ','
                      << right.value.temperature << ',' << historic.value.temperature << ',' << bound.value.temperature
                      << ',' << historic.temperature_gradient.x << ',' << historic.temperature_gradient.y << ','
                      << bound.temperature_gradient.x << ',' << bound.temperature_gradient.y << ','
                      << -k * physical::dot(normal, historic.temperature_gradient) << ','
                      << -k * physical::dot(normal, bound.temperature_gradient) << '\n';
        }
    }
}

void jumps()
{
    std::cerr << "case,min_H,max_H,nonpositive_H,min_B,max_B,activated_B,max_abs_cell_heat_delta,closure_H,closure_B,"
                 "proxy_mean_error_B\n";
    const auto tube{build_mesh(make_euler_tube(12, 4)).mesh};
    Frozen a{tube, PhysicalGradientBasis::AxisParity};
    jump_case(a, Profile::Jump, "tube-reduced", true);
    const auto skew{physical::make_mesh(8, {.skew = .36, .stretch = .6, .curve = .06})};
    Frozen b{skew, PhysicalGradientBasis::AxisParity};
    jump_case(b, Profile::StrongJump, "oblique-strong", false);
    const auto hybrid{physical::make_mesh(8, {EulerTubeCells::Mixed, .3, .32, .2, .03})};
    Frozen c{hybrid, PhysicalGradientBasis::Affine};
    jump_case(c, Profile::StrongJump, "annulus-hybrid-strong", false);
    jump_case(c, Profile::Alternating, "annulus-hybrid-alternating", false);
    for (const Index n : {8, 16, 32})
    {
        const auto smooth_mesh{physical::make_mesh(n, {.skew = .28, .stretch = .55})};
        Frozen d{smooth_mesh, PhysicalGradientBasis::AxisParity};
        jump_case(d, Profile::NearMinimum, "smooth-minimum-" + std::to_string(n), false);
    }
}

void matrix_case(Frozen &f, const std::string_view grid, const bool tube)
{
    const auto &mesh{f.mesh()};
    const auto convective{wall::convective(tube)};
    auto patches{axis_walls};
    if (!tube)
        patches.front() = NoSlipWall{};
    const AxisymmetricEulerOptions options{.cfl = .35};
    const NavierStokesSetup setup{
        mesh, reference_gas(), convective, {0, k}, {patches, WallNormalGradient::ProjectedOwner}, options};
    AxisymmetricNavierStokesSolver solver{
        setup, ConservativeField{mesh.cell_count(), reference_gas().to_conservative({1, 0, 0, 2})}};
    const auto dt{solver.evaluate_step_limit()};
    const auto volumes{f.geometry.cell_volumes()};
    for (Index j = 0; j < mesh.cell_count(); ++j)
    {
        for (auto &p : f.means)
            p.temperature = 4;
        f.means.at(j).temperature += 1;
        f.fit();
        const auto r{f.insulated_rate()};
        for (Index i = 0; i < mesh.cell_count(); ++i)
            std::cout << grid << ',' << i << ',' << j << ',' << volumes[i] << ',' << r.at(i) / volumes[i] << ','
                      << dt.diffusive << ',' << dt.combined << '\n';
    }
}

void matrices()
{
    std::cout << "grid,row,column,volume,L,diffusive_dt,combined_dt\n";
    const auto regular{physical::make_mesh(5, {})};
    Frozen a{regular, PhysicalGradientBasis::AxisParity};
    matrix_case(a, "tube-quad", true);
    const auto skew{physical::make_mesh(5, {.skew = .55, .stretch = .75, .curve = .07})};
    Frozen b{skew, PhysicalGradientBasis::AxisParity};
    matrix_case(b, "oblique-quad", true);
    const auto hybrid{physical::make_mesh(5, {EulerTubeCells::Mixed, .3, .45, .55, .04})};
    Frozen c{hybrid, PhysicalGradientBasis::Affine};
    matrix_case(c, "annulus-hybrid", false);
}

std::array<ViscousWallPatch, 4> log_walls()
{
    auto patches{axis_walls};
    patches.front() = NoSlipWall{IsothermalWall{exact({0, .3}, Profile::Log).temperature}};
    patches.at(1) = NoSlipWall{IsothermalWall{exact({0, 1.3}, Profile::Log).temperature}};
    return patches;
}

void wall_fluxes()
{
    std::cout << "n,inner_heat,outer_heat,inner_error,outer_error,total_heat\n";
    for (const Index n : {8, 16, 32})
    {
        const auto mesh{physical::make_mesh(n, {.inner_radius = .3})};
        Frozen f{mesh, PhysicalGradientBasis::Affine};
        f.set(Profile::Log);
        const auto patches{log_walls()};
        const ViscousWallConfiguration walls{patches, WallNormalGradient::ProjectedOwner};
        AxisymmetricViscousOperator h{f.geometry, {0, k}, walls};
        AxisymmetricViscousOperator a{f.geometry, {0, k}, walls, Contract::ConstantTransport};
        h.assemble_primitives(f.means, {});
        a.assemble_primitives(f.means, {});
        equal_fields(h.residual(), a.residual());
        std::array<double, 2> heat{};
        for (Index face = 0; face < mesh.face_count(); ++face)
        {
            if (!mesh.face_adjacencies()[face].is_boundary())
                continue;
            const auto group{mesh.face_boundary_ids()[face]};
            const double flow{a.face_fluxes()[face].heat_out};
            if (group < heat.size())
                heat.at(group) += flow;
            else
                check(flow == 0, "Annular end walls must be exactly insulated");
        }
        constexpr double flux{2 * std::numbers::pi * k};
        check(heat.front() > 0 && heat.back() < 0, "Incorrect radial Fourier heat direction");
        std::cout << n << ',' << heat.front() << ',' << heat.back() << ',' << std::abs(heat.front() - flux) << ','
                  << std::abs(heat.back() + flux) << ',' << heat.front() + heat.back() << '\n';
    }
}

ConservativeField hot_cold(const Frozen &f)
{
    ConservativeField field{f.mesh().cell_count()};
    for (Index c = 0; c < field.size(); ++c)
    {
        const double t{f.means.at(c).temperature};
        field.set_state(c, reference_gas().to_conservative({1000 / (reference_gas().gas_constant() * t), 0, 0, 1000}));
    }
    return field;
}

void controls()
{
    const auto mesh{build_mesh(make_euler_tube(12, 4)).mesh};
    Frozen f{mesh, PhysicalGradientBasis::AxisParity};
    f.set(Profile::Jump);
    f.fit();
    const auto state{hot_cold(f)};
    const auto bc{wall::convective(true)};
    const ViscousWallConfiguration walls{axis_walls, WallNormalGradient::ProjectedOwner};
    const AxisymmetricEulerOptions options;
    NavierStokesSetup setup{mesh, reference_gas(), bc, {0, k}, walls, options};
    AxisymmetricNavierStokesSolver strict{setup, state};
    refuses([&] { (void)strict.evaluate_step_limit(); }, "temperature");
    setup.temperature_contract = Contract::ConstantTransport;
    AxisymmetricNavierStokesSolver pilot{setup, state};
    (void)pilot.evaluate_step_limit();
    equal_fields(state, pilot.state());
    const NavierStokesCheckpointHistory history{.initial = pilot.diagnostics().integrals};
    refuses([&] { write_navier_stokes_checkpoint({}, pilot, {.1}, history); }, "experimental viscous temperature");
    refuses([&] { (void)restart_navier_stokes({}, setup, {.1}); }, "experimental viscous temperature");
    const NavierStokesRestartState restart{{state, pilot.diagnostics()}, pilot.transport_diagnostics()};
    refuses([&] { (void)AxisymmetricNavierStokesSolver{setup, restart}; }, "historical viscous temperature");

    AxisymmetricViscousOperator op{f.geometry, {0, k}, walls, Contract::ConstantTransport};
    op.assemble_primitives(f.means, {});
    const auto expected{f.insulated_rate()};
    for (Index c = 0; c < mesh.cell_count(); ++c)
        check(std::abs(op.residual().state(c).total_energy_density - expected.at(c)) < 2e-10,
              "Variant A must preserve the corrected historic conductive rate");
    check(op.boundary_flux().heat_out == 0, "Adiabatic walls must remain exactly insulated");

    // Prescribed boundary traces are still checked. Axis faces have no samples.
    AxisymmetricViscousOperator sample_op{f.geometry, {0, k}, std::nullopt, {}, Contract::ConstantTransport};
    std::vector<PhysicalGradientSample> samples;
    for (Index face = 0; face < mesh.face_count(); ++face)
        for (const auto q : f.quadrature.face_points(face))
        {
            auto s{f.sample(face, q.point)};
            if (mesh.face_adjacencies()[face].is_boundary())
                s.value.temperature = -1;
            samples.push_back(s);
        }
    refuses([&] { sample_op.assemble_exact(samples, {}); }, "temperature");
    auto invalid{f.means};
    invalid.front().temperature = 0;
    refuses([&] { op.assemble_primitives(invalid, {}); }, "positive cell temperatures");

    // Smooth fields use exactly the same numerical path after the trace gate.
    f.set(Profile::Even);
    AxisymmetricViscousOperator base{f.geometry, {.2, k}, walls};
    AxisymmetricViscousOperator varied{f.geometry, {.2, k}, walls, Contract::ConstantTransport};
    for (Index i = 0; i < f.means.size(); ++i)
        f.means.at(i).axial_velocity = f.gradients.geometry().volume_centers()[i].x;
    base.assemble_primitives(f.means, {});
    varied.assemble_primitives(f.means, {});
    equal_fields(base.residual(), varied.residual());
    check(std::ranges::equal(base.face_fluxes(), varied.face_fluxes()), "Face fluxes changed on admissible input");
    std::cout
        << "Historical failure, interior/insulated exception scope, unchanged rates and checkpoint refusal verified.\n";
}

double seconds(Clock::duration d)
{
    return std::chrono::duration<double>(d).count();
}

void profile()
{
    const auto mesh{physical::make_mesh(24, {EulerTubeCells::Mixed, 0, .28, .55, .04})};
    Frozen f{mesh, PhysicalGradientBasis::AxisParity};
    f.set(Profile::Smooth);
    for (auto &q : f.means)
        q.axial_velocity = q.temperature / 5;
    f.fit();
    const ConstantMolecularTransport properties{.03, k};
    const ViscousWallConfiguration walls{axis_walls, WallNormalGradient::ProjectedOwner};
    AxisymmetricViscousOperator historical{f.geometry, properties, walls};
    AxisymmetricViscousOperator separated{f.geometry, properties, walls, Contract::ConstantTransport};

    struct Point
    {
        Index face;
        Point2 location;
        Vector2 normal;
    };

    std::vector<Point> points;
    std::vector<PhysicalGradientSample> samples;
    for (Index face = 0; face < mesh.face_count(); ++face)
        if (!mesh.face_adjacencies()[face].is_boundary())
            for (const auto q : f.quadrature.face_points(face))
            {
                points.push_back({face, q.point, physical::normal(mesh, face)});
                samples.push_back(f.sample(face, q.point));
            }
    constexpr int batch{24};
    std::cout << "sample,stage,cells,interior_points,ms_per_call,observable\n";
    for (int repeat = 0; repeat < 7; ++repeat)
    {
        const auto measure = [&](const std::string_view stage, const auto &operation) {
            double observable{};
            const auto start{Clock::now()};
            for (int i = 0; i < batch; ++i)
                observable += operation();
            const auto time{seconds(Clock::now() - start)};
            std::cout << repeat << ',' << stage << ',' << mesh.cell_count() << ',' << points.size() << ','
                      << 1000 * time / batch << ',' << observable << '\n';
        };
        measure("prepare-WLS", [&] {
            const AxisymmetricPhysicalGradients g{f.geometry, PhysicalGradientBasis::AxisParity};
            return g.metrics().front().reciprocal_condition;
        });
        measure("fit-WLS", [&] {
            f.fit();
            return f.polynomials.back().temperature.x;
        });
        measure("internal-sampling-and-correction", [&] {
            double elapsed_sample{};
            for (const auto p : points)
                elapsed_sample += f.sample(p.face, p.location).temperature_gradient.y;
            return elapsed_sample;
        });
        measure("Stokes-stress", [&] {
            double traction{};
            for (const auto &s : samples)
                traction += stokes_stress(s.velocity_gradient, properties).axial_normal;
            return traction;
        });
        measure("Fourier-and-normal", [&] {
            double flux{};
            for (std::size_t i = 0; i < samples.size(); ++i)
                flux += physical::dot(fourier_heat_flux(samples.at(i).temperature_gradient, properties),
                                      points.at(i).normal);
            return flux;
        });
        const auto assembly = [&](const std::string_view label, AxisymmetricViscousOperator &op) {
            measure(label, [&] {
                op.assemble_primitives(f.means, {});
                return op.residual().state(0).total_energy_density;
            });
        };
        if (repeat % 2 == 0)
        {
            assembly("assembly-H", historical);
            assembly("assembly-A", separated);
        }
        else
        {
            assembly("assembly-A", separated);
            assembly("assembly-H", historical);
        }
    }
}

struct Run
{
    std::string_view status;
    double time{};
    Index steps{}, rejected{}, thermal{};
    double density_min{}, pressure_min{}, t_min{}, t_max{}, trace_min{}, heat_min{}, heat_max{};
    double e_closure{}, mass_closure{}, seconds_per_step{}, fit_ms{}, assembly_ms{};
    double duration_min{}, duration_max{}, boundary_heat{}, density_change{}, initial_limit{}, initial_diffusive{};
    std::size_t workspace{};
};

Run coupled(std::string_view name, const NavierStokesSetup &setup, const ConservativeField &initial, const double end,
            ConservativeField &field_out)
{
    AxisymmetricNavierStokesSolver solver{setup, initial};
    NavierStokesCheckpointHistory history{.initial = solver.diagnostics().integrals};
    const auto start{Clock::now()};
    Run stats{};
    try
    {
        const auto step{solver.evaluate_step_limit()};
        stats.initial_limit = step.combined;
        stats.initial_diffusive = step.diffusive;
        while (solver.diagnostics().time < end)
        {
            const auto &accepted{solver.step(end)};
            if (accepted.accepted_steps == 1)
                stats.duration_min = accepted.time_step;
            stats.duration_min = std::min(stats.duration_min, accepted.time_step);
            stats.duration_max = std::max(stats.duration_max, accepted.time_step);
            history.record_step(solver);
        }
        stats.status = "completed";
    }
    catch (const ViscousTemperatureError &)
    {
        stats.status = "thermal-preflight";
    }
    const auto duration{seconds(Clock::now() - start)};
    const auto &d{solver.diagnostics()};
    stats.time = d.time;
    stats.steps = d.accepted_steps;
    stats.rejected = d.rejected_steps;
    const auto transport{solver.transport_diagnostics()};
    stats.thermal = transport.rejected.at(static_cast<Index>(NavierStokesRejection::Temperature));
    stats.boundary_heat = transport.last_step.viscous_boundary.heat_out;
    stats.density_min = d.minimum_density;
    stats.pressure_min = d.minimum_pressure;
    stats.t_min = std::numeric_limits<double>::infinity();
    const auto b{solver.transport_timings()};
    stats.fit_ms = 1000 * b.gradient_seconds;
    stats.assembly_ms = 1000 * b.viscous_seconds;
    stats.workspace = solver.transport_workspace_bytes();
    if (stats.steps > 0)
        stats.seconds_per_step = duration / static_cast<double>(stats.steps);
    stats.e_closure = static_cast<double>(static_cast<long double>(d.integrals.energy) - history.initial.energy +
                                          history.integrated_outflow.at(3));
    stats.mass_closure = static_cast<double>(static_cast<long double>(d.integrals.mass) - history.initial.mass +
                                             history.integrated_outflow.front());
    check(std::abs(stats.e_closure) <= 5e-13 * history.initial.energy &&
              std::abs(stats.mass_closure) <= 5e-13 * history.initial.mass,
          "Coupled trajectory violated the mass or total energy budget");
    stats.heat_min = std::numeric_limits<double>::infinity();
    stats.heat_max = -std::numeric_limits<double>::infinity();

    const auto &mesh{setup.mesh.get()};
    const auto basis{AxisymmetricViscousWalls::validate(mesh, setup.walls)};
    Frozen raw{mesh, basis};
    decode_physical_primitives(solver.state(), setup.gas, raw.means);
    for (const auto v : raw.means)
    {
        stats.t_min = std::min(stats.t_min, v.temperature);
        stats.t_max = std::max(stats.t_max, v.temperature);
    }
    raw.fit();
    stats.trace_min = std::numeric_limits<double>::infinity();
    for (Index face = 0; face < mesh.face_count(); ++face)
    {
        if (mesh.face_adjacencies()[face].is_boundary())
            continue;
        const auto n{physical::normal(mesh, face)};
        for (const auto q : raw.quadrature.face_points(face))
        {
            const auto p{raw.sample(face, q.point)};
            const double heat{-setup.transport.thermal_conductivity() * physical::dot(n, p.temperature_gradient)};
            stats.trace_min = std::min(stats.trace_min, p.value.temperature);
            stats.heat_min = std::min(stats.heat_min, heat);
            stats.heat_max = std::max(stats.heat_max, heat);
        }
    }
    for (Index cell = 0; cell < field_out.size(); ++cell)
    {
        field_out.set_state(cell, solver.state().state(cell));
        stats.density_change =
            std::max(stats.density_change, std::abs(initial.state(cell).density - field_out.state(cell).density));
    }
    const auto label{setup.temperature_contract == Contract::PositiveTrace ? "H" : "A"};
    const auto scheme{setup.options.get().time_integrator == EulerTimeIntegrator::SspRk2 ? "SSP-RK2" : "ForwardEuler"};
    std::cout << name << ',' << label << ',' << scheme << ',' << stats.status << ',' << stats.time << ',' << stats.steps
              << ',' << stats.rejected << ',' << stats.thermal << ',' << stats.density_min << ',' << stats.pressure_min
              << ',' << stats.t_min << ',' << stats.t_max << ',' << stats.trace_min << ',' << stats.heat_min << ','
              << stats.heat_max << ',' << stats.e_closure << ',' << stats.mass_closure << ',' << stats.seconds_per_step
              << ',' << stats.fit_ms << ',' << stats.assembly_ms << ',' << stats.workspace << ',' << stats.duration_min
              << ',' << stats.duration_max << ',' << stats.boundary_heat << ',' << stats.density_change << ','
              << stats.initial_limit << ',' << stats.initial_diffusive << '\n';
    return stats;
}

void compare_time(const std::string_view name, NavierStokesSetup setup, const ConservativeField &initial,
                  const double end, const bool historically_admissible)
{
    ConservativeField a{initial.size()}, h{initial.size()};
    const auto baseline{coupled(name, setup, initial, end, h)};
    setup.temperature_contract = Contract::ConstantTransport;
    const auto experiment{coupled(name, setup, initial, end, a)};
    check(experiment.status == "completed" && experiment.time == end, "Variant A did not reach the target time");
    check(experiment.t_min > 0 && experiment.density_min > 0 && experiment.pressure_min > 0,
          "The accepted conservative state is inadmissible");
    if (historically_admissible)
    {
        check(baseline.status == "completed" && baseline.steps == experiment.steps &&
                  baseline.rejected == experiment.rejected,
              "The admissible H and A trajectories diverged");
        equal_fields(a, h);
    }
    else
        check(baseline.status == "thermal-preflight" && baseline.time == 0,
              "The expected historical failure was absent");
}

void time_cases()
{
    std::cout
        << "case,variant,scheme,status,time,steps,rejections,thermal_rejections,rho_min,p_min,T_min,T_max,"
           "internal_raw_trace_min,internal_heat_min,internal_heat_max,energy_closure,mass_closure,s_per_step,"
           "wls_ms,viscous_ms,workspace_bytes,dt_min,dt_max,boundary_heat,rho_change,dt_combined0,dt_diffusive0\n";
    const AxisymmetricEulerOptions rk{
        .cfl = .25, .collect_timings = true, .time_integrator = EulerTimeIntegrator::SspRk2};
    const AxisymmetricEulerOptions forward{.cfl = .25, .collect_timings = true};
    const auto bc{wall::convective(true)};
    const auto mesh{build_mesh(make_euler_tube(12, 4)).mesh};
    Frozen f{mesh, PhysicalGradientBasis::AxisParity};
    f.set(Profile::Jump);
    const auto initial{hot_cold(f)};
    for (const auto &options : {rk, forward})
        compare_time("tube-jump",
                     {mesh, reference_gas(), bc, {0, .1}, {axis_walls, WallNormalGradient::ProjectedOwner}, options},
                     initial, .0005, false);

    const auto w{wall::patches(wall::Profile::TubeHeat, true)};
    ConservativeField warm{mesh.cell_count(), reference_gas().to_conservative({1, .07, 0, 1.5})};
    compare_time("isothermal-tube", {mesh, reference_gas(), bc, {.01, .4}, {w, WallNormalGradient::ProjectedOwner}, rk},
                 warm, .015, true);

    const auto annulus{physical::make_mesh(8, {.inner_radius = .3})};
    const auto annular_bc{wall::convective(false)};
    const auto annular_walls{log_walls()};
    ConservativeField annular_state{annulus.cell_count()};
    for (Index c = 0; c < annular_state.size(); ++c)
    {
        const auto rho{integrate_axisymmetric_cell<1>(
                           annulus, c,
                           [](long double x, long double r) {
                               return std::array<long double, 1>{
                                   2 /
                                   (reference_gas().gas_constant() *
                                    exact({static_cast<double>(x), static_cast<double>(r)}, Profile::Log).temperature)};
                           })
                           .volume_average()
                           .front()};
        annular_state.set_state(c, {static_cast<double>(rho), 0, 0, 2 / (reference_gas().gamma() - 1)});
    }
    compare_time(
        "annulus",
        {annulus, reference_gas(), annular_bc, {0, .2}, {annular_walls, WallNormalGradient::ProjectedOwner}, forward},
        annular_state, .013, true);

    const auto duct{open_ns::mapped(6, EulerTubeCells::Mixed)};
    constexpr double speed{.55};
    const auto open_bc{open_ns::ends(speed, true, false)};
    compare_time(
        "open-oblique-hybrid",
        {duct, open_ns::gas, open_bc, {.03, .04}, {open_ns::curved_duct, WallNormalGradient::ProjectedOwner}, rk},
        open_ns::uniform(duct, speed), .012, true);
}

} // namespace

int main(int argc, char **argv)
try
{
    if (argc != 2)
        return 2;
    const std::span args{argv, static_cast<std::size_t>(argc)};
    const std::string_view mode{args[1]};
    std::cout << std::setprecision(std::numeric_limits<double>::max_digits10);
    std::cerr << std::setprecision(std::numeric_limits<double>::max_digits10);
    if (mode == "controls")
        controls();
    else if (mode == "smooth")
        smooth();
    else if (mode == "jumps")
        jumps();
    else if (mode == "matrix")
        matrices();
    else if (mode == "walls")
        wall_fluxes();
    else if (mode == "profile")
        profile();
    else if (mode == "time")
        time_cases();
    else
        return 2;
    return 0;
}
catch (const std::exception &error)
{
    std::cerr << error.what() << '\n';
    return 1;
}
