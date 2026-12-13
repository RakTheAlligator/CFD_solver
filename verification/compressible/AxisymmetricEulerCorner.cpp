#include "support/AxisymmetricEulerDiagnostics.hpp"

#include "cfd/compressible/boundary/EulerFarfieldBoundaryFlux.hpp"
#include "cfd/compressible/reconstruction/detail/AxisymmetricEulerQuadrature.hpp"
#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <numeric>
#include <string_view>
#include <vector>

namespace cfd::verification
{
namespace
{
using namespace detail;
using Values = std::array<double, 4>;
constexpr double perturbation{1e-5};
constexpr Index krylov_steps{72};

Values values(const ConservativeState &u)
{
    return {u.density, u.momentum_x, u.momentum_r, u.total_energy_density};
}

Values values(const EulerFlux &f)
{
    return {f.mass, f.momentum_x, f.momentum_r, f.energy};
}

Values values(const EulerIntegralQuantities &f)
{
    return {f.mass, f.momentum_x, f.momentum_r, f.energy};
}

ConservativeState state(const Values &u)
{
    return {u[0], u[1], u[2], u[3]};
}

template <class Range> void columns(const Range &data)
{
    for (const auto entry : data)
        std::cout << ',' << entry;
}

bool near_corner(const Point2 p, const double width)
{
    return p.y < width && (p.x < width || p.x > 1 - width);
}

Vector2 outward(const Mesh &mesh, const Index face)
{
    const auto area{mesh.face_area_vectors()[face]};
    const auto length{mesh.face_lengths()[face]};
    return {area.x / length, area.y / length};
}

bool axial(const Mesh &mesh, const Index face)
{
    const auto nodes{mesh.faces()[face].node_ids};
    const auto x{mesh.nodes()[nodes.front()].x};
    return mesh.face_adjacencies()[face].is_boundary() && (x == 0 || x == 1) && x == mesh.nodes()[nodes.back()].x;
}

struct ProbeMode
{
    EulerSpatialMode spatial{EulerSpatialMode::PolynomialParity};
    EulerAxisReconstruction basis{EulerAxisReconstruction::PolynomialParity};
    EulerStencilExtent extent{EulerStencilExtent::Minimal};
    bool point_data{};
    bool fixed_flux{};
};

ProbeMode selection(const std::string_view mode)
{
    if (mode == "corner-linear")
        return {EulerSpatialMode::Linear, EulerAxisReconstruction::Unconstrained};
    if (mode == "corner-wide")
        return {.extent = EulerStencilExtent::TwoRings};
    if (mode == "corner-corrected")
        return {.extent = EulerStencilExtent::Automatic};
    return {.point_data = mode == "corner-point", .fixed_flux = mode == "corner-fixed"};
}

class CornerProbe
{
  public:
    CornerProbe(const MmsProbe &probe, const Index n, const ProbeMode mode)
        : probe_(probe), mode_(mode), n_(n), h_(1.0 / n),
          op_(mesh(), CaloricallyPerfectGas{mms_gamma, 1}, probe.boundaries.get(), mode.spatial, mode.extent),
          quadrature_(op_.geometry(), EulerFaceRule::GaussTwoPoint), metrics_(mesh().cell_count()),
          fit_(op_.geometry(), mode.basis, mode.extent, metrics_), trace_(mesh().face_count(), mesh().cell_count()),
          gradients_(mesh().cell_count()), scratch_(mesh().cell_count())
    {
        for (Index cell = 0; cell < mesh().cell_count(); ++cell)
            if (near_corner(mesh().cell_centers()[cell], 2 * h_))
                patch_.push_back(cell);
        for (Index face = 0; face < mesh().face_count(); ++face)
            if (axial(mesh(), face))
                ends_.push_back(face);
    }

    void report()
    {
        assemble(probe_.state.get());
        geometry_and_defect();
        boundary();
        trace_response();
        spectrum(false);
        spectrum(true);
    }

  private:
    const Mesh &mesh() const
    {
        return probe_.mesh.get();
    }

    void assemble(const ConservativeField &field)
    {
        op_.assemble_traced(field, trace_, probe_.sources);
        fit_.compute_gradients(field, gradients_);
    }

    ConservativeState reconstruct(const ConservativeField &field, const Index cell, const Point2 p) const
    {
        return fit_.evaluate(cell, field.state(cell), gradients_[cell], p);
    }

    std::array<Index, 2> axis_contact(const Index cell) const
    {
        const auto offsets{mesh().cell_node_offsets()};
        const auto nodes{mesh().cell_nodes().subspan(offsets[cell], offsets[cell + 1] - offsets[cell])};
        const auto vertices{std::ranges::count_if(nodes, [&](Index id) { return mesh().nodes()[id].y == 0; })};
        const auto faces{mesh().cell_faces().subspan(offsets[cell], offsets[cell + 1] - offsets[cell])};
        const auto zero_faces{std::ranges::count_if(faces, [&](Index id) { return op_.face_areas()[id] == 0; })};
        return {static_cast<Index>(vertices), static_cast<Index>(zero_faces)};
    }

    void geometry_and_defect() const
    {
        const auto offsets{mesh().cell_node_offsets()};
        for (const auto cell : patch_)
        {
            const auto v{probe_.volumes[cell]};
            const auto planar{mesh().cell_centers()[cell]}, center{fit_.geometry().volume_centers()[cell]};
            const auto m{integrate_axisymmetric_cell<3>(
                mesh(), cell, [](long double x, long double r) { return std::array{r, r * r, x * r}; })};
            std::cout << "cell," << n_ << ',' << cell << ',' << planar.x << ',' << planar.y << ',' << center.x << ','
                      << center.y << ',' << v;
            columns(axis_contact(cell));
            columns(m.volume_average());
            for (const auto metrics : {metrics_[cell].even, metrics_[cell].odd})
                std::cout << ',' << metrics.first_neighbors << ',' << metrics.neighbors << ',' << metrics.first_rcond
                          << ',' << metrics.rcond << ',' << h_ * metrics.coefficient_l1;
            std::cout << '\n';
            std::cout << "defect," << n_ << ',' << cell << ',' << trace_.cell_radial_sources()[cell] << ','
                      << probe_.geometric_source[cell];
            columns(values(probe_.sources[cell]));
            columns(values(op_.residual().state(cell)));
            std::cout << '\n';
            for (const auto face : mesh().cell_faces().subspan(offsets[cell], offsets[cell + 1] - offsets[cell]))
            {
                const auto [owner, neighbor]{mesh().face_adjacencies()[face]};
                const int sign{owner == cell ? 1 : -1};
                const auto normal{outward(mesh(), face)};
                const auto nodes{mesh().faces()[face].node_ids};
                const auto a{mesh().nodes()[nodes.front()]}, b{mesh().nodes()[nodes.back()]};
                std::cout << "face," << n_ << ',' << cell << ',' << face << ',' << sign << ','
                          << (neighbor == invalid_index ? -1 : static_cast<long>(owner == cell ? neighbor : owner))
                          << ',' << axial(mesh(), face) << ',' << normal.x << ',' << normal.y << ',' << a.x << ','
                          << a.y << ',' << b.x << ',' << b.y << ',' << op_.face_areas()[face] << ','
                          << op_.face_areas()[face] / v;
                columns(values(trace_.face_fluxes()[face]));
                columns(mms_exact_face_flux(a, b, normal));
                std::cout << '\n';
            }
        }
    }

    EulerBoundaryCondition point_condition(const Point2 p) const
    {
        const auto q{mms_primitive(p.x, p.y)};
        return EulerBoundaryCondition::farfield(
            {static_cast<double>(q.rho), static_cast<double>(q.u), static_cast<double>(q.v), static_cast<double>(q.p)});
    }

    void boundary() const
    {
        for (const auto face : ends_)
        {
            const auto owner{mesh().face_adjacencies()[face].owner};
            if (!near_corner(mesh().cell_centers()[owner], 2 * h_))
                continue;
            const auto normal{outward(mesh(), face)};
            const auto &condition{probe_.boundaries.get().condition(mesh().face_boundary_ids()[face])};
            for (const auto [p, weight] : quadrature_.face_points(face))
            {
                const auto inside{reconstruct(probe_.state.get(), owner, p)};
                const auto outside{op_.gas().to_conservative(condition.prescribed_state())};
                const auto analytical{op_.gas().to_conservative(point_condition(p).prescribed_state())};
                const auto flux{compute_euler_farfield_boundary_flux(inside, normal, condition, op_.gas())};
                const auto compatible{
                    compute_euler_farfield_boundary_flux(inside, normal, point_condition(p), op_.gas())};
                const auto exact_inside{compute_euler_farfield_boundary_flux(analytical, normal, condition, op_.gas())};
                const auto q{op_.gas().evaluate(flux.boundary_state)};
                const auto un{normal.x * q.primitive.velocity_x};
                const auto sound{q.thermodynamics.sound_speed};
                std::cout << "boundary," << n_ << ',' << owner << ',' << face << ',' << p.x << ',' << p.y << ','
                          << weight << ',' << static_cast<int>(flux.regime) << ',' << flux.normal_mach << ','
                          << un - sound << ',' << un << ',' << un + sound;
                columns(values(inside));
                columns(values(outside));
                columns(values(analytical));
                columns(values(flux.boundary_state));
                columns(values(flux.flux));
                columns(values(compatible.flux));
                columns(values(exact_inside.flux));
                std::cout << '\n';
                auto u{values(inside)};
                for (Index k = 0; k < u.size(); ++k)
                {
                    u[k] += perturbation;
                    const auto plus{
                        values(compute_euler_farfield_boundary_flux(state(u), normal, condition, op_.gas()).flux)};
                    u[k] -= 2 * perturbation;
                    const auto minus{
                        values(compute_euler_farfield_boundary_flux(state(u), normal, condition, op_.gas()).flux)};
                    u[k] += perturbation;
                    std::cout << "boundary_derivative," << n_ << ',' << face << ',' << p.y << ',' << k;
                    for (Index qid = 0; qid < plus.size(); ++qid)
                        std::cout << ',' << (plus[qid] - minus[qid]) / (2 * perturbation);
                    std::cout << '\n';
                }
            }
        }
    }

    void trace_response()
    {
        const auto offsets{mesh().cell_node_offsets()};
        for (Index cell = 0; cell < mesh().cell_count(); ++cell)
            scratch_.set_state(cell, probe_.state.get().state(cell));
        const auto base_gradients{gradients_};
        for (const auto input : patch_)
        {
            const auto mean{scratch_.state(input)};
            auto perturbed{mean};
            perturbed.momentum_r += perturbation;
            scratch_.set_state(input, perturbed);
            fit_.compute_gradients(scratch_, gradients_);
            for (const auto cell : patch_)
            {
                if (!near_corner(mesh().cell_centers()[cell], h_))
                    continue;
                for (const auto face : mesh().cell_faces().subspan(offsets[cell], offsets[cell + 1] - offsets[cell]))
                    for (const auto [p, weight] : quadrature_.face_points(face))
                    {
                        const auto base{fit_.evaluate(cell, probe_.state.get().state(cell), base_gradients[cell], p)};
                        const auto b{reconstruct(scratch_, cell, p)};
                        const auto derivative{(b.momentum_r - base.momentum_r) / perturbation};
                        if (std::abs(derivative) > 1e-9)
                            std::cout << "trace_derivative," << n_ << ',' << cell << ',' << input << ',' << face << ','
                                      << p.x << ',' << p.y << ',' << derivative << '\n';
                    }
            }
            scratch_.set_state(input, mean);
        }
    }

    void evaluate(const std::span<const double> direction, const double sigma, const std::span<double> out)
    {
        for (Index cell = 0; cell < scratch_.size(); ++cell)
        {
            auto u{values(probe_.state.get().state(cell))};
            for (Index k = 0; k < u.size(); ++k)
                u[k] += sigma * direction[4 * cell + k];
            scratch_.set_state(cell, state(u));
        }
        op_.assemble_traced(scratch_, trace_);
        for (Index cell = 0; cell < scratch_.size(); ++cell)
        {
            const auto rates{values(op_.residual().state(cell))};
            for (Index k = 0; k < rates.size(); ++k)
                out[4 * cell + k] = h_ * rates[k] / probe_.volumes[cell];
        }
        if (!mode_.point_data && !mode_.fixed_flux)
            return;
        if (mode_.point_data)
            fit_.compute_gradients(scratch_, gradients_);
        for (const auto face : ends_)
        {
            const auto cell{mesh().face_adjacencies()[face].owner};
            const auto normal{outward(mesh(), face)};
            auto correction{values(trace_.face_fluxes()[face])};
            if (mode_.point_data)
                for (const auto [p, weight] : quadrature_.face_points(face))
                {
                    const auto flux{compute_euler_farfield_boundary_flux(reconstruct(scratch_, cell, p), normal,
                                                                         point_condition(p), op_.gas())};
                    const auto f{values(flux.flux)};
                    for (Index k = 0; k < f.size(); ++k)
                        correction[k] -= weight * f[k];
                }
            // A fixed exact flux has zero derivative. Omitting its constant value
            // here gives the same increment under a centered difference.
            for (Index k = 0; k < correction.size(); ++k)
                out[4 * cell + k] += h_ * correction[k] / probe_.volumes[cell];
        }
    }

    void spectrum(const bool right)
    {
        const auto size{4 * mesh().cell_count()};
        std::vector<std::vector<double>> basis;
        basis.reserve(krylov_steps + 1);
        auto &seed{basis.emplace_back(size)};
        for (const auto cell : patch_)
        {
            const auto center{mesh().cell_centers()[cell]};
            if ((center.x > .5) == right && near_corner(center, h_))
                seed[4 * cell + 2] = fit_.geometry().volume_centers()[cell].y / h_;
        }
        const auto norm = [](const auto &v) {
            return std::sqrt(std::inner_product(v.begin(), v.end(), v.begin(), 0.));
        };
        const double seed_norm{norm(seed)};
        for (auto &v : seed)
            v /= seed_norm;
        std::vector<double> plus(size), minus(size), trial(size), small_step(size);
        const auto product = [&](const auto &v, const double eps, const std::span<double> output) {
            evaluate(v, eps, plus);
            evaluate(v, -eps, minus);
            for (Index k = 0; k < size; ++k)
                output[k] = (plus[k] - minus[k]) / (2 * eps);
        };
        product(seed, perturbation, trial);
        product(seed, perturbation / 8, small_step);
        for (Index k = 0; k < size; ++k)
            trial[k] -= small_step[k];
        std::cout << "fd," << n_ << ',' << right << ',' << norm(trial) << ',' << norm(small_step) << '\n';
        for (Index j = 0; j < krylov_steps; ++j)
        {
            auto &w{basis.emplace_back(size)};
            product(basis[j], perturbation, w);
            std::vector<double> column(j + 2);
            for (int pass = 0; pass < 2; ++pass)
                for (Index i = 0; i <= j; ++i)
                {
                    const auto &v{basis[i]};
                    const auto alpha{std::inner_product(v.begin(), v.end(), w.begin(), 0.)};
                    column[i] += alpha;
                    for (Index k = 0; k < size; ++k)
                        w[k] -= alpha * v[k];
                }
            column.back() = norm(w);
            std::cout << "krylov," << n_ << ',' << right << ',' << j;
            columns(column);
            std::cout << '\n';
            if (column.back() < 1e-12)
                break;
            for (auto &entry : w)
                entry /= column.back();
            for (const auto cell : patch_)
            {
                std::cout << "project," << n_ << ',' << right << ',' << j << ',' << cell;
                columns(std::span{basis[j]}.subspan(4 * cell, 4));
                std::cout << '\n';
            }
        }
    }

    MmsProbe probe_;
    ProbeMode mode_;
    Index n_;
    double h_;
    AxisymmetricEulerSpatialOperator op_;
    AxisymmetricEulerQuadrature quadrature_;
    std::vector<EulerReconstructionMetrics> metrics_;
    AxisymmetricEulerReconstruction fit_;
    EulerSpatialAssemblyTrace trace_;
    std::vector<ConservativeGradient> gradients_;
    ConservativeField scratch_;
    std::vector<Index> patch_, ends_;
};
} // namespace

void report_mms_corner_probe(const MmsProbe &probe, const Index nx, const std::string_view mode)
{
    CornerProbe{probe, nx, selection(mode)}.report();
}

void report_mms_corner_history(const Mesh &mesh, const ConservativeField &reference, const ConservativeField &field,
                               const Index nx, const Index steps, const double time)
{
    Values maximum{};
    std::array<Index, 4> winner{};
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
    {
        const auto exact{values(reference.state(cell))}, numerical{values(field.state(cell))};
        const auto p{mesh.cell_centers()[cell]};
        for (Index k = 0; k < exact.size(); ++k)
            if (std::abs(numerical[k] - exact[k]) > std::abs(maximum[k]))
            {
                maximum[k] = numerical[k] - exact[k];
                winner[k] = cell;
            }
        if (near_corner(p, 1.0 / nx))
        {
            std::cout << "history_cell," << nx << ',' << steps << ',' << time << ',' << cell << ',' << p.x << ','
                      << p.y;
            for (Index k = 0; k < exact.size(); ++k)
                std::cout << ',' << numerical[k] - exact[k];
            std::cout << '\n';
        }
    }
    for (Index k = 0; k < maximum.size(); ++k)
    {
        const auto p{mesh.cell_centers()[winner[k]]};
        std::cout << "history_peak," << nx << ',' << steps << ',' << time << ',' << k << ',' << winner[k] << ',' << p.x
                  << ',' << p.y << ',' << maximum[k] << '\n';
    }
}
} // namespace cfd::verification
