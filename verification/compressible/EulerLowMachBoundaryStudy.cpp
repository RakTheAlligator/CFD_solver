#include "../common/VolumeErrorNorms.hpp"
#include "cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp"
#include "cfd/mesh/MeshBuilder.hpp"
#include "support/EulerLowMachBoundarySamples.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace
{
using namespace cfd;
using namespace cfd::detail;
using namespace cfd::verification;
using namespace cfd::verification::all_mach;

enum class Term : std::uint8_t
{
    Total,
    Interior,
    LeftWall,
    RightWall,
    Cylinder,
    Farfield,
    Inlet,
    Outlet,
    Transmissive,
    BoundarySum,
    Geometric,
    ForceRounding,
    ExactClosure,
    FaceQuadrature,
    InteriorTrace,
    BoundaryTrace,
    WallResponse,
    OpenResponse,
    GeometryQuadrature,
    GeometryTrace,
    Projected,
    Pressure,
    ExactWall,
    TermCount
};

using enum Term;

constexpr Index slot(const Term term)
{
    return static_cast<Index>(term);
}

constexpr std::array terms{"total",
                           "interior",
                           "left-wall",
                           "right-wall",
                           "cylinder",
                           "farfield",
                           "inlet",
                           "outlet",
                           "transmissive",
                           "boundary",
                           "geometric",
                           "forcing-roundoff",
                           "continuous-closure",
                           "face-quadrature",
                           "interior-trace",
                           "boundary-trace",
                           "wall-response",
                           "open-response",
                           "geometry-quadrature",
                           "geometry-trace",
                           "projected",
                           "trace-pressure",
                           "exact-wall"};
static_assert(terms.size() == slot(TermCount));
constexpr std::array regions{"all",  "interior", "axis",       "cylinder",      "axial-wall",
                             "open", "corner",   "axis-axial", "cylinder-axial"};

using Terms = std::array<CellRates, slot(TermCount)>;

Term position(const Boundary kind, const BoundaryId group)
{
    switch (kind)
    {
    case Boundary::SlipWall:
        return group == 1 ? Cylinder : group == 2 ? LeftWall : RightWall;
    case Boundary::Farfield:
        return Farfield;
    case Boundary::TotalConditionsInlet:
        return Inlet;
    case Boundary::PressureOutlet:
        return Outlet;
    case Boundary::Transmissive:
        return Transmissive;
    default:
        throw std::logic_error("Unexpected boundary in the low-Mach study.");
    }
}

struct Case
{
    std::string_view name, topology;
    double mach{};
    Index n{};
    bool print_points{};

    void label() const
    {
        std::cout << name << ',' << topology << ',' << mach << ',' << n;
    }
};

void show_points(const Case &run, const std::string_view mode, const Term term, const Index face, const Index point,
                 const Index owner, const WeightedEulerPoint where, const Vector2 n, const Sample &exact,
                 const EulerBoundaryCondition &bc, const std::array<ConservativeState, 4> &stages,
                 const BoundarySample &closure, const CaloricallyPerfectGas &gas)
{
    constexpr std::array names{"mean", "fit", "limited", "contracted"};
    const long double u{run.mach}, p{u * u};
    const long double exact_un{exact.u * n.x + exact.v * n.y}, exact_ut{-exact.u * n.y + exact.v * n.x};
    const auto outside{bc.prescribed_state()};
    for (Index stage = 0; stage < stages.size(); ++stage)
    {
        const auto inside{gas.evaluate(stages.at(stage)).primitive};
        std::cout << "point,";
        run.label();
        std::cout << ',' << mode << ',' << terms.at(slot(term)) << ',' << face << ',' << point << ',' << owner << ','
                  << where.point.x << ',' << where.point.y << ',' << where.weight << ',' << n.x << ',' << n.y << ','
                  << names.at(stage) << ',' << inside.density << ',' << (normal_speed(inside, n) - exact_un) / u << ','
                  << (-inside.velocity_x * n.y + inside.velocity_r * n.x - exact_ut) / u << ','
                  << (inside.pressure - exact.p) / p << ',' << closure.pressure << ',' << closure.normal << ','
                  << closure.tangent << ',' << closure.wave << ',' << outside.density << ',' << normal_speed(outside, n)
                  << ',' << outside.pressure << ',' << bc.static_pressure() << ',' << bc.total_temperature() << ','
                  << exact.p << ',' << exact_un << ',' << exact_ut << ','
                  << (closure.pressure - gas.evaluate(stages.back()).primitive.pressure) / p << '\n';
    }
}

void assert_close(const Values &a, const Values &b, const char *context)
{
    for (Index k = 0; k < a.size(); ++k)
        if (std::abs(a.at(k) - b.at(k)) > 2e-13L)
            throw std::runtime_error(context);
}

struct Study
{
    Study(const Case &run_case, const Mesh &domain)
        : run(run_case), kind(fixture(run.name)), mesh_ref(domain), profile(profile_for(kind, run.mach)),
          bc(boundaries(kind, profile, gas)), ref(domain, profile, gas), masks(domain.cell_count())
    {
        const auto &mesh{mesh_ref.get()};
        for (Index face = 0; face < mesh.face_count(); ++face)
        {
            const auto adjacency{mesh.face_adjacencies()[face]};
            if (adjacency.is_boundary())
                masks.at(adjacency.owner) |= 1U << mesh.face_boundary_ids()[face];
        }
        const auto offsets{mesh.cell_node_offsets()};
        for (Index cell = 0; cell < mesh.cell_count(); ++cell)
            for (const auto node : mesh.cell_nodes().subspan(offsets[cell], offsets[cell + 1] - offsets[cell]))
                if (mesh.nodes()[node].y == 0)
                    masks.at(cell) |= 1U;
    }

    void face_terms(Terms &rates, const EulerSpatialAssemblyTrace &trace, const AxisymmetricEulerSpatialOperator &op,
                    const Samples &samples, const std::string_view mode, const bool log_points) const
    {
        const auto &mesh{mesh_ref.get()};
        for (Index face = 0; face < mesh.face_count(); ++face)
        {
            const double area{op.face_areas()[face]};
            if (area == 0)
                continue;
            const auto adjacency{mesh.face_adjacencies()[face]};
            const auto n{normal_at(mesh, face)};
            const auto actual{values(trace.face_fluxes()[face])};
            const auto group{mesh.face_boundary_ids()[face]};
            WeightedEulerPoint mid;
            const auto points{samples.face(face, area, mid)};
            Values analytical_quad{}, replay{}, uncorrected{};
            std::array<Values, 3> alternatives{};
            for (Index q = 0; q < points.size(); ++q)
            {
                const auto point{points[q]};
                const auto analytical{profile.evaluate(point.point.x, point.point.y)};
                const auto exact_flux{analytical_flux(analytical, n)};
                add_weighted(analytical_quad, exact_flux, point.weight);
                if (!adjacency.is_boundary())
                    continue;

                const auto &condition{bc.condition(group)};
                const auto stages{samples.stages(ref.means, adjacency.owner, point.point)};
                const auto &inside{stages.back()};
                const auto history{historical_sample(inside, n, condition, gas)};
                add_weighted(replay, values(history.flux), point.weight);
                const auto ideal{gas.to_conservative(point_primitive(analytical))};
                const auto reference_result{historical_sample(ideal, n, condition, gas)};
                assert_close(values(reference_result.flux), exact_flux, "Incompatible analytical boundary data.");
                if (condition.type() == Boundary::SlipWall)
                {
                    if (group == 1 && (n.x != 0 || history.flux.momentum_x != 0))
                        throw std::runtime_error("The cylindrical wall cannot supply axial traction.");
                    add_weighted(uncorrected, values(traction(gas.evaluate(inside).primitive.pressure, n)),
                                 point.weight);
                    constexpr std::array choices{Wall::ProjectedTrace, Wall::TracePressure, Wall::ExactTrace};
                    for (Index i = 0; i < choices.size(); ++i)
                    {
                        const auto correction{choices.at(i)};
                        const auto value{
                            wall_flux(correction, correction == Wall::ExactTrace ? ideal : inside, n, gas)};
                        if (value.mass != 0 || value.energy != 0 || value.momentum_x * n.y != value.momentum_r * n.x)
                            throw std::runtime_error("Wall variant violates zero transport or normal traction.");
                        add_weighted(alternatives.at(i), values(value), point.weight);
                    }
                }
                else
                {
                    add_weighted(uncorrected, values(compute_physical_euler_flux(inside, n, gas)), point.weight);
                    for (auto &item : alternatives)
                        add_weighted(item, values(history.flux), point.weight);
                }
                if (log_points)
                    show_points(run, mode, position(condition.type(), group), face, q, adjacency.owner, point, n,
                                analytical, condition, stages, history, gas);
            }
            const auto exact_int{ref.faces.at(face)};
            const auto error{subtract(actual, exact_int)};
            accumulate_face(rates.at(slot(ExactClosure)), adjacency, exact_int);
            accumulate_face(rates.at(slot(FaceQuadrature)), adjacency, subtract(analytical_quad, exact_int));
            if (!adjacency.is_boundary())
            {
                accumulate_face(rates.at(slot(Interior)), adjacency, error);
                accumulate_face(rates.at(slot(InteriorTrace)), adjacency, subtract(actual, analytical_quad));
                for (const auto term : {Projected, Pressure, ExactWall})
                    accumulate_face(rates.at(slot(term)), adjacency, error);
                continue;
            }
            assert_close(replay, actual, "Replayed traces do not match the assembled boundary integral.");
            const auto term{position(bc[group], group)};
            accumulate_face(rates.at(slot(term)), adjacency, error);
            accumulate_face(rates.at(slot(BoundarySum)), adjacency, error);
            accumulate_face(rates.at(slot(BoundaryTrace)), adjacency, subtract(uncorrected, analytical_quad));
            accumulate_face(rates.at(slot(bc[group] == Boundary::SlipWall ? WallResponse : OpenResponse)), adjacency,
                            subtract(actual, uncorrected));
            for (Index i = 0; i < alternatives.size(); ++i)
                accumulate_face(rates.at(slot(Projected) + i), adjacency, subtract(alternatives.at(i), exact_int));
        }
    }

    void complete(Terms &rates, const AxisymmetricEulerSpatialOperator &op, const EulerSpatialAssemblyTrace &trace,
                  const Samples &samples) const
    {
        const auto &mesh{mesh_ref.get()};
        for (Index cell = 0; cell < mesh.cell_count(); ++cell)
        {
            const auto exact_source{ref.exact_sources.at(cell)};
            const auto force_error{subtract(values(ref.sources.at(cell)), exact_source)};
            const long double geometric{ref.geometric.at(cell)};
            const long double geometric_delta{trace.cell_radial_sources()[cell] - geometric};
            long double geom_quad{};
            WeightedEulerPoint midpoint;
            for (const auto [point, weight] : samples.source(cell, midpoint))
                geom_quad += weight * profile.evaluate(point.x, point.y).p;
            rates.at(slot(ForceRounding)).at(cell) = force_error;
            rates.at(slot(Geometric)).at(cell).at(2) = geometric_delta;
            rates.at(slot(GeometryQuadrature)).at(cell).at(2) = geom_quad - geometric;
            rates.at(slot(GeometryTrace)).at(cell).at(2) = trace.cell_radial_sources()[cell] - geom_quad;
            auto &closure{rates.at(slot(ExactClosure)).at(cell)};
            add_weighted(closure, exact_source, 1);
            closure.at(2) += geometric;
            rates.at(slot(Total)).at(cell) = values(op.assembly().residual().state(cell));
            Values sum{}, mechanism{};
            for (const auto term : {Interior, BoundarySum, Geometric, ForceRounding, ExactClosure})
                add_weighted(sum, rates.at(slot(term)).at(cell), 1);
            for (const auto term : {FaceQuadrature, InteriorTrace, BoundaryTrace, WallResponse, OpenResponse,
                                    GeometryQuadrature, GeometryTrace, ForceRounding, ExactClosure})
                add_weighted(mechanism, rates.at(slot(term)).at(cell), 1);
            assert_close(rates.at(slot(Total)).at(cell), sum, "Face-family error budget does not close.");
            assert_close(rates.at(slot(Total)).at(cell), mechanism,
                         "Quadrature and trace error budget does not close.");
            for (const auto term : {Projected, Pressure, ExactWall})
            {
                rates.at(slot(term)).at(cell).at(2) += geometric_delta;
                add_weighted(rates.at(slot(term)).at(cell), force_error, 1);
                add_weighted(rates.at(slot(term)).at(cell), closure, 1);
            }
        }
    }

    void report(const Terms &rates, const std::span<const double> volumes, const std::string_view flux,
                const std::string_view mode) const
    {
        const auto &mesh{mesh_ref.get()};
        constexpr std::array names{"mass", "axial", "radial", "energy", "dynamic-energy"};
        const long double u{run.mach};
        for (Index term = 0; term < slot(TermCount); ++term)
        {
            std::array<VolumeErrorAccumulator<5>, regions.size()> norms;
            std::array<Index, regions.size()> counts{};
            for (Index cell = 0; cell < mesh.cell_count(); ++cell)
            {
                const unsigned mask{masks.at(cell)};
                const bool axial{(mask & 12U) != 0U};
                const bool open{axial && kind != Fixture::Closed};
                const bool axis{(mask & 1U) != 0U}, cylinder{(mask & 2U) != 0U};
                const std::array use{
                    true,          mask == 0,        axis, cylinder, axial && !open, open, std::popcount(mask) >= 2,
                    axis && axial, cylinder && axial};
                const auto &r{rates.at(term).at(cell)};
                const long double volume{volumes[cell]};
                const auto errors{std::array{
                    static_cast<double>(r.at(0) / (volume * u)), static_cast<double>(r.at(1) / (volume * u * u)),
                    static_cast<double>(r.at(2) / (volume * u * u)), static_cast<double>(r.at(3) / (volume * h0 * u)),
                    static_cast<double>((r.at(3) - h0 * r.at(0)) / (volume * u * u * u))}};
                for (Index i = 0; i < use.size(); ++i)
                    if (use.at(i))
                    {
                        norms.at(i).add(static_cast<double>(volume), errors);
                        ++counts.at(i);
                    }
            }
            for (Index i = 0; i < regions.size(); ++i)
            {
                if (counts.at(i) == 0)
                    continue;
                const auto result{norms.at(i).finish()};
                for (Index k = 0; k < result.size(); ++k)
                {
                    std::cout << "norm,";
                    run.label();
                    const auto e{result.at(k)};
                    std::cout << ',' << flux << ',' << mode << ',' << regions.at(i) << ',' << counts.at(i) << ','
                              << terms.at(term) << ',' << names.at(k) << ',' << e.l1 << ',' << e.rms << ',' << e.linf
                              << '\n';
                }
            }
        }
        // The global volume-weighted norm is not additive. Retain the
        // cross terms between interior, boundary and the remaining sources.
        const long double total_volume{std::accumulate(volumes.begin(), volumes.end(), 0.0L)};
        const std::array scales{u, u * u, u * u, h0 * u};
        for (Index k = 0; k < scales.size(); ++k)
        {
            long double ii{}, bb{}, ss{}, ib{}, is{}, bs{};
            for (Index cell = 0; cell < mesh.cell_count(); ++cell)
            {
                const auto interior{rates.at(slot(Interior)).at(cell).at(k)};
                const auto boundary{rates.at(slot(BoundarySum)).at(cell).at(k)};
                const auto remainder{rates.at(slot(Total)).at(cell).at(k) - interior - boundary};
                const long double weight{1 / (volumes[cell] * total_volume * scales.at(k) * scales.at(k))};
                ii += weight * interior * interior;
                bb += weight * boundary * boundary;
                ss += weight * remainder * remainder;
                ib += 2 * weight * interior * boundary;
                is += 2 * weight * interior * remainder;
                bs += 2 * weight * boundary * remainder;
            }
            std::cout << "cross,";
            run.label();
            std::cout << ',' << flux << ',' << mode << ',' << names.at(k) << ',' << ii << ',' << bb << ',' << ss << ','
                      << ib << ',' << is << ',' << bs << '\n';
        }
    }

    void evaluate(const std::optional<double> ausm_reference) const
    {
        const auto &mesh{mesh_ref.get()};
        constexpr std::array methods{EulerNumericalFlux::Rusanov, EulerNumericalFlux::Hllc, EulerNumericalFlux::Hlle,
                                     EulerNumericalFlux::Slau2, EulerNumericalFlux::AusmPlusUp};
        constexpr std::array names{"rusanov", "hllc", "hlle", "slau2", "ausm-plus-up"};
        std::cout << "reference,";
        run.label();
        std::cout << ',' << ref.exact_balance << ',' << ref.projection_pressure << ',' << ref.projection_roundoff
                  << '\n';
        for (const auto mode : {std::string_view{"constant"}, std::string_view{"parity"}, std::string_view{"limited"}})
        {
            const bool parity{mode != "constant"}, limit{mode == "limited"};
            if (limit && !run.print_points)
                continue;
            for (Index i = 0; i < methods.size(); ++i)
            {
                if (limit && methods.at(i) != EulerNumericalFlux::Slau2)
                    continue;
                EulerFluxOptions flux{methods.at(i)};
                if (flux.method == EulerNumericalFlux::AusmPlusUp)
                {
                    if (!ausm_reference)
                        continue;
                    flux.ausm_plus_up = EulerAusmPlusUpOptions{*ausm_reference};
                }
                const EulerReconstructionLimiterOptions limiter{.method = limit ? ReconstructionLimiter::NishikawaR3
                                                                                : ReconstructionLimiter::None};
                AxisymmetricEulerSpatialOperator op{
                    mesh,
                    gas,
                    bc,
                    parity ? EulerSpatialMode::PolynomialParity : EulerSpatialMode::Constant,
                    EulerStencilExtent::Automatic,
                    limiter,
                    limit ? EulerPositivity::ConservativeContraction : EulerPositivity::None,
                    flux};
                EulerSpatialAssemblyTrace trace{mesh.face_count(), mesh.cell_count()};
                op.assemble_traced(ref.means, trace, ref.sources);
                Samples samples{op.geometry(), parity, limit};
                const auto positivity{samples.prepare(ref.means)};
                if (positivity != op.assembly().positivity())
                    throw std::runtime_error("The replayed positivity controls differ from production.");
                Terms rates;
                for (auto &entry : rates)
                    entry.resize(mesh.cell_count());
                face_terms(rates, trace, op, samples, mode,
                           run.print_points && methods.at(i) == EulerNumericalFlux::Slau2);
                complete(rates, op, trace, samples);
                report(rates, op.geometry().cell_volumes(), names.at(i), mode);
            }
        }
    }

    Case run;
    Fixture kind;
    BorrowedMesh mesh_ref;
    CaloricallyPerfectGas gas{all_mach::gamma, 1};
    Profile profile;
    EulerBoundaryConditions bc;
    Reference ref;
    std::vector<unsigned> masks;
};

template <typename T> T number(const std::string_view text)
{
    T result{};
    const auto parsed{std::from_chars(text.data(), text.data() + text.size(), result)};
    if (parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size())
        throw std::invalid_argument("Invalid boundary study argument.");
    return result;
}
} // namespace

int main(const int argc, char **argv)
{
    try
    {
        const std::span args{argv, static_cast<cfd::Index>(argc)};
        if (args.size() != 5 && args.size() != 6)
            throw std::invalid_argument(
                "Usage: cfd_euler_low_mach_boundaries fixture M N quad|hybrid [points|ausm_reference_mach]");
        const bool points{args.size() == 6 && std::string_view{args[5]} == "points"};
        const Case run{args[1], args[4], number<double>(args[2]), number<cfd::Index>(args[3]), points};
        std::optional<double> ausm_reference;
        if (args.size() == 6 && !points)
            ausm_reference = number<double>(args[5]);
        if (!(run.mach >= 1e-4 && run.mach <= .3) || run.n < 4 || run.n > 32 ||
            (run.topology != "quad" && run.topology != "hybrid"))
            throw std::invalid_argument("Invalid Mach number, grid size, topology or points selector.");
        const auto shape{run.topology == "quad" ? EulerTubeCells::Quad : EulerTubeCells::AxialHybrid};
        const auto built{build_mesh(make_euler_tube(run.n, run.n, shape))};
        std::cout << std::scientific << std::setprecision(17);
        Study{run, built.mesh}.evaluate(ausm_reference);
    }
    catch (const std::exception &error)
    {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
