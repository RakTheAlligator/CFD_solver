#pragma once

#include "cfd/io/EulerCheckpoint.hpp"
#include "cfd/mesh/Mesh.hpp"

#include <charconv>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace cfd::detail::euler_checkpoint
{
template <typename... T> void put(std::ostream &out, const T &...values)
{
    ((out << values << ' '), ...);
    out << '\n';
}

template <typename T> void get(std::istream &in, T &value)
{
    std::string token;
    if (!(in >> token))
        throw std::runtime_error("Euler checkpoint: truncated payload.");
    const std::string_view digits{token};
    const auto result{std::from_chars(digits.begin(), digits.end(), value)};
    if (result.ec != std::errc{} || result.ptr != digits.end())
        throw std::runtime_error("Euler checkpoint: invalid scalar.");
    if constexpr (std::is_floating_point_v<T>)
        if (!std::isfinite(value))
            throw std::runtime_error("Euler checkpoint: nonfinite scalar.");
    if constexpr (std::is_same_v<T, long double>)
    {
        std::ostringstream roundtrip;
        roundtrip.imbue(std::locale::classic());
        roundtrip << std::setprecision(std::numeric_limits<long double>::max_digits10) << value;
        if (roundtrip.str() != token)
            throw std::runtime_error(
                "Euler checkpoint: extended-precision ledger is not exactly round-trippable on this platform.");
    }
}

inline void put_integral(std::ostream &out, const EulerIntegralQuantities &q)
{
    put(out, q.mass, q.momentum_x, q.momentum_r, q.energy);
}

inline void get_integral(std::istream &in, EulerIntegralQuantities &q)
{
    get(in, q.mass);
    get(in, q.momentum_x);
    get(in, q.momentum_r);
    get(in, q.energy);
}

inline void put_result(std::ostream &out, const AxisymmetricEulerResult &d)
{
    put(out, d.time, d.time_step, d.cfl, d.accepted_steps, d.rejected_steps, d.minimum_density, d.maximum_density,
        d.minimum_pressure, d.maximum_pressure);
    put_integral(out, d.integrals);
    put_integral(out, d.boundary_outflow_rate);
    put(out, d.radial_pressure_source_rate);
    put_integral(out, d.balance_error);
}

inline void get_result(std::istream &in, AxisymmetricEulerResult &d)
{
    get(in, d.time);
    get(in, d.time_step);
    get(in, d.cfl);
    get(in, d.accepted_steps);
    get(in, d.rejected_steps);
    get(in, d.minimum_density);
    get(in, d.maximum_density);
    get(in, d.minimum_pressure);
    get(in, d.maximum_pressure);
    get_integral(in, d.integrals);
    get_integral(in, d.boundary_outflow_rate);
    get(in, d.radial_pressure_source_rate);
    get_integral(in, d.balance_error);
}

inline void put_field(std::ostream &out, const ConservativeField &field)
{
    put(out, field.size());
    for (Index c = 0; c < field.size(); ++c)
    {
        const auto v{field.state(c)};
        put(out, v.density, v.momentum_x, v.momentum_r, v.total_energy_density);
    }
}

inline void get_field(std::istream &in, ConservativeField &field, const CaloricallyPerfectGas &gas)
{
    Index count{};
    get(in, count);
    if (count != field.size())
        throw std::runtime_error("Euler checkpoint: field cardinality mismatch.");
    for (Index c = 0; c < count; ++c)
    {
        ConservativeState v;
        get(in, v.density);
        get(in, v.momentum_x);
        get(in, v.momentum_r);
        get(in, v.total_energy_density);
        (void)gas.evaluate(v);
        field.set_state(c, v);
    }
}

inline void put_monitor(std::ostream &out, const EulerSteadyRestartState &m)
{
    put(out, m.observed ? 1 : 0, m.stable_checks);
    put_field(out, m.previous);
    put_result(out, m.last.temporal);
    for (const auto v : m.last.current.absolute_residual)
        put(out, v);
    put(out, m.last.current.mass_flow_in, m.last.current.mass_flow_out);
    for (const auto v : m.last.normalized_residual)
        put(out, v);
    for (const auto v : m.last.field_change)
        put(out, v);
    put(out, m.last.mass_flow_relative_imbalance, m.last.mass_flow_change, static_cast<unsigned>(m.last.status));
}

inline void get_monitor(std::istream &in, EulerSteadyRestartState &m, const CaloricallyPerfectGas &gas)
{
    unsigned observed{}, status{};
    get(in, observed);
    if (observed > 1)
        throw std::runtime_error("Euler checkpoint: invalid observed flag.");
    m.observed = observed != 0;
    get(in, m.stable_checks);
    get_field(in, m.previous, gas);
    get_result(in, m.last.temporal);
    for (auto &v : m.last.current.absolute_residual)
        get(in, v);
    get(in, m.last.current.mass_flow_in);
    get(in, m.last.current.mass_flow_out);
    for (auto &v : m.last.normalized_residual)
        get(in, v);
    for (auto &v : m.last.field_change)
        get(in, v);
    get(in, m.last.mass_flow_relative_imbalance);
    get(in, m.last.mass_flow_change);
    get(in, status);
    if (status > static_cast<unsigned>(EulerSteadyStatus::TimeLimit))
        throw std::runtime_error("Euler checkpoint: invalid monitor status.");
    m.last.status = static_cast<EulerSteadyStatus>(status);
}

inline void put_history(std::ostream &out, const EulerCheckpointHistory &h)
{
    put_integral(out, h.initial);
    for (const auto v : h.integrated_boundary)
        put(out, v);
    for (const auto v : h.balance_scales)
        put(out, v);
    put(out, h.integrated_source, h.maximum_step_error, h.output_times.size(), h.next_output);
    for (const auto t : h.output_times)
        put(out, t);
}

inline void get_history(std::istream &in, EulerCheckpointHistory &h, const double time)
{
    get_integral(in, h.initial);
    for (auto &v : h.integrated_boundary)
        get(in, v);
    for (auto &v : h.balance_scales)
    {
        get(in, v);
        if (v < 0)
            throw std::runtime_error("Euler checkpoint: invalid balance scale.");
    }
    get(in, h.integrated_source);
    get(in, h.maximum_step_error);
    Index count{};
    get(in, count);
    get(in, h.next_output);
    if (count > 256 || h.next_output > count)
        throw std::runtime_error("Euler checkpoint: invalid output schedule.");
    double previous{};
    for (Index k = 0; k < count; ++k)
    {
        double t{};
        get(in, t);
        if (!(t > previous) || (k < h.next_output ? t > time : t <= time))
            throw std::runtime_error("Euler checkpoint: inconsistent physical output schedule.");
        h.output_times.push_back(t);
        previous = t;
    }
    if (h.maximum_step_error < 0 || h.initial.mass <= 0 || h.initial.energy <= 0 || h.integrated_source < 0)
        throw std::runtime_error("Euler checkpoint: invalid conservation history.");
}

inline void validate_monitor(AxisymmetricEulerSolver &solver, const EulerSteadyOptions &options,
                             const EulerSteadyRestartState &monitor_state)
{
    if (monitor_state.last.temporal.rejected_steps > solver.diagnostics().rejected_steps)
        throw std::runtime_error("Euler checkpoint: monitor rejection history exceeds current count.");
    const EulerSteadyMonitor monitor{solver, options, monitor_state};
}

inline void put_mesh_geometry(std::ostream &out, const Mesh &mesh)
{
    put(out, mesh.node_count(), mesh.cell_count(), mesh.face_count(), mesh.boundary_groups().size());
    for (const auto &n : mesh.nodes())
        put(out, n.x, n.y);
    for (const auto v : mesh.cell_types())
        put(out, static_cast<int>(v));
    for (const auto v : mesh.cell_node_offsets())
        put(out, v);
    for (const auto v : mesh.cell_nodes())
        put(out, v);
    for (const auto v : mesh.cell_faces())
        put(out, v);
    for (Index cell = 0; cell < mesh.cell_count(); ++cell)
        put(out, mesh.cell_areas()[cell], mesh.cell_centers()[cell].x, mesh.cell_centers()[cell].y);
    for (Index f = 0; f < mesh.face_count(); ++f)
    {
        const auto a{mesh.face_adjacencies()[f]};
        const auto nodes{mesh.faces()[f].node_ids};
        put(out, nodes[0], nodes[1], a.owner, a.neighbor, mesh.face_boundary_ids()[f], mesh.face_lengths()[f],
            mesh.face_centers()[f].x, mesh.face_centers()[f].y, mesh.face_area_vectors()[f].x,
            mesh.face_area_vectors()[f].y);
    }
}

inline void put_mesh_boundaries(std::ostream &out, const Mesh &mesh, const EulerBoundaryConditions &boundaries)
{
    if (boundaries.size() != mesh.boundary_groups().size())
        throw std::runtime_error("Euler checkpoint: BC cardinality.");
    for (const auto &group : mesh.boundary_groups())
    {
        const auto &b{boundaries.condition(group.id)};
        const auto p{b.prescribed_state()};
        out << group.id << ' ' << std::quoted(group.name) << '\n';
        put(out, static_cast<int>(b.type()), b.total_pressure(), b.total_temperature(), b.inward_mass_flow(),
            b.direction().x, b.direction().y, p.density, p.velocity_x, p.velocity_r, p.pressure);
    }
}

inline std::string mesh_text(BorrowedMesh mesh_ref, const EulerBoundaryConditions &boundaries)
{
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    const auto &mesh{mesh_ref.get()};
    put_mesh_geometry(out, mesh);
    put_mesh_boundaries(out, mesh, boundaries);
    return out.str();
}

inline std::streamsize block_length(std::istream &in)
{
    std::streamsize size{};
    get(in, size);
    if (size < 0 || in.get() != '\n')
        throw std::runtime_error("Euler checkpoint: invalid metadata length.");
    return size;
}

inline void expect_block(std::istream &in, const std::string_view expected, const std::string &description)
{
    const auto size{block_length(in)};
    if (static_cast<std::uintmax_t>(size) != expected.size())
        throw std::runtime_error(description);
    std::string saved(static_cast<std::size_t>(size), '\0');
    in.read(saved.data(), size);
    if (!in || saved != expected)
        throw std::runtime_error(description);
}

inline void expect_end(std::istream &in)
{
    in >> std::ws;
    if (!in.eof())
        throw std::runtime_error("Euler checkpoint: unexpected trailing data.");
}

// FNV-1a-64 detects accidental byte corruption, not malicious modification.
// Compatibility itself is an exact full metadata comparison, not this hash.
inline std::uint64_t checksum(const std::string_view bytes)
{
    std::uint64_t value{14695981039346656037ULL};
    for (const unsigned char byte : bytes)
    {
        value ^= byte;
        value *= 1099511628211ULL;
    }
    return value;
}

std::string read_payload(const std::filesystem::path &path, long double maximum_bytes);
void publish(const std::filesystem::path &path, std::string_view bytes, bool replace_existing);
} // namespace cfd::detail::euler_checkpoint
