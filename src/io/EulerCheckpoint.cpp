#include "cfd/io/EulerCheckpoint.hpp"

#include "EulerCheckpointFormat.hpp"
#include "cfd/mesh/Mesh.hpp"

#include <utility>

namespace cfd
{
namespace
{
using namespace detail::euler_checkpoint;

std::string configuration_text(const EulerCheckpointConfiguration &c)
{
    if (!c.solver.uses_legacy_discretization())
        throw std::invalid_argument("Euler checkpoint requires constant reconstruction, forward Euler, no limiter, and "
                                    "no positivity contraction, with the Rusanov flux.");
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    put(out, c.gas.gamma(), c.gas.gas_constant(), c.solver.cfl, c.solver.maximum_step_attempts,
        c.solver.maximum_rejected_steps);
    const auto &m{c.monitor};
    put(out, m.reference_density, m.reference_velocity, m.reference_length, m.residual_tolerance,
        m.field_change_tolerance, m.mass_flow_change_tolerance, m.mass_flow_imbalance_tolerance, m.check_interval,
        m.minimum_steps, m.consecutive_checks);
    out << std::quoted(std::string{c.physical_context}) << '\n';
    out << mesh_text(c.mesh, c.boundaries.get());
    return out.str();
}

EulerCheckpoint decode(std::istream &in, const EulerCheckpointConfiguration &c, const std::string &metadata)
{
    std::string magic;
    unsigned version{};
    Index length{};
    if (!(in >> magic) || magic != "CFD_EULER_CHECKPOINT")
        throw std::runtime_error("Euler checkpoint: invalid magic.");
    get(in, version);
    if (version != 1)
        throw std::runtime_error("Euler checkpoint: unknown version.");
    get(in, length);
    if (length != metadata.size() || in.get() != '\n')
        throw std::runtime_error("Euler checkpoint: incompatible configuration.");
    std::string saved(length, '\0');
    in.read(saved.data(), static_cast<std::streamsize>(length));
    if (!in || saved != metadata)
        throw std::runtime_error("Euler checkpoint: incompatible mesh/EOS/BC/CFL/model/monitor configuration.");
    EulerCheckpoint checkpoint{{ConservativeField{c.mesh.get().cell_count()}, {}},
                               {ConservativeField{c.mesh.get().cell_count()}, {}, 0, false},
                               {}};
    get_result(in, checkpoint.solver.diagnostics);
    get_field(in, checkpoint.solver.conservative, c.gas);
    get_monitor(in, checkpoint.monitor, c.gas);
    get_history(in, checkpoint.history, checkpoint.solver.diagnostics.time);
    in >> std::ws;
    if (!in.eof())
        throw std::runtime_error("Euler checkpoint: unexpected trailing content.");
    // Restore through the classes that own the invariants; never poke private state.
    AxisymmetricEulerSolver solver{c.mesh.get(), checkpoint.solver, c.gas, c.boundaries.get(), c.solver};
    const AxisymmetricEulerRestartState previous_state{ConservativeField{checkpoint.monitor.previous},
                                                       checkpoint.monitor.last.temporal};
    const AxisymmetricEulerSolver previous_solver{c.mesh.get(), previous_state, c.gas, c.boundaries.get(), c.solver};
    validate_monitor(solver, c.monitor, checkpoint.monitor);
    return checkpoint;
}

std::string payload(const EulerCheckpointConfiguration &c, const EulerCheckpoint &p)
{
    const auto metadata{configuration_text(c)};
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<long double>::max_digits10);
    out << "CFD_EULER_CHECKPOINT 1\n" << metadata.size() << '\n' << metadata;
    put_result(out, p.solver.diagnostics);
    put_field(out, p.solver.conservative);
    put_monitor(out, p.monitor);
    put_history(out, p.history);
    auto bytes{out.str()};
    std::istringstream verify{bytes};
    verify.imbue(std::locale::classic());
    (void)decode(verify, c, metadata); // Invalid snapshots are never published.
    return bytes;
}

} // namespace

void write_euler_checkpoint(const std::filesystem::path &path, const EulerCheckpointConfiguration &c,
                            const EulerCheckpoint &p)
{
    if (p.solver.boundary_reconstruction != EulerBoundaryReconstructionOptions{} ||
        p.solver.flux.method != EulerNumericalFlux::Rusanov || p.solver.flux.fallback != EulerHllcFallback::Reject ||
        p.solver.additional_source_count != 0 || !p.solver.fallback_points.empty() ||
        p.solver.diagnostics.positivity != EulerPositivityDiagnostics{} ||
        p.solver.diagnostics.hllc_fallback != EulerHllcDiagnostics{} ||
        p.monitor.last.temporal.positivity != EulerPositivityDiagnostics{} ||
        p.monitor.last.temporal.hllc_fallback != EulerHllcDiagnostics{} ||
        p.history.integrated_additional != std::array<long double, 4>{} ||
        p.history.cumulative_positivity != EulerPositivityDiagnostics{} ||
        p.history.cumulative_hllc_fallback != EulerHllcDiagnostics{})
        throw std::invalid_argument(
            "Euler version 1 cannot store experimental diagnostics or additional cell sources.");
    detail::euler_checkpoint::publish(path, payload(c, p), false);
}

EulerCheckpoint read_euler_checkpoint(const std::filesystem::path &path, const EulerCheckpointConfiguration &c)
{
    const auto metadata{configuration_text(c)};
    auto bytes{detail::euler_checkpoint::read_payload(
        path, static_cast<long double>(metadata.size()) + static_cast<long double>(c.mesh.get().cell_count()) * 4096 +
                  1048576)};
    std::istringstream in{std::move(bytes)};
    in.imbue(std::locale::classic());
    return decode(in, c, metadata);
}
} // namespace cfd
