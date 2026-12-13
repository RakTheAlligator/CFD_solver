#pragma once

#include "cfd/compressible/monitoring/EulerSteadyMonitor.hpp"
#include "cfd/compressible/solvers/AxisymmetricEulerSteadySolver.hpp"

#include <filesystem>
#include <functional>
#include <optional>
#include <span>
#include <string_view>

namespace cfd
{
/// Configuration borrowed only for an I/O call. Full mesh metadata are compared,
/// not a cell count/hash. Time/step budgets may be extended on restart; the
/// physical model, CFL, retry policy and convergence criteria must match exactly.
/// The file format supports unlimited constant reconstruction with forward Euler.
struct EulerCheckpointConfiguration
{
    BorrowedMesh mesh;
    CaloricallyPerfectGas gas;
    std::reference_wrapper<const EulerBoundaryConditions> boundaries;
    AxisymmetricEulerOptions solver;
    EulerSteadyOptions monitor;
    std::string_view physical_context;
};

struct EulerCheckpointHistory
{
    EulerIntegralQuantities initial;
    std::array<long double, 4> integrated_boundary{}, balance_scales{};
    long double integrated_source{};
    double maximum_step_error{};
    std::vector<double> output_times{};
    Index next_output{};
    std::array<long double, 4> integrated_additional{}; ///< Version 2 only, over physical time.
    EulerPositivityDiagnostics cumulative_positivity{}; ///< Optional advancing-stage campaign ledger, version 2.
    EulerHllcDiagnostics cumulative_hllc_fallback{};
    bool operator==(const EulerCheckpointHistory &) const = default;
};

/// Explicit, owning snapshot. No VTU conversion and no allocation per Euler step.
struct EulerCheckpoint
{
    AxisymmetricEulerRestartState solver;
    EulerSteadyRestartState monitor;
    EulerCheckpointHistory history;
};

/// Versioned exact text round-trip, including extended-precision ledger values.
/// Atomic no-replace publication on Linux (renameat2); existing checkpoints are
/// never overwritten. Parent must exist. No fsync/power-loss durability guarantee.
/// @throws std::runtime_error / std::filesystem::filesystem_error On invalid
///         data, incompatibility, corruption, truncation or I/O failure.
void write_euler_checkpoint(const std::filesystem::path &path, const EulerCheckpointConfiguration &configuration,
                            const EulerCheckpoint &checkpoint);
[[nodiscard]] EulerCheckpoint read_euler_checkpoint(const std::filesystem::path &path,
                                                    const EulerCheckpointConfiguration &configuration);

/// Exact identity of the conservative field's physical storage and boundaries.
struct EulerCheckpointModel
{
    BorrowedMesh mesh;
    CaloricallyPerfectGas gas;
    std::reference_wrapper<const EulerBoundaryConditions> boundaries;
};

struct EulerTransientCheckpointConfiguration
{
    EulerCheckpointModel model;
    AxisymmetricEulerOptions solver;
    std::optional<EulerSteadyOptions> monitor{};
    std::span<const EulerIntegralQuantities> additional_cell_sources{};
    std::string_view physical_context{};
};

struct EulerLocalCheckpointConfiguration
{
    EulerCheckpointModel model;
    EulerLocalSteadyOptions solver;
    std::span<const Index> cell_regions{};
    std::span<const EulerIntegralQuantities> additional_cell_sources{};
    std::string_view physical_context{};
};

struct EulerTransientCheckpoint
{
    AxisymmetricEulerRestartState solver;
    std::optional<EulerSteadyRestartState> monitor{};
    std::optional<EulerCheckpointHistory> history{};
};

enum class EulerCheckpointPublication : std::uint8_t
{
    NewFile,
    Replace
};

/// Version 2. All numerical settings and physical stop criteria must match.
/// Profiling and the local steady wall budget may change between segments.
/// Snapshots must be taken between solver calls and paired with their true configuration.
/// Replace explicitly permits an atomic replacement of a regular destination.
/// Publication does not imply power-loss durability.
void write_euler_checkpoint(const std::filesystem::path &path,
                            const EulerTransientCheckpointConfiguration &configuration,
                            const EulerTransientCheckpoint &checkpoint,
                            EulerCheckpointPublication publication = EulerCheckpointPublication::NewFile);
void write_euler_checkpoint(const std::filesystem::path &path, const EulerLocalCheckpointConfiguration &configuration,
                            const EulerLocalSteadyRestartState &checkpoint,
                            EulerCheckpointPublication publication = EulerCheckpointPublication::NewFile);

[[nodiscard]] EulerTransientCheckpoint read_euler_checkpoint(
    const std::filesystem::path &path, const EulerTransientCheckpointConfiguration &configuration);
[[nodiscard]] EulerLocalSteadyRestartState read_euler_checkpoint(
    const std::filesystem::path &path, const EulerLocalCheckpointConfiguration &configuration);

/// Explicit seed for a new run (version 1 or 2). Checks integrity, mesh, EOS,
/// BC definitions and gas admissibility of the accepted field. Solver options,
/// time, convergence history, forcing and diagnostics belong to the new run.
[[nodiscard]] ConservativeField read_euler_initial_field(const std::filesystem::path &path,
                                                         const EulerCheckpointModel &model);
} // namespace cfd
