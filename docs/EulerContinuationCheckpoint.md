# Axisymmetric Euler checkpoints

## Restart and initialization

| Operation | API | Contract |
|---|---|---|
| Continue a physical-time run | `read_euler_checkpoint(path, EulerTransientCheckpointConfiguration)` | Restore the last accepted step and any saved observer or campaign ledger. Match the physical and numerical configuration. |
| Continue a local pseudo-time run | `read_euler_checkpoint(path, EulerLocalCheckpointConfiguration)` | Restore the accepted iteration, observations, convergence and stagnation history, and terminal status. Match the physical and numerical configuration. |
| Start a new run from a saved field | `read_euler_initial_field(path, EulerCheckpointModel)` | Read a gas-admissible conservative field on the same ordered mesh with the same gas and boundary definitions. Supply new numerical settings, forcing and monitor. Time, counters, balances and observations start from the new campaign. |

Both operations use conservative cell averages. The VTU/PVD writers remain
visualization interfaces. They neither carry the convergence state nor serve
as input to checkpoint readers.

The version 2 overloads of `write_euler_checkpoint` support the existing
constant and reconstructed modes. The transient solver supports
ForwardEuler and SSP-RK2 with Rusanov, HLLC, HLLE, SLAU2 and AUSM+-up. Local
pseudo-time supports Rusanov and, with `ForwardEulerLocal` and smoothing
`None`, the experimental HLLC, HLLE, SLAU2 and AUSM+-up fluxes. Write between solver calls and
pass the same configuration and additional cell sources that produced the
snapshot.

## Exact continuation

The file identifies the mesh by ordered coordinates, topology, face
orientation and stored geometry. Gas parameters, boundary types and data
are part of the physical identity. Numerical identity includes the CFL,
discretization, limiter scales and bounds, positivity, flux and fallback,
time integrator, limits and convergence criteria. The local regional labels,
integrated additional source in each cell and caller's physical context are
also compared. The additional sources are autonomous and use the same
integrated units as the spatial residual.

- **Local pseudo-time:** the accepted field and the last observed field can
  have different iteration numbers. Preserve both, as well as the residual
  references, previous observation diagnostics, consecutive confirmations,
  current and reference stagnation windows, rejection count, last accepted
  local steps, regional residuals and terminal reason. Previous mass flows
  can be recovered from the last observation. Saving between checks leaves
  the observation cadence intact. In particular, pausing does not add a
  convergence observation.
- **Physical time:** preserve accepted conservative averages, physical time,
  last accepted step size and counters, flux and geometric source rates,
  balance defects, positivity diagnostics and HLLC fallback diagnostics.
  When enabled, fallback locations retain their SSP-RK2 stage partition.
  Temporary stages, rejected candidate fields and spatial assembly caches
  are recreated as needed. An optional `EulerSteadyRestartState` preserves
  the physical-time observer. An optional `EulerCheckpointHistory` holds
  the caller's accumulated balance, integrated boundary, geometric and
  additional source contributions, cumulative limiter/fallback counts and
  physical output cursor. The caller owns accumulation and must replay
  the same time targets and observation cadence. Shortening a step just
  to create an extra output time changes the sequence of accepted steps.
  The optional ledger retains the historical limit of 256 output times.

For local steady Euler, `ImplicitJacobi` is part of the numerical identity.
An IRS continuation requires the original method, coefficient and sweep
count. Changing any of them requires explicit `InitializeFrom`, which
copies the accepted conservative field and starts a fresh monitor. The
graph and work buffers are rebuilt from the ordered mesh and options. Each
update starts its sweeps from the accepted state's raw residual, so the
checkpoint carries no filter workspace or profiling history.

For stationary HLLC, the local v2 numerical identity already contains the
flux and fallback policy. The `LOCAL_STEADY` HLLC payload appends the number
of interior flux evaluations used for accepted updates, the number of trial
assemblies rejected by the HLLC model, the number of spatial assembly
attempts, and four per-reason fallback counts (wave fan, star pressure,
star state, representation). The accepted raw assembly is rebuilt on
demand with the stored field without incrementing its lifetime counter.
The Rusanov payloads and physical-time checkpoint layouts retain their
existing encoding. Earlier applications reject HLLC in the steady
dictionary or reject the numerical identity when configured for Rusanov.

Changing either the flux or its fallback policy requires `InitializeFrom`.
It imports the accepted field and obtains the next residual, pseudo-steps,
reference residuals and counters from the new solver. Stationary HLLC
stores aggregate fallback counts. The optional
`monitoring/checkpointFallbackPoints` setting applies to transient HLLC.

Version 2 supports primary HLLE with transient ForwardEuler or SSP-RK2
and steady ForwardEulerLocal without residual smoothing. It also
supports transient HLLC with HLLE fallback. The existing numerical
identity fields distinguish the method (Rusanov 0, HLLC 1, HLLE 2)
and policy (Reject 0, Rusanov 1, HLLE 2). The record layout is
unchanged. For transient HLLC, the only admissible rescue flux is the
one in the validated numerical identity, so each stored location
continues to contain only its face, quadrature index and reason.
HLLE rescue locations may have only StarPressure or StarState
reasons. A new stationary HLLE terminal failure can record
`HLLE_MODEL` using the existing failure field.

An older exact reader cannot substitute Rusanov or HLLC when either
saved numerical identity field differs. Version 1 remains restricted
to its historical configuration. The stationary HLLE/Scalar LU-SGS
and stationary HLLC/HLLE rescue experiments do not support exact
continuation. `InitializeFrom` intentionally reads only the stored
means with the same mesh, EOS and boundary identity.

SLAU2 appends primary flux identity `3` with policy `Reject` (`0`),
using the same `TRANSIENT` or `LOCAL_STEADY` v2 record layout.
It carries the accepted fields, applicable residual and balance data,
positivity and rejection counts, and the steady monitor and local
steps. A terminal local SLAU2 model failure uses `SLAU2_MODEL` in
the existing failure field. The reader matches the complete numerical
identity before restoring state. It rebuilds derived assemblies
from the accepted means when needed, with the original monitor cadence.
Readers predating SLAU2 refuse exact continuation of its identity.
`InitializeFrom` is available in both directions with matching physical
identity. SLAU2 with Scalar LU-SGS remains a verification combination
and refuses exact continuation. [SLAU2 integration](AxisymmetricEulerSlau2Integration.md)

AUSM+-up uses primary flux identity `4` and policy `Reject` (`0`).
The length-delimited numerical block includes a dedicated line after
the discretization record. It contains `AUSMPlusUp-Liou-1` followed
by the round-trip values of reference Mach, Kp and Ku. The tag
identifies the fixed formula and acoustic choice. The whole block
is checked against the receiving configuration before accepting the
trajectory. Equivalent input spellings yield the same identity.
Distinct numerical parameter values require `InitializeFrom` even
when the cutoff saturates in the current flow. The format version,
solver kinds, physical block and accepted-state layouts support this
extension. Stationary model failure adds `AUSM_PLUS_UP_MODEL` to the
existing failure field. Readers predating AUSM+-up reject exact restart
at their configuration or numerical-identity check. Their v2
initialization reader can import the accepted means on a matching
physical model because it reads the field after skipping the
length-delimited numerical block. See the
[AUSM+-up integration](AxisymmetricEulerAusmPlusUpIntegration.md).

For Scalar LU-SGS, exact continuation also retains the lifetime assembly
attempt and failed-direction counts, and records whether the accepted raw
assembly was available at the split. The new solver builds the implicit
workspace from the ordered mesh, then reconstructs the accepted assembly
on demand from the stored field. This rebuild contributes to measured
profiling but does not increment the trajectory's saved assembly counter.
A restored iteration reuses the saved monitor cadence.

Profiling and the local wall-clock budget can change between segments.
Wall time and profiling counters start afresh. A checkpoint of a terminal
result, including a wall-limit stop, preserves that terminal result. Use
a controlled pause at an accepted iteration to resume a computation later.
An output frequency can change if it has no effect on step targets or
observations. Bitwise replay has been verified with the same executable,
ordered mesh and numerical environment. Different compilers, versions,
architectures and floating-point environments need independent verification.

## Format and publication

The historical **version 1** API and layout are retained for the historical
constant reconstruction, forward Euler and its physical-time monitor and
ledger. Use the legacy `EulerCheckpointConfiguration` to read those files
for exact restart under its existing compatibility rules, including its
permitted run-budget extensions. The RPA exploratory driver still uses that
API. It carries no local pseudo-time history, higher-order flags, or
integrated additional-source history. Existing version 1 files can also
seed a new calculation through the initialization API. This is the migration
path when changing numerical methods. A version 1 physical-time run can be
continued under its compatible settings and a subsequent version 2 snapshot
can be emitted through the newer API.

**Version 2** keeps the classic-locale text representation and FNV-1a-64
integrity footer. The header records the solver kind and the exact physical
and numerical metadata blocks. The reader bounds the byte count by the
expected mesh and validates counts, numeric data, field admissibility and
solver/monitor state. Initialization checks the checksum of the entire file,
then examines the physical block and accepted field. It ignores the stored
continuation-only state. The checksum detects accidental corruption.
Floating-point values are written with sufficient precision for round-trip
replay, including the extended-precision balance ledger. Serialized
diagnostics are checked using the same restart constructors as in-memory
snapshots; consequently exact I/O includes solver construction/validation
work. Snapshots and file buffers are allocated on explicit I/O calls.

For transient `MeanVariance`, a v2 file appends `WallMeanVariance-1`
and the canonical set of selected wall patch names to the length-delimited
numerical block. The formulation and patch selection must match on
`Restart`. Different input ordering of the same distinct names is
allowed. The default `None` emits exactly the historical v2 bytes for
unchanged numerical inputs. Older readers reject the extended numerical
identity for exact restart and can read the physical field through
`InitializeFrom` when the mesh, equation of state and boundary conditions
match. The physical block and accepted-state payload retain their formats.
The v1 API still requires the historical discretization.
[Wall reconstruction integration](EulerBoundaryCompatibleReconstructionIntegration.md)

An IRS `LOCAL_STEADY` v2 file appends the tag `IRS-Jacobi-1`, coefficient
and sweep count to its length-delimited numerical block. The physical
block and state payload retain their layouts. Older software rejects
IRS files for exact continuation through the existing byte-for-byte
identity check. The `None` representation stays identical to the
historical v2 representation, and historical stationary files retain
their unfiltered meaning. A selected `ImplicitJacobi` with zero
coefficient retains its explicit method identity. v1 and transient v2
representations are unaffected by the steady extension. See
[residual smoothing](EulerResidualSmoothing.md) for the numerical contract.

A Scalar LU-SGS v2 file uses kind `LOCAL_STEADY_SCALAR_LUSGS`,
the numerical identifier `ScalarLUSGS-RusanovFrozen-1` and an additional
continuation record after the stationary payload. Previous readers reject
the kind explicitly. A current exact reader requires the method, the
pseudo-CFL and the iteration and retry limits to match. The plain
`LOCAL_STEADY` kind and the IRS extension retain their previous bytes.
To switch methods in either direction, use `InitializeFrom` with the same
ordered mesh, equation of state and boundary definitions. See the
[Scalar LU-SGS integration](AxisymmetricEulerScalarLuSgsIntegration.md).

A writer closes and checks the staged file on the destination filesystem
before publication. The default `NewFile` policy preserves any existing
destination. `Replace` in version 2 requests an atomic rename over an
existing regular file on filesystems that provide that guarantee. An
occupied staging directory causes a failure with the old file untouched.
File close and rename do not imply power-loss durability. No fsync is
performed. Use a fresh directory for each comparison. Checkpoints may
include case-specific model and source data and belong outside Git.

## Reproducible checks

The stationary MMS pilot implements four explicit switches.
`--checkpoint PATH` writes to a new file, `--stop-after N` pauses after up
to N more accepted iterations, `--restart PATH` continues, and
`--initialize-from PATH` starts a new calculation. The last two are mutually
exclusive and require the positional `exact` flag so no perturbation is
implicitly applied. A pause reports `PAUSED`. Timing columns and the segment
marker intentionally differ between continuous and resumed invocations.

```bash
b=.quality-tools/build/gcc-release
out=$(mktemp -d output/verification/euler-restart.XXXXXXXX)
run() { timeout --kill-after=.25s 15s "$b/cfd_axisymmetric_euler_mms" steady "$@"; }
ann=(annulus 8 quad linear .5 2e-6 20000 12 exact --positivity contraction)
tube=(axis 8 quad parity .5 2e-6 20000 12 exact --positivity contraction --limiter nishikawa-r3)
run "${ann[@]}" --checkpoint "$out/annulus-full.chk" > "$out/annulus-full.csv"
run "${ann[@]}" --stop-after 113 --checkpoint "$out/annulus-part.chk" > "$out/annulus-part.csv"
run "${ann[@]}" --restart "$out/annulus-part.chk" --checkpoint "$out/annulus-resumed.chk" > "$out/annulus-resumed.csv"
run "${tube[@]}" --checkpoint "$out/tube-full.chk" > "$out/tube-full.csv"
run "${tube[@]}" --stop-after 1124 --checkpoint "$out/tube-part.chk" > "$out/tube-part.csv"
run "${tube[@]}" --restart "$out/tube-part.chk" --checkpoint "$out/tube-resumed.chk" > "$out/tube-resumed.csv"
cmp "$out/annulus-full.chk" "$out/annulus-resumed.chk"
cmp "$out/tube-full.chk" "$out/tube-resumed.chk"
run annulus 8 quad constant .5 2e-6 20000 12 exact --checkpoint "$out/constant.chk"
run "${ann[@]}" --initialize-from "$out/constant.chk"
```

In the recorded runs the annulus stopped at iteration 600 and the tube at
1150, both by convergence. Continuous and resumed checkpoints were byte
identical. The observations (including tube axis-corner diagnostics),
conservative cell values, norms and balances were also identical. The
explicit constant-to-linear initialization started at iteration zero and
converged at 675. Its new observation history is intentional.

The tail of each resumed CSV contains
`steady_checkpoint,read_seconds,write_seconds,bytes`. Single-run
wall-clock measurements below include validation. Writing also includes
snapshot preparation. They are indicative I/O costs on this machine.

| Case | Cells | File bytes | Read (ms) | Write (ms) |
|---|---:|---:|---:|---:|
| QUAD annulus, N=8 | 48 | 29,822 | 0.72 | 0.69 |
| QUAD tube, N=8 | 64 | 37,919 | 0.65 | 0.83 |
| QUAD annulus, N=16 | 192 | 111,995 | 2.22 | 2.74 |
| QUAD annulus, N=32 | 768 | 448,324 | 8.36 | 9.64 |

`tests/io/EulerCheckpointTests.cpp` also exercises v1 compatibility,
constant and reconstructed local restarts immediately before the final
confirmation and within a stagnation window, and reconstructed SSP-RK2
under Rusanov with sources and HLLC with fallback at both stages. It checks
malformed and incompatible inputs and failure-safe publication. The
targeted Release and Clang ASan/UBSan tests and the scoped clang-tidy check
were run locally. In a separate wire-format comparison, the writer built
from `db6a607:src/io/EulerCheckpoint.cpp` and the current v1 writer produced
identical bytes for a synthetic state. The current reader also loaded the
old writer's file for both exact restart and initialization. The evidence
archive at `output/verification/euler-restart-v2.UQNnWJP0/` records the
commands, outputs and budgets. It contains no production nozzle run, general
MMS campaign or cross-platform reproducibility claim.
