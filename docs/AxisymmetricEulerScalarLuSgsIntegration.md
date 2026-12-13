# Experimental Scalar LU-SGS in the stationary Euler solver

Scalar LU-SGS is an opt-in method for the axisymmetric stationary Euler solver.
The default remains `ForwardEulerLocal`, with the historical CFL and optional
IRS. This integration carries over the qualified prototype from the experimental
work based on `f7b7e9d`. The [CDV follow-up](AxisymmetricEulerCDVDiagnostics.md)
supports continuing with the spatial discretization and keeping this implicit
approximation unchanged.

## Algorithm and responsibilities

For the accepted cell field, the existing spatial operator supplies the
integrated physical residual \(R_i\) and wave sum \(W_i\). The proposal is
\(\Delta\tau_i = C V_i/W_i\). The implicit approximation uses cell means,
axisymmetric areas of revolution and a frozen first-order Rusanov split. The
scalar diagonal is \(V_i/\Delta\tau_i + \frac12\sum_f S_f\lambda_f\) over
internal and slip-wall faces. The wall speed uses the interior
\(|u_n|+a\). Internal off-diagonal blocks use the signed neighbor flux Jacobians.
Axis faces have zero measure. Geometric source derivatives, own-state central
flux Jacobians and other boundary derivatives are omitted from this approximate
operator. The full geometric and additional sources, reconstructed fluxes and
boundary closures are evaluated in the physical residual and candidate
admissibility checks.

The `EulerScalarLuSgs` component prepares its face list, row-packed connectivity
and work arrays once for the ordered mesh. It borrows the solver-owned fixed
geometry, which references the caller-owned `BorrowedMesh`. Coefficients and
the scaled RHS are refreshed from the accepted state and proposed local steps.
`EulerLuSgs` supplies the common flux-Jacobian algebra and sweep traversal.
One forward/backward pair solves
\(P\delta U=R\), \(P=(D+L)D^{-1}(D+U)\), in the existing cell numbering,
with the prototype's conservative basis scaling
\(T=\operatorname{diag}(1,s,s,s^2)\). Here \(s\) is the largest sound speed or
absolute velocity component in the accepted field. The initial storage and
the operator definition can be recreated on a different mesh for a future
solver stage. Checkpoint continuation itself requires the original mesh.

`AxisymmetricEulerSteadySolver` owns the global candidate transaction
\(U+\alpha\delta U\), geometric and thermodynamic validation, and the accepted
residual cache. It halves the common \(\alpha\) on a recoverable candidate
failure and retains the last accepted field and effective local steps until
commit. The accepted full assembly feeds the unchanged raw-residual,
field-change, flow and conservation monitors. IRS filters the explicit
update direction by a fixed Jacobi graph filter. Scalar LU-SGS forms its own
direction using the frozen Jacobian and scalar pseudo-time diagonal. Neither
changes the convergence criteria. Block LU-SGS remains verification-only
and shares the sweep traversal with separate block factors.

## User selection and restart

This example copies a small public tube fixture to a new directory. Its
uniform solution demonstrates configuration and publication.

```bash
case_dir=$(mktemp -d)
cp -r cases/eulerTubeSteady/. "$case_dir"
sed -i 's/CFL 0.5;/method ScalarLUSGS; CFL 2.0;/' "$case_dir/system/fvSolution"
exe=.quality-tools/build/gcc-release/cfd_euler_case
"$exe" --case "$case_dir" --prepare --json
"$exe" --case "$case_dir" --output "$case_dir/run"
python=.quality-tools/cad-3.15.2-26.04/python
"$python" tools/reporting/euler_case.py report "$case_dir/run/latest" "$case_dir/report.html"
```

| Settings | Contract |
|---|---|
| `pseudoTime/method ForwardEulerLocal` | Historical default, CFL in `(0, 1]`, optionally with IRS |
| `pseudoTime/method ScalarLUSGS` | Experimental, steady Euler with Rusanov, CFL input in `(0, 64]` |
| Constant, Linear, AxisParity | Supported according to existing reconstruction, limiter and positivity contracts |
| IRS plus Scalar LU-SGS, even with zero IRS coefficient | Rejected |
| HLLC with Scalar LU-SGS, transient Scalar LU-SGS, native Block LU-SGS | Unavailable in `cfd_euler_case` |
| Exact `Restart` | Same model, method and numerical settings. The checkpoint restores history and counters, and rebuilds derived workspace on demand. |
| `InitializeFrom` | Transfer the conservative means between explicit and scalar methods in either direction on the same physical model. Start a fresh monitor. |

The default CFL is 0.05 for either method without a CFL entry. The allowed range describes configuration inputs. Stability depends
on the case. The [checkpoint contract](EulerContinuationCheckpoint.md)
describes the distinct version 2 Scalar LU-SGS kind and the historical formats.

## Scientific scope inherited from the prototype

| Study | Qualified conditions and limits |
|---|---|
| [Smooth MMS and topology](AxisymmetricEulerSteadyLuSgsTopologies.md) | CFL 4 converged on the sampled TRI and hybrid levels and gave the fastest timed converged scalar configurations there. The QUAD qualifications apply to their tested geometries. At CFL 6 the refined triangular grid lost effective damping. At CFL 8 several cases stayed admissible without converging. The timing comparisons depend on the tested CFL, mesh and stopping thresholds. |
| [Normal shock](AxisymmetricEulerSteadyLuSgsShocks.md) | CFL 4 is supported by the tested QUAD configurations. In particular Mach 6 with AxisParity, R3 and contraction converged from both initial fields at CFL 4. At equal CFL, converged scalar cases were slower in the paired shock examples. Comparing the tested CFLs of each method yielded 1.92× for the Mach 2 reconstructed case and 3.37× for Mach 6, with different terminal shock profiles in the latter comparison. TRI and hybrid shock runs remained unqualified. |
| [NASA CDV](AxisymmetricEulerCDV.md), [follow-up](AxisymmetricEulerCDVDiagnostics.md) | Reconstructed runs that satisfied the reported criteria used CFL 2. No matched converged explicit speedup is established for the reconstructed CDV-75 shock. The constant-reconstruction CDV-89 total-pressure loss remains a spatial-discretization issue. |
| [Damping study](AxisymmetricEulerSteadyLuSgsDamping.md) | High CFL can lose effective damping without invalid states or rejected updates. The admissibility transaction cannot detect every loss of damping. |

The archive retains nonconverged configurations, distinct shock phases and
the baseline data. These studies support a case-specific experimental method.
They leave general shock robustness and arbitrarily deformed meshes unqualified.

## Paired integration verification

The evidence directory `output/verification/euler-scalar-integration.eeVb4nwN/`
contains both executable identities, exact commands, outputs and comparison
scripts. GCC 15.2 Release was used for both sides. The runs used the same
initialization, mesh, numerical controls, processor affinity and iteration
caps. No terminal convergence is inferred from a capped sequence.

| Case | CFL | Accepted / assemblies | Non-timing output records identical |
|---|---:|---:|---:|
| MMS axis QUAD N=8, Constant | 4 | 200 / 201 | 139 |
| MMS axis QUAD N=8, AxisParity | 4 | 200 / 201 | 139 |
| MMS axis TRI N=8, AxisParity | 4 | 200 / 201 | 203 |
| Normal shock Mach 6, QUAD 36×6, AxisParity/R3/Contraction | 4 | 125 / 126 | 3,090 |
| CDV-75, QUAD 40×8, AxisParity/R3/Contraction | 2 | 100 / 101 | 491 |

The CSV comparison includes the emitted fields and raw residual diagnostics,
global conservation records, rejection counts and admissibility diagnostics.
All five pairs had zero rejections and the same minima and positivity
counters. A read-only GDB probe sampled the first three directions from each
binary in each case. The proposed pseudo-steps, four integrated residual
components and four returned increment components are bitwise identical for
every cell in those samples. The probe observed zero calls to the standard
allocation entry points inside each measured direction.

The separate explicit Constant, explicit AxisParity and IRS MMS controls
produce identical numerical CSV records and entire checkpoint files (37,860,
37,887 and 37,927 bytes respectively).
The Scalar LU-SGS checkpoint resumed from iteration 3 and produced exactly
the bytes of the uninterrupted iteration-40 checkpoint, including the
lifetime counters. A preintegration reader rejected the Scalar LU-SGS kind.
The C++ tests also split between monitor observations, check the fresh and
terminal states, reject incompatible method, CFL and retry settings, and
test field initialization in both directions. The file-based integration
test covers the catalogue, reports, diagnostics, incompatible selections
and exact continuation through the application.

## Measured integration cost

Medians of three fixed 500-iteration N=16 QUAD AxisParity MMS runs per
configuration. Times are solver measurements divided by accepted iterations
except construction. Explicit controls have their historical CFL 0.5 and
scalar uses CFL 4. These timings compare integration overhead within each
method.

| Cost | Prototype scalar | Integrated scalar | Historical explicit | Integrated explicit |
|---|---:|---:|---:|---:|
| Solver construction (ms) | 0.296 | 0.294 | 0.211 | 0.213 |
| Total (µs/iteration) | 880.355 | 878.599 | 954.433 | 954.860 |
| Physical assembly (µs/iteration) | 768.428 | 766.278 | 922.247 | 922.315 |
| Implicit coefficient preparation (µs/iteration) | 74.623 | 75.076 | — | — |
| Scalar diagonal factoring (µs/iteration) | 0.210 | 0.208 | — | — |
| Forward plus backward sweeps (µs/iteration, sum of medians) | 4.962 | 4.678 | — | — |

The scalar runs each performed 501 physical assemblies and both paths
reported 213,000 bytes of implicit dynamic workspace for 256 cells. That
count includes topology, working coefficients, increments and proposed
steps, and excludes the solver's spatial assembly cache and allocator
metadata. Explicit mode allocates no LU-SGS workspace and prepares no
implicit coefficients. The time differences are within the observed
repeat variation and support no meaningful integration speed claim.

## Main files

- `EulerLocalSteadyMethod.hpp`, `EulerLuSgs.cpp` and `EulerScalarLuSgs.cpp`
  define the selection, packed coupling traversal and scalar direction.
- `AxisymmetricEulerSteadySolver.cpp` integrates the update and the
  continuation state. `EulerContinuationCheckpoint.cpp` handles file identity
  and restores the saved diagnostics.
- `EulerCase.cpp`, `EulerCaseReport.cpp` and `EulerCaseMain.cpp` connect the
  dictionary, catalogue, reporting and run metadata.
- `verification/compressible/support/EulerLuSgs*.cpp` and the stationary MMS pilot adapt
  the test drivers. The shock and CDV pilots reuse the same adapter.
- `EulerLuSgsSteadyTests.cpp`, `EulerCheckpointTests.cpp` and
  `EulerCaseWorkflowTests.py` cover selections, transactions and continuation.

## Reproduction and validation

With the pinned tools and a Release build configured with
`BUILD_VERIFICATION=ON`, representative integrated commands are:

```bash
bin=.quality-tools/build/gcc-release
timeout 7s "$bin/cfd_axisymmetric_euler_mms" steady axis 8 quad parity 4 1e-12 200 6 perturbed \
    --steady-method scalar-lusgs
timeout 7s "$bin/cfd_axisymmetric_euler_steady_shock" 6 quad 36 6 D 4 jump 125 6
timeout 7s "$bin/cfd_axisymmetric_euler_cdv" solve 75 40 8 D 2 quasi1d 100 6
bash tools/check-format.sh
bash tools/quality.sh python
```

The capped MMS command returns status 3, with `MAX_ITERATIONS` in its output.
The archive contains `paired.sh`, `run-directions.sh`, `compare.py`,
`verify-probes.py` and `verify-continuation.sh` with the exact settings
and serial external time guards. The prototype was copied before the build.
Six later archive manifests verified. The phase-one source manifest had five
mismatches already present before integration and serves as historical
evidence. The scientific campaigns were left intact.


CTest 4.5.1 passed all 72 selected GCC Release tests, excluding
`rpa_nozzle_integration` (CAD and mesh integration outside this change).
The affected three suites passed again after follow-up fixes to two optional
access contracts. Clang 23.1.7 ASan/UBSan passed seven suites
(`euler_checkpoint`, `euler_case_workflow`, `euler_cdv`, `euler_lusgs`,
`euler_lusgs_steady`, `axisymmetric_euler_steady_reconstructed` and
`axisymmetric_euler_steady_history`). The historical optimized sanitizer
run of `axisymmetric_euler_steady` is separate evidence
(`euler-cdv-diagnostics.VJ1QG4tA/constant-optimized-sanitizers.csv`, 8.86 s).
The new Release run and the paired checkpoints cover the explicit fast path
on the integrated revision. Full Debug sanitizer CTest and GitHub Actions
were deferred. No F4 or new refinement, damping or parameter campaign ran.

Exhaustive clang-format 23.1.7, Python syntax checks and the repository
clang-tidy blocking policy on 17 affected production, test and pilot units
passed. clang-tidy advisory checks remained active. Serial numerical
experiments and validation commands used 50.44 s elapsed and 155.45 s CPU
(150.41 s user, 5.04 s system). Targeted clang-tidy used 72.58 s elapsed
and 166.47 s CPU (163.22 s user, 3.25 s system). The totals include retries
and exclude compilation.

Integration is qualified for the supported interface and the measured
prototype equivalence. Maintain the experimental status, consolidate the
local changes separately, and pursue the spatial issues identified on CDV
with the selected implicit operator unchanged.
