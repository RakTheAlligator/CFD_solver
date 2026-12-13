# Experimental HLLE in cfd_euler_case

The application exposes qualified HLLE combinations based on commit
`9f974e1` and the local transient and stationary prototypes. Rusanov
remains the default. The shared interior flux binding, Einfeldt
wave bounds, Roe averages, thermodynamics, spatial assembly,
reconstruction, quadratures, characteristic boundaries and Scalar
LU-SGS approximation retain their qualified implementations.

| Primary flux | Fallback | Time method | Application support |
|---|---|---|---|
| HLLE | Reject, default or explicit | ForwardEuler or SSP-RK2 | Experimental |
| HLLE | Reject, default or explicit | ForwardEulerLocal with residual smoothing None | Experimental |
| HLLC | HLLE | ForwardEuler or SSP-RK2 | Experimental |
| HLLE | Rusanov or HLLE | Any | Rejected |
| HLLE | Reject | ScalarLUSGS or steady IRS | Rejected |
| HLLC | HLLE | Any steady update | Scientific pilots only |

The stationary pilots retain HLLE with Scalar LU-SGS and the composite
HLLC flux with HLLE rescue. They remain outside the exact restart
contract for those combinations. The historical HLLC policy defaults
to Reject. Rusanov and historical HLLC configurations keep their
numerical behavior.

## Run the examples

The files use the existing dictionary syntax. Set
`convection/flux HLLE; fallback Reject;` with the desired reconstruction,
or set `flux HLLC; fallback HLLE;` for transient HLLC rescue. The
existing public tube cases give executable configuration examples.
From the repository root with the documented pinned Release build:

```bash
build=.quality-tools/build/gcc-release
work=$(mktemp -d output/verification/hlle-example.XXXXXXXX)
mkdir "$work/transient" "$work/steady"
cp -R cases/eulerTubeTransient/{0,constant,system} "$work/transient/"
cp -R cases/eulerTubeSteady/{0,constant,system} "$work/steady/"

sed -i 's/flux HLLC;/flux HLLE;/; s/fallback Rusanov;/fallback Reject;/' "$work/transient/system/fvSchemes"
sed -i 's/flux Rusanov;/flux HLLE; fallback Reject;/' "$work/steady/system/fvSchemes"
"$build/cfd_euler_case" --case "$work/transient" --output "$work/hlle-rk2"
"$build/cfd_euler_case" --case "$work/steady" --output "$work/hlle-local"
sed -i 's/SSP-RK2/ForwardEuler/' "$work/transient/system/fvSolution"
"$build/cfd_euler_case" --case "$work/transient" --output "$work/hlle-forward"
sed -i 's/flux HLLE;/flux HLLC;/; s/fallback Reject;/fallback HLLE;/' "$work/transient/system/fvSchemes"
"$build/cfd_euler_case" --case "$work/transient" --output "$work/hllc-hlle"
python3 tools/reporting/euler_case.py report "$work/hlle-local/latest" "$work/steady.html"
```

These uniform cases exercise selection and output. The asymmetric
fixture in `tests/app/EulerCaseReference.cpp` uses nonuniform initial means
and triggers the HLLC-to-HLLE rescue. The catalogue
(`--list-options --json`), terminal summary, archived resolved JSON
and HTML identify the experimental selections. Run metadata gives the
effective primary flux and the HLLC fallback policy. The transient
HLLC metadata counts accepted advancing-stage interior evaluations,
successful HLLC evaluations and rescues by reason. Rejected time
attempts are separate. The counters exclude rejected trials and
diagnostic-only spatial assemblies.

## Flux, acceptance and restart

The kernel bound at spatial-operator construction controls the
interior evaluations. HLLE is called as a rescue only when explicitly
selected and after input validation, for `StarPressure` or
`StarState`. The two adjacent cells share the returned flux and
the step bound uses that flux's spectral radius. Structural errors
propagate. A failed HLLE rescue reports both model contexts and
does not cascade to Rusanov. Normal calls to the historical kernels
perform no HLLE evaluation or allocation. The retained flux regressions
exercise model errors, invalid inputs, spectral bounds and balances.

Steady primary HLLE prepares and validates the candidate spatial
assembly before acceptance, including with constant reconstruction.
A failed candidate leaves its accepted means and local pseudo-steps
unchanged. A successful candidate supplies the next raw assembly.
The convergence monitor continues to use the physical residual.

The v2 envelope and record layout remain unchanged. The same
numerical identity block stores primary flux and fallback policy,
each with HLLE represented by the appended value 2. Existing
identifiers are unchanged. Transient exact snapshots also carry their
flux identity in memory. The file reader checks the configured
identity before deriving the actual flux of each stored fallback
point from its policy. The restored stage split, face, quadrature,
and reason are validated. With optional
`monitoring/checkpointFallbackPoints true;`, the last accepted step's
fallback locations are restored. The cumulative application ledger
records the fallback counts even with collection disabled.

Exact `Restart` requires the original flux and policy.
`InitializeFrom` uses only the accepted conservative means and
reassembles under the new configuration. It starts fresh counters
and monitor history. Tests cover Rusanov ↔ HLLE, HLLC ↔ HLLE and
HLLC with Rusanov ↔ HLLE rescue. The captured previous application
rejects HLLE in the dictionary and rejects the HLLE checkpoint under
either of its supported steady flux identities. The v1 interface
continues to require its historical scheme.
[Checkpoint contract](EulerContinuationCheckpoint.md)

## Integration evidence

| Comparison | Verified result |
|---|---|
| Public uniform case, HLLE ForwardEuler | File case and direct C++ setup agree. Full and split runs agree byte for byte, 12 accepted steps and no rejection. |
| Public seeded Sod, HLLE SSP-RK2 | File case and direct C++ setup agree. Full and split runs agree byte for byte, 6 accepted steps and 4 rejections. |
| Public seeded asymmetric expansion, HLLC with HLLE rescue | File case and direct C++ setup agree. Full and split runs agree byte for byte. Of 6,344 advancing evaluations, 6,071 use HLLC and 273 use HLLE, all for StarPressure. The run accepts 13 steps and rejects 11 attempts. |
| Public uniform case, steady AxisParity HLLE | File case and direct C++ setup agree. Full and split runs agree byte for byte and converge after 3 iterations, with no rejection. |
| Stationary MMS, QUAD AxisParity, 80 updates | 197 identical numerical rows between the pilot and a harness using the native solver constructor, including hexadecimal means and per-cell pseudo-steps. |
| NASA CDV-89, QUAD Constant, 75 updates | 685 identical numerical rows between the two constructors, including hexadecimal means and per-cell pseudo-steps. The run stops at its iteration cap. This control measures equivalence before convergence. |

The file-case comparisons include accepted diagnostics, fields and
balance ledgers. The split runs additionally compare the final field
and checkpoint bytes, with monitor and stage-history checks in the
C++ tests. The pilot controls use the same physical data in each
pair and remove timing, workspace and pilot-only assembly profiling
columns. The MMS source and CDV wall profile remain in their
verification drivers. `cfd_euler_case` has no MMS-source or CDV
nozzle input for these exact comparisons. The short Sod and
asymmetric pilots reproduce respectively 854 and 995 pre-integration
numerical rows, with 140 accepted HLLE rescues in the latter.
The latter pilot's mesh and time grid differ from the seeded
application fixture. The two rescue counts serve separate controls.

Historical file cases reproduce the checkpoint, final VTU, residual
CSV and balance CSV byte for byte for Rusanov and HLLC in both
regimes, with HLLC tested under both Reject and Rusanov rescue.
Three separate stationary MMS checkpoint witnesses for explicit
Rusanov, Rusanov with IRS and Rusanov with Scalar LU-SGS are
identical to their archived counterparts.

## Scientific scope

The local HLLE kernel retains the Einfeldt two-wave estimates and
its state-admissibility checks. Positivity of the HLL intermediate
state relies on admissible Euler input states and enclosing model
waves under the assumptions in the derivation. It gives no general
positivity guarantee for reconstructed axisymmetric updates with
geometric sources and physical boundaries. The transient report
retains the near-vacuum diffusion, contact-width comparisons and
almost identical fallback results on the symmetric expansion.
The asymmetric expansion distinguishes the rescue fluxes and
reverses their density-error ranking between Constant and
AxisParity. The hybrid result shows a larger radial velocity
perturbation in one configuration. Its local diagnostic isolates
inclined-face contributions without establishing a general instability.
[Flux formulation and transient qualification](EulerHlle.md)
· [Stationary and asymmetric qualification](AxisymmetricEulerSteadyHlle.md)

The archived QUAD MMS converges with each steady update, and the
scientific pilots document converged aligned QUAD shocks at Mach 2
and Mach 6. The matched CDV-89 AxisParity mass-flow deficits against
the quasi-one-dimensional reference are 1.539% for Rusanov,
0.1730% for HLLC and 0.1732% for HLLE. That reference is a
quasi-one-dimensional model of the nozzle. CDV-16 converges in
the archived test. CDV-75 has a shock in the domain but its raw
residual remains above tolerance. Stationary HLLC with HLLE rescue
has passed mechanism tests. Convergence on a well-posed steady case
with sustained rescues is still open.
[Stationary quantitative results](AxisymmetricEulerSteadyHlle.md#physical-benchmarks)

## Implementation and reproduction

- `src/configuration/EulerCase.cpp` owns the dictionary choices and
  dependencies. `src/configuration/EulerCaseReport.cpp` and
  `src/app/EulerCaseMain.cpp` expose the effective choices and run counts.
- `include/cfd/compressible/solvers/AxisymmetricEulerSolver.hpp` and
  `src/compressible/solvers/AxisymmetricEulerSolver.cpp` own transient restart
  identity and the accepted fallback ledger.
  `src/compressible/solvers/AxisymmetricEulerSteadySolver.cpp` admits primary HLLE
  on the native explicit update and retains pilot-only restrictions.
- `src/io/EulerContinuationCheckpoint.cpp` restores v2 numerical identity
  and `src/io/EulerCheckpoint.cpp` preserves v1 restrictions.
- `tests/app/EulerCaseWorkflowTests.py`, `tests/app/EulerCaseReference.cpp`,
  `tests/io/EulerCheckpointTests.cpp`, `tests/compressible/AxisymmetricEulerTimeIntegrationTests.cpp`
  and `tests/compressible/EulerLuSgsSteadyTests.cpp` provide application, continuation,
  provenance and transaction regressions.

The proof directory is
`output/verification/euler-hlle-user.bydmSgKx/`. It contains the
before/after SHA-256 inventories, immutable-archive checks,
captured baseline executables, commands, guarded status files,
per-case outputs, timing ledgers and the reproducible comparison
scripts. Use a fresh proof directory for reruns. Numerical CSV
comparisons can be repeated on the retained `comparison/` outputs
with `compare.py mms --reuse` and `compare.py cdv89 --reuse`.

```bash
ctest=.quality-tools/cmake-4.5.1/bin/ctest
"$ctest" --test-dir .quality-tools/build/gcc-release --output-on-failure --parallel 1 -E '^rpa_nozzle_integration$'
bash tools/quality.sh format
bash tools/quality.sh python
```

## Validation and timing

| Validation | Scope and result |
|---|---|
| GCC 15.2 Release, CTest 4.5.1 | 72/72 with `rpa_nozzle_integration` excluded, 27.32 s CTest elapsed |
| Clang 23.1.7 ASan/UBSan | 8/8 for flux, application workflow, checkpoint, Scalar LU-SGS, reconstructed steady, spatial, positivity and time integration, 12.20 s CTest elapsed |
| clang-format 23.1.7 | Full maintained C++ scope passed |
| Python syntax | 22 checked files passed |
| clang-tidy 23.1.7 | 15 affected or consuming units, no blocking diagnostics with the existing policy |
| Integrity | 1,011 entries in three historical manifests verified before and after, with local exclusions and repository instructions unchanged |

The advisory clang-tidy results are retained in the proof directory.
The reported fixed-index array accesses are within their four-component
storage, and the fixture mesh indexes use the known field cardinality.
The full sanitizer matrix, GitHub Actions and the excluded extended
RPA meshing integration were deferred. No F4 solve or long scientific
campaign was run. The two HLLE science archives and the historical
HLLC integration archive were reused.

The guard sums each serial command's monotonic elapsed time against
the 120 s allocation. The validation ledger totals **49.15 s elapsed**,
**42.24 s user CPU** and **6.54 s system CPU**, including the initial
test and comparison-harness checks. The final continuous guarded
shell phase took **43.01 s globally**. The first-to-last validation
window spans approximately **275 s** on file timestamps and includes
editing, compilation and gaps between phases. Clang-tidy ran with
four workers under a separate guard and took **55.91 s elapsed**,
**139.76 s user CPU** and **2.31 s system CPU**. The sum of the
compilation invocations, including the two comparison harness builds
within one command and intermediate rebuilds, was **55.86 s elapsed**,
**192.98 s user CPU** and **13.05 s system CPU**. Rechecking the
three historical manifests and private-file hashes took **0.14 s elapsed**.
The maintained workspace SHA-256 comparison took **0.04 s elapsed**.

CPU figures are child process user and system times, including
threads and waited descendants. CTest processes ran serially. The
final shell set `OPENBLAS_NUM_THREADS=1`. A partial process-tree
sample observed one thread each in CTest, the RPA test process and
its Python child. The prior campaign ledger attributes almost all
of its CPU/elapsed gap to the Release CTest invocation, with
140.53 s CPU over 28.87 s elapsed. The prior logs have no
per-process or per-thread accounting. They do not establish which
descendants contributed that difference.

## Decision

The experimental integration succeeds for the exposed combinations.
The stored exact-continuation contracts and the short equivalence
controls support consolidating these changes separately in Git
before developing SLAU2. Scalar LU-SGS with HLLE and stationary
HLLE rescue remain pilot combinations with the documented scientific
limitations.
