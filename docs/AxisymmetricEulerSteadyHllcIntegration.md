# Experimental stationary HLLC in cfd_euler_case

`cfd_euler_case` supports HLLC with local forward Euler and residual
smoothing `None`. Rusanov remains the default. Scalar LU-SGS with HLLC
remains available in the scientific pilots. The application rejects that
pair and also rejects HLLC with implicit residual smoothing. Rusanov
remains available with explicit local Euler, IRS or Scalar LU-SGS
according to their existing compatibility rules. The transient solver
continues to support Rusanov and HLLC.

## Run the public example

From a repository Release build, copy the public case to an isolated
directory and select the flux using the existing `convection` dictionary.

```bash
run=$(mktemp -d)
cp -R cases/eulerTubeSteady/. "$run/"
sed -i 's/flux Rusanov;/flux HLLC; fallback Reject;/' "$run/system/fvSchemes"
exe=.quality-tools/build/gcc-release/cfd_euler_case
"$exe" --case "$run" --dry-run --json
"$exe" --case "$run" --output "$run/hllc"
```

Omit `fallback` to use the strict policy. Set `fallback Rusanov;` to
explicitly allow a Rusanov evaluation when the HLLC model fails at an
interior quadrature point. `Constant`, `Linear` and `AxisParity` retain
their existing controls and restrictions on limiting and contraction.
The catalogue, resolved JSON, terminal summary and HTML report identify
the effective selection. Reports for this combination carry an
experimental notice.

## Assembly, diagnostics and restart

The local solver reuses the same flux, boundary, source and quadrature
implementation as the scientific pilots. In HLLC mode it assembles a
candidate in the alternate buffer, including with constant reconstruction.
Only an accepted candidate publishes the conservative field and effective
pseudo-steps. The next update reuses the accepted assembly, and the monitor
continues to use the raw spatial residual. The stationary update remains
local pseudo-time and its integrated balance is a stationarity diagnostic.
Rusanov skips HLLC-specific preparation and retains its previous buffers
and update paths.

For steady HLLC, `metadata.json` reports accepted iterations and rejected
attempts along with the HLLC diagnostics. `hllcEvaluations` counts the
interior quadrature points in assemblies used to advance accepted
iterations. `hllcSuccessful` counts those evaluated by HLLC, and
`hllcFallbacks` counts those evaluated by Rusanov. Fallback reasons are
reported separately. `hllcModelRejections` counts trial assemblies that
failed due to the HLLC model. `spatialAssemblies` counts attempts,
including the initial assembly and trials, with cache reconstruction on
exact restart excluded. An HLLC failure on the initial accepted field
terminates immediately. A failure at a trial state participates in the
existing global step reduction. The counts survive exact continuation.

The [version 2 continuation contract](EulerContinuationCheckpoint.md)
requires the same primary flux and fallback for `Restart`. Use
`InitializeFrom` in either direction between Rusanov and HLLC to retain
the conservative means and begin a new convergence history with the
selected operator.

## Scientific scope

The [stationary HLLC qualification](AxisymmetricEulerSteadyHllc.md)
provides the numerical evidence for this integration. The reported Mach 2
QUAD explicit run reduced its pressure shock width from 2.33 to 1.44
axial columns. On the reported smooth, reconstructed QUAD test, HLLC
reduced the density and energy errors and increased both momentum
errors. These comparisons do not establish spatial order or robust
performance on arbitrary geometries.

For CDV-89, the converged CFL 2 Scalar comparison with AxisParity,
limiter `None` and contraction used a common imported field. The recorded
outlet deficits relative to the NASA quasi-one-dimensional target were
0.173% for HLLC and 1.54% for Rusanov. Solver times were 6.66 s and
3.58 s respectively. The target is a throughflow comparison, without
an exact two-dimensional Euler error interpretation. HLLC with R3
stagnated on the matched CDV-89 follow-up.

Starting Scalar LU-SGS with HLLC from the reconstructed Mach 2 cut jump
made shock establishment difficult. Starting from the converged explicit
solution behaved favorably in the matched continuation controls. Mach 6
and CDV-75 remain insufficiently qualified. Iteration-capped or stagnated
results do not provide steady reference solutions. Rusanov remains
the reference option and adding HLLE can reuse the same spatial operator,
flux options and checkpoint identity.

## Verification and reproduction

The archived comparison consists of short bounded controls and uses
the existing drivers. The full scientific runs remain in
`output/verification/euler-steady-hllc.vxQoYOmC/` and
`output/verification/euler-steady-hllc-followup.i0flaO09/`.
The integration evidence is in
`output/verification/euler-hllc-user.5R6th4Cr/`. Run the following
commands from the repository root with the documented pinned tools:

```bash
ctest=.quality-tools/cmake-4.5.1/bin/ctest
"$ctest" --test-dir .quality-tools/build/gcc-release --output-on-failure --parallel 1 \
    -E '^rpa_nozzle_integration$'
bash tools/quality.sh format
bash tools/quality.sh python
```

The two CTest configurations are GCC Release and Clang ASan/UBSan
in `.quality-tools/build/clang-sanitizers`. The targeted sanitizer
selection was
`^(euler_(flux|checkpoint|case_workflow|lusgs_steady)|axisymmetric_euler_(steady_reconstructed|spatial|positivity))$`.
The archive records exact commands, exit codes, wall-clock and CPU
durations. `build-comparison.py` prepares isolated driver variants for
the pilot and the native forward Euler setup. `compare.py` reduces
their short outputs, retaining raw observations and hexadecimal cell
states, pseudo-steps and balance values. `legacy.py` checks the historical
checkpoints and the transient replay from the before/after executables.

| Comparison | Result |
|---|---|
| Compatible uniform flow | Exact native/pilot fields, pseudo-steps and diagnostics. In the application, strict and permitted-but-unused fallback produce identical VTU fields and residual history. |
| AxisParity QUAD MMS, 8 × 8, 80 iterations | The native and pilot exports matched, including hexadecimal cell values and pseudo-steps, 17,920 flux evaluations and 81 assemblies. |
| Mach 2 QUAD, 36 × 6, 125 iterations | The native and pilot exports matched, including hexadecimal cell values and pseudo-steps, 97,500 flux evaluations and 126 assemblies. |
| Forced strong expansion, 4 × 2 | The native and pilot paths advance identically with fallback. The first update falls back on both diaphragm faces for star pressure. The strict trial failure preserves the accepted state and steps. |
| CDV-89 Constant, 24 × 12, 75 iterations | The native and pilot exports matched, including hexadecimal cell values and pseudo-steps, 40,500 flux evaluations and 76 assemblies. |
| Version 2 restart between observations | A fallback-active run retained the monitor, counts, accepted field and steps. Its final checkpoint matched uninterrupted execution byte for byte. Flux and policy mismatches were refused. |
| Historical witnesses | Rusanov explicit, IRS and Scalar LU-SGS checkpoint bytes matched the archived witnesses. Rusanov and HLLC transient replays also matched their baseline checkpoints, VTU, residuals and balances. |
| Previous application | Rejects the steady HLLC selection. With Rusanov configured, it refuses the new checkpoint on numerical identity. |

The capped MMS, shock and nozzle runs check software equivalence. The
match covers the numerical output, with timers and memory measurements
excluded. Raw fields and pseudo-steps from the production settings are
compared in the archive's instrumented drivers. The uniform fixture,
configuration and report checks also invoke the application itself.
The MMS reducer initially included two timing fields. Its corrected
output was obtained offline from the original CSV data.

Release passed 72 tests, with the unrelated `rpa_nozzle_integration`
meshing matrix excluded. Clang ASan/UBSan passed seven targeted tests.
The complete repository formatting check and Python syntax check passed.
Clang-tidy 23.1.7 passed its blocking policy across the ten affected
translation units. The advisory output is archived separately. No
full sanitizer suite, additional qualification sweep or F4 simulation
was run.

The guarded validation runs used 43.80 s of cumulative elapsed time,
151.02 s of user CPU time and 5.21 s of system CPU time. The separate
clang-tidy budget used 26.94 s elapsed, 82.37 s user and 1.64 s system.
Compilation is excluded. No timing anomaly occurred. Both historical
evidence manifests and the pre-integration private instruction and
local exclusion hashes were verified.
