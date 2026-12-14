# Experimental SLAU2 in the Euler case application

**Decision A.** The user integration is ready for its own Git
consolidation. The four interior fluxes share the existing axisymmetric
operator. This integration retains the previously qualified SLAU2
formulation and the documented limitations on its use.

## Selections and reporting

| Regime or control | SLAU2 user selection |
|---|---|
| Transient `ForwardEuler` or `SSP-RK2` | Experimental, exact v2 continuation available |
| Steady `ForwardEulerLocal` and smoothing `None` | Experimental, exact v2 continuation available |
| `ScalarLUSGS` | Scientific pilots only |
| `ImplicitJacobi` and other steady update directions | Outside the user SLAU2 combination |
| Interior model failure policy | `Reject`, the default |
| Rusanov, HLLC or HLLE as SLAU2 fallback, or SLAU2 as HLLC fallback | Unsupported |
| Alternative wall pressures or projected wall traces | Scientific pilots only |

The existing registry adds `SLAU2` to `convection/flux`.
It validates the selected regime, update method and fallback before
mesh and operator preparation. Existing defaults are Rusanov and,
in steady runs, ForwardEulerLocal. The same resolved configuration
feeds the option catalogue, terminal, JSON and standalone HTML
reports. Run metadata gives `flux: SLAU2`, `fluxQualification:
Experimental` and `fluxFallbackPolicy: Reject`. Stationary SLAU2
failures include the solver's failure kind in metadata. HLLC-specific
counters stay associated with HLLC.

Copy the public examples to fresh directories before editing. The
following commands use the configured Release build in `build`.

```bash
runs=$(mktemp -d)
mkdir "$runs/transient" "$runs/steady"
cp -R cases/eulerTubeTransient/{0,constant,system} "$runs/transient/"
cp -R cases/eulerTubeSteady/{0,constant,system} "$runs/steady/"
sed -i 's/flux HLLC;/flux SLAU2;/; s/fallback Rusanov;/fallback Reject;/' \
    "$runs/transient/system/fvSchemes"
sed -i 's/flux Rusanov;/flux SLAU2; fallback Reject;/' "$runs/steady/system/fvSchemes"

"$build/cfd_euler_case" --list-options
"$build/cfd_euler_case" --list-options --json
"$build/cfd_euler_case" --case "$runs/transient" --dry-run --json
"$build/cfd_euler_case" --case "$runs/steady" --prepare --json
"$build/cfd_euler_case" --case "$runs/transient"
"$build/cfd_euler_case" --case "$runs/steady"
```

The transient example uses SSP-RK2. Select `scheme ForwardEuler;`
in its `timeIntegration` dictionary for the corresponding explicit
one-stage configuration. Both examples request a final checkpoint.
Use the normal `Restart` or `InitializeFrom` workflow to consume one.
[Case configuration and results](EulerCaseConfiguration.md)

## Numerical interfaces and continuation

`select_euler_flux()` binds the existing SLAU2 kernel at setup.
`EulerFluxKernel`, its state and normal contract, the result, EOS,
quadrature and boundary closures are shared. SLAU2 uses the existing
CFL envelope, reconstruction, positivity contraction and stepping
algorithms. The stationary solver allocates the candidate assembly
and separate proposed-step array for SLAU2, just as it does for the
other checked model fluxes. The accepted assembly can be reused after
a successful update. The historical configurations retain their
existing workspace choices.

An unrepresentable SLAU2 flux has its own typed exception and face
context. A failure during an admissible trial uses the existing
transactional retry policy and retains the last accepted field on
exhaustion. A failure during assembly of the accepted state terminates
that attempt without a candidate retry. Structural input errors,
thermodynamic admissibility, reconstruction and contraction failures
and boundary compatibility retain their existing handling. SLAU2
does not contribute to any HLLC fallback ledger.

The v2 identity writes primary flux code `3` and fallback code `0`.
Historical primary codes Rusanov 0, HLLC 1 and HLLE 2 retain their
values. The payload and version remain the existing `TRANSIENT`
or `LOCAL_STEADY`. The latter accepts `SLAU2_MODEL` as a terminal
failure only for that flux. Numerical identity matching precedes
restoration. A steady resume restores the monitor and its original
observation cadence. Derived assembly state is regenerated from the
accepted conservative means. `InitializeFrom` transfers those means
with the same mesh, EOS and boundary identity and builds a new
trajectory. [Checkpoint contract](EulerContinuationCheckpoint.md)

## Verification evidence

The C++ checkpoint tests compare uninterrupted and split trajectories
for all three supported integrators. They check bitwise fields, output
step data, local steps, ledgers and monitor state. They exercise a
stationary split between observations, converged and model-failure
terminal states and incompatibilities in both directions with
Rusanov, HLLC and HLLE. Changes of reconstruction, slope limiter,
positivity, physical integrator and CFL are rejected for exact
continuation. Explicit initialization with changed flux is compared
with a fresh solver on the identical copied means. The pre-integration
reader rejects SLAU2 in the catalogue and rejects a SLAU2 checkpoint
with a historical flux selected for `Restart`. That reader can import
the same physical field with `InitializeFrom`.

| Application case | Numerical comparison and full-run outcome |
|---|---|
| Uniform transient | ForwardEuler, 12 accepted steps, zero rejected |
| Sod | AxisParity, R3, contraction and SSP-RK2, eight accepted steps and seven rejected attempts |
| Strong double rarefaction | AxisParity, R3, contraction and SSP-RK2, 34 accepted steps and 20 rejected attempts, with active contraction |
| Uniform steady | AxisParity and ForwardEulerLocal, converged after three accepted steps |
| Aligned Mach 2 shock | Constant and ForwardEulerLocal, bounded at 20 accepted steps with zero rejections |

Each file case is compared against a direct C++ setup on the same
mesh and parameters. The application split compares final checkpoints,
VTU output, residual observation streams, balance CSV and metadata
byte for byte. The transient segment emits its existing beginning-of-segment
sample, which matches the last sample of the preceding leg. The steady
stream concatenates directly without an extra observation on resume.
The bounded Mach 2 result verifies integration of the characteristic
boundaries with the selected flux.

The current file application supports rectangle and backward-facing-step
geometries and supplies no manufactured source dictionary. For that reason,
the forced QUAD MMS and NASA CDV-89 use library controls in this
integration. The native solver and the scientific pilot agree through
12 stationary updates on the historical AxisParity QUAD MMS and on
Constant CDV-89, including every pseudo-step, accepted field and
observation. A short forced QUAD MMS SSP-RK2 split also reproduces
the accepted fields, residuals and diagnostics over six updates with
two rejected attempts. These fixed horizons establish software equivalence.

The prior and new application binaries agree byte for byte on five
artifacts per run for eleven historical configurations. They cover
Rusanov, HLLC and HLLE, both physical integrators, ForwardEulerLocal,
Scalar LU-SGS, IRS and both historical HLLC fallbacks. The dynamic
HLLE rescue witness exercises positive rescue counts. The Release
suite also covers the independent SIMPLE solver. [Evidence, commands and full states](../output/verification/euler-slau2-user.JIW7oIEt/README.md)

## Scientific scope and extension

The preceding studies checked 47 local state pairs at 70 digits,
14 complete transient cases, and conservation and positivity behavior
within those fixtures. The archived reconstructed double rarefaction
required 416 cell corrections, and the archived Sod radial invariance
met its historical threshold. The present file cases have their own
geometry and time-step sequence. [Local and transient study](EulerSlau2.md)

The weak-Mach MMS at Mach \(10^{-3}\) has axial normalized L2 62.96
in total, 62.97 from the end walls and 0.0159 from the interior.
The straight cylinder contributes zero axially. Using trace pressure
gave 0.0248 in the frozen diagnostic and degraded acoustic reflection
and alternating-mode damping. Interior all-Mach accuracy, boundary
accuracy and the acoustic time-step restriction remain distinct.
[Low-Mach boundary study](EulerSlau2LowMachBoundaries.md)

The prior steady MMS satisfied the same tolerance with explicit and
Scalar LU-SGS at common CFL, with measured solver times of 1.267 and
0.518 s. CDV-89 Constant at Scalar CFL 4 showed a 15.45% flow deficit
against its quasi-one-dimensional reference. The best reported
unlimited CDV-89 run still reached a residual of \(1.94\times10^{-5}\)
at 20,000 iterations for a target of \(2\times10^{-6}\). CDV-16
Constant and the reconstructed aligned Mach 2 cases had converged
controls. The latter had a transition width of 1.24 cells and
measurable overshoots. Reconstructed Mach 6 and CDV-75 remained
unconverged. Flux accuracy, admissibility and nonlinear convergence
therefore require separate evidence. [Stationary study](AxisymmetricEulerSteadySlau2.md)

SLAU2 fit the existing stateless kernel and setup-time binding.
For AUSM+-up, the reference formulation's pressure and velocity
scalings warrant checking what must be fixed in the formulation and
what belongs in a typed flux-specific option. Any option affecting the
computed flux would have to enter the numerical continuation identity.
The existing binding remains appropriate for the present kernels.
[Liou, AUSM+-up](https://doi.org/10.1016/j.jcp.2005.09.020)

## Local validation

GCC 15.2 Release built all configured targets. CTest 4.5.1 registered
77 tests, and all 76 selected tests passed. The separate
`rpa_nozzle_integration` mesh-generation campaign was excluded.
Clang 23.1.7 ASan/UBSan passed eight targeted suites including the
configuration workflow, continuation and flux/transaction tests.
The complete sanitizer matrix and hosted GitHub Actions remain to
confirm. The full format check covered 323 C++ files. The Python check
covered 23 files. Blocking and advisory clang-tidy policy was applied
to eight affected translation units with no blocking findings.
The first focused run exposed a test fixture that supplied an inactive
limiter option for Constant reconstruction. The corrected test and
the final Release and sanitizer results are in the archive.

| Scope | Wall s | CPU user s | CPU system s |
|---|---:|---:|---:|
| Guarded tests and executable verification | 65.406 | 165.529 | 10.391 |
| Guarded clang-tidy | 33.528 | 76.979 | 1.486 |
| Configuration | 3.320 | 2.520 | 0.760 |
| Compilation and link | 87.880 | 441.490 | 32.070 |

Tests and scientific controls ran serially. Child CPU totals include
internal work of dependencies such as Gmsh. Compilation and archive
integrity checks have separate ledgers. The ignored archive contains
changed-path fingerprints, exact preimages, final validation files and
hash verification of previous scientific evidence.
