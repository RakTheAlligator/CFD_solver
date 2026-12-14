# Experimental AUSM+-up in file-based Euler cases

The fifth interior flux is available in `cfd_euler_case` under the
name `AUSMPlusUp`. Rusanov remains the default. The integration uses
the [qualified Liou kernel](EulerAusmPlusUp.md) and the scope established
by the [stationary study](AxisymmetricEulerSteadyAusmPlusUp.md).

## Configuration and compatibility

Add the selection to the existing `convection` block in
`system/fvSchemes`. This is a complete example for the constant
reconstruction option.

```text
convection
{
    flux AUSMPlusUp;
    fallback Reject;
    referenceMach 0.1;
    reconstruction Constant;
}
```

The example Mach is illustrative. Choose a characteristic Mach for
the problem. This quantity is distinct from the varying local
interface Mach. Liou uses the larger of the local RMS normal Mach
and the reference Mach, capped at one, to set the scaling
`f_a = M_o (2 - M_o)`. The reference Mach must be a finite number
strictly greater than zero. A reference at least one saturates the
cutoff. Changing it affects the pressure and velocity corrections at
low Mach. The acoustic envelope used to propose time steps remains
in force. The spatial all-Mach scaling alone supplies no relaxation
of the acoustic time-step restriction or convergence guarantee.

`referenceMach` is required for `AUSMPlusUp` and inactive for all four
historical fluxes. The shared dictionary parser handles invalid scalar
tokens and duplicate entries. The registry checks domain, activation,
unknown entries and compatibility before mesh or operator preparation.
`Reject` is the only supported policy for the new flux. File-based
cases fix Kp and Ku at 0.25 and 0.75. Numerical verification pilots
retain their existing coefficient selectors where applicable.

| Selection | Status |
|---|---|
| Transient `ForwardEuler` | Experimental |
| Transient `SSP-RK2` | Experimental |
| Steady `ForwardEulerLocal`, smoothing `None` | Experimental |
| Steady `ScalarLUSGS` with an AUSM+-up residual | Scientific pilots only |
| `ImplicitJacobi`, fallback other than `Reject`, or AUSM+-up as an HLLC fallback | Incompatible |
| `Linear` reconstruction with AUSM+-up | Outside the file-based qualification |

File-based AUSM+-up uses Constant or AxisParity. Limiting and
contraction follow their existing contracts. The configuration layer detects incompatible selections.
The admissibility and convergence limits observed in particular flows
depend on the evolving fields. No regime detector intervenes in
the reconstruction, flux or pseudo-time update.

The resolved terminal, JSON and HTML reports show the reference
Mach and experimental qualification. The catalogue marks the
parameter required when active and lists no default. Run metadata
records `flux`, `fluxQualification`, `fluxFallbackPolicy` and
`fluxReferenceMach`. A stationary failure includes `failureKind`
when available. `AUSM_PLUS_UP_MODEL` identifies interior model
failure in the steady diagnostics. Candidate admissibility and
boundary errors keep their respective classifications. Transient
rejections and error context use the established time solver path.

## Operator and continuation identity

The registry produces `EulerFluxOptions` with its typed context.
The spatial operator binds the validated kernel during construction
and owns the context by value. A solve uses that fixed context.
Independent operators can coexist at different Mach cutoffs.
Successful face evaluation uses the existing callable and persistent
buffers. There is no new allocation or dispatch in the face loop.
Stationary explicit Euler uses the same candidate validation,
accepted-assembly reuse and raw residual as the qualification pilot.
The existing Scalar LU-SGS and IRS operators retain their formulas.

The public steady constructor admits only `ForwardEulerLocal` and
smoothing `None` with this flux. The transient constructor keeps its
established integrators. Both solver snapshots carry the full flux
options, compared by value on restore, including the reference Mach
and both diffusion coefficients. A stationary pilot comparing Scalar
LU-SGS against the AUSM+-up residual remains outside this continuation
contract.

Version 2 already identifies the physical model and checks a
length-delimited numerical block by exact bytes before reading the
continuation state. AUSM+-up adds primary identity `4` with
`Reject=0`. After the discretization record, the numerical block
contains the new line

```text
AUSMPlusUp-Liou-1 <referenceMach> <Kp> <Ku>
```

The values use classic-locale round-trip formatting. The formulation
tag covers the fixed sound-speed choice and formula constants.
The base header, solver kinds, physical block and accepted-state
layout already support this extension. A stationary AUSM+-up terminal
failure uses a new enumerator in the existing failure field.
Historical primary identifiers `0` through `3`, fallback identifiers,
version 1 and historical version 2 representations retain their
existing encoding. If a later formulation changes a constant or
introduces another numerical choice, its exact identity must reflect
the change. [Checkpoint contract](EulerContinuationCheckpoint.md)

`Restart` resumes the same physical and numerical trajectory. It
rejects differences in Mach, flux, fallback or other serialized
numerical settings. For example, `0.1` and `1.00000000e-01` resolve to
the same binary value and can restart one another. The file layer
never infers a missing reference from saved fields. `InitializeFrom`
imports the accepted conservative means under the existing ordered
mesh, EOS and boundary identity. The receiving solver rebuilds the
raw residual and starts its own physical time or pseudo-time,
convergence monitor, counters and ledgers. This path supports all
four historical fluxes in both directions and changes of AUSM+-up cutoff.

The previous application binary predating AUSM+-up was exercised with
new transient and steady v2 files. It rejects the unfamiliar dictionary
choice. Its exact reader configured with Rusanov rejects the numerical
block. Its old initialization reader successfully imports the same
field. That reader verifies the checksum and physical model, skips
the stored numerical block and reads the accepted means. The version
1 exact API retains its historical domain.

## Integration controls

Public test fixtures use deterministic short sequences. Application
results were checked against explicit C++ options on the same initial
means and mesh. The C++ checks compare accepted fields bitwise and
compare pseudo-steps or time steps, observations, residuals, balances,
positivity, counters and, when applicable, fallback diagnostics.
The application split checks compare final checkpoint, final VTU,
balance series and metadata bytes. Rejoining the residual streams
gives the uninterrupted stream under the original cadence.

| Fixture | Modes and result |
|---|---|
| Uniform transient tube | ForwardEuler, Mach 0.1, 12 accepted steps. Exact restart reproduces the complete result. |
| Sod | SSP-RK2, Mach 0.1, 8 accepted steps and 7 rejected trials. The pause follows the first accepted step and includes one rejection. Replaying with another spelling of 0.1 matches the uninterrupted result. |
| Uniform steady tube | ForwardEulerLocal, AxisParity, Mach 0.4, converged after three iterations. |
| Mach 2 normal shock | ForwardEulerLocal, Constant, Mach 2, 20 iterations at CFL 0.25. The application and direct solver match at the iteration cap. This is an integration control. |
| Axisymmetric tube MMS | Analytic forcing and the historical structured mesh are supplied through the library. A six-step SSP-RK2 split, and a 12-iteration steady pilot/public-solver comparison on QUAD 8×8 at Mach 0.4, match exactly in the compared fields and diagnostics. |
| NASA CDV-89 | The historical mesh, initial means and boundary model use the library. Constant at Mach 0.805 and CFL 1 matches between the pilot and public solver over twelve iterations. |

The file-based case interface lacks the existing MMS forcing fixture
and the CDV nozzle definition. The MMS and CDV controls therefore
compare library paths. On both steady controls the pilot records one
initial and twelve accepted assemblies. They establish integration
equivalence at fixed iteration counts. The full scientific convergence
results come from the earlier archives.

The test workflow changes reference Mach and CFL independently and
checks the refusal of exact restart. The C++ continuation tests also
change Kp or Ku independently and check rejection, and verify
initialization with fresh diagnostics in both directions for each
historical flux. A second recoverable-rejection fixture verifies
steady retry history and checkpoint bytes with a source that makes
the first trial's model flux unrepresentable. Tests also cover a
terminal steady AUSM+-up model failure.

Two independently prepared dictionaries set Mach 0.1 and 0.7 in the
same test process. Their operators are advanced alternately and
each matches the corresponding explicitly constructed C++ reference.
The two density fields differ on the same pressure-jump fixture.
The check therefore exercises propagation through the registry and
binding as well as operator isolation.

The historical comparison reuses fifteen archived trajectories with
Rusanov, HLLC, HLLE and SLAU2. Final checkpoints, VTU fields,
residual and balance series, and run metadata match the archived
bytes. Configurations include both physical integrators, local
Forward Euler, Scalar LU-SGS, IRS and the supported HLLC fallback
policies. Configuration-catalogue reports have the new parameter
entry independently of those trajectory artifacts.

## Scientific scope

The historical qualification covers independent high-precision kernel
comparison, reference-Mach sensitivity, hybrid radial perturbations and
recoverable SSP-RK2 rejection. The reconstructed rapid expansion near
vacuum remains unqualified. The transport decomposition closes local
balances at roundoff and identifies excess transfer around the
diaphragm and amplification by Ku in that specific window. It
establishes no production defect requiring a flux modification.
[Original expansion study](EulerAusmPlusUpExpansionRobustness.md) ·
[Transport decomposition](EulerAusmPlusUpExpansionTransport.md)

The earlier stationary QUAD MMS converged. The CDV-89 constant
reconstruction deficit was 26.59% in the matched comparison.
The unlimited AxisParity CDV-89 and limited reconstructed shocks
did not satisfy the convergence criteria. CDV-16 converged with
Scalar LU-SGS at CFL 2 in the pilot. CDV-75 remained unconverged,
and the Mach 0.01 closed-end test left the stationary qualification
open. These results restrict scientific use independently of
whether the application can construct a configuration.
[Stationary qualification](AxisymmetricEulerSteadyAusmPlusUp.md)

## Reproduction

Run the examples from the repository root using the
[pinned quality environment](QualityTooling.md). The transient tube
retains its physical integrator. Both examples select constant
reconstruction and keep the case's original boundary conditions.

```bash
examples=$(mktemp -d)
exe=build-release/cfd_euler_case
for regime in Transient Steady; do
    case_dir="$examples/eulerTube$regime"
    mkdir "$case_dir"
    cp -R "cases/eulerTube$regime"/{0,constant,system} "$case_dir/"
    cat > "$case_dir/system/fvSchemes" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
convection { flux AUSMPlusUp; fallback Reject; referenceMach 0.1; reconstruction Constant; }
DICT
    "$exe" --case "$case_dir" --dry-run --json
    "$exe" --case "$case_dir" --prepare
    "$exe" --case "$case_dir" --output "$examples/results-$regime"
done
"$exe" --list-options
"$exe" --list-options --json
```

The local archive `output/verification/euler-ausm-integration.cNdYUgRG/`
contains the exact commands, corresponding results, timing records
and fingerprints. The archived runs keep the interrupted and resumed
states independently. The 463-entry pre-edit worktree preserves the
prior local numerical developments for Git consolidation.

## Validation and release decision

GCC 15.2.0 Release built the full project. CTest registered 78 tests
and passed all 77 selected tests on the final sources. The separate
`rpa_nozzle_integration` mesh-generation campaign was excluded at
the same boundary as in the SLAU2 integration. The other CAD tests
ran. Clang 23.1.7 with ASan/UBSan passed seven targeted suites. The
workflow and checkpoint suites were checked again after the final
registry and serialization changes. As in the project sanitizer
configuration, these checks disable LeakSanitizer. The legacy
`axisymmetric_euler_steady` sanitizer timeout from the stationary
qualification remains recorded. That full legacy sanitizer suite was
outside this targeted run. Its reconstructed counterpart passed
with sanitizers, and the full legacy case passed in Release.

Whole-tree clang-format and the Python syntax checks passed.
Clang-tidy 23.1.7 completed on 17 units covering all modified C++
sources and related flux, assembly, restart and pilot consumers.
The analysis retains advisory findings under the existing policy.
An earlier pass identified two optional-value accesses that have
been addressed. Early test logs also retain the obsolete snapshot
rejection assertion, the misconfigured shock fixture, and the
unadjusted historical error assertion encountered during development.
The final checks exercise the corrected contracts. No historical
scientific campaign or F4 simulation was run.

| Activity | Elapsed s | User CPU s | System CPU s |
|---|---:|---:|---:|
| Guarded executable checks, including retries | 105.46 | 132.88 | 27.34 |
| Guarded clang-tidy, including the first pass | 85.39 | 255.70 | 5.13 |
| GCC Release compilation and links | 71.50 | 400.26 | 28.22 |
| Clang ASan/UBSan compilation and links | 38.28 | 129.61 | 7.01 |
| Short library witness build | 4.49 | 4.31 | 0.17 |

Timed phases use the pinned tool environment. The executable and
static-analysis ledgers enforce separate 120-second monotonic limits,
with per-command guards. Compilation and configuration are recorded
separately. The qualification manifests, original maintained bytes,
historical outputs, protected files and local Git settings are
accounted for in the integrity evidence.

**Decision A.** The experimental selection is ready for local Git
consolidation within the compatibility matrix above. Exact continuation
works in each of the three allowed time-integration modes. Historical
readers and historical output bytes retain the verified compatibility
properties. The existing scientific limitations remain part of the
documented usage scope. GitHub Actions has yet to exercise this
local integration.
