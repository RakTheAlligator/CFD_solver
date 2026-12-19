# Laminar axisymmetric Navier–Stokes continuation

NS-7B provides experimental C++ operations to save the last accepted
Navier–Stokes state, resume the same run, or initialize a new run from an
accepted conservative field. It uses the NS-7A resolved case and the NS-6B
physical-time solver. The numerical methods and the Euler application
remain unchanged. The application dictionary supports the initialization
modes described in [the application guide](CompressibleCaseConfiguration.md).
NS-8A.2 adds a second laminar format for the experimental
`ConstantTransport` [thermal evaluation](CompressibleThermalReconstructionAdmissibility.md).

## Format choice

[Euler v1 and v2](EulerContinuationCheckpoint.md) use strict checks for
exact restart. Their field readers check physical identity while allowing
different numerical settings. Adding Navier–Stokes data to Euler v2
would require changing the historical interpretation of that physical
identity, including the field-only path. A new common compressible
version with an explicit model tag could distinguish the models. It would
require another common reader and writer before a second model needs that
contract. NS-7B uses a distinct Navier–Stokes format and reuses the Euler
scalar codec, ordered mesh and convective boundary serialization, bounded
payload, checksum and atomic publication.

The distinct magic makes an old Euler reader reject a Navier–Stokes file
even at zero transport. Existing Euler writes and readers retain their
format and semantics. Both formats carry the ordered mesh identity.
Navier–Stokes adds its own wall records, step targets and accepted
transport and balance data. The file omits geometric and numerical
workspace.

Version 1 has the historical `PositiveTrace` identity by definition
and retains byte-identical writes for the same accepted state. Version
2 explicitly serializes `ConstantTransport`. A historical reader
refuses version 2 at the version check, before it reads the physics or
field. The version and policy must agree even when importing only the
field.

## Compatibility

| Source | Destination | Restart | InitializeFrom | Conditions |
| --- | --- | --- | --- | --- |
| Euler v1 | Euler | Historical | Historical | Existing version and configuration checks |
| Euler v2 | Euler | Historical | Historical | Existing transient and local steady contracts |
| Euler v1 or v2 | Laminar Navier–Stokes | Refused | Implemented and tested | Same ordered mesh and gas, explicitly supplied source convective laws, fully prepared destination |
| Laminar Navier–Stokes v1 | Laminar Navier–Stokes | With `PositiveTrace` | With either policy when admissible | Existing exact physics, numerics and physical stop checks apply. |
| Laminar Navier–Stokes v2 | Laminar Navier–Stokes | With `ConstantTransport` | With either policy when admissible | The receiving operator must accept the initial field for import. |
| Laminar Navier–Stokes v1 or v2 | Euler | Refused | Unsupported | Euler readers refuse the distinct Navier–Stokes magic. |

The supported Navier–Stokes configuration is axisymmetric without swirl,
with a calorically perfect gas and independent constant molecular
viscosity and conductivity. The four components are density, axial and
radial momentum densities, and total energy density. Both zero
coefficients still select the laminar model as the file identity. The
time solver then uses its historical inviscid control path.

Physical identity contains the ordered nodes and cells, cell
connectivities and types, oriented faces with adjacency, group IDs and
names, cell and face geometry, the gas constants, both transport
coefficients, and effective convective, mechanical and thermal boundary
laws. An isothermal wall's temperature is part of the identity. Cell
region policies are outside this explicit solver's scope. Paths, case
names and descriptions are metadata. A source callback has no supported
identity and is refused during save.

| Controls | Policy |
| --- | --- |
| Geometry, gas, transport and boundary physics | Strict for Restart and for NS-to-NS InitializeFrom |
| Rusanov without fallback, Constant reconstruction, no slope limiting, no positivity contraction or boundary reconstruction correction | Fixed supported formulation. Inactive limiter settings have no numerical effect. Other choices are refused. |
| Physical-gradient and face viscous discretization, axis quadrature and step controller | Fixed by the formulation tag. Incompatible changes require a new tag or format version. |
| Wall-normal gradient, Forward Euler or SSP-RK2, CFL, maximum accepted steps, cumulative rejection limit and per-step attempt limit | Strict for Restart. Supported changes are allowed for InitializeFrom. |
| Viscous temperature evaluation | Strict for Restart. InitializeFrom may select the other policy if the receiving operator accepts the field. Version 2 requires active molecular transport. |
| Final physical time and any intermediate time that clips a step | Strict for Restart. A changed schedule can change the numerical trajectory. |
| Output destinations and observers which do not clip a step, logging and profiling | May change for Restart. Elapsed wall time and profiling counters start afresh. |

The step controller uses the existing combined convective and diffusive
estimate, the active transport safety factor 0.85, the SSP-RK2 proposal
margin 0.95 when transport is active, and global step halving on rejection.
NS-7B introduces no new time-step restriction. A caller supplies the same
validated final time and intermediate targets to the checkpoint functions
and to stepping. Intermediate targets must increase strictly within the
horizon. Both versions accept at most 256 of them. The next target is the
first strictly after the accepted time, or the final time. Hence the
current time and schedule suffice to position the schedule cursor.
Ordinary observation frequency is independent of this sequence.

## Format and accepted state

The first line uses `CFD_NAVIER_STOKES_CHECKPOINT`, the version number
(`1` or `2`), and `LAMINAR_AXISYMMETRIC_CONSTANT_RUSANOV_NS6B`.
Version 2 adds `THERMAL_EVALUATION ConstantTransport` on the next line.
All subsequent records keep the same layout as version 1.
Whitespace-delimited scalar records use the classic locale and sufficient
digits for round trips. Ordered mesh, convective boundary and per-patch
viscous identities use byte-counted text blocks. Gas and transport
scalars compare exactly.

| Record | Content |
| --- | --- |
| Physical identity | Mesh/geometry block, ordered convective block, gas constants, transport coefficients, one viscous wall block per group |
| `NUMERICS` | Wall-gradient and integrator identifiers, CFL, three count limits, final time, sorted physical stop times |
| `FIELD` | Cardinality and four conservative doubles per cell |
| `ACCEPTED` | Time, previous accepted step, CFL and lifetime counts, field extrema and integrals, advancing-stage boundary outflow, radial pressure source and balance error |
| `TRANSPORT` | Last advancing-stage convective and viscous rates, hoop source and six cumulative rejection counts |
| `LEDGER` | Initial integrals, four cumulative boundary outflows, cumulative radial source and the accepted-step count covered by the ledger |
| `FNV1A64` | Integrity footer for the preceding bytes |

The field, time, counts, numerical identity and step targets determine the
next attempt. The last accepted step and rates report the accepted
trajectory. They are restored for diagnostics and accounting. The
controller chooses a fresh proposal each step and has no carried
predictor, CFL history or steady monitor for this physical-time solver.

Mesh-derived stencils and all fluxes, stresses, heat fluxes, residuals
and step limits are rebuilt. Gradients, the alternate residual workspace,
trial fields, incomplete SSP-RK2 stages and wall-clock measurements are
excluded from the format. The restart tests compare rebuilt residuals
with the accepted candidate's cached residuals before stepping again.

The ledger uses advancing-stage rates and the actual accepted step.
It accumulates total outflow, including viscous traction, wall work and
heat flux, and the sum of the pressure and viscous hoop radial sources.
Momentum components follow the sign convention of the time solver. After
each accepted step, `record_step()` advances the ledger exactly once.
A failed attempt leaves the field, last accepted rates, and ledger intact.
The cumulative rejection count still records failed attempts. Restart
keeps the original limits, including a limit already reached. It cannot
extend the horizon or reset an exhausted guard.

The input cap is derived from the trusted receiving mesh and its boundary
data. Block lengths must equal the corresponding expected lengths.
The field cardinality must match the receiving cell count. The parser
checks finite scalars, conservative admissibility, version, section
structure and EOF. It verifies lifetime counts, transport counts and
ledger consistency. Restart also validates the accepted extrema and
integrals against the reconstructed field. The reader sizes storage
from the receiving mesh. The checksum detects accidental corruption
and provides no cryptographic authentication.

Publishing uses the existing sibling staging directory and an atomic
no-replace operation. Explicit replacement is limited to a regular
destination file. An error before publication preserves an existing good
checkpoint. A process interruption can leave a staging directory requiring
inspection before the filename can be reused. Power-loss durability is
outside the contract.

## C++ usage

Resolve the NS-7A case, build the ordered mesh and resolve the convective
and viscous data. Construct a `NavierStokesSetup` from those values,
using the transient solver options. The setup borrows its inputs.
Construction copies the options and boundaries it needs and the solver
continues to borrow the fixed mesh. Keep that mesh alive and unchanged.
Use a checkpoint at a quiescent accepted boundary.

```cpp
auto run = cfd::restart_navier_stokes(source, setup, targets);
while (run.solver.diagnostics().time < targets.final_time)
{
    const double time = run.solver.diagnostics().time;
    run.solver.step(targets.next_target(time));
    run.history.record_step(run.solver);
}
cfd::write_navier_stokes_checkpoint(destination, run.solver, targets, run.history);
```

For a new run from Euler, use
`initialize_navier_stokes_from_euler(source, setup, source_boundaries)`.
Supply the actual convective boundary laws of the original Euler run,
even when the receiving walls or open boundaries differ. The historical
field reader verifies the source's physical identity using those laws and
the receiving ordered mesh and gas. Select the destination transport and
viscous boundary conditions explicitly. A wall change from SlipWall in
Euler to NoSlip in Navier–Stokes leaves adjacent cell means unchanged.

For a new run from Navier–Stokes, use
`initialize_navier_stokes(source, setup)`. A change in viscosity,
conductivity or wall physics is outside this import contract. Changes to
the supported integrator, temporal controls, thermal evaluation, wall-normal gradient and
observation schedule establish a new calculation. The accepted field
moves into the solver without a full-field copy. Both import paths reset
the time and lifetime counts to zero, compute new initial integrals, and
start a zero cumulative ledger. Both evaluate the full destination
residual and its step limits before returning. An inadmissible
reconstructed temperature or boundary state fails preparation and leaves
the source untouched. Remapping, clipping, smoothing and conversion from
visualization output are outside the contract. A failed exact restart
cannot fall back to field import.

## Qualification

The `navier_stokes_checkpoint` CTest compares uninterrupted and resumed
runs across the following matrix.

| Case | Transport | Integrator | Qualification |
| --- | --- | --- | --- |
| QUAD tube with axis and adiabatic walls | Viscosity only | Forward Euler | 55 accepted steps |
| QUAD annulus with one isothermal wall | Conduction only | SSP-RK2 | 51 accepted steps |
| Mapped hybrid duct with open boundaries and projected owner gradients | Viscosity and conduction | SSP-RK2 | 113 accepted steps |
| QUAD tube with axis | Zero | SSP-RK2 | 33 accepted steps |
| Resolved NS-7A closed case | Viscosity and conduction | SSP-RK2 | Case binding and three accepted steps |
| Cold QUAD tube with axis | Viscosity and conduction | SSP-RK2 | Checkpoint after three recovered thermal rejections, followed by another accepted step |

The main matrix interrupts at initialization, after the first step, and
at an intermediate physical stop. Every accepted field and recomputed
integrated residual matches bit for bit. Time, last step, three step
limits, lifetime counts, rejection types, extrema, inventories, rates,
last balance errors and cumulative ledgers match, as do the final
checkpoint bytes. The cumulative rates also close the inventory balances
to roundoff. No steady observation controller participates in these runs.
NS-8A.2 exercises v2 on the viscosity-only tube, the conduction-only
annulus and the open hybrid duct with both coefficients active. It also
restarts the hot–cold tube using the policy that accepts its initial
traces, and verifies that the historical policy can refuse the same
field on import. The common application tests match the final v2 bytes
for interrupted and uninterrupted runs and reject both directions of
a Restart with a different policy.

In each direction GCC 15.2 Release / Clang 23.1.7 Debug with ASan and
UBSan, a 36-cell checkpoint was read by the other build, and the final
checkpoint was byte-identical to the corresponding continuous run.
This result is specific to the tested builds and workstation. In
particular, the codec checks round-trip representation of the
`long double` ledgers and does not promise portability across floating-point
formats or freedom from differences in mesh metrics across builds.

The import tests use Euler v1 and v2 after an accepted step. They check
explicit activation of viscosity and conduction with compatible adiabatic
and isothermal walls, both changes between Forward Euler and SSP-RK2,
fresh counters and ledgers, and equality against direct initialization
followed by the same step. A small two-temperature tube rejects a
nonpositive reconstructed temperature despite admissible means. The
identity and corruption tests exercise reordered cells, incompatible gas,
wall and open-boundary data, transport, changed numerical controls,
malformed or oversized files and failed publication.

A program linked against the archived NS-7A libraries refused the NS
magic in the Euler v1 restart, v2 restart and field-only paths. The old
and new writers produced identical v1 and v2 witnesses. Short Euler
transient, cross-build restart and steady references retained their
numerical files from `9257200`, as did a short SIMPLE reference. The
resolved reports differ only in the recorded build Git revision where
that metadata is present. Closed and open Navier–Stokes signatures
matched `9257200` and NS-7A exactly. Existing Euler-only tests also cover
the five fluxes, IRS, stationarity and experimental reconstruction.
No RPA or F4 simulation was run.

## Checkpoint cost

The timings below are medians of seven cycles on synthetic QUAD tubes
using GCC Release and the local filesystem cache. The profiling code was
inserted in an archive-only copy of the I/O units. The test measures
preparation by geometry and then first assembly and step-limit evaluation
independently. The actual solver and checkpoint implementation need no
timing code in their normal path.

| Cells | File bytes | Serialize ms | Publish and checksum ms | Read ms | Verify checksum ms | Prepare identity ms | Parse and validate ms | Restore and validate solver ms | Reassemble and estimate step ms |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 36 | 17,732 | 0.378 | 0.205 | 0.012 | 0.040 | 0.300 | 0.056 | 0.109 | 0.107 |
| 576 | 267,754 | 2.427 | 0.464 | 0.093 | 0.308 | 1.978 | 0.272 | 0.848 | 0.768 |
| 4,096 | 1,498,309 | 17.933 | 2.090 | 0.161 | 1.600 | 14.451 | 1.811 | 5.486 | 5.368 |

At 4,096 cells, the expected geometry and boundary strings had about
2.10 MB of combined capacity, the input payload was 1.50 MB and the
decoded field held 131,072 bytes. Those are stage buffer sizes. They
exclude allocator overhead and the transient buffer used to compare one
identity block. Peak RSS of the whole probe, including the live
reference solver and the solver being restored, was 17,816 KiB. Its
prepared viscous workspace was 4,789,696 bytes per solver. The decoded
field is moved into the solver, and writing reads the live accepted field
directly. The principal extra work and memory occur during checkpoint
I/O. No I/O logic runs in the numerical step loop.

To reproduce the test with the repository's GCC Release configuration,
enable `BUILD_TESTING` and use the pinned CTest after building
`cfd_navier_stokes_checkpoint_tests` and `cfd_euler_checkpoint_tests`.

```bash
source tools/quality-versions.sh
"$cmake_dir/bin/ctest" --test-dir "$build" --output-on-failure --no-tests=error \
    -R '^(navier_stokes_checkpoint|euler_checkpoint)$'
```

The local qualification archive under
`output/verification/navier-stokes-checkpoints-ns7b.TQdXHBeU/` contains
build and test commands, raw timings, reference checks, witnesses and
preservation manifests.

## Application

`cfd_compressible_case` resolves the model, builds the ordered mesh,
and applies Uniform, Restart or InitializeFrom before any time advance.
An incompatible or inadmissible checkpoint fails preparation and leaves
the source and previous runs intact. The catalogue, resolved settings
and run reports share the effective thermal policy. See the
[application guide](CompressibleCaseConfiguration.md) for a reproducible
pause and resume example.
