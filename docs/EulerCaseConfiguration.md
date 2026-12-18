# File-based axisymmetric Euler cases

`cfd_euler_case` runs an axisymmetric, no-swirl perfect-gas Euler case.
`CFD_solver` remains the SIMPLE application. Existing RPA and verification
executables retain their own input and checkpoint contracts.

## Run and inspect

```bash
b=.quality-tools/build/gcc-release
.quality-tools/cmake-4.5.1/bin/cmake --build "$b" --target cfd_euler_case

"$b/cfd_euler_case" --list-options
"$b/cfd_euler_case" --list-options --json > euler-catalogue.json
"$b/cfd_euler_case" --case cases/eulerTubeTransient --dry-run
"$b/cfd_euler_case" --case cases/eulerTubeTransient --print-config --modified
"$b/cfd_euler_case" --case cases/eulerTubeTransient --dry-run --json
"$b/cfd_euler_case" --case cases/eulerTubeSteady --prepare
```

`--dry-run` and `--print-config` validate configuration, including the existence
of a selected checkpoint file. They never generate a mesh or iterate. `--prepare`
creates the mesh, resolves boundary names, loads the initial state or checkpoint,
and evaluates the initial residual without advancing Euler. Except for an
explicit `--archive NEW_DIR`, these modes leave the case and result directories
untouched. `--active` filters to applicable settings. `--modified` filters to
explicit values that differ from software defaults. Required inputs have no
software default and retain their source line in the complete view.

Use a new archive directory to save a report before execution. Generate HTML
from either an archive directory or its resolved JSON. The `report` command
requires a new destination file. The report opens locally in Firefox and needs
no server, external assets or third-party Python packages.

```bash
out=$(mktemp -d output/verification/euler-case-demo.XXXXXXXX)
"$b/cfd_euler_case" --case cases/eulerTubeTransient --prepare --archive "$out/preview"
python3 tools/reporting/euler_case.py report "$out/preview" "$out/preview.html"

"$b/cfd_euler_case" --case cases/eulerTubeTransient --output "$out/transient"
"$b/cfd_euler_case" --case cases/eulerTubeSteady --output "$out/steady"
# Use the run directory printed by each invocation.
python3 tools/reporting/euler_case.py report "$out/steady/latest" "$out/steady.html"
python3 tools/reporting/euler_case.py compare "$out/preview" "$out/steady/latest" --all
```

The transient example uses parity, SSP-RK2, HLLC with Rusanov fallback, R3 and
positivity contraction. The stationary example uses parity, Rusanov and
explicit local pseudo-time. Its convergence scales use 1.2 kg/m³, 300 m/s
and 1 m so that the residual units are meaningful for the dimensional gas
state. Both examples are small uniform-flow checks and do not qualify
methods on shocks, near vacuum, or under mesh refinement.

## Input responsibilities

Every file uses the existing `FoamFile` dictionary header, with `class dictionary`
and the matching basename in `object`. The lexer understands the existing
comments, numbers, words and quoted strings. The Euler subset uses one value
per entry, decimal integers for counts, explicit `true`/`false` values and SI
units. Preprocessing, dimension tuples, unit expressions and compound values
have no meaning in this subset. The diagnostic includes the file and line for
an offending value, the entry path, and the expected domain when applicable.
Use number literals in SI, including absolute pressures and temperatures.

| File | Responsibility |
|---|---|
| `system/meshDict` | Existing mesh reader and options for TRI/QUAD rectangles and backward-facing steps. The new axisymmetric application splits geometric wall edges at `r=0` into the `axis` group before topology construction. |
| `constant/thermophysicalProperties` | `physics` block with equations, geometry, gas, gamma and specific gas constant. Defaults select Euler, Axisymmetric, CaloricallyPerfect, `1.4` and `287.05 J/(kg·K)`. |
| `constant/boundaryConditions` | One condition in each of `boundaries/axis`, `wall`, `inlet`, `outlet`. |
| `system/fvSchemes` | `convection` block for numerical flux, fallback, reconstruction, `limiter` and positivity. Optional `boundaryReconstruction` for the experimental wall policy. |
| `system/fvSolution` | `solver/regime`, `timeIntegration` for physical time, or `pseudoTime`, `convergence` and optional `residualSmoothing` for local steady iterations. |
| `system/controlDict` | `initialization`, `output` and `monitoring`. |
| `0/initialConditions` | Required for `Uniform`. `uniform` holds density, both velocity components and absolute pressure. A uniform state on an axis-touching mesh requires zero radial velocity. |

Boundary `type` accepts `Axis`, `SlipWall`, `Transmissive`, `Farfield`,
`SupersonicInlet`, `TotalConditionsInlet`, `MassFlowInlet`, `PressureOutlet`
and `SupersonicOutlet`. `Axis` is required on the geometric axis. Farfield
and supersonic inlets require a `state` block with `density`, `velocityX`,
`velocityR` and `pressure`. Total-conditions inlets require `totalPressure`
and `totalTemperature`. Mass-flow inlets use `inwardMassFlow` and
`totalTemperature`. Both require `directionX` and `directionR` to define a
nonzero vector. The effective unit
direction appears separately as derived data. Pressure outlets require
`pressure`. The solver checks the local flow regime at the boundary. Values
for a different closure are rejected.

## Selection, defaulting and qualification

Use `--list-options --json` for the complete machine-readable catalogue. It
lists names, types, defaults, required entries, units, domains, dependencies
and scientific qualification. A resolved JSON supplies activity, input line,
provenance and modification status for each row.

- **Reference** designates a baseline method or setting of the project.
- **Verified** denotes a method tested within a documented scope, such as
  smooth-field convergence, parity or SSP-RK2. The label does not extend to
  arbitrary combinations or physical applications.
- **Experimental** denotes a selectable method with a restricted scientific
  evidence base. HLLC, the fallback policy, R3, its bounds and contraction
  retain their previous limitations.
- **Unsupported** denotes a choice explicitly rejected by this entry point.
  **Inactive** denotes a setting that does not apply to the selected case.

`Constant`, `Linear` and `AxisParity` are exposed. Weighted least squares
is the fixed gradient method for the reconstructed modes. Internal spatial
comparison modes used by verification pilots remain in those pilots.
`Rusanov` is the default in both regimes. `HLLC` is experimental for
transient Euler and for steady Euler with `pseudoTime/method ForwardEulerLocal`
and `residualSmoothing/type None`. In either regime, `convection/fallback`
defaults to `Reject`. Set it explicitly to `Rusanov` to allow a fallback
at an interior quadrature point where HLLC fails. The application rejects
steady HLLC with `ScalarLUSGS` or `ImplicitJacobi`. See the
[stationary HLLC integration and its qualification limits](AxisymmetricEulerSteadyHllcIntegration.md).

`HLLE` is an experimental primary flux with transient `ForwardEuler`
or `SSP-RK2` and steady `ForwardEulerLocal` with residual smoothing
`None`. With primary HLLE, omit `convection/fallback` or set it to
`Reject`. Transient HLLC also accepts `convection/fallback HLLE`.
The application rejects stationary HLLC with HLLE fallback and primary
HLLE with Scalar LU-SGS or IRS. The optional
`monitoring/checkpointFallbackPoints` stores the last accepted step's
fallback locations for either transient HLLC rescue policy when writing
checkpoints. See the [HLLE case examples and exact-continuation rules](AxisymmetricEulerHlleIntegration.md).

`SLAU2` is an experimental primary flux with transient `ForwardEuler`
and `SSP-RK2`, and with steady `ForwardEulerLocal` and residual smoothing
`None`. Its fallback policy is `Reject`, by default or explicitly.
The catalogue, resolved reports and run metadata identify this scope.
SLAU2 with Scalar LU-SGS and the alternative low-Mach wall treatments
remain scientific pilot combinations. See the [SLAU2 examples, continuation and scientific limits](AxisymmetricEulerSlau2Integration.md).

`AUSMPlusUp` is an experimental primary flux with transient
`ForwardEuler` and `SSP-RK2`, and steady `ForwardEulerLocal` with
residual smoothing `None`. File-based cases use `Constant` or
`AxisParity` reconstruction with this flux. Set `convection/referenceMach` to an
explicit finite positive number in `system/fvSchemes`. The parameter
is active only for `AUSMPlusUp` and has no default. The fallback policy
is `Reject`, by default or explicitly. Liou's other coefficients
are fixed for file-based runs. Exact restart requires the same resolved
Mach. To change it, use `InitializeFrom` with the same physical identity.
See the [AUSM+-up examples, continuation and scientific limits](AxisymmetricEulerAusmPlusUpIntegration.md).

Constant reconstruction disables
limiting and contraction controls. The `None` limiter disables R3-only
parameters, including `Face`, `WLS` and `Vertex` bounds. The C++ defaults
for the active solver and limiter options come from their existing option
structs. The file layer supplies the documented gas defaults and requires
`timeIntegration/finalTime` for a transient run.

Steady convergence uses the same four-equation residual, reduction,
field change, flow change and balance criteria as the local monitor.
`residualTolerance` is dimensionless, not an absolute physical residual.
`monitoring/every` samples physical-time diagnostics by accepted step count
and does not stop transient runs. Steady observations use
`convergence/observationInterval`; file output adds no convergence checks.
`maximumWallSeconds` is a local-steadiness budget per process. All other
steady convergence controls and lifetime limits participate in v2 identity.

For a steady case, the optional `residualSmoothing` block in
`system/fvSolution` selects the local update direction. The default
is `None`. To reproduce the settings used on the qualified regular
QUAD MMS tube at CFL 0.50, add the following top-level block.

```foam
residualSmoothing
{
    type ImplicitJacobi;
    coefficient 0.50;
    sweeps 4;
}
```

`ImplicitJacobi` is experimental. Supply an explicit finite coefficient
in `[0, 1]`. The sweep count is `2` or `4` and defaults to `4`. A coefficient
of zero uses the unfiltered numerical update. Remove the block, or set
`type None` and remove both parameters, to select the historical method.
The block is inactive for transient Euler. The catalogue, resolved JSON,
terminal summary, HTML report and comparison use the same registered
settings. `--dry-run` checks the dictionary and `--prepare` also constructs
the mesh and validates the initial field or continuation. With timing
enabled, an active filter adds `residual_smoothing_seconds` to the timing
CSV as part of the measured update time.

The favorable QUAD result is specific to the tested smooth tube. On the
TRI and hybrid tubes, ε = 0.10 with four sweeps at CFL 0.50 reached both
tolerances at N=16 and 32. The gains were small or negative, and ε = 0.50
produced instability at N=16. Geometry changes can also remove the gain.
Strongly discontinuous flows need further qualification. See the
[scientific campaign](AxisymmetricEulerSteadyIRSCampaign.md) and
[integration and verification notes](EulerResidualSmoothing.md).

Only CLI output location and presentation choices can override the file
workflow. Physical and numerical choices always come from the case. A
known inactive setting is rejected if explicitly provided. A retained
`0/initialConditions` file is the intentional exception for a checkpoint
start. Its inactive entries are recorded with their source, and the
configuration and report explain why the checkpoint field takes precedence.

## Experimental boundary reconstruction

`boundaryReconstruction { type None; }` is the default and may be omitted.
`MeanVariance` is independent of `convection/reconstruction` and adjusts
the AxisParity momentum fit on explicitly named SlipWall patches.
For example, `boundaryReconstruction { type MeanVariance; patches "inlet outlet wall"; }`
selects three closed-tube patches. Use `patches wall;` for a single name.
Duplicates are rejected and unselected patches retain their original fit.

Use a rectangle with `mesh/cellType quadrilateral` and `mesh/uniformTensor true`
for the uniform axis-touching tube geometry. `mesh/size` controls the
number of uniform intervals in each direction. Preparation checks actual
mesh alignment, spacing, patch names and closure types. The geometry is
pending during `--dry-run`. The patch selection never includes `axis`.

The transient scope requires `AxisParity`, `SSP-RK2` and `Contraction`.
Use `Rusanov` or `SLAU2` without a slope limiter. `NishikawaR3` with
`Vertex` is allowed only with `Rusanov`, one selected cylindrical patch
and Transmissive axial ends. Other fluxes and time methods remain
unqualified for this combination. Inclines, unequal rings, TRI/hybrid
meshes and stationary use are outside the exposed scope. The normalized
weak-Mach wall error still grows with falling Mach on the tested grids.
Contraction can alter the wall trace. The catalogue and resolved reports
identify the method as experimental; its formulation and patch set
belong to exact continuation identity.
[Integration qualification](EulerBoundaryCompatibleReconstructionIntegration.md)

## Scalar LU-SGS

In `system/fvSolution` for `solver { regime Steady; }`:

```text
pseudoTime
{
    method ScalarLUSGS;
    CFL    2.0;
}
```

Omitting `method` selects `ForwardEulerLocal` with its existing default
CFL of 0.05 and permitted range `(0, 1]`. `ScalarLUSGS` uses the same
default CFL and accepts inputs in `(0, 64]`. The upper endpoint is an
input-validation bound from the prototype. Use Rusanov with Constant,
Linear or AxisParity as supported by the stationary spatial operator.
Scalar LU-SGS requires `residualSmoothing/type None` and is a steady-only
option. The catalogue and reports mark it experimental. Run metadata records
the method and its lifetime assembly and direction-failure counts. When
`monitoring/timings` is enabled, the CSV adds preparation, scalar
factorization and both sweep timings.

`initialization/type Restart` continues a saved trajectory with the original
method and numerical settings. `InitializeFrom` starts with the saved field
on the same mesh and resets solver history. See the
[checkpoint contract](EulerContinuationCheckpoint.md) and
[qualification and runnable example](AxisymmetricEulerScalarLuSgsIntegration.md).

## Results and continuation

Each actual run uses a newly reserved `results/euler/runs/run-*` directory
under the case, or `--output ROOT`. Existing successful runs are preserved.
Only a steady run that reached `CONVERGED` can update this root's `latest`
link. Metadata records the actual stop status and accepted/rejected counters.
A preflight error can occur before any run directory is created. Controlled
pause is available through `output/stopAfter N` with `finalCheckpoint true`.
A process killed before graceful shutdown can leave its last recorded status
as `RUNNING`; that marker is not a liveness check.

```text
run-…/
├── configuration/
│   ├── input/                  # exact captured dictionary bytes and relative paths
│   └── resolvedConfig.json     # typed effective values, defaults and metadata
├── metadata.json              # last recorded execution state
├── summary.txt
├── convergence/                # residuals.csv and balances.csv
├── fields/                     # conservative cellwise VTU, if enabled
├── checkpoints/                # v2 accepted snapshots if enabled
└── performance/                # solver timing CSV if requested
```

The configured `fieldEvery` and `checkpointEvery` are accepted-step strides.
They do not change physical step targets or the steady observation schedule.
Transient `balances.csv` contains the cumulative four-equation conservation
ledger with the stage-weighted flux and geometric radial source, including
contributions before an exact restart. The steady balance CSV records the
last observed normalization and its observation iteration. Observation and
VTU/checkpoint filenames are separate from physical integration times.

- `Uniform` constructs a new conservative field from SI primitives.
- `Restart` uses the matching v2 solver and restores the accepted state and
  applicable histories. Transient exact continuation requires the original
  physical target and the accumulated balance ledger produced by this
  driver. Local steady restarts preserve terminal status. Future budgets
  such as local wall time, `stopAfter` and output strides can change without
  shortening a step or changing a convergence decision.
- `InitializeFrom` reads the accepted field from v1 or v2. The ordered mesh,
  gas and boundary definitions must match. A new scheme, time, counters
  and convergence criteria form a separate campaign.

Checkpoint framing and compatibility checks are delegated to the existing
[Euler checkpoint APIs](EulerContinuationCheckpoint.md). This entry point
sets its own physical-context identity to protect its time target and history
contract. Other pilots can continue using their existing exact restart APIs.
The archived fingerprint uses the same ordered mesh and boundary definitions
as the checkpoint representation. It is an informational FNV-1a identifier;
exact restart compares complete metadata. Build provenance is labelled with
its collection point at CMake configuration. It is not a runtime measurement
of the working tree or a guarantee about source changes after configuration.

## Code and extension points

- `src/input/OpenFOAMCaseReader.cpp` supplies reusable dictionary syntax and
  precise source locations. The mesh reader consumes the exact same captured
  bytes that the archive retains.
- `include/cfd/configuration/EulerCase.hpp` describes the owning resolved case.
  `src/configuration/EulerCase.cpp` maps keys to typed solver options, defines
  compatibility rules and generates read-only catalogue rows during resolution.
- `src/app/EulerCaseMain.cpp` prepares the domain, restores or constructs a
  solver and owns accepted-step scheduling, result status and publication.
  The numerical code receives the existing option types.
- `src/configuration/EulerCaseReport.cpp` produces the terminal and schema v1
  JSON views. `tools/reporting/euler_case.py` consumes only the archived schema.

To expose a new solver method after independent verification, add it to the
owning numerical enum and binding, then add a single typed choice and scope
check in the relevant configuration family. If it affects exact continuation,
update and qualify checkpoint compatibility in its owning module. To expose
an existing field, register the key, type, existing default and constraints
at its assignment in the resolver. Add a test proving the value reaches the
solver and the archived row. The terminal, JSON and HTML pick up registered
rows without a second parser or a second set of defaults. A future GUI can
use the catalogue and resolved schema. Qualify or version schema changes
before changing their meaning.

The `euler_case_workflow_*` CTest integration checks each prepare their own
temporary copies of the public cases. The core suite checks validation,
reporting, configuration identity, conservation, and steady and transient
workflows, including IRS and Scalar LU-SGS. Three suites exercise HLLE and
HLLC with HLLE fallback, SLAU2, and AUSM+-up. The C++ reference builds the
same public cases from independently assigned option structs and checks
bitwise conservative fields, exact diagnostics and balances. Paused then
resumed runs reproduce the uninterrupted checkpoints and VTU bytes.
CTest allows 25 seconds for each suite. The Python harness allows eight
seconds per command, including directly invoked reference checks.

```bash
ctest=.quality-tools/cmake-4.5.1/bin/ctest
timeout --kill-after=.5s 120s "$ctest" --test-dir .quality-tools/build/gcc-release \
  --output-on-failure -R '^(euler_case_workflow_.*|openfoam_case_reader|euler_checkpoint)$'
bash tools/check-format.sh
bash tools/quality.sh python
```

Use the same CTest filter in the configured `clang-sanitizers` build.
The pinned CI policy for static analysis is documented by `tools/quality.sh tidy`.

The new workflow covers perfect-gas Euler on axis-touching TRI/QUAD built-in
geometries. External RPA geometry remains in the historical application;
there is no automatic conversion of private RPA cases or MMS forcing data.
The HTML uses existing JSON and metadata. Curves, detailed spatial
post-processing and a graphical case editor remain separate future work.

## Interface references

The file roles follow the visible OpenFOAM case layout. The typed catalogue
is informed by the SU2 option template. The separate default/modified views
follow Fluent's Input Summary. The report sections and standalone validation
reflect the visible reporting and setup/run workflows of STAR-CCM+ and CFX.

- [OpenFOAM case file structure](https://doc.cfd.direct/openfoam/user-guide-v11/case-file-structure)
- [SU2 configuration template](https://github.com/su2code/SU2/blob/master/config_template.cfg)
- [Ansys Fluent summary reports](https://ansyshelp.ansys.com/public/views/secured/corp/v252/en/flu_ug/flu_ug_SummaryReport.html)
- [Siemens Simcenter simulation tree and monitors](https://blogs.sw.siemens.com/simcenter/simcenter-star-ccm-2306-released/)
- [Ansys CFX-Pre setup and Solver Manager](https://ansyshelp.ansys.com/public/views/secured/corp/v251/en/cfx_pre/pre_ins_solve.html)
