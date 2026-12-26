# Running compressible Euler and laminar Navier–Stokes cases

`cfd_compressible_case` reads a case directory, resolves its settings and
selects a solver before allocating numerical workspaces. Euler is the
default if `physics/equations` is absent. `cfd_euler_case` remains the
Euler-only command with its existing arguments, catalogue, file formats
and exit codes. The commands share the parser, run directory reservation,
field writers and report infrastructure.

## Build and inspect a case

Build the requested executable in a configured Release build. Use the
repository toolchain described in the [quality guide](QualityTooling.md)
and the normal CMake dependencies. From the repository root, with the
pinned tools installed and `build-release` already configured, use:

```bash
source tools/quality-versions.sh
quality_python_paths
"$cmake_dir/bin/cmake" --build build-release --target cfd_compressible_case cfd_euler_case
exe=build-release/cfd_compressible_case
"$exe" --help
"$exe" --list-options
"$exe" --list-options --json
"$exe" --case cases/navierStokesTubeTransient --dry-run --json
"$exe" --case cases/navierStokesTubeTransient --prepare --json
```

`--dry-run` checks dictionary syntax and model compatibility and reads the
explicit source boundary dictionary for an Euler import, if requested.
It does not build the mesh or open checkpoint payloads. `--prepare`
builds the mesh and operators, checks the boundary topology and stencils,
constructs or imports the field, and evaluates the initial residual and
the convective, diffusive and combined time-step estimates. The
`initialAssembly` JSON and terminal summary give values measured on that
field. `--prepare` takes no time step and supplies no long-time stability
guarantee. Either mode can archive configuration and summary with
`--archive NEW_DIR`. `--active` and `--modified` select terminal views of
the same input, default and derived values.

## Dictionaries

| File | Ownership |
| --- | --- |
| `constant/thermophysicalProperties` | Model selection, axisymmetric formulation, calorically perfect gas (`gamma` and `gasConstant`), and molecular transport for the laminar model |
| `system/meshDict` | Meridional geometry, cell topology and target size. `mesh/uniformTensor true` selects uniform tensor QUAD cells on a rectangle. |
| `constant/boundaryConditions` | Named convective closures. The laminar model also requires an explicit `viscous` block on each patch. |
| `system/fvSchemes` | Convective flux and reconstruction, with `viscous/wallNormalGradient` and `viscous/temperatureEvaluation` for the laminar model |
| `system/fvSolution` | Transient or Euler steady regime, integrator and step controls |
| `0/initialConditions` | Uniform primitive state for `Uniform`. It may be omitted for checkpoint-based starts. |
| `system/controlDict` | Initialization operation, checkpoint input, monitoring, export and checkpoint cadence, optional segment pause |

Choose the laminar model explicitly, with SI coefficients. Both
coefficients are required and either can be zero. Both zero is reserved
for the library's verification profile.

```text
physics
{
    equations NavierStokesLaminar;
    geometry Axisymmetric;
    gas CaloricallyPerfect;
    gamma 1.4;
    gasConstant 287;
}
transport
{
    model Constant;
    mu 0.002;
    k 0.05;
}
```

The geometry has patches `axis`, `wall`, `inlet` and `outlet`. The patch
names do not set their physical laws. An end can be a solid wall. For a
solid patch use convective `SlipWall` and viscous `NoSlip` with
`thermal Adiabatic` or `thermal Isothermal`. The latter requires an
absolute `temperature` in kelvins. The axis uses `Axis` in both blocks.
At an open patch the viscous `Inlet` pairs with
`TotalConditionsInlet` or `SupersonicInlet`, `Outlet` with
`PressureOutlet` or `SupersonicOutlet`, and `Farfield` with `Farfield`.
Open patches require `ProjectedOwner`. Geometry checks still apply,
including at corners. In particular different imposed wall temperatures
cannot meet at a seam or corner.

```text
wall
{
    type SlipWall;
    viscous { mechanical NoSlip; thermal Isothermal; temperature 300; }
}
```

| Option | Euler | Laminar Navier–Stokes |
| --- | --- | --- |
| Convective flux | Rusanov, HLLC, HLLE, SLAU2, AUSMPlusUp in their documented combinations | Rusanov |
| Convective reconstruction | Constant, Linear, AxisParity and compatible options | Constant |
| Time | ForwardEuler or SSP-RK2 for transient runs. Historical steady methods and convergence controls. | Global physical time with ForwardEuler or SSP-RK2, or explicit opt-in to [experimental sparse laminar stationarity](CompressibleSteadyAnnulus.md) |
| Geometry | Rectangle and documented Euler step cases | Axis-touching rectangles for physical time, or a closed axis-free tensor annulus in the experimental stationary regime |
| Wall-normal gradient | Not applicable | OneCell and PolynomialMoments on compatible uniform tensor QUAD. ProjectedOwner on compatible TRI/QUAD rectangles. |
| Viscous temperature evaluation | Not applicable | `PositiveTrace` (default), or experimental `ConstantTransport` with active constant molecular transport |
| Run verification status | See the [Euler reference](EulerCaseConfiguration.md) and model catalogue | Experimental, within the NS-7A/NS-6B compatibility and qualification scope |

The catalogue obtains its options and model-specific qualification from
the same registry as case validation. `Unsupported` means the option is
unavailable for the selected application/model. Methods such as
Venkatakrishnan and BoundaryAware remain available in scientific pilots
under their own contracts. A model or flux implemented in the library
can have a narrower application scope.

To select the experimental thermal evaluation, add
`temperatureEvaluation ConstantTransport;` to the existing `viscous`
block in `system/fvSchemes`, keeping its wall-gradient setting. For
example, the public transient tube uses:

```text
viscous
{
    wallNormalGradient PolynomialMoments;
    temperatureEvaluation ConstantTransport;
}
```

`PositiveTrace` requires strictly positive temperature at every evaluated
viscous face point. `ConstantTransport` only requires a finite trace
temperature at internal and insulated points, where the flux uses no
temperature value. Both policies retain admissible cell and trial means,
positive thermally active boundary states and the existing corrected
Fourier gradient. The experimental policy leaves the geometry, wall
laws, constitutive transport and step estimates unchanged. It addresses
the [documented trace rejection](CompressibleThermalReconstructionAdmissibility.md).
Monotonicity, general positivity, wall accuracy and variable transport
are outside this qualification.

## Execute and inspect

```bash
"$exe" --case cases/eulerTubeTransient --output output/my-euler-case
"$exe" --case cases/navierStokesTubeTransient --output output/my-laminar-tube
"$exe" --case cases/navierStokesTubeConduction --output output/my-laminar-conduction
```

The two transient laminar examples run on small tensor QUAD meshes. The first is a
closed tube with an axis, no-slip adiabatic walls, both transport
coefficients, SSP-RK2, and a final checkpoint. The second uses
ForwardEuler and conduction only. The gas starts at 300 K at rest and
the isothermal patches impose 300 K. This has the exact uniform
zero-heat-flux solution and exercises the thermal boundary path and energy
budget. The test workflow also imposes a common hotter wall temperature
and checks the sign of the transient heat transfer. This is a tube
equilibrium and boundary check. The stationary QUAD annulus is selected separately
with `SteadyImplicitSparse`. The two experimental cases use
`PolynomialMoments` on closed conduction and `ProjectedOwner` on the
pressure-driven annulus. The pressure case requires the exact named
port pair and the documented low-Mach data. A separate open-duct workflow uses known total conditions
at the inlet, static pressure at the outlet, and ProjectedOwner.

The paths printed as `Run directory` contain the resolved parameters,
input dictionaries, terminal summary, `metadata.json`, and requested
results. A run reserves a fresh `runs/run-*` directory. Without an explicit
output root, the default is `results/euler` for Euler and
`results/navier-stokes` for the laminar model, relative to the case. The
historical `latest` link is published only on successful steady
convergence. A laminar run leaves it untouched even under a shared
output root.

| Run status | Meaning |
| --- | --- |
| `VALIDATED`, `PREPARED` | Configuration-only archive, or successful preparation including the starting field |
| `COMPLETED` | The prescribed physical time was reached |
| `PAUSED` | The per-process accepted step cap was reached in a controlled pause |
| `STEP_LIMIT`, `REJECTION_LIMIT` | Lifetime accepted-step or rejected-attempt guard stopped advancement |
| `STEP_REJECTED` | The current physical step exhausted its recoverable attempts |
| `FAILED` | An assembly, I/O or other operation failed |

A preparation or command error exits with code 1. Completed or paused
runs return 0. An advance stopped by a numerical failure or lifetime
guard returns 2, with failure information in the run directory.
Numerical work files written before a failure are retained. The final NS
checkpoint, when enabled and successfully written, describes the
accepted state and its counters. Candidate or incomplete SSP-RK2 fields
are never published as accepted states.

## Checkpoints

The [checkpoint contract](CompressibleNavierStokesContinuationCheckpoint.md)
specifies the ordered mesh, gas, wall, transport and numerical
identities. Euler v1/v2 keep their historical format. Laminar
`PositiveTrace` reads and writes the historical NS v1 format.
`ConstantTransport` writes NS v2, which explicitly identifies the
selected policy. Both `viscous/temperatureEvaluation` and the derived
`checkpoint/format` appear in the resolved configuration. The run
metadata and HTML report also expose the effective policy and format.

For a reproducible controlled pause, copy the public case to a working
directory, run two accepted steps and use the resulting checkpoint for a
second invocation. These commands create their own case and output
directories. Run them from the repository root.

```bash
mkdir -p "$PWD/output"
work=$(mktemp -d "$PWD/output/navier-stokes-restart.XXXXXXXX")
cp -R cases/navierStokesTubeTransient "$work/case"
# Optional. Use the same evaluation for both invocations.
sed -i 's/viscous {/viscous { temperatureEvaluation ConstantTransport;/' "$work/case/system/fvSchemes"
sed -i 's/finalCheckpoint true;/finalCheckpoint true; stopAfter 2;/' "$work/case/system/controlDict"
"$exe" --case "$work/case" --output "$work/part1"
checkpoint=$(find "$work/part1/runs" -name final.chk -print -quit)
cat > "$work/case/system/controlDict" <<EOF_CONTROL
FoamFile { format ascii; class dictionary; object controlDict; }
initialization { type Restart; file "$checkpoint"; }
output { writeFields true; fieldEvery 2; finalCheckpoint true; }
EOF_CONTROL
"$exe" --case "$work/case" --prepare --json
"$exe" --case "$work/case" --output "$work/part2"
```

`stopAfter` caps accepted steps in the current process and requires
`finalCheckpoint true`. The original `finalTime` is retained. Changing
export or monitor cadence does not clip the step. The application uses
only the final time as a clipping target. A checkpoint made by a pilot
with a different horizon or intermediate clipping targets cannot be
exactly resumed here. Changing the thermal evaluation also fails
preparation on Restart. Restart preserves
the time and lifetime counts, including an exhausted guard. A forced
external process termination is not a controlled pause. Use a completed
periodic checkpoint if one is available.

### InitializeFrom

Importing opens a fresh time-zero run, with zero lifetime counters and new
initial inventories. The receiving mesh and thermodynamics must match.
NS-to-NS import allows a compatible change of numerical controls,
including the integrator and thermal evaluation, with identical physics.
A field saved with `ConstantTransport` can fail initialization with
`PositiveTrace` when the receiving viscous assembly rejects a trace.

```text
initialization
{
    type InitializeFrom;
    file "/absolute/path/to/accepted-ns.chk";
    sourceModel NavierStokesLaminar;
}
```

For an Euler v1/v2 input, explicitly select Euler and supply the
convective boundary dictionary of the source computation. Use the
archived original file when available. Choose target transport and
target convective/viscous closures in the receiving case. This allows
adding NoSlip to a former SlipWall without altering adjacent conservative
means. No interpolation or thermodynamic conversion is performed. The
receiving operator must also accept the reconstructed temperatures and
boundary traces.

```text
initialization
{
    type InitializeFrom;
    file "/absolute/path/to/accepted-euler.chk";
    sourceModel Euler;
    sourceBoundaryConditions "/absolute/path/to/source/constant/boundaryConditions";
}
```

For example, to generate an Euler v2 input on the exact tube mesh, make an
Euler copy of the documented tube, remove the transport block and
viscous scheme and patch blocks, set `equations Euler`, and run it with
`finalCheckpoint true`. The following commands show that conversion and
use the original archived convective dictionary.

```bash
mkdir -p "$PWD/output"
import_work=$(mktemp -d "$PWD/output/navier-stokes-import.XXXXXXXX")
cp -R cases/navierStokesTubeTransient "$import_work/euler"
cp -R cases/navierStokesTubeTransient "$import_work/laminar"
sed -i 's/equations NavierStokesLaminar/equations Euler/; /^transport /d' \
    "$import_work/euler/constant/thermophysicalProperties"
sed -i '/^viscous /d' "$import_work/euler/system/fvSchemes"
sed -i -E 's/ viscous \{[^}]*\}//' "$import_work/euler/constant/boundaryConditions"
"$exe" --case "$import_work/euler" --output "$import_work/euler-output"
euler_checkpoint=$(find "$import_work/euler-output/runs" -name final.chk -print -quit)
source_bc=$(dirname "$(dirname "$euler_checkpoint")")/configuration/input/constant/boundaryConditions
cat > "$import_work/laminar/system/controlDict" <<EOF_CONTROL
FoamFile { format ascii; class dictionary; object controlDict; }
initialization
{
    type InitializeFrom;
    file "$euler_checkpoint";
    sourceModel Euler;
    sourceBoundaryConditions "$source_bc";
}
output { writeFields true; fieldEvery 2; finalCheckpoint true; }
EOF_CONTROL
"$exe" --case "$import_work/laminar" --prepare --json
"$exe" --case "$import_work/laminar" --output "$import_work/ns-output"
```

NS-to-Euler field import is outside the application scope. A failed
Restart never changes to InitializeFrom. Neither operation transfers fields
across a reordered or different mesh.

## ParaView and offline HTML

Select the printed run directory. Open `solution.pvd` in ParaView for
physical-time playback, or `fields/final.vtu` for the last accepted
state. The PVD references existing VTU files relative to the run. Each
time represents an accepted state. Positive `fieldEvery` exports the
starting state and periodic accepted steps. A zero value exports only
the final field. Exported cell scalars are `rho`, `rhoUx`, `rhoUr`,
`rhoE`, `Ux`, `Ur`, `p` and `T`. The VTU visualizes the meridional
mesh and carries cell-mean-based fields.

The CSV in `convergence/residuals.csv` gives integrated residual norms,
step estimates, rejection counts and accepted-stage aggregate viscous
boundary traction, work and heat rates. An unbounded diffusive estimate
has an empty CSV entry or a null JSON value. The radial hoop integral and
global ledger remain integrated quantities. The app does not project
wall, face or hoop diagnostics onto cell scalars. See
`convergence/balances.csv` for rates integrated over the accepted
trajectory and inventory closure.

To create the standalone HTML from the same configuration and run
metadata, supply the run directory and a new output file. Results links
remain relative to the report location.

```bash
run=$(find output/my-laminar-tube/runs -mindepth 1 -maxdepth 1 -type d -print -quit)
"$cad_dir/python" tools/reporting/euler_case.py report "$run" "$run/report.html"
paraview "$run/solution.pvd"
```

The case workflows exercised both public examples, open boundaries,
Euler v1/v2 and same-model imports, forward and restarted solutions, a
recovered thermal rejection, guard exits and malformed or incompatible
start states. The app preserves the limits of the existing numerical
formulation. Some admissible mean fields produce nonpositive thermal
traces, and preparation then fails. User-visible availability is not a
claim of higher-order, general geometric or industrial-flow validation.

## Short-run cost

Seven isolated Release runs on the 32-cell tube were used to distinguish
application work from the numerical kernels. The two paths finished with
identical checkpoints. The ranges indicate dispersion across the seven
runs on the local workstation. The executable timings include startup,
while the phase timings come from the process itself.

| Operation | Median (ms) | Min–max (ms) |
| --- | ---: | ---: |
| Historical Euler entry, full short run | 45.63 | 39.57–51.48 |
| Common entry on the same Euler case | 42.91 | 39.78–49.25 |
| Direct NS example, complete process | 30.55 | 28.26–37.46 |
| NS application, complete process including exports | 33.72 | 32.05–38.27 |
| NS read dictionaries and parse syntax | 0.107 | 0.096–0.125 |
| NS resolve parameters and validate semantics | 0.151 | 0.141–0.202 |
| NS build mesh, bind and describe geometry | 0.208 | 0.192–0.268 |
| NS construct solver and prepare the initial step estimate | 0.190 | Measured phases reported separately in the archive |
| NS time-step calls, including candidate assemblies | 3.059 | 2.988–3.115 |
| Direct NS time-step calls | 3.040 | 3.015–3.179 |
| NS checkpoint writes | 0.267 | 0.255–0.325 |
| NS field and collection exports | 2.414 | 2.342–2.532 |
| Configuration archive and terminal-summary file | 0.696 | 0.680–0.729 |
| Standalone report generation, including Python startup | 37.94 | 35.52–44.50 |

Assembly counters overlap with other phases. For example, the NS
application spent a median of 2.830 ms in the engine's assembly timer
and 1.711 ms in the nested viscous assembly timer on this tube.
In a Restart or InitializeFrom operation the setup phase also includes
checkpoint I/O and the first assembly performed by the reader. The
process-level Euler ranges overlap, as do the direct and application
NS stepping ranges. These short measurements cannot resolve a numerical
performance difference at that level.
