# Experimental laminar pressure-driven annulus

This is a numerical verification against the low-speed limit for a
specific off-axis witness. It covers the central velocity profile,
through-flow and signed wall shear with significant grid dependence.
The [conduction mode](CompressibleSteadyAnnulus.md) retains its own
boundary and mass constraints.

## Application selection

Use the [bundled dictionary](../cases/navierStokesAnnularSteadyShear)
on an opt-in experimental path. The default mesh is 40×8. For the most
accurate tested settings copy the case to a fresh directory, set
`mesh/axialCells 80` and `mesh/radialCells 16`, and select
`stationary/residualTolerance 1e-10`. The normal comparison uses
`1e-9` and 80 accepted updates at most.

```sh
build=build-release
exe="$build/cfd_compressible_case"
case=cases/navierStokesAnnularSteadyShear
"$exe" --case "$case" --prepare --json
"$exe" --case "$case" --output "$(mktemp -d output/shear.XXXXXXXX)"
```

This is a demonstration of pressure-driven flow. The application bounds
this mode to the physical data, uniform subsonic seed and geometry described
below and to 40×8, 60×12 or 80×16 cells. The conductivity and viscosity
are constant. The same laminar `SteadyImplicitSparse` selection uses
`ProjectedOwner` for all viscous patches of this case, as required by
the existing open-boundary operator. In `constant/boundaryConditions`:

- `left` uses `TotalConditionsInlet` along +x and viscous `Inlet`.
- `right` uses `PressureOutlet` and viscous `Outlet`.
- `innerWall` and `outerWall` use `SlipWall` for Euler pressure fluxes
  and stationary isothermal `NoSlip` for the viscous part.
- Each port must remain subsonic with compatible flow direction.
  Supersonic extrapolation, backflow, incompatible viscous pairings,
  imported starts, restarts and checkpoint writing are outside this mode.
  The two pressure levels set the driving force. No user source is added.

The final outputs refer to accepted stationary iterations. There is no
physical-time axis. `convergence/residuals.csv` reports absolute relative
mass change from the starting guess. A change in the mass stored in the
domain is expected. The conservation check uses signed port rates and
the volume integral of the residual. `convergence/boundary-fluxes.csv`
stores one integrated row per outward boundary face. The four transport
columns are the actual Euler mass, axial and radial momentum and energy
integrals. The remaining dimensional columns are the two viscous force
components on the fluid (N), viscous work and outward heat (W).
`wall-heat.csv` also includes the two port groups. The wall traction
on each face is obtained by dividing the force by its area of revolution.
The closed example retains its original heat file and mass-drift gate.

The complete CLI replay compares the state, every normalized rate, stop
status, iteration count and each component of the signed face ledger.
Use the archive generated below to compare the three authorized grids
and the tighter stopping run, keeping the replay outside the case inputs.

```bash
python3 -B tests/app/SteadyAnnulusShearCaseTests.py "$exe" \
  "$build/cfd_steady_viscous_pilot" "$case" "$study/app-replay" "$study"
```

## Independent limit and protocol

Consider a stationary, concentric, source-free annulus with length
L = 2.4 m and radii a = 0.65 m and b = 1.45 m. The axial total inlet
imposes 3.018 Pa and 3 K in the positive x direction, and the static
outlet imposes 3 Pa. Both radial walls are stationary no-slip at 3 K.
Use a perfect gas with gamma 1.5 and R = 1 J/(kg K), constant dynamic
viscosity 0.45 Pa s and conductivity 3 W/(m K). The uniform seed
has density 1.003 kg/m³, pressure 3.009 Pa, axial velocity 0.0009 m/s
and zero radial velocity.

Let G = (P0 - p_out)/L and C = (b²-a²)/log(b/a). In the fully developed
incompressible limit the stationary axial momentum equation is
`mu (r u')' / r = -G`. Twice integrating and imposing no slip gives

```text
u(r) = G/(4 mu) [b² - r² - C log(b/r)]
Q = pi G/(8 mu) [b⁴ - a⁴ - (b²-a²) C]
tau_inner = -mu u'(a)     tau_outer = +mu u'(b)
2 pi L (a tau_inner + b tau_outer) = -pi (b²-a²) G L.
```

The Python analysis checks the force identity and integrates `r u(r)`
analytically in each ring. It compares the axial velocity decoded from
the conservative means to these revolved cell averages. The reference
volume flow is 0.00474065 m³/s. Outlet density at 3 K is 1 kg/m³. The
reference tractions **on the fluid** are −0.00360248 and −0.00272992 Pa.
The profile norm uses area-weighted relative L2 of the axial mean in the
middle third. Each wall stress is the integrated axial viscous force
divided by the corresponding physical area of that same interval.

This limit neglects gas expansion, dissipation and entrance effects.
On 80×16, maximum Mach is 0.000623, the density range relative to the
minimum is 0.568%, peak relative temperature change is below 0.001% and
maximum dynamic head is below 0.005% of the imposed drop. The profile
variation across the central third is below 0.09% of the analytical bulk
speed in area RMS. The fitted central pressure slope is 99.30% of G.
Replacing G in the profile comparison by that measured slope changes the
fine-grid error from 8.95% to 8.31%. The main comparison always uses G.
The Reynolds number based on the 1.6 m hydraulic diameter is about 0.0032.
These controls bound the observed differences from the limiting model.
They do not supply a rigorous finite-length compressible error bound.

## Interpretation of the comparison

At the tight stopping threshold the ledger gives opposing signed loads
of −0.003567 Pa and −0.002716 Pa in the central zone. The inlet and
outlet transport about 0.004770 kg/s. A separate volume-flow estimate
from conservative cell means is 0.004340 m³/s, 8.46% below the reference.
The fully developed limit neglects both density change and the conversion
between stagnation and static pressure. The measured decrease of core
pressure relative to the imposed gradient, the low Mach number, the
density span and the temperature change above quantify those differences.
The fine-grid solution discrepancy exceeds the sensitivity to the
nonlinear threshold. A more precise flow-rate claim would have to
reduce the measured artificial mass transfer and radial momentum
dissipation or cover finer meshes.

## Resolution and conservation

The accuracy targets were set before the first solve. The finest-grid
relative error limit was 15% for either flow indicator, the profile and
each wall stress. Constant Rusanov contributes a radial momentum diffusion
of order rho times sound speed times radial spacing divided by two,
about 12% of molecular viscosity at 16 layers. The target permits this
first-order error while requiring a measurable, correctly signed shear.
The protocol required decreasing errors and low-speed, developed-flow
checks. The extra 60×12 witness isolates the reversal seen from 4 to 8
radial layers. The initial coarse-to-fine decrease criterion fails for
the cell section flux when using 20×4 as the baseline. This grid is
excluded from the usable range.

| Axial × radial | Numerical mass flow error | Section mass error | Velocity L2 error | Inner shear error | Outer shear error | Diffusive mass fraction |
|---|---:|---:|---:|---:|---:|---:|
| 20×4 | 31.01% | 2.82% | 12.45% | 8.55% | 1.65% | 25.81% |
| 40×8 | 6.91% | 10.49% | 12.73% | 2.94% | 1.07% | 16.27% |
| 60×12 | 2.14% | 9.55% | 10.69% | 1.55% | 0.71% | 11.44% |
| 80×16 | 0.61% | 8.19% | 8.95% | 1.00% | 0.52% | 8.74% |

The orders for 4→8, 8→12 and 12→16 layers are respectively
−0.03, 0.43 and 0.62 for velocity, 1.54, 1.57 and 1.54 for inner
traction, and 0.63, 1.01 and 1.07 for outer traction. The section
mass orders are −1.90, 0.23 and 0.53. The corresponding numerical mass
orders 2.17, 2.89 and 4.37 reflect cancellation. The first mesh gives
a deceptively accurate integral for the cell profile despite a large
shape error. The three finer levels improve for all five quantities.

At every internal axial cut the analysis reconstructs the physical and
diffusive parts of the mass flux from the accepted states. Using the
Rusanov spectral radius, it sums `(rho u)_avg - lambda [rho]/2` times
the exact area of revolution. The sum agrees with the outlet flux within
one part per million of the reference. On 80×16 the physical mass flow
in the central third is 0.004353 kg/s and the average diffusive term is
0.000417 kg/s. The discrete outlet mass flow is 0.004770 kg/s. Its small
error results from cancellation. Use the profiles and physical sections
when judging accuracy.

The independent outward ledger uses Euler transport minus viscous
traction for momentum, and Euler transport minus work plus outward
Fourier heat for energy. The radial balance also includes the pressure
source and the viscous hoop term. The wall traction opposes the pressure
force on both walls. The tighter 80×16 run has maximum rate 7.40e-11
after 18 updates compared with 9.71e-10 after 16. Each monitored error
changes by less than 0.1% relative. Absolute signed imbalances in the
tight run are below 9e-11 kg/s, 4e-13 N axially, 1.3e-12 N radially and
5.3e-10 W. Each independent boundary ledger matches the integrated cell
rates to 2e-13 in its units. The energy ledger includes heat through
the inlet and both walls. Relative mass change from initialization is
about 2.35e-5. A fixed initial-mass gauge would solve the wrong system.

## Discrete controls and reproduction

The implicit solve retains every continuity equation with pressure ports.
Closed conduction keeps its original volume constraint. Characteristic
traces are refreshed for every residual, including every colored
perturbation, and consumed at the matching viscous quadrature points.
The existing projected-owner wall closure reads the affine owner fit.
The constant Euler trace reads only the owner. The sparse stencil already
covers both. The 4×4 control compares all 4,096 entries with single-column
central differences, including all wall and port corners. It observes
zero missing entries and zero shared discrepancy. The independent shifted
linear defect is below 6e-16. Outlet backflow is rejected transactionally
and the next valid attempt succeeds. The test also checks stagnation data,
exit pressure, flux signs and all four physical outward flux components.

Build Release with BUILD_VERIFICATION enabled. Use a fresh directory.
The pilot writes cell values and normalized rates to stdout and the
outward face ledger, hoop and pressure integrals to stderr.

```bash
set -eu
mkdir -p "$study/validation"
"$build/cfd_steady_viscous_pilot" shear-controls
for job in base4 base8 middle12 base16 tight16; do
    n=${job//[!0-9]/}
    mode=base
    if [[ "$job" == tight16 ]]; then mode=tight; fi
    timeout 60 "$build/cfd_steady_viscous_pilot" pressure-annulus "$n" "$mode" \
        > "$study/validation/$job.csv" 2> "$study/validation/$job.log"
done
python3 verification/compressible/analyze_steady_shear.py "$study"
```

The [local evidence](../$a/README.md)
contains the predeclared protocol, the additional mesh rationale,
all accepted fields and rates, wall tractions, section profiles, signed
balances, commands and tool logs.
