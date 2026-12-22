# Experimental sparse laminar stationarity

`cfd_compressible_case` exposes the shared NS-10 solver through an explicit
laminar `SteadyImplicitSparse` regime. The regular annulus is strictly off
axis. The established Euler and physical-time Navier–Stokes paths keep
their mesh, stepping and checkpoint contracts.

## Reproducible case

```sh
<build>/cfd_compressible_case --case cases/navierStokesAnnularSteadyConduction --prepare --json
<build>/cfd_compressible_case --case cases/navierStokesAnnularSteadyConduction --output <results>
```

In `constant/thermophysicalProperties` select `NavierStokesLaminar`,
a calorically perfect gas and positive constant `mu` and `k`. In
`system/fvSolution` select

```text
solver { regime SteadyImplicitSparse; }
stationary { residualTolerance 1e-10; maximumIterations 80; }
```

- In `system/meshDict` select `geometry/type annulus`, specify
  `length`, `innerRadius` and `outerRadius` in metres with
  `0 < innerRadius < outerRadius`, and choose `mesh/cellType quadrilateral`.
  The tensor grid uses `mesh/axialCells` and `mesh/radialCells`, at least
  three each, with at most 1,296 cells in total.
- The four patches are `innerWall`, `outerWall`, `left` and `right`.
  They require `SlipWall` convection and viscous `NoSlip`.
  The radial walls prescribe positive isothermal temperatures. The
  axial ends are adiabatic.
- The convection is constant-state Rusanov. The viscous operator uses
  affine fitted physical gradients, `PolynomialMoments` wall derivatives
  and `PositiveTrace` temperature admissibility.
- Initialization uses a uniform state at rest. The application adds no
  manufactured source. In `system/controlDict`, both checkpoint output
  options must be disabled and both `Restart` and `InitializeFrom` are
  refused for this mode. A VTU is a visualization export.

The shared solver retains the original full volume-normalized residual,
three-accepted-update Jacobian reuse, equal-shift factor reuse, global
pseudo-time growth and backtracking. The stop tolerance applies to the
maximum absolute rate over cells and conservative components in case units.
The numerical iteration limit is at most 80. The application also accepts
`output/stopAfter` as a shorter cap on accepted iterations. Reaching either
cap before convergence returns `ITERATION_LIMIT` with exit code 2.
This result contains the last accepted field. The initial and final
rates are sampled as well as requested intermediate observations.

`metadata.json` reports `physicalTime: null` and
`progressAxis: AcceptedStationaryIteration`. The usual field writer
exports `fields/final.vtu` with conservative and primitive values.
The `convergence` directory contains the residual history, per-cell
final volume rates, signed integrated balance and per-patch outward
heat rates. Only a converged run becomes `latest`. Exact checkpoint
continuation and checkpoint-based initialization are unavailable for this mode.

## Independent conduction check

The example selects an 8×8 annulus over `x in [0,1.2] m` and
`r in [0.65,1.45] m`, with `gamma = 1.5`, `R = 1`,
`mu = 0.25 Pa s` and `k = 5 W/(m K)`. It starts at rest with
`rho = 1 kg/m³` and `p = 3.02 Pa`. The radial temperatures are
`T_i = 3 K` and `T_o = 3.06 K`. The initial uniform temperature differs
from the stationary conduction field

```text
T(r) = T_i + (T_o - T_i) log(r/r_i) / log(r_o/r_i).
```

At rest, pressure in the analytical field is constant. The reference
temperature decoded from the conservative cell means is
`1 / <1/T>_V` with the revolved-volume weight. The reference outward
heat rates are `+2π L k (T_o-T_i)/log(r_o/r_i)` at the inner wall and its
negative at the outer wall. The test integrates `r/T` with independently
refined Simpson quadrature and checks both signs, closed heat balance,
zero adiabatic heat, and the maximum parasitic Mach number.

The application and physical pilot agree exactly on the conservative
cell values, per-cell residuals, iteration counts and status at
convergence and at the two-accepted-iteration cap. The converged run
takes 11 updates with maximum rate `7.41e-11`. The temperature RMS
error is `0.164%` of the imposed radial temperature difference.
Wall heat rates are about `+2.967 W` and `-2.967 W`, versus the
analytical `±2.819 W`. Maximum Mach is `1.26e-3`. The observed
motion and heat discrepancy belong to the coarse discrete coupled
scheme. The proof covers this conduction-dominated case. It does not
establish accuracy or robustness for convective flow, open boundaries,
near-axis cells, variable transport or other wall closures.

The [manufactured sparse NS-10 reference](CompressibleSteadyViscousSparse.md)
retains its own forcing and qualifies the extracted arithmetic. The
[local archive](../output/verification/ns10-steady-case.2U2F3oHb/README.md)
contains the predeclared gates, comparisons, exact commands and validation.

## Physical accuracy under refinement

The original 8×8 output field, final residual, wall heat rates, balance
and metadata were reproduced byte for byte. The refinement doubles both
cell counts on the unchanged geometry with unchanged physics. All
three runs meet the maximum volume-rate tolerance of `1e-10`. The RMS
uses revolved cell volumes and temperatures decoded from the projected
conservative means. Wall errors measure the magnitude error against the
signed reference on each wall. The net outward heat rate is computed
separately. Adiabatic end fluxes are zero.

| QUAD grid | RMS T (K) | Inner heat (W) | Outer heat (W) | Inner error | Outer error | Net heat (W) | Max Mach |
|---|---:|---:|---:|---:|---:|---:|---:|
| 8×8 | 9.828e-5 | +2.96693031 | −2.96693031 | 5.241% | 5.241% | −2.406e-12 | 1.264e-3 |
| 16×16 | 3.459e-5 | +2.89932025 | −2.89932025 | 2.843% | 2.843% | −3.668e-13 | 7.461e-4 |
| 32×32 | 1.249e-5 | +2.86110510 | −2.86110510 | 1.488% | 1.488% | +4.938e-13 | 4.025e-4 |

Observed orders over the two refinements are 1.51 and 1.47 for the
temperature RMS, 0.88 and 0.93 for either wall heat error, and 0.76 and
0.89 for maximum Mach. These are measurements on this family.

On 32×32 the maximum volume rate falls from `5.44e-11` to `1.32e-11`
when the tolerance is tightened to `2e-11`. Each accuracy indicator
changes by less than `1e-8` relative. The attempt at `1e-12` reports
`FAILED` after 21 acceptances and 26 rejected trials because no
admissible decreasing candidate was found. Its last accepted result
gives the same physical conclusion. These results establish insensitivity
to the stopping threshold over the achieved range, with a practical
limit on additional residual reduction in this fine-grid run.

### Residual on the analytical state

The projection keeps both momenta zero and energy density constant at
`p/(gamma-1)`. The density is `p/R <1/T>_V`, with pressure chosen to
match the total mass of the uniform initial field. The independent
radial integral of `r/T` is evaluated with composite Simpson quadrature
at 64 and 128 intervals per radial layer. Their inverse-temperature
means agree within `1e-13 K^-1`. The pilot assembles the shared total
residual and separately samples the Euler contribution on these means.
An isothermal uniform state with matching wall temperatures isolates
the radial pressure and geometric-source balance. It gives zero mass,
energy and wall heat rates, with maximum radial-momentum volume rates
of `7.39e-15`, `1.72e-14` and `3.66e-14` on the three grids.

The maximum mass rate on the logarithmic state is `0.0381`, `0.0396`
and `0.0404 kg/(m³ s)`. An independent face-by-face calculation recovers
this residual from the Rusanov mass diffusion `-a (rho_R-rho_L)/2`.
The wall mass flux is zero. In the first radial layer, the internal face
flux is proportional to the layer width and division by the cell volume
can leave a finite maximum rate as the width shrinks. Moving off the
projected rest state supplies a radial velocity that balances the
internal mass diffusion in the discrete solution. The Mach of that
solution decreases on these grids.

On the projected rest field the directly sampled wall heat errors are
at most 0.235%, 0.077% and 0.032% on the three grids, much smaller than
the errors on the converged coupled solution. The energy-rate maximum
on the rest field also decreases, from `2.08e-2` to `9.81e-3 W/m³`,
with zero Euler energy contribution. The heat-rate discrepancy on the
converged solution therefore involves the shift of the coupled field.
The comparison isolates the mass diffusion and quantifies the wall
closure error on the analytical state. It does not apportion all parts
of the energy discrepancy on the coupled state. There is no observed
plateau in the solution indicators and no operator change was made.

### Shear qualification boundary

The qualified configuration remains this closed conduction regime.
The current `NoSlipWall` supplies zero wall velocity. Axial annular
Couette flow requires a moving wall and axial periodicity or a compatible
fully developed end condition. Pressure-driven annular Poiseuille flow
requires open axial boundaries. The application rejects both a nonzero
wall velocity entry and a pressure outlet before creating a result.
The sparse graph and its global mass constraint assume closed walls.
Qualifying either candidate requires new boundary work. This study
leaves the user configuration and checkpoint contracts unchanged.

The [refinement archive](../output/verification/ns10-annulus-physics.loWzT9ex/README.md)
records the two stopping controls, per-cell residuals, raw runs, shear
refusals and commands for reproducing the physical comparisons.
