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
