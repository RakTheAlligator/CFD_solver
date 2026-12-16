# Boundary-aware limiter bounds at Euler walls and corners

**Decision C.** Retain both wall enrichments in the verification
pilots. Reflected means improve radial accuracy globally in the smooth
tests, and the zero wall value sometimes gives the smaller local defect.
Neither provides a consistent improvement across corner types and wall
impact observables. The results leave scope for a later study of convective
limiting and allow laminar Navier–Stokes work to proceed independently.

The reference is commit `cec0189` plus the uncommitted phase 1
BoundaryAware development. This phase adds verification pilots,
an independent radial reference and this report. The phase 1 limiter
implementation, reconstruction, positivity, fluxes and boundary closures
are used as supplied.
[Phase 1 results](EulerBoundaryAwareLimiterBounds.md)
· [Numerical architecture](NumericalArchitecture.md)

## Experimental controls

| Case | Reconstruction and envelope |
| --- | --- |
| A | Unlimited AxisParity |
| B | AxisParity and Nishikawa R3 with Vertex |
| C | B plus the zero normal-momentum wall value |
| D | B plus the reflected normal-momentum mean |
| E | AxisParity and R3 using exact analytic extrema on a local rectangle, for verification |

In C and D, only the axial momentum at an aligned axial SlipWall
and the reduced radial momentum at a positive-radius outer cylindrical
SlipWall can enlarge the Vertex envelope. An axis or open boundary
adds no sample. B, C and D use the same scalar function, quadrature,
component-wise scaling and regularization. E calls the shipped scalar
function independently at each control point. As a cross-check, that
evaluator recovers the B–D factors from their measured envelopes to
within the `3e−11` test threshold. The production limiter uses the
minimum factors over face and source points. E uses the dimensional
unit scales and the same `K` as B–D.
[Corner pilot](../verification/compressible/EulerBoundaryCornerQualification.cpp)
· [Analytical reference](../verification/compressible/support/EulerBoundaryCornerReference.hpp)

The tube has `0 ≤ x,r ≤ 1`, SlipWall at `x=0` and `r=1`,
an axis at `r=0` and Farfield at `x=1`. Its analytical conservative
field, with `s=r²`, is

```text
rho = 1 + 0.13 x + 0.09 s
mx  = 0.32 x
mr  = 0.23 r (1 - s)(1 + 0.2 x)
E   = 2.8 + 0.21 x + 0.07 s
```

A separate paired slice uses a Transmissive right end to satisfy the
MeanVariance geometry check. The Farfield input is the analytical
primitive state at the revolved face centroid. This is the data for
the native closure. The independent physical rate is integrated across
the whole face. The difference can therefore include boundary sampling
as well as trace and flux errors.

The manufactured source, integrated independently with quadrature, is
`2π [r(∂x F_x + ∂r F_r) + F_r − p e_mr]` with measure `dx dr`.
Here `F_x` and `F_r` are physical Euler fluxes and `e_mr` is the radial
momentum component. Cell means use `dV = 2πr dx dr`, face fluxes use
`dS = 2πr ds`, and the numerical separation compares the geometric
source to the integral of `2πp dx dr`. The independent integral of
forcing and geometry minus outward flux closes within `3e−14` per
cell on the fixtures. The numerical residual trace independently
closes its corresponding error decomposition within `4e−14` per cell.

For E, the rectangle is the bounding box of the physical cell enlarged
by `1/N` on all sides and clipped to the physical domain. It contains
the real neighboring cell boxes on these meshes and the controlled
points. The exact ranges follow from monotonicity of `rho`, `mx`,
`E` and `Q=mr/r` in the rectangle coordinates. `Q` is increasing in
`x` and decreasing in `r²`. Its anchor `<mr>_V/<r>_V` is an
average of `Q` under the positive measure `r dV`. Extremum information
in E comes solely from the analytical test and is used only in the
frozen diagnostics. A reconstructed value can still leave the physical
field's exact range if the fit itself overshoots it.

## Independent effects of the fit, envelope and R3

The field gives an exact AxialParity polynomial for `rho`, `mx`
and `E`. Its bilinear term in `Q(x,r²)` exposes a separate raw
fit error. At QUAD N=16 the raw global radial trace RMS is
`3.06e−5`. It changes to `4.71e−3` with Vertex, `8.43e−4`
with the wall point, `3.33e−5` with the reflected mean and
`8.42e−4` with exact extrema. These norms take the maximum absolute
point error per cell before volume weighting. The records include the
four conservative components and the recovered `p`, `u_x` and `u_r`,
before limiting, before contraction and after contraction. Pointwise
records in the N=8 corner cells include the signed increments, endpoints,
anchors, ratios and intermediate traces.

The exact rectangle removes uncertainty about the physical extrema on
that domain. At an axial wall on QUAD with `mx=0.32x` the centroid
is at `h/2`. At an exact wall point the negative requested variation
is `0.32h/2` and the available variation to the analytical lower
endpoint is the same. Therefore `y=1` and unregularized R3 scales
this exact slope by `5/6`. The test asserts this directly. Along
the QUAD axis–wall band at N=16 under E, three of six axial flux
samples and two of four source samples lie in `1 ≤ y < 2` with
zero in `y < 1`. All 1568 corresponding interior flux points and
784 source points saturate. At K=0.5 the E axial trace RMS in the
axis–wall band is `1.33e−3` compared with roundoff for A.
The positive regularization raises `φ` below saturation. At fixed
`y=1` with increment proportional to `h`, its cubic contribution
is `O(h⁴)` and the limiting coefficient tends to `5/6`.
The remaining loss follows from the saturation requirement even for
exactly sufficient physical bounds. This result is consistent with the
geometric distinction between edge-midpoint increments and a
cell-centered fit sampled at face and source points.
[Nishikawa, Eqs. 3.11 and 5.5](https://www.researchgate.net/publication/357557100_New_Unstructured-Grid_Limiter_Functions)
· [Berger, Aftosmis and Murman, linearity preservation](https://ntrs.nasa.gov/citations/20040086828)

At the cylindrical/open QUAD corner, E reduces the density trace RMS
from `4.29e−3` with Vertex to `4.48e−4`. Its remaining slope error
is visible in `rho` and `E` even though both are exactly represented
by the raw basis. There are also a few `y<1` samples for other
components. For the radial polynomial, these can include a fit
overshoot. Ratios immediately around one for affine fields are subject
to rounding. In the actual wall policies the density and energy
intervals are the original Vertex intervals. Improvements to a
normal momentum trace can change velocities and pressure through the EOS.

## Field constraints and composition

At a stationary axial impermeable wall the physical restriction is
`u_x=0` at the wall. It gives the zero normal momentum sample.
The tangential radial velocity and momentum may vary along or across
the wall, as may density, energy and pressure. An odd reflected axial
momentum and even reflected values of the other components describe a
possible exterior extension. The axial reflection preserves the physical
measure, so under that hypothesis the even averages are duplicates and
the odd mean changes sign. Smooth even extension also requires a zero
normal derivative of the extended component. SlipWall followed by
evaluation of the Euler wall flux supplies no such constraint.
For example the manufactured forced state has nonzero density and
pressure derivatives at both walls while satisfying impermeability.

The local tests preserve constants, and the unlimited fit recovers the
fields affine in their parity coordinates to `4.92e−16` at the
control points. Each of B, C and D introduces the same first-band
density error of `8.16e−4`. The quadratic density example places a
physical extremum at `x=0.06`. Its first-band error is `2.0833e−3`
before limiting and `2.0828e−3` for all three envelopes. In that case
the basis error dominates the density metric. The largest independently
integrated mean error for these tests is `5.69e−17`.

At the axis, density, axial momentum, energy, pressure and axial velocity
are even. Radial momentum and velocity are odd, with zero trace.
The fit of `Q` uses weighted moments and the physical trace is
`rQ`. Control points used in the ratio diagnostic have positive
radius and the test checks the actual zero-radius trace separately.
An axis reflection introduces no new `r²` extent for the polynomial.
Around a positive-radius cylinder, radial reflection changes the
physical volume weights. As a counterexample, take an even point
extension `q(r')=(2-r')²` of `q(r)=r²` across `R=1`.
The volume mean on the interior strip `[0.75,1]` is `25/32`.
On its reflected strip it is `659/864`. Independent integration
recovers both. Thus a reflected even point value alone cannot
justify copying its average. The weighted odd sample in D is exact
for its stated constant reduced-momentum interior hypothesis.
[Axis parity](AxisymmetricEulerAxisParity.md)
· [Reflected cylindrical moments](EulerBoundaryAwareLimiterBounds.md)

In a cell touching both aligned walls the two normal reflection maps
act on different momentum coordinates. Their endpoint updates commute
as component-wise minima and maxima. Axial and radial point reflections
also commute geometrically on these perpendicular planes, but the
cylindrical mean still needs the proper revolved weights. The prototype
supplies no additional diagonal sample and does not apply an open
physical closure recursively. The existing axis-corner support is
retained. A local stress observation from phase 1 demonstrates another
compatibility limit. Mean-centered conservative contraction can
alter a wall-normal trace while repairing pressure at control points.
An admissible wall-compatible reference is a separate constraint.
Imposing homogeneous fits at two parallel axial planes with a
nonzero mean is already infeasible for an affine axial momentum.
[Axis corner](AxisymmetricEulerAxisCorner.md)
· [Conservative positivity](EulerConservativePositivity.md)
· [Wall compatibility and rank](EulerBoundaryCompatibleReconstruction.md)

## Corner defect ledger and transient MMS

Each signed contribution is evaluated using the native face and
geometric source ledger minus its independently integrated reference.
Interior face fluxes have their owner and neighbor signs. Wall and
open flux contributions use the owner sign, and the radial pressure
source is positive in the residual. Norms apply after this signed
decomposition and volume normalization. The regional bands have
centroid distance at most one parent-cell width from the indicated
boundary or from the hybrid interface.

Global radial residual RMS from N=8 to N=16 is `8.25e−2 → 6.68e−2`
for B and `4.31e−3 → 3.39e−3` for D on QUAD. On TRI it is
`7.55e−2 → 6.34e−2` for B and `3.12e−2 → 2.53e−2` for D.
The corresponding hybrid values are `7.55e−2 → 6.30e−2` and
`1.92e−2 → 1.61e−2`.

| N=16 region and mesh | Radial rate RMS A | B | C | D | E |
| --- | ---: | ---: | ---: | ---: | ---: |
| QUAD interior | 7.02e−8 | 4.63e−2 | 8.33e−3 | 1.12e−3 | 8.08e−3 |
| QUAD first band | 2.00e−5 | 1.10e−1 | 1.87e−2 | 6.71e−3 | 1.94e−2 |
| QUAD axis–wall | 1.95e−7 | 9.36e−5 | 3.59e−4 | 4.61e−4 | 2.23e−5 |
| TRI axis–wall | 2.84e−6 | 1.34e−2 | 1.44e−2 | 1.46e−2 | 2.41e−3 |
| QUAD cylinder–wall | 1.07e−6 | 1.28e−1 | 1.89e−2 | 4.31e−3 | 2.33e−2 |
| TRI cylinder–wall | 1.05e−3 | 1.90e−1 | 3.65e−2 | 3.60e−2 | 3.53e−2 |
| QUAD cylinder–open | 7.90e−5 | 1.37e−1 | 9.08e−4 | 2.76e−2 | 2.54e−2 |
| TRI cylinder–open | 7.49e−4 | 1.00e−1 | 7.56e−2 | 9.45e−2 | 2.09e−2 |
| Hybrid interface band | 1.95e−4 | 4.25e−2 | 1.65e−2 | 1.76e−2 | 9.83e−3 |

At the QUAD cylinder–open corner with C, the RMS of the individual
internal and cylindrical contributions is about `0.0303` and
`0.0323` respectively. The much smaller total, `9.08e−4`,
comes from cancellation. In the N=8 cell 63 the two signed integrated
radial terms are `+2.244e−3` and `−3.121e−3`. With D they are
`+6.062e−4` and `+1.171e−3`, so the terms add despite reduced
individual magnitudes. The N=16 QUAD axis–wall degradation is
also a change in cancellation. C and D lower the axial trace error,
while their radial internal contribution grows and the source correction
shrinks. At the TRI cylinder–wall, D reduces the cylindrical term
from `0.2272` to `0.00679`, but the interior contribution of
`0.0298` remains. That corner still has a nonzero unlimited defect
on the triangulation.

On the TRI axis–wall and cylinder–wall the actual result varies
among parent-cell triangles. On the hybrid the left corners are split
and the right corners are QUAD on these fixtures. Along the axis–open
band the B–D trace coefficients and rate agree within rounding, as
expected with no local wall samples there. Only E can use the
manufactured ranges at the open boundary. In every tested topology
and all five configurations the combined reversal of input vertex,
cell, edge and patch IDs changed the residual rates by at most
`5.31e−15` and factors by at most `2.23e−16`. These reversals
exercise ordering and orientation changes in the representative
mesh builder. They leave arbitrary geometry changes outside scope.

The matched hybrid Rusanov SSP-RK2 runs reach `t=0.0625` in 64
and 128 steps at N=8 and 16 respectively, with zero rejections and
per-step ledger defects below `1.77e−15`. The independent volume
means are also the steady exact comparison at the final time.
At N=16 the global radial solution RMS is
`9.11e−6 / 1.31e−3 / 3.76e−4 / 2.47e−4` for A–D.
D gives the smallest global limited error at both levels, but the
N=16 radial error at the axis–wall is `3.78e−4` against
`1.36e−4` for B. At the cylinder–open it is `9.05e−4` for D
against `4.50e−4` for C. The N=8 cylinder–open C error is only
`9.36e−5`. The progression of this local metric alone would mislead
an integration decision. The CSVs carry regional volume-weighted
L1, L2 and L∞ for all conservative variables. The two levels
provide a comparison of errors, with asymptotic order still open.

## MeanVariance and contraction

The paired N=16 Transmissive-end QUAD runs apply the existing prepared
MeanVariance wall map before the limiter through the verification hook.
This research-only combination is distinct from the user-facing
compatibility matrix. The mesh remains within the geometric scope of
the integrated preparation. With D and SLAU2 the global radial rate
RMS changes from `3.926e−3` to `3.928e−3` with MeanVariance.
The axial rate is `1.422e−2` in both cases. In the unlimited
Rusanov pair, the cylinder–wall radial rate changes from
`1.07e−6` to `2.75e−4`. This small smooth defect is measurable
when the larger R3 errors are absent. A benefit from changing either
fit or bounds cannot be inferred by comparing two configurations with
both changed. Contraction repairs no cell in the frozen MMS.
In the unchanged phase 1 stress case MeanVariance alone gives
a normal trace maximum of `0.45714`. Contraction raises it to
`0.67265` and repairs 16 cells. Vertex or either enrichment
increases it to `0.79995` through R3 before contraction, which
is then inactive for this state. Those controls retain means and parity.
[Integrated capability and restrictions](EulerBoundaryCompatibleReconstructionIntegration.md)
· [Mean–variance and axis invariance](EulerBoundaryCompatibleReconstructionQualification.md)
· [Geometric wall fit and contraction](EulerBoundaryCompatibleReconstructionGeneralization.md)

## Cylindrical wall impact

The discontinuous initial conditions are those of phase 1.
Density and pressure are one. Radial velocity is 0.6 in the last
quarter of the radius and zero elsewhere. The outer wall is
impermeable, the axis is regular and the ends are transmissive.
The native 8 by 16 QUAD cases use HLLE, AxisParity, R3,
ConservativeContraction and 256 matched SSP-RK2 steps to
`t=0.0625`. Traction is the radial momentum flux divided by
the revolved wall area. It is sampled at every accepted output
time from the actual spatial operator. The profiles are axial
integrals of the conservative means renormalized by ring volume.

The independent reference implements radial Euler directly on
annular cells, advances with its own SSP-RK2 implementation and
uses first-order HLL fluxes in the interior with Davis wave bounds.
Omitting the common factor `2π` gives cell volume
`(r_R²−r_L²)/2`, flux measure `r`, and geometric integral
`p_i(r_R−r_L)` in radial momentum. The wall traction is the
normal Riemann pressure at zero wall velocity. The reference
computes the compression by independently bisecting the
Rankine–Hugoniot velocity–pressure relation, and uses the
isentropic relation for outward expansion. This gives
`1.958061992` for the initially incident state from the planar
normal shock relation. Curvature enters the subsequent evolution
through the consecutive annular cell updates. The preliminary
HLL mirror traction gave `2.42993` even at the initial wall.
Its profiles are archived separately. The final reference uses
the exact wall Riemann relation to avoid that initial traction bias.
The reference neither imports the C++ solver nor uses any of its
output to compute the radial solution.
[Independent annular reference](../verification/compressible/analyze_euler_boundary_wall_impact.py)
· [Riemann jump and rarefaction relations](https://www.clawpack.org/riemann_book/html/Euler.html)

Across 128, 256, 512 and 1024 rings the terminal inward reflected
front, tracked by the pressure crossing 1.5 in the outer band,
moves from `r=0.93921` to `0.93761`. Comparing 512 with 1024
at the smaller time cap changes the projected final density,
radial velocity and pressure by `0.00511 / 0.00677 / 0.00716`
in volume L2. At 1024 rings, lowering the CFL cap from 0.35 to
0.175 changes those norms by at most `1.18e−5`, the wall
traction RMS by `2.23e−5` and the front location by `3.35e−6`.
The corresponding 512-to-finest wall traction RMS difference is
`0.00281`. These inter-grid and time-cap differences quantify
sensitivity of the computed reference. Errors from its remaining
shock diffusion are possible. Comparisons of cell data use exact
annular projection of each piecewise-constant reference and recover
primitive variables afterward. Tracking a pressure crossing on
a projected field changes the terminal reference location from
`0.93762` to `0.94263` even before comparing native solutions.

| Native policy | Max sampled wall traction | Wall traction RMS error over time | Terminal RMS density / radial velocity / pressure | Terminal pressure-front radius |
| --- | ---: | ---: | --- | ---: |
| B | 1.98719 | 0.01604 | 0.08864 / 0.11494 / 0.12918 | 0.95006 |
| C | 1.95344 | 0.08404 | 0.07162 / 0.10979 / 0.10245 | 0.94743 |
| D | 1.95344 | 0.08404 | 0.07162 / 0.10979 / 0.10245 | 0.94743 |
| Finest radial reference | 1.95806 | — | — | 0.93762 |

C and D have identical native profiles and wall traction on this
fixture. They lower the terminal volume pressure error by 20.7%
and bring the peak traction closer to the planar initial value.
The traction history RMS becomes 5.2 times larger, exceeding
reference sensitivity comfortably. The modest velocity norm
difference is smaller than the observed spatial sensitivity of the
reference. Likewise the shift of the native front among the three
policies is only 0.00264 on a grid with ring width 0.0625.
The final pressure peak in the native profiles falls below the
projected reference by `0.26476` with B and `0.20911` with C
or D. The reference and all native cases retain admissible means.
The native cases have zero contractions or rejected steps and
maximum conservative ledger defects below `1.78e−15`. In the
independent reference those defects are below `5e−16` in its
normalization. Profiles, front tracks, the early expansion
region and wall history can be examined in the archived data.
This resolves the direction of the trade-off for the short test.
Qualification of peak loads beyond this geometry and time remains open.
[Impact plot and raw reference](../output/verification/euler-boundary-aware-phase2.t5pB8pRT/README.md)

## Costs, scope and reproducibility

The matched Release probe repeats five rotating groups of 101
operations on the same 32-by-32 QUAD tube as phase 1. The
process is pinned to P-core CPU 4. Medians are in microseconds.

| Operation | B | C | D |
| --- | ---: | ---: | ---: |
| Prepare wall data | 0.06 | 28.54 | 29.11 |
| Prepare limiter with stencils | 532.01 | 544.90 | 531.86 |
| Construct and store bounds | 343.73 | 364.00 | 364.10 |
| Construct bounds and limit slopes | 735.36 | 759.39 | 759.15 |
| Full traced assembly | 3123.62 | 3169.31 | 3143.17 |

C and D retain 768 bytes over 32 wall cells. Six normal/aligned
C++ allocation calls occur in preparing the sparse geometry and one
additional call when transferring its records to the limiter. No C++
allocation calls occur in the warm bounds, apply or assembly loops.
The medians of C and D are respectively 1.5% and 0.6% above
Vertex for assembly, with overlapping repeat ranges. This experiment
measures the unchanged prototype kernels. E gathers analytic point
diagnostics and is outside the production cost comparison.

The convex contraction, the flux quadratures and the viscous stresses
have different responsibilities. A future Navier–Stokes extension
can reuse mesh measures, ownership and moment infrastructure. It
needs independent physical velocity and temperature gradient
contracts, including axis limits. Moving no-slip walls and thermal
data constrain primitive wall fields or gradients. Convective bound
samples and R3-scaled gradients do not establish consistency for
stress or heat flux. These results do not justify adding corner
exception rules, adding Farfield states to the Vertex envelope or
exposing phase 1 options through the production case configuration.
[Architecture and extension contracts](NumericalArchitecture.md)

The local evidence archive contains the full commands, timings and
checksums. With a pinned GCC Release build configured for verification,
the following commands reproduce the principal experiments. The
archive guard also applies the cumulative monotonic wall-time budget.

```bash
a=output/verification/euler-boundary-aware-phase2.t5pB8pRT
b="$a/release"
source tools/quality-versions.sh
quality_python_paths
timeout -k .3s 8s "$b/cfd_euler_boundary_corner_qualification" local
timeout -k .3s 8s "$b/cfd_euler_boundary_corner_qualification" frozen
timeout -k .3s 10s "$b/cfd_euler_boundary_corner_qualification" smooth
timeout -k .3s 8s "$b/cfd_euler_boundary_wall_impact" > "$a/impact-reproduction.csv"
mkdir -p "$a/reference-reproduction"
OPENBLAS_NUM_THREADS=1 timeout -k .3s 12s "$cad_dir/python" -B \
  verification/compressible/analyze_euler_boundary_wall_impact.py \
  "$a/impact-reproduction.csv" "$a/reference-reproduction"
```

The phase 1 Sod, Lax and strong double-expansion data remain applicable
because the numerical paths are unchanged and their evidence digests
were checked. New short native Sod outputs for unlimited, Vertex and
integrated MeanVariance match the archived fields byte for byte.
The new local, frozen and impact checks and the targeted GCC Release
and pinned Clang ASan/UBSan CTests are recorded in the archive.
Format, Python syntax and the blocking clang-tidy policy passed for
the reported scope. Full CTest and remote CI are outside this phase.
[Final validation and preservation evidence](../output/verification/euler-boundary-aware-phase2.t5pB8pRT/README.md)
