# Boundary-aware bounds for the axisymmetric Euler R3 limiter

The reference is commit `cec0189`. The two experimental policies extend
the Vertex envelope only in the wall-aligned normal momentum component.
The pilots use the same AxisParity fit, scalar R3, physical boundary
closures, fluxes and pressure-source rules as the existing verification
path. MeanVariance is selected independently in the interaction study.
The R3 bounds are evaluated after the fit and before
ConservativeContraction. This report uses **A** for Vertex, **B** for
the wall point, **C** for the reflected mean and **U** for the unlimited
comparison. These are names within the study.
[Limiter](../src/compressible/limiters/AxisymmetricEulerLimiter.cpp)
· [Prototype](../verification/compressible/support/EulerBoundaryAwareBounds.hpp)

## Historical mechanism

Let `b = |δ|` be the magnitude of the raw polynomial increment and
`a` the available increment to the selected upper or lower bound from
the anchor. Nishikawa's R3 is one for `b = 0` or `y = a/b ≥ 2`. Below
two, its unregularized value is
`(y³ + 4y)/(y³ + y² + 4)`. In particular, at `y = 1` it gives
`5/6`. A trace within the extrema can therefore still lose a fixed
fraction of an exact affine slope. The stored gradient is scaled by the
minimum over both signs and over the flux and pressure-source points.
On a square Cartesian grid the face stencil of `q = x + r` supplies
`a = h` and a face Gauss point can have
`b = (1/2 + 1/(2√3))h`. The ratio 1.268 gives 0.9299 at every
resolution. Diagonal vertex neighbors supply `2h` in that example.
Near a boundary even the vertex stencil can have a one-sided deficit.
[Nishikawa, Eq. 3.11 and Appendix A](https://doi.org/10.2514/6.2022-1374)
· [Author's full paper](https://www.researchgate.net/publication/357557100_New_Unstructured-Grid_Limiter_Functions)
· [Historical bounds study](EulerNishikawaR3Bounds.md)

The dimensional regularization from Eq. 5.5 adds `ε³` to both
numerator and denominator. Below saturation,
`1 − φ = b(2b − a)²/[a³ + 4ab² + ε³ + b(2b − a)²]`.
For a fixed field scale and shape-regular grid, the implementation
uses `ε³ ∝ h⁴`. If a fixed unsaturated ratio accompanies an
`O(h)` increment, `φ` approaches the unregularized value. For
`a = 0` and `b ∼ h`, the coefficient is `O(h)`. At a smooth
extremum with `a,b = O(h²)` the loss is at most `O(h²)`. For an
unresolved jump with `a = 0` and `b ∼ 1`, the coefficient is
`O(h⁴)`. A positive regularization can permit an excursion outside
the envelope when `y < 1`. With zero regularization, `φ ≤ min(1,y)`
bounds the controlled values. The finite set of points and the separate
Euler update limit the scope of that property.
[Implemented regularization and reference scales](EulerNishikawaR3.md)

The archived corrected-source study isolated the loss on the TRI
axis tube. At N=32 it reported a radial momentum L2 error of
`5.46e−4` with Vertex versus `1.00e−5` without R3. Boundary-only
limiting reproduced most of the loss. Suppressing only the boundary
limiting approached the unlimited result. At the inlet/axis and
outlet/crown corners the old energy rows include a zero allowance,
even though the reconstructing stencil has rank. The compatible
rectangular pressure rule addresses a different defect.
[Archived boundary isolation and jump counterexample](EulerPressureQuadratureAndR3Frontiers.md)

Nishikawa's examples are edge-based unstructured schemes. Here the
function is used in a cell-centered finite-volume method with physical
volume moments and a separate pressure source. Berger, Aftosmis and
Murman analyze linearity preservation on irregular grids, a distinct
property from accuracy of the least-squares fit. Venkatakrishnan
documents the sensitivity of smooth accuracy and steady convergence
to limiter activation. The local reflected moment and the wall point
below are adaptations to this discretization.
[Berger, Aftosmis and Murman](https://ntrs.nasa.gov/citations/20040086828)
· [Venkatakrishnan](https://ntrs.nasa.gov/citations/19930040944)

## Construction and scope

The real-cell envelope in all three policies contains the owner's
anchor and the anchors of its Vertex neighbors. For density, axial
momentum and energy these anchors are their conservative averages with
`dV = 2πr dx dr`. For radial momentum the anchor is
`Q_i = <m_r>_V/<r>_V`. Its polynomial is `m_r = r Q(x,r²)`
and the moments for the fit of `Q` use the measure `r dV`.
The historical control-point increment is in this reduced basis.

| Policy | Additional information |
| --- | --- |
| A | Real vertex neighbors only. |
| B | Include zero for `m_x` on an axial SlipWall and for `Q` on a positive-radius outer cylindrical SlipWall. The latter follows from `m_r = 0` at nonzero radius. |
| C | Include `−<m_x>_V` at an axial SlipWall and the reflected reduced mean derived below at an outer cylindrical SlipWall. |

For an axial wall at `x_w`, the map `x' = 2x_w − x` preserves
`dV`. Under even reflection the means of density, energy and radial
momentum are identical to the owner averages. For odd axial momentum
the exterior mean is exactly the negative owner mean under the assumed
reflection. This supplies twice the allowance of the zero wall value
on the reflected side when the owner determines the Vertex bound.
At a cylinder `r = R` the radius factor changes. Let `s` denote
the physical cell radius before reflecting and `r' = 2R − s`.
For a constant reduced interior hypothesis `Q_i` the reflected
physical momentum is `−s Q_i`. The corresponding reduced anchor is
[
Q_i' =
-Q_i\frac{\int_C s(2R-s)\,dA}{\int_C (2R-s)^2\,dA}
=
-Q_i\frac{c(2-v)}{4-4c+cv},\qquad
c=\frac{\bar r_A}{R},\quad v=\frac{\langle r\rangle_V}{R}.
]
The integrals use `dA = dx dr`. For `0 ≤ s ≤ R` the factor lies
in `[-1,0]` because `s ≤ 2R − s` pointwise. An independent
quadrature on a reflected triangle yields `−0.6438356164` for the
test factor. This is the exact reflected moment under the stated
hypothesis. A varying reduced field would require more moments.
A density, energy or tangential field can be reflected evenly as a
point field. Its true reflected mean on a cylinder generally has
different weights. Neither candidate enlarges those bounds. A smooth
physical slip flow can also have normal pressure variation, especially
at a curved wall. The symmetry hypothesis supplies a candidate anchor.

For a uniform axial stencil with a compatible affine `m_x` and
the most restrictive trace at the end plane, the independent local
test at `K=0` gives 0, 5/6 and 1 for A, B and C respectively.
The density in the same polynomial still loses its slope there.
End-wall reflection can therefore recover exactness for that particular
normal slope. Oblique stencils, other control points and other
components can give a smaller factor. A cylindrical reflected sample
and any component-wise scaling can leave a nonzero normal trace.
At a wall discontinuity the extra interval can also admit a larger
excursion than the real means would allow. The reflected value is a
condition-dependent hypothesis, and under positive regularization
it is an input to R3 with the same bound relaxation as Vertex.

At the axis, reflection leaves the `r²` coordinates of even fields
and of `Q` unchanged. The parity fit already supplies the zero
physical radial trace. The implementation uses positive physical
volumes and the historical positive cell mean radius, with no division
by the point radius at `r=0`. Inclined walls and positive-radius
inner cylinders use Vertex. The same applies to open boundaries.
A Farfield value is exterior data supplied to a flux closure.
A characteristic closure uses outgoing information from the interior
and the incoming condition imposed for its regime. Transmissive
conditions provide no independent exterior mean. Treating the final
boundary state as a neighbor would couple the bounds to the trace they
are being used to compute. The solver's boundary values enter
the prototype only through the SlipWall classification.
[AxisParity](AxisymmetricEulerAxisParity.md)
· [Axis corner](AxisymmetricEulerAxisCorner.md)
· [Poinsot and Lele](https://ntrs.nasa.gov/citations/19920065566)

Scaling coefficients about the volume-mean anchors preserves all four
conservative means and the zero radial trace at the axis. The local
tests integrate the polynomials independently and check the means
within `2e−13`. At rest every policy retains the pressure-source
balance. A separate compatible axial QUAD field passes the
`2e−12` radial-rate check. The native operator uses the one final
polynomial for both flux and pressure-source points, and the same
shared face rate with opposite orientation in adjacent cells.
Admissibility at the sampled points and the accepted means is checked
by the existing contraction and step logic. These finite-point and
finite-time checks leave a global maximum principle, multidimensional
TVD, wall-trace exactness and positivity from the bounds alone open.
[Conservative contraction](EulerConservativePositivity.md)

## Frozen verification

The pilots use exact conservative volume means and independently
integrated manufactured sources and rates from the maintained profile.
The exact rate on these steady fields is zero. Residual errors divide
the integrated numerical defect by the physical cell volume. Trace
errors take the maximum absolute difference among each cell's face
points, then use volume-weighted norms of those cell values. This
weights errors in physical space. It differs from a surface-weighted
wall norm, which would use `dS = 2πr ds`. The CSV includes L1, L2
and L∞, the first boundary band, interior, corners, outer band and the
hybrid interface band. Bands are based on centroid distance `1/N`.
All three limited cases at the same frozen means have identical
density and energy intervals and coefficients. Interior coefficients
also coincide. Interior residuals can still respond through shared
fluxes with first-layer wall cells.
[Manufactured profile](../verification/compressible/support/AxisymmetricEulerManufactured.hpp)
· [Frozen diagnostics](../verification/compressible/EulerBoundaryAwareVerification.cpp)

The following table gives global L2 error of the radial momentum trace
and cell rate at N=16 and K=0.5. The outer cylinder is the SlipWall in
these four fixtures. The remaining boundaries are the axis or the
historical Farfield treatment. The final contraction is inactive.

| Mesh | Trace U / A / B / C | Rate U / A / B / C |
| --- | --- | --- |
| Annulus QUAD | 1.50e−4 / 4.75e−3 / 9.34e−4 / 1.57e−4 | 8.50e−4 / 6.45e−2 / 2.63e−2 / 2.75e−2 |
| Tube QUAD | 1.45e−4 / 4.60e−3 / 9.04e−4 / 1.47e−4 | 8.22e−4 / 6.24e−2 / 2.54e−2 / 2.66e−2 |
| Tube TRI | 1.42e−4 / 3.08e−3 / 1.14e−3 / 1.02e−3 | 1.97e−3 / 7.55e−2 / 4.39e−2 / 4.41e−2 |
| Tube hybrid | 1.47e−4 / 4.05e−3 / 1.00e−3 / 6.33e−4 | 1.42e−3 / 6.45e−2 / 3.16e−2 / 3.27e−2 |

C's near-unlimited QUAD radial trace coexists with a much larger
assembled defect. For the QUAD tube corner band the radial rate RMS
rises from `0.0822` with A to `0.165` with B and `0.188` with
C. For the TRI it rises from `0.207` to `0.212` and `0.224`.
Changes to one component alter cancellations with other errors in the
fluxes and source. At the hybrid interface the same metric improves
from `0.0442` to `0.0248` and `0.0267`. This is a local
radial bound correction with both favorable and unfavorable residual
effects.

The QUAD outer cell 247 at N=16 has `Q_i = 0.0146765`, Vertex
interval `[0.0142453,0.0442608]` and at the limiting flux point
`Q = 0.000079619`, so `δ = −0.0145969`. The lower endpoint for B
is zero and for C is `−0.0137783`. The upper endpoint stays fixed.
At corner cell 255 the energy mean `3.50778` is the upper endpoint
in all three policies. Its reconstructed extreme is `3.55381` at a
flux point, with `y = 0`. The coefficient is `0.00394784` at
K=0.5 and zero at K=0.

| QUAD outer cell 247, radial | A | B | C |
| --- | ---: | ---: | ---: |
| Flux ratio at lowest coefficient | 0.02954 | 1.00545 | 1.94938 |
| Flux coefficient, K=0.5 | 0.13679 | 0.84840 | 0.99984 |
| Flux coefficient, K=0 | 0.02954 | 0.83590 | 0.99983 |
| Source ratio at lowest coefficient, K=0.5 | 0.05223 | 1.77752 | 3.426 |
| Source coefficient, K=0.5 | 0.43791 | 0.99681 | 1 |

The reported source point for C is the first nonzero increment with
the saturated coefficient. Across the 16 QUAD outer cells the
flux counts in `y < 1`, `1 ≤ y < 2`, `y ≥ 2` are
`64/17/47`, `0/81/47`, `0/49/79` for A, B, C. The respective
source counts are `32/0/32`, `0/32/32`, `0/0/64`. Every outer
radial polynomial is still scaled by some amount. The minimum
coefficients are `0.0851/0.8441/0.9993`. The maximum interval
extension is `0.01785` for B and `0.03505` for C. On TRI,
32 of 192 outer flux points still have `y < 1` with C and the
minimum radial coefficient is `0.7007` for both B and C. The
archive includes the comparable source records and the regional and
global coefficients grouped into `φ < 0.5`, `0.5 ≤ φ < 0.9`,
`0.9 ≤ φ < 1` and `φ = 1`.

## Short SSP-RK2 trajectories

The manufactured field, forcing and initial volume means match
the frozen study. Every reported case uses Rusanov and reaches
`t = 0.0625` with a common time sequence across the four policies.
The regular QUAD levels use 16, 32 and 64 accepted steps. The
annulus at N=16 uses 32. The TRI and hybrid at N=16 use 128 to
satisfy the local CFL including the second-stage check. A preliminary
32-step TRI schedule required CFL subdivisions and is archived
separately. There are no rejections or positivity corrections in
the matched runs. The archive contains all conservative components,
volume norms and the boundary, corner and interface bands.

| Mesh | Global radial momentum L2 U / A / B / C |
| --- | --- |
| Tube QUAD N=8 | 9.06e−5 / 2.60e−3 / 1.53e−3 / 1.54e−3 |
| Tube QUAD N=16 | 3.13e−5 / 1.61e−3 / 6.42e−4 / 5.80e−4 |
| Tube QUAD N=32 | 1.08e−5 / 1.05e−3 / 2.76e−4 / 1.98e−4 |
| Annulus N=16 | 3.24e−5 / 1.66e−3 / 6.64e−4 / 6.00e−4 |
| TRI N=16 | 4.50e−5 / 1.17e−3 / 7.61e−4 / 7.31e−4 |
| Hybrid N=16 | 3.87e−5 / 1.43e−3 / 6.71e−4 / 6.23e−4 |

The observed radial rates between the three QUAD levels are
`1.53/1.54` for U, `0.70/0.61` for A, `1.26/1.22` for B
and `1.41/1.55` for C. With C the other global conservative rates
lie between 1.21 and 1.35. Doubling the N=16 step count to 64 changes
the radial L2 by at most 0.018% across policies. The finite-time C
result at N=32 is still 18.4 times the unlimited radial error. These
are observed rates for this history and profile. They leave the
asymptotic spatial order and stationary accuracy open.

## Discontinuities

The axial tubes use an 80-by-4 parent grid with unchanged Rusanov
for Sod and Lax and HLLE for the strong symmetric double expansion.
The hybrid splits the central parent band. All cases start from
the same initial states for each geometry and reach `t = 0.05`.
The unseeded runs use 400 matched steps. The double expansion has
`ρ_L = ρ_R = 1`, `p_L = p_R = 0.4`, `u_L = −3.70`,
`u_R = 3.70` and `γ = 1.4`. Its Riemann central state has
strictly positive density and pressure. In each unseeded experiment
the reference is the independent Clawpack Riemann solution,
integrated for conservative volume averages with intervals split
at wave positions. The density and pressure errors compare
primitives recovered from these means. The dimensionless 10–90%
shock width uses the axial profile and the oracle's plateau values
and pressure jump. A contact thickness is undefined on this
window at this resolution by the same crossing criterion. The
CSV records this explicitly alongside density and pressure extrema
relative to the full exact Riemann plateaus.
[Clawpack Euler Riemann reference](https://www.clawpack.org/riemann_book/html/Euler.html)
· [Projection and wave measurements](../verification/compressible/analyze_axisymmetric_euler_discontinuities.py)

| Fixture | Density L2 | Pressure L2 | Shock width | Max final \(\lvert u_r\rvert\) | Min mean \(\rho/p\) over the run | Corrections / rejected steps |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Sod QUAD | 0.01968 | 0.02082 | 0.02651 | 7.07e−17 | 0.12280 / 0.09804 | 0 / 0 |
| Sod hybrid | 0.01598 | 0.01553 | 0.02695 | 0.009012 | 0.12284 / 0.09809 | 0 / 0 |
| Lax QUAD | 0.06943 | 0.08504 | 0.02983 | 6.48e−16 | 0.33505 / 0.56998 | 0 / 0 |
| Strong expansion QUAD | 0.04781 | 0.02018 | — | 9.72e−4 | 0.008217 / 0.009971 | 1099 / 0 |
| Strong expansion hybrid with radial seed | — | — | — | 0.13673 | 0.0009682 / 0.0008814 | 3339 / 6 |

The table shows Vertex values. B and C reproduce these at the
displayed precision except that C changes the hybrid Sod maximum
radial speed by `−1.12e−6`. The two QUAD Rusanov tests have
identical cell records across the three policies. Sod QUAD passes
the `2e−12` radial-invariance gate. Its largest final density
and pressure overshoots are `2.63e−3` and `3.40e−3`. In Lax
the corresponding maxima are `0` and `1.84e−2`. QUAD strong
expansion retains a nonzero radial signal under all three choices.
Its 1099 cell-stage corrections cover 2758 invalid face traces
and 640 invalid source traces. The strong hybrid variant uses a
deliberate radial seed `0.01 r(1−r²)` immediately to the right
of the diaphragm and an adaptive CFL subdivision of the common
400 time windows. Each policy accepts 409 steps, with 6572 invalid
face and 1437 invalid source traces corrected. A one-dimensional
exact reference is available for the unseeded tests. The seeded
records are comparisons against the same seeded Vertex run.
Maximum per-step and total balance defects across the shock and
impact runs are below `4e−15` in the nondimensional test units.

A direct wall challenge puts `u_r = 0.6` in the last quarter
of a QUAD tube of radius one and sets it to zero elsewhere.
Density and pressure start at one with a cylindrical SlipWall and
transmissive ends. This launches a reflected compression and
exercises the enriched normal component. At `t = 0.0625`,
with 256 HLLE SSP-RK2 steps, B and C give the same result for this
case, with volume RMS changes from A of `0.01747` in density,
`0.01466` in radial velocity and `0.02737` in pressure.
The minimum mean pressure changes from `0.66902` to `0.66795`.
All three runs retain positive means, zero contractions and
rejections, and axial speed below `3e−17`. The observed response
is a robustness witness. Establishing which answer is more accurate
requires an independent axisymmetric reference for that problem.
[Transient and wall impact pilot](../verification/compressible/EulerBoundaryAwareEvolution.cpp)

## MeanVariance and positivity

For the supported uniform QUAD with axial and outer cylindrical
walls, the closed manufactured run at Mach `0.001` uses SLAU2,
MeanVariance and 128 matched SSP-RK2 steps to `t = 0.0625`.
The L2 errors in `p/M²`, `u_x/M` and `u_r/M` are about
`2.05842`, `0.00313938`, `0.00369465` for all policies.
Contraction is inactive and B and C give no material improvement
over Vertex on this particular low-Mach case.

A frozen stress field with uniform conservative means
`(1,0.8,0,0.43)` separates the effects. MeanVariance alone
gives maximum absolute normal momentum 0.45714 at the wall face
points. Native contraction raises it to 0.67265 and repairs 16
cells. Adding R3 gives 0.79995 after limiting and after the
inactive contraction for all three envelopes, since the alternate
quadrature points constrain the signed slope in this case. The
stress preserves the four means and the zero radial trace at the
axis. These checks show why a zero included in the bounds provides
neither an exact impermeable reconstructed trace nor a substitute
for stage-wise admissibility. This is separate from zero physical
wall mass flux in the closure.
[MeanVariance qualification](EulerBoundaryCompatibleReconstructionIntegration.md)
· [Conservative positivity](EulerConservativePositivity.md)

## Costs and module boundaries

Candidates store one sorted record for each affected cell.
Geometry-dependent reflection factors are computed once. The
limiter reads the current normal anchor and enriches its interval
before the same coefficient and point loops. Existing Vertex,
FaceNeighbors and ReconstructionStencil callers supply an empty sample
view and select the historical bounds loop outside the cell traversal.
The verification wrapper owns the optional limiter and wall fit and
uses the existing gradient hook in the native spatial operator.
It uses the native SSP-RK2 stage, CFL and rejection logic.
Both prototypes are selected inside the verification pilots. The
production options, application configuration and checkpoint schema
remain as in the reference.
[Bounds implementation](../src/compressible/limiters/AxisymmetricEulerLimiter.cpp)
· [Verification wrapper](../verification/compressible/support/EulerBoundaryAwareBounds.hpp)

The cost probe uses the 32-by-32 QUAD tube, one Release process
on local P-core CPU 4 and five rotating repeats of 101 operations.
Values are median microseconds. The isolated bounds measurement
includes writing an envelope buffer. Limiting includes construction
of the bounds and applies the coefficients to slopes copied before
starting each measurement. Assembly includes bounds and limiting
through the traced spatial operator with contraction enabled.

| Operation | A | B | C |
| --- | ---: | ---: | ---: |
| Prepare wall data | 0.14 | 28.32 | 28.91 |
| Prepare limiter including its stencils | 526.1 | 535.2 | 525.5 |
| Build and store the bounds | 342.9 | 351.2 | 351.2 |
| Limit all slopes | 725.1 | 732.7 | 733.8 |
| Traced assembly | 3091 | 3094 | 3119 |

The candidate limiter stores 768 bytes over 32 affected cells.
Temporary sample preparation uses six calls to the instrumented C++
allocators and preparing the candidate limiter adds one call to the
21 for Vertex. The normal and aligned C++ allocation operators
record no calls during the warm operations. These measurements
exclude I/O. The assembly medians differ by less than 1%, within
the observed run-to-run spread, and are specific to this probe.

For Navier–Stokes the geometry and sparse cell/face ownership can
be reused. No-slip and thermal data would provide wall velocity
and temperature or heat flux with different constraints and
different independent variables. In particular a prescribed normal
derivative cannot be inserted as a conservative average. Physical
viscous derivatives, including the cylindrical stress and axis limits,
have separate reconstruction and verification contracts.
[Numerical architecture](NumericalArchitecture.md)

## Reproduction and decision

Configure an isolated pinned GCC Release build with testing and
verification enabled. The local archive provides exact command
lines, the guard, build scripts and the input to the independent
Riemann projection. The following example gives the pilot selectors.

```bash
build=output/verification/euler-boundary-aware.V2jeub5n/release
timeout -k .3s 5s "$build/cfd_euler_boundary_aware"
timeout -k .3s 5s "$build/cfd_euler_boundary_aware" frozen
timeout -k .3s 17s "$build/cfd_euler_boundary_aware_evolution" shocks
timeout -k .3s 20s "$build/cfd_euler_boundary_aware_evolution" smooth
timeout -k .3s 5s "$build/cfd_euler_boundary_aware_evolution" closed
timeout -k .3s 6s "$build/cfd_euler_boundary_aware_evolution" impact
```

The archive holds pointwise envelopes and ratios, regional and
global norms, conservative snapshots, time ledgers and the wall
impact and allocation probes. Its README lists the final test and
preservation results. The historical Sod executable built from
`cec0189` and the current build produce byte-identical short Sod
field files with R3 Vertex and with limiting disabled. The prior
scientific manifests are checked independently of this paired test.
[Local verification archive](../output/verification/euler-boundary-aware.V2jeub5n/README.md)

**Decision B.** The reflected normal moment is worth retaining
as an experimental comparison. It improves radial trace and
short-time MMS errors over Vertex and passes the discontinuity
screens that have independent references. The wall impact
shows that changes can be appreciable when a discontinuity
drives the wall-normal momentum directly. Both formulations
increase the frozen radial defect in the corner bands and leave
even-scalar allowances at zero there. A targeted follow-up should
separate the pressure-source, wall and neighboring face defects on
one QUAD and one TRI corner patch. It should test an even-scalar
wall extension only where the physical boundary supplies an
independent compatible constraint and should screen that extension
against an unresolved jump at the same patch. The open corners
require their own analysis of incoming data before constructing
any additional sample.
