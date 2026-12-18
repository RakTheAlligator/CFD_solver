# Experimental Venkatakrishnan limiter for axisymmetric Euler

**Decision C.** Retain Venkatakrishnan as a verification-pilot method.
The local function and dimensional scaling pass independent checks.
On the smooth transient tube it is marginally closer to the unlimited
result than Nishikawa R3, with both limited errors much larger than the
unlimited error. All tested shock-tube runs reach their final time.
For the stationary Mach 2 shock, R3 meets the convergence criteria at
all three tested pseudo-CFL values while Venkatakrishnan reaches the
iteration cap at each. These results leave user-facing qualification
open. Reference commit `7d10e00`.
[Verification archive](../output/verification/euler-venkatakrishnan.kn7Yi4sW/README.md)

## Formula and conventions

Let \(a\) be the nonnegative distance from the cell anchor to the
envelope endpoint in the direction of the requested increment.
Let \(b=|\Delta_-|\) be the magnitude of that increment. With the
signed \(\Delta_+\) and \(\Delta_-\) of Nishikawa's Eqs. 5.1 and 5.4,
\(a=|\Delta_+|\) and both increments have the same sign. The rational
function consequently gives, for \(b>0\),

```text
V(a,b,e) = (a² + 2ab + e²) / (a² + ab + 2b² + e²)
V(a,b,e) − 1 = b(a − 2b) / (a² + ab + 2b² + e²)
```

This derivation uses the full allowance between the anchor and the
envelope endpoint. A notation with half of that distance, such as
Eq. 6 in the NASA FUN3D comparison, requires \(a=2|\Delta_+|\)
when making a ratio comparison. The midpoint example in Nishikawa has
the reconstructed increment equal to half the neighboring change, so
the ratio is two. Here the actual control points are face and source
quadrature points of volume-mean-centered polynomials. The midpoint
relation need not hold on those points.
[Nishikawa (2022), Eqs. 3.9, 3.11 and 5.1–5.7](https://www.researchgate.net/publication/357557100_New_Unstructured-Grid_Limiter_Functions)
· [Ahmad et al. (2023), FUN3D comparison](https://ntrs.nasa.gov/citations/20230004071)

The AIAA 1993 record and the publisher preview for the 1995 paper
establish the original motivation, the one-dimensional and
multi-dimensional distinction, and the reported trade-off between
convergence and monotonicity. The full text of those two releases
was unavailable in this study. The detailed rational function and
regularization here are verified from Nishikawa's reproduction.
The 2023 NASA presentation and paper concern different discretizations
and the latter uses R5 for its Nishikawa comparison. SU2 documents
an average element length convention. Its default coefficient is
specific to that implementation.
[Venkatakrishnan (1993), AIAA 93-0880](https://ntrs.nasa.gov/citations/19930040944)
· [Venkatakrishnan (1995), JCP 118(1), 120–130](https://www.sciencedirect.com/science/article/pii/S0021999185710844)
· [NASA presentation (2023)](https://ntrs.nasa.gov/citations/20230005266)
· [SU2 limiter conventions](https://su2code.github.io/docs_v7/Slope-Limiters-and-Shock-Resolution/)

The public scalar function returns one when \(b=0\). For fixed
\(a>0\) or \(e>0\) this is the limit as \(b\) tends to zero.
At \(a=e=0\), every nonzero increment gives zero, so the common
origin has path-dependent limits. For \(a=0\) and \(b>0\) the
coefficient is \(e^2/(2b^2+e^2)\). At \(a=b\) it is
\((3b^2+e^2)/(4b^2+e^2)\). With regularization off this is \(3/4\)
versus \(5/6\) for R3. At \(a=3b,e=0\) the raw result is \(15/14\).
The raw function exceeds one for \(a>2b\) and approaches one from
above at large \(a/b\) for fixed \(e/b\). At fixed ratio below two,
regularization moves the result toward one. Above two, it decreases
the amplification. The raw function is smooth for positive
denominator in the \((a,b)\) coordinates. The unsigned magnitude and
choice of envelope side also matter for differentiability with
respect to a physical signed slope.

The Euler workspace selects the explicitly capped function
\(\min(1,V)\). It is continuous at \(y=a/b=2\), with left derivative
\(1/(8+(e/b)^2)\) in \(y\) and right derivative zero. R3 has zero
first derivative at that join. A cell takes the minimum over both
signs and all control points. A minimum initialized at one in a
point-by-point implementation would impose the same cap implicitly.
CFD_solver applies the cap in the selected function. With fixed
allowance and regularization, the capped coefficient is
nonincreasing as \(|\Delta_-|\) increases. For \(b≥a/2\), the numerator
of the derivative of \(1-V\), after multiplying by the positive
squared denominator, is \((4b-a)(a²+e²)+4ab²≥0\).
Thus the existing extremal-increment reduction is valid for both
methods. At \(e=0\) and \(0≤y≤1\), \(V/y≤1\) for positive \(y\),
with zero slope factor at \(y=0\). Positive regularization can
permit an envelope excess. These pointwise properties leave
multi-dimensional monotonicity and positive Euler updates to separate
analysis.
[Scalar implementation](../src/numerics/limiters/ReconstructionLimiter.cpp)
· [Euler bounds and aggregation](../src/compressible/limiters/AxisymmetricEulerLimiter.cpp)

## Units and refinement

The length \(h=2\sqrt{A/π}\) is the diameter of the circle with
the same **meridional area** as the cell. It uses no division by
point radius and applies to an axis-contact cell with positive
meridional area. The inherited reference density, speed and length
are \(\rho_0,U_0,L_0\). The field scale \(S_q\) is \(\rho_0\) for
density, \(\rho_0U_0\) for ordinary momentum,
\(\rho_0U_0/L_0\) for the AxisParity radial coordinate \(m_r/r\),
and \(\rho_0U_0^2\) for total energy density. With \(K\)
dimensionless the two dimensional regularizations are

```text
eV² = S_q² (KV h/L0)³
eR³ = S_q³ (KR h/L0)⁴
```

The square and cube roots stored in the workspace have the units
of the corresponding increment. Use of a cell diameter from a
revolved volume would give a different axis and grid dependence.
The area-derived choice follows the existing repository convention
and does not distinguish the principal lengths of a highly stretched
cell. Stretching the axial coordinate by 100 at constant radial
extent changed a sampled coefficient by up to 0.845 for the new
limiter. This is a changed shape and physical spacing, with no
implied invariance claim for such cells.

Under a consistent change of units, \(h/L_0\) is unchanged and the
anchor, bounds, signed increments and \(e\) scale together. The
local mesh tests recover the factors within \(6.56\times10^{-15}\)
using metres and millimetres, a corresponding change of velocity
units, and an additional consistent density unit change. Changing
the density reference alone by \(\alpha\) multiplies all four scales
by \(\alpha\). For the same physical problem and the same effective
regularization, compensate with \(K_V'=K_V\alpha^{-2/3}\) or
\(K_R'=K_R\alpha^{-3/4}\). The test with \(\alpha=8\) retains the
factors within roundoff. Altering density, velocity or length
reference values independently at fixed \(K\) generally changes the
method. In particular changing \(L_0\) enters the \(m_r/r\) field
scale in addition to the geometry ratio. Multiple physical scales
and stretched stencils need their own comparative qualification.

For fixed positive \(K\) and a fixed field scale, when \(a,b\) are
of order \(h\) and \(a/b<2\) stays away from two, both coefficients
approach their unregularized values. At \(a=0\) and \(b\sim h\) the
coefficient is \(O(h)\) for either method. At smooth extrema with
\(a,b=O(h^2)\), \(1-\phi\) is at most \(O(h)\) for Venkatakrishnan
and \(O(h^2)\) for R3 under these scaling laws. With \(a=0\) and
\(b\sim1\) across an unresolved jump, the coefficient is
\(O(h^3)\) for Venkatakrishnan and \(O(h^4)\) for R3. These
pointwise scaling arguments leave the order of the coupled
volume scheme to numerical verification.

The study uses \(K=0\), the historical R3 value \(K_R=0.5\), and
one matched attenuation comparison. At \(a=0\) and
\(b/S_q=0.01\), equating the two coefficients gives
\((K_V)^3=(K_R)^4 (h/L_0)/(2b/S_q)\).
On QUAD N=16 with \(L_0=1\) this gives \(K_V=0.6040344374\).
The same pair is applied across the refinement levels. It matches
only that local attenuation at the specified reference geometry.
The shock and stationary runs use \(K=0.5\) for both schemes to
compare two explicit, reproducible configurations. This comparison
combines curve and regularization effects.

## Numerical safeguards and isolated checks

The scalar kernel first validates finite inputs and nonnegative
allowance and epsilon. It handles zero increment separately and
divides the other inputs by their largest magnitude before forming
the quadratic. The normalized denominator contains a strictly
positive leading term. Forming the positive numerator directly
protects the small-coefficient limit against cancellation from
subtracting a number close to one. The scalar mode records tiny and
large `long double` amplitudes, either sign of the increment and
values on both sides of the breakpoints. The independent Python
oracle evaluates the ratio-space deviation from unity using exact
rational arithmetic. On this host all 794 comparisons of each
function match the rounded oracle, including 514 inputs that amplify
in the raw function. Separate C++ tests cover invalid inputs,
analytical values and amplitude homogeneity.
[Exact rational oracle](../verification/compressible/analyze_euler_venkatakrishnan.py)

The local pilot verifies conservative means and exact zero radial
momentum on the axis after scaling, and uses constant, affine in
parity coordinates, quadratic and weakly perturbed profiles.
At the compatible axial wall the zero point sample supplies the
exact lower analytical bound. The measured \(y=1\) factors are
\(5/6\) for R3 and \(3/4\) for Venkatakrishnan at \(K=0\), despite
the unlimited affine fit already being exact. With reflected means
both methods recover the affine axial slope on that fixture. This
effect is due to the wider bound. The even density and energy
intervals remain the real neighbor bounds. The measured fields
and pressure in the assembled operator can still depend on changes
in other components through the EOS.
[Local experiment](../verification/compressible/EulerVenkatakrishnanVerification.cpp)
· [BoundaryAware study](EulerBoundaryAwareLimiterBoundsQualification.md)

The MeanVariance stress applies the existing map before R3 or
Venkatakrishnan and then the existing positivity contraction.
The wall-normal momentum maximum starts at 0.45714 after the fit.
With no limiter, contraction repairs 16 cells, with minimum
contraction factor 0.37143, and raises the wall trace maximum to
0.67265. R3 and Venkatakrishnan give wall maxima 0.79995 and
0.79949 before contraction, and its coefficient is one throughout
those two runs. Their minimum axial slope factors are 0.0001534
and 0.0014897 respectively. The independently integrated means
and axis trace are preserved in all three cases. This isolates an
effect of the convective limiter from repair of an inadmissible
trace and leaves the user-facing MeanVariance compatibility
matrix at its current scope.
[MeanVariance and its scope](EulerBoundaryCompatibleReconstructionIntegration.md)
· [Positivity contract](EulerConservativePositivity.md)

## Frozen and evolved MMS

The maintained axisymmetric MMS supplies independently integrated
conservative volume means and forcing on QUAD, TRI and hybrid.
The frozen analysis divides each integrated residual by physical cell
volume. Trace norms use the maximum point error for each cell before
volume weighting. The reduction archives L1, L2, L∞ by component
for the flux traces, source traces and residuals. It also reports
minimum, median and fraction of limited slopes in the interior, first
band, axis, outer wall, corners and hybrid interface.

| N=16 radial residual L2 | Unlimited | R3 Vertex, K=0 | Venkat Vertex, K=0 | R3 WLS, K=0 | Venkat WLS, K=0 | R3 Vertex, matched | Venkat Vertex, matched |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| QUAD | 8.22e−4 | 0.06962 | 0.06705 | 0.06934 | 0.06528 | 0.06245 | 0.05737 |
| TRI | 1.97e−3 | 0.08135 | 0.08363 | 0.10311 | 0.10594 | 0.07547 | 0.07610 |
| Hybrid | 1.42e−3 | 0.07089 | 0.07019 | 0.08192 | 0.08113 | 0.06450 | 0.06182 |

The QUAD Face control matches WLS here. On TRI, switching from
Vertex to WLS worsens this norm for either scalar function. At
matched attenuation the QUAD Vertex radial trace L2 is
`4.60e−3` with R3 and `4.40e−3` with Venkatakrishnan. The corresponding
minimum coefficients are 0.0851 and 0.1271, but the same 35.9% of
cells have a limited radial slope. A larger minimum or a smaller
frozen rate on one geometry is insufficient to rank the methods.
The paired curves include cases where the bound changes perturb the
residual more than swapping the scalar function. No new bound
construction is introduced.
[Frozen decomposition](../verification/compressible/AxisymmetricEulerDiagnostics.cpp)

The evolved QUAD comparisons use Rusanov, SSP-RK2, native
contraction and identical schedules for each limiter and grid, with
unchanged manufactured forcing and Farfield closures. Three
time resolutions are evaluated at each grid and the table uses the
finest time history. The final time is 0.125. The fraction represented
by the finest step-halving sensitivity in the radial L2 error is
below `2.5e−4` at N=32 for these configurations.

| N | Unlimited radial momentum L2 | R3, matched | Venkatakrishnan, matched |
| --- | ---: | ---: | ---: |
| 8 | 1.345e−4 | 3.564e−3 | 3.381e−3 |
| 16 | 5.046e−5 | 2.500e−3 | 2.408e−3 |
| 32 | 1.317e−5 | 1.159e−3 | 1.137e−3 |

The consecutive observed radial rates are 1.41 and 1.94 for the
unlimited fit, 0.51 and 1.11 with R3, and 0.49 and 1.08 with
Venkatakrishnan. The final Venkatakrishnan radial L2 is 1.9%
lower than the R3 value at N=32 and about 86 times the unlimited
value. Its N=32 axial momentum error is higher than R3
(`8.55e−4` versus `7.96e−4`). At N=8 its radial corner band error
is also higher (`4.68e−3` versus `4.23e−3`), despite the smaller
global error. The results describe these histories, with
asymptotic limited order still open.
[MMS error plots](../output/verification/euler-venkatakrishnan.kn7Yi4sW/mms-errors.png)

## Discontinuities

The same short SSP-RK2 schedules advance the six paired fixtures
on 48 by 4 parent grids. Sod and Lax use Rusanov on QUAD,
the symmetric double expansion uses Rusanov on the hybrid,
the strong double expansion uses HLLE on QUAD, the transonic
case uses HLLC with the existing Rusanov fallback and the isolated
contact uses SLAU2. Each case reaches `t=0.05` with 241 accepted
steps including the final roundoff-size adjustment, zero rejections
and maximum ledger defects below `4e−15`. HLLC makes no fallback
calls in these tests. The independent Clawpack Riemann solutions
are integrated over real revolving cell volumes before constructing
density, pressure and velocity comparisons. Profile variation is
the discrete axial total variation of the volume-averaged column
profile. The archived tables carry floor-adjacent minima, actual
overshoots relative to exact plateaus, wave markers and widths.
[Clawpack Euler reference](https://www.clawpack.org/riemann_book/html/Euler.html)
· [Discontinuity driver](../verification/compressible/AxisymmetricEulerDiscontinuities.cpp)

| Fixture | Density L2 R3 / V | Pressure L2 R3 / V | Positivity corrections R3 / V |
| --- | --- | --- | --- |
| Sod | 0.02331 / 0.02335 | 0.02918 / 0.02996 | 0 / 0 |
| Lax | 0.08234 / 0.08567 | 0.11581 / 0.12058 | 0 / 0 |
| Transonic | 0.01590 / 0.01629 | 0.01638 / 0.01709 | 0 / 0 |
| Double, hybrid | 0.03495 / 0.03671 | 0.02090 / 0.02278 | 1871 / 1765 |
| Strong double | 0.03361 / 0.03497 | 0.03326 / 0.03095 | 1108 / 944 |
| Contact | 0.02775 / 0.02864 | 3.75e−4 / 4.27e−4 | 0 / 0 |

The selected Venkatakrishnan scheme reduces the pressure overshoot
on Lax from `0.01567` to `0.00907` and in strong double expansion
from `0.00501` to `0.00170`. Minimum pressure in the latter
still falls from `0.02212` to `0.02079`. The minimum contraction
factor there increases from 0.4049 to 0.4451. The radial speed on
strong expansion QUAD is `1.16e−3` with R3 and `3.40e−4` with
Venkatakrishnan. Hybrid double expansion reverses that preference
(`0.0509` to `0.0527`). Sod is radially invariant to better than
`9e−17` in both trials, with the historical `2e−12` gate.
The Sod shock pressure 25–75% core thickness grows from 0.02542
to 0.02666. The 10–90% crossing is unresolved on the chosen
window for that shock, so the CSV records it as undefined.
The SLAU2 contact pressure variation is 0.01020 and 0.01315 for
R3 and Venkatakrishnan respectively. Lower peak overshoots do not
establish uniformly higher accuracy. All these conclusions concern
the tested flux, geometry, regularization and contraction
combinations. A separate wall-impact trajectory is deferred.
[Discontinuity profiles](../output/verification/euler-venkatakrishnan.kn7Yi4sW/shock-profiles.png)

## Stationary convergence

The tests use the same raw residual, field change, flow change
and integral balances and their inherited scales. Observation
cadence is 25 accepted steps. The tolerances are `2e−6` in
the monitor's normalized quantities. The maximum absolute raw
cell rates are archived separately. No convergence credit is given
for reaching an iteration or wall-time cap.

| Fixture and method | Pseudo-CFL | R3 status / iterations | Venkatakrishnan status / iterations |
| --- | ---: | --- | --- |
| MMS axis QUAD N=8, ForwardEulerLocal, K=0.5 | 0.40 | Converged / 1425 | Converged / 1425 |
| Same | 0.65 | Converged / 1025 | Converged / 1025 |
| MMS axis QUAD N=8, ForwardEulerLocal, K=0 | 0.65 | Converged / 1125 | Converged / 1025 |
| Same manufactured fixture, ScalarLUSGS, K=0.5 | 0.65 | Converged / 800 | Converged / 800 |
| Mach 2 normal shock, ForwardEulerLocal, K=0.5 | 0.40 | Converged / 2175 | Cap / 3200 |
| Same | 0.55 | Converged / 1725 | Cap / 2400 |
| Same | 0.80 | Converged / 1225 | Cap / 3200 |
| CDV-89 QUAD 48 by 4, ForwardEulerLocal, K=0.5 | 0.55 | Cap / 1500 | Cap / 1500 |

For the matched K=0.5 MMS at CFL 0.65, repeating three rotating
runs on CPU 4 gives a median to convergence of 0.570 s for R3
and 0.562 s for Venkatakrishnan. The observed spreads overlap.
The normalized energy residual at acceptance is `1.26e−7`
versus `1.94e−7`. The final radial momentum error is `0.004133`
versus `0.004188`, and final energy error is `0.02228` versus
`0.02458`. At K=0 the new method reaches the monitor in 100
fewer iterations in the single paired run. Its corresponding
energy L2 is `0.03061` versus `0.03029` with R3.
The ScalarLUSGS comparison uses the unmodified Rusanov first-order
couplings, with 800 accepted steps for both. It establishes no
limiter-specific gain in iteration count at K=0.5.

For the Mach 2 test at CFL 0.55 the normalized terminal energy
residual is `6.22e−8` with R3 versus `4.86e−4` with
Venkatakrishnan. At 0.40 the Venkatakrishnan value decreases to
`7.97e−6` at the cap, and at 0.80 it deteriorates to `4.60e−3`.
The best converged shock pseudo-CFL tested for R3 is thus 0.80,
with 1225 steps and 1226 assemblies. There is no converged
Venkatakrishnan setting in this slice. The normal-shock audits
have zero rejections and contractions. At CFL 0.55 and iterations
1001–1003, the maximum one-step change of a control-point aggregated
slope factor is approximately `4.4e−6` to `4.5e−6` for R3,
versus `7.6e−5` to `1.3e−4` for Venkatakrishnan. The latter has
more limited cells and shows residual oscillation, especially at
0.80. Those observations coexist with a different regularization
and limiting curve. They do not prove that the local derivative
jump is the sole cause. The unsteady state at the 0.55 cap has
density L2 `0.07669` against the independently projected inviscid
shock at the original phase, compared with `0.06944` for converged
R3. This error metric includes any shift of the shock.

CDV-89 was stopped at the common cap using the existing
quasi-one-dimensional initializer. At termination its normalized
energy residual is `0.328` for R3 and `0.225` for Venkatakrishnan.
Neither endpoint qualifies as a stationary solution. The case is
retained as a limited robustness comparison, without extrapolating
time to convergence.
[Raw stationary residuals](../output/verification/euler-venkatakrishnan.kn7Yi4sW/steady-residuals.png)
· [Normal-shock verification](../verification/compressible/AxisymmetricEulerSteadyShock.cpp)
· [CDV verification](../verification/compressible/AxisymmetricEulerCDV.cpp)

## Cost and design scope

The Release probe uses a 32-by-32 QUAD tube, one P-core
(CPU 4) and five rotating repeats with preallocated data. Scalar
numbers use positive increments drawn from a bounded reference batch
and report time per call. Assembly is the complete traced spatial
path. Medians use identical fixtures and numerical options apart
from the limiter.

| Operation | R3 | Venkatakrishnan |
| --- | ---: | ---: |
| Scalar evaluation per call | 11.78 ns | 10.81 ns |
| Limiter setup | 558 μs | 572 μs |
| Envelope traversal | 347 μs | 344 μs |
| Bounds and limit slopes | 730 μs | 742 μs |
| Traced assembly | 3101 μs | 2834 μs |

Both use the same stencil and gradient storage, with no additional
geometry records, and issue 21 setup allocation calls on the
instrumented normal/aligned C++ operators. The warm loops issue
zero. The local scalar decreases in cost on this sample, while the
aggregate limiting measurement is about 1.7% higher. The full
assembly difference is specific to the measured traces and their
thermodynamic and flux evaluations. It is not a measured
end-to-end acceleration, especially for the Mach 2 shock. The
matched MMS timings and the transient time-to-target measurements
are included separately.

The existing AxisParity reconstruction, envelope builder,
coefficient buffers and flux/source traversal are reused. The
limiter is selectable by the scientific drivers. The production
case catalogue and defaults stay fixed. A deliberate v2 validation
rejects this experimental limiter for exact continuation, without
changing the checkpoint schema or supporting a new restart identity.
Existing initialization, R3 and unlimited paths retain their
validated contracts.

For laminar Navier–Stokes the geometry and sampling contracts are
reusable. The convective slope factors do not specify physical
velocity or temperature gradients for stress or heat flux. Those
operators need verification with their own axis limits, smooth
viscous solutions, no-slip and thermal wall conditions. Selecting
a different convective limiter is unnecessary for starting those
developments. Broader stationary Venkatakrishnan qualification,
including an isolated regularization study at the Mach 2 shock,
can follow them if a case warrants it.
[Numerical architecture](NumericalArchitecture.md)

## Reproduction and validation

The archive provides the command logs, the pinned build script
and analysis commands. From the repository root, an example
using the isolated GCC Release build is

```bash
a=output/verification/euler-venkatakrishnan.kn7Yi4sW
b="$a/release"
source tools/quality-versions.sh
quality_python_paths

timeout -k .3s 5s "$b/cfd_euler_venkatakrishnan" scalar > "$a/scalar-reproduction.csv"
"$cad_dir/python" -B verification/compressible/analyze_euler_venkatakrishnan.py \
    "$a/scalar-reproduction.csv"
timeout -k .3s 6s "$b/cfd_euler_venkatakrishnan"
timeout -k .3s 5s "$b/cfd_axisymmetric_euler_mms" axis 16 tri 8 8 limiter-frozen \
    --limiter venkatakrishnan --limiter-k 0 --limiter-bounds wls
timeout -k .3s 5s "$b/cfd_axisymmetric_euler_discontinuities" transonic E 48 4 quad 1 \
    --flux hllc --hllc-fallback rusanov
timeout -k .3s 5s "$b/cfd_axisymmetric_euler_mms" steady axis 8 quad parity .65 2e-6 6000 3 perturbed \
    --limiter venkatakrishnan --limiter-k .5 --positivity contraction --timings on
timeout -k .3s 5s "$b/cfd_axisymmetric_euler_steady_shock" 2 quad 48 4 E .55 diffuse 2400 3.5
```

The guard scripts archive the monotonic wall-time and CPU ledgers.
Ten targeted GCC Release CTests and four pinned Clang ASan/UBSan
CTests pass, as does a sanitized strong expansion. The exhaustive
formatting and Python syntax checks pass. The blocking clang-tidy
policy passes on all affected translation units. Byte comparisons
against archived short Sod files validate None, R3 Vertex and
MeanVariance. All archived BoundaryAware frozen diagnostic rows
are reproduced byte for byte. Historical five-flux evidence and
protected paths retain their contents and modes. Full CTest and
GitHub Actions are outside the targeted validation scope.
[Commands, ledgers and preservation](../output/verification/euler-venkatakrishnan.kn7Yi4sW/README.md)
