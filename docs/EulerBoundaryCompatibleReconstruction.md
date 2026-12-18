# Conservative reconstruction at axial impermeable walls

The reference is commit 7cabe05. This study adds experimental convective
fits for stationary axial end walls, where the normal is axial and
the boundary condition is SlipWall. The production application
continues to use the historical reconstruction. All candidates use
the same spatial operator, face and pressure-source quadratures, axis
treatment and five existing fluxes. The new frozen comparisons use
Rusanov, SLAU2 and AUSM+-up with reference Mach equal to the fixture Mach.
AUSM+-up uses its established diffusion coefficients.

## What was adapted

Wei et al. introduce a weighted least-squares reconstruction with
coupled interior and ghost boundary states. Its boundary equations,
ghost gradient and reported near-wall accuracy concern their method
and meshes. The reflected control here adds one equation for a
conservative volume mean on a stationary axial plane. The soft and
exact controls encode impermeability as point conditions on the
existing volume-mean-centered basis. Clain, Lopes and Pereira
use constrained polynomial fitting to transfer boundary data to
ghost points for finite-difference convection–diffusion. Their
separation of fit and boundary rows is relevant here. Their order
results apply to their own method.
[Wei et al., Computers & Fluids 252 (2023)](https://doi.org/10.1016/j.compfluid.2022.105774)
· [Clain, Lopes and Pereira (2020)](https://arxiv.org/abs/2007.14680)

Hindenlang, Gassner and Kopriva derive how a numerical wall pressure
contributes dissipation when a reconstructed state has nonzero
normal velocity in DGSEM, including an exact-Riemann pressure
and trace-pressure alternatives. The finite-volume operator here
retains its native pressure response $p_w=p+\rho a u_n+O(u_n^2)$
near rest. The acoustic and alternating controls below are needed
to measure the effect of modifying its input. The DGSEM stability
proof does not apply to this finite-volume cancellation.
[Hindenlang, Gassner and Kopriva (2019), Eqs. 44–45 and 62](https://arxiv.org/abs/1901.04924)
· [Historical wall qualification](EulerSlau2LowMachBoundaries.md)

## Volume averages, reflection and compatibility

Let $\langle q\rangle_i=V_i^{-1}\int_i q\,2\pi r\,dx\,dr$.
Write the even axial momentum polynomial as
$m_x=\langle m_x\rangle_i+a(x-\langle x\rangle_i)
+b(r^2-\langle r^2\rangle_i)/s_i$,
with $s_i=2\sqrt{\langle r^2\rangle_i}$. Both basis functions
have zero weighted mean. Only $(a,b)$ changes. The other three
polynomials, including the odd $m_r=r\,q(x,r^2)$ anchored with its
weighted moments, keep their coefficients. This gives conservation
of the four means and leaves the axis regularization intact. It
also preserves spatial conservation because the operator assembles
each shared flux once with opposite signs in the two cells.

Write $g$ for the historical fit, $G$ for its two-by-two normal
matrix, and $\mu$ for the axial momentum mean. Each new row has
coordinates $z$ and the scalar target $d\mu$ after weighting.
The least-squares update for soft rows solves
$(G+\sum zz^T)g_{\rm new}=Gg+\sum z d\mu$.
All terms on the left and the resulting linear map of $(g,\mu)$
depend on the mesh alone. The code stores one sparse list of affected
cells and maps. The matrix test uses the same dimensionless scale
as the original normalized rows. The minimum accepted reciprocal
condition of the relevant normal matrix is $10^{-8}$.

| Fit | Rows in addition to the real cells | Exactness scope |
| --- | --- | --- |
| Historical | None | All polynomials in the historical basis when its real-cell system has full rank |
| Reflected | One mean for the reflected home cell | Compatible polynomials and the reflected mean relation |
| Soft | Two native axial wall Gauss points, normalized by row length and weighted by their fractions of the revolved face area | Compatible polynomials; the wall residual remains finite |
| Exact | The two distinct native wall points imposed as equalities | Compatible polynomials; both trace constraints hold up to rounding |

With $x'=2x_w-x$ and $r'=r$, the reflection preserves $dV$.
Density, energy and radial momentum retain their reflected means.
Axial momentum changes sign, so the one virtual row has displacement
$(2(x_w-\langle x\rangle_i),0)$ and mean difference $-2\mu$.
The implementation enriches the axial momentum fit alone. A radial
reflection about a cylindrical wall changes the radius factor in
the measure. Its volume averages and higher moments generally
require fresh integration, even if the point states are obtained
by reflection. The line $r=0$ uses the established parity basis.

At a plane $x=x_w$, the point equations take the form
$\mu+a\,d_x+b\,d_r^{(q)}=0$. Subtracting the two equations
sets $b=0$ when the squared radii differ. Since the cell's mean
$x$ is separated from the wall, $a=-\mu/d_x$. Thus the axial
momentum polynomial becomes proportional to $x-x_w$. This
satisfies impermeability along the whole segment and retains the
anchored mean, but leaves no free slope to fit real neighbors.
Identical rows are redundant. Multiple distinct planes, normals
that couple both momentum components, or incompatible prescribed
data require a new rank and consistency check. For instance, an
affine axial momentum with zeros at two distinct axial planes
and a nonzero prescribed mean is impossible. The prototype
rejects multiple wall faces on one cell, a nonrepresentable
wall separation and poor conditioning. It adds no regularization
to force a solution.

The full-rank two-row case admits the direct formula above. For
more general systems a rank-revealing QR of the constraint rows
can find a particular solution, test consistency and expose their
null space. The weighted fit is then solved on that null space.
The generalized RQ factorization underlying LAPACK DGGLSE makes
the rank requirements explicit. It is not a dependency of this
prototype. The smallest measured normal-matrix reciprocal
conditions across the frozen QUAD/TRI/hybrid cases were 0.4114
for reflection, 0.5651 for soft and 0.09074 for exact. The exact
branch tests the wall system and the other branches test the
augmented fit.
[LAPACK DGGLSE rank assumptions](https://netlib.org/lapack/explore-html/db/de8/group__gglse_gaa610b7fa3d5cd43cbcc2d7f44b2ce8b4.html)
· [AxisParity basis](AxisymmetricEulerAxisParity.md)
· [Pressure quadrature](EulerPressureQuadratureAndR3Frontiers.md)

The local checks independently integrate compatible polynomials about
each end plane on QUAD, TRI and hybrid cells. They recover the stored
means within the comparison tolerance $2\times10^{-13}$ for scaled
quantities of order one. They check the value and thermodynamic
admissibility at the integration points, zero radial momentum
on the axis, and the zero-flux/pressure-source balance for closed
uniform rest. The largest uniform integrated residual was below
$3\times10^{-16}$ in the test units. Separate diagnostic controls
project out the normal velocity at fixed pressure or use the
trace pressure directly. On the local wall-law test their traction
is the same to roundoff. In contrast to these diagnostic operations
on face values, the exact reconstruction also modifies the axial
polynomial at interior faces and pressure-source points.

## Frozen closed-wall MMS

The protocol fixes the weights and criteria before evaluating the
candidates. The 108 paired cases use exact conservative volume
means, analytic forcing and integrated exact face rates for QUAD
$N=8,16,32$ and $M=0.1,0.01,0.001$. Slope limiting and positivity
contraction are off in this matrix. Boundary and interior terms
are derived from signed differences of integrated face rates, which
are divided by cell volume before volume-weighted RMS. Norms of
the separately grouped terms do not add as scalars. Wall trace RMS
uses revolved surface weights. In these nondimensional fixtures
$\rho_{\rm ref}=a_{\rm ref}=1$ and $U_{\rm ref}=M$, so the pressure
reference is $M^2$. The previous QUAD $N=16$ SLAU2 point and the
maintained five-flux dataset provide an independent historical
anchor. The unadjusted executable matches the archived baseline
frozen diagnostics byte for byte.
[Five-flux comparison](EulerNumericalFluxComparison.md)
· [Manufactured profiles and exact rates](../verification/compressible/support/EulerAllMachReference.hpp)

| Fit at N=16, M=0.001 | Axial boundary RMS, shared | Rusanov total / interior | SLAU2 total / interior | AUSM+-up total / interior | Wall normal speed RMS | Wall pressure trace RMS / M² |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Historical | 62.968 | 73.669 / 58.966 | 62.963 / 0.01590 | 62.945 / 0.04432 | 1.115e-5 | 0.003114 |
| Reflected | 31.484 | 60.583 / 51.915 | 31.484 / 0.01296 | 31.484 / 0.01872 | 5.601e-6 | 0.003119 |
| Soft | 35.759 | 61.931 / 52.393 | 35.758 / 0.01322 | 35.756 / 0.02129 | 6.345e-6 | 0.003119 |
| Exact | 0.01719 | 53.518 / 53.518 | 0.02299 / 0.01252 | 0.03273 / 0.02645 | 0 | 0.003121 |

The soft fit reduces the frozen SLAU2 boundary contribution by
43.2% at the decision point, above the prespecified 20% threshold.
For SLAU2 at $M=0.001$ across $N=8,16,32$, the historical axial
boundary RMS is 120.22, 62.97 and 26.24. The soft values are 67.42,
35.76 and 14.97. At fixed grid the soft and reflected values rise
roughly tenfold per decade of decreasing Mach. Normal velocities
scale with $M$ while the pressure trace error scales with $M^2$.
The wall acoustic term amplifies the normalized velocity error by
a factor proportional to $1/M$ at fixed mesh. For a smooth field
with normal trace error of order $M h^2$, the contribution to a
wall-cell rate has scale $h/M$ after normalization. An $O(h)$
volume fraction at the walls would yield $h^{3/2}/M$ in the global
RMS. The observed coarse-to-fine wall RMS orders for soft are about
0.92 and 1.26. These are frozen defects on these grids, without
an observed order claim for evolved solutions. The exact branch
removes this particular Mach amplification in the tested end-wall
term. The radial momentum defect still includes the cylindrical
wall, whose closure and reconstruction constraints were outside scope.

## Acoustic and finite-time checks

The comparison uses SLAU2 on the historical 32 by 2 QUAD tube
with amplitude $10^{-6}$ and 512 SSP-RK2 steps to $t=0.5$ for
the standing wave. Its linear reference has $a_0=1$, pressure
proportional to $\cos(\pi x)\cos(\pi t)$, and axial velocity
proportional to $\sin(\pi x)\sin(\pi t)$. The alternating
test uses the parity basis for every row in the table. The
older Constant-basis alternating result is a separate control.
The reflected-pulse test places an initially leftgoing compact
pulse at $x=0.31$. It samples $p'-u_x$ on incidence and $p'+u_x$
on return at the interior probe $x=4.5/32$, where $\rho_0a_0=1$.
It reports both the characteristic peak ratio and square root
of the time-integrated squared-amplitude ratio, plus the
difference between the measured energy-centroid delay and the
linear travel delay $2x$. An interior probe avoids measuring a
unit reflection that follows tautologically from the imposed trace.
The pulse ratios include propagation and discretization losses
along both legs. They are comparative observables on this tube.

| Fit or control | Standing pressure RMS / A | Standing axial velocity RMS / A | Alternating axial RMS / A at final time | Reflected/incident energy-amplitude factor | Peak ratio | Delay error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Historical | 7.53e-4 | 4.73e-4 | 0.6766 | 0.9210 | 0.8258 | -0.00149 |
| Reflected | 8.25e-4 | 8.54e-4 | 0.7528 | 0.9274 | 0.8426 | -0.00634 |
| Soft | 7.55e-4 | 4.74e-4 | 0.6789 | 0.9215 | 0.8277 | -0.00209 |
| Exact | 1.00e-3 | 2.63e-3 | 0.9948 | 0.9367 | 0.8576 | -0.01085 |
| Trace pressure | 9.83e-4 | 3.24e-3 | 1.0529 | 0.9672 | 0.9026 | -0.00335 |

The soft fit passes the standing, alternating, pulse and
corner screens. It introduces a small radial response on QUAD
because the radial weights in the two point rows can vary with
ring. The standing radial velocity RMS divided by amplitude is
$8.67\times10^{-6}$ and the alternating value is 0.00175 for
soft, with the historical radial values near $10^{-11}$ on this
scale. This is a measurable loss of exact invariance for the
soft prototype. Reflected and exact fail the standing velocity,
alternating damping and pulse-delay screens. The apparently
better peak reflection of trace pressure coexists with a worse
standing-wave error and an alternating velocity that persists.
The native exact fit still changes the interior trace and pressure
reconstruction, so these two failed controls need not match.

The corner test uses a closed 8 by 8 TRI or TRI/QUAD tube with small
radial seeds in the end/axis corner cells. At $t=0.125$ the
radial velocity RMS over seed amplitude is 0.02949 for historical
TRI and 0.03000 for soft, and 0.02265 versus 0.02302 for hybrid.
The limits bound behavior on these setups and times. They do
not establish a stability spectrum or a guarantee on arbitrary
meshes. The historical axis-corner support is retained.
[Axis-corner qualification](AxisymmetricEulerAxisCorner.md)

A follow-up was specified after the acoustic screen and before
running it. The historical and soft reconstructions evolve the
same closed MMS means with the same analytic forcing, SLAU2 and
256 matched SSP-RK2 steps to $t=0.125$. All four short comparisons
improve pressure and both velocity norms with soft.

| N | Mach | Pressure RMS / M², historical → soft | Axial velocity RMS / M, historical → soft | Radial velocity RMS / M, historical → soft |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 0.01 | 0.712 → 0.565 | 0.005444 → 0.004674 | 0.006407 → 0.006232 |
| 8 | 0.001 | 7.100 → 5.643 | 0.005452 → 0.004669 | 0.006411 → 0.006239 |
| 16 | 0.01 | 0.2093 → 0.1737 | 0.001973 → 0.001619 | 0.001720 → 0.001627 |
| 16 | 0.001 | 2.085 → 1.733 | 0.001979 → 0.001621 | 0.001722 → 0.001631 |

The pressure errors still rise by about one decade per decade of
falling Mach at fixed grid. The time windows and single matched step
per grid support a comparison of errors here. They leave the
converged stationary solution and the isolated spatial order open.

## R3 and admissibility

In the TRI/hybrid frozen slice, default Nishikawa R3 with Vertex
bounds changed the axial terms only slightly. ConservativeContraction
was enabled and did not activate there. For an exact zero trace,
rescaling the axial slopes about their fixed mean by $\theta$
changes the trace to $(1-\theta)\mu$. In the frozen exact branch the
largest normal speeds with R3 were $1.37\times10^{-12}$ (TRI) and
$2.76\times10^{-12}$ (hybrid), while their unlimited counterparts
were at roundoff. The nonuniform degree of limiting across components
also changes pressure, even when each conservative mean stays fixed.

A deliberately energetic stress case with admissible means
$(1,0.8,0,0.6)$ on a closed tube exposes the stronger incompatibility.
The exact wall fit would send a point past its admissible kinetic
energy. Active contraction repairs eight cell reconstructions and
the final end trace has maximum normal speed 0.505. The axis parity,
conservative means and shared flux ledger remain protected. Exact
wall compatibility and strong positivity cannot be claimed together
with the current mean-centered scaling. A future constrained
reference would need its own feasibility analysis. Neither limiter
nor positivity algorithm was changed.
[R3 bounds](EulerNishikawaR3Bounds.md)
· [Conservative positivity](EulerConservativePositivity.md)

## Cost and design for later Navier–Stokes work

A serial Release probe on local P-core CPU 4 uses 32 by 32 QUAD,
five rotating repeats of 101 reconstructions and assemblies.
The medians are 27.7 µs for the existing fit, 0.14 µs for the
soft update and 1366–1367 µs for historical and soft traced
assemblies. The differences in assembly time are within the
observed run-to-run spread. Soft setup adds about 132 µs,
including temporary quadrature work, and stores 3,584 bytes
of map entries for 64 affected cells on this grid. The heap counter
interposes the normal and aligned C++ allocation operators at link
time. It records 11 calls during soft setup and zero during the
repeated fit/update and traced-assembly loops. The timing breakdown
measures the probe with tracing and excludes I/O. It gives no
end-to-end application speedup.

Only the traced verification assembly accepts a coefficient
adjustment. It calls it before the unchanged limiter and positivity
implementation. It also exposes a short-lived view of the actual
assembled coefficients for diagnostics. The historical untraced
template does not call the adjustment and owns no extra wall-fit
storage. The fit preparation reads the same moments and normal
matrix as the existing WLS. The appendix scripts and source
identify the cost and preparation breakdown.
[Spatial operator](../include/cfd/compressible/spatial/detail/AxisymmetricEulerSpatialOperator.hpp)
· [Axial fit preparation](../verification/compressible/support/EulerAxialWallFit.hpp)

Geometry, weighted moments, cell ownership, rank diagnostics,
the local fit and the separation between row construction and
solution are suitable building blocks for an eventual shared
compressible discretization. Axial momentum impermeability
itself is specific to the convective representation in this
study. With no-slip or thermal conditions, boundary rows and
possibly neighboring value extensions require compatible velocity
and temperature data. Moving walls can couple momentum and
density. Viscous velocity/temperature derivatives need a physical
gradient contract and their own verification. The convective R3
or positivity-scaled coefficients cannot be assumed to provide
the required viscous gradients. A parity coefficient in $r^2$
is not a physical radial derivative. Axis limits of $u_r/r$,
stress and thermal terms, conditioning on strongly anisotropic
stencils and sufficient near-wall support remain separate
extension problems. No additional storage or work is required
on the Euler path for future viscous physics.
[Numerical architecture](NumericalArchitecture.md)

## Reproduction and decision

Configure with the pinned CMake, GCC Release, BUILD_TESTING and
BUILD_VERIFICATION enabled. Build the two pilots and run the
case selectors through finite external guards. Each scientific
experiment in this study ran serially. The archived scripts
document the same options and monotonic budget enforcement.

~~~bash
archive=output/verification/euler-wall-compatible.byxEMzo2
build="$archive/release"
timeout -k .3s 8s "$build/cfd_euler_axial_wall_reconstruction" local
timeout -k .3s 8s "$build/cfd_euler_axial_wall_reconstruction" frozen
timeout -k .3s 8s "$build/cfd_euler_axial_wall_reconstruction" interaction
timeout -k .3s 12s "$build/cfd_euler_low_mach_wall_dynamics" compatible
timeout -k .3s 8s "$build/cfd_euler_low_mach_wall_dynamics" corners
timeout -k .3s 12s "$build/cfd_euler_low_mach_wall_dynamics" mms
~~~

Six targeted GCC Release CTests and three pinned Clang ASan/UBSan
CTests passed. Under ASan/UBSan the historical, reflected, soft
and exact acoustic tests also completed, as did the standing and
alternating trace-pressure diagnostics. The 39-second process guard
interrupted the last sanitizer trace-pressure pulse. An isolated
3.61-second run of that same pulse completed under ASan/UBSan.
The archive retains both runs. Pinned clang-format, Python syntax checks and the blocking
clang-tidy rules on the four edited or added translation units
passed. The scoped tidy rerun follows an explicit lifetime fix for
the verification callback owner identified by the first check.
The 120-second executable and separate 120-second static analysis
budgets are recorded in the archive, with isolated compilation
outside those budgets. The complete project CTest suite was outside
the targeted check. The preceding five GitHub Actions jobs on
7cabe05 passed.

The archive includes diagnostic CSVs, cost data, the two protocols,
before/after SHA-256 and mode checks, and historical-manifest checks.
The historical outputs and the five-flux dataset retain their bytes.
[Baseline GitHub Actions run 49342659344](https://github.com/RakTheAlligator/CFD_solver/actions/runs/49342659344)

**Decision A.** The soft constraints are sufficiently qualified for
further experimental transient and stationary studies of axial end
walls. They reduce the dominant boundary error in the closed MMS,
pass the prespecified acoustic and corner screens, and reduce the
short-time MMS errors. The Mach amplification remains, and the soft
rows introduce a small radial signal in nominally axial acoustic
fields. A next experiment should test whether that signal and the
residual wall error can be reduced together on an additional grid
without losing the measured phase and alternating-mode damping.
Reflection-only and exact fits remain diagnostic comparisons.
