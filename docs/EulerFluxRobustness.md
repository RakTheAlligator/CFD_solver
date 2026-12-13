# HLLC admissibility and transverse errors in axisymmetric Euler

Rusanov remains the reference. This study leaves the production fluxes,
time integrators, reconstruction, positivity mechanism and boundary
closures unchanged. It adds verification-only diagnostics and runs.
The previous validation is summarized in [EulerHllc.md](EulerHllc.md).

## Intermediate-state admissibility

In the subsonic branch of the implemented HLLC flux, the common model
pressure \(p^*\) comes from equating the normal momentum jump relations.
The conservative star energy gives a separate thermodynamic
pressure \(p(U_K^*)=(\gamma-1)I_K^*\). An input trace first passes
the gas EOS. HLLC then checks the fan ordering and its numerical
resolution, the model pressure, both conservative star states, and
the representability of the output. A trial update is checked by the
transient solver with the actual geometric and additional sources.
An accepted mean is a different object from a star state.

With \(\delta=S_M-u_{n,K}\), \(A=S_K-u_{n,K}\), and
\(b=A/(S_K-S_M)>0\), the internal energy in the star state is
\[
  I_K^*=b\,\left(I_K+\frac{\rho_K}{2}\delta^2+
                   \frac{p_K}{A}\delta\right).
\]
The term in parentheses is at least
\(I_K-p_K^2/(2\rho_K A^2)\). The local acoustic bounds ensure
\(|A|\ge a_K\) in exact arithmetic, so this lower bound is at least
\(p_K/(\gamma-1)-p_K/(2\gamma)>0\). The argument assumes admissible
input, an ordered fan and the calorically perfect gas EOS. It says
nothing about floating-point overflow, the sign of \(p^*\), or the
positivity of an axisymmetric finite-volume update. In particular,
a geometric source can change radial momentum without providing the
energy to sustain it. The exact isolated-wave and positive-conservation
results of Batten et al. refer to their choice of waves and discretization.
They do not turn this star-state calculation into a positivity theorem
for the present discretization. [Batten et al. (1997)](https://epubs.siam.org/doi/10.1137/S1064827593260140)

For \(\rho_L=\rho_R=1\), \(p_L=p_R=0.4\), \(u_{n,L}=-U\),
\(u_{n,R}=U\), \(a=\sqrt{0.56}\), and \(\gamma=1.4\), the local
bounds give \(S_L=-U-a\), \(S_R=U+a\). The Roe estimate is
\(\tilde u=0,\ \tilde a=\sqrt{0.56+0.2U^2}\). It lies strictly
inside the local envelope for both tested values of \(U\), so the
specified waves are exactly those of the implementation. Symmetry gives
\(S_M=0\). Across the left acoustic wave, the mass and energy
Rankine–Hugoniot relations give
\[
 \rho^*=\frac{a}{U+a},\qquad
 (\rho E)^*=\frac{a[p/(\gamma-1)+U^2/2]-pU}{U+a},\qquad
 p^*=p-Ua.
\]
There is no star kinetic energy in this axial test. The negative
model pressure starts at \(U>p/a=a/\gamma\), well below the exact
vacuum threshold \(U=2a/(\gamma-1)\) of the symmetric Euler solution.
The independent algebra and the production policies give:

| \(U\) | \(S_R\) | \(\rho^*\) | model \(p^*\) | EOS \(p(U^*)\) |
|---:|---:|---:|---:|---:|
| 2 | 2.748331 | 0.272286 | −1.096663 | 0.210309 |
| 2.5 | 3.248331 | 0.230374 | −1.470829 | 0.256977 |

Positive model pressure is therefore **stricter than star-state
admissibility and is unnecessary for evaluating the algebraic flux**.
With \(S_M=0\), the HLLC vector is \([0,p^*,0,0]\) along the axial
normal. This is a negative normal stress in the model, not the physical
traction of either admissible star state. The Rusanov fallback computes
the **same complete flux and spectral speed on these symmetric pairs**.
In fact its normal momentum flux is \(U^2+p-(U+a)U=p-Ua\).
A negative numerical momentum flux by itself therefore identifies
neither an inadmissible mean nor a failure unique to HLLC. The equality
does not extend to an arbitrary pair of traces later in the evolution.
The exact perfect-gas solution used in the reduction is independent of
either numerical flux. [Clawpack Riemann Book](https://www.clawpack.org/riemann_book/html/Euler.html)

The guard is retained as a domain restriction of the current experimental
HLLC model. Strict runs intentionally stop at this exclusion. The explicit
fallback provides a separate trajectory with observable switches and its
existing admissibility checks. The guard does not prevent negative
numerical stress under fallback. The symmetric counterexample removes a
possible *mathematical* justification for the guard, but does not establish
the robustness of removing it on asymmetric traces, or in conservative
updates with source terms. No change to the admissibility criterion was made.

## Radial residual and inclined faces

For a radially independent axial field with \(u_r=0\), the continuum
radial rate is zero even when the axial equations have a nonzero residual.
Over a meridional polygon the outward radial momentum flux is
\(\oint 2\pi r\,p(x)n_r\,ds=2\pi\int p(x)\,dx\,dr\). This is
the axisymmetric pressure source, by the divergence theorem applied
to \(rp(x)\). The identity also applies to cells touching the axis,
whose axis face has zero revolved area.

At an interior quadrature point with zero radial momentum on both sides,
Rusanov's radial diffusion jump vanishes:
\[
 F^r_{\mathrm{Rus}}=n_r(p_L+p_R)/2.
\]
For a subsonic HLLC face, conserving the tangential velocity gives
\[
 u^*_{r,K}=u_{r,K}+(S_M-u_{n,K})n_r,\qquad
 F^r_{\mathrm{HLLC}}
   =n_r\,[p^*+\rho_K^* S_M(S_M-u_{n,K})].
\]
The excess relative to Rusanov has a model-pressure and a transport
contribution. The independent single-face probe uses equal axial velocity
0.4, equal density 1 and pressures 1.2 and 0.8. The local bounds dominate
and \(p^*=1\), so this experiment isolates the transport contribution.
On \(n=(0.6,0.8)\) it is \(+0.04350\), and on \((-0.6,0.8)\)
it is \(-0.01201\), where the other star branch is selected. An axial
normal has \(n_r=0\), giving zero radial flux. On a radial normal
the exact same-axial-position traces coincide on the fields below.
If they differ because the two numerical polynomials differ, there can
be a nonzero HLLC transport term there as well (0.02128 in the deliberately
unequal single-face probe). An exactly axial initial velocity therefore
does not prevent a normal Riemann solver from transporting radial momentum
on an inclined face. The formula is an expected property of the method.

### Frozen projection and decomposition

Five axial fields on \(0\le x,r\le1\) use the following components
with \(u_r=0\). Conservative means use independent Duffy/Gauss
integration with physical weight \(2\pi r\). The source reference uses
planar \(2\pi\,dx\,dr\), and the face reference uses nine-point segment
Gauss integration with \(2\pi r\,ds\). The polynomials are in the exact
integration range. The pressure and internal-energy-density profiles
cannot be independent for a perfect gas. The internal case varies
specific internal energy together with density.

| Profile | \(\rho\) | \(u_x\) | \(p\) |
|---|---|---|---|
| Density | \(1+0.3x+0.1x^2\) | 0.4 | 1 |
| Velocity | 1 | \(0.4+0.5x+0.2x^2\) | 1 |
| Pressure | 1 | 0.4 | \(1+0.3x+0.15x^2\) |
| Internal | \(1+0.2x\) | 0.4 | \((\gamma-1)\rho(2.2+0.4x-0.15x^2)\) |
| Coupled | \(1+0.4x+0.1x^2\) | \(0.4+0.5x+0.2x^2\) | \(1+0.2x+0.2x^3\) |

The pilot compares the traced production source and face integrals to the
analytical integrals. Evaluating analytical pressure with the production
rules isolates the quadrature errors. Evaluating the central pressure on
the actual reconstructed traces isolates their pressure error. The remaining
interior defect is the numerical flux's difference from that central term.
Boundary closure errors are computed relative to the interior trace's
physical radial flux. Full face errors are also accumulated by face
orientation, with boundary faces in a separate bin. In constant mode the
source quadrature comparison uses the meridional centroid to separate the
point-rule error from the pressure of the conservative mean. The actual
production source still uses that conservative mean. The independent
radial balance, reconstruction with exactly zero radial momentum,
decomposition closure, and the Rusanov central-pressure identity are
checked for every run. Entries below are volume-normalized \(L_\infty\),
not absolute integrated face defects.

| Coupled, \(16\times8\) | Constant Rusanov / HLLC | Parity Rusanov / HLLC | Parity + R3 Rusanov / HLLC |
|---|---:|---:|---:|
| QUAD | both \(1.93\,10^{-15}\) | both \(1.94\,10^{-15}\) | both \(2.23\,10^{-15}\) |
| TRI | 0.215 / 0.457 | 0.0170 / 0.0169 | 0.0887 / 0.1767 |
| Reversed TRI | 0.214 / 0.265 | 0.0157 / 0.0163 | 0.1737 / 0.1773 |
| Hybrid | 0.0936 / 0.255 | 0.00791 / 0.00834 | 0.0419 / 0.141 |

Projected means on triangles encode different axial distributions;
even constant reconstruction can present different states on a diagonal.
For the velocity-only TRI profile, constant Rusanov gives
\(1.57\,10^{-4}\) (including the pressure of the kinetic-energy mean)
and HLLC gives 0.106. A common underlying pressure is insufficient to
remove this mechanism. Without R3, parity reconstruction largely closes
the gap between fluxes on the coupled profile. In the density-only
TRI case the constant and unlimited parity rates are at roundoff;
with R3 they reach \(8.69\,10^{-4}\) and \(8.24\,10^{-3}\) for
Rusanov and HLLC. Component-dependent slope changes can destroy the
relation between density, axial momentum and energy that keeps pressure
constant. The frozen runs trigger no positivity corrections.
On the density-only ordinary TRI profile, the largest spread among even
component coefficients in the same cell is 0.729. Across an interior face,
the largest density- and axial-momentum-coefficient jumps are 0.447 and
0.111, respectively. On the coupled hybrid profile the maximum axial
momentum and energy coefficient jumps are 0.992 and 0.998. The same
coefficients feed both numerical fluxes on a frozen field.

On the ordinary TRI coupled grid with parity and R3 at \(16\times8\),
the analytical face and source quadrature defects are \(1.30\,10^{-5}\)
and \(2.17\,10^{-6}\), well below the trace-pressure and HLLC-flux terms.
The HLLC excess relative to the same central trace pressure is 0.0986.
For reversed TRI the excess is 0.1927 and cancels other terms partially;
a lower total defect does not imply a lower flux defect. Boundary
closures themselves agree with the physical radial flux of their
interior traces to roundoff. Boundary *trace* and stencil errors can
still contribute substantially. Between \(16\times8\) and \(32\times16\)
on the coupled TRI, the R3 \(L_\infty\) rate stays near 0.088–0.089
with Rusanov and 0.177–0.180 with HLLC. The polynomial quadrature error
falls by a factor of four. On rectangular QUAD, compatible source
abscissae and matching radial-face traces give cancellation at roundoff
for all five frozen profiles. These are frozen residuals, not time-evolved
solution errors. [Earlier pressure quadrature checks](EulerPressureQuadratureAndR3Frontiers.md) · [Earlier axis corner checks](AxisymmetricEulerAxisCorner.md)

## Double rarefaction at matched times

New matched runs keep the archived Riemann data, D configuration
(parity, vertex-bound R3, positivity, SSP-RK2), and
\(\Delta t \le 0.01/N_x\). Each grid is advanced to exactly
\(t=0,0.0125,0.025,0.05\), using the same snapshot targets.
The existing archives supply the fixed-\(N_r=4\) QUAD and hybrid
controls and earlier TRI comparisons. Their intermediate times are
retained as recorded. Physical norms weight the cell errors by
revolved volume, and the axial reference uses independent projected
conservative means. The radial reference is zero. Use
\(\rho_0=1,\ a_0=\sqrt{0.56}\) to scale \(u_r\) and \(m_r=\rho u_r\).
The table gives unscaled values in the fixture units. Scaled histories,
axial errors, signed maxima and locations are in the CSV files.

| Hybrid at \(t=0.05\) | \(\|u_r\|_1\) R / H | \(\|u_r\|_2\) R / H | \(\|u_r\|_\infty\) R / H | \(\|m_r\|_\infty\) R / H |
|---|---:|---:|---:|---:|
| \(32\times4\) | .003703 / .006316 | .009281 / .019991 | .04773 / .17755 | .009341 / .009013 |
| \(64\times8\) | .002950 / .005107 | .007725 / .017755 | .06077 / .18833 | .008282 / .008072 |
| \(128\times16\) | .001950 / .002822 | .005803 / .012848 | .05898 / .21322 | .005531 / .005418 |

H uses HLLC with Rusanov fallback throughout this table. The axial and
radial directions are refined together, unlike the fixed-\(N_r\) historical series.
All three \(m_r\) norms and the integral norms of \(u_r\) decrease, while
the HLLC velocity maximum increases to \(0.285\,a_0\) at the finest level.
Its final location is \((x,r)=(0.4870,0.9167)\), close to the seam and
outer wall, with local \(\rho\approx0.00392\). The velocity peak
already reaches 0.27275 at \(t=0.025\) on this grid. The maximum
radial momentum is instead near \((0.3620,0.9792)\).
The low density amplifies velocity for a given momentum. The observed
behaviour shows convergence in integrated norms over these levels,
with an unresolved local velocity error. No uniform error order or
instability exponent follows. At this finest time and mesh the
density \(L_1\) is 0.008764 for Rusanov and 0.008459 for HLLC;
the axial-velocity \(L_1\) is 0.04201 and 0.03535, respectively.
The axial-velocity maximum error increases from 0.445 to 0.576.

Halving the cap at \(64\times8\) changes the final HLLC velocity
peak from 0.18833 to 0.18721 (0.59%) and its \(L_2\) by 0.10%.
The Rusanov peak changes from 0.060771 to 0.060764. The two
uniform TRI diagonal orientations at \(64\times8\) give the same
radial norms to reported precision in the symmetric fixture, with
reflected peak locations. Their HLLC peak is 0.1081, versus 0.07885
for Rusanov, and below the HLLC hybrid peak. The fixed matched caps
therefore leave the leading mesh and flux dependence visible.

At \(64\times8\) hybrid, the final R3 snapshot activates 460 of
768 cells for Rusanov and 450 for HLLC. At the seam it activates
23 of 24 and 24 of 24. Across accepted advancing stages there are
3,469 versus 4,301 positivity repairs, including 1,314 and 1,515
invalid source traces, respectively. All 913 HLLC fallback points
are caused by the model pressure. Across the three hybrid resolutions
there are 426, 913 and 1,697 such points. The accepted minimum density
on \(128\times16\) is \(7.17\,10^{-4}\) with HLLC, versus
\(6.81\,10^{-3}\) with Rusanov. Each of the new runs uses the bounded
step count and accepts all advancing steps. Matched double-rarefaction
energy balance defects are at most \(1.76\,10^{-15}\) per step and
\(3.04\,10^{-15}\) cumulatively. Accepted counters and locations
are in the raw histories. [Archived discontinuities](EulerDiscontinuityQualification.md) · [Positivity contracts](EulerConservativePositivity.md)

A small paired experiment uses the \(64\times8\) hybrid grid and
sets \(u_r=10^{-6}a_0\sin(2\pi r)\) at meridional cell centers in
the first column to the right of the seam. The density and pressure
are unchanged. The two trajectories are compared at the same physical
times and on the same cells. Relative to the initial maximum
dimensionless seed \(9.24\,10^{-7}\), the paired maximum radial
velocity difference at \(t=0.05\) is 1.35 times the seed with Rusanov
and 4.41 times with HLLC. These differences are small next to the
unseeded mesh-induced radial field, whose maxima are orders of
magnitude larger. This shows a finite-time sensitivity for this
seed, alongside substantial deterministic discretization forcing.
The limited trajectories need not be differentiable; this experiment
cannot diagnose a general linear instability or establish uniform
convergence in the low-density region.

## Independent aligned Mach-six shock

The standing shock starts at \(x=0.5\), on an interior face of
a rectangular \(48\times16\) grid. The upstream state has
\(\rho_1=u_1=1,\ p_1=1/(36\gamma)\).
The downstream state uses
\(d=(\gamma+1)36/[(\gamma-1)36+2]\),
\(\rho_2=d,\ u_2=1/d,\ p_2=p_1+1-1/d\).
The reducer independently checks equality of mass, momentum and energy
flux and the cell means at initialization. Boundary conditions are
fixed supersonic inlet, pressure outlet at \(p_2\), axis and slip wall.
The seed is a cell pressure multiplication by
\(1+10^{-6}\cos(15\pi r)\) in the first downstream column only,
evaluated at each meridional cell center. The sampled maximum
relative seed is \(9.95\,10^{-7}\). Density and velocity are unchanged.

Each seeded run is paired with its unseeded numerical trajectory.
A uses constant reconstruction and forward Euler. C uses unlimited
parity and contraction with SSP-RK2, and D adds R3. At common sample
times \(0,0.06,0.12,0.24\), the radial difference is scaled by \(u_1=1\).
The front position in each radial row is the pressure midpoint
crossing nearest \(x=0.5\), interpolated between axial cell centers.

| Scheme/flux | \(\|\delta u_r\|_\infty\) at 0.06 | at 0.12 | at 0.24 |
|---|---:|---:|---:|
| A Rusanov | \(1.01\,10^{-8}\) | \(6.11\,10^{-9}\) | \(2.09\,10^{-9}\) |
| A HLLC strict | \(1.37\,10^{-8}\) | \(1.24\,10^{-8}\) | \(1.06\,10^{-8}\) |
| C Rusanov | \(3.22\,10^{-6}\) | \(1.52\,10^{-6}\) | \(5.15\,10^{-7}\) |
| C HLLC strict | \(6.63\,10^{-6}\) | \(9.17\,10^{-6}\) | \(1.13\,10^{-5}\) |
| D Rusanov | \(2.17\,10^{-8}\) | \(1.33\,10^{-5}\) | \(7.30\,10^{-6}\) |
| D HLLC strict | \(2.08\,10^{-8}\) | \(4.65\,10^{-8}\) | \(4.66\,10^{-8}\) |

C HLLC grows at the observed post-initial times, D HLLC remains
bounded at the displayed scale, and D Rusanov exhibits a transient
increase. Some of the differences come from loss of axis invariance
on the unseeded numerical trajectories. C and D differ only by R3;
these tests do not isolate the effect of only one design change
between A and C. The largest paired front-marker shift across these
six tests is \(4.97\,10^{-7}\), about \(2.4\,10^{-5}\) axial cells.
The unseeded front also drifts axially as it spreads, in particular
by 0.00474 for D Rusanov and 0.00265 for D HLLC at final time.
Neither the front measurements nor the radial differences establish a
carbuncle. This is one aligned shock, one transverse mode and a short
time interval; it is separate from the TRI/hybrid double rarefaction.
[Quirk, NASA/ICASE report](https://ntrs.nasa.gov/citations/19930015894)

## Decision, cost and reproducibility

Keep HLLC experimental and keep its current explicit fallback. The
contact-resolution advantage from the earlier work remains, with new
evidence of local radial amplification in a thin low-density region.
These tests do not demonstrate a need to add HLLE immediately.
An HLLE comparison would be relevant as a deliberately dissipative
reference for low-density updates. It would still leave the
axisymmetric source and geometric trace mismatch to qualify.
A shock-specific stabilizer would require reproducible growth and
front distortion over grid, mode and time variations. The present
evidence does not support selecting one now. Future nonstructured-mesh
work can target reconstruction and face–source consistency before
imposing a radial-invariance requirement on general cells.

Work on stationary order two can proceed in a separate Rusanov-based
scope, starting with smooth verification. This study supplies no
qualification of a stationary second-order solver. Residual and
convergence criteria, boundary sampling, source balance and admissible
steady iterates need separate verification. The local HLLC error
and the R3 smooth-boundary results should not become acceptance
criteria for an unbuilt stationary implementation.

In GCC Release the frozen matrix takes about 0.7 s. On \(64\times8\)
hybrid the D advancement takes 1.77 s with Rusanov and 1.86 s with
HLLC and fallback, and at \(128\times16\) it takes 14.09 and 13.71 s.
These one-run times include the production update and its assemblies
and exclude CSV reduction and compilation. They do not measure an
equal-error performance comparison.

~~~bash
b=.quality-tools/build/gcc-release
.quality-tools/cmake-4.5.1/bin/cmake --build "$b" --parallel 4 \
  --target cfd_axisymmetric_euler_radial_flux cfd_axisymmetric_euler_discontinuities
out=$(mktemp -d output/verification/euler-flux-robustness-recheck.XXXXXXXX)
timeout --kill-after=.25s 12s "$b/cfd_axisymmetric_euler_radial_flux" > "$out/frozen.csv"
timeout --kill-after=.25s 10s "$b/cfd_axisymmetric_euler_discontinuities" \
  double D 64 8 hybrid 1 --snapshots matched --flux hllc --hllc-fallback rusanov \
  > "$out/double-D-64-hybrid-1.csv"
timeout --kill-after=.25s 10s "$b/cfd_axisymmetric_euler_discontinuities" \
  standing-shock-seeded D 48 16 quad 1 --flux hllc > "$out/standing-shock-seeded-D.csv"
~~~

The full input matrix, budgets, archived references, reduction commands
and results are under <code>output/verification/euler-flux-robustness.Qjt3Bauw</code>.
The reducer <code>verification/compressible/analyze_axisymmetric_euler_flux_robustness.py</code>
uses the archive layout <code>rusanov/</code>, <code>hllc/</code> and
<code>shock/</code>. Raw and reduced CSVs preserve the matched physical
times, locations, correction and fallback counts, and balances.
The archive's <code>matrix.sh</code> and <code>followup.sh</code> run the
input cases and reduction using the shared elapsed-time guard with both
historical archive paths. Copy those two scripts, the guard, and the plot
script to a fresh evidence directory before replaying.

The two pilots build with GCC Release and Clang 23.1.7 ASan/UBSan.
Five selected Release CTest entries passed. The frozen probe and small
standing-shock and seeded double-rarefaction instances passed under
ASan/UBSan. Repository-wide clang-format and the Python syntax check
passed. The two changed C++ translation units passed the blocking
clang-tidy rules; the advisory diagnostics remain visible in the logs.
The cumulative guarded numerical, reduction and test process time was
99.26 s. The separate targeted clang-tidy total was 19.06 s elapsed,
including the initial pass and rechecks. The historical QUAD Rusanov
replay reproduced 1,863 non-timing records exactly. All verified
historical archives kept their recorded hashes. No general test, F4,
or new broad tube campaign was used.
