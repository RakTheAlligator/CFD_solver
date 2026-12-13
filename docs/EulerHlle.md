# Experimental HLLE for axisymmetric Euler

The initial qualification uses HLLE as the primary interior flux in
the transient discontinuity and Sod pilots and as an explicit HLLC
rescue. Rusanov remains the reference. See the
[user integration](AxisymmetricEulerHlleIntegration.md) for the exposed
transient and stationary combinations.

## Two-wave model

Let $U=(\rho,m_x,m_r,E_v)$, $u_n=\boldsymbol u\cdot\boldsymbol n$
for a unit normal pointing from left to right, and

$$
F(U;\boldsymbol n)=\big(\rho u_n,\ \boldsymbol m u_n+p\boldsymbol n,\ (E_v+p)u_n\big).
$$

The HLL family approximates the fan by two waves and one conservative
intermediate state. This implementation uses Einfeldt's estimates from
equations (4.5a–b) of the 1991 paper.

$$
S_L=\min(u_{nL}-a_L,\widehat u_n-\widehat a),\qquad
S_R=\max(u_{nR}+a_R,\widehat u_n+\widehat a).
$$

The local terms use the left acoustic speed on the left and the right
acoustic speed on the right. The existing HLLC includes both local
spectra in its fan envelope and also resolves a middle wave. The
contact and shear waves are diffused by the two-wave HLLE model.
HLLEM adds an antidiffusive correction to linearly degenerate fields.
The present implementation has no HLLEM or all-Mach correction.
[Einfeldt (1988)](https://doi.org/10.1137/0725021) ·
[Einfeldt, Munz, Roe and Sjögreen (1991)](https://doi.org/10.1016/0021-9991(91)90211-3) ·
[Clawpack, Approximate Euler solvers](https://www.clawpack.org/riemann_book/html/Euler_approximate.html#hlle-solver)

Use Roe weights $w_K=\sqrt{\rho_K}/(\sqrt{\rho_L}+\sqrt{\rho_R})$
on **both** velocity components and total enthalpy. The weighted
variance identity gives

$$
\widehat H-\tfrac12|\widehat{\boldsymbol u}|^2
=\sum_{K=L,R} w_K \frac{a_K^2}{\gamma-1}
 +\tfrac12 w_Lw_R|\boldsymbol u_R-\boldsymbol u_L|^2.
$$

The implementation takes the square root after multiplying through by
$\gamma-1$. This form avoids the subtraction of a large kinetic
energy from the mean enthalpy. The normal and gas inputs are validated
before this calculation. HLLE shares the EOS, physical flux and Roe
acoustics with the existing kernels.

The upwind branches use $F_L$ for $S_L\geq0$ and $F_R$ for
$S_R\leq0$. Otherwise

$$
\widehat F=\frac{S_RF_L-S_LF_R+S_LS_R(U_R-U_L)}{S_R-S_L},
\qquad
U^*=\frac{S_RU_R-S_LU_L-(F_R-F_L)}{S_R-S_L}.
$$

The flux uses normalized weights and widens state differences before
arithmetic. The central state groups its mass and advective terms
before subtraction. It must remain admissible after conversion to the
conservative storage type. The diagnostic fan returns the signed
speeds at working precision and exposes $U^*$ in the central branch.
The checks reject a nonfinite or unordered fan, an inadmissible
intermediate state or unrepresentable arithmetic. Density, pressure,
velocity and the wave gap receive no floors or clipping.

For $S_L=-\lambda,S_R=+\lambda$, algebra gives
$\widehat F=(F_L+F_R)/2-\lambda(U_R-U_L)/2$.
This is Rusanov when $\lambda=\max_K(|u_{nK}|+a_K)$. The unit suite
checks the identity with an independent HLL implementation. The
configured HLLE normally chooses different speeds. At the initial
diaphragm of the historical symmetric double rarefaction, $S_L=-S_R$
and $S_R=2.5+\sqrt{0.56}$, so HLLE and Rusanov give the same local
flux. That identity need not hold on the evolved field. Reversing the
normal and exchanging the two states exchanges the speeds with opposite
signs and reverses the flux. Rotating both velocity vectors and the
normal rotates the momentum flux and preserves the scalar fluxes.

## Admissibility and integration

For physical ideal-gas inputs and exact arithmetic, write
$D=S_R-S_L$, $\alpha_L=u_{nL}-S_L\ge a_L>0$ and
$\alpha_R=S_R-u_{nR}\ge a_R>0$. The combined state is
$(\alpha_L W_L+\alpha_R W_R)/D$, where $W_L=U_L+(0,p_L
\boldsymbol n,p_Lu_{nL})/\alpha_L$ and $W_R=U_R-(0,p_R\boldsymbol n,
p_Ru_{nR})/\alpha_R$. In each shifted state the cross term in the
kinetic energy cancels the signed energy correction. Its internal
energy density is

$$
I_K-\frac{p_K^2}{2\rho_K\alpha_K^2}
\ \ge\ \frac{p_K}{\gamma-1}-\frac{p_K}{2\gamma} > 0.
$$

Both shifted states are in the convex cone of admissible conservative
states. Their positive linear combination remains in that cone. This
local argument concerns the conservative HLL state, whose EOS
pressure is distinct from HLLC's model star pressure. The one-dimensional
first-order positivity result additionally uses a homogeneous update
with a suitable CFL restriction. It supplies no general positivity
theorem for the reconstructed axisymmetric update with geometric sources.

The spatial operator uses the same revolved face weights for the HLLE
flux and its spectral contribution. The local CFL bound is
$\max(|S_L|,|S_R|,|u_{nL}|+a_L,|u_{nR}|+a_R)$. It can exceed the
fan's largest speed, so the time-step bound covers both acoustic
input spectra even with the one-sided Einfeldt estimates. Rusanov and
HLLC keep their existing CFL definitions. Boundary closures, axis
regularity, reconstruction, positivity contraction, source quadrature
and SSP-RK2 remain on the existing paths. A trial assembly model
failure participates in transactional rejection and global step
reduction. A failure at the current accepted state is explicit.

HLLC with HLLE fallback evaluates HLLE only for a typed
`StarPressure` or `StarState` failure after both input states and the
normal have passed validation. Unresolved fan and representation
failures retain the strict HLLC outcome under this policy. The HLLE
kernel reuses the already evaluated input states. The point ledger
reports the failing HLLC reason and actual rescue flux. HLLE's own
spectral bound is used at rescued points. A failure in HLLE is
reported with both model contexts and has no second rescue policy.
Only the advancing stages of accepted updates contribute fallback
locations and reasons. Version 2 exact continuation now supports the
qualified user combinations. Its numerical identity records both the
primary flux and rescue policy.
[Checkpoint contracts](EulerContinuationCheckpoint.md)

## Verification method

The flux tests use a separate enthalpy-based Roe calculation and the
direct HLL flux and intermediate-state formula. They exercise equal
states, both upwind branches, mixed subsonic states, a stationary
contact, transverse velocity jump and rotation, a Mach 2 normal shock,
strong rarefaction, large density and pressure ratios, small absolute
scales and high tangential kinetic energy. They also check invalid
inputs, unrepresentable fluxes and fallback failures. An asymmetric
strong expansion distinguishes the actual HLLE rescue from Rusanov,
and an unresolved fan and invalid input remain failures. The
time-integration tests verify accepted-stage provenance on the two
diaphragm faces, conservative balance and rollback on a nonrepresentable
trial flux during SSP-RK2.

The transient pilot reuses the [discontinuity verification fixtures and
reference projection](EulerDiscontinuityQualification.md), with the
pinned independent Clawpack exact solution. It compares all four
conservative means using revolution-volume-weighted $L_1$ and $L_2$
and cellwise $L_\infty$. Axial velocity and pressure are derived from
the exact projected conservative mean. Flux choice is varied at
fixed scheme, common initial means, boundary conditions, final time
and measurement times. Scheme A is constant with forward Euler.
Scheme D uses AxisParity, Vertex-bound Nishikawa R3, contraction and
SSP-RK2. A reduced half-step pressure control tests time-step
sensitivity at fixed resolution. Shock and contact widths use the
10–90% crossing criterion and remain unresolved if the crossing window
cannot isolate them.

The near-vacuum control replaces the opposing speeds in the double
rarefaction by $\mp3.70$, with $\rho_L=\rho_R=1$ and
$p_L=p_R=0.4$. Its exact center sound speed is
$\sqrt{0.56}-0.2(3.70)>0$. The exact center density and pressure
are approximately $1.711\times10^{-10}$ and $8.481\times10^{-15}$.
There is no exact vacuum. The tiny center values are distinct from
the numerical minima on the selected grid.

## Transient results

The table reports final volume-weighted density $L_1$ on the
$100\times4$ QUAD grid. The archives also give $L_1$, $L_2$ and
$L_\infty$ for all conservative variables, velocity and pressure.

| Fixture | Scheme | Rusanov | HLLC strict | HLLE |
|---|---|---:|---:|---:|
| Sod | A | 0.01059 | 0.00988 | 0.00992 |
| Sod | D | 0.00627 | 0.00481 | 0.00485 |
| Symmetric double rarefaction | A | 0.03661 | Initial model failure | 0.03329 |
| Symmetric double rarefaction | D | 0.02307 | Initial model failure | 0.02100 |
| Pressure ratio $10^5$ | A | 0.10738 | 0.09155 | 0.09348 |
| Pressure ratio $10^5$ | D | 0.06225 | 0.05787 | 0.05888 |
| Near vacuum | A | 0.04584 | Initial model failure | 0.04205 |
| Near vacuum | D | 0.02775 | — | 0.02363 |
| Lax | A | 0.03687 | 0.02819 | 0.03131 |
| Lax | D | 0.01452 | 0.01012 | 0.01161 |
| Transonic | D | 0.00672 | 0.00407 | 0.00399 |
| Isolated moving contact | D | 0.00594 | 0.00269 | 0.00522 |

Every completed trajectory has positive mean density and pressure, zero
rejected steps and zero CFL/backtracking reductions below its requested
cap. For each of the 15 matched settings, the accepted time and step
sequences coincide exactly across the completed runs. The pressure
case at half cap changes the final axial $L_1$ norms by less than
0.08% for the three fluxes. At the nominal cap, the HLLE pressure
$L_1$ for scheme D is 5.730, compared with 5.882 for Rusanov and
5.152 for HLLC. HLLE also slightly increases the velocity $L_1$ of
scheme D relative to Rusanov on that fixture. On the symmetric
rarefaction, scheme A lowers the density and energy errors while its
velocity $L_1$ increases from 0.129 to 0.136. Flux rankings depend on
the variable and the scheme.

For Sod with scheme D, pressure shock widths are 2.096, 2.174 and
2.175 axial cells for Rusanov, HLLC and HLLE. The normalized pressure
overshoots are 0.772%, 0.756% and 0.767%. The Sod contact is resolved
by the width criterion with HLLC at 3.362 cells. The moving isolated
contact resolves widths of 3.683, 2.542 and 3.490 cells, respectively.
The Lax scheme D shock widths are 1.986, 1.920 and 1.926 cells; its
pressure overshoots are approximately 0.044% for all three fluxes.
The transonic HLLE sonic marker is at $x=0.50229$ for exact
$x=0.5$. The pressure-ratio fixture has overlapping shock and contact
windows at this resolution, so those widths are unreported.

Near vacuum, scheme D with primary HLLE attains numerical minima
$\rho=6.574\times10^{-3}$ and $p=6.998\times10^{-3}$, compared with
$3.170\times10^{-3}$ and $3.357\times10^{-3}$ for Rusanov. For
comparison, the corresponding projected exact-cell minima are
$9.095\times10^{-8}$ and $9.032\times10^{-11}$. The comparison
therefore verifies admissibility of the computed states and exposes
substantial diffusion of the center rarefaction on this grid. On
ordinary QUAD Sod and the symmetric double rarefaction, final radial
velocity peaks are at roundoff. In the near-vacuum D control those
peaks grow to $1.10\times10^{-3}$ with Rusanov and $6.65\times10^{-4}$
with HLLE. This isolated comparison supplies no mechanism for the
loss of radial invariance.

## Fallback, conservation and transverse effects

At the initial diaphragm of the historical symmetric rarefaction,
$p^*_{\rm HLLC}\simeq-1.471$. HLLE gives
$\rho^*\simeq0.2304$, $p(U^*)\simeq0.2570$ and spectral bound
$3.24833$. Both fallback policies rescue the same accepted quadrature
locations on QUAD in this experiment. Each reports 404 points with
scheme A and 344 with D, all for model star pressure. D has 176
first-stage and 168 second-stage points across the four diaphragm
faces. Its last rescue occurs at $t=0.0022$. The full D run uses
1,397,568 accepted advancing-stage interior point evaluations, so
fallback represents 0.0246% of them. The near-vacuum D experiment also
reports 344 rescues for each policy. The two rescue solutions have
nearly identical norms on these tests, with small numerical
differences in the trajectories. On Sod D, the HLLE fallback is
dormant and the numerical record matches strict HLLC byte for byte
after excluding timings and the policy label. The asymmetric
independent test exercises an HLLE rescue whose flux differs from
Rusanov.

The HLL interior contributions cancel between adjacent cells.
Across the completed runs, the largest per-step absolute balance
defects in equation order are $(4.59\times10^{-16},
1.68\times10^{-15},1.07\times10^{-17},4.65\times10^{-13})$.
The corresponding maxima of the cumulative absolute defects are
$(7.72\times10^{-16},5.14\times10^{-15},1.16\times10^{-16},
1.45\times10^{-12})$ in the native conserved units. The radial
ledger includes the geometric pressure source.

On QUAD double rarefaction D, HLLE has 272 active limiter cells in
the final audit, as does Rusanov, with minimum coefficients 0.458
and 0.157. The cumulative contraction-corrected cell-stage counts
are 768 and 736. On the near-vacuum D comparison those counts are
1,097 for primary HLLE, 5,407 for Rusanov and 1,098 for either
HLLC rescue. Counts, minimum coefficients and stage and location
details are in the archive.

For the $50\times4$ unseeded double-rarefaction checks:

| Mesh | Rusanov final max $\lvert u_r\rvert$ | HLLE final max $\lvert u_r\rvert$ | HLLC with HLLE rescue |
|---|---:|---:|---:|
| TRI | 0.0662 | 0.0601 | 0.0725 |
| Hybrid | 0.0519 | 0.0971 | 0.0917 |

On TRI the peak for primary HLLE and Rusanov lies near
$(x,r)=(0.587,0.917)$, while the HLLC composite peak lies near
$(0.487,0.167)$. On hybrid all three peak near the seam
$x=0.493$. The two HLLE paths peak at $r=0.833$, versus $r=0.083$
for Rusanov. Primary HLLE reaches lower minimum density and pressure
on hybrid ($0.00489$, $0.00322$) and needs more contraction than
Rusanov. The sign of the change in transverse amplitude depends on
the mesh. These short tests establish neither multidimensional
stability nor a remedy for transverse modes.

## Cost and reproducibility

A loop over fixed admissible input pairs included EOS evaluation
and the flux call. Measurements are medians of seven samples of
30,000 calls each on logical CPU 4, using GCC 15.2 Release.
Every sample recorded zero calls to the instrumented ordinary C++
allocation operators. The kernel uses stack values and performs no
allocation in its normal evaluation path.

| Local test | Rusanov ns | HLLC ns | HLLE ns |
|---|---:|---:|---:|
| Smooth | 169 | 236 | 233 |
| Subsonic | 169 | 225 | 223 |
| Supersonic | 169 | 142 | 157 |
| Mach 2 jump | 171 | 236 | 234 |
| Asymmetric expansion | 168 | Model failure | 222 |

For that expansion the active composite evaluations took 220 ns
with Rusanov rescue and 276 ns with HLLE rescue. Solver timings
include assembly, candidate work and other operations. For example,
on Sod D the assembly/solver times were 0.854/0.910 s for Rusanov,
0.961/1.017 s for HLLC and 0.966/1.023 s for HLLE. None of these
single-fixture timings provide a general performance ranking.

Run bounded examples from the repository root with the documented
Release build. Use a fresh output directory for each replay.

```bash
bin=.quality-tools/build/gcc-release/cfd_axisymmetric_euler_discontinuities
out=$(mktemp -d output/verification/hlle-example.XXXXXXXX)
timeout --kill-after=1s 8s "$bin" sod A 100 4 quad 1 \
    --flux hlle --snapshots matched > "$out/sod-A-100-quad-1.csv"
timeout --kill-after=1s 8s "$bin" double D 100 4 quad 1 \
    --flux hllc --hllc-fallback hlle --snapshots matched > "$out/double-D-100-quad-1.csv"
cp output/verification/euler-discontinuities.4KDAqh9b/clawpack_euler.py.txt "$out/"
.quality-tools/cad-3.15.2-26.04/python \
    verification/compressible/analyze_axisymmetric_euler_discontinuities.py "$out"
```

The ignored archive `output/verification/euler-hlle.doEFAbeA/`
contains the per-process monotonic guards, exact commands and exit
statuses, raw snapshots, balance and norm tables, reducer, historical
replays and microbenchmark source. The regression replays preserve the
non-timing numerical rows for Rusanov pressure A, HLLC Sod D and HLLC
with Rusanov rescue on double rarefaction D. Exact continuation and
initial-field import tests preserve the historical checkpoint contract.

## Validation and decision

GCC Release passed 72 CTest suites with the unrelated
RPA integration mesh matrix excluded. Five targeted Clang ASan/UBSan
suites and a short sanitized HLLE moving-contact pilot passed.
Repository-wide formatting and Python syntax checks passed.
The blocking clang-tidy 23.1.7 policy passed on fourteen affected
translation units, including a recheck of the final discontinuity
pilot. Advisory output is retained. The final pilot additions
required a targeted rebuild, syntax and formatting checks, a
clang-tidy recheck and end-to-end runs. The solver and tests retain
the bytes used for the full Release and targeted sanitizer suites.
The full sanitizer matrix, GitHub Actions and stationary tests with
HLLE were deferred. No F4 simulation was performed.

| Guarded category | Elapsed s | User CPU s | System CPU s |
|---|---:|---:|---:|
| Experiments and validation | 85.29 | 191.73 | 3.98 |
| clang-tidy | 58.18 | 109.33 | 2.20 |

Both elapsed budgets were 120 s. Compilation and archive checks
were separate. The expected strict HLLC failures are included
in the elapsed totals. No timing anomaly occurred.

**Decision B.** Primary HLLE is experimentally qualified on the
tested transient cases. Its conservative intermediate state and
the model-star fallback are verified. The symmetric fallback
runs give no material improvement over the existing Rusanov
rescue, and the hybrid control shows larger radial errors for
both HLLE paths. Further qualification of the rescue should
target an asymmetric low-density expansion that produces materially
different rescue fluxes and verify their effect on the reconstructed
updates. This is a focused prerequisite before qualifying the
fallback for stationary use.
