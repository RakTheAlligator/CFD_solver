# Experimental HLLC flux for transient axisymmetric Euler

Rusanov remains the default. HLLC is an independent choice for transient
Euler, including constant and reconstructed traces, with either forward
Euler or SSP-RK2. The strict mode is the default when HLLC is selected.
Rusanov fallback is explicit and applies separately at each interior face
quadrature point.

The [follow-up robustness study](EulerFluxRobustness.md) separates model
pressure from conservative star-state admissibility and measures transverse
errors on refined hybrid meshes and a perturbed standing shock.

## Local Riemann model

For an owner-to-neighbor unit normal $n$, let $u_K=v_K\cdot n$,
$v_{t,K}=v_K-u_Kn$, $I_K=\rho E_K-\rho_K|v_K|^2/2$,
and $a_K^2=\gamma p_K/\rho_K$, where $K=L,R$. The acoustic
envelope combines Davis' two local bounds with the Roe acoustic speeds:

\[
 S_L=\min(u_L-a_L,u_R-a_R,\tilde u-\tilde a),\qquad
 S_R=\max(u_L+a_L,u_R+a_R,\tilde u+\tilde a).
\]

Roe averages use $w_K=\sqrt{\rho_K}/(\sqrt{\rho_L}+\sqrt{\rho_R})$.
The algebraically equivalent expression
\[
 \tilde u=w_Lu_L+w_Ru_R,\qquad
 \tilde a^2=w_La_L^2+w_Ra_R^2
       +\tfrac12(\gamma-1)w_Lw_R|v_L-v_R|^2
\]
avoids subtracting the Roe kinetic energy from the Roe total enthalpy,
and includes the tangential jump. The envelope keeps both local
acoustic gaps at least $a_K$ in exact arithmetic. Toro's pressure-based
wave estimates use information about compressive wave strengths. Batten
et al. give a specific choice that also accounts for exact isolated
shock capture under their hypotheses. The implemented envelope is a
single algebraic choice for expansions and general normals. Its speeds
need not enclose the exact nonlinear fan or capture a stationary shock
in one face. Einfeldt et al.'s HLL-family results near vacuum motivate
using Roe acoustic information with bounds. Their HLLE results supply
no positivity theorem for this HLLC variant or its axisymmetric update.
[Toro, Spruce and Speares (1994)](https://doi.org/10.1007/BF01414629) ·
[Batten et al. (1997)](https://doi.org/10.1137/S1064827593260140) ·
[Einfeldt et al. (1991)](https://doi.org/10.1016/0021-9991(91)90211-3) ·
[Davis (1988)](https://doi.org/10.1137/0909030) ·
[Toro's HLLC lecture](https://prague-sum.com/download/2012/Toro_2-HLLC-RiemannSolver.pdf)

For a subsonic fan, set $d_L=\rho_L(u_L-S_L)$,
$d_R=\rho_R(S_R-u_R)$, and $d=d_L+d_R$. The jump relations
across the outer waves and the common contact pressure give

\[
 S_M=\frac{d_Lu_L+d_Ru_R+p_L-p_R}{d},\qquad
 p^*=\frac{d_Rp_L+d_Lp_R+d_Ld_R(u_L-u_R)}{d}.
\]

The branch with $S_K=S_L$ or $S_R$ has
\[
 b_K=\frac{S_K-u_K}{S_K-S_M},\qquad
 \rho_K^*=b_K\rho_K,\qquad v_K^*=v_K+(S_M-u_K)n.
\]
The tangential velocity is unchanged across each outer wave. Writing
$\delta=S_M-u_K$, the internal and total energy densities are
\[
 I_K^*=b_K\left[I_K+\tfrac12\rho_K\delta^2+
                        p_K\,\frac{\delta}{S_K-u_K}\right],\qquad
 (\rho E)_K^*=I_K^*+\tfrac12\rho_K^*|v_K^*|^2.
\]
The contact-frame internal-energy formula avoids subtracting two
large lab-frame energies. For $S_L<0<S_R$, the flux is
$[\rho_K^*S_M,\;\rho_K^*S_Mv_K^*+p^*n,\;((\rho E)_K^*+p^*)S_M]$,
with the left star selected for $S_M\ge0$. This is the outer
Rankine–Hugoniot flux $F_K+S_K(U_K^*-U_K)$. The supersonic branches
return the physical upwind flux. Equal-pressure contacts with a common
normal speed resolve the local upwind contact flux, including stationary
shear. A moving contact can still spread under finite-volume evolution.

### Admissibility and fallback

The model pressure $p^*$ enforces the HLLC jump relations. The pressure
associated with the energy of either conservative star state is
$(\gamma-1)I_K^*$, which can differ from $p^*$. In exact arithmetic
with an ordered fan, the expression in brackets for $I_K^*$ is bounded
below by $I_K-p_K^2/(2\rho_K(S_K-u_K)^2)$. The local wave bound
gives $I_K-p_K/(2\gamma)>0$ for the perfect gas. That fact concerns
the star internal energy only. In the symmetric double rarefaction
with $u_L=-2.5,u_R=2.5,\rho_L=\rho_R=1,p_L=p_R=0.4$, the fan has
$S_M=0$ and $p^*=0.4-2.5\sqrt{0.56}<0$. The independent exact Riemann
solution has positive star pressure $1.773\times10^{-4}$. [Riemann Book Euler equations](https://www.clawpack.org/riemann_book/html/Euler.html)

Input traces must pass the same gas model and normal validation as
Rusanov. For the subsonic branch HLLC requires an ordered, resolved
fan, positive finite model pressure and positive finite conservative
star densities and internal energies. A gap to the contact at or
below $8\epsilon_{\mathrm{long\ double}}\max(|S_L|,|S_R|)$ is
unresolved. This is a relative resolution guard in velocity units.
Products, ratios and flux components use wide intermediates; final
flux components and spectral speed must fit the double representation.
There are no pressure or density floors.

Strict HLLC reports an unusable model with the face and, for reconstructed
traces, the quadrature point and adjacent cells. HLLC with fallback
evaluates the original Rusanov formula using the already evaluated gas
states. Invalid inputs and boundary errors keep their own contracts.
The fallback still requires a representable Rusanov result. Accepted
advancing stages report four counters for unresolved wave fan,
invalid model pressure, inadmissible star state, and unrepresentable
flux or speed, in that order. The solver optionally stores face, quadrature and reason
by advancing stage. The discontinuity pilot records these points with
the accepted step's end time and both adjacent cell IDs. Candidate
validation, rejected trials and diagnostic replays are excluded from
the accepted counts and locations.

## Integration and extension

`EulerFlux.hpp` declares flux options and the common result. `EulerFlux.cpp`
owns the physical flux and Rusanov formula. The HLLC kernel and the
runtime switch in `EulerHllcFlux.cpp` use the shared gas evaluation and
private local flux helpers. The spatial operator binds a function
pointer once, uses the selected flux at interior quadrature points and
assembles a single shared face integral. The reconstruction, slope
limiting, positivity contraction, source quadrature and temporal
integrator remain independent. Adding a local flux requires a new
kernel returning the common result, an enum value and branch in
`select_euler_flux`, pilot selection and qualification. The existing face
and timestep loops can then use it directly.

Axis faces have no revolved area. The transmissive closure remains the
one-state physical flux as evaluated by the legacy equal-state Rusanov
path. SlipWall, Farfield and characteristic inlet/outlet conditions
retain their dedicated boundary fluxes and speeds. The local flux
selection leaves these closures unchanged.

For HLLC the spectral contribution uses
$max(|S_L|,|S_R|)$, and for a Rusanov fallback point it uses
Rusanov's bound. The quadrature weights used for the flux also weight
these speeds. SSP-RK2 checks the CFL bound again at the second assembly.
An unusable model at a trial stage or at the trial final state triggers
the existing global step reduction. An unusable model on the current
accepted state is reported immediately because halving the step cannot
alter those traces. This is a transactional check, with no a priori
positivity guarantee for Euler or SSP-RK2 updates with geometric sources.
Version 1 checkpoints continue to require the legacy Rusanov setup.
Version 2 supports HLLC in the transient solver and in the experimental
[stationary ForwardEulerLocal path](AxisymmetricEulerSteadyHllcIntegration.md).
See the [continuation contracts](EulerContinuationCheckpoint.md).

## Comparative verification

The rectangular QUAD runs use $N_r=4$, the archived tube data and
the archived cap on the physical timestep. A uses constant
reconstruction and forward Euler. D uses parity reconstruction,
vertex-bound Nishikawa R3, conservative contraction and SSP-RK2.
Complete matched runs had the same step count and cap, with zero
steps below the requested capped target and zero rejected steps.
The exact Riemann solutions, physical cell-average projection,
norms, wave position, thickness, oscillation and fan metrics are the
same as in the [Rusanov qualification](EulerDiscontinuityQualification.md).
The Rusanov Lax replay at $100\times4$ reproduced all 3,712 compared
records after removing clock values and the separate viscosity replay.

### Global errors and wave structure

| D on QUAD | Rusanov density $L_1$ at 100 / 200 | HLLC density $L_1$ at 100 / 200 | HLLC policy |
|---|---:|---:|---|
| Sod | 0.006271 / 0.003332 | 0.004810 / 0.002628 | Strict |
| Lax | 0.014525 / 0.008693 | 0.010115 / 0.006926 | Strict |
| Double rarefaction | 0.023074 / 0.016820 | 0.021242 / 0.013812 | Rusanov fallback |
| Transonic | 0.006715 / 0.003642 | 0.004068 / 0.002287 | Strict |
| Pressure ratio $10^5$ | 0.062246 / 0.046103 | 0.057871 / 0.040558 | Strict |

The constant A comparison at $N_x=100$ also reduces density $L_1$
on Sod (0.01059 to 0.00988), Lax (0.03687 to 0.02819), and the pressure
case (0.10738 to 0.09155). The complete tables include volume-weighted
$L_1,L_2,L_\infty$ for conservatives, velocity and pressure in the
global, smooth, discontinuity and fan masks. For example, on the
pressure case at 100, energy $L_1$ drops from 24.29 to 21.86 while
pressure $L_\infty$ increases from 51.19 to 74.24. At 200 the
density $L_\infty$ grows from 2.134 to 2.396 despite a reduced
$L_1$. On Sod at 100 the velocity $L_\infty$ grows from 0.217 to
0.248 even as its $L_1$ falls from 0.01110 to 0.00913.

At $N_x=200$, HLLC changes the measured contact widths (10–90%, in
cells) from 4.71 to 3.65 on Sod, 5.33 to 4.06 on Lax, and 4.64 to
3.69 on the transonic case. The absolute 50% marker error grows from
0.000993 to 0.001380 on the Sod contact and from 0.001566 to 0.001654
on the Lax contact. The normalized Sod contact overshoot grows from
1.31% to 4.31%. The Sod shock width grows from 2.08 to 2.13 cells.
In the pressure case it falls from 2.27 to 2.16 at 200, but the
shock marker moves farther from the exact position (absolute error
0.00170 to 0.00207). The transonic sonic-location error at 100
decreases from +0.00578 to +0.00253. The double-rarefaction fan marker
at 200 improves from about 0.03565 to 0.00380 in absolute error with
fallback. Failed or unresolved wave measurements remain explicit in
the tables. Profiles and exact projected data accompany all figures.

### Admissibility, balances and multidimensional probes

Strict HLLC stops at initialization of the double rarefaction. With
fallback, D on rectangular QUAD at 100 and 200 uses 344 Rusanov points
at each level, all from the model-pressure criterion, on the four
diaphragm faces. At 100, 176 points are in stage 0 and 168 in stage 1,
over the first 22 accepted steps. At 200 the same count is reached in
half the physical time. There are 1,392,000 interior advancing point
evaluations at 100, so fallback accounts for about 0.0247% of them.
The accepted minima $(\rho,p,I)$ at 100 are
((0.009978,0.006669,0.01667)) and at 200 are
((0.004861,0.002443,0.006107)). Both completed trajectories are
qualified with the fallback policy. Positivity on larger timesteps
or other discontinuities remains unproved.

At $N_x=100$, D needs no contraction on Sod, Lax or the
transonic case. The high-pressure case has 72 corrected cell-stage
pairs versus 32 with archived Rusanov, and all 144 affected traces are
face traces. On rectangular QUAD double rarefaction, 784 cell-stage
pairs, 1,666 face traces and 112 source traces are corrected, versus
736, 1,472 and zero in the Rusanov archive. At the final middle-grid
snapshots the number of cells with $1-\phi>10^{-12}$ changes from
224 to 216 in Lax, 140 to 128 in the transonic case, and 208 to 204 in
the pressure case. The double rarefaction has 272 active cells with
either flux. Separate CSV tables give the four components and regions
at each snapshot. Over the strict discontinuity runs the largest
step and cumulative energy balance defects are $4.57\times10^{-13}$
and $1.20\times10^{-12}$, both on the high-pressure family.
On the three fallback runs the corresponding maxima are
$1.67\times10^{-15}$ and $4.08\times10^{-15}$.
QUAD Sod passes the dedicated check with $\max|u_r|=8.91\times10^{-17}$
and its historical tolerance $2\times10^{-12}$.

With the same double-rarefaction data on the archived $100\times4$
hybrid topology, the final maximum radial velocity goes from
0.04196 with Rusanov to 0.07551 with HLLC plus fallback. The resulting
global density $L_1$ changes from 0.009761 to 0.009513, which by
itself hides the larger transverse artifact. There are 714 fallback
points on six faces, through accepted time 0.0369. The accepted
density minimum is 0.001366. This is a demonstrated amplification
relative to an existing mesh-induced perturbation, and its mechanism
remains open.

The short moving-shock probe uses the pressure-ratio-$10^5$ case
on $100\times4$ rectangular QUAD. In the first low-pressure column
only, the seeded radial velocity is $10^{-6}r$ using the volume
radial centroid. Density and pressure remain those of the fixture.
The initial maximum radial velocity is $8.81\times10^{-7}$.
At the three nonzero snapshot times it decays for both fluxes,
ending at $1.12\times10^{-7}$ for Rusanov and
$1.25\times10^{-7}$ for HLLC. Unseeded D ends at roundoff on this
grid. The constant A probe also decays for both fluxes, ending at
$5.61\times10^{-8}$ with Rusanov and $8.50\times10^{-8}$ with HLLC.
The larger measured amplitude with HLLC persists with both
reconstructions on this mesh. The seeded probe uses no
one-dimensional exact error norm.
It concerns the observed short propagating shock, and leaves aligned
standing shocks, other perturbation modes, and other reconstructions
open. Contact-resolving solvers can behave differently on those
tests. [Quirk's shock-instability report](https://ntrs.nasa.gov/api/citations/19930015894/downloads/19930015894.pdf?attachment=true)

### Smooth verification

Uniform rest and axial flow and the nonpolynomial radial pressure
balance tests pass with either flux. Unrestricted parity MMS runs
use SSP-RK2 without R3 or contraction. At $N_x=8$ on the QUAD
annulus the global energy $L_2$ changes from 0.006268 to 0.006047.
On the QUAD tube it changes from $6.079\times10^{-4}$ to
$5.758\times10^{-4}$; density $L_2$ changes from
$1.437\times10^{-4}$ to $1.523\times10^{-4}$.
The $N_x=16$ TRI corner MMS reaches $t=0.125$ in 128
steps without fallback or rejections. Its final maximum radial
momentum error in the recorded corner history changes from
$2.23\times10^{-4}$ to $2.57\times10^{-4}$. The independent regular
corner perturbation regression passes its original threshold for
both TRI orientations and both numerical fluxes. These are targeted
checks at archived levels. They do not measure a new spatial order.

### Cost and flux selection

The local kernel probe alternates six timings of 300,000 axial
evaluations per flux. It cycles through the initial Sod and Lax
states and a moving shear contact. Median costs were 273 ns for
Rusanov and 367 ns for HLLC with GCC 15.2 Release, including the EOS
and result checks. These timings exclude reconstruction, assembly
and time stepping. On $100\times4$ Lax D, advancing to the same
physical time took 0.903 s with the Rusanov replay and 1.003 s with
HLLC. Assembly took 0.847 and 0.949 s, respectively, including
reconstruction, limiting and sources. The archive separates setup,
advancement and the isolated flux timings. These comparisons do
not match the schemes at equal error and are sensitive to machine load.

HLLC is a candidate for the future transient reference flux because
the three resolved contact widths were smaller and global density
errors improved on the rectangular tests. Rusanov remains the
reference while stationary strong shocks, broader multidimensional
stability, and the hybrid double-rarefaction amplification remain
open. The rarefaction test uses the explicitly selected backup;
neither the tests nor the star-state energy bound prove positivity
of the full method.

## Reproduction and evidence

Use the repository's pinned Release configuration with
`BUILD_VERIFICATION=ON`. The two optional switches apply to the
discontinuity and Sod pilots and to the evolutionary `ssprk2`,
`ssprk2-axis` and `corner-history` MMS modes. Historical frozen
MMS decompositions continue to use Rusanov.

```bash
b=.quality-tools/build/gcc-release
.quality-tools/cmake-4.5.1/bin/cmake --build "$b" --parallel 5 \
  --target cfd_axisymmetric_euler_discontinuities cfd_axisymmetric_euler_sod cfd_axisymmetric_euler_mms
old=output/verification/euler-discontinuities.4KDAqh9b
out=$(mktemp -d output/verification/euler-hllc-recheck.XXXXXXXX)
cp "$old/clawpack_euler.py.txt" "$old/LICENSE-CLAWPACK-CODE" "$out/"
timeout --kill-after=.25s 9s "$b/cfd_axisymmetric_euler_discontinuities" \
  lax D 100 4 quad 1 --flux hllc > "$out/lax-D-100-quad-1.csv"
timeout --kill-after=.25s 9s "$b/cfd_axisymmetric_euler_discontinuities" \
  double D 100 4 quad 1 --flux hllc --hllc-fallback rusanov > "$out/double-D-100-quad-1.csv"
MPLCONFIGDIR="$out/mpl-cache" OPENBLAS_NUM_THREADS=1 python3 -B \
  verification/compressible/analyze_axisymmetric_euler_discontinuities.py "$out" --baseline "$old" --plot
timeout --kill-after=.25s 8s "$b/cfd_axisymmetric_euler_mms" axis 16 tri 16 8 corner-history --flux hllc
timeout --kill-after=.25s 8s "$b/cfd_axisymmetric_euler_discontinuities" \
  pressure-seeded D 100 4 quad 1 --flux hllc
```

Local evidence is stored in `output/verification/euler-hllc.K1Laex6X/`.
It includes raw step and location records, independent exact projections,
joined comparison tables, separate strict and fallback profile PDFs,
checksums, and the budget ledger. The historical archive and its
analytical reference are reused and were verified against their recorded
hashes.

Validation used GCC 15.2 Release with all configured targets built,
13 selected CTest entries, and Clang 23.1.7 with ASan and UBSan on
seven entries plus a final rerun of the two changed test executables.
Independent checks include stationary shear and moving contacts,
rotation and normal reversal, an upwind Rankine–Hugoniot shock fixture,
compression, strong expansion, an unresolved fan, inadmissible inputs
and extreme scaling. The operator tests check accepted-stage point
locations, source and boundary balance, rejection of an unusable
SSP-RK2 stage, and recovery with a reduced global step. The checkpoint
test rejects HLLC for both read and write. LLVM 23.1.7 formatting
passed repository-wide and the pinned Python syntax check passed.
Clang-tidy ran the blocking and advisory policy on 52 affected
translation units, then repeated the two changed test units, with
zero blocking failures. Advisory diagnostics remain in the logs.
The cumulative guarded scientific and test process time was 53.73 s.
Targeted clang-tidy took 61.32 s elapsed in total. CI and a new broad
refinement campaign were outside this verification.
