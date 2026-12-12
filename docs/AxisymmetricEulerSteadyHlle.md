# Stationary HLLE and asymmetric fallback verification

**Decision B.** The evidence supports a later experimental exposure of
primary HLLE in transient Euler and in steady Euler with
ForwardEulerLocal. Scalar LU-SGS with HLLE remains a scientific-pilot
combination. Its useful CFL range depends on the case, and the CDV-75
control does not satisfy the stationary criteria. Stationary HLLC with
HLLE fallback has passed the mechanism checks. The present study does
not qualify that composite flux to solve a physical stationary case
in which the fallback stays active.

The reference is commit `9f974e1` with the local
[transient HLLE development](EulerHlle.md). The kernels for Rusanov,
HLLC and HLLE and the frozen Rusanov Scalar LU-SGS operator retain
their existing formulations.

## Asymmetric low-density expansion

The initial states $(\rho,u_x,u_r,p)=(1,-2.5,0,0.4)$ and
$(0.7,1.9,0,0.3)$ are the pair from the existing asymmetric flux
test. At $\gamma=1.4$, pressure matching between the two rarefaction
curves can be solved in closed form. With
$k=(\gamma-1)/(2\gamma)$, the exact star pressure satisfies

$$
p_*^k =
\frac{a_L + a_R - (\gamma-1)(u_R-u_L)/2}
     {a_Lp_L^{-k}+a_Rp_R^{-k}} .
$$

The numerator is positive, and $p_* = 8.24618\times10^{-4}$
lies below both initial pressures. Thus both waves are rarefactions
and the solution has no vacuum. Their common star velocity is
$-0.304940$, with star densities $0.0120661$ and $0.0103730$.
This independent calculation matches the pinned Clawpack reference
used to project conservative cell means on the volume of revolution.
[Clawpack Euler Riemann solutions](https://www.clawpack.org/riemann_book/html/Euler.html)

The HLLC model star pressure is $-1.04138$ at the initial diaphragm.
The HLLE wave speeds are $-3.24833$ and $+2.67460$. The HLL intermediate
density and EOS pressure are $0.217890$ and $0.193418$.
The CFL bound for both rescue policies at this particular face is
$3.24833$. The numerical fluxes still differ substantially:

| Rescue | Mass flux | Axial momentum flux | Energy flux |
|---|---:|---:|---:|
| Rusanov | −0.0977503 | −1.48205 | −0.0289990 |
| HLLE | 0.0405513 | −1.06465 | 0.399602 |

The exact input data, intermediate states and wave speeds are recorded
in `validation/reference.csv`. The first accepted advancing stages
recover an interior flux with the recorded eligible reason
`StarPressure`. Strict HLLC stops at the initial assembly under both
schemes, with zero accepted steps and zero rejected candidates.

### Whole trajectories

The $100\times4$ QUAD cases use the same Axis, SlipWall and
transmissive end conditions, the same conservative means, and matched
observations through $t=0.05$. A is Constant with forward Euler.
D is AxisParity with Nishikawa R3, Vertex bounds, contraction and
SSP-RK2. Each completed case follows the same 502 accepted times and
time-step sizes, including the shared scheduled caps and rounding
remainders. The advancing trials have zero rejected steps. The table
gives volume-weighted conservative $L_1$ errors and accepted rescue
points.

| Scheme | Flux | Density | Axial momentum | Radial momentum | Energy | Rescue points |
|---|---|---:|---:|---:|---:|---:|
| A | Rusanov | 0.02990 | 0.07160 | $1.12\times10^{-17}$ | 0.13474 | — |
| A | HLLE | 0.02637 | 0.06871 | $1.22\times10^{-17}$ | 0.12894 | — |
| A | HLLC + Rusanov | 0.02698 | 0.06888 | $1.73\times10^{-17}$ | 0.13024 | 312 |
| A | HLLC + HLLE | 0.02638 | 0.06884 | $1.54\times10^{-17}$ | 0.12902 | 416 |
| D | Rusanov | 0.01614 | 0.03145 | $3.28\times10^{-6}$ | 0.04635 | — |
| D | HLLE | 0.01593 | 0.03079 | $4.21\times10^{-6}$ | 0.04564 | — |
| D | HLLC + Rusanov | 0.01568 | 0.03041 | $5.74\times10^{-17}$ | 0.04522 | 248 |
| D | HLLC + HLLE | 0.01633 | 0.03131 | $4.38\times10^{-6}$ | 0.04602 | 282 |

With D the two rescue policies differ by up to 0.00996 in final
density and 0.0200 in final energy density. Density $L_1$ improves
with HLLE rescue in A and worsens in D. The D pressure minima are
0.004836 and 0.004665 with Rusanov and HLLE rescue, and the density
minima are 0.008886 and 0.008586. The four diaphragm faces account
for all rescues. D records 128/120 first/second-stage rescues with
Rusanov and 144/138 with HLLE. The last rescue is at $t=0.0016$
and $t=0.0018$ respectively. Contraction counts are 536 and 672
corrected cell-stages. The final radial velocity peak for D is
$4.89\times10^{-16}$ with Rusanov rescue and $7.45\times10^{-4}$
with HLLE rescue. No cause is inferred from that difference alone.
The worst per-step and total balance defects over all eight
completed trajectories are $1.57\times10^{-15}$ and
$2.24\times10^{-15}$ in the native conserved units. D solver times
for the two composites are 0.962 and 0.960 s. The density,
pressure and velocity profiles and their policy differences are in
`asymmetric-profiles.pdf`.

## Experimental stationary operator

The pilots use the same spatial operator as transient Euler. Each
interior flux contributes with opposite signs in the adjacent cells.
Boundary closures, flux and source quadratures, reconstruction and
contraction remain shared. The assembled physical spectral bound
gives the local pseudo-step
$\Delta\tau_i=\mathrm{CFL}\,V_i/\sum_f\int_f \lambda\,dS$.
For HLLE and HLLE-rescued points, $\lambda$ covers both model waves
and both local acoustic spectra. The Scalar LU-SGS factors still
use the frozen first-order Rusanov approximation. Their action
changes the direction of the update and the spatial residual
continues to define the convergence tests.

Tests verify the initial raw residual and spectral sums against the
transient path, exact computation of the pseudo-steps, balance of a
compatible uniform flow, and zero implicit increment from zero
integrated residual. An HLLE failure in a trial leaves the accepted
means and pseudo-steps intact. An independently calibrated test
recovers under step halving. On the asymmetric standing diaphragm
used solely for this mechanism test, strict HLLC reports an initial
model failure. Both rescue policies assemble a usable operator.
Substituting the HLLE rescue changes the common interior mass
contribution and uses the CFL bound of the actual returned flux.
The first accepted stationary update has two StarPressure rescues
and no rejected attempt. This does not turn the initial diaphragm
into a physical steady-state problem. The failed-HLLE rescue and
invalid-input regressions still pass. The three dormant policies
reproduce identical numerical CSV records in a short Sod replay.
Exact continuation is refused for the experimental paths.

### Forced MMS, QUAD AxisParity

These tests use the archived $N=8$ case with the same perturbed
means, forcing, closures and native stopping tolerance
$2\times10^{-6}$. The comparison uses contraction and no slope
limiter. The Rusanov and HLLC rows reuse the archived explicit
results. The errors below are volume-weighted conservative $L_1$.

| Flux and update | CFL | Iterations | Solver s | Density | Axial momentum | Radial momentum | Energy |
|---|---:|---:|---:|---:|---:|---:|---:|
| Rusanov, explicit | 0.50 | 1700 | 0.620 | $1.643\,10^{-4}$ | $2.313\,10^{-4}$ | $1.625\,10^{-4}$ | $5.788\,10^{-4}$ |
| HLLC, explicit | 0.50 | 2275 | 0.853 | $1.333\,10^{-4}$ | $3.115\,10^{-4}$ | $1.801\,10^{-4}$ | $4.587\,10^{-4}$ |
| HLLE, explicit | 0.50 | 2075 | 0.780 | $1.584\,10^{-4}$ | $2.320\,10^{-4}$ | $1.612\,10^{-4}$ | $5.591\,10^{-4}$ |
| HLLE, Scalar | 0.50 | 1175 | 0.468 | $1.584\,10^{-4}$ | $2.320\,10^{-4}$ | $1.612\,10^{-4}$ | $5.591\,10^{-4}$ |
| HLLE, Scalar | 1 | 650 | 0.258 | $1.585\,10^{-4}$ | $2.320\,10^{-4}$ | $1.612\,10^{-4}$ | $5.591\,10^{-4}$ |
| HLLE, Scalar | 2 | 375 | 0.150 | $1.585\,10^{-4}$ | $2.320\,10^{-4}$ | $1.612\,10^{-4}$ | $5.591\,10^{-4}$ |
| HLLE, Scalar | 4 | 225 | 0.090 | $1.585\,10^{-4}$ | $2.320\,10^{-4}$ | $1.612\,10^{-4}$ | $5.591\,10^{-4}$ |

At common CFL 0.50, the largest conservative component difference
between accepted explicit and scalar terminal fields is
$3.42\times10^{-7}$ in energy density, well below its discretization
error. The agreement is to the scale of the stopping error. The
raw peak drops from $1.33\times10^{-6}$ for explicit HLLE to
$1.32\times10^{-7}$ for Scalar at CFL 4. Closure defects remain
below $5.5\times10^{-16}$. The independent $N=8$ TRI control
with Scalar CFL 2 converges in 600 updates with a raw peak
$3.43\times10^{-7}$. These cases do not measure convergence order
or establish a globally safe CFL.

For QUAD HLLE at common CFL, the 2076/1176 assemblies account for
0.762/0.436 s of the explicit/scalar solves. Scalar preparation
takes 0.0209 s cumulatively, factorization 0.000091 s, forward and
backward sweeps 0.000560 and 0.000621 s. Reported update workspace
is 512 B explicit and 51,208 B Scalar, including the proposed
steps. At the $24\times12$ CDV mesh the scalar workspace is
239,624 B for all three fluxes. No additional implicit storage is
introduced for HLLE. The previous transient microbenchmarks still
apply to the unchanged flux code. They measured about 157–234 ns
per HLLE evaluation on their selected representative states and
zero allocations on their normal path.

## Physical benchmarks

### NASA CDV-89

The mesh is the $24\times12$ axisymmetric QUAD grid. The inlet
imposes total pressure 1 psi and total temperature 100 °R
(55.5556 K), the wall is slip, and the imposed subsonic outlet
pressure is $0.89p_0$. The reference throughflow is 0.02327669 kg/s
from the quasi-one-dimensional nozzle. Centerline Mach and static
pressure from NASA describe that reference, while the numerical
two-dimensional solution has section and radius dependence.
[NASA CDV geometry, conditions and tables](https://www.grc.nasa.gov/www/wind/valid/cdv/cdv.html)

Both matched comparisons use Scalar LU-SGS. Constant starts
from the quasi-1D field at CFL 4. Unlimited AxisParity keeps
contraction and uses CFL 2. That comparison imports the same
archived Rusanov means for each flux, with fresh convergence
history. The pilot checks the ordered centers and revolved
volumes when reading these fields.

| Scheme | Flux | Iterations | Solver s | Outlet kg/s | Deficit | Raw peak | Discrete internal entropy / $R$ (kg/s) |
|---|---|---:|---:|---:|---:|---:|---:|
| Constant | Rusanov | 3975 | 1.170 | 0.01784479 | 23.34% | $1.66\,10^{-6}$ | $8.305\,10^{-4}$ |
| Constant | HLLC | 5350 | 1.767 | 0.01945890 | 16.40% | $1.78\,10^{-6}$ | $6.579\,10^{-4}$ |
| Constant | HLLE | 4875 | 1.651 | 0.01942964 | 16.53% | $1.76\,10^{-6}$ | $6.615\,10^{-4}$ |
| AxisParity | Rusanov | 5775 | 3.575 | 0.02291856 | 1.539% | $1.59\,10^{-7}$ | $7.977\,10^{-5}$ |
| AxisParity | HLLC | 9550 | 6.661 | 0.02323642 | 0.1730% | $1.96\,10^{-6}$ | $1.097\,10^{-5}$ |
| AxisParity | HLLE | 9550 | 6.624 | 0.02323638 | 0.1732% | $1.95\,10^{-6}$ | $1.119\,10^{-5}$ |

Both HLLE endpoints meet the native stopping criteria. HLLE is
close to HLLC in throughflow and entropy production. The HLLE
throughflow change from Constant to AxisParity dominates the
change from HLLC to HLLE. The first-to-last area-mean total-pressure
ratio is 0.96446 for Constant HLLE, 0.96405 for HLLC and 0.95094
for Rusanov. For unlimited AxisParity the respective ratios are
1.00323, 1.00326 and 1.00080. These ratios compare section samples
and do not certify a gain in physical total pressure.
HLLE section total temperatures span 55.308–56.166 K on
Constant and 55.525–55.619 K on AxisParity. Peak section Mach
is 0.582 and 0.795, respectively. All outlet quadrature points
are subsonic, and reconstructed outlet normal Mach for AxisParity
is 0.4100–0.4123. Ledger defects are below $1.24\times10^{-13}$
in native integrated-rate units.

Constant HLLE uses 4876 assemblies taking 1.041 s in total,
versus 9551 assemblies taking 5.440 s on AxisParity. The
cumulative implicit preparation costs are 0.408 and 0.791 s.
The corresponding forward/backward sweeps cost 0.0125/0.0142
and 0.0242/0.0275 s. The measured solver times per accepted
iteration are about 339 µs for Constant HLLE and 694 µs for
AxisParity HLLE. The latter is 698 µs for the archived HLLC run,
within the resolution of this comparison across campaigns.
The Mach and section pressure profiles are in `cdv89-profiles.pdf`.

### CDV-75 and CDV-16

The original cold-start AxisParity/R3/Vertex/Contraction
configurations with Scalar CFL 2 and the same nozzle closures
were replayed with HLLE. At CDV-75 the numerical solution has a
supersonic pocket and a downward Mach-one crossing between 0.19207
and 0.19280 m across the rings. The quasi-1D reference is 0.19208 m.
The computed mean 10–90% width using the RH pressure thresholds
is 15.64 mm. The sampled total-pressure ratio is 0.88817, with
losses of about 0.207% upstream and 0.104% downstream when the
two columns on each side of the shock are excluded. Outlet flow
is 0.0241090 kg/s. The run reaches its cap of 7,000 iterations
with a raw peak of 0.485 and late oscillations in that residual.
This is a nonconverged endpoint. Its close throughflow and apparent
shock position cannot establish a stationary solution.

At CDV-16, HLLE converges in 1225 steps with raw peak
$7.48\times10^{-7}$, all 24 outlet points supersonic, and
throughflow 0.02411893 kg/s. Its deficit relative to the reference
is 0.00142%, the section total-pressure ratio is 1.00111 and
the section total-temperature range is 55.503–55.589 K.
The signed internal face entropy sum is negative on this
reconstructed endpoint. It measures a discrete cell-mean
diagnostic and does not provide an entropy-stability certificate.

### Normal shock in a constant-area tube

The paired setups use the same 36 × 6 QUAD grid, cut jump,
normal-shock upstream and downstream plateaux and native raw
residual thresholds. The reported width is the pressure 10–90%
transition in axial-cell units. A constant-area tube does
not select a unique shock location, so the profile and residual
assessment does not require the pressure midpoint to coincide
with the cut. [NASA Glenn normal-shock equations](https://www.grc.nasa.gov/www/BGH/normal.html)

| Upstream Mach | HLLE scheme and update | CFL | Iterations | Solver s | Raw peak | Width (cells) |
|---|---|---:|---:|---:|---:|---:|
| 2 | Constant explicit | 0.50 | 1075 | 0.173 | $8.01\,10^{-7}$ | 1.350 |
| 2 | Constant Scalar | 0.50 | 1025 | 0.232 | $3.83\,10^{-7}$ | 1.350 |
| 2 | Constant Scalar | 2 | 375 | 0.085 | $1.67\,10^{-7}$ | 1.354 |
| 2 | AxisParity R3 explicit | 0.50 | 875 | 0.464 | $1.97\,10^{-6}$ | 1.416 |
| 2 | AxisParity R3 Scalar | 0.50 | 1000 | 0.597 | $6.65\,10^{-7}$ | 1.416 |
| 2 | AxisParity R3 Scalar | 4 | 275 | 0.166 | $4.74\,10^{-7}$ | 1.416 |
| 6 | Constant Scalar | 2 | 375 | 0.085 | $2.31\,10^{-7}$ | 1.248 |
| 6 | AxisParity R3 explicit | 0.50 | 1175 | 0.622 | $6.27\,10^{-7}$ | 1.384 |
| 6 | AxisParity R3 Scalar | 4 | 250 | 0.150 | $1.08\,10^{-7}$ | 1.390 |

At Mach 2 with R3, archived explicit Rusanov and HLLC give widths
2.33 and 1.44 at CFL 0.50, reaching the same stopping contract
in 1475 and 2000 steps. At CFL 4 Rusanov Scalar converges in
350 steps and HLLC Scalar remains above tolerance at its cap.
For Constant HLLC, the historical explicit and Scalar counts
at CFL 0.50 are 1525 and 1625. Scalar at CFL 2 converges in
575 steps, versus 375 for Constant HLLE.
HLLE AxisParity Scalar at common CFL 0.50 takes more steps and
time than explicit. Its CFL 4 control is faster in this case.
At Mach 6 with Constant and Scalar at CFL 2, the archived Rusanov
width is 4.91 cells and its terminal count is 725. HLLC reaches
8500 steps without meeting the criteria. In the reconstructed
CFL 4 comparison Rusanov converges in 1025 steps and HLLC is capped
at 4000 steps. Convergence speed ratios require two converged
solutions. [Historical shock controls](AxisymmetricEulerSteadyHllc.md)

All recorded HLLE tube endpoints pass the residual criteria.
No contraction or rejection is triggered in these HLLE trajectories.
The reconstructed pressure overshoots stay below 0.33% of the
jump for Mach 2 and 0.26% for Mach 6. Terminal peak radial
velocity is at most $7.1\times10^{-9}$, and the largest
terminal boundary-ledger defect is $1.2\times10^{-15}$.
The aligned-profile errors and pointwise audit records retain
the plateau and transition details. This is a qualification
on the aligned QUAD tube.

## Radial perturbations on the archived hybrid

The two values 0.0519 and 0.0971 refer to the unseeded symmetric
double rarefaction at $t=0.05$ on $50\times4$ axial hybrid,
scheme D, with primary Rusanov and HLLE. In both profiles the
peak lies at $x=0.4933$ close to the split. Rusanov peaks on the
near-axis ring at $r=0.0833$ with negative radial velocity. HLLE
peaks on the outer side at $r=0.8333$ with positive radial
velocity. These are transient trajectories.

A local replay holds the conservative field fixed and sums the
radial face contributions separately for inclined and aligned
faces, then adds the actual geometric source. Uniform flow
is balanced on hybrid to $1.3\times10^{-15}$ in volume-normalized
radial residual. The initial jump with constant traces also
gives roundoff residual and the matched initial QUAD controls
stay at roundoff. On the initial hybrid with unlimited
AxisParity, peak radial residual at the seam is −3.369
with Rusanov and −4.530 with HLLE. The inclined-face terms are
−5.961 and −7.122, while the geometric source is 2.592 for
both. R3 reduces the initial seam peaks to
$2.48\times10^{-7}$ and $3.47\times10^{-7}$ in magnitude.
On the frozen final hybrid fields the radial residual peaks
for a fixed R3 reconstruction are close across the two
fluxes and are located away from the seam. This local replay
isolates the initial coupling between reconstruction and
inclined-face flux. It does not identify a unique cause of the
difference between the evolved velocity peaks.

## Reproduction and validation

The local evidence directory is
`output/verification/euler-steady-hlle.6QGq5ymK/`.
It holds one `.command`, `.status`, stdout CSV and stderr log
per guarded execution. The summary CSVs retain the full
diagnostic values. The scripts `reduce.py`, `plot.py`,
`asymmetric-reference.py` and `radial-ledger.cpp` retain the
reductions and analytical or frozen-field controls. The
archived CDV diagnostic adapter extends the verification pilot
with CSV initial means and section profiles. It uses the
current numerical libraries and does not create a checkpoint.

From the repository root with the documented pinned quality
builds, examples of the commands captured in the archive are:

```bash
build=.quality-tools/build/gcc-release
"$build/cfd_axisymmetric_euler_discontinuities" double-asymmetric D 100 4 quad 1 \
  --flux hllc --hllc-fallback hlle --snapshots matched
"$build/cfd_axisymmetric_euler_mms" steady axis 8 quad parity .5 2e-6 3400 6 perturbed \
  --flux hlle --steady-method forward-euler --positivity contraction
"$build/cfd_axisymmetric_euler_cdv" solve 89 24 12 B 4 quasi1d 13000 8 --flux hlle
"$build/cfd_axisymmetric_euler_steady_shock" 2 quad 36 6 D 4 jump 4000 10 --flux hlle
```

The full comparison uses the recorded commands under
`validation/` and the grouped recipes `run-transient.sh` and
`run-steady.sh`. Keep reruns in a separate evidence directory.
The guard records elapsed and CPU times and enforces the remaining
budget. The steady experiments restrict their CPU affinity to
one performance core on the test workstation. Wall times in
the tables exclude driver output and analysis. The profile PDFs
were rendered with the local Matplotlib 3.10.7.

| Validation | Scope | Result |
|---|---|---|
| GCC 15.2 Release, CTest 4.5.1 | All registered suites except `rpa_nozzle_integration` | 72/72, 28.84 s CTest elapsed |
| Clang 23.1.7 ASan/UBSan | Flux, checkpoint, Scalar LU-SGS, reconstructed steady, spatial, positivity and time integration suites | 7/7, 4.08 s CTest elapsed |
| clang-format 23.1.7 | Full repository C++ scope | Passed |
| Python syntax | 22 maintained scripts | Passed |
| clang-tidy 23.1.7 | 10 affected units and pilot consumers, with repository blocking and advisory rules | No blocking diagnostics |
| Historical-path replay | 80 stationary updates with each of Rusanov and HLLC | 131 and 134 numerical rows identical to the captured baseline |
| Dormant-rescue replay | HLLC Sod with Reject, Rusanov and HLLE policies | Identical fields, steps and ledgers |

During development, the stressed stationary retry fixture was
recalibrated to expose an HLLE model error in a trial rather
than integrated-flux overflow. The final fixture passes in
Release and sanitizers. The strict asymmetric HLLC cases
intentionally stop at the initial StarPressure failure.
No F4 simulation, full sanitizer run or CI execution was
performed. The existing transient microbenchmark is reused.

Guarded validation and scientific runs consumed **64.69 s elapsed**,
**171.19 s user CPU** and **3.91 s system CPU** of the
120 s elapsed allowance. Clang-tidy consumed **46.56 s elapsed**,
**102.92 s user CPU** and **1.92 s system CPU** under its separate
120 s allowance. Compilation is reported separately in the archive.

## Integration decision

**B.** The accepted HLLE trajectories, the shared-operator tests and
the matched stationary controls support a later experimental
integration of primary HLLE in transient Euler and in steady
Euler with ForwardEulerLocal. Scalar LU-SGS with HLLE remains
available in the scientific pilots. Its convergence gain depends
on the problem and pseudo-CFL, and the tested CDV-75 endpoint
remains unconverged. The stationary HLLC-to-HLLE rescue has a
verified mechanism and remains a pilot option pending evidence
from a well-posed steady case with sustained rescues. These
results provide case-level admissibility and conservation
evidence. The full axisymmetric scheme has no general positivity
or multidimensional shock-stability guarantee from this study.

