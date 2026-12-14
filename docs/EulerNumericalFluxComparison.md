# Axisymmetric Euler numerical flux comparison

This reference compares Rusanov, HLLC, HLLE, SLAU2 and AUSM+-up at
`bc407fd` on `feat/compressible-axisymmetric`. Flux choice changes
contact diffusion, the pressure and mass response, admissibility of
intermediate states and the spectrum seen by the time integrator.
Which of these matters depends on the flow, boundary closure, mesh
and update. The data support decisions by benchmark family.

## Protocol and evidence classes

| Level | Held fixed | What the comparison measures |
| --- | --- | --- |
| 1 · Local kernel | Two conservative states, gas and oriented unit normal | Flux, spectral bound, model rejection and isolated call cost |
| 2 · Frozen operator | Mesh, exact cell means, boundary data, forcing and reconstruction | Spatial defect and its additive flux, source and boundary contributions |
| 3 · Trajectory | Initial means, problem data, method options, time control or steady stopping contract | Error, admissibility, balances and cost of the evolving discretization |

Class **A** denotes a direct match, including new runs marked `new`
in the data. **B** requires a stated transformation. **C** is
indicative across different settings or code generations. **D** is a
gap requiring a new experiment to resolve. **E** means the available
evidence does not support a conclusion. A run can be an A comparison
of *failure* while supplying no final-time solution error. Comparisons
of timing require the same build and execution environment as well as
matched solver settings.

The common baseline uses Constant and no slope limiter. The reconstructed
discontinuous control uses AxisParity, Nishikawa R3, Vertex and
conservative contraction. The smooth branch uses AxisParity without slope
limiting. Transient controls use SSP-RK2. The common stationary direction
is ForwardEulerLocal with smoothing disabled. Scientific pilots also
supply comparisons with Scalar LU-SGS, which uses a frozen first-order
Rusanov implicit approximation for every physical flux. The file-based
application supports a subset of pilot combinations.
[Euler case registry](EulerCaseConfiguration.md) · [Numerical architecture](NumericalArchitecture.md)

The local flux depends on the calorically perfect gas and the normal.
AUSM+-up uses `AUSMPlusUp-Liou-1`, $K_p=0.25$ and $K_u=0.75$
throughout the primary comparisons. Here
$M_o=\min(1,\max(M_{\rm local,RMS},M_{\rm ref}))$ and
$f_a=M_o(2-M_o)$. The characteristic
cutoff is 1 for the tube controls, 0.4 for stationary MMS, 0.805 for
CDV-89, 1 for CDV-75 and CDV-16 and the upstream Mach for the normal
shocks. The weak-Mach evidence distinguishes $M_{\rm ref}=M$ and
fixed 0.1. The archived $K_u=0$ transport investigation is a
sensitivity experiment. HLLC is strict in primary comparisons.
Historical Rusanov and HLLE rescues are distinct method records.
[AUSM+-up formulation and verification](EulerAusmPlusUp.md) ·
[Stationary parameters](AxisymmetricEulerSteadyAusmPlusUp.md)

For a cell $V_i=\int_i 2\pi r\,dx\,dr$. Face rates use
$dS=2\pi r\,ds$. The raw residual is $-\sum_f\int_f F_n\,dS +
S_{\mathrm{geo}}+S_{\mathrm{MMS}}$, with the geometric radial pressure
source integrated using $2\pi p\,dx\,dr$. The errors of conservative
fields use exact volume means, obtained analytically or by independent
integration for the fixture. The tube primitive comparison converts
the projected conservative reference to primitives. Pressure formed
from these means can differ from a volume mean of point pressure in
a cell intersecting a wave. For errors $e_i$ on a named region,
$L_1=\sum_i V_i |e_i|/\sum_i V_i$ and
$L_2=(\sum_i V_i e_i^2/\sum_i V_i)^{1/2}$.
$L_\infty=\max_i|e_i|$ is sensitive to individual cells. A frozen
rate is divided by $V_i$ before reduction. Rate and solution columns
have separate units. Weak-Mach pressure error is divided by
$\rho_{\rm ref}U_{\rm ref}^2$. The integrated ledger checks accumulation
and cancellation. Physical imbalance and residual measure other
properties. The observed spatial order uses the log of the ratio of
errors at successive sizes divided by the log of their mesh-size ratio,
after bounding the separate temporal or iterative error.
[Sandia MMS procedure](https://digital.library.unt.edu/ark:/67531/metadc702130/m1/1/) ·
[Axisymmetric MMS](AxisymmetricEulerManufactured.md)

| Evidence | Class and boundary of comparison |
| --- | --- |
| Common state pairs and weak-Mach kernel scaling | A within each state family. Centered flux differences are local dissipation and bias diagnostics. |
| Frozen weak-Mach shear and closed MMS | A on the same QUAD 12×12 inputs at each Mach and reconstruction. The QUAD 16×16 wall substitution is C. |
| Smooth annulus and tube, QUAD, TRI and hybrid | C as historical reconstruction references. D for five-flux evolved orders on the current operators. |
| Historical Sod, isolated contact, double expansion and pressure ratio | A within each common strict fixture, scheme and observation. The fallback study is C when cross-referenced to these fixtures. |
| New Lax and transonic expansion, plus Sod mesh control | D gaps resolved to A at the single grids, limits and times below. |
| Common stationary QUAD MMS | A for the explicit CFL 0.5 family. Scalar direction and its CFL sweep are a separate comparison. D for order on multiple stationary levels. |
| Mach 2 and 6 stationary jumps | C across archive generations. Aligned profiles and transverse finite-window experiments answer different questions. E for general transverse stability. |
| CDV-89 Constant | B for normalized mass deficit on the common explicit runs. Same sweep supports a case-specific cost comparison. |
| CDV-89 reconstructed, CDV-75 and CDV-16 | C across directions, CFL, closure metadata and stop states. Converged subsets and provisional profiles are marked below. |
| Kernel and end-to-end costs | A within an interleaved kernel series or common converged MMS sweep. C across builds, especially for boundary cost. E for a general cost model. |

The historical local and transient sweep is attributed to `daaa412`.
The tracked changes from there to `bc407fd` leave the local kernels,
parity fit, pressure quadrature, discontinuity pilot and physical
boundary implementation untouched. Time-solver changes in that range
concern continuation. Older comparison rows retain their historical
identities and confidence levels. In particular, QUAD reconstructed
Sod radial maxima changed from $1.0508\times10^{-6}$ to
$8.8349\times10^{-17}$ after aligning pressure-source points with flux
quadrature. The real-cell stencil correction at TRI axis corners
changes the finite-time response even where the frozen radial defect
grows. Old runs with either difference can diagnose mechanisms.
Farfield pressure search and its cost also evolved. An unchanged
closure contract and verified trace tolerances allow historical scientific
context, while timings from different implementations have class C.
[Pressure quadrature](EulerPressureQuadratureAndR3Frontiers.md) ·
[Corner response](AxisymmetricEulerAxisCorner.md) ·
[Farfield pressure search](EulerFarfieldPressureSearch.md) ·
[Farfield performance](EulerFarfieldPerformance.md)

## Local kernels

For equal states the jump and split corrections reduce to the physical
normal flux. The normal velocity is the projection onto the unit
normal, so rotating state momenta and normal together rotates
momentum flux as a vector. Exchanging sides and reversing the normal
reverses the signed flux. These are algebraic requirements for the
applicable branches in exact arithmetic. The archived pairs and C++
tests check their floating-point realizations. Model rejection is a
separate output and can prevent a finite flux for physically
admissible input. At a stationary contact or shear with zero normal
velocity and common pressure, the HLLC contact construction and the
SLAU2 and AUSM+-up mass/pressure splits give zero mass and energy
transport and physical pressure traction on the tested branches.
The Rusanov penalty and the two-wave HLLE jump term generally diffuse
that jump. The moving contact tube includes time, reconstruction and
boundary effects beyond this property.
[Local invariant tests](../tests/compressible/EulerFluxTests.cpp) ·
[HLLC contact restoration](https://iris.unitn.it/handle/11572/65629) ·
[HLLE near low densities](https://www.sciencedirect.com/science/article/pii/0021999191902113)

Sonic, compression, expansion, shear and near-vacuum samples are in
`local-pairs`. The independent AUSM+-up verification includes
high-precision formula evaluations, near-sonic probes and Mach
scaling checks. HLLC reports invalid star pressure on some strong
expansions. HLLE helps on those fixtures via its enclosing two-wave
model. A local admissible intermediate state supplies no proof of
admissible axisymmetric high-order updates with sources. Contraction
checks traces and accepted stages retain their own admissibility
checks. The tested implementation has admissible samples and
documented failures in distinctly different regimes.
[HLLC qualification](EulerHllc.md) · [HLLE qualification](EulerHlle.md) ·
[AUSM+-up independent checks](EulerAusmPlusUp.md) ·
[Positivity scope](EulerConservativePositivity.md)

On the paired weak compression at $M=10^{-3}$, the axial flux
difference from the mean physical side fluxes divided by $M^2$
is about 600.42, 600.36, 600.00, 0.3072 and 0.5540 in flux order.
AUSM+-up at fixed cutoff 0.1 gives 109.54 on the same inputs.
The archived expansion of its splitting terms gives an axial
velocity-diffusion term proportional to $M f_a$ on that family.
A proportional cutoff preserves the dynamic (O$M^2$) scale.
A fixed positive floor in Mach leaves a term of order $M$ when the
local Mach falls below it. The signed shear, mass and energy diagnostics
and all three Mach samples remain in the data. They characterize the
specified pair families. They do not measure error against the exact
Riemann flux.
[Liou, AUSM+-up](https://doi.org/10.1016/j.jcp.2005.09.020) ·
[Kitamura and Shima, SLAU2](https://doi.org/10.1016/j.jcp.2013.02.046) ·
[Asymptotic derivation and data](EulerAusmPlusUp.md)

In the archived common weak-Mach bank the median [minimum, maximum]
was 167.93 [166.09, 170.27], 235.77 [234.15, 240.29],
223.29 [221.12, 227.69], 191.28 [186.55, 196.34] and
224.18 [221.13, 227.79] ns per bound call in the same flux order.
Four series use seven samples of 16,000 calls each on the local
Lenovo i7-13650HX CPU 4 with GCC 15.2 Release.
Instrumented `operator new` reports zero allocations for these calls.
Ranges are observed sample extremes. Other state banks and
bind-and-call are separate slices. Measurements exclude mesh
assembly and integration. The raw series are `cost-new-1.csv`
through `cost-new-4.csv` in the archive.
[Local cost protocol](EulerAusmPlusUp.md)

## Smooth solutions and weak Mach

The archived Rusanov MMS qualify volume-centered reconstruction
and the geometry on QUAD, TRI and axial hybrid, on annuli and with
an axis. The first-order controls use Constant. The unlimited QUAD
AxisParity tube has global $L_2$ orders from $N=16$ to 32 of
2.20, 2.11, 1.94 and 2.14 for $\rho,m_x,m_r,\rho E$.
Historical TRI and hybrid annuli approach order two in global
norms, with differing interface-layer errors. On the corrected
axis-tube families the selected global $L_2$ orders range from
about 1.76 to 2.21. Axis layers, fixed-interior and interface results
are retained separately where available. Interior diagonal-face
terms cancel as *integrals* on parent TRI pairs and a large
cell-normalized defect can remain locally. The finest archived
time steps, raw time ratios and Richardson comparisons distinguish
temporal error from geometry and spatial effects. Frozen weak-Mach
defects and the common QUAD stationary tube below extend five-way
coverage. Five-flux order data on current smooth TRI and hybrid
families remain D. A single additional mesh would give an error
control but could not establish order. The existing MMS already
provides the finite-time and convergence controls needed to isolate a
reconstruction change.
[TRI and hybrid MMS](AxisymmetricEulerTriHybrid.md) ·
[Axis parity](AxisymmetricEulerAxisParity.md) ·
[Axis-corner qualification](AxisymmetricEulerAxisCorner.md)

For the matched closed QUAD 12×12 MMS at $M=0.001$ with unlimited
parity, the normalized frozen axial $L_2$ values are as follows.

| Flux | Total | Interior | Boundary |
| --- | ---: | ---: | ---: |
| Rusanov | 106.51 | 83.655 | 85.948 |
| HLLC | 76.856 | 38.978 | 85.948 |
| HLLE | 106.50 | 83.651 | 85.948 |
| SLAU2 | 85.942 | 0.02775 | 85.948 |
| AUSM+-up, proportional cutoff | 85.923 | 0.06083 | 85.948 |

Norms of components of the defect do not add as scalars. The ledger
uses signed rate terms summed before taking norms. The companion CSV
contains Mach 0.1, 0.01 and 0.001 for axial shear and closed-end MMS,
the constant control, boundary-region terms and the fixed-cutoff
AUSM+-up comparison. The older closed QUAD $N=16$ at $M=10^{-3}$
gives SLAU2 total 62.9634, end-wall contribution 62.9675 and interior
0.01590. Replacing the pressure by the interior trace gives 0.02485.
That pressure substitution degrades acoustic reflection and has no
qualified boundary selection status.
[Frozen five-flux study](EulerAusmPlusUp.md) ·
[Boundary isolation and reflection](EulerSlau2LowMachBoundaries.md)

**Accuracy.** The interior and wall measurements show two
different error sources. In stationary QUAD 8×8 at Mach 0.1 and
CFL 0.5, pressure RMS over the dynamic scale at 400 iterations was
0.103 and 0.207 for explicit AUSM+-up and SLAU2, and 0.0225 and
0.0126 for the corresponding scalar directions. All four windows
remain unconverged.

**Robustness.** At Mach 0.01, AUSM+-up at cutoff 0.01 and CFL 0.5
exhausted the rejection budget at accepted iterations 42 and 112
for explicit and scalar directions. CFL 0.05 reached the cap with
pressure errors 0.0854 and 0.0871. Fixed cutoff 0.1 at CFL 0.5
also reached the cap and gave 0.660 and 0.241. These are method and
boundary dependent finite-iteration results.

**Efficiency.** The implemented proposal still uses an acoustic
envelope. In AUSM+-up the pressure-to-mass correction also involves
$1/f_a$, so an acceptable acoustic proposal can remain too large
for the tested update. The samples justify checking separate
step-size and boundary effects before drawing an efficiency conclusion.
[Weak-Mach stationary observations](AxisymmetricEulerSteadyAusmPlusUp.md)

## Transients with discontinuities

The independent Euler Riemann reference is the archived Clawpack
solver and a projection onto the actual revolved volumes. The
tubes use $\gamma=1.4$, $R=1$, no manufactured source,
the production pressure geometry source, axis and slip boundaries
and transmissive axial ends. The time reference for most cases is 0.05 s.
It is 0.004 s in the high-pressure-ratio fixture.
For initial states the tuple below is $(\rho,u_x,p)$, with $u_r=0$
on both sides and the discontinuity at $x=0.5$. The required even
axial cell count puts the initial diaphragm on a mesh interface.

| Fixture | Left | Right |
| --- | --- | --- |
| Sod | (1, 0, 1) | (0.125, 0, 0.1) |
| Lax | (0.445, 0.698, 3.528) | (0.5, 0, 0.571) |
| Contact | (1, 0.5, 1) | (0.125, 0.5, 1) |
| Double expansion | (1, −2.5, 0.4) | (1, 2.5, 0.4) |
| Transonic expansion | (1, 0.75, 1) | (0.125, 0, 0.1) |
| High pressure ratio | (1, 0, 1000) | (1, 0, 0.01) |

The `transient-archive` baseline uses QUAD 64×2 and a cap divisor of
one. The small `matched-controls` runs use Release at `bc407fd`,
the same physical data within each fixture, CFL 0.2 and a cap
$\Delta t=0.01/(N_x d)$ with divisor $d=4$ for Lax and
transonic and $d=2$ for Sod. Checkpoints for comparison are
0, 0.0125, 0.025 and 0.05 s. Each group uses a common **realized**
step sequence. Small remainder steps can occur at sampling times.
The AUSM+-up cutoff was set to 1 before these runs to saturate the
acoustic scale for the pressure jump fixtures.
[Tube pilot](../verification/compressible/AxisymmetricEulerDiscontinuities.cpp) ·
[Independent Riemann implementation](https://github.com/clawpack/riemann_book/blob/master/exact_solvers/euler.py)

| Flux | Lax D density L1 | Lax D pressure L1 | Transonic D density L1 | Transonic D pressure L1 |
| --- | ---: | ---: | ---: | ---: |
| Rusanov | 0.02579 | 0.03557 | 0.007751 | 0.008069 |
| HLLC strict | 0.01966 | 0.03072 | 0.005541 | 0.005097 |
| HLLE | 0.02202 | 0.03114 | 0.005367 | 0.004826 |
| SLAU2 | 0.01855 | 0.02857 | 0.006494 | 0.006226 |
| AUSM+-up | 0.01971 | 0.03322 | 0.005193 | 0.005238 |

All new B and D runs reach the common target without rejection.
The CSV retains conservative and primitive norms, peak radial
locations, wave overshoots, extrema, activity, conservation and
solver costs. For example, on the older moving contact D the density
$L_1$ values in flux order are 0.00863, 0.00375, 0.00781,
0.00376 and 0.00381. At the high pressure ratio they are 0.11082,
0.10557, 0.10765, 0.09971 and 0.10864, with three AUSM+-up rejects.
The density and pressure rankings already differ on the new
transonic control. Wave thickness and oscillations are reported
independently of global error. A negative overshoot relative to
the reference range is different from negative pressure.

| Reconstructed double expansion, historic QUAD 64×2 | Status and reached time | Density L1 / pressure L1 at 0.05 s |
| --- | --- | --- |
| Rusanov | Completed | 0.02190 / 0.009944 |
| HLLC strict | Initial star-pressure rejection at 0 s | — |
| HLLE | Completed | 0.02155 / 0.007599 |
| SLAU2 | Completed | 0.02230 / 0.008447 |
| AUSM+-up | Stopped at 0.047370725 s | — |

The AUSM+-up constant run completed. The reconstructed failure exhausted
1,200 cumulative rejections. The first 1,199 observed rejects recovered
with a reduced step, and an independent offline half-step recovered the
last saved state as well. A trace near $6.40\times10^{-8}$ in density
produced a stage speed bound near 195 while the maximum cell-mean
speed scale was about 3.25. On face 254 between 0.028125 and
0.03296875 s, the AUSM+-up outflow magnitudes were 7.44 times
the independently integrated exact mass and 129.34 times
the independently integrated exact energy. Dropping
(K_p) had negligible effect on the isolated window. Dropping (K_u)
reduced the bound from 16.77 to 6.51 and slightly degraded the sampled
pressure. The ledgers closed. These facts identify trace formation,
transport and stage/cumulative step policy in this failure. They
supply no approval for changing the coefficients and no final-time
error comparison.
[Failure and time retries](EulerAusmPlusUpExpansionRobustness.md) ·
[Spatial transport isolation](EulerAusmPlusUpExpansionTransport.md)

The separate QUAD 100×4 double expansion D archives record 344
star-pressure rescues for HLLC with Rusanov and 344 with HLLE.
Both reached 0.05 s and the strict equivalent stopped at zero.
The count is 404 with either rescue in the Constant Forward Euler
control. The HLLE rescue also has TRI, hybrid and near-vacuum data.
Those policies cannot be pooled with strict HLLC when attributing
robustness or accuracy. The CSV preserves separate reason counts.
[Fallback qualification](EulerHlle.md) ·
[Discontinuity diagnostics](EulerDiscontinuityQualification.md)

### Topology

Sod analytically has $u_r=0$. The new common comparison uses
parent grids 40×4, the same time and D on all three meshes.
The table reports final volume-weighted $L_1$ and maximum of
$|u_r|$, in m/s. All QUAD maxima were below $10^{-16}$.

| Flux | TRI L1 | TRI max | Hybrid L1 | Hybrid max |
| --- | ---: | ---: | ---: | ---: |
| Rusanov | 0.000575 | 0.00992 | 0.000625 | 0.01639 |
| HLLC strict | 0.001039 | 0.02037 | 0.001008 | 0.01824 |
| HLLE | 0.000663 | 0.01691 | 0.000829 | 0.01411 |
| SLAU2 | 0.000971 | 0.01718 | 0.000835 | 0.01798 |
| AUSM+-up | 0.001259 | 0.02415 | 0.001165 | 0.02465 |

An inclined face samples an axial jump through both normal and
tangential projections. Equal and opposite face forces hold after
integration, while individual triangular cells can acquire radial
momentum. Reconstruction and the componentwise limiter change those
traces, and source balance controls how the pressure part cancels.
Changing only the flux within a grid alters the observed norms.
The existing frozen TRI diagonal and hybrid-parent decompositions,
and QUAD source-quadrature intervention, identify separate geometric
and numerical contributions. The new comparison records final peak
coordinates, axis band and initial-interface band. That band can miss
a wave that has moved. Mesh and method dependencies of a single maximum
supply no observed refinement rate. A future attribution control should
compare signed integrated diagonal rates, constant and reconstructed
traces and volume-weighted errors at more than one size.
[QUAD isolation](EulerPressureQuadratureAndR3Frontiers.md) ·
[TRI and hybrid decomposition](AxisymmetricEulerTriHybrid.md)

## Stationary convergence and precision–cost

The paired axisymmetric MMS uses QUAD 8×8, perturbed exact means,
AxisParity with contraction and no slope limiter, analytical forcing,
the same closures and all four convergence tolerances at $2\times10^{-6}$.
All five explicit trajectories converge at CFL 0.5 with zero rejects
and zero contractions and one assembly after setup plus one per
accepted iteration. The table gives solver wall seconds and
volume-weighted mean absolute errors.

| Flux | Steps | Solve s | L1 density | L1 axial momentum | L1 radial momentum | L1 energy | L1 pressure |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Rusanov | 1700 | 0.618 | 1.643e-4 | 2.313e-4 | 1.625e-4 | 5.789e-4 | 2.251e-4 |
| HLLC | 2275 | 0.837 | 1.333e-4 | 3.115e-4 | 1.801e-4 | 4.587e-4 | 2.116e-4 |
| HLLE | 2075 | 0.781 | 1.584e-4 | 2.320e-4 | 1.612e-4 | 5.591e-4 | 2.144e-4 |
| SLAU2 | 3475 | 1.373 | 1.296e-4 | 3.056e-4 | 1.748e-4 | 4.656e-4 | 2.034e-4 |
| AUSM+-up | 2075 | 0.764 | 1.487e-4 | 3.238e-4 | 1.896e-4 | 5.039e-4 | 2.345e-4 |

In this sample the Pareto set for density error and solve time is
Rusanov, AUSM+-up, HLLC and SLAU2. HLLE's density error and time are
both larger than AUSM+-up's, while HLLE gives the lowest radial-momentum
error. The conclusion depends on the observable. For transonic D
at common steps, AUSM+-up gives the lowest density error, HLLE the
lowest pressure error and Rusanov the lowest single-sample solve time.
Unequal cost for the B and D formulations mainly measures the
additional reconstruction and control work, with the smaller
flux-dependent differences and single-trial variance unresolved.

In the stationary sweep boundaries take about 69–73% of solve
wall time. For AUSM+-up at common CFL, changing to Scalar LU-SGS
reduces 2075 to 1175 steps and 0.764 to 0.458 s, a measured 1.67×.
Using scalar CFL 4 gives 250 steps and 0.097 s, a 7.90× speedup
relative to the explicit CFL 0.5 point. This comparison varies
both method and CFL. The converged $L_1$ field differences at
common CFL are less than 0.018% of the respective MMS errors.
Assembly and boundary time have inclusive scopes. Preparation
and sweep time, reconstruction, positivity, integration and total
solve time are separate metrics. A target-based cost is undefined
when a run stalls or reaches a cap. The new transients provide
one timing per configuration with identical steps within each group.
There is no new ceiling study at free common CFL and no replicated
trajectory cost ranking.
[Stationary measurements and controls](AxisymmetricEulerSteadyAusmPlusUp.md)

### Stationary normal shocks

Mach 2 uses an aligned QUAD 36×6 test with Rankine–Hugoniot states.
Matched settings are summarized from multiple archive generations
(class C). The Constant ForwardEulerLocal CFL 0.5 runs converge.
Parity uses R3, Vertex and contraction at the same explicit CFL.
Shock width is measured between the 10% and 90% pressure thresholds.
Aligned density error removes a measured phase offset. The fixed
phase, overshoot, radial maxima, physical closure and residual
remain separate columns of `steady-shock`.

| Flux | Mach 2 Constant width, cells | Mach 2 parity width and outcome |
| --- | ---: | --- |
| Rusanov | 7.85 | 2.33, converged |
| HLLC | 2.20 | 1.44, converged |
| HLLE | 1.35 | 1.42, converged |
| SLAU2 | 2.78 | 1.24, converged |
| AUSM+-up | 1.27 | 1.41, capped at residual 0.0811 |

At Mach 6, Constant AUSM+-up explicit CFL 0.5 converges with width
1.09 cells. The historical Scalar CFL 2 controls give converged
Rusanov 4.91 and HLLE 1.25, with HLLC still above tolerance.
Reconstructed AUSM+-up and SLAU2 explicit CFL 0.5 reached their
caps with residuals 0.261 and 1.72. Cold jump, warm and perturbed
initializations have different trajectories and shock phases.
The separate Mach 6 seeded transverse histories measure differences
to unseeded controls for selected fluxes and settings. The five-way
transverse matrix is missing. Aligned profiles can retain
nearly zero radial velocity and still give limited evidence about
a perturbed shock. Neither narrow width nor small roundoff
perturbations establish an anti-carbuncle property.
[NASA normal shock relations](https://www.grc.nasa.gov/www/BGH/normal.html) ·
[Stationary shock archive](AxisymmetricEulerSteadyAusmPlusUp.md) ·
[Multidimensional robustness](EulerFluxRobustness.md)

### NASA CDV

The common CDV-89 Constant slice uses 24×12 QUAD, quasi-1D
initialization, prescribed outlet pressure, ForwardEulerLocal
CFL 1 and common stopping criteria. Its deficit is
$100(1-\dot m_{\rm out}/\dot m_{\rm quasi1D})$.
The ratio compares fluxes in the fixture. NASA's quasi-1D
pressure, Mach, mass and shock solution is a physically motivated
reference for this nozzle, with geometric modeling differences
from an exact Euler axisymmetric solution.

| Flux | Constant deficit % | Constant throat mean Mach | Constant exit/inlet total pressure | AxisParity deficit % |
| --- | ---: | ---: | ---: | --- |
| Rusanov | 23.34 | 0.482 | 0.951 | 1.539 |
| HLLC | 16.40 | 0.574 | 0.964 | 0.1730 |
| HLLE | 16.53 | 0.572 | 0.964 | 0.1732 |
| SLAU2 | 15.45 | 0.569 | 0.966 | Unconverged |
| AUSM+-up | 26.59 | 0.471 | 0.943 | Unconverged |

The three converged parity results use Scalar LU-SGS at CFL 2,
without slope limiting, from the archived quasi-1D means. The
archived settings flag differences in the grid/initialization/mode/
outlet metadata across the parity source campaigns. These values
are solution comparators of class C. The SLAU2 and AUSM+-up
CFL 0.5 explicit runs failed and the scalar alternatives at that
CFL remained unconverged. No reconstructed speed ranking follows.
The AUSM+-up Constant sensitivity with cutoff 1 at the same
CFL 1 gives 26.70% deficit, compared with 26.59% at 0.805.

At CDV-16 the reconstructed Scalar CFL 2, quasi-1D initialization
group converges for Rusanov, HLLC, HLLE and AUSM+-up. SLAU2 stagnates.
For AUSM+-up the outgoing mass error is −0.0917%,
the mean sonic location is 0.1297 m versus a throat at 0.127 m,
the throat mass flow is about 0.02410 kg/s and the relative energy
defect is $+2.67\times10^{-9}$. A total pressure ratio slightly above
one can appear in the finite 2D and sampled reduction. Interpret it
with the pressure, temperature and entropy profiles and the balance.
At CDV-75 the AUSM+-up Scalar CFL 0.5 runs from uniform and quasi-1D
means stop at a wall-time limit, with shock regions near
0.19237–0.19258 m around the quasi-1D 0.19208 m. Their estimated
local shock widths and different residuals are provisional.
Rusanov Scalar CFL 2 converges in its archived control. HLLC and HLLE
reach the iteration cap and SLAU2 stagnates in the relevant CFL 2
archives. Profile agreement and convergence are reported separately.
A long CDV-75 campaign is unnecessary for the next reconstruction work.
[NASA CDV geometry and conditions](https://www.grc.nasa.gov/www/wind/valid/cdv/cdv.html) ·
[Profiles and pressure/energy diagnostics](AxisymmetricEulerSteadyAusmPlusUp.md) ·
[CDV observable definitions](AxisymmetricEulerCDVDiagnostics.md)

## Scientific priorities and sentinels

| Concern and evidence | Small sentinel and observables | Next question |
| --- | --- | --- |
| Interior weak-Mach dissipation, analytical and paired | Mach 0.01 and 0.001 compression/shear pair plus frozen closed MMS, normalized axial interior defect | Does a changed method retain the dynamic-pressure scale while preserving acoustic behavior? |
| Boundary response, demonstrated by isolated pressure substitution | Closed QUAD at Mach 0.001 with separate wall and interior terms and its acoustic reflection check | Can a boundary improvement lower the wall defect and preserve reflection? |
| Bounds and componentwise limiting, documented on smooth boundaries and corners | Unlimited versus R3 Vertex on QUAD annulus and TRI axis corner at small levels, volume norms, local extrema and minimum coefficient | Can improved bounds or coordinated limiting retain smooth accuracy without new oscillations? |
| Flux–source balance and topology, demonstrated with controlled quadrature and new Sod slice | Uniform pressure equilibrium and D Sod QUAD/TRI/hybrid, $L_1$, $L_2$ and maximum $|u_r|$, signed internal and source ledger | Which of the interior flux, slope and integrated source defects changes under refinement? |
| Low densities, positivity and numerical domain, observed failures | Archived strong expansion plus short checks at its accepted checkpoint, trace and stage minima, contractions, fallback reasons, rejected steps and reached time | Does the next reconstruction avoid severe trace depletion? What additional hypotheses would be needed for an invariant-domain update? |
| Discontinuity fidelity and loss of convergence, demonstrated on specific fixtures | Lax and transonic B/D with a fixed step, and Mach 2 Constant/parity with residual, width and phase | Does a sharper profile retain the balance, steady convergence and tolerance to transverse perturbations? |
| Implicit approximation and acoustic stiffness, measured on restricted cases | QUAD 8×8 stationary MMS and CDV-89 Constant, matched tolerances, rate decomposition, assemblies, setup and solve time | Does an improved update reduce wall time at fixed raw residual and solution error? Low-Mach preconditioning would require its own acoustic and time-accuracy controls. |

For a discontinuous-flow baseline, use Rusanov or HLLE controls
with conservative ledgers and strict identification of the method.
Use HLLC, SLAU2 and AUSM+-up as contact and pressure-transport
comparators with their own observed robustness limits. For smooth
development keep the unlimited MMS and the axis-corner sentinel.
For weak Mach use a decomposed wall control together with local
asymptotics. A low full-domain pressure norm alone can hide a
boundary mechanism. A topology maximum can diagnose an outlier
even when an integral norm improves. These checks protect against
an isolated gain accompanied by a degradation on another regime.
[Limiter and conservation](EulerNishikawaR3Bounds.md) ·
[Steady implicit approximation](AxisymmetricEulerLuSgs.md)

## Reproduction and preservation

The [reducer](../verification/compressible/euler_flux_comparison.py)
uses only the Python standard library. The [compact inputs for the
tables](../verification/compressible/data/euler_flux_comparison)
are `runs.csv`, `metrics.csv` and `sources.csv`. The association is
by run ID and source ID. Source locations are relative to an archive
root. Each row resolved through these keys carries the benchmark,
flux identity, options, status, unit, reference and comparison class.
Missing metrics are omitted. Cost items can use overlapping timer
scopes. To reproduce a table on a fresh checkout with the compact data:

```bash
data=verification/compressible/data/euler_flux_comparison
tool=verification/compressible/euler_flux_comparison.py
python3 "$tool" validate "$data"
python3 "$tool" table "$data" matched-controls 'transonic/D' \
    'norms/L1|all|rho' 'norms/L1|all|p' 'solve_s'
python3 "$tool" table "$data" cdv 'cdv89-constant-E1' \
    'outlet_deficit' 'area_mean_throat_M' 'total_pressure_recovery'
```

With the archived inputs, rebuild into a separate directory and
compare all three files. The archive has the prespecified protocol,
isolated `git archive` build, command list, raw data, analytical
reference files, guarded runner, ledger and evidence manifest.
The archived build and runner can be pointed at another isolated
build of `bc407fd`. The linked maintained tools contain the
actual scientific pilot and its analysis.

```bash
archive=output/verification/euler-flux-comparison.aNRvTThM
python3 "$tool" collect output/verification "$archive/matched" "$archive/rebuilt"
for csv in runs.csv metrics.csv sources.csv; do cmp "$data/$csv" "$archive/rebuilt/$csv"; done
bash tools/check-format.sh
bash tools/quality.sh python
```

The isolated Release pilot compiled with GCC 15.2 and the pinned
build tools. The serial scientific phase took 17.82 s under external
guards. Each of the four Lax or transonic scheme groups takes 1,283
accepted steps, and each of the three Sod topology groups takes 400.
The maximum absolute entry in the new conservative ledger defects
is $2.01\times10^{-14}$ in the applicable integrated equation
units. No contraction was triggered in these 35 controls. The data
review checks the actual step histories, primary table values and source
paths, then regenerates the 516 run records and 18,091 metric records
byte for byte. The complete pinned clang-format and Python syntax
checks passed. The archive ledger records all guarded validation
phases, with a shared 120 s wall budget and separate static analysis
allowance. This change has no C++ translation units to analyze.
Old CTest, sanitizer and scientific evidence were reused where
applicable. No new F4 or large scientific sweep was run.

Nine historical manifests covering 3,448 checksums passed.
Four older evidence roots without a root manifest are identified
in the archive log. The before and after inventories cover their
current exact bytes alongside all other pre-existing protected
entries. The historical `LastTest.log` incident is recorded in the
preceding consolidation. The known post-incident file, local
exclusions and current Git configuration retain their pre-mission
bytes. The earlier configuration fingerprint drift remains
historically unexplained. The maintained inventory records only the
additions for this reference.

**Decision B.** The common reference is usable before further
reconstruction and limiting development. Remaining D and E items
are a five-flux evolved order study across current mesh families,
a complete perturbed-shock matrix, qualified weak-Mach boundary
alternatives and matched convergence costs on the more difficult
CDV branches. The documented comparisons and small sentinels can
identify regressions in the next development without rerunning a
general campaign.
