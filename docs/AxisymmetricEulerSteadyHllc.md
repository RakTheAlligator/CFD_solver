# Experimental HLLC for stationary axisymmetric Euler

**Decision B.** HLLC works in stationary verification. With Scalar LU-SGS it
converges on the reduced smooth tests and the Constant CDV-89 comparison.
On reconstructed normal shocks and CDV-75 the paired results leave that
combination unqualified. The most informative follow-up would isolate the
slow residual decay and radial motion on the matched Mach 2 cut shock.
The evidence does not justify exposing stationary HLLC in the case
catalogue or changing the implicit approximation.

## Spatial operator and local pseudo-time

The baseline is `d3608de`. The pilots reuse the interior flux selected by the
common Euler spatial assembler. Its HLLC kernel retains the existing wave
estimates, contact state, intermediate-state admissibility checks and
Rusanov fallback policy. The present comparison uses the stationary
revolved areas, face and pressure-source quadratures, reconstructions,
limiters and positivity contraction already used by the Rusanov runs.
Axis, slip wall, Farfield and characteristic boundary conditions retain
their own fluxes. The original HLLC article establishes the contact-wave
construction. The exact implemented estimates and their checks are described
in the repository. [Toro, Spruce and Speares, 1994](https://doi.org/10.1007/BF01414629)
[Euler HLLC implementation](EulerHllc.md)

For a cell of revolved volume \(V_i\), the integrated residual \(R_i\)
adds sources and subtracts outward fluxes. The owner and neighbor receive
the same numerical flux with opposite signs. The local proposal is
\(\Delta\tau_i=C V_i/W_i\), with \(W_i\) assembled from the same
quadrature points and surface weights as the physical flux. A successful
HLLC evaluation contributes \(\max(|S_L|,|S_R|)\). A fallback point
contributes the Rusanov spectral bound and uses the Rusanov flux at that
point. Boundary contributions always use their own closure's speed.

Scalar LU-SGS uses that proposed pseudo-step in the pseudo-time mass
diagonal \(V_i/\Delta\tau_i\). Its spatial blocks still use the
first-order frozen Rusanov approximation from accepted cell means.
The internal and slip-wall diagonal contributions use the original
spectral bound \(|u_n|+a\) and its face maximum where applicable.
These coefficients describe the approximate solve. They are separate
from the HLLC interface-wave estimates and do not supply the physical
flux or the convergence residual. The paired sweeps map an exactly zero
\(R_i\) to zero increment. [Scalar LU-SGS integration](AxisymmetricEulerScalarLuSgsIntegration.md)

Both steady updates use the existing global transaction and reuse the fully
assembled accepted candidate. A typed HLLC model failure while constructing
a candidate triggers global halving. The same failure on the accepted
state is terminal without retries. The fallback ledger records
`iteration,face,quadrature-point,reason` on complete accepted assemblies,
including the initial one. Both buffers are reserved at setup for the
fallback option. Trial HLLC model rejections are counted separately from
fallback events. The pilots leave all ordinary model compatibility and raw
residual, field-change and balance checks in place. The numerical option is
verification-only, with experimental HLLC checkpoint input and output
explicitly refused. Historical Rusanov, IRS and Scalar LU-SGS checkpoint
bytes are unchanged.

## Independent checks and reduced MMS

The HLLC unit tests compare every cell's integrated residual and spectral
sum in the steady drivers against a traced spatial assembly, and the raw
L1 residual and throughflow against the actual transient driver.
The traced internal contributions cancel in the full revolved-volume
balance. A uniform compatible axial field stays radially balanced and
admissible. Two interior diaphragm faces of an opposing-stream fixture
exercise the fallback, one per radial ring at \(x=0.5\), with a rejected
star pressure and quadrature index zero. Separate tests expose an invalid
accepted-state model without a retry and force a failed candidate that
becomes valid under global halving. The tests check transaction preservation,
accepted-assembly reuse and the zero implicit direction independently.

The smooth comparison uses the axis-touching \(N=8\) tube, AxisParity,
no slope limiter, contraction, the same perturbed initialization,
and the existing analytic forcing and volume-averaged references.
The native absolute targets were \(2\times10^{-6}\).
All four cases below converged at CFL 0.50. The times include the one
initial and one full physical assembly per accepted iteration.

| Case | Flux / update | Iterations | Solver s | Volume-weighted L1 density | L1 axial momentum | L1 radial momentum | L1 energy density |
|---|---|---:|---:|---:|---:|---:|---:|
| A | Rusanov / Euler local | 1700 | 0.620 | 1.643e-4 | 2.313e-4 | 1.625e-4 | 5.788e-4 |
| B | HLLC / Euler local | 2275 | 0.853 | 1.333e-4 | 3.115e-4 | 1.801e-4 | 4.587e-4 |
| C | Rusanov / Scalar LU-SGS | 1175 | 0.458 | 1.643e-4 | 2.313e-4 | 1.625e-4 | 5.788e-4 |
| D | HLLC / Scalar LU-SGS | 1175 | 0.494 | 1.332e-4 | 3.115e-4 | 1.801e-4 | 4.586e-4 |

The largest absolute accepted-field difference between the two solved HLLC
trajectories is \(3.73\times10^{-7}\) in energy density, and
\(3.40\times10^{-7}\) for the corresponding Rusanov pair. This agrees with
the common root to the scale of the stopping error. HLLC reduces L1 density
and energy errors here and increases both momentum errors. The single-run
solver time ratio for HLLC Euler local versus Scalar is 1.73. The
corresponding Rusanov ratio is 1.35. The scalar runs also converged at CFL
1, 2 and 4 for both fluxes. At CFL 4 both took 250 steps and about 0.10 s.
A TRI \(N=8\) control at CFL 2 converged in 600/625 steps with Rusanov/HLLC.
Its greatest conservation ledger defect was \(1.04\times10^{-15}\).
There were no rejections or positivity corrections in these MMS runs. No
spatial order or general stable CFL is inferred.

## NASA CDV

The matched nozzle calculations use the existing 24-by-12 mesh, the
independent quasi-1D cold start, and unchanged inlet and outlet closures.
AxisParity uses the same R3, Vertex and contraction options in both fluxes.
The quasi-1D solutions and NASA tables provide comparison states and
throughflow. They do not model the exact two-dimensional Euler field.
[NASA CDV benchmark](https://www.grc.nasa.gov/www/wind/valid/cdv/cdv.html)
[Project reference and geometry](AxisymmetricEulerCDV.md)

### CDV-89

Only the Constant pair at CFL 4 reached the terminal criteria in the
selected CDV-89 comparisons. The total-pressure loss in the table compares
the mass-flux-weighted **outlet boundary** total pressure to the imposed
inlet reservoir total pressure. An independent isentropic
PressureOutlet replay with the outgoing normal invariant reproduced the
integrated numerical outlet mass flow to within \(10^{-12}\) kg/s.

| Flux with Constant and Scalar LU-SGS | Iterations / solver s | Peak raw residual | Outlet kg/s | Deficit to quasi-1D | Outlet total-pressure loss | Internal entropy production / R (kg/s) |
|---|---:|---:|---:|---:|---:|---:|
| Rusanov CFL 4 | 3975 / 1.170 | 1.66e-6 | 0.01784479 | 23.34% | 4.558% | 8.305e-4 |
| HLLC CFL 4 | 5350 / 1.767 | 1.78e-6 | 0.01945890 | 16.40% | 3.333% | 6.579e-4 |

HLLC reduces the mass-flow deficit by 6.94 percentage points and the
internal entropy production by 20.8%, with a 51% increase in measured
time to the same stopping contract. The largest defect in closing the
two finite-volume conservation ledgers was \(1.07\times10^{-13}\) in
native SI rate units. The remaining 16.4% deficit is substantial.

The signed internal diagnostic sums \([\psi]S-[v]\cdot\widehat F\) with
cell-mean entropy variables \(v\), \(\psi=\rho u_n\), and the actual
integrated flux \(\widehat F\) on each internal face. For reconstruction
this measures the contribution to the cell-mean discrete entropy balance.
It is not a nonnegative entropy-stability certificate. The diagnostic
excludes boundary contributions and separately reports the sum of
negative face contributions. [Reference entropy balance](AxisymmetricEulerCDVDiagnostics.md)

The reconstructed pair at CFL 2 ended at 4,200 iterations. Rusanov and
HLLC then had outlet deficits of 2.24% and 0.465%, first-to-last
area-mean total-pressure losses of 0.790% and 0.273%, and raw peaks of
\(1.20\times10^{-4}\) and \(4.50\times10^{-5}\). These are intermediate
fields. At CFL 4 the Rusanov run stagnated and the HLLC run reached the
wall limit with raw peaks near 19 and 17. Those high-CFL endpoints can
look plausible in mass flow while failing the residual criterion badly.
The reductions on this nozzle establish neither an all-Mach property nor
stationarity for the reconstructed calculation.

### CDV-75 and CDV-16

The CFL 2 Scalar LU-SGS Rusanov result converged in 2,375 steps and
reproduced all 288 archived accepted conservative cell records exactly.
The paired HLLC run remained about 49 times above the absolute raw
target after 7,000 steps. Its sonic-drop markers over the rings were
191.98–192.15 mm, versus 191.02–191.28 mm for Rusanov and 192.08 mm
from the independent quasi-1D reference. With local pressure endpoints
as in the archived diagnostic, the HLLC transition occupied 17.2 mm
versus 26.0 mm. This shows a sharper transonic feature at the iteration
limit. It leaves the stationary HLLC shock unresolved as a numerical
verification result. At CFL 4 the HLLC terminal raw peak rose to about
48 despite an admissible field. The first-to-last total-pressure
recoveries for the CFL 2 profiles were 88.94% and 88.82% for HLLC and
Rusanov. Excluding two columns on either side of the marker, the HLLC
area-mean total pressure fell 0.65% upstream and 0.017% downstream. The
Rusanov changes were a 0.19% rise upstream and a 0.54% drop downstream.
The two samples have different remaining residuals, and these regional
values do not establish smaller losses on both sides.

The complementary reconstructed CDV-16 HLLC run converged at CFL 2
in 3,675 steps, with all 24 outlet points supersonic. Its critical flow
was \(0.02412122\) kg/s, 0.0081% above the quasi-1D reference. The
area-mean total pressure increased about 0.32% between the first and
last sampling sections. Throughflow and raw convergence do not prove
discrete isentropy.

## Stationary normal shocks

These paired cases preserve the conservative cut-jump initialization,
36-by-6 QUAD mesh, AxisParity, R3 with Vertex bounds, contraction and
the common terminal targets. Shock width uses the pressure rise between
10% and 90% of the Rankine–Hugoniot jump, using volume-weighted axial
profiles. The shock phase may drift within this constant-section tube,
so the original cut coordinate does not define a unique stationary phase.
[Normal-shock verification protocol](AxisymmetricEulerSteadyLuSgsShocks.md)

| Mach / CFL | Flux / update | Status | Raw peak | Width in columns | Solver s |
|---|---|---|---:|---:|---:|
| 2 / 0.5 | Rusanov / Euler local | Converged, 1475 | 7.84e-7 | 2.33 | 0.732 |
| 2 / 0.5 | HLLC / Euler local | Converged, 2000 | 3.50e-7 | 1.44 | 1.076 |
| 2 / 0.5 | Rusanov / Scalar | Converged, 1750 | 6.22e-7 | 2.33 | 0.974 |
| 2 / 0.5 | HLLC / Scalar | Cap, 4000 | 1.26e-4 | 1.44 | 2.387 |
| 2 / 4 | Rusanov / Scalar | Converged, 350 | 1.57e-7 | 2.33 | 0.196 |
| 2 / 4 | HLLC / Scalar | Cap, 10500 | 4.20e-6 | 1.44 | 6.255 |
| 6 / 4 | Rusanov / Scalar | Converged, 1025 | 7.95e-7 | 2.09 | 0.573 |
| 6 / 4 | HLLC / Scalar | Cap, 4000 | 1.86e-3 | 1.58 | 2.464 |

The converged Mach 2 explicit HLLC solution is sharper. Its pressure
overshoot is 0.45% of the physical jump, versus 0.54% with Rusanov.
Its resolved plateau recovery of total pressure, about 72.09%, agrees
with the Rusanov result. Its radial velocity remains at roundoff.
Scalar HLLC at CFL 4 still has a maximum radial velocity of
\(6.53\times10^{-4}\) in the nondimensional tube after 10,500 steps.
At Mach 6 and CFL 0.5 the four comparisons all cap at 4,000. HLLC Euler
local reaches a raw peak of 0.102, versus 0.502 with Rusanov. At CFL 4
HLLC Scalar has a pressure overshoot of 1.37% versus the converged
Rusanov 0.25%. Its radial velocity maximum is 0.0070 versus
\(8.40\times10^{-5}\). This HLLC endpoint still has a nonzero raw
defect. The contraction activates 2,144 advancing cell events in
that run versus 18 with Rusanov. Supplied means stayed admissible.
Neither the tighter transition nor the smaller early raw peak
establishes a faster converged result at Mach 6.

The Mach 2 TRI control at CFL 2 used 24-by-4 columns and rings for 125
steps. Both fluxes remained admissible with no rejected candidate.
HLLC produced a larger raw peak (0.281 versus 0.179) and a larger
radial-speed maximum (0.0272 versus 0.0238). These startup fields do
not establish multidimensional shock robustness. No anti-carbuncle
correction was tested.

## Fallback, cost and reproducibility

The main experiments used HLLC strict. They had no rejected attempts.
The explicitly fallback-enabled Constant CDV-89 control was
bitwise identical to the strict control after 500 steps, with zero
fallback activations. Enabling fallback reserved 25,920 bytes of
point-location storage for its two assemblies. The deliberate
double-rarefaction test activated the fallback on both diaphragm
faces. The policy therefore remains distinct, even when it makes no
numerical difference to the tested nozzle trajectory.

The separate 500-step instrumented CDV-89 Constant runs at CFL 2 had
501 assemblies each. Rusanov and strict HLLC measured respectively
0.0509/0.0693 s for internal flux evaluation,
0.0936/0.1116 s for assembly, and 0.0452/0.0449 s for the
implicit diagonal preparation and sweeps combined. The corresponding
solver times were 314/349 µs per step. The flux measurement includes
the per-evaluation timer overhead, and these single runs are suitable
for locating cost rather than assigning a precise performance ratio.
The physical flux adds no new implicit workspace. The common Scalar
LU-SGS work arrays used 239,624 bytes on this mesh. Strict HLLC
reserved no fallback-location storage. Cost comparisons for capped
cases describe work per step or bounded progress.

With the pinned GCC Release build and verification enabled, the
following commands reproduce representative uninstrumented comparisons.
Use new files for outputs and preserve the process guards.

```bash
bin=.quality-tools/build/gcc-release
for flux in rusanov hllc; do
    for method in forward-euler scalar-lusgs; do
        timeout 6s "$bin/cfd_axisymmetric_euler_mms" steady axis 8 quad parity .5 2e-6 3400 5 perturbed \
            --flux "$flux" --steady-method "$method" --positivity contraction
    done
    timeout 10s "$bin/cfd_axisymmetric_euler_cdv" solve 89 24 12 B 4 quasi1d 13000 8 --flux "$flux"
    timeout 10s "$bin/cfd_axisymmetric_euler_cdv" solve 75 24 12 D 2 quasi1d 7000 8 --flux "$flux"
    timeout 9s "$bin/cfd_axisymmetric_euler_steady_shock" 2 quad 36 6 C .5 jump 4000 7 --flux "$flux"
done
```

The exact commands, controls, status files, timeout settings, raw
records and reduction script are in
`output/verification/euler-steady-hllc.vxQoYOmC/`.
User configuration, checkpoint formats, the physical flux kernels
and the Scalar LU-SGS equations were left unchanged.

Nine targeted GCC Release suites, six Clang ASan/UBSan suites and
a short sanitized CDV HLLC run passed. The full formatting check
and the blocking clang-tidy policy on all eight changed C++ units
passed with LLVM 23.1.7. Existing advisory diagnostics remain visible.
Historical checkpoint witnesses for explicit Rusanov, explicit Rusanov
with IRS, and Rusanov Scalar LU-SGS were reproduced bit for bit
against the executable captured at `d3608de`. The CDV, integration
and consolidation archive manifests and local instructions/exclusions
also verified. The full CTest matrix, full sanitizers, GitHub Actions
and wider refinement campaigns were deferred. No F4 case was run.


The serial guarded ledger totals **107.52 s elapsed**, **105.29 s user CPU**
and **1.50 s system CPU**, including the initial Release assertion diagnostic,
paired runs, sanitized control and reductions. Clang-tidy used **46.07 s
elapsed**, **82.38 s user CPU** and **1.35 s system CPU** under its separate
guard. Compilation and archive reads are separate.

## Follow-up — convergence on reconstructed shocks

**Decision B for the next integration.** Expose stationary HLLC with
ForwardEulerLocal in the verified smooth and moderate-shock settings
in a separate integration task. Keep the Scalar LU-SGS pairing
experimental. It has documented successful settings, including the
reconstructed subsonic nozzle without R3, but lowering the pseudo-CFL
did not qualify cold-start reconstructed shocks. No defect was
demonstrated in the wave sums, implicit coefficients or paired sweeps.
The present task leaves the catalogue and checkpoint contract intact.

### Mach 2 from the common cut jump

The 36-by-6 QUAD geometry, pressure outlet, R3 Vertex bounds, contraction
and monitor are the same as in the original comparison. The four
columns of residuals below are the dimensionless raw cell maxima in
density, axial momentum, radial momentum and energy. The absolute
threshold is 2e-6 for each component. The solver also retains all its
reduction, field-change and balance criteria.

| Method and pseudo-CFL | Status / accepted steps | Raw cell maxima in equation order | Solver s |
|---|---|---|---:|
| AxisParity, Euler local, 0.50 | Converged / 2000, archived | 3.50e-7, 1.80e-7, 7.48e-15, 1.71e-7 | 1.076 |
| AxisParity, Scalar, 0.25 | Stagnated / 7500 | 7.87e-5, 6.51e-5, 1.24e-5, 7.54e-5 | 11.150 |
| AxisParity, Scalar, 0.50 | Stagnated / 6250 | 1.85e-4, 1.52e-4, 3.42e-5, 1.83e-4 | 3.727 |
| AxisParity, Scalar, 1 | Iteration cap / 16500 | 3.44e-6, 1.42e-6, 8.65e-8, 2.84e-6 | 9.857 |
| AxisParity, Scalar, 2 | Stagnated / 15000 | 3.81e-6, 1.72e-6, 8.72e-8, 3.19e-6 | 8.942 |
| AxisParity, Scalar, 4 | Iteration cap / 10500, archived | 4.20e-6, 2.08e-6, 1.18e-7, 3.61e-6 | 6.255 |
| Constant, Euler local, 0.50 | Converged / 1525 | 1.38e-6, 2.18e-7, 2.22e-15, 9.31e-7 | 0.243 |
| Constant, Scalar, 0.50 | Converged / 1625 | 1.52e-6, 2.51e-7, 5.64e-8, 9.85e-7 | 0.366 |
| Constant, Scalar, 2 | Converged / 575 | 1.27e-6, 4.05e-7, 1.01e-7, 7.53e-7 | 0.130 |

The initial screens at CFL 0.25, 1 and 2 reached only
1.72e-4–1.89e-4 by 2,200 iterations. The longer runs show that lowering
the CFL is insufficient over the tested horizons, with different
plateau levels and terminal classifications. There was no rejection,
contraction or fallback in the Mach 2 cold runs. Each used one
initial and one physical assembly per accepted step. At matched CFL
0.50, Constant Scalar is slower than Constant Euler local. Constant
Scalar at CFL 2 reaches the same terminal contract faster than
Constant Euler local at CFL 0.50 on this one case. The three
converged Constant profiles have widths of 2.198–2.201 columns and
plateau total-pressure recovery 72.09%. Their widths cannot be
compared as an implicit speedup against reconstructed solutions.

At CFL 4 the archived mass residual fell through 6.33e-6 at 4000,
then was 4.17e-6 at 8000 and 4.20e-6 at 10500. Over the last
20 observations, its range was 4.194e-6–4.199e-6.
Energy and axial momentum also remained above their targets,
while radial momentum fell below its target. The early residual
history was nonmonotone. The late samples show slow drift and a
plateau, without the large oscillations seen during establishment.
Mass, radial momentum and energy peak in cell 198 at
(x, r) = (0.51389, 0.91667). Axial momentum peaks in the adjacent
cell 197 at x = 0.48611 in the same outer row. The terminal radial
velocity maximum is 6.53e-4, versus 1.41e-14 in the converged
explicit field. The density-inventory marker changed from 0.504514
at step 3005 to 0.504503 at step 10500, about 0.0004 column.
The residual does not represent a rapid translation of the shock.
The plateau is spatially concentrated close to the front and wall.

Replaying the reconstructed face points gives no observed HLLC fan
branch switch between the archived steps 3005 and 10500, with counts
204 one-sided left, 339 left-star and 237 right-star. Sparse samples
cannot rule out switches between snapshots. R3 active counts for
density, axial momentum and energy stayed at 141, 142 and 146 in
those snapshots. Three radial coefficients crossed the active
threshold and the largest change of any coefficient was 0.0127.
The integrated radial pressure source changed from 3.06597 to
3.06601 in the nondimensional tube. Removing R3 on the very same
late field, while retaining AxisParity and contraction, raised the
initial raw peak from 4.20e-6 to 1.92. This checks sensitivity to
the limiter. The Constant comparison and these snapshots do not
establish that R3 alone caused the slow relaxation or justify a
Jacobian derivative through a change of branches.

### Same-field direction and fixed-point checks

The inverse read of the archived shock CSV reconstructs momenta from
density and primitive velocities. Cell identity, centers and volumes
are checked. This imports a diagnostic field to roundoff, with fresh
observer history. Reassembling the explicit terminal field gives
raw maxima (3.504e-7, 1.805e-7, 7.48e-15, 1.712e-7), matching the
recorded values. Each of the four Scalar segments declares convergence
after 75 accepted steps at CFL 0.50, 1, 2 and 4. The maximum terminal
density drift is 2.03e-7 across all four segments, and the final shock
widths span 1.44029920–1.44029935 columns. Neither boundary acceptance
nor positivity or fallback masked a larger raw residual. The imported
field already passed the absolute residual criteria, so this is a
check near a fixed point and does not qualify establishment from the cut.
The largest first density increment rises from 2.09e-9 at CFL 0.50
to 1.23e-8 at CFL 4.

On the common unresolved CFL 4 endpoint, 1000 additional steps at CFL
0.50 lowered the raw maximum to 2.94e-6 with Euler local and 3.27e-6
with Scalar. Both are still above threshold. Over 100 more steps at
CFL 4, Scalar slightly increased it from 4.1989e-6 to 4.1999e-6.
The density changes are of order 1e-5 over the longer comparison, with
little change in the radial velocity or coefficient activation set.
The successful cold explicit solution and the slow continuation by
either update on the late field point to trajectory-dependent damping.
The evidence does not establish a distinct discrete equilibrium or
prove instability of the tested explicit fixed point.

The diagnostic reweights HLLC speeds at the actual flux quadrature
points, including the characteristic boundary speeds, and agrees with
the assembled speed sums to a relative tolerance of 2e-14. On the late
field, the interior reconstructed HLLC speed divided by the implicit
Rusanov cell-mean speed ranges from 0.9515 to 1.0304. The two speeds
play different roles. Recomputing dimensional neighbor blocks and
the scalar diagonal independently on a sparse face list gives a
maximum relative direction difference of about 2e-16 for the tested
states. The first accepted increments and local pseudo-steps also
match the diagnostic predictions. The checks use the existing normal
physical Jacobian from the independently verified algebra, with no dense
global matrix and no differentiation of HLLC, R3 or contraction.

### Mach 6 and the nozzle branches

Mach 6 was screened using the Constant Scalar configuration that
converged at Mach 2, with both fluxes at CFL 2 and the same cut jump.
Rusanov converged at 725 accepted steps with raw maximum 5.11e-7,
peak radial speed 4.16e-10 and width 4.91 columns. HLLC capped at
8500 steps with raw maximum 0.407, radial speed 0.0231 and an
inventory marker near x = 0.058. A phase-consistent plateau recovery
and time-to-convergence factor are unavailable for the HLLC field.
Its face and source traces remained admissible, with conservative
ledger defects below 1e-15 and zero contraction, rejection or fallback.
The results give a separate strong-shock robustness limitation,
even with Constant. They do not diagnose carbuncle from the
transverse signature alone.

For CDV-89, the R3 pair was initialized separately from each earlier
4200-step solution. The two original runs shared quasi-1D initial
data and the same prescribed boundaries. Each new segment reused the
same flux, settings and CFL 2 as its own cold leg. The unlimited
pair started from the same archived unlimited Rusanov cell averages
for both fluxes, with contraction retained. Cell identifiers, centers
and volumes match exactly. These are new diagnostic initializations
with fresh monitor histories. The R3 and CDV-75 observation records
were additionally checked against their original cold-start residual
references and unchanged absolute criteria.

| CDV-89 case at CFL 2 | New segment result | Raw peak | Outlet kg/s | Deficit to quasi-1D | Last/first section total pressure | Internal entropy / R (kg/s) |
|---|---|---:|---:|---:|---:|---:|
| Rusanov, R3 | Converged, 4575 / 3.937 s | 9.85e-7 | 0.02274960 | 2.264% | 0.99204 | 1.143e-4 |
| HLLC, R3 | Stagnated, 7500 / 7.043 s | 3.34e-4 | 0.02316599 | 0.476% | 0.99724 | 2.579e-5 |
| Rusanov, unlimited | Converged, 5775 / 3.575 s | 1.59e-7 | 0.02291856 | 1.539% | 1.00080 | 7.977e-5 |
| HLLC, unlimited | Converged, 9550 / 6.661 s | 1.96e-6 | 0.02323642 | 0.173% | 1.00326 | 1.097e-5 |

Rusanov R3 satisfies the original cold-start tests on consecutive
observations. The HLLC R3 projection stays nonconverged despite its
closer outlet flow. HLLC without R3 retains a lower throughflow error
and a smaller signed internal entropy term in the matched converged
pair. The section pressure ratio exceeds unity slightly in both
unlimited profiles. That ratio uses first and last area-mean samples,
and is distinct from the boundary-weighted loss in the Constant study.
The section total-temperature ranges are 55.47–55.68 K and
55.53–55.61 K for Rusanov and HLLC unlimited. Their peak section
Mach values are 0.771 and 0.795. All outlet samples stay subsonic and
use the same 6136.33 Pa static outlet pressure. The reservoir inlet
total pressure remains 6894.76 Pa. Static inlet trace pressure was
not separately measured in this follow-up. Complete wall, Mach,
pressure and total-temperature profiles are in the archive.
The NASA target is quasi-one-dimensional. The smaller deficit is
a measured improvement against that target, without a claim about
the exact two-dimensional Euler solution. [NASA CDV benchmark](https://www.grc.nasa.gov/www/wind/valid/cdv/cdv.html)

The converged unlimited pair used 5776/9551 physical assemblies,
with 2.850/5.461 s spent assembling and 0.515/0.852 s in the
implicit preparation and sweeps, approximately including diagonal
factoring. The HLLC terminal time is larger both because more
assemblies were needed and because the mean assembly cost was larger.
The earlier separately instrumented flux costs cover the Constant
operator and are not transplanted to these reconstructed timings.

CDV-75 was initialized from the archived HLLC CFL 2 endpoint with
the same reconstructed operator and original physical controls.
After 5000 additional iterations it stagnated with peak 1.59e-4.
No observation passed the full original stationary contract.
The transonic regime and shape are nearly unchanged from the
previous HLLC endpoint. The ring markers span 191.98–192.15 mm,
the local width is 17.23 mm, and the mass flow is 0.02412148 kg/s.
The converged Rusanov comparator retains a 26.03 mm local width.
The HLLC section total-pressure drops away from the shock are about
0.65% upstream and 0.02% downstream by the same two-column exclusion.
These values characterize a bounded HLLC endpoint. They cannot
establish stationary pressure-loss accuracy or speed. The new
observations use the original normalization and do not claim exact
checkpoint continuation. CDV-16 was left to the archived qualification.

### Scope and next integration

| Combination | Evidence and status |
|---|---|
| HLLC strict, ForwardEulerLocal | Verified shared operator and transactions. Qualified on the tested smooth fields and the converged reconstructed Mach 2 QUAD case. Stronger or multidimensional discontinuities remain experimental. |
| HLLC strict, Scalar LU-SGS | Verified frozen Rusanov direction and matched small-residual behavior. Qualified on the reported smooth cases, Constant Mach 2 and the specific converged CDV controls. Cold-start reconstructed Mach 2, the Constant Mach 6 control and the reconstructed CDV-75 endpoint remain insufficiently qualified. |
| HLLC with Rusanov fallback | Implemented and verified on a forced star-pressure failure in the preceding mission. The matched nozzle check used no fallback. No new fallback-qualified shock is claimed. |
| Verification-only constraints | Stationary HLLC in the user catalogue, exact HLLC steady continuation, HLLC with IRS and the HLLC/Block LU-SGS pairing remain outside the supported interface. |

A future HLLE comparison has a specific robustness purpose. The known
HLLC star-pressure failure in strong expansion and the multidimensional
strong-shock sensitivity provide controls for comparing strict HLLE,
strict HLLC and HLLC with fallback. They do not explain the admissible
Mach 2 plateau. Any positivity result tied to a first-order homogeneous
update needs a separate analysis with reconstruction, axisymmetric
sources and this pseudo-time transaction. A low-Mach comparison should
remain a separate test of spatial dissipation with SLAU2 or AUSM+-up.
[Einfeldt, Munz, Roe and Sjögreen, 1991](https://doi.org/10.1016/0021-9991(91)90211-3)

### Evidence, reproduction and time ledger

The archive is
`output/verification/euler-steady-hllc-followup.i0flaO09/`.
Its shell scripts use the existing guard, one numerical process at a
time, and CPU 4 for the comparisons. The archived tube and CDV
adapters are isolated diagnostic programs, compiled against the
unchanged Release library. Their source and guarded commands are
preserved. These commands illustrate replay in a **fresh output
archive** with the corresponding scripts and immutable old inputs.

```bash
bash "$archive/build.sh"
bash "$archive/build-cdv.sh"
bash "$archive/warm.sh"
bash "$archive/cdv-followup.sh" r3
bash "$archive/cdv-followup.sh" unlimited
python3 -B "$archive/reduce.py"
```

The measured wall total is **141.32 s** against a 120 s allocation.
The final CFL 0.25 command recorded **78.11 s** externally despite a
14 s external guard, a normal native exit and 11.15 s of solver time.
The extra elapsed time is not accounted for by the recorded solver
work and coincided with the interrupted execution. The raw timing
record is retained without correction. No further experiment was
launched after detecting the overrun. CPU totals were **70.72 s user**
and **0.08 s system**. Compilation is separate. The guarded ledger
includes failed setup and reporting attempts from the isolated
diagnostic adapters. Their archived raw outputs are kept apart from
the completed runs.

The maintained C++ files match their pre-follow-up SHA-256 values.
The prior nine Release suites, six ASan/UBSan suites, formatting,
targeted clang-tidy and byte-identical Rusanov checkpoint validations
remain applicable to those unchanged files. The new diagnostic
programs were built and exercised in Release. They were not given a
separate sanitizer or clang-tidy run, and no new full CTest or CI
validation was executed. The historical HLLC, shock and CDV archive
manifests and local instructions/exclusions were checked. No F4,
catalogue integration, checkpoint change, commit or push occurred.
