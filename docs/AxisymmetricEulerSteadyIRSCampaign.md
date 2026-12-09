# Stationary axisymmetric Euler IRS campaign

Reference 23a7dfc and the existing [experimental filter](AxisymmetricEulerSteadyResidualSmoothing.md).
The [previous nominal pair](AxisymmetricEulerSteadyIRSQualification.md)
is reused. This campaign studies the unit axisymmetric MMS tube with
Rusanov, AxisParity, no slope limiter, conservative positivity
contraction, local Forward Euler/Jacobi and safeguarded Newton
Farfield. Each paired run starts from the same analytic conservative
means. Implementation changes are confined to the local experimental
pilot and analysis tools.

## Controls and interpretation

The spatial operator returns an integrated residual \(R_i\) per cell.
Its normalized rate uses the physical volume \(V_i\) of revolution.
The experimental filter smooths this rate on internal face neighbors,
with symmetric conductances \(2V_iV_j/(V_i+V_j)\).
The local step and accepted global backtracking factor are applied
after filtering. The monitor continues to use the **raw** operator on
the accepted field. The initial raw L1, L2 and maximum agree for each
new matched pair. The monitor uses L1 and the cell maximum, with a
one-percent reduction target, observation interval of 25 and three
confirmations. Field/flow changes, balances and stagnation retain their
existing policy. The nominal tolerance is 2e-6 and the tight tolerance
is 1e-7. Tight runs start a new monitor from analytic initial means.

Errors are conservative mean differences against the continuous MMS
projected with \(2\pi r\,dx\,dr\). L1 and L2 use physical-volume
weights within the region. Linf is the cell maximum. The regional
definitions retain the fixed interior, the exterior boundary cells
touching a nonzero-area face, the first axis ring of width \(h=1/N\),
and the fixed axis/end patches \(r<1/8\), \(x<1/8\) or \(x>7/8\).
On hybrid meshes the mixed face layer and fixed-width interface
strip are distinguished. The independent Python reduction checks
the cell order, centers and volumes and re-integrates the polynomial
on radial slices. It reproduces the stored MMS errors within 1e-14
and supplies historical axis/end patch errors where absent. The
discrete balance uses an independent trace of the **original** face
and source integrals on each accepted terminal field.

The nominal-to-tight norm divided by the smaller of the two MMS
errors is the empirical iterative-to-spatial separation indicator.
It must be below 10% at both levels to report an order from tight
solutions. Its scope is the measured difference between two fields.
The division is made separately for every norm, component and
nonempty region. A stagnated or paused field is archived for
diagnosis and excluded from order and speedup claims.

## QUAD N=32 at CFL 0.50

| Run | Status | Accepted steps | Loop assemblies | Loop (s) | Process (s) |
| --- | --- | ---: | ---: | ---: | ---: |
| FE, nominal archive | Converged | 26,825 | 26,826 | 59.940 | 59.99 |
| IRS 0.50/4, nominal archive | Converged | 16,300 | 16,301 | 36.692 | 36.74 |
| FE, tight | Converged | 46,425 | 46,426 | 81.689 | 81.725 |
| IRS 0.50/4, tight | Converged | 26,950 | 26,951 | 47.553 | 47.591 |

The tight speedup is **1.717×** process wall and **1.718×** loop.
The reduction in iterations is 42.0%. The tight runs were timed in
the same session. The mean assembly costs are 1.655 and 1.646 ms
and the mean loop costs
are 1.760 and 1.765 ms per step. The IRS kernel costs 15.6 µs/step.
Preparation took 25–27 ms and traced balance plus CSV exports 3.8–3.9 ms.
There is no checkpoint I/O in those figures. Both calculations had
zero rejections and zero corrected traces, and minimum accepted
\((\rho,p)\) of (1.001889, 1.002517) and (1.001894, 1.002524).
The largest absolute physical net rate is 1.24e-9 and 5.26e-10
and the arithmetic ledger discrepancy at most 3.25e-16.
The last raw maximum over all variables is 9.20e-8 and 9.92e-8.

| Tight field | No IRS MMS L1 / L2 / Linf | IRS MMS L1 / L2 / Linf |
| --- | --- | --- |
| rho | 8.00551e-06 / 1.0067e-05 / 3.22133e-05 | 8.00551e-06 / 1.00671e-05 / 3.22136e-05 |
| rhou | 1.79885e-05 / 2.03391e-05 / 5.1989e-05 | 1.79885e-05 / 2.0339e-05 / 5.19889e-05 |
| rhov | 1.14104e-05 / 1.47711e-05 / 5.52605e-05 | 1.14105e-05 / 1.47711e-05 / 5.52604e-05 |
| rhoE | 3.10413e-05 / 4.3909e-05 / 0.000192611 | 3.10413e-05 / 4.39092e-05 / 0.000192613 |

Across the six comparisons between the four nominal/tight fields,
the largest ratio to the matching MMS error is **0.733%**.
The largest nominal-to-tight ratios are 0.571% (FE) and 0.721%
(IRS). The tight-to-tight ratio falls to **0.0282%**. The first
ring and fixed axis/end patches pass the same gate as the global
norms. The most sensitive ratios occur in the second or third
axis ring for radial momentum, where the corresponding
discretization error is already small.

## QUAD spatial refinement

The historical N=8 and 16 QUAD fields use the same domain, mesh
family, reference averages, sources, reconstruction, positivity
mode and CFL. The archived N=8 tight tolerance is 2e-8. N=16 and
32 use 1e-7. The N=16 nominal history starts from a perturbation
and its tight comparison starts from analytic means. The gate
on N=16 fields passes with a maximum ratio of 0.149%, so the
difference in starts is included in the observed sensitivity.
The oldest fields predate safeguarded Newton. The archived
matched Farfield trials at the three levels found fixed-step
conservative differences of order 1e-15, below 7e-15 absolute
in any component and below 2.3e-13 in normalized residual
histories. The previous converged N=8 pair agrees in global
error norms to relative 1e-9. Those controls establish
roundoff-sized differences for their tested trajectories.
See [Farfield evidence](EulerFarfieldPressureSearch.md).

| Component | Global 8→16 L1 / L2 / Linf | Global 16→32 L1 / L2 / Linf |
| --- | --- | --- |
| Density | 2.31 / 2.40 / 2.22 | 2.05 / 2.06 / 1.80 |
| Axial momentum | 1.74 / 1.76 / 1.58 | 1.95 / 1.88 / 1.47 |
| Radial momentum | 1.79 / 1.78 / 1.50 | 2.04 / 2.02 / 1.85 |
| Total energy density | 2.16 / 2.02 / 1.46 | 2.06 / 2.10 / 1.64 |

| Region | 8→16 L2 (rho, mx, mr, E) | 16→32 L2 (rho, mx, mr, E) |
| --- | --- | --- |
| Fixed interior | 1.84, 1.95, 1.90, 1.78 | 1.85, 2.09, 2.18, 1.68 |
| Boundary | 2.22, 1.59, 1.56, 1.64 | 2.93, 1.73, 1.80, 1.77 |
| First axis ring | 2.13, 2.20, 2.96, 1.82 | 2.01, 2.11, 2.97, 1.86 |
| Fixed axis/end patches | 2.04, 2.24, 1.99, 1.90 | 2.02, 2.17, 2.05, 1.97 |

Global integral-norm slopes on 16→32 support near-quadratic
accuracy over these levels. Axial momentum peaks, boundary
norms and fixed-interior energy do not establish uniform order
two. The nearly cubic radial-momentum slope applies to the
shrinking ring in a parity-constrained component. The variation
in slopes across three levels leaves the asymptotic rates open. The
complete L1/L2/Linf regional tables, errors and maxima are archived.

## Why the same filter is unstable on non-QUAD N=16

At CFL 0.50 and epsilon 0.50 with four sweeps, both IRS runs
started to grow after an initial decrease and then reached the
native stagnation stop at iteration 5,000. Nominal and tight
thresholds gave the same trajectories. On hybrid and TRI, the
largest final raw residual is about 309 and 389, compared with
0.0307 and 0.0404 at initialization. The counts of corrected
cell observations accumulated over accepted steps are 2,699
and 10,666. There were no rejected candidates and the accepted
global step factor stayed one. Admissibility is therefore
compatible with growing or oscillating residuals. The terminal
ledger still closes arithmetically, while the maximum physical
imbalance grows to 0.0670 and 0.0858.

To isolate the instability, use the tight FE field and build
the centered finite-difference Jacobian \(J\) of the original
rate \(R/V\). Form the frozen tangent of the accepted update,
\(G=I+cD B_m J\), with \(D=\operatorname{diag}(V_i/\sigma_i)\)
repeated by component, \(\sigma_i\) the physical wave sums,
\(B_m\) the actual finite-sweep map and \(c\) the CFL.
The differentiation uses relative increments 1e-5 and 3e-6
with a unit lower scale. The matrix is 1,536 square for
hybrid and 2,048 square for TRI. Freeze the local step
coefficients at the tight FE field, where the maximum
raw rate is below 1e-7 and no reconstruction correction
was observed. The exact-root derivative of the coefficients
would multiply a zero rate. The resulting stability evidence
applies to the frozen, full-step tangent near the tight FE field.

| Mesh | Spectral radius of G, FE | Spectral radius of G, IRS 0.50/4 | Dominant eigenvalue of D B_m J, IRS | Squared mode amplitude in first ring |
| --- | ---: | ---: | --- | ---: |
| Hybrid 16 | 0.9985831 | 1.0031706 | −0.0048379 ± 0.2115022 i | 91.5% |
| TRI 16 | 0.9992324 | 1.0042370 | −0.0029121 ± 0.2135600 i | 96.3% |

Both finite-difference steps reproduce the amplifying eigenvalues
and the corresponding eigenvectors have defects below 1e-13 in
the finite matrices. The norm is Euclidean on the cell/component
coefficients. The hybrid mode peaks in the TRI region at
\((x,r)=(0.417,0.0208)\), with 53% of its squared amplitude in
the interface strip and under 1% in the fixed axis/end patches.
The TRI mode peaks at \((0.854,0.0208)\), with 34% in those
patches. The mode shapes extend along the first ring beyond
the corrected axis–boundary stencil. The saturated nonlinear
energy maxima occur at \((0.417,0.0208)\) and \((0.792,0.0208)\)
on hybrid and TRI respectively.

The most weakly damped real parts of \(DB_mJ\) remain negative on
both meshes. The failure is an oscillatory mode outside the
Forward Euler disk. For a mode \(\lambda\) with negative real
part, the discrete modulus reaches one at
\(c=-2\operatorname{Re}\lambda/|\lambda|^2\). The single-mode
bounds for the displayed modes are approximately 0.216
(hybrid) and 0.128 (TRI). The controlled CFL 0.25 runs still
showed late growth on both meshes, agreeing with the probe.
These mode-specific values are upper bounds for stability
of the frozen matrix.

At CFL 0.50, two sweeps with epsilon 0.50 also fail. With epsilon
0.25 and four sweeps, hybrid converges more slowly than FE and
TRI stagnates. At epsilon 0.10 both N=16 tubes converge with no
repairs or rejections. The probe's radii for epsilon 0.10 are
below one. The solver continues to use the same filter; the
change is an explicit choice of experimental coefficient.
The zero-residual and finite-pass balance discussion in the
[earlier qualification](AxisymmetricEulerSteadyIRSQualification.md#filter-scope-and-recommendation)
still applies. In particular, injectivity of even sweeps at a
fixed point does not imply preservation of the Forward Euler
stability region.

## Non-QUAD refinement with the weaker filter

The fine-grid comparisons use the same CFL and monitor as the
coarse pairs. Hybrid runs precede TRI because the observed
hybrid N=16 solve costs less. The refined tests compare FE and
four sweeps with epsilon 0.10 from independent analytic starts.
These runs use the same mesh family and boundary sampling per
refinement as the earlier stationarity study.

| Grid | Threshold | FE steps | IRS steps | FE process (s) | IRS process (s) | FE/IRS |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Hybrid 16 (384 cells) | nominal | 4,700 | 4,425 | 3.537 | 3.272 | 1.081 |
| Hybrid 16 | tight | 6,525 | 6,875 | 4.793 | 5.047 | 0.950 |
| TRI 16 (512 cells) | nominal | 8,700 | 8,150 | 7.427 | 6.942 | 1.070 |
| TRI 16 | tight | 12,525 | 12,125 | 10.745 | 10.466 | 1.027 |
| Hybrid 32 (1,536 cells) | nominal | 28,950 | 26,425 | 61.577 | 57.095 | 1.079 |
| Hybrid 32 | tight | 47,250 | 43,075 | 99.406 | 92.098 | 1.079 |
| TRI 32 (2,048 cells) | nominal | 23,325 | 23,925 | 57.372 | 59.626 | 0.962 |
| TRI 32 | tight | 45,550 | 43,100 | 112.026 | 107.039 | 1.047 |

All rows converged with one initial spatial assembly and one
per accepted step, no rejected candidates, no backtracking
and no positivity contractions. The detected gain varies
with mesh, resolution and target. The filter itself takes
5–7 µs/step at N=16 and 23–29 µs/step at N=32. Small
wall-time differences should be interpreted with the timing
dispersion controls. Only the graph and four component work
arrays are stored. On this 64-bit build, the steady filter
payload is approximately \(152N_C+32N_E+8\) bytes for \(N_E\)
internal faces, excluding object metadata and transient setup
storage. At N=32 this is about 214 KiB (QUAD), 306 KiB
(hybrid) and 398 KiB (TRI). The sweeps reuse those arrays.

The weakest nominal-to-tight separation ratio among these
pairs is 0.525% (hybrid N=32), well inside the 10% gate. Tight
FE versus IRS differs by at most 0.00254% on hybrid N=32 and
0.0506% on TRI N=32 relative to MMS error. The ratios use all
regions and all norms, so they also cover the interface and
the first axis ring. This supports comparability at the
resolved stationary error scale.

| Region | Hybrid 16→32 L2 (rho, mx, mr, E) | TRI 16→32 L2 (rho, mx, mr, E) |
| --- | --- | --- |
| All cells | 1.81, 1.74, 2.13, 1.94 | 1.80, 1.71, 2.11, 1.84 |
| Fixed interior | 1.82, 2.11, 2.28, 1.87 | 1.95, 2.28, 1.97, 1.99 |
| Boundary | 1.52, 1.28, 1.90, 1.77 | 1.05, 1.29, 1.79, 1.31 |
| First axis ring | 1.97, 1.78, 2.64, 1.82 | 2.08, 1.67, 2.35, 1.89 |
| Fixed axis/end patches | 1.97, 2.01, 1.74, 1.88 | 2.01, 2.17, 2.26, 2.04 |
| TRI/QUAD interface layer | 1.72, 1.73, 1.40, 1.64 | — |
| Fixed interface strip | 1.73, 1.76, 1.97, 1.75 | — |

The L2 slopes in the two cell-type subdomains of the hybrid
32 mesh span 1.82–2.30 on triangles and 1.67–2.05 on QUADs.
The interface layer loses more radial accuracy than the
fixed-width strip. TRI shows the clearest separation between
interior and boundary slopes. The table uses the tight FE
sequence and the archive at N=8. The weak-filter sequence
independently passes at N=16 and 32. The complete orders
for both adjacent level pairs, all norms and regions are
preserved in the CSV tables. These are spatial errors of the
same discrete operator over the tested meshes.

## CFL margin on QUAD

The production local steady validator accepts CFL up to one.
The isolated high-CFL pilot explicitly arms an input limit of
three for this experiment. It uses the same step computation,
operator, filter, backtracking and monitor. This pilot runs
fresh states and never produces continuation checkpoints.
A matched run below one checks the equivalence of the two pilots.

| CFL and grid | FE | IRS 0.50/4 |
| --- | --- | --- |
| 0.75, N=8 | Converged, 1,450 steps | Converged, 1,050 steps |
| 1.00, N=8 | Decaying at 1,800-step cap | Converged, 900 steps |
| 1.25, N=8 | Flat/growing at cap | Converged, 825 steps |
| 1.50, N=8 | Growing at cap | Late growth at cap |
| 0.75, N=16 | Decaying at 4,000-step cap | Decaying at cap |
| 1.00, N=16 | Growing at cap | Decaying at cap |
| 1.25, N=16 | Growing at cap | Decaying at cap |
| 0.55, N=32 | Wall limit, 55,032 steps, 96.04 s | Converged, 20,100 steps, 35.44 s |
| 0.60, N=32 | Stagnated, 19.77 s | Converged, 28,350 steps, 49.92 s |
| 0.75, N=32 | Stagnated, 6,250 steps | Stagnated, 10,000 steps |

At CFL 0.75 on N=32, the last largest raw cell rate is
5.12e-2 without IRS versus 7.43e-4 with IRS. The IRS history
initially improves, then stalls and grows. Neither trajectory
incurred a rejection or positivity contraction. This observation
separates admissibility and nonlinear stability. The promising
N=8 and 16 results at CFL 1.00 and 1.25 therefore provide
short-screen evidence only. The loss of progress at CFL 1.50
on N=8 stopped the escalation to 2.00 and 3.00, and the loss
of convergence at 0.75 on N=32 stopped refined cases above it.
The IRS runs at CFL 0.55 and 0.60 converged while the paired
FE runs were incomplete. The last raw maximum of FE at the
0.55 cap was 2.56e-5. A time-to-convergence ratio requires
two completed runs. The IRS iteration count at each setting
exceeds the archived IRS count at 0.50. The 0.60 field lies
within 0.746% of the tight baseline's MMS error in the worst
norm and region. This is a sampled stability margin with an
iteration penalty, so the search for better performance stays
at CFL 0.50.

## Limited parameter study at CFL 0.50

| QUAD N=16 epsilon / sweeps | Native outcome | Steps | Process (s) |
| --- | --- | ---: | ---: |
| 0.10 / 4 | Converged | 4,775 | 3.020 |
| 0.25 / 2 | Converged | 4,500 | 2.842 |
| 0.50 / 2 | Converged | 4,550 | 2.879 |
| 0.50 / 4 | Converged | 4,675 | 2.977 |
| 1.00 / 4 | Reached step cap | 6,000 | 3.786 |

All comparisons use the same paired raw criteria and four conservative
equations. The strongest setting remained above the cell maximum
threshold at its cap, with a final largest raw maximum of 3.17e-6.
It generated no state rejection. The modest fastest candidate
on N=16, epsilon 0.25 with two sweeps, was rechecked with a
fresh matched reference on N=32. It converged in 21,925 steps and
38.512 s. Epsilon 0.50 with four sweeps reproduced 16,300 steps
in 28.690 s. Both had zero rejections and zero corrections.
The coarse ranking reversed, so the demonstrated nominal
and tight setting on N=32 is retained. The non-QUAD tests already
show the limitations of transferring it across mesh families.

Three serial 750-step repeats per timing mode on QUAD N=16
separate existing internal spatial clocks from the external
loop clock. Clocks off/on produce bit-identical numerical
observations, final fields and traced balances within each
method. The FE medians are 0.623/0.627 ms per step, with ranges
0.621–0.629/0.625–0.630. The IRS medians are 0.632/0.632 ms,
with ranges 0.631–0.634/0.627–0.632. The observation clock and
IRS kernel clock are common to these repeats. These ranges
qualify the dispersion of a short sequence under one set of
conditions. The long paired N=32 solves supply the actual
estimates of time to convergence. Costs from different
sessions are not used to multiply speedups.

## Axisymmetric geometry controls

The optional N=16 controls preserve QUAD connectivity, domain
boundaries and their imposed data. They displace the axial node
coordinate by \(0.045 w(x)g(r)\), with
\(w(x)=t^2(3-2t)\), \(t=\min(1,4\min(x,1-x))\).
The stretch uses \(g=1\) and the skew uses \(g=\sin(2\pi r)\).
Radius stays unchanged. All radial slices remain ordered because
the axial derivative is bounded below by 0.73. The central strip
retains its original cell widths and volumes even where it
shears. The mesh quality check uses the angle between the
meridional owner-to-neighbor line and the face normal.

| Grid | Min/max volume divided by regular-cell volume | Max angle | FE process (s) | IRS process (s) | FE/IRS |
| --- | --- | ---: | ---: | ---: | ---: |
| Regular | 1.000 / 1.000 | 0° | 3.519 | 2.962 | 1.188 |
| Stretch | 0.7525 / 1.2475 | 0° | 1.884 | 1.919 | 0.981 |
| Skew | 0.7615 / 1.2385 | 15.40° | 3.916 | 3.345 | 1.171 |

All pairs reached nominal convergence at CFL 0.50. The worst
FE/IRS field gaps relative to the pair's MMS errors are 0.325%,
0.077% and 0.225% respectively. The IRS energy L2 errors are
1.883e-4, 1.921e-4 and 2.821e-4. Axial stretching can remove
the performance gain even with unchanged connectivity and
orthogonal faces. The skew retains a gain on this grid.
Changing the geometry also changes the WLS coefficients and
switches nonrectangular cells from the product pressure-source
rule to the polygon rule. The comparison separates an orthogonal
volume variation from combined non-orthogonality, reconstruction
and quadrature effects. It contains one level per geometry.
See [flux and source quadrature](AxisymmetricEulerExperimentalSpatial.md).

## Decision C: performance is specific to the tested configuration

IRS is useful on the regular QUAD tube at CFL 0.50 with
epsilon 0.50 and four sweeps. It maintains the resolved
stationary accuracy and reduces time to the same tolerance
by 1.63× nominal and 1.72× tight. Refining TRI and hybrid
with those settings would extrapolate past a demonstrated
N=16 instability. The weaker setting reaches comparable
solutions on both topologies but yields modest or negative
time gains depending on resolution and tolerance. The
extension of the sampled CFL margin on QUAD N=32 did not
decrease the iteration count. The orthogonal stretch
exhibits another performance reversal.

Keep IRS experimental. A future selection would need
stability and time evidence for its intended mesh and
boundary regime, including nonmanufactured flows. The
observed coefficient and topology dependence leaves no
general setting qualified here. Exact continuation would
require the method identity and its epsilon/sweep
parameters, as well as the existing accepted-state and
monitor records. The sweeps start from the raw residual
on each iteration. This campaign archives diagnostic cell
fields for all completed and gracefully stopped runs.
They contain no IRS continuation state. A wall-limited
record is terminal under the [current v2 contract](EulerContinuationCheckpoint.md#exact-continuation).
Reinitializing from a saved field is a distinct calculation.

## Reproduction and evidence

The local archive `output/verification/euler-irs-campaign.ZcKiHxkY/`
contains the exact commands, build scripts, binary, per-case histories,
geometry and conservative fields, budget ledger and figures.
`tables/overview.csv` joins outcomes and effective settings.
`tables/performance.csv` distinguishes preparation, assembly, filter,
update loop and traced balance/export time. The archive uses
serial processes on the recorded Lenovo configuration. Prior
and current measurements retain their separate timing provenance.

For example, replay the tight QUAD IRS case in a fresh directory
from the repository root.

```bash
ref=output/verification/euler-irs-campaign.ZcKiHxkY
out=$(mktemp -d output/verification/irs-replay.XXXXXXXX)
mkdir "$out/runs"
cp "$ref/run.py" "$ref/measured/pilot-run" "$out/"
python3 "$out/run.py" simulation quad32-tight-irs quad 32 .50 1e-7 .50 145
rg '^steady_result,CONVERGED,' "$out/runs/quad32-tight-irs/result.csv"
```

The phase scripts preserve the mesh and algorithm choices.
Recompilation requires the original experimental build artifacts
and the already installed pinned tools. The historical archive
manifests and local exclusion SHA-256 were checked. The new
archive manifest covers the result files, tools and report assets.

## Validation and preservation

The GCC 15.2 Release pilot builds, reconstructed steady and checkpoint
tests, and the elementary IRS graph executable passed. Clang 23.1.7
ASan/UBSan covered the graph, selected IRS traces, the high-CFL and
skew branches, and the read-only tangent probe. The repository-wide
pinned C++ format check, explicit formatting checks on the local
experimental units and Python syntax checks passed after correction
of the plot label. Clang-tidy covered five experimental translation
units with the pinned blocking and advisory policies. The first
pass identified the pilot assembly counters' namespace storage.
The rebuilt instrumentation keeps the state local to the function.
The two affected units passed the repeat check. Numerical records
and assembly counts match byte for byte before and after the
instrumentation change on the regular, high-CFL pilot and skew
sentinels. The measured binaries are preserved in the archive.

The complete accounting is in the archive's budget files.
The numerical/validation total is about 1,424 s of the 1,800 s
allowance, including dedicated chart generation and a conservative
charge for preliminary reductions. The two static analysis passes
total 74.40 s of their separate 120 s allowance. Compilation is
separate. Six historical evidence manifests and the existing
local exclusion file were checked. The production worktree
content matches the reference commit and the new artifacts remain
local. The scope of validation is the experimental campaign and
its affected code paths. The previous production CTest evidence
is reused.
