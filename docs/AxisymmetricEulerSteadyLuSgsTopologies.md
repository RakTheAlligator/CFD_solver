# Scalar LU-SGS on non-QUAD and deformed axisymmetric Euler grids

The reference is `f7b7e9d` plus the locally qualified LU-SGS prototype and
[AxisParity QUAD study](AxisymmetricEulerSteadyLuSgs.md). This campaign
qualifies a different set of grids using the same stationary operator and
monitor. The [first-order implicit analysis](AxisymmetricEulerLuSgs.md),
[historical IRS protocol](AxisymmetricEulerSteadyIRSCampaign.md),
[manufactured field and forcing](AxisymmetricEulerManufactured.md), and
[axis-corner study](AxisymmetricEulerAxisCorner.md) provide the comparison
and diagnostics. The numerical source files were left untouched. Diagnostic
executables are retained locally and use the same validated Release library.

## Protocol and matched configurations

The reference residual uses Rusanov, polynomial AxisParity, limiter None
and conservative positivity Contraction. All initial states are the exact
physical-volume means. The forcing and boundary data are the existing
MMS data. The solver compares all four equations at the usual cadence and
at the existing tolerances, \(2\,10^{-6}\) nominal and \(10^{-7}\) tight.
The scalar direction uses the same \(M_\tau\), frozen internal Rusanov
couplings, explicit Farfield and geometric source treatment, and one pair
of sweeps. Source terms and physical boundary fluxes remain in the
nonlinear residual. All compared methods reuse the candidate assembly.
The IRS reference uses \(C=0.50,\epsilon=0.10\) and four sweeps. It is
a separate run of ForwardEulerLocal with smoothing.

The short tests on each N=16 grid progressed through CFL 0.50, 1, 2 and
4, followed by complete nominal runs and conditional passes at 6 and 8.
The N=32 work starts with 200-iteration screens at 0.50, 1 and 2, followed
by converged comparisons at 4 and probes at 5 and 6. The reported times
are the solver loop with observation and timing instrumentation on, from
the same GCC 15.2 Release executable pinned to logical CPU 4. They
exclude reference preparation and terminal tracing. Process wall times,
instrumentation subsets and all four residual histories are archived.

## Time, convergence and stability on TRI and hybrid

A pair denotes accepted iterations and solver wall seconds. CFL 0.50
ForwardEulerLocal and IRS are matched contemporary measurements on N=16.
Repeated hybrid measurements use the median of two, and so do the two
CFL 4 scalar measurements on TRI and hybrid. The other configurations
have one sample.

| Grid | FE, CFL 0.50 | FE+IRS, CFL 0.50 | Scalar, CFL 0.50 | Scalar, CFL 1 | Scalar, CFL 2 | Scalar, CFL 4 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| TRI N=16, 512 cells | 8,700 / 9.515 | 8,150 / 9.043 | 3,850 / 4.624 | 1,900 / 2.280 | 900 / 1.083 | 500 / 0.601 |
| Hybrid N=16, 384 cells | 4,700 / 4.362 | 4,425 / 4.130 | 2,500 / 2.574 | 1,300 / 1.340 | 675 / 0.697 | 375 / 0.387 |

At matched CFL 0.50, Scalar is 2.06× faster than FE and 1.96× faster
than IRS on TRI. On hybrid the corresponding factors are 1.69× and 1.60×.
At the fastest converged settings timed in this experiment for each
method, Scalar CFL 4 is faster by 15.82× and 15.04× on TRI and 11.26×
and 10.66× on hybrid. These factors use the same nominal criteria and
different pseudo-CFLs. The FE/IRS controls were timed at CFL 0.50 only,
with no independent CFL optimization of either comparator. On hybrid,
the compared time ranges for FE, IRS and Scalar at CFL 0.50 are
4.361–4.363 s, 4.127–4.133 s and 2.573–2.575 s. The two TRI Scalar CFL 4
values span 0.601–0.602 s. All repeated fields are identical within
each timed configuration.

| Grid | Scalar CFL 4 nominal | Scalar CFL 4 tight | Higher CFL observations |
| --- | ---: | ---: | --- |
| TRI N=16 | 500 / 0.601 | 725 / 0.874 | CFL 6 converged in 2,350 / 2.817; CFL 8 hit wall guard with large oscillations |
| Hybrid N=16 | 375 / 0.387 | 550 / 0.568 | CFL 6 converged in 675 / 0.695; CFL 8 hit wall guard with large oscillations |
| TRI N=32, 2,048 cells | 875 / 3.192 | 1,475 / 5.447 | CFL 5 converged in 1,750 / 6.370; CFL 6 showed rapid residual growth |
| Hybrid N=32, 1,536 cells | 750 / 2.367 | 1,100 / 3.432 | CFL 5 converged in 950 / 2.941; CFL 6 showed residual growth |

CFL 4 is the fastest converged scalar setting timed on all four grids and
is the only one with matched nominal and tight verification on all four.
The CFL values 0.50, 1 and 2 on N=32 remain short screens without their own
convergence qualification. The N=32 FE and IRS tight reference fields are
archived. They supply scientific baselines, with 45,550 and 43,100
iterations for TRI and 47,250 and 43,075 for hybrid. Their historical
wall times are excluded from paired speed factors. The large iteration
reductions at N=32 motivate a future matched timing study on finer grids.

CFL 8 on N=16 ends at the 5 s wall guard on both grids. The accepted
global factor stays 1 and no update is rejected. The energy maxima in
the last observations vary around 248–282 on TRI and 124–186 on hybrid.
The positivity mechanism intervenes in 1,096 and 1,614 cell updates,
respectively. The minimum accepted pressures are 0.215 and 0.0843 in
the MMS scales. Invalid face and source traces are corrected by the
existing contraction as recorded by the counters. These are bounded
oscillation observations without proof of a periodic orbit. Both
runs lack stationary convergence despite admissible accepted cell
means. No result from either run is used for time-to-convergence or
spatial orders.

At iteration 320 with CFL 6 on N=32, the maximum cell energy residual
is 2,544× its initial value on TRI and 9.70× on hybrid. The latter does
not certify a plateau and both trajectories are unqualified at that CFL.
The largest raw residuals lie in the first radial row. Energy peaks
near \(x=0.927,r=0.0104\) on TRI and \(x=0.458,r=0.0104\) in the TRI
portion near the hybrid transition. At CFL 8 on N=16 the last energy
peaks are near \(x=0.792,r=0.0208\) on TRI and \(x=0.594,r=0.0313\) on
hybrid. These locations do not all lie on the physical outlet, which
limits a boundary-only explanation.

## Conservative and spatial results

The field comparison aligns physical cell IDs, centers, physical
volumes and masks. It uses absolute differences in the same weighted
L1, weighted L2 and cell-maximum L∞ norms as the reference MMS. Each
ratio divides the difference norm by the smaller of the two analytic
error norms for the same component, region and norm. The independent
terminal trace closes the signed global flux/source ledger. All
nominal and tight CFL 4 cases have zero rejected candidates, zero
contractions, and one initial plus one physical assembly per acceptance.
The tight N=32 minima throughout the accepted paths exceed 1.0014 in
density and 1.0019 in pressure. The maximum absolute stationary
balance for these two tight cases is \(1.37\,10^{-9}\); the larger
numerical ledger closure defect is \(6.3\,10^{-16}\).

| Grid | Scalar nominal–tight gap | Tight Scalar–FE gap | Tight Scalar–IRS gap |
| --- | ---: | ---: | ---: |
| TRI N=16 | 0.162% | 0.00544% | 0.0123% |
| Hybrid N=16 | 0.181% | 0.00753% | 0.00454% |
| TRI N=32 | 0.450% | 0.0429% | 0.0190% |
| Hybrid N=32 | 0.352% | 0.0350% | 0.0374% |

These are worst cases across all regions, all variables and all three
norms. Every nominal–tight ratio is below the historical 10% separation
criterion. The spatial orders therefore describe the tight solutions
with an empirical check on the effect of iterative error. The very
small gaps between converged solutions confirm agreement at the measured
spatial error scale, without an assertion of uniqueness.

| Region | TRI N=16→32, L2 order \((\rho,\rho u_x,\rho u_r,\rho E)\) | Hybrid N=16→32, L2 order |
| --- | --- | --- |
| Global | 1.80, 1.71, 2.11, 1.84 | 1.81, 1.74, 2.13, 1.94 |
| Interior | 1.95, 2.28, 1.97, 1.99 | 1.82, 2.11, 2.28, 1.87 |
| Boundary | 1.05, 1.29, 1.79, 1.31 | 1.52, 1.28, 1.90, 1.77 |
| First radial row | 2.08, 1.67, 2.35, 1.89 | 1.97, 1.78, 2.64, 1.82 |
| Axis–end corner patches | 2.01, 2.17, 2.26, 2.04 | 1.97, 2.01, 1.74, 1.88 |
| TRI/QUAD interface layer | — | 1.72, 1.73, 1.40, 1.64 |

The regional pattern agrees with the archived FE and IRS studies.
In particular, convergence at tight residual thresholds leaves the
known under-order boundary and mixed-layer norms. The preconditioner
does not remove those spatial features. No claim is made about an
asymptotic order on finer TRI or hybrid meshes.

## Boundary and geometry controls

The QUAD N=16 annulus converges at CFL 4 in 225 iterations and at
CFL 8 in 175, both at the nominal threshold and with no rejections
or contractions. The earlier uniform QUAD tube at the same N
stagnates at CFL 8. The comparison changes the first-ring volumes,
radial extent and the boundary from Axis to interior-side Farfield,
all according to the pre-existing MMS definitions. It supports a
geometry/boundary sensitivity claim. It cannot separate removal of
the axis from the effect of a different distribution of Farfield
closures and radial coefficients.

The two deformations use the exact archived IRS node maps, so physical
boundaries, forcing, and boundary data are unchanged. The orthogonal
stretch changes volumes and axial spacings. The skew adds non-orthogonality
and changes reconstruction coefficients and the pressure-source quadrature
on nonrectangular cells. Measurements at one level are nominal controls.

| QUAD N=16 grid | Max non-orthogonality | CFL 0.50, iterations / s | CFL 4, iterations / s |
| --- | ---: | ---: | ---: |
| Orthogonal stretch | 0° | 1,750 / 1.553 | 250 / 0.222 |
| Smooth skew | 15.40° | 2,325 / 2.212 | 300 / 0.299 |

Both cases converge without rejection or contraction. At shared CFL 0.50,
the four comparisons with the historical nominal fields (FE and IRS for
each shape) differ by at most 0.466% of the corresponding MMS error.
The archived regular tube needed 2,100 and 300 iterations at CFL 0.50
and 4. These counts give a geometry comparison, without using cross-session
times for speedup. This experiment provides neither fine-mesh deformed
orders nor admissibility evidence for strongly skewed or highly
stretched industrial meshes.

## Linearization, transient effects and cell order

The diagnostic uses a 128-cell TRI N=8 tube converged to \(10^{-8}\).
It builds the real integrated spatial Jacobian \(J_R\) by centred
perturbations of the accepted means using the physical reconstructed
assembler. The two perturbation sizes are \(10^{-5}\) and \(3\,10^{-6}\).
The implicit approximation uses first-order frozen Rusanov blocks and
the scalar diagonal. Write \(A=M_\tau-J_{\mathrm{approx}}=D+L+U\).
A pair of sweeps solves \(P=(D+L)D^{-1}(D+U)=A+LD^{-1}U\) in the update.
Phase-one dense references distinguish this factorization defect
from the approximation of \(J_R\). The new pilot applies the actual
semantic action of \(P^{-1}\) to every column of \(J_R\), rather than
assuming \(P=A\) or measuring the spectrum of \(A\). At the approximate
equilibrium and full \(\alpha=1\), this forms \(G=I+P^{-1}J_R\). Any
state derivative of \(P^{-1}\) multiplies the residual and vanishes at
an exact equilibrium. The approximation here uses the small measured
converged residual.

| CFL | \(\rho(G)\) | \(\|G\|_{2,V}\) | \(\|G^4\|_{2,V}\) | Dominant squared mode norm in first axis row |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 0.9679135 | 3.464 | 3.926 | 40.0% |
| 8 | 0.9911716 | 4.869 | 3.833 | 82.8% |

The norm uses \(\operatorname{diag}(\sqrt{V_i}I_4)\) as similarity
weights in the MMS conservative units. The corresponding perturbation
step changes have relative Frobenius magnitude below \(3.0\,10^{-6}\)
in both matrices. The rightmost eigenvalue of the physical volumetric
Jacobian has real part approximately −0.696. At CFL 8 the dominant
iteration mode peaks at \((0.9167,0.0833)\), with 29.9% of squared norm
in the axis–end patches. Both spectral radii are below 1 here while
the singular values allow transient amplification. Eigenvalues are
insufficient to bound that amplification. This local calculation
neither predicts a stable nonlinear CFL at N=16 or 32 nor identifies
an entire stability boundary.
[Trefethen, *Pseudospectra of Linear Operators*](https://epubs.siam.org/doi/10.1137/S0036144595295284).

The same perturbations separately trace the reconstructed geometric
source and Farfield derivatives in \(J_R\). At CFL 8, deleting the
Farfield derivative from the **diagnostic \(J_R\) only** raises
\(\rho(G)\) to 1.095; deleting the reconstructed source derivative
instead raises it to 1.056. The respective modal actions on the
unit dominant full-operator mode have weighted norms 0.388 and
0.293. Replacing the complete residual derivative with the constant
reconstruction derivative at the same base field, holding \(P\) fixed,
gives \(\rho=0.951\). These deletion/replacement operations are
counterfactual linear diagnostics. They preserve the archived
nonlinear runs and do not assign causality to one term. In particular,
they do not show that the actual omission of Farfield's derivative
from \(P\) is responsible for the higher-CFL failures.

In the physical solver, Farfield remains an explicit boundary in the
increment equation, with its physical Riemann flux in \(R\) and its
wave speed in the pseudo-time mass. A scalar acoustic addition to
\(D\) would change the preconditioner. A frozen-exterior Rusanov
derivative would instead keep the interior normal-flux Jacobian plus
dissipation in the owner block, with no derivative through the
exterior data. Neither is the exact Farfield derivative of the
production Riemann trace. As the tests do not isolate an implicit
Farfield defect, no additional approximation has been installed
or used for the reported runs.

A reverse cell numbering on hybrid N=16 CFL 4 keeps the same boundary
edges and node locations and rebuilds the compressed cell topology,
geometry and stencils. Center, volume and mask matching after
permutation is exact in the exported data. One-step updates differ
by maxima \((1.43,1.99,0.740,5.61)\,10^{-5}\), confirming a numerical
effect of the sweep order. Both runs reach the tight criterion after
550 accepts. The maximum tight terminal ratio is 0.00100% of the
corresponding MMS error. This test observes order sensitivity in the
transient iterate, with negligible change to the tested endpoint.
It does not qualify more general permutations.

## Cost and reproducibility

The scalar process uses 344,072 and 278,536 bytes of direction and
proposal workspace on TRI and hybrid N=16, and 1,392,648 and
1,130,504 bytes at N=32. These are measured payloads of the existing
workspace allocations; they exclude the common accepted and candidate
physical assemblies, pre-existing mesh and allocator bookkeeping.
The N=16 CFL 4 scalar costs per accepted iteration are 1.20 ms on
TRI and 1.03 ms on hybrid. TRI at the same CFL spends 0.507 s in
physical assembly, 0.0604 s in implicit preparation, 0.00150 s in
the forward sweep, and 0.00158 s in the backward sweep. For hybrid
these four times are 0.331, 0.0364, 0.000984 and 0.00100 s.
Starting from the original mesh, all geometry/connectivity is
prepared once; coefficients are regenerated from each accepted
field. The workspaces and ownership remain suitable for rebuilding
on a later mesh without extending this experiment's API.

Run from the repository root with the usual pinned Release build.

~~~bash
source tools/quality-versions.sh
build="$quality_dir/build/gcc-release"
"$cmake_dir/bin/cmake" --build "$build" --target cfd_axisymmetric_euler_mms
timeout --kill-after=.5s 17s "$build/cfd_axisymmetric_euler_mms" \
    steady axis 32 tri parity 4 1e-7 4500 15 exact \
    --steady-method scalar-lusgs --positivity contraction --limiter none --timings on
~~~

Change `tri` to `hybrid` for that mesh. For the explicit or IRS
comparison, leave out `--steady-method`, choose CFL 0.50 and
add `--residual-smoothing implicit-jacobi --irs-coefficient .1 --irs-sweeps 4`
only for the IRS run. Adjust the wall and iteration guards to match
the recorded protocol for each comparison. Exact continuation and
the checkpoint formats were not modified, and continuation is
not inferred from saved diagnostic cell fields.
[Checkpoint contract](EulerContinuationCheckpoint.md).

The ignored archive `output/verification/euler-scalar-topologies.P69V7hkP/`
contains the commands, raw and reduced CSVs, logs, build commands
for the diagnostic drivers, checksums and time accounting. The bounded
experimental and validation jobs used 115.76 s in summed process wall
time and 115.23 s in summed user plus system CPU time. They ran serially
under a shared guard. This excludes compilation and archive I/O.
The earlier QUAD and IRS manifests were checked. The phase-one results
were reused with a repeat of the algebraic and stationary LU-SGS
tests. The two Release LU-SGS suites and three targeted ASan/UBSan
suites pass, as do the exhaustive format check and Python script
checks. The maintained C++ is unchanged, so the verified earlier
clang-tidy and full Release results remain applicable. No F4 run,
production integration or checkpoint change was made.

## Decision B

Treat CFL 4 as the qualified reference for the sampled smooth TRI,
hybrid and QUAD cases. The replicated nominal–tight comparisons show
agreement with FE and IRS on both additional topologies, and the N=16
paired timings support meaningful speedup. The CFL 6 loss of effective
damping with refinement and the CFL 8 admissible nonconvergent
trajectories justify a targeted qualification before wider integration.
A useful next step is a matrix-free perturbation study on the actual
N=32 first ring and TRI/QUAD transition at CFL 4–6, followed by a
converged benchmark on finer non-QUAD meshes. The present evidence
does not demand a change to the implicit operator or a replacement
by Block LU-SGS.
