# Qualification of axial Euler discontinuities

## Scope and fixtures

This study compares the current Rusanov-based axisymmetric Euler operators with their existing reconstruction, limiter and positivity options. The production implementation, axial and radial quadratures, Nishikawa R3 formula, regularization and vertex bounds are held fixed. The study distinguishes the findings on a one-dimensional axial solution from those on mesh-induced transverse perturbations and on a smooth radially expanding flow.

| Label | Reconstruction | Integrator | Slope limiter | Positivity |
|---|---|---|---|---|
| A | Constant | Forward Euler | None | Existing mean checks |
| B | Constant | SSP-RK2 | None | Existing mean checks |
| C | Conservative polynomial parity | SSP-RK2 | None | Conservative contraction |
| D | Conservative polynomial parity | SSP-RK2 | R3, default vertex bounds | Conservative contraction |

All axial problems use \(\gamma=1.4\), \(u_r=0\), a unit-length, unit-radius tube and a diaphragm at \(x=1/2\). The conditions are Axis at \(r=0\), SlipWall at \(r=1\) and Transmissive at both axial ends. The time horizon keeps every exact wave inside the domain. The analytical and numerical initial states have strictly positive density and pressure.

| Fixture | Left \((\rho,u_x,p)\) | Right \((\rho,u_x,p)\) | End time | Cap per step |
|---|---|---|---:|---:|
| Sod | (1, 0, 1) | (0.125, 0, 0.1) | 0.05 | \(0.01/N_x\) |
| Lax | (0.445, 0.698, 3.528) | (0.5, 0, 0.571) | 0.05 | \(0.01/N_x\) |
| Strong double rarefaction | (1, -2.5, 0.4) | (1, 2.5, 0.4) | 0.05 | \(0.01/N_x\) |
| Transonic, modified Sod | (1, 0.75, 1) | (0.125, 0, 0.1) | 0.05 | \(0.01/N_x\) |
| Pressure ratio \(10^5\) | (1, 0, 1000) | (1, 0, 0.01) | 0.004 | \(0.0015/N_x\) |

Sod follows the established shock tube in [Sod's 1978 comparison](https://www.sciencedirect.com/science/article/pii/0021999178900232). The Lax test uses the conventional named data as tabulated by Abgrall and Crisovan. Lax's paper provides the underlying weak-solution setting. The transonic and strong-pressure data are Toro's tests with the end times above. [Lax 1954](https://doi.org/10.1002/cpa.3160070112) · [Lax fixture values](https://link.springer.com/article/10.1186/s40323-015-0055-3) · [Toro, Chapter 4](https://doi.org/10.1007/b79761_4)

The axial refinement holds the four radial rings fixed. At \(N_x=50,100,200\), the QUAD grids have \(200,400,800\) cells and \(454,904,1804\) faces. This is axial refinement of a radially invariant exact solution. It also changes the cell aspect ratio. The TRI and hybrid checks use the same parent rectangles at \(N_x=50,100\), each TRI cell being one half of a parent. Pure TRI has 400/800 cells and 654/1304 faces, while the axial hybrid has 300/600 cells and 554/1104 faces. The hybrid's left half is TRI and its interface is \(x=1/2\).

The runs use face CFL \(0.2\), at most 6,000 accepted steps, 12 attempts per step and 1,200 total rejections. An independent timeout guards each process. The common step cap determines all baseline comparisons at fixed resolution, apart from the terminal clip. The ordinary fixtures take 251, 500 and 1,000 steps. The first count includes the roundoff-sized terminal remainder after 250 nominal steps. The pressure fixture takes 134, 267 and 534 steps. The divisor-two checks halve the cap, preserving the CFL setting. No accepted step was shortened below that requested target by CFL or backtracking in these tests. The histories record the actual minimum and maximum step, the final time, all accepted steps, and the cumulative rejection count.

The original short Sod fields at \(100\times4\) for A, C and D are reused from the [positivity qualification](EulerConservativePositivity.md). Initial means, compatible quadrature, cap and end time agree. The archive stores velocity and density, so the two conservative momenta in the reused profile are recovered from their product to stored precision. B supplies the time-integration comparison at \(N_x=100\) for Sod and Lax. The double rarefaction at the same resolution is recorded again to obtain conservative profiles and stage and location diagnostics missing from its historical summary.

## Independent solution and measurements

The independent pressure-curve intersection, fans and shocks come from the Riemann Book implementation. The reducer loads the exact functions from a pinned, BSD-licensed source blob, replacing the generic nonlinear-library call with a bracketed scalar root calculation for these fixtures. It checks Rankine–Hugoniot residuals at the shocks and contacts and confirms positivity of the exact plateau states. The wave speeds and star states are provided as numeric tables. This code is separate from the C++ farfield solver or the numerical flux under test. [Riemann Book Euler chapter](https://www.clawpack.org/riemann_book/html/Euler.html) · [Clawpack reference implementation](https://github.com/clawpack/riemann_book/blob/master/exact_solvers/euler.py)

The left fan of the transonic problem has similarity speeds \(-0.433216\) and \(+0.299871\), with the exact sonic point at \(x=0.5\). The strong-pressure case gives \(p_*=460.894\) and right shock speed 23.5175. In the symmetric rarefaction \(a_*=\sqrt{0.56}-0.5>0\), \(\rho_*=4.0243\,10^{-3}\) and \(p_*=1.7727\,10^{-4}\). The contact has zero strength there. Thus the low-pressure state is a strict positive state rather than a vacuum.

The reference for a cell is
\[
  \overline U_C^*=\frac{1}{V_C}\int U^*(x,t)\,
        \pi\big(r_+(x)^2-r_-(x)^2\big)\,dx .
\]
The integrals split at every wave position, including both ends of a rarefaction. On this family the vertical radial endpoints are affine in \(x\) on each cell. The conservative fan polynomials for \(\gamma=7/5\) have degree at most seven. Multiplication by the radial cross-section factor adds at most degree two. Five-point Gauss therefore integrates each smooth contribution exactly in real arithmetic. The reducer checks the weights against the mesh's independent physical volume. Global and regional \(L_1\) and \(L_2\) normalize by the selected physical volume, and \(L_\infty\) is the largest cell error there. Velocity and pressure use \(u_x(\overline U_C^*)\) and \(p(\overline U_C^*)\) as the exact reference. These are the diagnostics of the exact conservative means, distinct from primitive averages and point values. The PDF plots axial parent averages and their corresponding projected references. Cell norms on TRI still use the separate triangle reference integrals.

The local smooth mask excludes a distance \(2\Delta x\) from shock, contact and rarefaction-edge positions. Rarefaction bands include the fan and a \(2\Delta x\) padding on either side. The two discontinuity bands have the same padding from their position. Bands can overlap. The transverse diagnostics also report the first radial row and the \(2\Delta x\)-wide strip centered at the hybrid seam.

For shock thickness use the pressure jump; for contacts use density. Normalize the field by the two exact local plateau values, then interpolate the numerical axial parent profile across the 10%, 50% and 90% levels. The 50% crossing estimates position and the 10–90% distance defines the primary thickness; the 25–75% core distance gives a narrower measure. A window ends before the midpoint to an adjacent wave and has maximum extension 0.08. If crossings cannot be ordered within the window, the width is unreported. This avoids assigning a shock thickness to an adjacent contact layer. For oscillations the normalized envelope includes both local plateaux and the projected exact values within the window. Excursions outside that envelope are reported as fractions of the signed jump. This accounts for a cell cut by a shock and for pressure computed from the resulting mixed conservative mean. A fan propagation marker uses the midpoint of the velocity change and its projected exact location. The transonic case also measures the zero of \(u_x-a\).

## Accuracy, waves and oscillations

Global errors in density at the middle QUAD level \(N_x=100\) are:

| Case | \(L_1\) A | \(L_1\) C | \(L_1\) D | \(L_2\) D | \(L_\infty\) D |
|---|---:|---:|---:|---:|---:|
| Sod | 0.01059 | 0.00610 | 0.00627 | 0.01666 | 0.06445 |
| Lax | 0.03687 | 0.01239 | 0.01452 | 0.05083 | 0.34270 |
| Double rarefaction | 0.03661 | 0.01849 | 0.02307 | 0.04941 | 0.17623 |
| Transonic | 0.01197 | 0.00676 | 0.00672 | 0.01846 | 0.08395 |
| Pressure ratio \(10^5\) | 0.10738 | 0.05889 | 0.06225 | 0.32593 | 2.89560 |

D reduces density \(L_1\) versus A by about 37–61% on these five middle-grid cases. Its density \(L_1\) slopes from 100 to 200 range from 0.43 to 0.91. Both reconstructed methods have nonmonotone coarse-to-middle density errors in the strong double rarefaction. In that case D actually increases velocity \(L_1\) relative to A from 0.1288 to 0.1324 at \(N_x=100\), while C gives 0.0648. At this resolution the two fan markers miss their references by about 0.0353 with D and 0.00984 with C. At \(N_x=100\), Lax with D gives density \(L_1=0.00183\) in the smooth mask versus 0.01452 globally. No global second-order claim follows from the smooth region or the measured slopes.

At \(N_x=200\) the Sod shock has 10–90% widths of 6.58, 1.70 and 2.08 cells for A, C and D. The Lax shock has 6.09, 1.80 and 2.31 cells. At that Lax level the numerical contact is displaced by 0.00521, 0.000371 and 0.00157, respectively. The C and D contact widths are 4.75 and 5.33 cells. The A contact still lacks an isolated 10–90% transition in its window. For Lax at \(N_x=100\), pressure excursions around the shock with C are 5.59% and 5.91% of the jump in the two directions. D brings them below 0.045%. For Sod at \(N_x=200\), the corresponding C percentages are 5.70% and 8.24%; D gives 0.92% and 0.42%. The transonic \(N_x=100\) sonic location error is \(+0.01721,+0.00498,+0.00578\) for A, C and D. The strong-pressure shock at \(N_x=200\) is displaced by \(+0.00416,+0.00123,+0.00170\), respectively. The pressure case's shock and contact remain close; unresolved local widths are retained in the table rather than inferred from the overlapping profiles.

The importance of checking the complete profile is illustrated by the middle-grid pressure extrema. In the transonic case C has final pressure range [0.07850, 1.01771] and D [0.09912, 1.00459] against the exact projected range [0.1, 1]. In the ratio-\(10^5\) case C reaches 1021.32 and D reaches 1000.14 on the high side. R3 usually reduces these excursions substantially. It can increase dissipation in the fans and contacts and does not impose a strict monotonicity bound.

Changing A to B at identical steps changes \(L_1(\rho)\) by 0.4% on Sod and 0.6% on Lax. The measured cap halvings change each of the four reported axial \(L_1\) norms by at most 0.13% at the selected resolutions. This comparison concerns the norms of the errors, not the norm of the difference of the two states. Position, oscillation and transverse behaviour remain separately measured.

### What causes the remaining dissipation

The large A→C improvement and the small A→B difference show that the measured broadening of the original reference mainly tracks its piecewise-constant traces at the chosen step sizes. C→D isolates the slope-limiter effect together with its interaction with positivity. The widest D contact and shock in Lax remain tied to the reconstructed trace jumps actually seen by Rusanov.

For an axial face the instrumented operator reports the signed mass viscosity density \(-\lambda(\rho_R-\rho_L)/2\) from the actual corrected traces and from constant traces on the **same cell means**. At the final Lax contact band at \(N_x=100\), the sums of physical face area times absolute face-mean mass viscosity are 0.196 with C and 0.321 with D. The same means with constant traces give 4.78 and 4.33, respectively. At the shock they are 0.882 and 0.929 for C and D. At the high-pressure contact, D gives 27.1 instead of C's 31.2 as both trajectories have different jumps. The measurements give a local scale of the Rusanov term; they are neither a time-integrated error decomposition nor a replacement-flux comparison. Rusanov uses an acoustic-scale signal speed even for the contact mode, where pure characteristic transport moves at \(u_x\). This leaves a mechanism for excess contact viscosity. The share of the remaining solution error it causes independently of the limiter cannot be assigned without a matched comparison of fluxes.

## Admissibility, localization and transverse velocity

All complete runs reach the requested final state without an inadmissible-mean acceptance or a rejected trial. The largest absolute accepted-step balance defects over all new axial and radial tests are \(4.74\,10^{-13}\) in energy and \(1.78\,10^{-15}\) in axial momentum. The largest cumulative defects are \(1.19\,10^{-12}\) and \(1.71\,10^{-14}\), respectively, with the largest energy residual in the high-pressure family. At \(N_x=100\) for the strong double rarefaction, the smallest accepted \((\rho,p,I)\) are \((0.01190,0.003480,0.008699)\) with C and \((0.01163,0.007718,0.01929)\) with D. They remain above the exact star minima at this resolution. The histories and CSV files include minima of the three admissibility quantities in every run.

The counts below refer to accepted advancing-stage uses, including each side of an internal face separately. The stage record shows activation times. Snapshots at initialization, one quarter, one half, and the end measure the candidate limiter afresh on the accepted state and locate activations. This replay is outside solver timings. At the end of the middle-grid double rarefaction, D limits 272 of 400 cells using \(1-\phi>10^{-12}\); 76 of 76 are active in each padded fan region. The corresponding active-cell counts are 224 for Lax, 140 for transonic Sod and 208 for the ratio-\(10^5\) case. The minimum four-component coefficients there are 0.157, 0.00105, 0.0736 and \(1.29\,10^{-12}\), respectively. The tables resolve each component and the first radial row and interface.

| QUAD at \(N_x=100\) | Method | Corrected cell–stage pairs | Invalid face / source traces | Searches | Min. coefficient |
|---|---|---:|---:|---:|---:|
| Sod | C | 236 | 577 / 120 | 282 | 0.4444 |
| Sod | D | 0 | 0 / 0 | 0 | 1 |
| Lax | C | 28 | 56 / 0 | 28 | 0.7593 |
| Lax | D | 0 | 0 / 0 | 0 | 1 |
| Double rarefaction | C | 424 | 1170 / 368 | 683 | 0.2978 |
| Double rarefaction | D | 736 | 1472 / 0 | 855 | 0.6008 |
| Transonic | C | 108 | 293 / 88 | 141 | 0.3348 |
| Transonic | D | 0 | 0 / 0 | 0 | 1 |
| Pressure ratio \(10^5\) | C | 4788 | 16744 / 8192 | 8480 | \(4.00\,10^{-5}\) |
| Pressure ratio \(10^5\) | D | 32 | 64 / 0 | 32 | 0.9938 |

For D, repair in the strong double rarefaction is confined to accepted-step times 0.0006 to 0.0052, while the initial opposing velocities generate the low-pressure layer. In the high-pressure D case repairs occur between the first and fifth accepted steps. In C on Lax the initial snapshot already needs four repairs adjacent to the diaphragm and subsequent repairs end by 0.0004. In the high-pressure case without R3, the shock band accounts for four of eight repaired cells at the final snapshot and eight of twelve at the middle snapshot. No repairs occur in the padded left fan in these snapshots. No unavailable reference arose. The sampled repairs use the basic parity reference. The public stage counters have no per-repair reference identifier and quarterly sampling misses the brief bursts in D.

D retains radial invariance at roundoff on all the axial QUAD runs. On C at the strong-pressure \(N_x=100\) level, the final transverse velocity is \(7.84\,10^{-7}\), reduced to \(6.63\,10^{-15}\) by halving the cap. On C in the double rarefaction it is \(2.17\,10^{-3}\) at \(N_x=50\) and \(2.22\,10^{-3}\) at 200, while at 100 it is \(1.25\,10^{-15}\). Halving the cap at the two affected levels still gives \(9.45\,10^{-4}\) and \(1.44\,10^{-3}\). This nonmonotone sensitivity prevents qualifying the contraction-only operator for the demanding axial cases via accepted-state positivity or global axial errors. It is an observed transient amplification or loss of symmetry. The experiment does not identify a unique seed or establish that a quadrature or rounding change would cure it.

On the TRI and hybrid checks, D reduces several transverse perturbations compared with C but they remain well above roundoff. At \(N_x=100\), Sod gives \(\max|u_r|=0.00816\) on TRI, 0.01354 on reversed TRI and 0.00631 on hybrid. The respective \(N_x=50\) values are 0.0111, 0.0247 and 0.0157. Its middle-grid global density \(L_1\) errors are 0.00354, 0.00339 and 0.00482. The double rarefaction at \(N_x=100\) yields 0.0370 on both TRI orientations and 0.0420 on hybrid, down from 0.0662, 0.0662 and 0.0519. The hybrid maximum is in both the first radial row and the strip around the interface. In the pure TRI cases the first-row maximum is 0.0280. The agreement between the two diagonals for double rarefaction is consistent with the symmetric datum. The Sod data show the sensitivity of the transverse component to the diagonal even when the axial density norms are similar. The tables give regional errors and wave markers. Invariance on axis-aligned QUAD therefore remains a topology-specific result.

The smooth radial expansion reuses its exact analytical state with nonzero \(m_r\), transmissive outer radius and axial ends, \(t=0.03\), and \(\Delta t\le0.003/N_r\). No contraction is needed on \(6\times4\) for C and D or on \(10\times12\) for D. The global radial-momentum \(L_2\) error at \(6\times4\) is \(8.83\,10^{-8}\) with C and \(4.07\,10^{-3}\) with D, and at \(10\times12\) it is \(1.93\,10^{-3}\) with D. This verifies operation with nonzero radial momentum on a smooth field and characterizes limiter effects. The cases do not exercise repair of a physically strong radial shock or a redistributed-energy reference during evolution. [Analytical radial expansion](AxisymmetricEulerRadialExpansion.md)

## Costs and decision

For Lax at \(N_x=100\), the measured advancement wall times are 0.132, 0.251, 0.613 and 0.899 s for A, B, C and D. Within D, gradient reconstruction takes 0.010 s, R3 including dynamic bounds 0.287 s, and positivity 0.060 s. The measured assembly is 0.844 s, with 0.043 s for boundary fluxes as a subset. Subtracting the measured reconstruction, R3 and contraction leaves 0.486 s for fluxes, sources and other assembly bookkeeping. The measured time update takes 0.056 s. Separate recurring measurements of bound construction, R3 scalar work, and flux versus source costs are unavailable. Setup, including the mesh, solver and precomputed stencils, is recorded separately from execution and compilation. At comparable density \(L_1\) on Lax, D at \(N_x=50\) gives 0.02825 in 0.23 s and A at \(N_x=200\) gives 0.02935 in 0.52 s. This is a fixed-fixture comparison and is sensitive to which error indicator is matched.

D is a demonstrable improvement over A in captured shock thickness and density error across these axial cases. It is a useful reference configuration before an experimental HLLC comparison on rectangular QUAD, with the current positivity mechanism, strong rarefaction and transonic fixtures kept as independent checks. R3 controls many overshoots, but broadens features relative to C and can make a rarefaction metric worse than A. The persistent transverse perturbations on TRI and hybrids, the irregular symmetry loss in contraction-only double rarefaction, and the limited evidence for admissible parity anchors in genuinely radial repair cases preclude general qualification. The results are insufficient for an order-two steady solver: the qualification of stationary boundary and source balance, admissible iterations, and cases with strong radial gradients remains separate.

## Reproduction and validation

Use the pinned tools with `BUILD_VERIFICATION=ON`. The new pilot reuses the tube, radial reference, spatial operator and transient solver. Historical Sod and radial commands are retained.

```bash
b=.quality-tools/build/gcc-release
.quality-tools/cmake-4.5.1/bin/cmake --build "$b" --parallel 4 \
  --target cfd_axisymmetric_euler_discontinuities
ev=output/verification/euler-discontinuities.4KDAqh9b
out=$(mktemp -d output/verification/euler-discontinuities-recheck.XXXXXXXX)
cp "$ev/clawpack_euler.py.txt" "$ev/LICENSE-CLAWPACK-CODE" "$out/"
timeout --kill-after=.25s 8s "$b/cfd_axisymmetric_euler_discontinuities" \
  lax D 100 4 quad 1 > "$out/lax-D-100-quad-1.csv"
MPLCONFIGDIR=$(mktemp -d) OPENBLAS_NUM_THREADS=1 \
  python3 -B verification/compressible/analyze_axisymmetric_euler_discontinuities.py \
  "$out" --sod-archive output/verification/euler-positivity.tpV532pN --plot
```

The final two CLI arguments are the topology and step-cap divisor. The complete run manifest, raw profiles, step histories, numerical and wave tables, five-page comparison PDF, and checksums are in the local evidence directory above. The reducer validates the exact code by Git blob ID and uses the existing NumPy and Matplotlib for numerical reduction and the optional PDF. The default C++ study needs no external reference package at run time.

The Release and Clang sanitizer builds of the verification pilot pass, as do small pressure-ratio and double-rarefaction runs under ASan/UBSan. Repository-wide formatting and the pinned Python syntax check pass. Pinned clang-tidy passes its blocking rules on the new pilot. The previous core verification results are reused. The independent reduction checks the physical volume, shock conservation, reference admissibility and exact wave separation from the physical boundaries. Instrumented flux replays reproduce the recorded conservative values exactly. Cumulative scientific time was 80.89 s. Targeted static analysis used 3.20 s of real time. The ledger records compilation separately and the previous production sources and archives retain their recorded hashes.
