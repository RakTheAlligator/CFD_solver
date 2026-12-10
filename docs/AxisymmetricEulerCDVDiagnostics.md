# NASA CDV follow-up — spatial dissipation and stationary branches

**Decision D.** Prioritize the spatial discretization for the next qualification. In CDV-89, the constant-reconstruction Rusanov term accounts for the dominant entropy production in the converged calculation. The loss of total pressure quantitatively explains its low mass flow. In CDV-75, changing the spatial operator switches the observed regime in both directions when the initial fields are exchanged. The reconstructed implicit shock meets the original residual targets on both grids and is nearly stationary under explicit steps. The explicit cold-start reference remains unqualified. The evidence supports keeping the current Scalar LU-SGS operator and concentrating the next work on spatial dissipation and robust reconstructed relaxation.

This follows the [CDV benchmark](AxisymmetricEulerCDV.md), [stationary shock qualification](AxisymmetricEulerSteadyLuSgsShocks.md), and prior [topology](AxisymmetricEulerSteadyLuSgsTopologies.md) and [damping](AxisymmetricEulerSteadyLuSgsDamping.md) analyses. The SHA-256 manifests of all input archives and the six original NASA tables were checked. Geometry, gas, pressure ratios, boundary types, pseudo-time transaction, Rusanov, and Scalar LU-SGS remain unchanged. The archive-only probe uses the production solver and reassembles outputs with the production spatial operator. Imported CSVs are matched by cell ID, axial/radial index, exact center and volume and checked by the gas EOS. They are fresh initializations without checkpoint semantics. [NASA CDV reference](https://www.grc.nasa.gov/www/wind/valid/cdv/cdv.html)

## CDV-89 mass, energy and thermodynamic diagnoses

The archived Constant B4 state has maximum raw residual \(1.6611\,10^{-6}\), reproduced by a separate assembly. The mass flows through the axial faces agree to the archived normalized spread \(5.94\,10^{-7}\) of the quasi-1D reference. The outlet flow is \(0.017844609\ {\rm kg/s}\), or 76.66% of the inviscid quasi-1D \(0.023276687\ {\rm kg/s}\). The net mass and energy balances are \(1.38\,10^{-8}\ {\rm kg/s}\) and \(2.13\,10^{-4}\ {\rm W}\), relative to approximately \(996.0\ {\rm W}\) of incident energy flux.

The section fluxes here are sums of the actual traced numerical fluxes on axial mesh faces. Separately, within a column we evaluate each primitive from its conservative mean. We form hydrodynamic section means at the midpoint using the annular area times \(\rho u_x\) as the weight. Those weights are positive on the archived CDV-89 state and do not include Rusanov diffusion. The two averages answer different questions. The resulting section mean Mach rises from 0.176 to 0.500 and drops to 0.322 at the last midpoint. The section mean \(T_t\) ranges from 55.189 to 56.365 K, while \(p_t\) ranges from 6451 to 7056 Pa. The variation includes interior overshoots as well as a lower outlet value. The relative entropy
\[
  \frac{s-s_0}{R}=\frac{\gamma}{\gamma-1}\ln\frac{T_t}{T_0}-\ln\frac{p_t}{p_0}
\]
rises from 0.00304 at the first midpoint to 0.04665 at the last. The latter is about \(13.4\ {\rm J/(kg\,K)}\).

At the inlet the adjacent mean pressures are 6742.16–6754.77 Pa. The actual inlet traces have static pressure 6749.00–6751.82 Pa and exactly the prescribed \(p_t=6894.7573\ {\rm Pa}\) and \(T_t=55.5556\ {\rm K}\) to output precision. The outward-normal velocity is −26.1 to −25.8 m/s. One acoustic characteristic leaves the inlet and the other characteristics enter. At the outlet the inside pressures are 6093.74–6109.25 Pa. The existing `PressureOutlet` imposes \(p=6136.333991\ {\rm Pa}\) at every sampled point, with \(u_n=46.73\)–47.12 m/s. The incoming acoustic characteristic \(u_n-a\) is about −101 m/s and the other characteristics leave. The outgoing invariant \(u_n+2a/(\gamma-1)\) agrees across the reconstructed characteristic boundary traces with a maximum absolute mismatch of \(2.28\,10^{-13}\ {\rm m/s}\).

The mass-flux-weighted **outlet boundary** totals are \(p_t=6580.4604\ {\rm Pa}\) and \(T_t=55.55552\ {\rm K}\). Substituting these into the isentropic exit relation with the given static pressure and area gives \(0.017844923\ {\rm kg/s}\), within \(3.15\,10^{-7}\ {\rm kg/s}\) of the traced flux. Keeping \(T_t=T_0\) instead gives \(0.017844918\ {\rm kg/s}\). Thus the measured 4.56% loss of total pressure has the required amplitude to explain the 23.3% flow deficit at this back pressure. It is an effective-exit comparison using measured totals. It does not predict the loss from upstream data alone or remove differences between two-dimensional Euler and the quasi-1D model.

## Rusanov split and discrete entropy budget

On internal faces we use the physical fluxes of both traces and the wave bound returned by the production Rusanov kernel to evaluate
\[
 F_c=\tfrac12(F(U_L)+F(U_R)),\qquad F_d=-\tfrac12\lambda(U_R-U_L).
\]
The independently integrated split agrees with the production traced face integrals to \(3.01\,10^{-16}\) relative for the archived Constant CDV-89 case. For the other frozen reconstructions the scaled differences stay below \(4\,10^{-13}\). At the open boundaries the actual flux is characteristic. There is no internal Rusanov jump term there.

The following entries are \(\sum_f |(F_d S)_k|/\sum_f |(F_c S)_k|\) in percent for the archived Constant state. Axial faces use their own orientation group. Inclined ring-interface faces have much smaller central normal transport. First-ring and wall-ring groups overlap the axial bands. Central axial momentum includes the pressure term, so its fraction does not measure damping relative to advective momentum alone.

| Region | Axial mass | Axial momentum | Axial energy | Inclined mass | Inclined energy |
| --- | ---: | ---: | ---: | ---: | ---: |
| Near inlet \(X<0.08\) | 0.66 | 0.21 | 0.82 | 20.2 | 19.5 |
| Wide upstream region \(0.08\le X<0.25\) | 0.42 | 1.05 | 0.28 | 85.9 | 84.4 |
| Convergent \(0.25\le X<0.42\) | 2.95 | 2.70 | 1.68 | 74.6 | 72.8 |
| Throat band \(0.42\le X<0.58\) | 3.50 | 0.93 | 2.86 | 61.8 | 60.7 |
| Diffuser \(X\ge0.58\) | 1.25 | 1.18 | 0.89 | 54.9 | 55.1 |
| First ring | 1.72 | 1.39 | 1.22 | 94.9 | 94.6 |
| Wall-adjacent ring | 1.75 | 1.37 | 1.22 | 75.0 | 75.3 |

The signed axial diffusive mass contribution is +3.58% of throughput at the throat, −1.72% at \(X=20/24\), and reaches 4.57% in absolute value. On the same frozen means, reconstructing face traces without the slope limiter reduces this maximum to 0.334%, and with R3 to 0.397%. Reconstructing the traces changes the jumps and the central fluxes. These frozen diagnostics do not establish that the alternative residuals are stationary. They distinguish the jump size supplied by piecewise-constant states from the dissipation multiplier that a future flux would have to address. The data motivate examining acoustic-scale diffusion of transport through smooth, subsonic cells. They do not measure the effect of replacing Rusanov or establish an asymptotic low-Mach order for this nozzle. [Guillard and Viozat, low-Mach analysis of upwind schemes](https://www.sciencedirect.com/science/article/pii/S0045793098000176)

For the Constant state we can also close the mathematical entropy balance. With \(\eta=-\rho(s-s_0)/R\), entropy variables \(v=\partial\eta/\partial U\) and normal potential \(\psi=\rho u_n\), each internal face contributes the physical entropy production
\[
 -S\{(v_R-v_L)\cdot(F_c+F_d)-(\psi_R-\psi_L)\}.
\]
The Rusanov contribution is nonnegative by convexity of \(\eta\). The radial geometric source cancels the entropy-potential geometry term, since \(v_{m_r}p=\rho u_r\) and the radial sum of outward area vectors is the geometric source coefficient. At open boundaries we compare the contraction \(v_i\cdot F_b-\psi_i\) with the entropy flux of the actual boundary trace. The slip-wall physical entropy flux is zero. Its discrete remainder is \(\rho_i u_{n,i}(p_w/p_i-1)\). With the test's SI states the entropy rates divided by \(R\) are:

| Term | Entropy rate divided by \(R\) (kg/s) |
| --- | ---: |
| Net physical boundary entropy flux | \(8.32534\,10^{-4}\) |
| Interior Rusanov dissipation | \(8.36942\,10^{-4}\) |
| Interior central part and potential | \(-6.50695\,10^{-6}\) |
| Open-boundary remainder | \(8.63941\,10^{-7}\) |
| Slip-wall remainder | \(1.24610\,10^{-6}\) |
| Net boundary flux less the four contributions | \(-1.08208\,10^{-8}\) |

The last row is the nonzero accepted residual contribution in this balance. The magnitude of the interior term and the small boundary remainders isolate the dominant source of the entropy increase for this field and discretization. The measured result does not imply a boundary defect or exclude boundary effects on the evolution toward that field.

## CDV-89 reconstructed runs

With the same quasi-1D start, Scalar LU-SGS at CFL 0.50 was compared with Constant, AxisParity + None + Contraction, and AxisParity + R3 + Vertex + Contraction. The last configuration reuses its archived trajectory. The new probe calls the shared spatial implementation and changes only the scheme selection. It preserves the archived R3 regularization \(K=0.5\) and its configured reference scales. No candidate rejected or needed contraction during the compared implicit runs.

| Spatial scheme | Accepted steps and native status | Last raw maximum | Outlet mass flow (kg/s) |
| --- | --- | ---: | ---: |
| Constant | 16222, wall limit | \(2.36\,10^{-5}\) | 0.0178465 |
| AxisParity, no slope limiter | 7756, wall limit | \(5.07\,10^{-4}\) | 0.0229492 |
| AxisParity, R3 | 5735, wall limit | \(2.67\,10^{-3}\) | 0.0228291 |
| AxisParity, no slope limiter, new initialization from its accepted field | 9500, iteration limit | \(5.31\,10^{-5}\) | 0.0229207 |

The unlimited field approaches the quasi-1D throughflow to within 1.53% but remains outside the original absolute residual target. At the end of the last segment, the mass and energy residual maxima are in cell 276, near the throat and outer wall. In the archived R3 terminal field, cell 273 supplies the peak energy residual. R3 affects at least one component in all 288 cells in that snapshot using the threshold \(1-10^{-12}\), and at least one coefficient is below 0.5 in 71 cells. The lowest coefficient is an energy coefficient in outer-ring cell 277 at \(x=0.1429\ {\rm m}\). The affected cells span the nozzle, with low coefficients also near the axial ends. On the frozen later unlimited field, enabling R3 changes the maximum raw residual from \(5.31\,10^{-5}\) to 0.218. The maximum energy defect moves to axis–outlet cell 23. Changing to Constant instead raises it to 0.876. Both frozen evaluations are admissible. This isolates an effect of applying the limiter on a specific accepted field. It does not prove that the limiter is the only cause of failed reconstructed convergence. The unlimited path also exhibits nonmonotone raw peaks and does not pass.

![CDV-89 frozen dissipation and residual histories, with CDV-75 residuals, axis Mach and wall pressure](figures/cdv-diagnostics.svg)

## CDV-75 fixed point and matched cold starts

The archived reconstructed D2 field is independently reassembled with its original SI normalization, original R3 bounds, contraction and boundary conditions. It gives maximum raw residuals \((5.704,9.898,2.821,9.407)\,10^{-7}\) for the four equations. A replay from the original quasi-1D data reproduces the same accepted field bit for bit and captures the previously unarchived field-change criteria. All of the last three native observations satisfy the same convergence thresholds. On the last observation the largest maximum cell change is \(9.70\,10^{-8}\), and the largest global field change is \(1.00\,10^{-8}\). The maximum global L1 residual is \(1.13\,10^{-7}\), maximum normalized balance \(8.51\,10^{-10}\), and maximum raw reduction ratio relative to the original initial state \(2.32\,10^{-7}\).

Fifty ForwardEulerLocal steps at CFL 0.25 starting from that accepted field increase the largest raw residual from \(9.90\,10^{-7}\) to \(1.25\,10^{-6}\). The maximum density and pressure changes are \(8.11\,10^{-9}\ {\rm kg/m^3}\) and \(1.36\,10^{-4}\ {\rm Pa}\). The mass flow changes by \(-1.47\,10^{-10}\ {\rm kg/s}\) and the axis Mach-crossing marker by about \(10^{-9}\ {\rm m}\). No step rejected or used positivity contraction. This is a fixed-horizon perturbation check of the raw operator and did not declare a new convergence result from a reset reference.

For the cold comparisons every cell of the quasi-1D initial field agrees exactly. Other than pseudo-CFL and the update method, all numerical choices and scales agree. At shared CFL 0.25, the largest raw residual starts at 16.87. At 2,000 steps it is 15.26 with ForwardEulerLocal and 0.623 with Scalar LU-SGS. This finite-time damping comparison is independent of the ability to raise CFL. The completed or bounded cases are:

| Method | CFL | Accepted steps | Physical assemblies | Solver time (s) | Last raw maximum | Status |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| ForwardEulerLocal | 0.125 | 6174 | 6175 | 7.995 | 1.73 | Wall limit |
| ForwardEulerLocal | 0.25 | 7726 | 7727 | 9.994 | 1.01 | Wall limit |
| Scalar LU-SGS | 0.25 | 2000 | 2001 | 1.719 | 0.623 | Iteration cap |
| Scalar LU-SGS | 2 | 2375 | 2376 | 3.496 | \(9.90\,10^{-7}\) | Converged |

The explicit trajectories at the two reduced CFLs are admissible and form a pressure rise near the implicit shock position, but continue to oscillate in their raw residuals. The historical explicit run at CFL 0.50 failed at the outlet. The reduced-CFL results do not depend on retries, so failures of boundary compatibility alone do not account for the lack of convergence. For D2 in this replay, the mean step costs about 1472 µs including about 144 µs of implicit preparation and 10 µs for the sweep pair. The timings are from this session and should not be pooled with the earlier faster run. The two explicit rows do not supply a time-to-convergence factor.

## CDV-75 mesh and branch controls

The coarse D2 field is compared with the same scheme on 50 × 30. The fine run at CFL 2 stops first at its wall-time cap after 2641 iterations, with raw maximum \(3.20\,10^{-4}\). An imported-field second segment takes 2200 steps with the same solver, CFL and mesh. It passes the monitor. When checked separately against the **first segment's** initial residuals and the unchanged original absolute thresholds, the last three observed maximum criteria are \(1.93,1.82,1.71\,10^{-6}\); all associated reduction ratios are below \(6.36\,10^{-8}\). Two initial assemblies were performed in the two measured segments. This is a verified terminal field from two segments, without an exact restart or a single-run performance claim.

The proxy for the shock is the downstream **falling** magnitude-Mach-one crossing near the quasi-1D shock, linearly interpolated along each profile. The axis value samples the polynomial at \(r=0\). The outer-ring value uses the outer cell mean profile, and the section marker uses area-weighted Mach on the midpoint cross sections. This differs from a geometric front fit. Signed shifts below refer to \(x_s=192.082075\ {\rm mm}\) from the quasi-1D calculation.

| Marker | 24 × 12 position (mm) | Shift in mm, fraction of \(L\), and axial cells | 50 × 30 position (mm) | Shift in mm, fraction of \(L\), and axial cells |
| --- | ---: | --- | ---: | --- |
| Axis | 191.288 | −0.794, −0.003127, −0.0750 | 192.264 | +0.182, +0.000715, +0.0357 |
| Section mean | 191.117 | −0.965, −0.003800, −0.0912 | 192.084 | +0.002, +0.000008, +0.0004 |
| Outermost ring | 191.022 | −1.060, −0.004176, −0.1002 | 191.930 | −0.152, −0.000598, −0.0299 |

The radial spread changes from 0.254 to 0.329 mm, far below the local axial spacings of 10.58 and 5.08 mm. It cannot resolve a physical curvature. The mean 10–90% rise of the **local** reconstructed pressure range around the marker narrows from 26.03 to 12.15 mm, or from 2.46 to 2.39 cells. The range uses the low pressure upstream and high pressure downstream within 2.5 axial cells on each side. The absolute Rankine–Hugoniot thresholds do not yield a complete width at either resolution. The axis peak Mach rises from 1.410 to 1.534. The minimum discrete wall pressure drops from 2.045 to 1.766 kPa and the wall pressure rise sharpens.

The relative mass-flow disagreement against the quasi-1D choked value falls from +0.287% to +0.0648%. Overall area-mean total-pressure recovery rises from 0.88823 to 0.89059, against a quasi-1D post-shock ratio of 0.89080. In the smooth section near \(X=0.60\), \(p_t/p_0\) rises from 0.99209 to 0.99865. Near \(X=0.90\) it changes from 0.89270 to 0.89098. These locations are outside the central shock rise. The comparison distinguishes the smooth-region loss from the pressure fall that remains across the shock. The maximum section mean \(T_t\) deviations are 1.86% and 1.88%, concentrated near the downstream compression. The net energy balance is \(-1.79\,10^{-5}\ {\rm W}\) on the coarse grid and \(-5.79\,10^{-5}\ {\rm W}\) on the fine grid. Net axial momentum, including pressure on the wall, is \(5.30\,10^{-7}\) and \(-4.03\,10^{-8}\ {\rm N}\). Maximum mean radial speeds are 6.76 and 7.37 m/s. These two grids do not establish an observed convergence order. Both the synthetic shock reference and the actual two-dimensional solution can affect the observed profile shifts.

On the coarse mesh, starting B4 from the converged D2 shock returns to the subsonic Constant regime. It takes 2425 steps, with pressure within \(1.03\,10^{-4}\ {\rm Pa}\) of the pre-existing Constant field from quasi-1D. Starting D2 from that Constant subsonic state converges in 3275 steps and recovers the reconstructed shock. The axis marker agrees with the quasi-1D-start D2 result at submicrometre scale. Initial fields change the transient path and iteration count. In these two basins the spatial scheme selects the final observed regime. This does not establish uniqueness of all discrete solutions or isolate the effects of numerical dissipation and mesh resolution in CDV-75 separately. A performance ratio between these two spatial schemes would compare different regimes.

## CDV-16 control and validation

The supplementary ForwardEulerLocal run uses the same quasi-1D initialization and reconstructed spatial scheme as the archived converged implicit CDV-16 reference. At CFL 0.25 it reaches 6000 accepted iterations with maximum raw residual 0.981. Its outlet mass differs from the critical quasi-1D mass by +0.286%, with section total-pressure recovery 0.99793 and maximum mean radial speed 7.44 m/s. The outlet samples remain supersonic. These quantities look close to the archived implicit case, while the convergence residual is far above tolerance. The inherited incompatibility of the uniform subsonic start at nominal 0.16 is unchanged. No pressure-law switching was added.

Four targeted CTest suites pass in Release and under the existing Clang ASan/UBSan build. The scratch probe also passes a traced reconstructed CDV-75 audit under ASan/UBSan. Repository-wide and scratch formatting, Python syntax, and the pinned blocking clang-tidy policy on the two scratch translation units pass. The unchanged historical `axisymmetric_euler_steady` test passes in **8.86 s** in an isolated Clang 23.1.7 ASan/UBSan build using `-O2 -g` with assertions retained. The test includes the two refined-nozzle relaxations with 14,000 and 8,000 allowed iterations. Its prior measured Release time is 2.40 s. The exact runtime of the unoptimized sanitizer configuration remains undetermined after the historical 10 and 15 s limits. No test threshold or fixture was changed.

The serial guarded ledger totals **111.06 s elapsed**, **109.65 s user CPU** and **0.65 s system CPU**, including simulations, executable diagnostics, reductions and tests. The separately guarded static analysis used **3.54 s elapsed**. Compilation and archive integrity checks are recorded separately. No production source, tool pins, archived input, checkpoint or Git index changed.

## Reproduction

The ignored evidence directory contains the diagnostic-only driver sources, exact commands, archived input references, mesh hashes, full fields, residual and contraction records, analysis scripts and SHA-256 sums. The two ordered mesh CSVs and original SI boundary data are inherited from the verified first CDV archive. The first three scripts reproduce the priority comparisons. Additional scripts exercise the validation and supplementary controls under the same time ledger.

```bash
ref=output/verification/euler-cdv-diagnostics.VJ1QG4tA
(cd "$ref" && sha256sum -c SHA256SUMS)
out=$(mktemp -d output/verification/euler-cdv-diagnostics-replay.XXXXXXXX)
cp "$ref"/{*.cpp,field-audit.hpp,build.py,run.sh,case.sh,first.sh,second.sh,third.sh,reduce.py} "$out/"
python3 "$out/build.py" gcc-release
for stage in first second third; do bash "$out/$stage.sh"; done
MPLCONFIGDIR="$out/mpl-cache" MPLBACKEND=Agg \
    bash "$out/run.sh" reduce-replay 7 python3 -B "$out/reduce.py" "$out" --plots
```

The replay expects the prior `euler-cdv.KdZ6Lmwe` archive alongside the new directory and the validated CMake Release tree. Wall-limited endpoints depend on actual machine speed. The source and result records retain each mesh, physical configuration, initialization and scheme so that future spatial-method or multi-phase studies can use the same cases without reusing convergence state.
