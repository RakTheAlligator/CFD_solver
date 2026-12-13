# Steady axisymmetric Euler normal shocks with Scalar LU-SGS

**Decision B.** Keep the existing Scalar LU-SGS operator and qualify the pseudo-CFL for each nonsmooth configuration. The QUAD tube supports higher pseudo-CFLs with Scalar LU-SGS than with ForwardEulerLocal in the tests below. At Mach 6 with AxisParity and R3, CFL 4 passes from both initial fields, while CFL 2 stagnates from the exact jump. Neither method closes the stationary criteria on TRI or hybrid within the tested limits. The data support continuing physical qualification on the verified QUAD configurations. They do not establish a default CFL or a need to change the implicit operator.

## Reference and physical problem

The baseline is `f7b7e9d` with the local [steady LU-SGS prototype](AxisymmetricEulerSteadyLuSgs.md). This uses the scalar diagonal, frozen first-order Rusanov couplings and one pair of sweeps from the [implicit formulation](AxisymmetricEulerLuSgs.md). Geometry, physical fluxes, pressure-source quadrature and boundary treatment stay as in the [topology qualification](AxisymmetricEulerSteadyLuSgsTopologies.md) and [loss-of-damping study](AxisymmetricEulerSteadyLuSgsDamping.md). Smoothing is disabled. See the [IRS contract](EulerResidualSmoothing.md) for the distinction between an update direction and the raw residual.

The straight tube has length and radius one. The mesh and boundary layout follow the existing transient standing-shock fixture in [the discontinuity and transverse-robustness pilots](EulerFluxRobustness.md). The present test uses a strictly supersonic inlet with the prescribed upstream state, an outlet with the exact downstream static pressure, a slip wall and a zero-area axis. The imposed outlet pressure is applied only on the subsonic branch. Every sampled open-boundary trace in this study retained that outlet branch. The diagnostic re-evaluates open-boundary states with the existing characteristic closure. The wall diagnostic uses the existing normal Riemann pressure. There is no prescribed radial velocity at the outlet.

For the specified calorically perfect gas, \(\gamma=1.4\) and \(R_g=1\) in the test units. Set \(\rho_1=u_{x,1}=1\), \(u_{r,1}=u_{r,2}=0\) and \(p_1=(\gamma M_1^2)^{-1}\). The independent Rankine–Hugoniot reference uses
\[
 b=\frac{(\gamma+1)M_1^2}{2+(\gamma-1)M_1^2},\qquad
 \rho_2=b,\quad u_{x,2}=\frac1b,\quad
 p_2=p_1\left[1+\frac{2\gamma}{\gamma+1}(M_1^2-1)\right].
\]
The independently evaluated fluxes \((\rho u_x,\rho u_x^2+p,u_x(\rho E+p))\) agree across the jump within \(10^{-14}\) relative per component in both fixtures. The per-area values are \((1,1.1785714,1.125)\) and \((1,1.0198413,0.5694444)\) for Mach 2 and 6 respectively. This is a fixed-\(\gamma\) numerical test at Mach 6, without a real-gas claim. [NASA Glenn normal-shock equations](https://www.grc.nasa.gov/www/BGH/normal.html)

| Upstream Mach | \(p_1\) | \(\rho_2\) | \(u_{x,2}\) | \(p_2\) | \(M_2\) | \(T_2\) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 0.1785714 | 2.666667 | 0.3750000 | 0.8035714 | 0.5773503 | 0.3013393 |
| 6 | 0.01984127 | 5.268293 | 0.1898148 | 0.8300265 | 0.4041616 | 0.1575513 |

The boundary data admit the exact stationary jump at any interior axial position. The jump and exit pressure prescribe the end states, with no geometric shock anchor. In exact Euler, the geometric radial source balances the pressure flux for a purely axial field. In the discrete operator, the jump generates a nonzero residual even when the initialization uses exact cell means. In a cut polygon \(K\), the state is \(f_K U_1+(1-f_K)U_2\) with \(f_K=\int_{K\cap\{x<x_s\}}r\,dx\,dr/\int_K r\,dx\,dr\). The pilot clips the polygon at \(x_s=1/2+\Delta x/4\) and evaluates the radial first moments by Green's theorem. For the diffuse initialization it combines the means of jumps at \(x_s-\Delta x,x_s,x_s+\Delta x\) with weights \(1/4,1/2,1/4\). Both initializations have the same integrated mass and energy. The pilot checks their inventories against the independent analytical values. The test stresses relaxation from a cut discontinuity and from a conservative smearing of it. A large transverse perturbation and a remote initial shock position remain outside its scope.

## Matched numerical protocol

| ID | Reconstruction | Slope limiter | Positivity | Update |
| --- | --- | --- | --- | --- |
| A | Constant | None | None | ForwardEulerLocal |
| B | Constant | None | None | Scalar LU-SGS |
| C | AxisParity | Nishikawa R3, VertexNeighbors, \(K=0.5\) | Conservative contraction | ForwardEulerLocal |
| D | AxisParity | Nishikawa R3, VertexNeighbors, \(K=0.5\) | Conservative contraction | Scalar LU-SGS |

All configurations use Rusanov and global transactional rejection. A/B and C/D share the exact same initial means, boundary data, spatial operator and stopping criteria. All four equations are monitored with unit conservative scales. The native monitor checks maximum and volume-weighted L1 raw residuals, field and flow changes and the stationary boundary/source balances at \(2\,10^{-6}\), retaining the native relative reduction and stagnation tests. Three consecutive checks are required at a cadence of 25 accepted steps. Before the long runs, short cases at each admissible comparison CFL use 125 steps or the native stop. The mesh has 36 axial columns and six radial bands with 216 QUAD, 432 TRI or 324 axial-hybrid cells. In the axial hybrid, triangles occupy the upstream half. The same cut falls just downstream of the TRI/QUAD interface.

The [optional verification pilot](../verification/compressible/AxisymmetricEulerSteadyShock.cpp) reuses the same physical assembler and `SteadyExperiment` in all four cases. It times the solve from the first observation through terminal status with timing instrumentation enabled. Field snapshots and their independent audit are outside that measured solver interval. The external wall ledger includes them. Traces and the limiter are replayed from the saved accepted states with the production kernels, and replay checks agree with the traced assembler's contraction diagnostics. The monitor sees no replay observation. The [R3 qualification](EulerNishikawaR3.md), [positivity contract](EulerConservativePositivity.md) and [discontinuity study](EulerDiscontinuityQualification.md) describe scope and limitations of each physical component.

## QUAD results and time to convergence

Each numerical entry gives accepted steps and measured solver seconds for the cut jump. Statuses in parentheses apply to runs that fail the fixed terminal criteria. F denotes a numerical failure during the short screen. An asterisk marks the 4,000-iteration cap used for the Mach 6 C long run at CFL 1.

| Mach | ID | CFL 0.50 | CFL 1 | CFL 2 | CFL 4 |
| ---: | --- | ---: | ---: | ---: | ---: |
| 2 | A | 2025 / 0.281 | 1025 / 0.149 | 550 / 0.080 | F, 114 |
| 2 | B | 2050 / 0.420 | 1075 / 0.227 | 625 / 0.130 | 400 / 0.086 |
| 2 | C | 1475 / 0.746 | 775 / 0.396 | F, 117 | F, 34 |
| 2 | D | 1750 / 1.000 | 950 / 0.532 | 550 / 0.310 | 350 / 0.206 |
| 6 | A | 2475 / 0.373 | 1275 / 0.177 | 6250 / 0.867 (stagnated) | F, 105 |
| 6 | B | 2500 / 0.543 | 1325 / 0.270 | 725 / 0.148 | 475 / 0.104 |
| 6 | C | 8750 / 4.454 (stagnated) | 3800 / 2.009* | F, 98 | F, 32 |
| 6 | D | 12000 / 6.784 (iteration cap) | 4250 / 2.393 | 7500 / 4.269 (stagnated) | 1025 / 0.595 |

The diffuse Mach 2 field also converges in all four configurations at CFL 0.50, in 2025, 2050, 1500 and 1725 steps (A, B, C, D). For the diffuse Mach 6 field, at CFL 1, A, B and C converge in 1275, 1300 and 3550 steps. D reaches 7000 steps with raw residual \(1.02\,10^{-4}\), against \(2\,10^{-6}\). At CFL 4, B and D pass from this same diffuse field in 450 / 0.093 s and 2725 / 1.536 s. Both D initializations pass at CFL 4, with a larger time-to-convergence cost from the diffuse field. CFL 2 for D from the cut Mach 6 field stagnates at \(2.885\,10^{-6}\), just above the threshold, with stationary flux balances already small. C/D at CFL 0.50 on Mach 6 stop at raw residuals 0.481 and \(6.29\,10^{-3}\). Both results are unconverged.

Every converged run has one initial assembly plus one per accepted step. At common CFLs with both partners converged, B and D are slower in these experiments. For example, on Mach 6 at CFL 1, A/B require 0.177/0.270 s and C/D 2.009/2.393 s. The fastest measured configurations compare different CFLs with identical stopping criteria. On Mach 2, B4 takes 0.086 s against A2 at 0.080 s, and D4 takes 0.206 s against C1 at 0.396 s (1.92×). On Mach 6, B4 takes 0.104 s against A1 at 0.177 s (1.69×), and D4 takes 0.595 s against C1 at 2.009 s (3.37× to the same stopping criteria with different terminal shock profiles). There is no speed factor against a failed or capped reference.

For the cut Mach 6 case, the cost per accepted step is about 138/220 microseconds for A1/B4 and 529/581 for C1/D4. The implicit preparation accounts for about 63–65 microseconds per step on B4 and D4, the scalar factorization for about 0.2 microseconds, and the two sweeps together for about 5 microseconds. The raw maximum residual drops on average by 45/86 decades per solver second for A1/B4 and 3.77/13.1 for C1/D4, calculated from the initial and terminal values. These are bounded comparisons of measured workloads on logical CPU 4 with GCC 15.2 Release. The archive retains every monitored component. The plots display their maximum. A repeated D4 run for denser diagnostics passes at the same 1025 steps in 0.584 s.

![Maximum normalized raw cell residual versus accepted iterations and solver wall time for Mach 2 and Mach 6](figures/steady-shock-convergence.svg)

## Shock structure, transverse errors and conservation

The phase \(x_\rho=(\rho_2-\sum_K V_K\rho_K/\pi)/(\rho_2-\rho_1)\) fits the sharp density jump to the inventory. We also take the upward 50% pressure crossing nearest \(x_\rho\) on the volume-weighted axial column profile, with linear interpolation between column midpoints. The 10–90% thickness uses the corresponding nearest upward crossings against the analytical upstream and downstream pressures. The phase-adjusted density L1 compares against the exact mean of a sharp shock at \(x_\rho\) in each full column and divides by the density jump and total volume. This measures structure after removing a shift. Fixed-phase errors and counts of crossings are in the archive. Primitive profiles are volume-weighted averages of cell primitive values. The extrema include all cells. The plateau discrepancies compare columns at \(x<0.2\) or \(x>0.8\) with the appropriate RH state.

| Case, cut initial jump | Phase \(x_\rho\) | 10–90 width in columns | Phase-adjusted density L1 | Maximum \(\lvert u_r\rvert\) |
| --- | ---: | ---: | ---: | ---: |
| Mach 2 QUAD A2 | 0.47915 | 7.85 | 0.0632 | \(6.23\,10^{-13}\) |
| Mach 2 QUAD B4 | 0.47822 | 7.83 | 0.0641 | \(3.44\,10^{-10}\) |
| Mach 2 QUAD C1 | 0.50030 | 2.33 | 0.0168 | \(3.39\,10^{-16}\) |
| Mach 2 QUAD D4 | 0.4998 | 2.33 | 0.0169 | \(7.89\,10^{-9}\) |
| Mach 6 QUAD A1 | 0.46132 | 4.91 | 0.0354 | \(3.38\,10^{-16}\) |
| Mach 6 QUAD B4 | 0.45876 | 4.94 | 0.0333 | \(6.97\,10^{-11}\) |
| Mach 6 QUAD C1 | 0.48193 | 1.89 | 0.00885 | \(5.24\,10^{-14}\) |
| Mach 6 QUAD D1 | 0.4947 | 2.11 | 0.00994 | \(1.53\,10^{-4}\) |
| Mach 6 QUAD D4 | 0.49359 | 2.09 | 0.00929 | \(8.40\,10^{-5}\) |

At Mach 2 and matched CFL 0.50, A/B and C/D differ in phase by at most \(4.66\,10^{-5}\) and in width by \(5.70\,10^{-4}\) columns. The sharper C/D shock is a spatial-discretization result. For the fastest reconstructed cases, density and pressure overshoots above the downstream state stay below 0.63% of the jump at Mach 2 and 0.29% at Mach 6. The plateau pressure deviation at Mach 2 reaches \(2.93\,10^{-3}\) relative for the diffusive constant profiles. For Mach 6 QUAD D4 the far-plateau deviations in density and pressure are about \(10^{-7}\) relative. The plateau mass and energy fluxes evaluated in the mean states are also within \(10^{-7}\) relative for that case.

At Mach 6 with the same CFL 1 and cut initial field, C/D converge with phases separated by 0.01274 (0.46 columns). Their thickness difference is 0.218 columns and their aligned density L1 differs as shown above. The converged D solutions display a transverse component close to the front, including \(1.68\,10^{-4}\) for the diffuse CFL 4 start. This is a numerical difference in those solutions, detectable even with a small raw terminal residual. The implicit direction couples axial and radial conservative increments and is not constrained to preserve the radially uniform subspace at each pseudo-step. The physical radial equilibrium remains in the raw residual. The data establish phase sensitivity and differences in discrete structure. They do not establish uniqueness, radial instability of the physical shock, or that one terminal profile can serve as an exact discrete reference for the other.

The analytical tube inlet fluxes integrate to \(\dot m=\pi\) and \(\dot E=\pi(1.125)\) or \(\pi(0.5694444)\). With the fixed supersonic inlet and impermeable wall, the magnitude of the net energy balance gives the outlet energy flow discrepancy. For Mach 6 QUAD D4 from the cut jump, the boundary balances relative to these inflow fluxes are \(3.53\,10^{-8}\) in mass and \(2.23\,10^{-9}\) in energy. They are \(3.41\,10^{-8}\) and \(4.66\,10^{-9}\) from the diffuse start. For the corresponding A1/B4/C1 cut cases the relative mass discrepancies are at most \(2.81\,10^{-7}\) and energy discrepancies at most \(5.80\,10^{-8}\). The traced signed four-equation ledger compares the sum of cell residuals with the outward boundary integrals and radial source. Its maximum closure discrepancy across all audited states is \(1.88\,10^{-15}\) in test units. It is an assembly conservation check. Even a failed relaxation can have this roundoff-level closure.

![Mach 2 tube profiles aligned by density inventory at CFL 0.50](figures/steady-shock-mach2-profiles.svg)

![Mach 6 tube profiles aligned by density inventory at CFL 0.50, with the C/D endpoints labelled by their nonconverged status](figures/steady-shock-mach6-profiles.svg)

## Limiter, admissibility and rejection

At Mach 2, the representative converged QUAD R3 solutions have 64% of cells with at least one coefficient below \(1-10^{-12}\), with minima about 0.12–0.15. At Mach 6 at CFL 1 the cut C and D solutions have 47% and 78% limited, with density-coefficient minima 0.00109 and 0.00953, both near \(x=0.542\). D4 from the cut jump has 75% limited at termination with minimum 0.0164 on density near \(x=0.431,r=0.917\). About 22% of its limited cells are within three axial columns of the pressure marker, so the set affected by R3 extends beyond the shock core.

At Mach 6 the one-step change of an R3 coefficient can approach one at startup. This affects up to 17.6% of cells at a change threshold of 0.25 for D4, which nevertheless converges. Between iterations 3000 and 3005 at CFL 0.50, the largest one-step change is 0.0965 for C, against 0.00136 for D. At 1000–1005 for D4 it is \(3.7\,10^{-7}\). Over the last 20 observed raw peaks C at CFL 0.50 ranges from 0.339 to 0.558. D at the same CFL falls within the range 0.00629–0.0297 near its cap. Since fast early changes can precede convergence and small late changes can accompany poor relaxation, the evidence does not isolate a limiter derivative as a deficiency in the first-order implicit approximation.

The sampled face and source traces, open-boundary states and wall pressures remain admissible in all accepted-state audits. Mach 6 cut C1 accumulates 19,164 corrected cell evaluations, 66,594 invalid face-side samples and 30,840 invalid source samples before contraction. Its smallest contraction coefficient is 0.491. D1 accumulates 716 corrected cells, while D4 accumulates 18, all involving face traces, with minimum contraction coefficient 0.589. Cumulative correction counts refer to accepted-state assemblies used for updates. The recorded minimum accepted mean pressures for C1/D4 are 0.0172/0.0139, while the minimum repaired face pressures at the sampled states are \(5.10\,10^{-6}\)/\(2.46\,10^{-6}\). Open-boundary pressures stay above or equal to the prescribed upstream pressure in these representative cases. The diffuse D4 field needs no contraction. None of the implicit cases rejects a candidate or fails an implicit solve in this study, including those with insufficient residual reduction.

The short A4 screens terminate after 100 candidate rejections on both Mach numbers with a candidate-mean failure. The short C2/C4 screens terminate at the same rejection limit with a boundary incompatibility, and a minimum accepted \(\alpha\) of order \(10^{-5}\) or smaller. At Mach 6 C4 reaches an accepted minimum mean pressure \(3.46\,10^{-6}\) and uses contraction before this failure. Contraction of traces leaves the mean unchanged. Global candidate admissibility, convergence of the raw residual and a robust implicit solve are separate checks. Transactional preservation on forced rejection is covered by the existing LU-SGS tests.

## TRI and hybrid at Mach 2

At CFL 0.50, A and B stagnate at 8750 accepted iterations on TRI and 7500 on hybrid. Terminal monitored raw maxima for A/B are \(1.94/1.89\,10^{-3}\) and \(4.54/4.45\,10^{-4}\), respectively. C/D hit the 6 s guard with a maximum raw residual between \(2.07\) and \(2.12\,10^{-3}\) on TRI and about \(1.3\,10^{-3}\) on hybrid. At CFL 4 the B tests still stop short of convergence. TRI hits 7000 iterations with residual \(2.04\,10^{-3}\), and hybrid stagnates at \(4.32\,10^{-4}\). D hits the 4 s guard at \(1.68\,10^{-3}\) and \(2.34\,10^{-3}\) on TRI and hybrid. No speed-to-convergence ratios are available.

At CFL 0.50, terminal \(\max|u_r|\) is 0.0196 for TRI A/B and about 0.021 for TRI C/D. For hybrid it is 0.0127 for A/B and 0.0179–0.0182 for C/D. The terminal radial velocity peaks near the front, close to the wall in these cases. On the first radial strip, it reaches 0.0172 on TRI A and 0.0106 on hybrid A. Hybrid D peaks at \((x,r)=(0.4815,0.9444)\), inside the interface strip of width one column on each side. The two constant-update methods reach nearly identical profiles and mass flux errors on each mixed or TRI grid. Oblique faces and unequal pressure traces can generate radial imbalance despite an axially independent reference with \(u_r=0\). The observed topology-dependent residual plateaus and nonzero transverse fields are shared with the explicit solver. These runs cannot identify their separate contributions from the spatial discretization, the weakly constrained shock phase, or slow relaxation. They do not justify a repair specific to LU-SGS.

## Proposed next case — NASA CDV nozzle

Use the NASA axisymmetric verification nozzle of length 10 in and throat position 5 in. For \(x\) in inches its upstream and downstream areas in square inches are \(1.75-0.75\cos((0.2x-1)\pi)\) and \(1.25-0.25\cos((0.2x-1)\pi)\). Use the meridional wall radius \(\sqrt{A/\pi}\). Convert coordinates by \(0.0254\ {\rm m/in}\) and pressure by \(6894.7573\ {\rm Pa/psi}\). Use a calorically perfect air model with \(\gamma=1.4\) and \(R_g=287.05\ {\rm J/(kg\,K)}\), total inlet pressure 1 psi and total temperature 100 °R (55.556 K). The existing `TotalConditionsInlet` with axial direction, `PressureOutlet` with supersonic extrapolation, slip wall and axis reproduce the boundary types. Prepare a single documented starting mesh using the NASA 51-by-31 point Grid A geometry, or the same axial/radial node counts on the analytic profile in the existing nozzle generator. Choose one geometry for all comparisons and record its coordinates and boundary tags. The historical WIND startup uses a uniform solution from Mach 0.2 at the plenum totals with zero flow angle. Use the same initial means for paired methods. [NASA CDV geometry and conditions](https://www.grc.nasa.gov/www/wind/valid/cdv/cdv.html) · [WIND Study 1 and grid preparation](https://www.grc.nasa.gov/www/wind/valid/cdv/cdv01/cdv01.html)

Start with \(p_{\rm exit}/p_0=0.89\) for subsonic isentropic flow, then use 0.75 for the diffuser shock, where nozzle geometry and the exit pressure constrain the physical shock position. The 0.16 setting provides the supersonic isentropic branch with extrapolation at a fully supersonic exit. Keep the same physical residual across explicit and implicit comparisons. Monitor mass flow and total enthalpy, the isentropic total pressure upstream/downstream within each smooth branch, the centerline pressure and Mach, and the axial extent and phase of the shock. The NASA tables for 0.75 place the quasi-one-dimensional jump at about 7.562 in with Mach 1.612 just upstream and 0.665 just downstream. Treat these distributions as quasi-one-dimensional references, with distinct centerline and cross-section comparisons for the actual axisymmetric calculation. The published WIND study notes sensitivity to the pressure outlet near the shock. Preserve the existing outlet contract for the main study and report observed reflected waves or a shifted shock before assigning an error to LU-SGS. No CDV simulation was run in this mission. [NASA pressure data](https://www.grc.nasa.gov/www/wind/valid/cdv/axial.Pex.p75.gen) · [NASA Mach data](https://www.grc.nasa.gov/www/wind/valid/cdv/axial.Mex.p75.gen) · [WIND Study 1](https://www.grc.nasa.gov/www/wind/valid/cdv/cdv01/cdv01.html)

## Reproduction and validation

The ignored archive `output/verification/euler-scalar-shock.mUshZBU9/` contains the exact invocations, raw histories, samples, profiles, pilot sources, terminal states, tools' logs and SHA-256 manifest. The same C++ kernels are used throughout. The final pilot adds short consecutive snapshot windows and an initial energy inventory check to the initially timed version. The archived results retain the source used for both.

```bash
ref=output/verification/euler-scalar-shock.mUshZBU9
(cd "$ref" && sha256sum -c SHA256SUMS)
.quality-tools/cmake-4.5.1/bin/cmake --build .quality-tools/build/gcc-release \
    --target cfd_axisymmetric_euler_steady_shock -j 4
out=$(mktemp -d output/verification/euler-scalar-shock-replay.XXXXXXXX)
cp "$ref"/{run.sh,case.sh,initial.sh,screens.sh,qualify.sh,controls.sh,diagnostics.sh,reduce.py} "$out/"
for suite in initial screens qualify controls diagnostics; do bash "$out/$suite.sh"; done
MPLCONFIGDIR="$out/mpl-cache" MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 \
    bash "$out/run.sh" reduce-replay 7 python3 -B "$out/reduce.py" "$out" --plots
```

The targeted Release suite passed 9 tests. Under Clang ASan/UBSan, eight targeted tests passed in two groups and a 25-step Mach 6 run of the new driver passed. The existing constant steady CTest was interrupted by the 10 s external guard under sanitizers. The remaining suites were then run with that longer test omitted. The exhaustive C++ formatter, the blocking clang-tidy policy on the new pilot and the reducer's pinned Python syntax check passed. The advisory results from clang-tidy are retained. The campaign, post-processing and timed checks consumed 111.92 s cumulative wall time, 102.55 s user CPU and 0.48 s system CPU. The two separately guarded clang-tidy attempts took 7.52 s cumulative wall time, 7.16 s user CPU and 0.35 s system CPU. Compilation and archive integrity checks are recorded separately. No MMS, spectral, refinement or F4 campaigns were started.
