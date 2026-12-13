# NASA CDV axisymmetric Euler verification

**Decision B.** Keep Scalar LU-SGS unchanged and continue CDV qualification before experimental user integration. The constant-reconstruction pairs meet the stationary criteria for all three exit ratios. The reconstructed implicit scheme meets them at 0.16 and 0.75. At 0.75 it resolves a supersonic pocket and a shock, while the two converged coarse constant solutions remain subsonic. At 0.89 neither reconstructed method passes within the tested limits. These results separate rate of relaxation from whether the spatial discretization resolves the intended flow.

The baseline is `f7b7e9d` with the local [steady LU-SGS prototype](AxisymmetricEulerSteadyLuSgs.md). This study uses the unchanged scalar approximation from the [smooth topology](AxisymmetricEulerSteadyLuSgsTopologies.md), [loss of damping](AxisymmetricEulerSteadyLuSgsDamping.md) and [standing shock](AxisymmetricEulerSteadyLuSgsShocks.md) studies. It adds an optional verification application without altering the [case configuration](EulerCaseConfiguration.md) or [checkpoint](EulerContinuationCheckpoint.md) contracts.

## Benchmark in SI

The analytic nozzle is \(L=0.254\ {\rm m}\) long. Its throat is at \(x=L/2=0.127\ {\rm m}\), with \(A_t=6.4516\,10^{-4}\ {\rm m^2}\). The inlet and exit areas are \(2.5 A_t\) and \(1.5 A_t\). With \(X=x/L\) the section before the throat is \(A_t[1.75-0.75\cos((2X-1)\pi)]\). After it, the section is \(A_t[1.25-0.25\cos((2X-1)\pi)]\). The wall radius is \(\sqrt{A/\pi}\). We use \(1\ {\rm in}=0.0254\ {\rm m}\), \(1\ {\rm psi}=6894.757293168\ {\rm Pa}\) and \(1\ {\rm °R}=5/9\ {\rm K}\) for absolute temperatures. The inlet imposes \(p_0=1\ {\rm psi}\) and \(T_0=100\ {\rm °R}=55.5556\ {\rm K}\). The retained gas model is calorically perfect with \(\gamma=1.4\) and \(R=287.05\ {\rm J\,kg^{-1}\,K^{-1}}\). This gas constant and the fixed heat-capacity ratio are modeling choices for the numerical test. No real-gas or low-temperature experiment is inferred. [NASA geometry and conditions](https://www.grc.nasa.gov/www/wind/valid/cdv/cdv.html)

The deterministic meridional mesh uses axial nodes \(x_i=iL/n_x\) and radial nodes \(r_{ij}=(j/n_r)r(x_i)\), with straight-sided QUAD cells. Both grids have a face at the exact throat. The main grid has 24 × 12 cells. The 50 × 30 grid has the same node counts as WIND Grid A and a different radial distribution. WIND uses a clustered wall and axis distribution. The 101 × 61 and 201 × 121 NASA node counts are supported by the generator and were not simulated. The revolved volume for ring \(j\) in one column is
\[
 V_{ij}=\frac{\pi\Delta x}{3}(r_i^2+r_i r_{i+1}+r_{i+1}^2)
             \frac{(j+1)^2-j^2}{n_r^2}.
\]
Geometry tests compare these volumes, inlet and outlet areas, normals and connectivity with the built mesh. A uniform-pressure rest test on the inclined-wall geometry closes the actual axial flux and radial flux–source balances to roundoff, using transmissive axial ends for that isolated test. The minimum sine of a QUAD corner angle is 0.9948 on either grid. The maximum within-cell edge-length ratio is 8.86 on 24 × 12 and 10.64 on 50 × 30. Total revolved volumes are \(2.4576081\,10^{-4}\) and \(2.4579551\,10^{-4}\ {\rm m^3}\), against the analytic \(1.5LA_t=2.4580596\,10^{-4}\ {\rm m^3}\). Both mesh coordinate and connectivity dumps are archived. [NASA WIND Study 1 and grid details](https://www.grc.nasa.gov/www/wind/valid/cdv/cdv01/cdv01.html)

## Boundaries and initial data

The inlet uses `TotalConditionsInlet` with axial direction. The axis has zero revolved flux area. The wall is impermeable with the native `SlipWall` pressure flux. The outlet uses the native `PressureOutlet` with the specified \(p_e/p_0\). Its existing subsonic characteristic branch imposes \(p_e\). Its supersonic branch extrapolates the interior trace. The optional `strict` outlet uses native `SupersonicOutlet` for regime 16 and requires supersonic outward flow at every evaluated point. A unit test confirms that these two closures return the same trace in the supersonic regime.

The WIND initialization `uniform` uses \(M=0.2\), the plenum totals, and zero radial velocity everywhere. It is the matched start for the subsonic study. The shock case admits this initial state and its short A/B controls advance, while the full shock comparisons use `quasi1d`. At pressure ratio 0.16, the uniform state fails before the first update with both outlet contracts. The pressure outlet requests a characteristic trace outside the subsonic branch. The strict outlet receives an initially subsonic interior state. The independent `quasi1d` initialization supplies a compatible supersonic outlet in this regime. All converged regime-16 results have supersonic outflow at every outlet quadrature sample. The pilot neither changes outlet pressure during iteration nor substitutes a different boundary condition after rejection. [WIND initial and boundary conditions](https://www.grc.nasa.gov/www/wind/valid/cdv/cdv01/cdv01.html)

For `quasi1d`, the [reference](../verification/compressible/support/EulerCDVReference.hpp) is integrated in conservative variables on the actual straight-sided revolved cells. Each ring weight is proportional to the squared linearly interpolated wall radius within the column. Its constant ring fraction cancels from the average. Eight-point Gauss quadrature is applied separately on both sides when the reference shock cuts a cell. An independent composite integration checks that cut mean. All initial conservative means are thermodynamically admissible. A radially uniform axial profile can still have a sizeable two-dimensional residual in the convergent and diffuser.

## Independent quasi-one-dimensional reference

Let \(\theta(M)=1+(\gamma-1)M^2/2\). Use
\[
 \frac{A}{A^*}=\frac{1}{M}\left[\frac{2\theta(M)}{\gamma+1}\right]^{(\gamma+1)/(2(\gamma-1))},\quad
 T=\frac{T_0}{\theta},\quad p=p_t\theta^{-\gamma/(\gamma-1)},\quad
 \rho=\frac{p}{RT},\quad \dot m=\rho M\sqrt{\gamma RT}\,A.
\]
The calculations are independent of finite-volume fluxes and residuals. For 0.89, the exit pressure gives the subsonic exit Mach, hence \(A^*<A_t\). The subsonic area–Mach branch is used throughout. For 0.16, \(A^*=A_t\). The subsonic branch feeds the throat and the supersonic branch leaves it. In this calculation \(p(L)/p_0=0.160176\). This is an outcome of the choked area ratio, with outlet extrapolation.

For 0.75, a candidate jump \(x_s>L/2\) determines the upstream supersonic Mach. The normal-shock relations give \(M_+^2=\theta(M_-)/[\gamma M_-^2-(\gamma-1)/2]\) and \(p_+/p_-=1+2\gamma(M_-^2-1)/(\gamma+1)\). They conserve the mass, axial momentum and energy flux, with the same \(T_0\) on both sides. Compute the downstream \(p_t\) from \(p_+,M_+\) and its new \(A^*\) from \(A(x_s),M_+\). Bisection matches the subsonic exit pressure to 0.75 \(p_0\). This gives \(x_s=0.192082075\ {\rm m}\) (7.562286 in), \(M_-=1.611728\), \(M_+=0.664940\), \(p_-=1594.165\ {\rm Pa}\) and \(p_+=4565.599\ {\rm Pa}\). The shock retains 89.08% of the upstream total pressure. The subsonic mass-flow reference is \(0.02327669\ {\rm kg/s}\), and both choked references give \(0.02411927\ {\rm kg/s}\). [NASA normal-shock equations](https://www.grc.nasa.gov/www/BGH/normal.html)

All six unmodified NASA ASCII files are archived with URLs and checksums. The maximum differences over the 51 table entries at 0.89 are \(1.15\,10^{-6}\) in \(p/p_0\) and \(1.56\,10^{-6}\) in Mach. The larger differences at the exact throat are \((3.65\,10^{-4},2.30\,10^{-4})\) for 0.16 and \((3.97\,10^{-4},3.10\,10^{-4})\) for 0.75. The independent reference uses \(M=1\) at the throat, while the tables differ slightly from one there. For 0.75 the two one-sided tabulated values at the jump are compared at the independent jump coordinate. The absolute errors are below \(4.2\,10^{-7}\) in \(p/p_0\) and \(3.6\,10^{-7}\) in Mach. The coordinate differs from the midpoint of the two published points by \(8.64\,10^{-8}\ {\rm m}\). The whole comparison, including the throat samples, is retained. These one-dimensional reference distributions do not give exact axis or section averages for the two-dimensional Euler solution. [NASA reference tables](https://www.grc.nasa.gov/www/wind/valid/cdv/cdv.html)

## Stationary comparison

The pilot uses four configurations. A and B have constant reconstruction. C and D use conservative AxisParity, Nishikawa R3 with VertexNeighbors and \(K=0.5\), and conservative contraction. A and C advance with ForwardEulerLocal. B and D use one Scalar LU-SGS sweep pair with the current frozen first-order Rusanov approximation. All four use the native Rusanov spatial residual and transaction. IRS is disabled. Matched comparisons use identical initial means and boundary definitions. Runs use \((L,p_0/(RT_0),\sqrt{\gamma RT_0})\) as the fixed SI scaling for length, density and velocity. The production monitor requires the four raw residual components, field and flow changes and balances to meet the configured \(2\,10^{-6}\) thresholds, three checks in a row at intervals of 25 accepted steps. Default reduction and stagnation rules remain enabled.

| Ratio and initialization | Constant explicit | Constant Scalar LU-SGS | Reconstructed explicit | Reconstructed Scalar LU-SGS |
| --- | --- | --- | --- | --- |
| 0.89 uniform at CFL 0.50 | 14000, cap | 14000, cap | 3973, boundary failure | 6905, time guard |
| 0.89 uniform at CFL 1 | 10900 / 2.273 s | 11875 / 3.509 s | — | — |
| 0.89 best converged timings | CFL 2, 5475 / 1.110 s | CFL 4, 4175 / 1.223 s | — | — |
| 0.16 quasi-1D at CFL 0.50 | 4525 / 0.923 s | 4675 / 1.383 s | 7923, time guard | 4775 / 4.003 s |
| 0.16 best converged timings | CFL 2, 1800 / 0.363 s | CFL 4, 900 / 0.263 s | — | CFL 2, 1300 / 1.102 s |
| 0.75 quasi-1D at CFL 0.50 | 12750 / 2.575 s | 13225 / 3.856 s | 998, boundary failure | 5866, time guard |
| 0.75 best converged timings | CFL 1, 6400 / 1.300 s | CFL 4, 2425 / 0.714 s | — | CFL 2, 2375 / 2.023 s |

The table gives accepted steps and solver wall time for converged runs. Selected unfinished observations are also shown. At 0.89 with quasi-1D start, C at CFL 0.50 rejects at the pressure outlet. D reaches a maximum raw residual of \(2.67\,10^{-3}\) at CFL 0.50 and \(9.88\,10^{-4}\) at CFL 1 within their guards. Increasing D to CFL 4 from the uniform state does not restore convergence. At 0.16, C at CFL 1 reaches the native total-conditions inlet stagnation bound during a candidate and exhausts its retries. At 0.75, C at CFL 0.50 exhausts retries at the pressure outlet. The failures identify incompatible trial traces. The successful constant comparisons and the two successful reconstructed D regimes establish that the existing conditions can represent the intended physical boundary types.

At common CFLs with completed A/B pairs, B takes more solver time. The best timed configurations for a given physical residual compare different CFLs. On 0.89, the tuned B run is slightly slower than A. On 0.16 the constant speed factor is 1.38× on 24 × 12 and 1.53× on 50 × 30. On 0.75, it is 1.82× for the converged subsonic coarse branch. A repeated 0.16 coarse A/B timing gives 0.358/0.260 s and the same counts. Repeated 0.75 D2 gives 2375 steps in 2.051 s. These measured ratios include the CFL choice and apply only to converged pairs using the same operator and start. There is no speed-up measurement for C/D.

Each converged run uses one initial assembly plus one per accepted step. At 0.16 on the coarse grid A2 and B4 cost about 202 and 292 µs per step. On B4 the implicit preparation is about 85 µs/step and the two sweeps about 6 µs/step. The corresponding peak-raw-residual reductions from initial to terminal state are 19.6 and 27.4 decades per solver second. The reconstructed D2 run costs about 848 µs/step. The timing instrumentation is active in all runs. Reported solver time excludes mesh and reference preparation and terminal diagnostic replay. The evidence ledger includes the full process time. No successful implicit run rejects an update or needs positivity contraction. The audit records minimum mean density and pressure, the smallest global step factor and implicit-direction failure counts.

![CDV axis and section profiles of pressure and Mach and raw residual histories](figures/cdv-profiles-and-residuals.svg)

## Physical observations and balances

Axis profiles use the innermost cell's accepted reconstruction at \(r=0\) and the axial column midpoint. Section means at the same axial location integrate the local primitive or derived value over all rings with two radial Gauss points and weight \(2\pi r\,dr\). Section fluxes instead sum the **actual integrated numerical face fluxes** from the traced assembler at each axial grid plane. Signed face fluxes are converted to the positive axial direction. The wall pressure is the radial momentum wall flux divided by the radial projection of the revolved area vector. The axial balance includes the integrated wall pressure force. The radial balance includes the geometric pressure source.

| Regime / method | Grid | Outlet mass flow (kg/s) | Difference from quasi-1D | Exit/inlet section mean total pressure | Max \(\lvert u_r\rvert\) (m/s) |
| --- | --- | ---: | ---: | ---: | ---: |
| 0.89 B4 | 24 × 12 | 0.0178446 | −23.34% | 0.95094 | 4.42 |
| 0.16 B4 | 24 × 12 | 0.0253527 | +5.11% | 0.81018 | 6.51 |
| 0.16 D2 | 24 × 12 | 0.0241952 | +0.315% | 0.99684 | 7.31 |
| 0.16 B4 | 50 × 30 | 0.0247222 | +2.50% | 0.88360 | 7.12 |
| 0.75 B4 | 24 × 12 | 0.0235452 | −2.38% | 0.87162 | 5.98 |
| 0.75 D2 | 24 × 12 | 0.0241886 | +0.287% | 0.88823 | 6.76 |

At 0.89, the paired constant solutions agree in field and flow but exhibit substantial diffusion and deficit against the quasi-1D mass flow. The reconstructed D1 endpoint is closer in mass flow, with a deficit of 2.18%, while still outside the stationary criteria. It cannot provide a converged reference. At 0.16, the constant scheme's numerical total-pressure loss in the nominally isentropic flow reduces from 19.0% on the coarse grid to 11.6% on the finer grid. The reconstructed coarse solution loses about 0.32%. The upward axis \(M=1\) crossing is at \(x=0.14558\ {\rm m}\) in the coarse constant solution, \(0.13793\ {\rm m}\) in the finer constant solution and \(0.13505\ {\rm m}\) for coarse D2. The section-average crossings are archived separately. These comparisons show grid and reconstruction sensitivity. Two meshes and a quasi-1D reference are insufficient to estimate the spatial order or assign all differences to local truncation.

At 0.75, the constant pair converges with centerline Mach peaking at about 0.84 and no detected supersonic pocket. Coarse D2 recovers both sonic crossings and a pressure rise in the diffuser. For each radial row, the shock proxy is the downward crossing of magnitude Mach 1 in the cell-mean profile, interpolated between adjacent cell centers. The crossings span \(0.191022\) to \(0.191276\ {\rm m}\) across twelve rows, next to the reference \(0.192082\ {\rm m}\). The 0.254 mm span is much smaller than the 10.58 mm axial cell size. It does not resolve physical shock curvature. The 10–90% pressure thresholds from the RH states cannot both be located because the coarse numerical pressure trough remains above the 10% reference level. The report therefore quantifies the apparent local width against the pressure rise resolved on this grid, with the local low and high taken within 2.5 axial cells on either side of the crossing. The resulting mean local width is 26.0 mm, or 2.46 coarse columns. The 0.88823 total pressure recovery is close to the quasi-1D post-shock value of 0.89080. The comparison includes upstream/downstream numerical losses and two-dimensional variation. It does not attribute the entire deficit to the resolved discontinuity. The largest section-mean total-temperature departure from \(T_0\) is 1.86% near the shock, while the integrated energy flux is conserved to the terminal balance tolerance.

As an example for 0.75 D2, the inlet, outlet and outward wall axial momentum fluxes are \(11.5460\), \(6.77887\) and \(4.76715\ {\rm N}\). Their signed net is \(5.30\,10^{-7}\ {\rm N}\). The net mass and energy imbalances are \(-1.70\,10^{-9}\ {\rm kg/s}\) and \(-1.79\,10^{-5}\ {\rm W}\). The wall pressure varies between about 2.045 and 6.632 kPa. The minimum accepted mean density and pressure over that solve are \(0.1608\ {\rm kg/m^3}\) and \(1.728\ {\rm kPa}\). The signed trace ledger closes at roundoff on all audited states (maximum absolute component defect about \(1.10\,10^{-12}\) in the corresponding SI units). A small assembly closure defect checks cancellation of shared fluxes. The raw monitor and the physically expected branch remain separate checks.

## Reproduction and limits

Build from the pinned Release configuration with verification enabled. The mesh command outputs nodes, cell connectivity, physical volumes, face owners, neighbors, groups and area vectors. The reference command optionally accepts sample coordinates in meters. Successful driver completion writes a terminal solver status even if that solve has not converged. Initial boundary incompatibility exits with status 3.

```bash
build=.quality-tools/build/gcc-release
.quality-tools/cmake-4.5.1/bin/cmake --build "$build" \
    --target cfd_axisymmetric_euler_cdv cfd_euler_cdv_tests -j 4
pilot="$build/cfd_axisymmetric_euler_cdv"
out=$(mktemp -d output/verification/euler-cdv-replay.XXXXXXXX)
mkdir "$out/cases"
"$pilot" mesh 24 12 > "$out/mesh-24x12.csv"
"$pilot" mesh 50 30 > "$out/mesh-50x30.csv"
timeout 8s "$pilot" solve 89 24 12 A 2 uniform 13000 5 > "$out/cases/r89-uniform-A-2.csv"
timeout 8s "$pilot" solve 89 24 12 B 4 uniform 13000 5 > "$out/cases/r89-uniform-B-4.csv"
timeout 8s "$pilot" solve 16 24 12 A 2 quasi1d 9000 5 > "$out/cases/r16-quasi1d-A-2.csv"
timeout 8s "$pilot" solve 16 24 12 B 4 quasi1d 9000 5 > "$out/cases/r16-quasi1d-B-4.csv"
timeout 8s "$pilot" solve 16 24 12 D 2 quasi1d 5500 5 > "$out/cases/r16-quasi1d-D-2.csv"
timeout 9s "$pilot" solve 75 24 12 D 2 quasi1d 9000 7 > "$out/cases/r75-quasi1d-D-2.csv"
MPLBACKEND=Agg python3 verification/compressible/analyze_axisymmetric_euler_cdv.py "$out" --fetch --plots
```

The ignored archive `output/verification/euler-cdv.KdZ6Lmwe/` holds all ordered run scripts, guarded launch commands, native stdout and stderr, timing and terminal classifications, NASA originals, raw fields and profiles, independent reference and reduced tables. It preserves both meshes and the final initial and accepted states for future comparisons. The figure is reproducible with the existing Matplotlib environment. The main next qualifications are the reconstructed subsonic convergence, the missing explicit reconstructed comparisons and the mesh sensitivity of the shock. Neither C/D speed factors nor estimates of shock convergence order are reported.

### Validation and budget

GCC 15.2 Release and pinned Clang 23.1.7 ASan/UBSan builds succeeded. Six targeted CTest suites passed under both settings using CTest 4.5.1. They cover CDV geometry and reference, the characteristic conditions, axisymmetric geometry, LU-SGS and the reconstructed steady solver. The final pilot was also exercised under the sanitizers on a 12 × 4 internal-shock control. The previous long constant steady sanitizer test was retried with a 15 s CTest limit and a 17 s external guard. It reached the 15 s limit. The earlier completed Release test remains evidence for its unchanged production code. Repository-wide C++ formatting, pinned Python syntax, the Python reduction and clang-tidy's blocking checks on the three affected translation units passed. Advisory diagnostics are preserved in the archive.

All numerical and validation processes, including that timeout and the reductions, used 115.47 s cumulative wall time, 113.74 s user CPU and 0.59 s system CPU. The separately guarded clang-tidy attempts used 11.81 s cumulative wall time, 25.19 s user CPU and 1.33 s system CPU. Compilation and archive integrity checks are recorded separately. No F4, general MMS, spectral study or mesh transfer was run.
