# Unlimited Euler with SSP-RK2 on TRI and TRI/QUAD

The results below characterize the original minimal stencil. The [axis/end follow-up](AxisymmetricEulerAxisCorner.md) identifies the growing semidiscrete mode and qualifies a targeted stencil extension on the same tube families.

The linear reconstruction remains the experimental reference on the annulus. On the tube, the global parity reconstruction remains the candidate for qualification. Its small frozen radial defect at the axis and its interior solution convergence support retaining the formulation. The growing pointwise errors at the axis/end corners prevent qualifying it as a general second-order smooth-flow reference on these meshes. Retain the previously qualified QUAD references and the constant reconstruction with Forward Euler as the production default.

## Protocol and evidence

The steady manufactured primitive field, gas, independent integrated sources, exact axisymmetric conservative means, two-point Gauss face rule, geometric pressure source, boundary data, and final time \(t_f=1/8\) are the same as in the [MMS protocol](AxisymmetricEulerManufactured.md), [SSP-RK2 study](AxisymmetricEulerSspRk2.md), and [axis parity study](AxisymmetricEulerAxisParity.md). The reference state and the computed solution are compared as volume means. The tube has \(0\le r\le 1\), the annulus \(1/4\le r\le 1\), and both have \(0\le x\le 1\). Each level uses \(h=1/N\). TRI subdivides every parent and the hybrid subdivides the half with \(x<1/2\). Reversed families flip the diagonal in every subdivided parent.

Frozen comparisons cover \(N=8,16,32,64\), both domains, and both orientations of TRI and hybrid. Linear and parity each use the minimal stencil and an explicitly requested two-ring stencil. The minimal policy first uses face neighbors and expands once if its rank/conditioning criterion fails. Both policies use real cells only. The existing spatial operator receives the reach setting in frozen experiments. The solver and the evolution driver use the minimal policy. The annulus uses unconstrained linear reconstruction in \((x,r)\), which applies to smooth annular flows without axis regularity assumptions. The tube fits the even fields in \((x,r^2)\) and fits radial momentum divided by \(r\) in the same basis with \(r^2\)-weighted moments. This extends across the whole tube, including its axial ends and the TRI/QUAD interface. There is no transition between bases.

The evidence is in `output/verification/euler-tri-hybrid-rk2.3asBYEEG/`. It contains signed per-cell frozen records with the WLS diagnostics, the three evolving solutions' norm and balance comparisons, raw timing logs, the consolidated tables below, validation logs, and a checksum manifest. It also identifies the original evidence used for comparison.

## Stencils, face errors and conservative cancellation

The WLS normal matrix \(M\) is the sum of outer products of the unit displacement rows after radial scaling. The parity coordinates scale differences in \(r^2\) by \(2\sqrt{\langle r^2\rangle}\), with the corresponding even or odd moments. The reported reciprocal condition is \(\det(M)/\lambda_{\max}(M)^2\). Coefficient amplitude is \(h\sum_j\|\boldsymbol c_{ij}\|_2\) for neighbor differences in the scaled basis. This amplitude characterizes the WLS fit. The full map from radial momentum means also contains division by the neighbor and target mean radii, multiplication by the point radius, and subtraction of the cell's mean contribution.

At \(N=64\), both TRI orientations have one to three direct neighbors, two rank-one corner stencils that expand, and two to three neighbors on final minimal stencils. The historical hybrid has one expanding cell and two to four neighbors in the final minimal stencils. Forced second-ring TRI uses three to nine neighbors, and the hybrid uses three to thirteen. Both orientations of TRI have minimal parity-odd reciprocal condition at least 0.190 in the first axis layer and at least 0.654 in the fixed interior, with maximum scaled amplitudes 5.16 and 3.37 respectively. On the hybrid, the minimum in the first axis layer and the interface layer is 0.136, with maximum amplitude 5.55. The next two axis layers have odd reciprocal conditions at least 0.531 on TRI and 0.500 on hybrid. The worst final odd-condition reciprocals with two rings are 0.456 on TRI and 0.484 on the historical hybrid. These values rule out a nearly singular scaled fit on these meshes. They do not bound amplification of perturbed radial momentum means in time.

The existing linear basis tests check affine reproduction and preservation of conservative means. The parity test now repeats the independent analytic reproduction and mean checks with forced widening on both TRI orientations, hybrid and QUAD. It checks parity at \(r=0\) and the coupled quadratic-pressure acceleration with both reaches. Real-cell one-sided fits enter these tests. The evidence table `stencils.csv` records minima, maxima and expansion counts for each level, region, basis and reach.

For each cell we compute the integrated defect \(D_i=R_i(\bar U_*)-R_{*,i}\), where \(R_*\) uses independent integrated analytic fluxes and pressure source. Reported rates divide by \(V_i\). For a quadrangle parent \(P\) we use \(\sum_{i\in P}D_i/\sum_{i\in P} V_i\). This sums signed integrated defects before taking any absolute value. The internal diagonal contributions cancel before normalization. The pressure term combines the pressure flux defect and geometric pressure source defect. Additional columns separate reconstructed convective and pressure fluxes, analytic face quadrature, the pressure-source fit and quadrature, internal Rusanov dissipation, and boundary flux closure. Reintegrating the same reconstructed internal numerical flux with nine points isolates the internal quadrature contribution without changing the stencil, traces or boundary data.

\(N=64\) radial frozen RMS, in units of rate per volume. Each entry is cell / parent. The interior starts a fixed distance \(1/8\) from the ends and the inner and outer radii.

| Tube region and mesh | Linear | Parity | Linear, two rings | Parity, two rings |
|---|---:|---:|---:|---:|
| Interior, TRI | 1.89e-4 / 6.25e-6 | 4.31e-4 / 1.34e-6 | 8.63e-5 / 2.97e-6 | 1.65e-4 / 1.57e-6 |
| Interior, reversed TRI | 4.04e-4 / 5.09e-6 | 2.45e-4 / 1.19e-6 | 1.13e-4 / 2.14e-6 | 9.14e-5 / 8.48e-7 |
| Interior, hybrid | 2.74e-4 / 2.23e-4 | 3.07e-4 / 3.40e-5 | 1.34e-4 / 7.47e-5 | 1.16e-4 / 2.10e-5 |
| Interior, reversed hybrid | 3.30e-4 / 2.12e-4 | 1.81e-4 / 1.52e-5 | 1.50e-4 / 7.16e-5 | 6.80e-5 / 1.21e-5 |
| First axis layer, TRI | 6.06e-4 / 5.35e-4 | 8.89e-6 / 4.97e-7 | 1.06e-3 / 8.96e-4 | 5.69e-6 / 7.10e-7 |
| Second axis layer, TRI | 3.34e-4 / 3.60e-5 | 1.18e-5 / 1.40e-6 | 3.22e-4 / 1.97e-4 | 5.08e-6 / 2.92e-6 |
| Third axis layer, TRI | 3.13e-4 / 2.94e-5 | 2.21e-5 / 6.66e-7 | 1.30e-4 / 5.08e-5 | 8.23e-6 / 2.11e-6 |
| Interface layer, hybrid | 1.37e-3 / 1.32e-3 | 4.34e-4 / 2.09e-4 | 1.14e-3 / 7.82e-4 | 2.07e-4 / 1.58e-4 |

The factor 2.28 compares the first line's two minimal bases on the same analytic tube field and with the same quadrature, boundaries and first-ring neighbor sets in the fixed interior. On historical TRI, parity reduces the radial point error from \(3.34\times10^{-5}\) to \(5.66\times10^{-6}\). It also reduces the RMS magnitudes of pressure/source, reconstructed convection and Rusanov dissipation from \((8.05\times10^{-4},6.70\times10^{-4},1.61\times10^{-5})\) to \((4.00\times10^{-4},4.37\times10^{-5},3.34\times10^{-6})\). The signed pressure and convective contributions compensate each other more strongly with the linear basis. Changing basis weakens this cancellation and increases the net cell RMS. Reversing the diagonal changes the relative magnitudes and signs in that sum. The linear reverse has a larger convective defect than its pressure/source defect and its net defect decreases with parity. Nine-point reintegration on the historical mesh changes the parity interior cell RMS rate by a contribution of only \(1.22\times10^{-8}\), and the parent RMS rate by \(7.94\times10^{-11}\). The principal mechanism is the geometry-dependent signed flux/source cancellation produced by the reconstruction.

On TRI, the residual from the parity fit decreases roughly as \(h\) per cell and \(h^2\) per parent in the fixed interior. The missing curvature terms can produce an \(O(h^2)\) trace error there. The face measure divided by volume scales as \(1/h\), and the leading errors on the two sides of the diagonal cancel exactly when summed as integrated fluxes. The diagonal component by itself cancels in every parent, and contributions on the parent exterior and from pressure-source coupling determine the remaining rate. At the hybrid interface the outer faces of each parent include the nonhomogeneous TRI/QUAD stencil and dissipation. The hybrid parity interface-layer parent RMS of \(2.09\times10^{-4}\) includes a Rusanov contribution with RMS \(2.25\times10^{-4}\). Its band of fixed width gives a parent RMS of \(1.10\times10^{-4}\). These frozen rates characterize truncation defects on exact means.

Widening improves many point errors and the reciprocal condition. Its effect on the conservative parent rate depends on orientation and region. On historical axis TRI it increases the parity parent RMS in the interior and all three axis layers. The hybrid tube's first-axis-layer parent RMS rises from \(7.23\times10^{-7}\) to \(3.50\times10^{-6}\); on reversed TRI it falls from \(5.16\times10^{-6}\) to \(1.91\times10^{-6}\). It also increases the historical TRI parity cell RMS at the physical boundary from \(5.76\times10^{-4}\) to \(8.46\times10^{-4}\). Annular frozen data exhibit the same orientation-dependent cancellation, for example minimal historical TRI interior radial cell/parent RMS changes from \(1.68\times10^{-4}/6.55\times10^{-6}\) to \(4.65\times10^{-4}/1.46\times10^{-6}\) with parity. The annular evolution keeps the existing linear reference. The mixed frozen effects leave insufficient evidence to switch to a wider stencil or to a regional combination of bases. The maximum discrepancies over the frozen suite are \(1.96\times10^{-17}\) for the analytic pressure identity, \(2.84\times10^{-16}\) for the contribution decomposition, and \(1.28\times10^{-15}\) for the global conservative balance.

## Evolved MMS

Each of the six series has the same levels \(N=8,16,32\) and three fixed step counts \(4N,8N,16N\) at each level. The solution error uses the finest time step. Norms use the historical conservative reference scales and axisymmetric cell volumes. \(L_1=\sum V_i|e_i|/\sum V_i\), \(L_2=(\sum V_i e_i^2/\sum V_i)^{1/2}\), and \(L_\infty=\max|e_i|\); sums and maxima run over the named region. The tables list the absolute normalized errors at \(N=32\) and observed order from 16 to 32. The complete series, both adjacent-resolution orders, all components and regional norms, raw ratios, and historical comparisons are in `evolution.csv`; `maxima.csv` contains signed extrema and planar centroid coordinates.

| Domain and mesh | Component | Global \(L_1\) | Global \(L_2\) | Global \(L_\infty\) |
|---|---|---:|---:|---:|
| Annulus TRI | \(\rho\) | 2.01e-5 (2.46) | 3.02e-5 (2.39) | 1.91e-4 (1.83) |
| | \(\rho u\) | 1.55e-5 (2.37) | 2.59e-5 (2.26) | 1.52e-4 (2.02) |
| | \(\rho v\) | 1.93e-5 (2.46) | 3.85e-5 (2.20) | 2.45e-4 (1.78) |
| | \(\rho E\) | 7.53e-5 (2.45) | 1.14e-4 (2.38) | 7.34e-4 (1.76) |
| Annulus reversed TRI | \(\rho\) | 2.01e-5 (2.44) | 2.68e-5 (2.44) | 1.45e-4 (2.24) |
| | \(\rho u\) | 1.90e-5 (2.01) | 2.63e-5 (1.92) | 1.47e-4 (1.39) |
| | \(\rho v\) | 1.76e-5 (2.40) | 3.46e-5 (2.15) | 2.42e-4 (1.51) |
| | \(\rho E\) | 7.42e-5 (2.42) | 9.63e-5 (2.46) | 5.67e-4 (2.25) |
| Annulus hybrid | \(\rho\) | 5.03e-5 (2.34) | 8.42e-5 (2.22) | 3.67e-4 (1.81) |
| | \(\rho u\) | 3.41e-5 (2.19) | 6.13e-5 (2.10) | 4.22e-4 (1.43) |
| | \(\rho v\) | 5.11e-5 (2.20) | 8.81e-5 (2.04) | 2.97e-4 (1.97) |
| | \(\rho E\) | 1.93e-4 (2.33) | 3.32e-4 (2.20) | 1.52e-3 (1.75) |
| Tube TRI | \(\rho\) | 7.83e-6 (1.96) | 1.63e-5 (1.27) | 2.90e-3 (-3.59) |
| | \(\rho u\) | 9.55e-6 (1.95) | 1.82e-5 (1.43) | 2.36e-3 (-2.50) |
| | \(\rho v\) | 7.62e-6 (2.20) | 1.78e-5 (1.58) | 3.00e-3 (-3.58) |
| | \(\rho E\) | 3.00e-5 (1.99) | 5.57e-5 (1.48) | 7.82e-3 (-3.72) |
| Tube reversed TRI | \(\rho\) | 3.75e-6 (2.16) | 6.66e-6 (1.84) | 9.81e-4 (-2.60) |
| | \(\rho u\) | 1.18e-5 (1.93) | 2.42e-5 (1.74) | 7.55e-4 (-1.17) |
| | \(\rho v\) | 3.92e-6 (2.27) | 7.04e-6 (2.06) | 8.38e-4 (-3.16) |
| | \(\rho E\) | 1.78e-5 (2.17) | 3.09e-5 (1.89) | 4.01e-3 (-2.56) |
| Tube hybrid | \(\rho\) | 8.08e-6 (2.01) | 1.66e-5 (1.38) | 2.90e-3 (-3.59) |
| | \(\rho u\) | 8.33e-6 (2.00) | 1.76e-5 (1.40) | 2.36e-3 (-2.50) |
| | \(\rho v\) | 8.96e-6 (2.09) | 1.87e-5 (1.51) | 3.00e-3 (-3.57) |
| | \(\rho E\) | 3.32e-5 (2.08) | 6.10e-5 (1.68) | 7.82e-3 (-3.58) |

### Boundaries, interface and axis

The annular fixed interior gives \(L_2\) orders of 2.09–2.42 (historical TRI), 2.13–2.51 (reversed TRI) and 2.17–2.25 (hybrid). The outer and axial edge cells converge more slowly in the boundary norm; the TRI radial boundary \(L_2\) is \(9.27\times10^{-5}\) at order 1.62, versus \(1.79\times10^{-5}\) at order 2.42 in the fixed interior. The hybrid interface layer has radial \(L_2/L_\infty\) errors of \(7.53\times10^{-5}/2.15\times10^{-4}\) at orders 1.85/1.47. In the fixed-width band these are \(6.40\times10^{-5}/2.15\times10^{-4}\) at orders 2.00/1.61. Annular hybrid radial \(L_2\) is \(4.22\times10^{-5}\) at order 2.07 on its TRI side and \(1.17\times10^{-4}\) at order 2.04 on its QUAD side. At \(N=32\), most global peaks on historical TRI are at the axial or outer boundary. The hybrid radial peak is on the QUAD side at \((0.890625,0.859375)\). Reversing the diagonal shifts the radial peak to \((0.010417,0.979167)\) on TRI with comparable magnitude.

On the tube, the fixed-interior \(L_2\) orders are 2.00–2.09 on historical TRI, 1.99–2.21 on reversed TRI and 1.84–2.04 on hybrid. The hybrid interface layer has radial \(L_2=1.39\times10^{-5}\) at order 1.52; the fixed-width band gives \(1.33\times10^{-5}\) at order 1.89. The two sides give radial \(L_2=2.24\times10^{-5}\) at order 1.25 on TRI and \(1.42\times10^{-5}\) at order 1.92 on QUAD. The maximum error is shared almost exactly by the historical TRI and hybrid tubes and lies far from their interface, in the first parent at the inlet/axis corner. For historical TRI and hybrid, the radial peak is at \((0.020833,0.010417)\) and attains \(3.00\times10^{-3}\), compared with \(2.50\times10^{-4}\) on TRI at \(N=16\). The reversed orientation moves all four \(N=32\) peaks to \((0.979167,0.010417)\); its radial peak rises from \(9.40\times10^{-5}\) to \(8.38\times10^{-4}\).

On historical TRI the first-axis-layer radial \(L_2\) rises from \(6.34\times10^{-5}\) to \(3.96\times10^{-4}\), the second from \(2.11\times10^{-5}\) to \(7.63\times10^{-5}\), and the third drops from \(4.82\times10^{-6}\) to \(4.43\times10^{-6}\). The fixed-width axis strip rises from \(3.66\times10^{-5}\) to \(1.04\times10^{-4}\). The near-axis revolution volume gives these cells little weight in \(L_1\), while the maxima remain large. The frozen parent regions are defined by parent index; the evolved boundary layer and hybrid interface layer contain only the cells incident to the corresponding faces, with the zero-area axis faces excluded from the physical boundary layer.

The small frozen radial defects and the final corner peaks measure different properties. In the historical TRI corner parent at \(x=0,r=0\), the largest absolute frozen radial rate decreases from \(7.3\times10^{-5}\) at \(N=16\) to \(3.6\times10^{-5}\) at \(N=32\). The \(N=32\) triangle containing the final peak has no physical end face. It receives fluxes from the other cells, including its sibling abutting the inlet. The axis has zero face area. The data localize an evolving amplification to the axis/end neighborhood but do not distinguish a growing mode from boundary-driven amplification over the measured time interval. The corresponding WLS rows are well conditioned after scaling, and the local perturbation map for \(\overline{\rho v}/\langle r\rangle\), the flux/source coupling and inlet/outlet boundary response still need to be isolated. Conservation, CFL bounds, and frozen consistency alone allow this behavior.

### Comparisons and time separation

At \(N=32\), the four global annulus \(L_2\) errors improve over the archived first-order runs by factors 48–134 on historical TRI, 44–70 on reverse TRI and 22–55 on hybrid. They are 0.27–0.35, 0.22–0.36 and 0.76–0.83 times the corresponding archived second-order QUAD values at the same **parent** resolution. On the tube the corresponding improvements over first order are 102–183, 74–219 and 102–183. Relative to the archived QUAD tube they are 1.15–1.81, 0.53–2.41 and 1.25–1.75. Parent resolution matches the characteristic geometric scale. Equal parent resolutions give different numbers of unknowns. The historical TRI radial maximum at \(N=32\) is about half its first-order counterpart and 85 times the archived second-order QUAD value.

The raw ratios are \(\|U_{8N}-U_{16N}\|/\|U_{16N}-\bar U_*\|\) in the same component, region and norm; the worst ratio across all levels is 0.8442%, in the historical TRI tube third-axis-layer radial \(L_\infty\). The largest ratio on the annulus is 0.0336%. Where the two consecutive time differences are distinguishable from roundoff and their observed time order is within 0.25 of two, the Richardson ratio is one third of the raw ratio. The largest qualified ratio is 0.2814%; ten of the 1,800 comparisons have no qualified estimate. All raw ratios remain below the 10% target. The order-two conclusion in time continues to use the independent qualified time problem; the time triplets here bound contamination in the spatial comparisons.

All 54 integrations (9,408 accepted steps in total) reached exactly \(t_f=1/8\) with the requested binary steps and zero rejections. The first- and second-stage CFL limits use 0.4. The solver validates stage and candidate cell states and the thermodynamic inputs at all evaluated reconstruction points. Recorded minima over accepted cell states were 0.99960048 (density) and 0.99968451 (pressure); the point checks establish admissibility at the sampled positions. The ledger uses the half sum of the two RK stage rates for outflow and geometric pressure, and includes the separate integrated time-independent MMS forcing. Across all components the maximum absolute step ledger defect was \(1.80\times10^{-15}\) and the maximum absolute final defect was \(1.18\times10^{-15}\). The time-integration unit test independently verifies stage weighting, with the aggregate balances in `balances.csv`.

## Cost, reproduction and validation

The recorded process elapsed times for the two coarse levels and the fine level are:

| Domain | Mesh | \(N=8,16\), s | \(N=32\), s |
|---|---|---:|---:|
| Annulus | TRI | 2.58 | 9.60 |
| Annulus | Reversed TRI | 2.67 | 9.65 |
| Annulus | Hybrid | 2.51 | 9.30 |
| Tube | TRI | 2.25 | 9.34 |
| Tube | Reversed TRI | 2.26 | 9.56 |
| Tube | Hybrid | 2.16 | 8.83 |

Evolution took 70.71 s cumulatively. Frozen calculations cost 7.21 s. Fits and quadrature are precomputed per setup. Advancing the solution accounts for most of the time on these small runs. `runs.csv` separates setup, advance, postprocessing, assembly, boundary flux, reconstruction and time update. Assembly includes boundary and reconstruction work. The exact Riemann flux on the manufactured farfield edges accounts for most of the measured advance time on these fixtures. This cost reflects the case and the selected fluxes. The guards and elapsed process times were accounted for cumulatively across parallel jobs. The recorded scientific budget is 104.84 s including the reductions and targeted verification. The measured level scaling would make one complete \(N=64\) time triplet exceed the remaining budget. All six evolving series therefore stop at 32. The frozen data include 64, two-ring variants and both hybrid orientations. The evolved variants use the original hybrid orientation and minimal stencils, with archived QUAD results for comparison.

From the configured Release build with the optional verification targets enabled:

```bash
set -e
build=.quality-tools/build/gcc-release
mkdir -p output/verification
out=$(mktemp -d output/verification/euler-tri-hybrid-recheck.XXXXXXXX)
.quality-tools/cmake-4.5.1/bin/cmake --build "$build" --parallel 5 --target \
  cfd_axisymmetric_euler_axis cfd_axisymmetric_euler_mms
for domain in annulus axis; do
  mode=ssprk2
  if [[ $domain == axis ]]; then mode=ssprk2-axis; fi
  for mesh in tri tri-reversed hybrid; do
    /usr/bin/time -p timeout --kill-after=.25s 4s "$build/cfd_axisymmetric_euler_mms" \
      "$domain" 16 "$mesh" 8 8 "$mode" > "$out/evolved-$domain-$mesh-8-16.csv" \
      2> "$out/evolved-$domain-$mesh-8-16.log"
    /usr/bin/time -p timeout --kill-after=.25s 13s "$build/cfd_axisymmetric_euler_mms" \
      "$domain" 32 "$mesh" 32 8 "$mode" > "$out/evolved-$domain-$mesh-32.csv" \
      2> "$out/evolved-$domain-$mesh-32.log"
  done
  for mesh in tri tri-reversed hybrid hybrid-reversed; do
    /usr/bin/time -p timeout --kill-after=.25s 4s "$build/cfd_axisymmetric_euler_axis" \
      "$mesh" 64 stencils "$domain" > "$out/frozen-$domain-$mesh.csv" 2> "$out/frozen-$domain-$mesh.log"
  done
done
source tools/quality-versions.sh
quality_python_paths
axis=output/verification/euler-axis-parity.J8Kbe77N
quad=output/verification/euler-ssprk2.ICy0vlzt
first=output/verification/euler-mms-topologies-20261206.23jRRloh
timeout --kill-after=.25s 19s "$cad_dir/python" -B verification/compressible/analyze_axisymmetric_euler_topologies.py \
  "$out" --historical-first-order "$first/error.csv" \
  --historical-quad "$axis"/tube-{8-16,32,64}.csv "$quad"/mms-{8-16,32,64}.csv
```

GCC 15.2 Release built both pilots and the four targeted Euler test binaries. The corresponding four CTest tests passed with GCC Release and with pinned Clang 23.1.7 ASan/UBSan (leak detection disabled as in the repository configuration). Full pinned clang-format and the repository Python syntax check passed. The pinned analysis policy found no blocking diagnostics in 34 affected translation units including transitive header callers, tests and optional pilots. Its existing advisory rules were active. The run took 43.86 s elapsed out of its separate 120 s budget. An \(N=8\) historical TRI frozen sentinel reproduces the old driver CSV byte for byte. The three historical evidence manifests verify. The workspace holds the prior scientific developments. The unrelated CTest suite, F4, and general benchmarks were outside scope.

## Qualification decision

Preserve the linear annular and parity tube fixtures as reproducible experimental references. Freeze the annular results through 32 as a baseline with their measured boundary and interface orders. The present three-level series provides evidence of second-order annular convergence in integrated norms and does not establish a uniform asymptotic order in maximum norm. On the tube, a smooth-flow reference on meshes containing TRI cells requires resolving the growing axis/end error. The next isolated test should retain the same means and sources, perturb the cells sharing the axis/end parent, and compare the short-time response with the historical farfield trace and a verification-only analytic trace at the Gaussian points. Measuring signed flux/source response and axis-layer errors with an identical fixed step would separate boundary forcing from semidiscrete amplification. A regionally switched basis, wider stencil, slope limiter or positivity correction would make this diagnostic harder to interpret. Requalify the unlimited scheme at both diagonal orientations before using limiter or positivity studies to interpret tube accuracy.
