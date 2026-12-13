# Nishikawa R3 for axisymmetric Euler

R3 is an opt-in slope limiter. The production default is unlimited constant reconstruction with Forward Euler. Linear reconstruction and conservative polynomial parity are the supported experimental bases. The limiter can be combined with Forward Euler or SSP-RK2. The reference for the unlimited Euler development is commit `db6a607`. The [axis-contact stencil correction](AxisymmetricEulerAxisCorner.md) remains in use.

The [bounds qualification](EulerNishikawaR3Bounds.md) compares the original face envelope with the complete WLS support and the vertex envelope. It explains the current default vertex policy and records the follow-up Sod experiment. The scientific series on this page use face neighbors explicitly.

Those series predate the [compatible rectangular pressure rule](EulerPressureQuadratureAndR3Frontiers.md), which now restores radial invariance on the short Sod tube in the native executable.

## Published function and regularization

Nishikawa defines the R3 function in Eq. (3.11) and Appendix A of [New Unstructured-Grid Limiter Functions](https://doi.org/10.2514/6.2022-1374) ([author paper text](https://www.researchgate.net/publication/357557100_New_Unstructured-Grid_Limiter_Functions)). For a signed reconstructed increment \(\delta\), let \(b=|\delta|\) and let \(a\ge0\) be the available distance from the local anchor to the corresponding bound in the direction of \(\delta\). For \(b>0\), the original ratio is \(y=a/b\). The unregularized function is
\[
\phi_3(y)=\frac{y^3+4y}{y^3+y^2+4},\quad 0\le y<2,
\qquad \phi_3(y)=1,\quad y\ge2.
\]
The function is nondecreasing. At two, its value is one and its first derivative is zero. Its second derivative jumps from \(-1/8\) to zero. On the active interval, \(1-\phi_3=(2-y)^2/(y^3+y^2+4)\), and \(0\le\phi_3\le\min(1,y)\). In particular \(\phi_3(0)=0\), \(\phi_3(1)=5/6\), and \(\phi_3(3/2)=75/77\). These values follow directly from the published formula.

The code uses the regularized dimensional form of Eq. (5.5) specialized to R3:
\[
\phi_3(a,b;\epsilon)=
\frac{a^3+4ab^2+\epsilon^3}{a^3+4ab^2+\epsilon^3+b(2b-a)^2}
\quad (b>0,\ a<2b).
\]
At \(b=0\) or \(a\ge2b\) the coefficient is exactly one. This includes a constant field without any artificial perturbation. The positive denominator follows from \(b>0\) and \(a<2b\). By dividing \(a,b,\epsilon\) by their maximum, the implementation avoids overflowing the cubic for large finite values and avoids underflow of the denominator for small finite values. A negative signed increment uses the lower bound. A negative allowance or epsilon, or a nonfinite input, is invalid even at saturation. There is no machine-sized epsilon floor.

For fixed \(a,\epsilon\), R3 is nonincreasing with \(b\) on its active branch. The logarithmic derivative of \(b(2b-a)^2\) there is at least \(3/b\), while that of the positive numerator is at most \(2/b\). The zero numerator case gives a constant zero on that branch. Therefore a cell needs only its most positive and most negative sampled increments to obtain the minimum coefficient for each variable. With zero regularization this coefficient keeps the controlled values within the envelope, up to rounding. With positive regularization it lies in \([0,1]\) and permits a bound excess. For example \(a=0,b=\epsilon>0\) gives \(\phi_3=1/5\).

The [official SU2 documentation](https://su2code.github.io/docs_v7/Slope-Limiters-and-Shock-Resolution/) and the [merged SU2 implementation](https://github.com/su2code/SU2/pull/2006/files) confirm the R3 polynomial and fourth-power regularization. SU2 uses its configured reference element length and limiter coefficient, with a small denominator regularization floor. CFD_solver evaluates the published expression directly and uses local meridional geometry and explicit conservative reference scales. No SU2 source code is incorporated.

## Application and bounds

For each cell \(C\), component and sign, the interval is the minimum and maximum among the cell and its real neighbors in the selected bounds policy. The face policy uses only the immediate flux neighborhood. The independent WLS policy uses the full reconstruction stencil, which can include a second ring at a first-ring rank deficiency or on corrected axis-contact triangles. The default vertex policy also includes cells that meet only at a vertex. All three use real cells inside the domain. The physical closure computes the boundary flux from the limited interior trace by its existing rule.

For linear reconstruction, the bounded variables are the four conservative components, and the anchor is the corresponding volume mean. This gives independent contractions of the two slopes of each component and keeps the existing representation. Primitive or characteristic bounds would define different intervals; independent primitive contractions would also require solving to recover the original conservative means. Component-wise conservative bounds alone do not ensure positive pressure or density after regularization, nor do they give a discrete maximum principle for a coupled Euler update.

With polynomial parity, density, axial momentum and energy keep their conservative means as anchors. For radial momentum \(m_r\), write \(m_r(x,r)=r\,q(x,r^2)\). The anchor of \(q\) is the conservative mean of \(m_r\) divided by the volume mean of \(r\):
\[
q_C=\frac{\overline{m_r}_C}{\overline r_C}
    =\frac{\int_C q\,r^2\,dA}{\int_C r^2\,dA}.
\]
This is the mean in the odd reconstruction's own measure. The limiter scales the two odd slopes around \(q_C\), with the envelope built from neighboring \(\overline{m_r}/\overline r\). Multiplication by \(r\) retains the odd parity and the physical finite-volume mean. At \(r=0\), the radial trace is exactly zero and the even radial derivatives are zero. The control points are the Gaussian flux and geometric-source points on which the operator acts. The zero-area axis face has no flux points to limit.

A raw physical envelope built from positive \(\overline{m_r}\) on an axis mesh can have a strictly positive lower endpoint even for the exact regular field \(m_r=cr, c>0\). That envelope excludes the required trace at the axis, so no conservative regular contraction can satisfy that raw constraint there. The implemented envelope is instead feasible in the transformed coordinate. For \(K=0\) its physical radial interval at a sampled point is \([r q_{\min}, r q_{\max}]\). The historical *local* regular-axis linear mode has a distinct representation that replaces the radial slope only on axis-contact cells. It explicitly rejects R3, as does piecewise constant reconstruction. The unrestricted linear mode and the polynomial parity mode both admit R3. The surface-center linear diagnostic uses its own face points and the same source-point policy. The checkpoint format accepts constant Forward Euler with the limiter disabled.

## Reference scales

The cell size is the diameter of the disk of equal meridional area, \(h_C=2\sqrt{A_C/\pi}\), as in the two-dimensional area convention in the paper. Taking a power of the revolved volume would give a different radial scaling near the axis. For reference length \(L_*\), density \(\rho_*\), and speed \(u_*\), let \(s_k\) be the matching conservative scale:
\[
s=(\rho_*,\ \rho_*u_*,\ \rho_*u_*,\ \rho_*u_*^2).
\]
For polynomial parity, use \(s_3=\rho_*u_*/L_*\) for the radial component \(q=m_r/r\). Each regularization input is \(\epsilon_{C,k}=s_k(K h_C/L_*)^{4/3}\). Its cube gives the fourth power of nondimensional cell size in Eq. (5.7). All three terms entering the rational formula have the same units. At a generic smooth gradient the unregularized terms can scale as \(h^3\), versus \(h^4\) in the regularization, so R3 does not automatically deactivate. If both variations are quadratic in the local size at a smooth extremum, the cubic terms scale as \(h^6\) and the regularization dominates upon refinement. Neither behavior establishes an accuracy order on arbitrary stencils.

| Option | Default | Domain |
|---|---:|---|
| Limiter method | None | None or NishikawaR3 |
| Bounds policy | VertexNeighbors | FaceNeighbors, ReconstructionStencil, or VertexNeighbors. |
| \(K\), dimensionless | 0.5 | Finite and nonnegative. Zero selects the strict local envelope. |
| \(L_*\), m | 1 | Finite and strictly positive. |
| \(\rho_*\), kg/m³ | 1 | Finite and strictly positive. |
| \(u_*\), m/s | 1 | Finite and strictly positive. |

Unit scales match the nondimensional verification problems. For dimensional cases the caller supplies meaningful physical reference scales. The geometric sizes and scales must yield representable regularization. \(K=0.5\) is the untuned value used in Nishikawa's example calculations. Its numerical effect differs because the variables, scales, cell orientation and control points differ.

## Implementation and extension

The scalar kernel and method enum live under `include/cfd/numerics/limiters/` and `src/numerics/limiters/`. They have no Euler dependency. `AxisymmetricEulerReconstruction.hpp` defines the typed Euler parameters. `AxisymmetricEulerLimiter`, under `compressible/detail`, precomputes the selected neighbor IDs, offsets in reconstruction coordinates, and regularization values. It scales the existing contiguous slope workspace in place. The spatial operator applies it once after each gradient rebuild, before evaluating any of the face flux, boundary or pressure-source points. Both time integrators use the same path for each assembled stage and candidate. `None` skips the limiter workspace, connectivity and clocks.

A future scalar method such as R5 or Venkatakrishnan would add its independently tested function and enumerator in the numerical module, select it at Euler workspace construction, and supply its regularization exponent and CLI spelling. It can reuse the same point reductions if its coefficient is monotone with increment magnitude at fixed allowance. Bounds such as MLP would instead require a different neighborhood and point policy. The solver, stage logic, fluxes and polynomial anchoring can remain shared.

## Scientific checks

All results and raw diagnostics are in `output/verification/euler-nishikawa-r3.Q9h3FPLG/`. The frozen probe writes regional activation distributions, minimum positions, face and pressure-source point errors and excess over the transformed envelope. It also retains signed integrated defects per cell and the shared face contributions, including cancellation when summed before division by the parent volume. It covers \(N=8,16,32\) on the QUAD annulus and on QUAD, both TRI diagonals and hybrid tubes. For strict R3 on a historical TRI tube at \(N=16\), the maximum sampled excess is \(1.45\times10^{-17}\). For the regularized method on historical TRI at \(N=32\), the radial-variable excess reaches \(9.56\times10^{-4}\) in units of momentum density per unit radius. The sampled analytic tube states stay admissible, and the axis parity tests are satisfied exactly.

At \(N=32\) every measured cell in these frozen families has some active component. On TRI, the radial coefficient has median 0.877; on reversed TRI it is 0.829, on hybrid 0.931, and on QUAD tube 0.990. The minimum over all components on TRI is about \(6.0\times10^{-4}\), for energy near the outer right corner. In the first axis layer on TRI, the radial median is 0.845. The fixed-interior radial rate defect increases from \(8.54\times10^{-4}\) to \(1.93\times10^{-2}\) in cell RMS, and from \(4.69\times10^{-6}\) to \(3.93\times10^{-3}\) after conservative parent aggregation. Hybrid interface-layer parent RMS increases from \(4.09\times10^{-4}\) to \(2.96\times10^{-2}\). These are defects evaluated on analytic means, distinct from evolved errors. The full assembly balances close near roundoff.

The activation has a geometric explanation even on a Cartesian patch. For an affine field with equal axial and radial slopes on a square, the face-neighbor envelope in one direction has allowance \(gh\). One face Gauss point can have increment \(gh(1/2+1/(2\sqrt3))\). The resulting ratio is about 1.268 and remains below the saturation value two under refinement. Near a one-sided extremum, an outward increment may have zero allowance. A multi-directional limiter that aims to preserve affine fields on more meshes will need a different envelope or a different bound construction.

Three SSP-RK2 series use \(t_f=1/8\) and resolutions \(N=8,16,32\). At \(N=32\), the global radial results are:

| Case | Radial \(L_2\) R3 / unlimited | R3 \(L_2\) order 16→32 | Radial \(L_\infty\) R3 / unlimited |
|---|---:|---:|---:|
| Annulus QUAD | 1.13e-3 / 1.11e-4 | 1.06 | 3.35e-3 / 2.97e-4 |
| Tube QUAD | 1.11e-3 / 1.32e-5 | 1.10 | 3.46e-3 / 3.53e-5 |
| Tube TRI | 7.62e-4 / 1.20e-5 | 1.09 | 2.99e-3 / 7.25e-5 |

Across all four components, the global \(L_2\) orders on this interval range from 1.01 to 1.21; \(L_\infty\) orders range from 0.43 to 0.98. The fixed-interior radial \(L_2\) orders are 1.23, 1.28 and 0.98 respectively. The regional data include individual component errors, maxima and temporal ratios. In the comparable series the largest raw step-division ratio is 0.164% and the largest qualified Richardson ratio is 0.0546%. Twenty-seven integrations accepted all 3,136 steps, reached exact final time and stayed thermodynamically admissible. Minimum accepted cell density and pressure were 1.00049 and 1.00194. The maximum absolute step and final balance errors were \(1.76\times10^{-15}\) and \(8.0\times10^{-16}\).

On TRI at \(N=32\), the global radial maximum is at \((0.97917,0.80208)\) and stays away from the original inlet corner in the recorded history. In that corner parent the maximum over the sampled time trace falls from \(8.52\times10^{-4}\) at \(N=16\) to \(3.81\times10^{-4}\) at \(N=32\). At final time it is \(3.78\times10^{-4}\), compared with \(5.56\times10^{-7}\) on the unlimited corrected history with the same step count. The local error is larger with R3, but the original growing fine-grid corner peak was not observed on these runs. This comparison does not certify the limited operator spectrum.

The additional QUAD tube level \(N=64\) verifies the trend against the archived unlimited tube at the same resolution. The radial \(L_2\) error is \(4.26\times10^{-4}\), compared with \(2.92\times10^{-6}\) unlimited. From 32 to 64 the global \(L_2\) orders range from 1.20 to 1.39. The fixed-interior radial order is 1.43. Across all four levels and three series, 30 integrations accepted 4,032 steps with the same maxima in the temporal and balance checks. No refinement to 64 was performed on the TRI tube or the annulus. R3 with the current face-neighbor envelope is an experimental option. It does not preserve the demonstrated smooth-flow accuracy of the unlimited reference.

## Discontinuities and positivity

The unit tests use jumps in both physical and parity-transformed variables. The static samples verify conservation, the axis trace and strict bounds when \(K=0\). The short Sod experiment on \(100\times4\) QUAD reaches \(t=0.05\) with parity, SSP-RK2 and R3 using a step cap of \(10^{-4}\) and one attempt per step. A first run without this cap hit the second-stage CFL bound. With the cap all 500 steps are accepted. At final time, density lies in \([0.12329,1.00304]\) and pressure in \([0.09843,1.00376]\). The maximum step balance defect is \(8.89\times10^{-16}\). The existing radial-invariance criterion fails because \(\max |u_r|=1.04\times10^{-6}\) exceeds \(2\times10^{-12}\). The constant Forward Euler comparison passes that guard at \(4.59\times10^{-17}\). Unlimited parity with the same capped SSP-RK2 experiment fails on a nonpositive reconstructed density at a pressure-source point in cell 50. The failed outputs and logs are retained separately.

There is a pre-existing mechanism for radial excitation even from an admissible radially invariant conservative field. On the rectangle, a radial face samples pressure with two-point Gauss in \(x\). The meridional source rule samples pressure at the six points of the two triangular subrules. For affine conservative data with nonzero axial momentum, \(p=(\gamma-1)(\rho E-m_x^2/(2\rho))\) is generally rational rather than polynomial in \(x\). A separate frozen affine probe on QUAD yields an integrated radial residual of \(-2.6434451\times10^{-10}\) both with and without R3, within \(4\times10^{-17}\) of the independently subtracted source and face rules. This establishes the quadrature mismatch as a source of transverse excitation. It does not assign the whole Sod error to that mismatch. The current quadratures and invariance criterion are retained, and the short run does not qualify the scheme for shocks.

Future positivity work needs a separate guarantee for reconstructed states at **all** the face and pressure-source points before any thermodynamic call, plus stage-wise checks and an update strategy for admissible cell means. A contraction requires an anchor that is admissible at every control point. In parity mode the conservative anchor of radial momentum varies with radius, so admissibility of the cell mean alone does not establish that property. The tests show why component limiting, robust retry handling, and a consistent pressure-source discretization are separate obligations.

## Reproduction and validation

The following example assumes the configured pinned GCC Release build with the optional verification targets enabled. The last Sod command reports its failed invariance guard and exits nonzero. Its output remains available for diagnosis.

```bash
build=.quality-tools/build/gcc-release
.quality-tools/cmake-4.5.1/bin/cmake --build "$build" --parallel 6 \
  --target cfd_axisymmetric_euler_mms cfd_axisymmetric_euler_sod \
           cfd_reconstruction_limiter_tests cfd_axisymmetric_euler_limiter_tests
pilot=$build/cfd_axisymmetric_euler_mms
mkdir -p output/verification
out=$(mktemp -d output/verification/euler-nishikawa-r3-recheck.XXXXXXXX)

for case in 'annulus quad 4 ssprk2' 'axis quad 4 ssprk2-axis' 'axis tri 8 ssprk2-axis'; do
  read -r domain topology factor mode <<< "$case"
  timeout --kill-after=.25s 8s "$pilot" "$domain" 16 "$topology" 8 "$factor" "$mode" \
    --limiter nishikawa-r3 --limiter-bounds face > "$out/evolved-$domain-$topology-8-16.csv"
  timeout --kill-after=.25s 19s "$pilot" "$domain" 32 "$topology" 32 "$factor" "$mode" \
    --limiter nishikawa-r3 --limiter-bounds face > "$out/evolved-$domain-$topology-32.csv"
done
timeout --kill-after=.25s 42s "$pilot" axis 64 quad 64 4 ssprk2-axis \
  --limiter nishikawa-r3 --limiter-bounds face > "$out/evolved-axis-quad-64.csv"

for case in 'annulus quad' 'axis quad' 'axis tri' 'axis tri-reversed' 'axis hybrid'; do
  read -r domain topology <<< "$case"
  timeout --kill-after=.25s 4s "$pilot" "$domain" 32 "$topology" 8 8 limiter-frozen \
    --limiter nishikawa-r3 --limiter-bounds face > "$out/frozen-$domain-$topology.csv"
done
timeout --kill-after=.25s 4s "$pilot" axis 16 tri 16 8 limiter-frozen \
  --limiter nishikawa-r3 --limiter-bounds face --limiter-k 0 > "$out/strict-axis-tri-16.csv"
timeout --kill-after=.25s 8s "$pilot" axis 32 tri 32 8 corner-history \
  --limiter nishikawa-r3 --limiter-bounds face > "$out/corner-tri-32.csv"

source tools/quality-versions.sh
quality_python_paths
a=output/verification/euler-axis-parity.J8Kbe77N
b=output/verification/euler-ssprk2.ICy0vlzt
c=output/verification/euler-axis-corner.nwt4eE0E
timeout --kill-after=.25s 7s "$cad_dir/python" -B verification/compressible/analyze_axisymmetric_euler_limiter.py "$out" \
  --archives "$a"/tube-{8-16,32,64}.csv "$b"/mms-{8-16,32}.csv "$c"/tri-corrected-mms.csv

timeout --kill-after=.25s 7s "$build/cfd_axisymmetric_euler_sod" \
  "$out/sod" parity ssprk2 short --limiter nishikawa-r3 --limiter-bounds face
```

The optional switches are `--limiter-bounds face|wls|vertex`, `--limiter-k`, `--limiter-length`, `--limiter-density` and `--limiter-speed`. Place limiter switches after the positional arguments. Use `--limiter none` for the same unlimited results as the selected reconstruction and integrator without the switch.

The finest-step runs at \(N=32\) took 2.82 s on annulus QUAD, 2.65 s on tube QUAD and 6.27 s on tube TRI, with 0.264, 0.346 and 1.047 s respectively spent limiting. Gradient calculation itself took 0.011, 0.015 and 0.052 s. Per-run initialization after reference preparation was 0.00049, 0.00089 and 0.00157 s. The finest \(N=64\) tube QUAD run used 15.18 s for the advance, with 2.76 s in limiting. The complete \(N=64\) triplet took 26.75 s. These stopwatch portions are inclusive where appropriate; assembly includes limiting, reconstruction and flux computations. The archive's `prepare`, `run`, `rk_cost` and `limiter_cost` rows separate the timed operations.

The numerical, scientific and targeted validation budget recorded **66.58 s** of cumulative process elapsed time, including the guarded Sod trials and postprocessing. Clang-tidy used **48.89 s** in its separate elapsed budget and passed on 40 affected translation units including transitive callers and pilots. The existing advisory and blocking policies were retained. All seven targeted tests passed under GCC Release and under pinned Clang ASan/UBSan, and the sanitized frozen TRI pilot passed. The full formatting and Python syntax checks passed. The historical QUAD annulus and tube sentinels in explicit `None` agree byte-for-byte in the archived numerical records. No full CTest suite, F4, or general benchmark was run.
