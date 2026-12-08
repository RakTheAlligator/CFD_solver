# Experimental reconstructed steady axisymmetric Euler

The production default is still constant reconstruction with Rusanov.
The local steady solve can also use unrestricted conservative linear or
polynomial-parity reconstruction. For either reconstructed mode, select
the existing Nishikawa R3 limiter and its bounds independently from
conservative positivity contraction. The stationary solver accepts only
Rusanov without fallback. Stationary HLLC, the specialized spatial
diagnostic modes, and limiter or contraction with constant reconstruction
are rejected explicitly. The continuation contract supports exact restart
and separate initialization from version 2 checkpoints. See the
[checkpoint guide](EulerContinuationCheckpoint.md). The later study
reports converged TRI and hybrid results and a CPU baseline. See the
[stationary performance study](AxisymmetricEulerSteadyPerformance.md).

## Residual and local Jacobi update

Let \(S_C\) be an externally supplied integrated conservative rate and
\(G_C=2\pi\int_C p(U^{\mathrm{rec}})\,dx\,dr\) the geometric radial
momentum source discretized with the shared quadrature.
For each cell \(C\), the scheme solves the root of
\[
 R_C(U)=-\sum_{f\subset\partial C}\sigma_{Cf}
                  \sum_q w_{f,q}\widehat F_{f,q}(U)
                  +G_C\,e_{m_r}+S_C,\qquad
 \sigma_{Cf}=+1\text{ for the owner}.
\]
The face weight \(w_{f,q}\) includes the revolved area, and the zero-area
axis faces are skipped. The geometric source quadrature uses the planar
measure with \(2\pi\), while \(S_C\) is already integrated over physical
volume and requires no further geometry scaling. Each interior flux
integral is shared and enters its two cells with opposite signs.

The integrated residual has units of mass, axial and radial momentum,
and energy per second. The volume-normalized rate is \(R_C/V_C\).
The unchanged explicit local update is
\[
 W_C=\sum_{f,q} w_{f,q}\lambda_{f,q},\qquad
 \Delta\tau_C=\frac{\mathrm{CFL}\,V_C}{W_C},\qquad
 U_C^{k+1}=U_C^{k}+\alpha\frac{\Delta\tau_C}{V_C}R_C(U^k).
\]
Here \(\lambda_{f,q}\) comes from the actual reconstructed flux or
boundary closure. The constant path keeps one evaluation per face.
The shared spatial operator owns reconstruction, flux and source
quadratures, the limiter, the contraction and boundary evaluations.
The steady solver owns the pseudo-step and monitoring policy.
All Jacobi updates read the same accepted field. The global reduction
\(\alpha=1,1/2,\ldots\) preserves the relative local steps for all cells.
The diagonal pseudo-time scaling changes the iteration path. In exact
arithmetic with positive steps, it leaves the discrete roots unchanged.

Summing the integrated residuals gives \(G\,e_{m_r}+S-F_{\partial\Omega}\).
The steady balance reported for each equation is the absolute value of
this rate divided by \(Q_{\mathrm{ref}}U_{\mathrm{ref}}L_{\mathrm{ref}}^2\).
A Jacobi update with unequal local steps gives a differently weighted
sum of residuals. The resulting change of global inventory has no
physical-time conservation interpretation.

## Admissibility and convergence contracts

The initial means and every candidate mean pass the existing gas EOS.
The historical constant configuration still checks each nonzero-area
boundary on the candidate before accepting it. In reconstructed mode,
a separate persistent assembly buffer verifies the candidate's flux
points, source points and boundary closures. A successful candidate
assembly becomes the accepted residual and spectral sums. A later
observation can use that assembly without another sweep. Failed trial
work cannot replace the accepted field or its assembly. Only typed
trial reconstruction admissibility, contraction-reference and boundary
compatibility failures use global backtracking, alongside failures of
candidate means. Invalid reconstruction or closure of the current
accepted state stops before attempting a pseudo-step. Unexpected
assembly arithmetic failures also stop, with their own diagnostic.
Sources and regional labels are copied once. The reconstructed
workspace and both assembly buffers are reused without per-iteration
field allocation on the successful path.

Source terms and reconstruction constrain admissibility independently
of these face speeds. The local CFL is a proposal, without a universal
positivity guarantee. The contraction counters sum advancing evaluations
used in accepted Jacobi updates; they exclude rejected trials and
observation-only assembly. Monitoring still applies the existing
dimensionless absolute bounds on global/region \(L_1\) and on the maximum
cell residual for each equation. It requires the initial-maximum
relative reduction when applicable, small global and maximum cell
field changes, stable boundary flow, and all four stationary balances.
Consecutive observations must pass. Monitor history names the exact
accepted iteration from which its residuals and fluxes were built.
The existing stagnation windows, iteration limit, wall limit and
divergence test remain in force. Numerical failure additionally reports
candidate mean, reconstruction, boundary, or arithmetic. A small
effective update cannot substitute for a residual observation.

## Independent steady MMS

The experiment reuses the stationary four-component polynomial field,
its independent analytical divergence source and exact conservative
cell averages from the [axisymmetric MMS](AxisymmetricEulerManufactured.md).
The annulus covers \(r\in[1/4,1]\), while the tube covers \(r\in[0,1]\).
The axial extent is \([0,1]\). The same native characteristic farfield
is retained, with its prescribed data sampled at the revolved face
centroid and the owner trace evaluated by the solver at its quadrature
points. The outer wall is slip, and the tube axis has zero area.
The analytical data lie in the subsonic range at the open boundaries.
The finite-face trace and boundary approximation can still affect the
stationary error. The source is formed from the continuous equations;
it is independent of the discrete flux and does not cancel its defect.

N denotes the number of axial divisions. The annulus uses \(3N/4\)
radial divisions and the tube uses \(N\). The default qualification
variants use linear reconstruction on the annulus and parity on the
tube, with contraction enabled and slope limiting disabled. In runs
marked perturbed, use \(s=\sin(\pi x_C)\) at the meridional center to
multiply \(\bar\rho_C\) by \(1+0.01s\cos(\pi r_C)\), add
\(0.01s(1-r_C^2)\) to \(\bar m_{x,C}\), add
\(0.008sr_C(1-r_C^2)\) to \(\bar m_{r,C}\), and multiply
\((\overline{\rho E})_C\) by \(1+0.007s\). The source is unchanged.
The initial means are admissible and independent of the discrete
steady solution.

Reference density, length and speed are one in the fixture units.
The nominal absolute tolerance is \(2\,10^{-6}\) for the residual,
field and flow changes and balances. The existing relative target
\(10^{-2}\) and three consecutive observations are retained, with
observations every 25 iterations. Tight checks use \(2\,10^{-8}\)
or \(10^{-7}\), depending on the case. The reducer computes the
physical-volume \(L_1,L_2,L_\infty\) of each conservative error
and of the difference from a separately converged, tighter
configuration at the same resolution. Orders are reported only
where both levels pass the 10% iterative-to-spatial error check.
This difference is an empirical estimate, without a bound from an
inverse of the discrete operator. A matched comparison of final
fields also tests sensitivity to the start and the CFL.

The regions include all cells, a fixed interior at least \(1/8\) from
each meridional side, cells touching nonzero-area boundaries, the
first radial ring, and fixed \(1/8\) corner patches. The CSV archives
also locate each equation's signed maximum error. Independent
balance verification sums the actual accepted-state face and geometric
source integrals and compares them with the analytic manufactured
source and the sum of cell residuals for all four equations.
The largest closure error in the recorded matrix is
\(8.88\,10^{-16}\) in fixture units.

### Observed spatial accuracy

Global \(L_2\) errors on the tightly converged QUAD states are:

| Grid and reconstruction | \(\rho\) | \(m_x\) | \(m_r\) | \(\rho E\) |
| --- | ---: | ---: | ---: | ---: |
| Annulus N=8 linear | 2.367e-3 | 1.584e-3 | 1.521e-3 | 7.891e-3 |
| Annulus N=16 linear | 4.788e-4 | 3.766e-4 | 3.990e-4 | 1.669e-3 |
| Annulus N=32 linear | 8.675e-5 | 9.501e-5 | 9.549e-5 | 3.353e-4 |
| Tube N=8 parity | 2.221e-4 | 2.535e-4 | 2.058e-4 | 7.630e-4 |
| Tube N=16 parity | 4.204e-5 | 7.491e-5 | 5.980e-5 | 1.883e-4 |

The largest global iterative-to-spatial norm ratio across the paired
checks is 0.042%. The largest ratio across the reported regions is
about 0.15%. On the annulus from N=16 to 32, the four global
\(L_2\) slopes are 2.46, 1.99, 2.06, and 2.32. The corresponding
\(L_\infty\) slopes are 1.94, 1.54, 1.94, and 1.73. Across the
fixed interior the \(L_\infty\) slopes range from 2.12 to 2.61.
The finest annulus energy maximum lies at \((x,r)=(0.891,0.984)\).
The resolved smooth global errors support spatial order two for
the annular configuration over these levels, with lower peak-norm
slopes near some boundaries. Constant Rusanov energy \(L_2\) at
N=8 and 16 is 0.04763 and 0.02609.

From N=8 to 16 the QUAD tube gives global \(L_2\) slopes 2.40,
1.76, 1.78 and 2.02. On the first axis ring, \(m_r\) \(L_2\)
decreases from \(2.41\,10^{-5}\) to \(3.09\,10^{-6}\);
on the corner patches it decreases from \(1.64\,10^{-4}\)
to \(8.23\,10^{-5}\). Two levels give preliminary slopes;
asymptotic tube order and second order in its corner peaks remain
open. TRI at N=8 converges from both initial fields with parity
and the existing axis–boundary stencil. Its first-ring \(m_r\)
\(L_2\) is \(4.29\,10^{-5}\), and its global \(m_r\) \(L_\infty\)
maximum is \(1.04\,10^{-3}\) at \((0.917,0.833)\), outside the
first axis ring. In the exact-start TRI replay, the maximum
\(m_r\) error in the first-ring axis–boundary corners reaches
\(2.46\,10^{-4}\) at iteration 125, then finishes at
\(1.14\,10^{-4}\) after 3550 iterations. The observed history
shows a transient overshoot followed by convergence. This is a
fixed-resolution check.
[Existing axis corner investigation](AxisymmetricEulerAxisCorner.md)

### CFL, R3 and cost

At N=8 with exact initial means and the nominal tolerance, the annulus
uses 1100 iterations at CFL 0.25 and 600 at 0.50. The tube with
parity uses 1375 at 0.50 and 1450 at 0.75. Its independently
perturbed CFL 0.25 run converges in 2425. The paired field comparisons
are included in the iterative-error test. Increasing the CFL did
not uniformly reduce the iterations, even on the coarse tube.

On the N=16 tube at CFL 0.75, the tight run stopped by its 21 s
wall limit after 11240 accepted iterations. Near the end the
maximum energy residual continues oscillating between roughly
\(4\,10^{-5}\) and \(7\,10^{-5}\), with \(\alpha=1\) and no rejections
or contractions. At CFL 0.50 the same tube qualifies at the tighter
\(10^{-7}\) threshold with a residual below \(6.68\,10^{-8}\).
The data show a sensitivity of residual convergence to the pseudo-step,
without isolating a single mode or a characteristic boundary cause.
The wall-limited result is excluded from all spatial-order estimates.

R3 at N=8 on the QUAD tube with CFL 0.50 and the nominal tolerance
converges in 1150 iterations, versus 1375 without R3 with the same
start and tolerance. The resulting energy \(L_2\) increases
from \(7.63\,10^{-4}\) to \(2.23\,10^{-2}\). In this case reducing
the iterative residual faster gives a much less accurate
discrete root. Contraction does not activate in the MMS matrix,
and all observed runs use full steps with positive accepted means.
The independent test forces a non-admissible source trace to confirm
successful contraction and the accounting of the advancing evaluation.
The known R3 boundary loss remains outside this implementation.
[Earlier R3 and flux–source qualification](EulerPressureQuadratureAndR3Frontiers.md)

At the tighter thresholds, annulus N=32 takes 12.33 s
(2525 iterations) and tube N=16 takes 14.95 s (7975 iterations)
in the recorded GCC Release runs. Assumed speedups from a different
CFL or from higher-order integration in pseudo-time would require
new experiments. In the annulus N=32 measurement, total spatial
assembly is 12.08 s, including 9.51 s for boundary fluxes, 0.052 s
for gradient preparation and 0.259 s for positivity. The update
is 0.237 s outside assembly, and setup is 0.024 s. The N=8
R3 tube run spends 0.054 s of its approximately 1.01 s of
assembly in limiting. The timings are scope measurements and not
repeat-averaged benchmarks.

The explicit local method is suitable for the currently qualified smooth
stationary cases. Larger tubes and longer residual tails motivate
measuring slow modes before choosing an acceleration method. The
wall-limited high-CFL run establishes a restriction on that setting,
not a demonstrated need for an implicit method. A bigger QUAD tube
and a TRI refinement study remain to qualify; the current budget
was used for converged comparisons, error separation and validation.
There is no stationary shock or nozzle qualification of the
reconstructed scheme in this study.

## Reproduction and validation

Use the pinned Release tools with verification enabled. The optional
stationary settings also work in the existing tube/nozzle steady driver
with the same reconstruction, limiter and positivity switches.

~~~bash
b=.quality-tools/build/gcc-release
.quality-tools/cmake-4.5.1/bin/cmake --build "$b" --parallel 4 \
  --target cfd_axisymmetric_euler_steady cfd_axisymmetric_euler_mms
out=$(mktemp -d output/verification/euler-steady-recheck.XXXXXXXX)
timeout --kill-after=.25s 18s "$b/cfd_axisymmetric_euler_mms" \
  steady annulus 32 quad linear .5 1e-7 28000 16 exact --positivity contraction \
  > "$out/annulus-32.csv"
timeout --kill-after=.25s 22s "$b/cfd_axisymmetric_euler_mms" \
  steady axis 16 quad parity .5 1e-7 28000 20 exact --positivity contraction \
  > "$out/tube-16.csv"
timeout --kill-after=.25s 9s "$b/cfd_axisymmetric_euler_mms" \
  steady axis 8 tri parity .5 1e-7 25000 7 exact --positivity contraction \
  > "$out/tri-8.csv"
~~~

The pilot prints CONVERGED, MAX_ITERATIONS, WALL_LIMIT, STAGNATED,
DIVERGED or NUMERICAL_FAILURE. The current stationary MMS command
returns 0 for convergence, 3 for a completed diagnostic with an
incomplete solve, 2 for a numerical failure, and 1 for an invalid
invocation or failed verification. Earlier evidence used the printed
status before the explicit incomplete exit code was introduced.

Local evidence is stored under
<code>output/verification/euler-steady-order2.nhYvAFAa</code>.
It includes the per-run sources and conservative balance ledger,
residual histories, final means and norms, pair and slope reductions,
a two-panel figure, times, and bounded replay commands.
The full experiment matrix can be replayed by copying
<code>matrix.sh</code>, <code>run-budgeted.sh</code>, <code>reduce.py</code>
and <code>plot.py</code> to a fresh evidence directory and running
<code>bash matrix.sh</code> by path from the repository root.

The Release build covers the changed steady solver, both steady pilots,
and the shared transient verification pilots. Six targeted Release CTest
entries passed, including the legacy steady history, checkpoint, and shared
spatial checks. The final reconstructed tests also passed with Clang
23.1.7 ASan/UBSan, along with a converged annulus MMS and bounded smoke
checks of the MMS iteration-limit and axis-corner output. The bounded
smoke cases reached their requested iteration limit. Pinned formatting
and Python syntax checks passed repository-wide. Clang-tidy cleared
the blocking policy on 37 affected translation units and the final two
edited translation units. Advisory diagnostics are retained in the logs.
The first final MMS-only analysis attempt hit its 30 s external guard;
the isolated retry passed at 33.33 s. The cumulative guarded numerical
and test time was 106.46 s. Targeted analysis used 116.57 s elapsed,
including the terminated attempt. The historical numerical archives
and the checkpoint encoding were preserved.
