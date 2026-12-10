# Stationary QUAD convergence and experimental residual smoothing

This study continues the stationary axisymmetric tube MMS with `23a7dfc`,
Rusanov, AxisParity, no slope limiter, conservative positivity contraction
and local Forward Euler/Jacobi at CFL 0.50. It uses the original
integrated manufactured sources and raw convergence monitor.
See the [preceding stationary study](AxisymmetricEulerSteadyConvergence.md),
[stationary formulation](AxisymmetricEulerSteadyReconstruction.md) and
[Farfield implementation](EulerFarfieldPressureSearch.md).

## Nominal reference

The QUAD N=32 nominal campaign converged at **26,825 accepted iterations**
with \(2\times10^{-6}\) tolerance and the unchanged monitor. The two
new invocations continued the archived v2 checkpoint at 13,450 exactly.
They retained the original initial residuals, observation cadence,
confirmation and stagnation state. The first new invocation was
paused and the second is terminal.

| End iteration | State | Segment steps | Segment loop (s) | Assemblies |
| ---: | --- | ---: | ---: | ---: |
| 18,850 | PAUSED | 5,400 | 12.038 | 5,401 |
| 26,825 | CONVERGED | 7,975 | 17.746 | 7,976 |

The resumed work took 29.784 s of solver loop (2.23 ms per accepted step).
The trajectory from the analytical initial condition accounts for
100.304 s of measured loop time and 26,830 assemblies across five
invocations in two sessions. This sum records the actual cost of this
segmented trajectory, which includes one instrumented historical
segment. No extrapolation from these two sessions to uninterrupted
wall time is made. Read and write each took 7.6–8.8 ms in the new
segments, and the rejected initial wall-limited attempt from the
previous study is separate.

| Equation | Final global L1 residual | Final maximum cell residual | Global L1 / L2 / Linf MMS error |
| --- | ---: | ---: | --- |
| Mass | 9.16e-8 | 4.59e-7 | 8.005e-6 / 1.007e-5 / 3.221e-5 |
| Axial momentum | 1.96e-8 | 6.75e-8 | 1.799e-5 / 2.034e-5 / 5.199e-5 |
| Radial momentum | 1.14e-7 | 4.05e-7 | 1.141e-5 / 1.477e-5 / 5.526e-5 |
| Energy | 3.22e-7 | 1.59e-6 | 3.104e-5 / 4.391e-5 / 1.926e-4 |

The largest converged ledger closure defect is 3.95e-16 and the
largest absolute stationary net rate is 4.27e-8 in the fixture units.
There were no rejections or positivity repairs. The new segments
had minimum density 1.00189771 and minimum pressure 1.00252924.
The original 5,500-step and 13,450-step checkpoint hashes are preserved.
The tight campaign and TRI/hybrid refinements were deferred, so the
converged nominal errors alone supply no new spatial order or
nominal-to-tight iterative error estimate.

## Reconciling the two timing references

Three serial 500-step segments use the bit-identical Release benchmark
executable and the same options. The analytical start and the snapshots
at 13,450 and 18,850 reuse the same mesh and physical boundaries.
The compiled flags are GCC 15.2, C++20, `-O3 -DNDEBUG`. The workstation
uses the Lenovo i7-13650HX profile, ordinary scheduling and the
observed powersave governor. Neither affinity nor power settings were
changed. The clocks-off, clocks-on and instrumented outputs are
byte-identical for each starting state.

| Start | Loop off / on (ms per step) | Assembly (ms) | Boundary calls (ms per step) | Farfield mixed | Accelerated / bisection passes per call |
| --- | --- | ---: | ---: | ---: | --- |
| Analytical | 2.243 / 2.253 | 2.122 | 0.726 | 99.13% | 8.35 / 7.14 |
| 13,450 | 2.230 / 2.241 | 2.110 | 0.713 | 99.22% | 8.19 / 6.90 |
| 18,850 | 2.242 / 2.235 | 2.105 | 0.712 | 99.22% | 8.18 / 6.90 |

The disposable Farfield tally includes the internal stopping checks
for each search phase. There were 64,128 calls per segment. The actual
Newton proposals used averaged 4.20 at the start and 4.12 later
per call. Wave evaluations fell from 40.05 to 39.22 per call and
instrumented root time from 4.53 to 4.42 microseconds per call.
The number of mixed solves falling back to bisection fell from
13,428 to 13,026 per segment. The two-shock count fell from 69 to zero.
The rest were two-rarefaction calls. Changes in the states and Farfield
work are small and do not account for a 2.3-fold slowdown.

Assembly and candidate controls dominate the measured current
loop. The residual time outside assembly and the candidate update,
including observation and loop overhead, is about 0.003 ms/step.
The paired internal clocks change the measured loop by at most
0.012 ms/step. Setup, checkpoint I/O and terminal diagnostics are
outside the loop. The current short and long timings reproduce
the approximate 2.246 ms/step historical benchmark and do not
reproduce the previous 5.243 ms/step long-session result.
The slow session lacks matched clock-frequency, scheduling and
contention records, so the specific cause remains unidentified.

## Formulation and mathematical checks

Classical implicit residual averaging is a way to increase the stable
Courant number of explicit methods. Turkel and Van Leer study it
with upwind flux-vector splitting, multistage Runge–Kutta and
local stepping. Their result does not imply a gain for the same
CFL or spatial operator here. The unstructured cut-cell method of
Kleb, Fidkowski and Martins uses a face-neighbor Laplacian and a
small number of Jacobi passes. Its reported speed comparison also
changes the CFL and applies to their viscous case. The prototype
below takes the graph construction, with separate physical-volume
weights for the axisymmetric setting. [Turkel and Van Leer, NASA-CR-172415](https://ntrs.nasa.gov/citations/19840023923),
[Kleb, Fidkowski and Martins, §V.B, equations 14–15](https://websites.umich.edu/~kfid/MYPUBS/Kleb_Fidkowski_Martins_2023.pdf#page=15)

Let \(R_i\) be the actual integrated rate, \(V_i\) the volume of
revolution and \(r_i=R_i/V_i\). For each internal face, use the
symmetric conductance \(w_{ij}=2V_iV_j/(V_i+V_j)\).
Write \(M=\operatorname{diag}(V)\), \(W_{ij}=w_{ij}\), and
\(K=\operatorname{diag}(W\mathbf1)-W\). Solve approximately
\[
  (M+\epsilon K)s=Mr,\qquad
  U_i^{k+1}=U_i^k+\alpha\Delta\tau_i\,s_i .
\]
The graph operator \(M^{-1}K\) and \(\epsilon\) are dimensionless.
Both \(M\) and \(K\) carry volume units, and \(s\) has units of a
conservative variable per second. The weights divided by \(V_i\)
are bounded by two. This avoids an unbounded coefficient from an
order-one neighbor volume when \(V_i\) is small near the axis.
There are no graph edges across a wall, an axis face or a Farfield
face. The graph is still a topological smoother and has no claim
to geometric diffusion consistency on very anisotropic meshes.

Smoothing \(R\) directly with a symmetric unweighted graph would
preserve the unweighted sum of integrated residuals, but would
treat equal integrated rates as uniform even when \(R_i/V_i\)
varies. Smoothing the increment would put the local time steps
inside the filter. That order is different on meshes with
varying volumes or spectral sums. The chosen order leaves the
existing local time steps outside. The exact filter preserves
\(\sum_i V_i s_i=\sum_i R_i\). Even this property does not imply
a globally conservative pseudo-increment when \(\Delta\tau_i\)
varies. The actual physical balance is computed from the unchanged
fluxes and sources.

For positive \(V_i\), \(M+\epsilon K\) is SPD for \(\epsilon\ge0\).
Indeed \(x^\top K x=\sum_{\{i,j\}}w_{ij}(x_i-x_j)^2\).
The exact filter fixes constants, sends zero to zero and has
no nonzero vector in its kernel. The Jacobi approximation starts
with \(s^{(0)}=r\). Set
\(D=\operatorname{diag}(V_i+\epsilon\sum_j w_{ij})\),
\(J=D^{-1}\epsilon W\) and \(B=D^{-1}M\).
Each sweep is \(s^{(m+1)}=Br+Js^{(m)}\). Its coefficients form
a convex combination with the input since \(B\mathbf1+J\mathbf1=\mathbf1\).
Thus any finite sweep preserves constants and zero and introduces
no new component-wise extrema in the filtered direction.

For the tested even sweep counts, injectivity also holds for the
finite linear map in exact arithmetic. \(J\) is self-adjoint in
the \(D\) inner product and its eigenvalues lie in \((-1,1)\)
by strict row contraction. If \(H_m=\sum_{\ell=0}^{m-1}J^\ell\),
then \(H_m\) is positive definite in that product, as is \(B\).
The map is \(H_m(H_m^{-1}J^m+B)\). The second factor is positive
definite for even \(m\) because \(H_m^{-1}J^m\) is positive
semidefinite. This establishes preservation of the zeros for
this prototype with positive pseudo-steps and positive backtracking
factor. It does not imply exact preservation of the integrated sum
after finite sweeps. The localized test on volumes (1, 2, 4)
gives an integrated sum of 31/30 after two passes, from input
sum one. Floating-point exact convergence remains bounded by rounding.

With \(\epsilon=0.5\) on the periodic eight-cell graph, mode 1
retains 0.802 of its residual amplitude after two sweeps and the
alternating mode retains 0.500. Four sweeps give 0.777 and 0.375.
For a commuting scalar example with a negative spatial eigenvalue
\(-\lambda\) and filter gain \(\sigma\), the Forward Euler error
factor is \(1-\Delta\tau\lambda\sigma\). If the unfiltered
\(\Delta\tau\lambda=1\), smoothing to \(\sigma=0.5\) changes that
factor from zero to 0.5 and slows damping. If
\(\Delta\tau\lambda=3\), the same filter changes the unstable
factor \(-2\) into \(-0.5\). No commuting-mode assumption is made
for the actual axisymmetric Euler Jacobian with local steps and
Farfield boundaries.

The elementary executable verified zero coefficient as bit-identical,
the zero and uniform rates, a localized residual, two unequal-volume
cells against explicit fractions, and the graph modes against the
closed-form factors. It used real TRI, QUAD and hybrid axisymmetric
meshes with up to 21-fold volume variation. The graph connectivity,
weights and four component work arrays are set up once. The
sweeps are sequential over cells and use no allocation.

## Controlled CFD observations at CFL 0.50

The experimental pilot is built from an isolated copy of `23a7dfc`.
Only the candidate direction is changed. The accepted state and
Jacobi acceptance logic still use all EOS and reconstruction point
checks. The monitor observes the original assembled residual,
with its existing reduction and stagnation rules. The separately
logged raw direction, filtered direction and actual conservative
increment refer to the step just taken, while the monitor refers to
the new accepted state. The end-of-segment ledger comes from a fresh
traced spatial assembly. A 100-step coefficient-zero sentinel agrees
exactly with the historical update for the fields, raw residual
history and reported MMS errors.

The three 2,400-step treatments use a copy of the field at 13,450
and a fresh, identical monitor. A second pair uses a copy of the
18,850 field and runs for 3,000 steps. All are experiments with
explicit initialization. The pilot refuses to publish a checkpoint
or label an IRS run as exact continuation. Its configuration cannot
be represented by the present v2 scheme identity.

| Seed / treatment | Loop (s) | IRS kernel (µs/step) | Final raw energy max | Final raw energy L1 | Late 500-step median energy max |
| --- | ---: | ---: | ---: | ---: | ---: |
| 13,450 / no IRS | 5.316 | — | 2.50e-5 | 2.39e-6 | 2.35e-5 |
| 13,450 / 0.25, 2 passes | 5.348 | 13.7 | 1.69e-5 | 1.58e-6 | 2.26e-5 |
| 13,450 / 0.50, 4 passes | 5.359 | 20.1 | 1.01e-5 | 1.26e-6 | 7.24e-6 |
| 18,850 / no IRS | 6.647 | — | 1.30e-5 | 6.61e-7 | 7.88e-6 |
| 18,850 / 0.50, 4 passes | 6.707 | 21.1 | 2.06e-6 | 3.67e-7 | 2.92e-6 |

The main sequence was repeated in reverse order. Raw diagnostics and
fields matched exactly between repetitions of a treatment. The loop
overhead for the stronger IRS is 0.82% and 0.91% on the measured
pairs. All cases assembled once initially and once per accepted step.
No candidate rejections or positivity contractions were observed.
Final raw ledger defects stay below 7.1e-16 and the maximum absolute
net rate stays below 1.18e-7 in fixture units. The small finite-sweep
conservation defect of the artificial direction did not change
the definition or method of evaluating that ledger.

A fit to 250-step median bins gives the global raw energy reduction
rates of 0.039 / 0.060 / 0.103 decades per second on the first
seed, and 0.035 / 0.095 on the second. The fraction of observations
where that global residual increases falls from 54% to 43% and from
57% to 47% in the stronger treatment. The maximum remains more
oscillatory, so terminal values alone are insufficient. The late
500-step medians show improvement on both seeds and the whole raw
history is archived. These windows show damping of
oscillations and faster measured residual reduction at CFL 0.50 on
these states. They do not demonstrate a higher stable CFL or a
time-to-convergence gain. Varying coefficient and sweep count
together also leaves their individual effects unresolved.

## Decision, reproduction and validation

Retain the prototype in verification evidence only. The next
comparison should run both methods to the same complete raw
convergence criteria from one reproducible seed and inspect the
paired tolerances and final solution. A later higher-CFL experiment
should use the four independent treatments at both CFL levels
with and without IRS. Timing to comparable precision, including
smoothing and any rejected assemblies, is the adoption criterion.
The production solver, case catalogue and checkpoint format remain
unchanged.

The archive `output/verification/euler-steady-irs.fnp7KKjT/`
holds the active and final nominal checkpoints, complete history,
CSV summaries and plots, experimental source generator, replay
commands and validation logs. The archived `pilot-reference`
is the stock binary used for the nominal segments. For example,
the experimental treatment can be replayed as follows from the
repository root.

```bash
ref=output/verification/euler-steady-irs.fnp7KKjT
timeout --kill-after=.5s 12s env CFD_IRS_STEPS=2400 CFD_IRS_COEFFICIENT=.5 CFD_IRS_SWEEPS=4 \
  "$ref/pilot-irs" steady axis 32 quad parity .5 2e-6 60000 40 exact \
  --positivity contraction --timings off --initialize-from "$ref/comparison-seed.chk"
```

The elementary and short active-IRS tests passed with Clang
ASan/UBSan. Three Release CTest suites, exhaustive pinned formatting
in the isolated tree and clang-tidy on both changed experimental
translation units passed. No system configuration changed. The
previous broad validation applies to the untouched maintained
production source. No F4, general benchmark, tight campaign,
higher-CFL experiment or new refinement was run.
