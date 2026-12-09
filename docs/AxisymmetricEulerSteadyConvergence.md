# Stationary Euler convergence with the safeguarded Farfield solver

This study uses `23a7dfc` and the existing stationary QUAD axisymmetric
tube MMS. The analytical cell averages, integrated forcing and monitors
come from the earlier qualification. The configuration is Rusanov,
AxisParity, no slope limiter, conservative positivity contraction,
local Forward Euler/Jacobi and CFL 0.50. Starting from the analytical
averages gives the same initial conditions as the historical campaign.
The current Farfield is the safeguarded Newton implementation.
See the [MMS model](AxisymmetricEulerManufactured.md), [stationary method](AxisymmetricEulerSteadyReconstruction.md)
and [Farfield reference](EulerFarfieldPressureSearch.md).

## QUAD N=32 outcome

**The nominal solution is paused at 13,450 accepted steps.** The active
checkpoint is `quad32/nominal-2c.chk` in the local archive
`output/verification/euler-steady-newton.CgJFyXGA/`. The standalone
convergence monitor has neither converged nor reported stagnation.
The tight \(10^{-7}\) campaign was not started. A tight monitor
cannot be made by changing the tolerance in an exact restart.
Maintaining an independent history avoids replacing the original
residual references. See the [v2 contract](EulerContinuationCheckpoint.md#exact-continuation).

The first launch reached its internal 40 s wall limit at 8,640 steps.
The prior fixed-sequence rate of about 2.25 ms/step underestimated the
measured long-run cost. That terminal checkpoint is preserved and
cannot resume exact advancement. A fresh launch from the same
analytical state was split into controlled pauses at 4,250, 9,250
and 13,450. The eight residual columns agree exactly at all
346 overlapping scheduled observations with the terminal run.
All continuation segments use the new Farfield and the same numerical
configuration. The 5,500-step historical checkpoint belongs to the old
Farfield trajectory and was never used to initialize or continue
these runs.

| Run or segment | Accepted lifetime steps | State | Loop wall (s) | Mean loop ms/step | Assemblies |
| --- | ---: | --- | ---: | ---: | ---: |
| Initial attempt | 8,640 | WALL_LIMIT | 40.00 | 4.63 | 8,641 |
| Fresh segment 1 | 4,250 | PAUSED | 22.75 | 5.35 | 4,251 |
| Exact continuation 2, instrumented | 9,250 | PAUSED | 26.06 | 5.21 | 5,001 |
| Exact continuation 3 | 13,450 | PAUSED | 21.71 | 5.17 | 4,201 |
| Resumable campaign total | 13,450 | PAUSED | 70.52 | 5.24 | 13,453 |

The assembly counts follow the verified candidate-assembly reuse.
The accepted initial residual is prepared once per invocation and the
zero-rejection trajectory assembles one candidate per step. The v2
restart reconstructs scratch storage, giving an extra assembly per
continuation. Independent maps are post-processing outside these counts.
The internally instrumented segment spent 24.58 s in assembly, or
4.92 ms per full assembly. Boundary calls account for 8.32 s within
assembly and the candidate update excluding its assembly for 1.45 s.
The other two segments used the noninstrumented production timing path.

For the three controlled runs, measured pilot setup was 0.092, 0.154
and 0.109 s, including the analytical reference and solver preparation.
Checkpoint write times were 16.0, 16.4 and 19.9 ms. Reads in the resumed
segments took 30.2 and 18.1 ms, already included in setup. The external
walls sum to 70.95 s for the resumable campaign and include output.
The cost to full convergence remains unmeasured.
The workstation profile is the Lenovo i7-13650HX with GCC 15.2 Release.
The observed governor was powersave, with ordinary scheduling and no
CPU affinity change. The earlier 500-step timing and the new long
segments have different workload duration and actual host conditions.
These measurements do not identify the cause of the timing difference.
See the [earlier CPU protocol](AxisymmetricEulerSteadyPerformance.md).

## Residual trajectory

The local monitor observes every 25 iterations and requires three
consecutive passing checks and all its historical criteria. The
dimensionless volume-weighted global L1 is the sum of absolute
integrated residuals divided by total volume and multiplied by
reference time over field scale. Its cell maximum uses each cell's
physical volume separately. The MMS reference density, length and
speed are one. The final nominal observation is below.

| Equation | Initial L1 | L1 at 13,450 | Initial cell maximum | Cell maximum at 13,450 | Position of maximum (x, r) |
| --- | ---: | ---: | ---: | ---: | --- |
| Mass | 9.94e-5 | 8.07e-7 | 1.32e-3 | 1.54e-5 | (0.734375, 0.015625) |
| Axial momentum | 1.11e-4 | 1.72e-7 | 1.43e-3 | 5.56e-6 | (0.984375, 0.015625) |
| Radial momentum | 1.19e-4 | 9.03e-7 | 1.58e-3 | 9.88e-6 | (0.546875, 0.140625) |
| Energy | 5.26e-4 | 2.90e-6 | 7.06e-3 | 5.43e-5 | (0.734375, 0.015625) |

All four cell maxima remain above the nominal \(2\times10^{-6}\)
threshold and the normalized global energy residual is also above it.
The largest residual is roughly 27 times the nominal threshold at
the last observation. Residual maps from the observation-only
inspector reproduce both the monitored maxima and the global norms.
The density and energy peaks are coincident in the first ring in all
three sampled states, moving axially from \(x=0.36\) to \(0.83\) to
\(0.73\). The axial momentum peak stays at the outlet end of that ring.
The radial peak lies farther from the axis in these snapshots. This
localization does not identify a physical or spectral mode.

Fits use the median of each group of 250 iterations and ordinary least
squares on the base-10 logarithms. A contraction factor, iterations
per decade and wall cost are reported only for negative slope with
\(R^2\ge 0.6\). These are empirical measures of the window, not a
prediction of convergence. Cost per decade uses the mean measured
step costs in each segment.

| Equation | L1 steps/decade, 0–1,000 | 1,000–4,250 | 4,250–9,250 | 9,250–13,450 | Late log10 slope/step | Late contraction per step | Late s/decade |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Mass | 1,339 | 7,105 | 11,835 | 12,114 | −8.25e-5 | 0.999810 | 62.6 |
| Axial momentum | 853 | 5,220 | 10,622 | 11,816 | −8.46e-5 | 0.999805 | 61.1 |
| Radial momentum | 1,367 | 7,504 | 11,278 | 12,133 | −8.24e-5 | 0.999810 | 62.7 |
| Energy | 1,285 | 7,045 | 11,791 | 11,948 | −8.37e-5 | 0.999807 | 61.8 |

The late global fits have \(R^2=0.86\)–0.89. The cell-maximum fits
over the same interval have \(R^2=0.25\)–0.38, and 43–51% of successive
sampled maxima increase. Although the late median trend still decays,
the energy maximum rises from 4.06e-5 at 9,250 to 5.43e-5 at 13,450
and can be considerably larger in between. The slow, oscillatory
tail and local spikes distinguish it from the initial transient.
The observation window does not establish an asymptotic geometric
law or a strict plateau. The source data and figures are
`history.csv`, `decay.csv`, `residual-history.pdf`, `locations.csv`
and `residual-map.svg` in the archive.

There were no rejections or positivity repairs. The minimum accepted
density and pressure in the resumable campaign were 1.00188880 and
1.00251681. The minimum global backtracking scale and contraction
coefficient were both one. The final pseudo-step range was
\(2.58486\times10^{-3}\) to \(2.86772\times10^{-3}\) with median
\(2.71690\times10^{-3}\). These are the saved last accepted local
steps. The extrema are nearly unchanged across all three snapshots.
The source and boundary-flux ledger closes within 5.55e-16 at all
three paused observations. The signed final rates
\(F_{\partial\Omega}-S-G\) are
\((2.60e{-12},4.55e{-10},9.82e{-8},5.42e{-10})\) in the corresponding
fixture units. Ledger closure checks the assembly arithmetic.
A small signed balance alone does not demonstrate convergence of
local equations.

## Resolution and order evidence

All three histories below start from analytical cell averages and
use CFL 0.50 with the same observation cadence. The N=16 series uses
the prior Farfield and its tighter tolerance, and its wall times were
measured in a different session. No uniform Newton timing campaign
across resolutions is inferred. A reduction for all four equations
means each component is below its own initial residual by the
specified number of decades for three consecutive observations.
The entries list the confirming iteration, independently of the
other monitor criteria.

| History | Global L1 reduction, 1 / 2 / 3 decades | Maximum reduction, 1 / 2 / 3 decades | End state and loop wall |
| --- | --- | --- | --- |
| QUAD 8, current Farfield | 300 / 650 / 1,025 | 350 / 725 / 1,100 | Nominal convergence, 1,375 steps and 0.487 s |
| QUAD 16, prior Farfield | 825 / 2,525 / 4,425 | 650 / 2,350 / 4,375 | Tight convergence, 7,975 steps and 14.95 s |
| QUAD 32, current Farfield | 1,700 / 12,775 / — | 800 / 7,850 / — | Paused, 13,450 steps and 70.52 s |

The archived nominal N=16 converged in 7,350 iterations from a
perturbed start (13.74 s, prior Farfield). It provides context for
the iteration counts without being part of the exact-initialization
table. At N=8 the converged Newton state has pseudo-step median
0.0108663, and at N=16 the archived Newton fixed 500-step state has
median 0.0054353. The near-halving is consistent with the N=32
snapshot, with the three cases observed at different iterations.
At N=8 and 16 the sampled axial maximum is also at the outlet
end of the first ring. The location observations on different meshes
are from the current kernel and saved states, including the matching
N=16 fixed 500-step checkpoint.

The earlier matched N=8 and N=16 nominal/tight archives remain the
source of the qualified historical order. There is no new paired N=32
comparison against the 10% iterative-to-spatial gate, so no N=16→32
stationary slope or new homogeneous three-level order is reported.
The raw N=32 per-variable L1, L2, Linf and regional MMS discrepancies
are retained as paused-state diagnostics, including the fixed
interior, boundary, first ring and axis-corner patches. A mixed
iterative/spatial discrepancy at a pause must not be used as a spatial
error estimate. No TRI or hybrid refinement was started.

## Priorities for stationary acceleration

The slow global tail and oscillatory maxima warrant a test that
separates wider stability margins from actual acceleration. Start
with a **small comparison of residual smoothing at fixed CFL** on this
operator once the nominal baseline is complete. An invertible
smoothing operator on the correction can preserve the discrete
steady root. The monitor must use the original assembled residual,
with the existing balance and admissibility tests. Measure cost of
the smoothing sweeps, extra field storage, peak residual behavior,
and wall time to the same nominal and tight error levels. L1 decay
alone is insufficient. Residual smoothing, local steps and
multistage integration have prior CFD precedent, with different
operators and stability conditions. [Turkel and Van Leer, NASA-CR-172415](https://ntrs.nasa.gov/citations/19840023923)

| Method | Potential benefit | Incremental cost and constraints |
| --- | --- | --- |
| Adaptive CFL | May increase stable pseudo-step or retreat on poor progress | Controller and tests are comparatively small. Measure repeated assembly work and oscillation response. The historical CFL 0.75 wall-limit observation is a sensitivity signal, not a proven stability bound. Persist controller state for exact restart. |
| Multistage pseudo-time Runge–Kutta | Can change damping and enlarge usable stability region | Several residual assemblies per successful outer step and stage buffers. Preserve stage admissibility and write checkpoints between accepted steps. A reduction in outer steps alone does not imply a saving. |
| Residual smoothing | Can damp oscillatory residual components or increase usable local steps | Extra neighbor sweeps and buffers. Treat the axis and boundary explicitly, and keep the raw convergence monitor. Scratch fields can be rebuilt after a step. |
| Coarse-mesh initialization | Can reduce startup work if coarse convergence removes error the fine grid would otherwise correct | Needs an admissible transfer preserving conservative means in volumes of revolution. Compare coarse cost, transfer and fine tail. The analytical startup is already close, so the benefit is unmeasured. Use explicit initialization, with a new fine-grid reference. |
| LU-SGS | Can act directly on tightly coupled stiff errors through forward and backward sweeps | Greater complexity in the operator approximation, ordering and axis/source/boundary treatment. Reusable diagonal blocks and neighbor coupling cost memory. Accepted-state checkpoint plus algorithm settings must identify the solve. |
| Other implicit relaxation | May avoid a small explicit stability-limited step | Candidate rejections, linear solve and operator/preconditioner storage must be included. Compare only after a lower-cost experiment establishes what limits progress. |

Coarse transfer is distinct from full multigrid. It does not keep
correcting the fine-grid slow tail after initialization. LU-SGS is
a relevant later option if lower-cost methods leave the time to
comparable precision too high. No gain from any of these methods was
measured here. [Mavriplis and Jameson, NASA-CR-178346](https://ntrs.nasa.gov/citations/19870017447),
[Yoon and Jameson, AIAA Journal 26](https://ntrs.nasa.gov/citations/19890032530)

## Reproduction and limits

The archive contains both new starting sequences, all v2 checkpoints,
raw histories, the observation-only inspector and source-generation
script, reductions, figures and SHA-256 manifest. The new checkpoint
has SHA-256
`de8322aa3ce86d11756822fadace67d2e11191a07a09cb49c212273edaf65331`.
The historical checkpoint still verifies against
`b6528e6356acecc984caf24f57f9051ad99e2530e1b290fe521422129d2883ce`.
The four historical manifests were checked. The inspector instantiates
the snapshot with its original options, assembles one traced residual and
reads the stored accepted step sizes. It never advances the solution or
modifies a checkpoint.

To resume after allocation of a new time budget:

```bash
ref=output/verification/euler-steady-newton.CgJFyXGA
out=$(mktemp -d output/verification/steady-newton-resume.XXXXXXXX)
pilot="$ref/pilot-reference"
timeout --kill-after=.5s 16s "$pilot" steady axis 32 quad parity .5 2e-6 60000 40 exact \
  --positivity contraction --timings off --stop-after 2000 \
  --restart "$ref/quad32/nominal-2c.chk" --checkpoint "$out/nominal.chk" > "$out/nominal.csv"
```

The current study charged 117.18 s of guarded computation and validation
against 120 s. The first map renderer exhausted its own five-second
guard after producing the residual-history PDF and validating and
exporting the raw map data. A bounded vector renderer produced the
final SVG from those data. There was no change to the maintained
C++ files or numerical configuration. The previous Release
70-test validation remains applicable to the unchanged reference.
No CTest, sanitizers or clang-tidy were repeated. No tight run, further
refinement, general profiling or F4 simulation was performed.
