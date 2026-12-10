# Implicit residual smoothing through nominal stationary convergence

The numerical reference is `23a7dfc` and the existing disposable IRS
prototype. Both campaigns use the exact analytical physical-volume
means on the axisymmetric QUAD N=32 tube, Rusanov, AxisParity, no
slope limiter, positivity contraction, local Forward Euler/Jacobi and
CFL 0.50. The IRS campaign changes the candidate direction using the
previously defined volume-rate filter with \(\epsilon=0.50\) and four
Jacobi sweeps. The physical operator, sources, boundary closure and
CFL are identical. See the [prototype study](AxisymmetricEulerSteadyResidualSmoothing.md)
and [stationary formulation](AxisymmetricEulerSteadyReconstruction.md).

## Paired nominal convergence

Both runs start at iteration zero. Their first assembled raw
residual norms match in all components. The existing monitor uses the
same \(2\times10^{-6}\) absolute thresholds, 0.01 relative reduction,
25-step observation interval, three successive confirmations, field
and flow changes, balances and stagnation policy. The elapsed-time
guard is shared between runs and does not determine either terminal
result. An observation-only L2 accumulator reads the same cached
raw assembly as the monitor. L2 is a diagnostic only. Residual L1
and L2 use the physical-volume weights on the dimensionless
volume-normalized rate and Linf is the cell maximum.

| Metric | Forward Euler | Forward Euler + IRS |
| --- | ---: | ---: |
| Terminal result | Converged | Converged |
| Accepted steps | 26,825 | 16,300 |
| Complete assemblies in the loop | 26,826 | 16,301 |
| Setup (s) | 0.0447 | 0.0429 |
| Assembly (ms/call) | 2.1010 | 2.1014 |
| IRS kernel (µs/step) | — | 20.20 |
| Total loop (ms/step) | 2.2345 | 2.2511 |
| Loop through convergence (s) | 59.940 | 36.692 |
| Total process wall (s) | 59.99 | 36.74 |

The two runs were serial in one workstation session with the same
experimental executable, GCC 15.2 Release, `-O3 -DNDEBUG`, the same
diagnostics and timing switches, and ordinary CPU scheduling. No
affinity or power setting was changed. The raw Forward Euler fields,
MMS norms and signed balances match the earlier nominal reference
exactly at termination. All 1,074 archived Forward Euler checks also
match the new observations exactly, including their raw residuals.

The measured loop speedup is **1.634×** and the total-process speedup
is **1.633×**. IRS reduces the iteration count by 39.2%, with 0.74%
more loop time per step. The small cost difference between assemblies
is specific to these trajectories. The additional IRS work resides
in the update. The 500-step controls at identical analytical starts
report 2.241/2.247 ms per step without IRS (clocks off/on) and
2.262/2.271 ms with IRS. Their numerical outputs are bit-identical
between timing settings within each method. The paired instrumentation
affects less than half a percent of loop time in these particular
controls. No checkpoints were written by the experiments, so total
process wall does not include checkpoint publication.

## Raw residuals

| Component | No IRS L1 / L2 / Linf | IRS L1 / L2 / Linf |
| --- | --- | --- |
| Density | 9.16e-8 / 1.24e-7 / 4.59e-7 | 5.81e-8 / 8.42e-8 / 5.58e-7 |
| Axial momentum | 1.96e-8 / 2.36e-8 / 6.75e-8 | 1.48e-8 / 2.00e-8 / 1.59e-7 |
| Radial momentum | 1.14e-7 / 1.51e-7 / 4.05e-7 | 6.80e-8 / 9.01e-8 / 2.83e-7 |
| Energy | 3.22e-7 / 4.40e-7 / 1.59e-6 | 2.04e-7 / 2.97e-7 / 1.93e-6 |

The final IRS global norms are smaller in all components. Some
terminal cell maxima, including energy, are higher while satisfying
the same stopping conditions. The reduction in maxima is visible in
the iteration at which all four components first meet a common raw
target for three consecutive observations.

| Common target | Maximum, no IRS / IRS | Global L1, no IRS / IRS |
| ---: | --- | --- |
| 5e-5 | 7,275 / 4,875 | 1,000 / 1,100 |
| 1e-5 | 15,725 / 9,825 | 6,900 / 4,300 |
| 2e-6 | 26,825 / 16,300 | 16,025 / 8,650 |

The coarsest L1 target illustrates that early decay is not uniformly
faster with IRS. At 12,000–16,000 iterations, log10 fits through
250-step median bins give L1 costs of 13,292–13,516 steps/decade
(29.7–30.2 s/decade) without IRS and 7,537–7,776 steps/decade
(17.0–17.5 s/decade) with IRS. The time figures use each measured
whole-run mean step cost. For the energy L1 in that window,
the rates are 0.0334 and 0.0575 decades/s, about 1.72× faster.
This differs from the earlier 2.7× short-window result. In
the same window the IRS maximum fits give 8,332–8,451
steps/decade. Their \(R^2\) is 0.78–0.85, versus 0.22–0.38
without IRS. The fitted seconds/decade are omitted for those
poor fits. The energy maximum still increases at 47% of
successive IRS checks, versus 49% without IRS, so it remains
oscillatory. The full window fits, relative reductions and raw
residual curves are in the archive.

There were no rejected steps and no positivity contractions in
either run. Density and pressure minima were 1.00188880 and
1.00251681 without IRS, and 1.00189387 and 1.00252389 with IRS.
The largest final physical net rate is 4.27e-8 without IRS and
2.21e-8 with it, in the fixture units. The corresponding maximal
arithmetic closure defects are 3.95e-16 and 1.88e-16. These balances
come from a traced evaluation of the original spatial operator.

## Stationary solution comparison

Global error triples and field differences use the physical-volume
cell averages and the same L1, L2 and Linf conventions. The
paired-field difference is compared with the smaller of the two
MMS errors in the same variable, norm and region. That comparison
tests the practical agreement of the two nominal solves.

| Component | No IRS MMS error | IRS MMS error | IRS vs no IRS field difference |
| --- | --- | --- | --- |
| Density | 8.005e-6 / 1.007e-5 / 3.221e-5 | 8.006e-6 / 1.007e-5 / 3.222e-5 | 8.664e-9 / 1.138e-8 / 3.177e-8 |
| Axial momentum | 1.799e-5 / 2.034e-5 / 5.199e-5 | 1.799e-5 / 2.034e-5 / 5.199e-5 | 2.077e-9 / 2.831e-9 / 1.149e-8 |
| Radial momentum | 1.141e-5 / 1.477e-5 / 5.526e-5 | 1.141e-5 / 1.477e-5 / 5.526e-5 | 8.828e-9 / 1.225e-8 / 3.435e-8 |
| Energy | 3.104e-5 / 4.391e-5 / 1.926e-4 | 3.104e-5 / 4.391e-5 / 1.926e-4 | 3.088e-8 / 4.068e-8 / 1.144e-7 |

| Region | Largest gap relative to MMS error |
| --- | ---: |
| All cells | 0.113% |
| Fixed interior | 0.278% |
| Boundary | 0.132% |
| First axis ring | 0.483% |
| Fixed axis–boundary corners | 0.425% |
| All recorded regions, including additional axis rings | 0.566% |

The nominal states therefore agree well relative to their MMS errors,
including the first ring and corners. Agreement at nominal stopping
conditions does not establish an independent bound on either
iterative error. The tightened campaign was deferred, so this study
does not extend the qualified spatial order or replace the
nominal-to-tight verification gate.

## Filter scope and recommendation

The earlier proof and graph tests apply unchanged. With cell volumes
\(V_i\), the exact filter is
\((M+\epsilon K)s=Mr\), with \(M=\operatorname{diag}(V_i)\) and
\(r_i=R_i/V_i\). It preserves the integrated sum and has a positive
definite system in the volume-weighted form. The actual solver uses
four sweeps from \(s^{(0)}=r\). The resulting even-sweep linear map
preserves zero and is injective in exact arithmetic on the tested
class of valid graphs. For example, on the uniform periodic test
graph at this coefficient, starting those four sweeps at zero
would multiply a uniform rate by 0.9375. Starting at the raw rate
preserves the uniform rate. The choice of initialization is part
of the approximation.

The finite-sweep map can change the integrated sum when cell
volumes differ. In the archived three-cell path with volumes
\((1,2,4)\), input \(r=(1,0,0)\) and \(\epsilon=1/2\), the
integrated sum is 31/30 after two passes. Four passes give
the rates \((13/20,23/200,1/32)\) and the volume-weighted
sum 201/200. Fluxes and sources use the original operator.
The filter uses only
internal faces and bounded volume ratios through symmetric
harmonic-volume weights. The prior graph and axisymmetric
TRI, QUAD and hybrid elementary tests remain relevant to this
filter. The present results in the near-axis cells are for the
QUAD tube. The filter's exact-arithmetic properties and candidate
admissibility checks do not imply a floating-point convergence
guarantee or the same performance on other topologies.

**Decision B. Continue experimental qualification.** The 1.63×
time-to-convergence gain is demonstrated for one QUAD MMS at
CFL 0.50 with comparable nominal fields. Test the tight QUAD
pair next, then TRI and hybrid at N=16 with the same physical
and monitoring controls. The present evidence supports further
qualification at fixed CFL. Reassess permanent adoption after
those comparisons. The production implementation, dictionaries
and v2 checkpoint format have not changed. The nominal IRS
outputs are diagnostics and accepted-state CSV files without a
restart claim.

## Reproduction and validation

The archive `output/verification/euler-irs-convergence.aCvaOhTp/`
contains the compiled pilot, generators, complete raw histories,
performance and field-comparison CSVs and the PDF. Reproduce the
pair in separate guarded commands from the same analytic start.

```bash
ref=output/verification/euler-irs-convergence.aCvaOhTp
out=$(mktemp -d output/verification/irs-convergence-replay.XXXXXXXX)
cp "$ref/run-budgeted.sh" "$out/"
common=(steady axis 32 quad parity .5 2e-6 60000 70 exact --positivity contraction --timings on)
bash "$out/run-budgeted.sh" IRS 75 env CFD_IRS_STEPS=40000 CFD_IRS_COEFFICIENT=.5 CFD_IRS_SWEEPS=4 \
  "$ref/pilot-qualification" "${common[@]}"
bash "$out/run-budgeted.sh" raw-full 73 env CFD_IRS_STEPS=40000 CFD_IRS_COEFFICIENT=0 CFD_IRS_SWEEPS=4 \
  "$ref/pilot-qualification" "${common[@]}"
rg '^steady_result,CONVERGED,' "$out/IRS.csv" "$out/raw-full.csv"
```

The cumulative guard scripts are stored in the archive. The
prototype formulation and prior graph verification were reused.
The experimental pilot adds analytical start, a common wall guard
and an observational raw L2 diagnostic. The two experimental
translation units were recompiled and linked with the archived
libraries. The targeted re-linked
checkpoint and reconstructed steady tests passed. The 150-step
active IRS case passed Clang ASan/UBSan, and pinned formatting
and blocking clang-tidy passed for both generated translation
units. The historical checkpoints and archive manifests were
verified. The total guarded wall time was 110.25 s out of 120 s.
Static analysis used 35.27 s on the separate allowance.
No tighter, TRI, hybrid, F4, higher-CFL or general profiling run
was launched. The remaining experimental scope requires a
separate budget.
