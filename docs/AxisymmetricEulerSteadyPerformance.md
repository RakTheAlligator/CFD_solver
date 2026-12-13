# Stationary axisymmetric Euler verification and CPU cost

The numerical reference is `541503e`. The stationary MMS driver accepts
axially hybrid meshes, separates initialization and output timings, reports
minimum accepted density and pressure, and can disable the solver's internal
clocks with `--timings off`. The spatial operator and the steady solver are
used directly. The case application is outside this experiment.

The tube uses the same manufactured field, independent forcing, exact
physical-volume cell averages and boundary conditions as the preceding
stationary study. The axial ends use the characteristic farfield closure,
the outer wall is slip and the axis faces have zero revolved area. Rusanov
and \(\mathrm{CFL}=0.50\) are used throughout. The reconstructed runs use
AxisParity with conservative positivity contraction and no slope limiter.
The local Euler/Jacobi update, observation interval of 25, three consecutive
passing observations, relative reduction target of \(10^{-2}\), and all
residual, field-change, flow and balance checks are as previously defined.
The nominal absolute tolerance is \(2\times10^{-6}\) and the new tight
tolerance is \(10^{-7}\). See the [stationary formulation](AxisymmetricEulerSteadyReconstruction.md)
and [manufactured reference](AxisymmetricEulerManufactured.md).

## Stationary solutions

Solver wall time spans the observation and iteration loop. For a resumed
run it sums both loop times and excludes intervening checkpoint I/O.
The residual column is the largest of the four dimensionless cell maxima at
the last observation. The balance column is the largest absolute net rate
across the equations in fixture units. Its independent assembly trace
combines outward boundary fluxes, the continuous manufactured forcing and
the geometric radial momentum source.

| Tube mesh | Cells | Tolerance | Status | Accepted steps | Solver wall (s) | Max cell residual | Max net rate |
| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| Hybrid 8 | 96 | 2e-6 | Converged | 1,700 | 1.48 | 9.94e-7 | 2.96e-8 |
| Hybrid 8 | 96 | 1e-7 | Converged | 2,225 | 1.93 | 6.94e-8 | 8.16e-10 |
| Hybrid 16 | 384 | 2e-6 | Converged | 4,700 | 9.28 | 1.30e-6 | 3.87e-8 |
| Hybrid 16 | 384 | 1e-7 | Converged | 6,525 | 12.87 | 7.18e-8 | 4.77e-9 |
| TRI 16 | 512 | 2e-6 | Converged | 8,700 | 18.22 | 1.64e-6 | 2.99e-8 |
| TRI 16 | 512 | 1e-7 | Converged | 12,525 | 26.00 | 9.67e-8 | 3.33e-10 |
| QUAD 32 | 1,024 | 2e-6 | Paused | 5,500 | 24.83 | 2.63e-4 | — |

The maximum arithmetic closure error of the traced ledger for these
converged solutions is \(8.14\times10^{-16}\). The ledger checks the signed
net rate against the opposite sum of the assembled residuals, as well as
against the solver's accepted boundary and source diagnostics. Minimum
accepted \((\rho,p)\) over the segments were \((1.006130,1.008174)\) for
hybrid 8, \((1.002917,1.003887)\) for hybrid 16, \((1.002930,1.003906)\)
for TRI 16 and \((1.001889,1.002517)\) for the partial QUAD 32. The step
scale and minimum contraction coefficient were one and all correction,
invalid-point and rejection counts were zero. There was no stagnation or
inadmissible termination in this matrix.

QUAD 32 was measured at about 4.51 ms per iteration. Even taking the
historical QUAD 16 nominal iteration count as a planning scenario gives about
33 s at this rate. That scenario is not a forecast of the refined iteration
count. The large residual remaining at step 5,500 motivated reserving the
remaining budget for the converged comparisons and profiles. The QUAD 32
state and full convergence history can be continued from
`quad32/nominal-resumed.chk`. TRI and hybrid 32 were omitted. Using the
measured TRI and hybrid 16 costs, even a fourfold cell-work scenario at an
unchanged iteration count would cost about 73 s and 37 s for their respective
nominal runs, before a tight comparison. The QUAD scaling measurements below
show that fourfold work is a planning scenario, with actual factors
depending on boundary cost and iteration count.

### Accuracy and iterative error

For each component, the error is the difference of the numerical
conservative mean and the analytical average with weight \(2\pi r\).
A region uses its own sum of physical cell volumes to normalize the mean
absolute and root mean square errors. The infinity norm is the maximum
absolute error over its cells. The observed slope is
\(\log_2(E_8/E_{16})\) on the tightly converged solutions. Each reported
slope requires two converged states at both levels and the corresponding
norm of the nominal-to-tight field difference below 10% of the tight
spatial error at both levels. This is an empirical iterative-error
estimate. Across all norms, fields and nonempty regions, the worst
ratio was 0.015% for hybrid 8, 0.063% for hybrid 16 and 0.157% for TRI 16.
The two historical TRI 8 starts differed and both passed their original
convergence checks, with a worst ratio of 0.028%. The geometry,
discretization and observation policy match those of the new TRI runs.

| Field | TRI 16 global \(L_1\) | \(L_2\) | \(L_\infty\) | TRI 8→16 slopes | Hybrid 16 global \(L_1\) | \(L_2\) | \(L_\infty\) | Hybrid 8→16 slopes |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | --- |
| Density | 4.147e-5 | 4.646e-5 | 1.634e-4 | 1.87 / 1.86 / 1.04 | 3.165e-5 | 3.659e-5 | 7.848e-5 | 2.10 / 2.10 / 2.13 |
| Axial momentum | 1.446e-4 | 2.299e-4 | 9.218e-4 | 2.01 / 1.73 / 1.23 | 1.179e-4 | 1.612e-4 | 6.610e-4 | 1.86 / 1.71 / 1.28 |
| Radial momentum | 4.411e-5 | 7.442e-5 | 4.123e-4 | 2.34 / 2.13 / 1.33 | 5.099e-5 | 7.083e-5 | 2.839e-4 | 2.13 / 2.06 / 1.73 |
| Total energy density | 1.660e-4 | 1.972e-4 | 6.067e-4 | 1.92 / 1.84 / 1.12 | 1.371e-4 | 1.603e-4 | 4.022e-4 | 1.88 / 1.85 / 1.54 |

Regional \(L_2\) slopes are listed in conservative component order.
The fixed interior is at least \(1/8\) from all meridional sides.
The boundary set is one layer touching a nonzero-area exterior face.
The first ring has width \(h=1/N\). The fixed axis-corner patches select
cell centers with \(r<1/8\) and either \(x<1/8\) or \(x>7/8\). The hybrid
face layer touches the TRI/QUAD interface at \(x=1/2\), while the fixed
interface strip extends to either side by \(1/8\).

| Region | TRI 8→16 | Hybrid 8→16 |
| --- | --- | --- |
| Fixed interior | 2.00 / 2.26 / 2.36 / 2.07 | 1.81 / 2.06 / 2.24 / 1.94 |
| Boundary | 1.20 / 1.31 / 1.81 / 1.41 | 2.21 / 1.25 / 1.79 / 1.57 |
| First ring | 2.04 / 1.90 / 2.79 / 1.92 | 1.91 / 2.01 / 3.12 / 1.75 |
| Fixed axis-corner patch | 1.98 / 2.12 / 2.36 / 1.99 | 1.94 / 2.01 / 1.93 / 1.86 |
| TRI/QUAD face layer | — | 2.01 / 1.70 / 1.22 / 1.72 |
| Fixed TRI/QUAD strip | — | 1.78 / 1.75 / 1.56 / 1.60 |

The TRI 8 axis-corner values were recovered from the archived cell fields
by integrating the analytical polynomial over radial slices of each
triangle. The reducer checked the recovered global norms against the
archived norms to an absolute tolerance of 1e-14 before using the four
corner cells. Boundary errors
show slower decay than fixed interior errors for several components.
An additional converged level is needed to distinguish a pre-asymptotic
rate from a persistent order reduction. The boundary and interface
contributions have not been isolated. The historical QUAD 8→16 slopes
remain valid, and the paused QUAD 32 field is excluded from all fits.

## Cost of a fixed iteration sequence

The baseline is GCC 15.2.0 Release (`-O3 -DNDEBUG`) on the Lenovo Legion 5
15IRX10, Core i7-13650HX with 6 P-cores, 8 E-cores and 20 logical processors,
Ubuntu 26.04, kernel 7.0.0-44-generic. Runs were sequential on an ordinary
scheduler, with the observed `powersave` governor and no assigned CPU
affinity. Core residency, frequency and run-to-run variance were not
measured. Use the paired clock settings to distinguish the absolute
baseline from the instrumented decomposition. The v2 checkpoints for the
two settings were byte-identical at each resolution.

| QUAD \(N\) | Cells | Active interior / boundary faces | Loop wall 500 steps, clocks off/on (s) | Clocks off (µs/cell/step) | Assembly, clocks on (ms/call) |
| ---: | ---: | --- | --- | ---: | ---: |
| 8 | 64 | 112 / 24 | 0.425 / 0.425 | 13.29 | 0.840 |
| 16 | 256 | 480 / 48 | 0.935 / 0.972 | 7.31 | 1.906 |
| 32 | 1,024 | 1,984 / 96 | 2.249 / 2.256 | 4.39 | 4.377 |

For these zero-rejection segments the initial state and each of the 500
accepted candidates are assembled, giving 501 full assemblies or 1.002
per accepted iteration. Each nonzero-area face has two flux points, so
the total point evaluations are 136,272, 529,056 and 2,084,160.
This count includes the physical closures on boundary faces. During
exact restart the scratch assembly is rebuilt once per segment. The
converged hybrid cases required 1,701 / 2,226 and 4,701 / 6,526 full
assemblies at N=8 and 16, respectively. The segmented TRI 16 solves
required 8,702 and 12,527. Each converged case also had one independent
traced assembly in post-processing, outside these counts.

| Share of measured loop wall | QUAD 8 | QUAD 16 | QUAD 32 |
| --- | ---: | ---: | ---: |
| Entire spatial assembly | 99.00% | 98.27% | 97.18% |
| Boundary flux calls | 88.82% | 79.78% | 66.45% |
| Gradient computation | 0.21% | 0.38% | 0.63% |
| Positivity checking and contraction | 1.18% | 2.16% | 3.55% |
| Candidate work outside assembly | 0.93% | 1.67% | 2.75% |

Boundary flux, gradients and positivity are nested inside spatial
assembly. Candidate work outside assembly includes the local pseudo-step,
candidate construction, mean checks and accepted-state reductions. Slope
limiting was disabled. The assembly remainder includes interior flux,
pointwise reconstruction, EOS calls, source quadrature and residual/wave
sums. Observations, pilot diagnostics and loop overhead are the remainder
outside both assembly and candidate work. The wall-clock intervals cannot
isolate each member of those groups. For N=32 the corresponding setup
measurements were 0.81 ms for the fixture and mesh, 39.81 ms for analytical
reference integration and 0.80 ms for solver setup including geometry,
stencils and storage. The new checkpoint write was 12.01 ms (594,579 bytes),
and paused error reduction and CSV output took 2.05 ms. Exact restart at
N=32 read and validated a snapshot in 7.63 ms, included in resumed solver
setup. The study does not include production visualization export.

Timed assembly grows by factors 2.27 and 2.30, while the number of cells
quadruples. At the same time the number of boundary faces only doubles,
and the boundary share of measured loop time falls. That falling
contribution per cell explains much of the decrease in normalized cost
on this family. The data do not establish an asymptotic complexity or
isolate hardware cache effects. For convergence, the hybrid nominal
iteration count grows 2.76-fold and the total loop time 6.28-fold. The
tight hybrid comparison grows 2.93-fold in steps and 6.67-fold in loop
time. These are separate effects from the growth in cost per step.

### CPU and memory profiling

`perf stat` with cycles, instructions, cache misses and branch misses
and `perf record` with cycles failed under `perf_event_paranoid=4`.
This prevented hardware measurements on both PMUs. The Release
`-pg -g1 -fno-omit-frame-pointer` build and GNU gprof 2.46 supplied
call counts and an executable-only profile. The 2,000-iteration QUAD 16
run took about 5.1 s wall under instrumentation and gprof sampled
1.05 s in the executable. Sample shares exclude time attributed to
uninstrumented libraries and are not shares of reference wall time.
In the flat profile the farfield closure accounts for 37% of those
samples, gas `properties` and `evaluate` together for 19% and
reconstruction point evaluation for 6%. The 500-step profile corroborates
the farfield and gas findings with fewer samples. Rusanov itself and
the source-specific wrapper have sparse samples. The baseline boundary
timer includes both farfield and slip-wall fluxes and their subcalls.

Gprof measured 2,001 calls to the reconstructed assembly, 1,920,960 to
interior Rusanov, 128,064 to the farfield and 64,032 to the slip-wall
flux. The counts agree with the face geometry and the two-point rule.
They give 1.0005 full assemblies per accepted iteration. The solver
switches both the state and assembly slots after a successful candidate.
The next iteration and an intervening observation use the accepted
residual and spectral sums. There is no second full assembly of that
accepted iterate on the zero-rejection path. See
[`prepare_spatial_residual` and `assemble`](../src/compressible/solvers/AxisymmetricEulerSteadySolver.cpp#L301)
and the [success path](../src/compressible/solvers/AxisymmetricEulerSteadySolver.cpp#L513).

Valgrind 3.26.0 DHAT reports 564,514 allocated bytes in 450 blocks and a
281,088-byte peak live heap for both 25 and 50 steps on QUAD 8,
including setup, checkpoints and CSV reporting. Heap reads rose from
15.26 to 29.09 MB and writes from 1.14 to 1.73 MB in those instrumented
processes. This rules out a growing count of heap allocations between
those two successful traces. It does not measure cache traffic or
separate all field copying from other reads and writes. The convergence
observation copies the current field into its preallocated previous
observation storage every 25 steps. Accepted and candidate fields switch
slots between steps. See the [observation and field copy](../src/compressible/solvers/AxisymmetricEulerSteadySolver.cpp#L403).

## Order-one initialization on QUAD 8

Both final order-two campaigns use the nominal tolerance, the same
case, the same CFL and the same convergence policy. The direct start
uses analytical means. The other start initializes explicitly from a
converged constant-reconstruction checkpoint and takes a fresh initial
residual reference. That operation follows the v2 initialization
contract. See the [checkpoint guide](EulerContinuationCheckpoint.md).

| Campaign | Accepted steps | Full assemblies | Loop wall (s) | Final max cell residual |
| --- | ---: | ---: | ---: | ---: |
| Direct parity | 1,375 | 1,376 | 1.158 | 1.87e-6 |
| Constant preparation | 925 | 926 | 0.728 | 6.78e-7 |
| Parity initialized from constant | 2,100 | 2,101 | 1.772 | 1.26e-6 |
| Preparation plus parity | 3,025 | 3,027 | 2.500 | 1.26e-6 in parity phase |

The counts exclude post-processing and the constant path's separate
candidate boundary checks. End-to-end process times including setup,
the intermediate checkpoint and its readback were 1.16 s direct and
2.51 s for both phases. Global \(L_2\) differences between the parity
solutions for the four fields were \(6.31\times10^{-9}\),
\(2.52\times10^{-9}\), \(8.36\times10^{-9}\) and
\(2.20\times10^{-8}\), with a largest component \(L_\infty\)
difference of \(9.53\times10^{-8}\). The two-stage strategy was slower
from these specific starts. Its initial parity residual was 0.667,
compared with 0.0183 for the direct start from analytical averages. An
application where such averages are unavailable can present a different
comparison.

## Reproduction and evidence

The local archive `output/verification/euler-steady-performance.FrmHikhQ/`
contains command recipes, budget records, raw observations, per-cell
fields, reduced errors and orders, profiles, checkpoints and their
SHA-256 manifest. The previous archive
`output/verification/euler-steady-order2.nhYvAFAa/` passed its existing
SHA-256 manifest. Its data were reused without running those campaigns.
The two targeted heap-launch attempts with an omitted required checkpoint
failed argument validation. Their time is included in the budget,
and the valid heap profiles are `profile/heap25.json` and
`profile/heap50.json`.

Build the Release driver with the full repository configuration and
the pinned tools (CMake 4.5.1, Ninja 1.13.2, LLVM 23.1.7 for the
quality checks). Use a new directory for results and checkpoint writes.
The command recipes in the evidence include the exact guarded segments,
fixed sequences, bootstrap and profiling commands. For example, the
guarded continuation after the N=32 calibration was:

```bash
ref=output/verification/euler-steady-performance.FrmHikhQ
out=$(mktemp -d output/verification/steady-resume.XXXXXXXX)
pilot=.quality-tools/build/gcc-release/cfd_axisymmetric_euler_mms
timeout --kill-after=.5s 29s "$pilot" steady axis 32 quad parity .5 2e-6 60000 40 exact \
  --positivity contraction --restart "$ref/quad32/fixed.chk" \
  --checkpoint "$out/quad32-segment.chk" --stop-after 5000 > "$out/quad32.csv"
```

A new `--stop-after` counts accepted iterations in that segment. Keep
the model and all numerical and convergence options for exact restart.
Set the external guard with margin against the observed segment cost so
the driver can write its checkpoint before termination. The archive's
budget script applies an additional cumulative guard to serial commands.

The guarded numerical, profiling and validation commands took 114.83 s
in total. The exhaustive LLVM 23.1.7 formatter and the Release tests
`euler_checkpoint`, `axisymmetric_euler_steady_reconstructed` and
`axisymmetric_euler_steady_history` passed. The pinned clang-tidy
check of the changed translation unit passed the blocking policy in
33.80 s and retained the advisory diagnostics. The complete test suite,
sanitizers and previous numerical campaigns were not rerun. No F4
calculation was performed.

## Priorities for subsequent work

1. **Software cost.** Measure and isolate the exact farfield closure,
   where the baseline timers and sampled profile agree on the largest
   cost. Instrument wave evaluation and pressure iteration separately
   before changing the implementation. Preserve the resulting boundary
   fluxes and branch choices, then evaluate on a boundary-light case as
   well as this small boundary-heavy tube.
2. **Software cost.** Inspect what repeated conversions and
   admissibility checks can share at the same trace or candidate.
   Validate equivalence and benchmark the changes individually.
   Existing full assembly reuse and the successful-path heap evidence
   lower the priority of swapping out the assembly buffers or
   redesigning field allocation.
3. **Algorithmic acceleration.** First finish the paired QUAD 32
   measurements and locate the slow residual modes. Assess any new
   iteration method against the same discrete root and conservation
   checks, using measured total wall time to convergence. This comparison
   gives no reason to adopt constant-to-parity initialization by
   default on the manufactured tube.
