# Experimental steady LU-SGS for axisymmetric Euler

This qualification starts at `f7b7e9d` and uses the
[phase-one algebra](AxisymmetricEulerLuSgs.md). The experiment is available
from the stationary MMS verification driver. It shares the nonlinear
operator, candidate validation and convergence monitor with
[local steady Euler](AxisymmetricEulerSteadyReconstruction.md).
The [historical convergence study](AxisymmetricEulerSteadyConvergence.md)
and [IRS campaign](AxisymmetricEulerSteadyIRSCampaign.md) supply the MMS and
monitoring protocol. Their timings concern a different spatial discretization
and are outside the speed comparisons below.

## Increment equation

At each accepted field use the physical integrated residual \(R_i\) and its
accepted wave sum \(W_i\). The proposal is
\(\Delta\tau_i=C V_i/W_i\); the diagonal mass coefficient is
\(V_i/\Delta\tau_i\). The first-order implicit matrix uses the accepted
**cell means**, one frozen Rusanov speed per internal face, and the same
revolved metrics as the spatial operator. The nonlinear residual can use
either constant reconstruction or the already supported higher-order
operator. In the latter case the mass coefficients still come from the
accepted higher-order assembly and the implicit couplings still come from
the means. The independent analytic MMS forcing is included in \(R_i\) and
has zero state derivative.

- **Scalar LU-SGS** uses the phase-one scalar diagonal with the pseudo-time
  mass plus \(\tfrac12\sum S_f\lambda_f\) over internal and slip-wall faces.
  For a wall this uses the interior \(|u_n|+a\), equal to \(a\) at tangency.
  The central normal-flux own-state blocks and the radial pressure source
  are left out of this diagonal.
- **Block LU-SGS** adds the frozen Rusanov own-state blocks and subtracts
  the integrated radial source derivative, \(2\pi A_i e_r p_{U,i}\).
  It includes the verified exact slip-wall derivative at a tangential mean.
  The prototype omits the wall derivative for a non-tangential mean and
  counts each omission. This occurs on the MMS outer row, even though the
  continuous manufactured velocity has zero normal trace at the wall.
  It includes the physical Jacobian on extrapolation branches for
  Transmissive and SupersonicOutlet when those closures are used.
- Both use the same signed internal off-diagonal blocks. Axis faces have
  zero area. Exact Farfield and other characteristic closures enter the
  raw residual and its wave sums. Their derivatives are zero **in the
  approximate increment operator**. Farfield is evaluated by the same
  physical Riemann solver for every physical assembly.

Use one paired sweep \(P=(D+L)D^{-1}(D+U)\). The graph stores lower and upper
neighbors in the existing numbering and is prepared once. Each iteration
updates the coefficients in place, evaluates the gas once per mean during
implicit preparation, and processes the local factors and sweeps in fixed
size storage. The sweeps use a single reusable array for intermediate and
final increments. Their input is \(R\); the result is \(\delta U=P^{-1}R\).
The global candidate is \(U+\alpha\delta U\), formed only after both sweeps.
There are no mesh traversals invoking the spatial operator for implicit
coupling preparation.

The prototype solves in a common acoustic/kinetic scale basis. If \(s\) is
the largest sound speed or absolute velocity component at the accepted
field, set \(T=\operatorname{diag}(1,s,s,s^2)\). A common density scale
cancels from this similarity transformation. Scale the matrices by
\(T^{-1}AT\) and the residual by \(T^{-1}R\); apply \(T\) to the final
increment. This keeps the block conditioning diagnostic dimensionless
with respect to changes in the units of velocity and density. It is not
a bound for a flow with arbitrarily disparate local scales. The fixed-size
partial-pivot LU checks finite factors, nonzero pivots and a positive
finite reciprocal 1-norm condition estimate. Estimates at or below
\(128\epsilon_{\rm double}\) are rejected. This is a conservative numerical
failure gate, not a physical floor or a guarantee on direction accuracy.
A failed preparation, local solve or nonfinite direction terminates the
experiment with the last accepted state. Scaling the same candidate
cannot repair a failed matrix factorization. The code applies no diagonal
regularization, no alternate numerical method and no adaptive CFL.

## Transaction and comparison contract

The verification adapter supplies the direction only. The accepted state,
candidate, monitor history and assemblers are owned by the shared steady
solver. The explicit comparator `forward-euler` uses the ordinary
ForwardEulerLocal increment and the **same full candidate assembly and
reuse policy** as both LU-SGS variants. The normal application path retains
its native candidate policy and its CFL ceiling of 1. The phase-two verification path used a ceiling of CFL 8. The subsequent
AxisParity campaign raises the input guard only for the two compared
methods, as described below.

The original global halving checks means and performs the complete candidate
spatial assembly, including EOS, physical boundaries and, where used,
reconstruction and positivity at face and source points. Successful
assembly becomes next iteration's raw residual and wave sums. A rejected
candidate keeps the accepted field, assembly, local effective steps and
accepted diagnostics. Rejection counts and the terminal reason describe
the failed attempts separately. Admissibility backtracking admits states
with a growing residual. Usual convergence tests always use the physical
raw residual; the phase-two code changes no convergence thresholds or
monitoring cadence. Experimental runs reject checkpoint/restart switches
and IRS combinations. There is no experimental continuation identity.

## Tests and measurement protocol

The old phase-one Jacobians and signed face checks run with the new reusable
factors. The small QUAD and hybrid dense fixtures compare both mesh-based
directions with the corresponding independent assembled \(P^{-1}R\).
Exactly zero \(R\) gives a zero vector, and the scaled difference from
Forward Euler tends to zero as the proposed step is reduced. Separate steady
tests exercise a uniform axial flow and uniform pressure with a tangent wall,
the axis and both corners; axial and radial perturbations, with the latter
vanishing at the axis; exact assembly reuse; and a forced global mean rejection
followed by recovery under shared halving. A dimensional test scales density
by \(10^{-6}\) and speed by \(10^5\), compares the resulting directions in
one basis and also rejects a nonfinite RHS. The test verifies the accepted
state, the effective pseudo-step and the conservation/monitor diagnostics on
the forced rejection. These tests are small and do not establish nonlinear
stability for arbitrary meshes or flows.

The MMS uses original boundary data, original analytic forcing and original
revolved cell means for the initial field and reference. No solver work is
hidden in a reference source. The terminal tolerance is \(2\,10^{-6}\) for
the usual residual, solution/flow change and balance criteria, with the
existing relative reduction and three confirmations every 25 iterations.
The tighter comparison uses \(10^{-7}\) throughout. The steady timer covers
the iteration loop including observations and excludes mesh construction,
analytic projection and terminal tracing. One traced assembly after the
solve independently verifies the ledger and is excluded from in-loop counts.
The minimum reported density and pressure are cell means over the accepted
trajectory. The recorded maximum residuals are volume-normalized in the
original MMS reference scales. Run times use GCC 15.2 Release, one process at
a time on logical CPU 4 of the local i7-13650HX. Profiling on/off is explicit.

## First-order solution and time comparisons at CFL 0.50

Entries are accepted iterations / solve wall seconds. There were no
rejections, failed directions or extra in-loop assemblies beyond initial
assembly plus one per accepted candidate in these comparisons. QUAD tube
N=16 gives the median of three uninstrumented runs with rotated method order.
The other rows have one uninstrumented sample per method.

| MMS case | ForwardEulerLocal | Scalar LU-SGS | Block LU-SGS |
| --- | ---: | ---: | ---: |
| Annulus QUAD N=8 | 900 / 0.300 | 925 / 0.318 | 900 / 0.315 |
| Tube QUAD N=8 | 925 / 0.250 | 950 / 0.276 | 925 / 0.284 |
| Tube QUAD N=16 | 1450 / 0.818 | 1375 / 0.890 | 1375 / 0.979 |
| Tube hybrid N=8 | 1075 / 0.307 | 1100 / 0.340 | 1100 / 0.368 |

At equal CFL 0.50 neither LU-SGS method reduces time to convergence. On
the tube N=16 the iteration count falls by 5.2%, while median time rises by
8.7% (Scalar) and 19.6% (Block). The same distinction between iteration
count and elapsed time applies when comparing different pseudo-CFLs.
The field differences are reported in volume-weighted L1 and L2, and
cell maximum, for every conservative component and nonempty MMS region.
The percentage divides the difference norm by the smaller of the two
corresponding errors against the exact means. Over all such comparisons
at CFL 0.50, the largest percentage by case is 0.000677% (annulus N=8),
0.000837% (tube N=8), 0.00495% (tube N=16), and 0.000261% (hybrid N=8).
The maximum of the same percentages between the two tight accelerated
fields and the tight explicit reference is 0.000108%. Nominal to tight
for a single method is at most 0.00151% on those matched N=16 settings.
These are empirical endpoint comparisons, not proof of uniqueness or a
bound on iterative error. For scale, the global first-order density L1
error in ForwardEulerLocal goes from \(1.1554\,10^{-2}\) (N=8) to
\(6.4912\,10^{-3}\) (N=16). This short study does not estimate an asymptotic
order.

## Pseudo-CFL and the observed failure modes

The N=8 tube screen starts from the same analytic means and checks up to
300 steps. Configurations making progress were run to the nominal
convergence criteria. Entries show accepted iterations / solve wall
seconds for the corresponding bounded runs. The FE CFL 4 failure and
Block CFL 8 plateau were profiled screens, as was the successful Scalar
CFL 8 N=8 case.

| Tube QUAD N=8 | ForwardEulerLocal | Scalar LU-SGS | Block LU-SGS |
| --- | ---: | ---: | ---: |
| CFL 1 | 475 / 0.129 | 525 / 0.154 | 500 / 0.154 |
| CFL 2 | 275 / 0.076 | 325 / 0.099 | 300 / 0.092 |
| CFL 4 | failed at 119 / 0.034 | 225 / 0.067 | 225 / 0.070 |
| CFL 8 | — | 175 / 0.056 | 300 / 0.096, not converged |

At CFL 4 Euler local reaches the 100-attempt rejection cap after 119
accepted iterations. The minimum accepted density and pressure over that
run are 0.5593 and 0.03005. Mass and energy peak near the downstream
axis corner at the last accepted state. Its last scheduled observation
is iteration 100. The higher-CFL explicit runs use the experimental
comparator, whose acceptance policy does not imply stability. There is no
reason to promote FE to CFL 8 on this fixture.

At CFL 8 the block method produces a persistent two-cycle despite no
rejections, all accepted density and pressure minima above 1.008 and
1.010, and minimum scaled diagonal reciprocal condition estimate 0.166.
The maximum residual of radial momentum alternates between approximately
3.27 and 3.84. Separate runs stopped at iterations 298, 299 and 300
agree at lag two within \(9.4\,10^{-15}\) across every conservative cell
value. At lag one the maximum changes by component are 0.1375, 0.1889,
0.2969 and 0.5883. All four raw residual peaks at iteration 300 lie in the
**downstream outer corner** \((x,r)=(0.9375,0.9375)\), shared by the wall
and Farfield. The location differs from the axis corner. The block
Jacobian includes the radial source while omitting the non-tangential wall
row and the Farfield derivative in \(P\). The local conditioning
diagnostic does not indicate numerical singularity. This experiment
does not identify the individual effects of the source derivative,
implicit boundary approximation or ordering on the cycle. The ordering
study in phase 1 is linearized only; no nonlinear mesh renumbering or
Farfield modification was undertaken.

On the N=16 tube, Euler local at CFL 2 and both LU-SGS variants at CFL 4
converge, using 450 and 275 iterations respectively. Scalar LU-SGS also
passes the CFL 8 short screen in 225 iterations. Block was not promoted
to CFL 8 on N=16 after the N=8 cycle. At the larger pseudo-CFLs the
converged configurations reach the same monitor criteria with raw
residuals and conservative solutions on the same error scale. For
example, N=16 CFL 4 Scalar differs from CFL 2 FE by at most 0.00191% of
the corresponding MMS error across all fields, norms and regions.

An additional uninstrumented N=16 comparison pairs the fastest converged
settings sampled for each of the explicit and scalar methods. Three
rotated runs give medians 0.2551 s for FE at CFL 2 and 0.1462 s for Scalar
at CFL 8 (1.74×), with identical terminal fields within repetitions of
each method. These are different pseudo-steps with the same physical
operator and stopping criteria. The maximum inter-method field difference,
normalized by the smaller corresponding MMS error, is 0.000692%.
The Block CFL 4 run takes 0.2017 s in the single uninstrumented comparison.
This is evidence of a usable pseudo-step advantage on these grids, with
no intrinsic speed advantage demonstrated at equal CFL 0.50.

The archive lists each of the four observed maximum and global L1
trajectories and its raw residual reduction per second. For N=16, from
the initial observation to convergence, the maximum residual rates in
decades/s (density, axial momentum, radial momentum, energy) are
\((25.2,26.5,26.7,25.2)\) for FE at CFL 2 and
\((33.1,35.4,42.6,42.0)\) for Scalar at CFL 4 in the first uninstrumented
runs. These are trajectory averages, not steady contraction factors.

## Cost, memory and conservation

The following profile is from separate **instrumented** N=16 runs at
CFL 0.50. Candidate times include mean checks and the accept transaction,
excluding successful physical assembly and the small loop bookkeeping
between rejected attempts. Preparation excludes the separately timed factorization and
sweeps. The residue of the overall timing includes local-step setup,
direction transfer, observations and timer overhead.

| Time (s) | ForwardEulerLocal | Scalar LU-SGS | Block LU-SGS |
| --- | ---: | ---: | ---: |
| Physical assembly | 0.775 | 0.738 | 0.736 |
| Coefficients and RHS preparation | — | 0.1032 | 0.1136 |
| Scalar diagonal / pivoted LU and conditioning | — | 0.00030 | 0.0590 |
| Forward sweep | — | 0.00340 | 0.0146 |
| Backward sweep | — | 0.00346 | 0.0149 |
| Candidate controls and commit | 0.0439 | 0.0414 | 0.0412 |
| Total iterative time | 0.821 | 0.893 | 0.983 |

Preparation dominates the cost added by Scalar. With Block the
factorization and its conditioning check add more than both sweeps
combined. The prototype stores explicit face blocks for direct checks
against phase one. A matrix-free off-diagonal product from cached
thermodynamics is a possible later optimization if a measured bottleneck
justifies it.

The measured dynamic workspace payload figures exclude allocator
overhead, existing geometric/state storage and the second physical
assembly common to these comparisons. For 256 cells and 544 faces
(480 internal) the payloads are 2,048 B (FE), 213,000 B (Scalar), and
286,728 B (Block). On this build they correspond to 8, 160 and 448 B/cell,
respectively, plus about 48 B/face and 304 B/internal face for each
LU-SGS method and one terminal index. The already-shared candidate
assembly uses about another 40 B/cell for its residual and wave sum.
The block increment, local factorization and couplings are all
contiguous; allocation is outside the sweep. The figure for Scalar
includes its physical off-diagonal blocks.

No converged run changed the physical ledger. In the N=16 CFL 4 and
the matched tighter cases, maximum absolute stationary balance is at
most \(1.70\,10^{-7}\) among the four equations and maximum separate
ledger closure defect is below \(10^{-15}\). These describe the
accepted stationary residual and signed boundary/source balance.
A local pseudo-time iteration is not a conservative physical-time
trajectory.

## First reconstructed-residual check

The QUAD N=8 tube uses the original polynomial AxisParity residual,
limiter None, and positivity Contraction. The scalar LU-SGS matrix is
still entirely first order in the means. At the same CFL 0.50 and nominal
tolerances, FE converges in 1375 iterations and 0.479 s, Scalar in 900
iterations and 0.330 s. These are single uninstrumented measurements.
The matched terminal difference is at most 0.0161% globally and
0.0516% over all reported regions, components and norms relative to
the smaller MMS error. The largest relative difference is radial
momentum L1 in a corner cell. Neither run rejects a step or activates
the contraction on this smooth trajectory. The shared path still checks
all reconstruction and boundary evaluations. The result establishes
feasibility on this fixture and warrants a separate qualification of
the reconstructed residual, including tighter monitoring, geometry,
stability and timing.

## Reproduction

Run from the repository root with the usual pinned tool installation and
GCC Release and Clang sanitizer build configurations. The command-line
method selection exists in the MMS driver only. A reproducible first-order
pair at matched CFL and a first reconstructed pair are:

~~~bash
source tools/quality-versions.sh
build="$quality_dir/build/gcc-release"
"$cmake_dir/bin/cmake" --build "$build" --parallel 5 \
    --target cfd_axisymmetric_euler_mms cfd_euler_lusgs_tests cfd_euler_lusgs_steady_tests
mms="$build/cfd_axisymmetric_euler_mms"

for method in forward-euler scalar-lusgs block-lusgs; do
    timeout --kill-after=.5s 10s "$mms" steady axis 16 quad constant \
        .5 2e-6 16000 8 exact --steady-method "$method" --timings off
done
for method in forward-euler scalar-lusgs; do
    timeout --kill-after=.5s 10s "$mms" steady axis 8 quad parity \
        .5 2e-6 16000 8 exact --steady-method "$method" --positivity contraction \
        --limiter none --timings off
done
~~~

Change `axis 16 quad` to `annulus 8 quad` or `axis 8 hybrid` for the other
matched cases. Use `--timings on` for the component costs. On the local
workstation each process was pinned with `taskset -c 4` for the comparison;
the command above does not assume that CPU numbering applies elsewhere.
The local verification archive `output/verification/euler-lusgs-steady.WAxuV9qz/`
contains the exact guarded invocations, profile breakdowns, ordered
conservative fields, raw residual histories, cell locations, ledgers and
the volume-weighted differences used in this report.

~~~bash
timeout --kill-after=.5s 15s "$cmake_dir/bin/ctest" --test-dir "$build" \
    -R '^(euler_lusgs(_steady)?|axisymmetric_euler_steady(_reconstructed)?|euler_checkpoint)$' \
    --output-on-failure

sanitizers="$quality_dir/build/clang-sanitizers"
"$cmake_dir/bin/cmake" --build "$sanitizers" --parallel 4 \
    --target cfd_euler_lusgs_tests cfd_euler_lusgs_steady_tests cfd_axisymmetric_euler_steady_tests
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 \
UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1 \
ASAN_SYMBOLIZER_PATH="$llvm_dir/bin/llvm-symbolizer" \
    timeout --kill-after=.5s 20s "$cmake_dir/bin/ctest" --test-dir "$sanitizers" \
    -R '^(euler_lusgs(_steady)?|axisymmetric_euler_steady_reconstructed)$' --output-on-failure
timeout --kill-after=.5s 10s bash tools/check-format.sh
~~~

The validation uses pinned LLVM 23.1.7 and CMake/CTest 4.5.1. Release CTest passed the two LU-SGS tests, native constant and
reconstructed steady tests and Euler checkpoints. ASan/UBSan passed both
LU-SGS tests and the reconstructed steady test. Full formatting from
the pinned formatter passed. Clang-tidy's blocking policy passed for
all seven affected C++ units after rechecking the two units with the
final optional-access fixes. The advisory diagnostics were retained.
The guarded tests and experiments used 32.11 s of cumulative elapsed
time, including retries. The cumulative targeted static analysis took
110.13 s. Compilation and archive generation are outside these sums.
The native and shared-cache Forward Euler comparisons at CFL 0.50 have
identical reported fields, monitor histories and traced balances. The
driver rejects experimental checkpoint/IRS combinations and unknown
method names. The only Python changes are the excluded result-reduction
script, verified with pinned Python on the generated records. There
was no full historical CTest run, F4, checkpoint format change,
refinement campaign or full reconstructed qualification.

## Phase-two recommendation

Qualify **Scalar LU-SGS** next as an optional stationary accelerator for
the existing reconstructed residual. Its smaller local memory and
factorization cost matter, and it has demonstrated a step-size advantage
on two small QUAD constant-reconstruction grids and a favorable first
AxisParity time comparison at the same CFL. Keep ForwardEulerLocal as a
matched reference, and keep Block LU-SGS as a verified alternative for
studying source/geometry and boundary sensitivity. First compare small
reconstructed QUAD and hybrid runs at common CFL, then advance CFL only on
configurations whose raw residuals and accepted states merit it. Use a
tighter reference to separate residual-termination effects from spatial
errors. The observed block two-cycle supports investigating the wall and
Farfield increment approximations in isolation before any broad block
CFL claim. The first-order scalar limit of the sampled QUAD configurations
does not transfer to reconstructed flow.

## AxisParity refinement and CFL qualification

This is a new campaign on the reconstructed residual. The preserved
results above describe the exploratory phase, including its constant
reconstruction measurements. The new comparison uses only Rusanov,
AxisParity, no slope limiter, conservative positivity contraction,
and the existing stationary QUAD tube MMS. The analytical means, forcing
and boundary conditions are shared. Each run starts from the same
analytical cell means on that grid, and the two methods use the same
acceptance, shared assembly caching and observation history. The
convergence tolerances remain \(2\,10^{-6}\) nominal and \(10^{-7}\)
tight for all four equations, including the existing monitoring of
field change, flow change and balances.

The driver permits N=128, a 600 s internal guard and pseudo-CFL up to 64
when `forward-euler` or `scalar-lusgs` is explicitly selected. Individual
runs use lower caps recorded with their commands. The native solver,
the Block variant and the normal application keep their earlier
limits. Those implementation guards are not stability limits.
The short stratified screens use 300 updates, observe all four residuals
and stop raising the CFL after a marked loss of convergence or of
admissibility. They only select candidates. Runs to completion keep the
same stopping policy, and a wall/step limit is identified separately from
the monitor's STAGNATED or DIVERGED result.

For spatial orders, the comparison uses exact physical volume-weighted
cell means with \(2\pi r\,dx\,dr\), and independent discrete ledger
checks. For each variable and region the comparison uses weighted L1,
weighted L2 and the maximum absolute cell error. The two-grid order is
\(\log_2(E_N/E_{2N})\). The historical 10% separation test compares the
difference between nominal and tighter solutions with the smaller
of their two MMS errors, in each norm. This empirical separation
indicates when residual termination is small at the scale of the
discretization. It neither bounds the true iterative error nor proves
uniqueness. The distinction between iterative and spatial convergence
follows the [NASA Glenn verification guidance](https://www.grc.nasa.gov/www/wind/valid/tutorial/verassess.html)
and its [grid-convergence procedure](https://www.grc.nasa.gov/www/wind/valid/tutorial/spatconv.html).

### Software non-regression and F4

The full Release suite passed before and after the changes (72/72 in both
runs). An isolated Release build of `f7b7e9d` and the current native
ForwardEulerLocal driver produced text-identical conservative means,
scheduled observations and signed balances after the same 600
reconstructed N=16 iterations. The new unit check accepts CFL 64 only for
the two verification comparators and checks rejection beyond the new
ceiling and the original native ceiling.

The documented [F4 startup](AxisymmetricEulerRpaF4.md) used the same
mesh dictionary in an isolated variant, with the original DXF read-only.
The preflight produced 63,903 cells (13,653 TRI and 50,250 QUAD).
At physical CFL 0.05 the run reached the 500-step cap without a rejection
and closed all four balance checks. The output validator accepted six
snapshots; its largest scaled ledger error was \(1.06\,10^{-14}\).
The process took 24.74 s, including setup and output. This is the
prescribed startup verification. Stationary LU-SGS was not exercised
on F4. The archives and original geometry were preserved.

ASan/UBSan passed both LU-SGS suites and the reconstructed steady suite.
Exhaustive clang-format, targeted clang-tidy and Python checks cover the
affected C++ units and the reduction/plot scripts. Compilation and test
logs are retained with the case data. No commit was made.

### CFL map and numerical behavior

At N=8 the explicit method converges at CFL 0.50, 0.60, 0.75 and 1
in the promoted runs. The shorter CFL 2 test exhibits large residual
growth. At N=16 the promoted explicit method converges at CFL 0.50 and
0.60, reaches its time guard at 0.75, and stagnates at 1. At N=32 it
converges at 0.50 and stagnates at 0.60 and 0.75. At N=64 it stagnates
at 0.50 (tight run), 0.60 and 0.75; the CFL 2 screen terminates DIVERGED
after 150 accepted iterations and 14 rejections. The CFL 1 screen there
shows rapid residual growth.

The scalar iteration converges at CFL 4 on all five sampled levels,
including N=128. CFL 6 converges on N=8 through 64, but its relative
performance deteriorates at the finer levels. CFL 8 converges on N=8.
On N=16 it stagnates after 5,000 iterations, with no candidate rejection.
At iterations 4,998–5,000 the maximum component differences between
fields exceed 0.10 even at lag two; the oscillatory plateau is distinct
from the confirmed block two-cycle in the earlier study. On N=32 and
N=64 CFL 8 the respective 300-step raw maximum growth factors are
about 2,650 and 21,300. N=8 and 16 screens at CFL 16 show still stronger
growth and require admissibility halvings. The tested interval stopped
at that point or earlier rather than adding CFL 32 and 64 failures.
There is no claim of a sharp or monotone CFL boundary.

For N=64, the stagnating explicit CFL 0.50 case ends with
\(\max |R_i|/V_i \simeq 1.20\,10^{-3}\) for energy in the state normalized
by the MMS scales. Its largest density and energy residuals are in the
first radial row near \(x=0.8984\). The analog at CFL 0.75 peaks farther
downstream in the same row. The cases remain admissible, so those
observations isolate a failure of stationary residual contraction from
positivity failure. They do not establish which term in the linearization
limits damping.

![Four raw residual histories at N=32](figures/axisparity-residuals.svg)

![Fine-grid residual behavior versus CFL](figures/axisparity-fine-cfl.svg)

### Stationary fields and spatial accuracy

The tight Scalar runs at CFL 4 converged with the following iteration counts.
Degrees of freedom count the four conservative variables per cell. All these
runs had zero rejections, zero observed inadmissible reconstruction points
and zero activated contractions. Their independently traced signed global
balances are below \(5.8\,10^{-9}\) in absolute value, and the ledger closure
defects are at most \(7.5\,10^{-16}\) in the MMS units.

| N | Cells | Degrees of freedom | Scalar iterations | Scalar solver wall, single run (s) | FE tight outcome |
| ---: | ---: | ---: | ---: | ---: | --- |
| 8 | 64 | 256 | 225 | 0.0830 | CFL 0.50, 1,900 iterations |
| 16 | 256 | 1,024 | 375 | 0.331 | CFL 0.50, 7,975 iterations |
| 32 | 1,024 | 4,096 | 725 | 1.850 | CFL 0.50, 46,425 iterations |
| 64 | 4,096 | 16,384 | 1,325 | 11.64 | CFL 0.25, 50,674 iterations at wall limit |
| 128 | 16,384 | 65,536 | 2,525 | 110.32 | Not attempted |

The timings in this table document the cost of the tight jobs, which used
different cores. Only the repeated, controlled results below are used
as performance comparisons.

The largest FE-to-Scalar difference among all tight converged pairs
at N=8, 16 and 32 is respectively 0.00301%, 0.00639% and 0.0275% of the
smaller corresponding MMS error, over all variables, nonempty regions
and norms. Nominal-to-tight differences stay below 0.571% for FE and
0.277% for Scalar on those grids. The solutions agree at the measured
spatial-error scale. On the matched 16-to-32 pair the global L1 orders
are 1.95–2.06, L2 1.88–2.10 and L∞ 1.47–1.85 for both methods. This
supports preservation of the observed orders on the matched grids.
The stronger reduction in maximum errors varies by variable; an
unqualified claim of second order in all norms would exceed the data.

For Scalar beyond N=32, the regional nominal-to-tight indicator reaches
4.37% on N=64 and 9.61% on N=128. The global indicators are 0.489% and
1.70%. The 10% historical separation criterion still passes, with a much
smaller region-by-region margin at N=128. The measured global
orders below are Scalar-only at the two finest pairs. The density
maximum error is at the downstream outer corner on both fine grids,
with errors \(2.44\,10^{-5}\) and \(1.29\,10^{-5}\). This locates the
maximum but does not identify a boundary-discretization cause. The
observations do not establish a paired FE order beyond N=32.

| Global scalar component | N=32→64 L1 / L2 / L∞ | N=64→128 L1 / L2 / L∞ |
| --- | ---: | ---: |
| Density | 1.62 / 1.36 / 0.40 | 1.79 / 1.49 / 0.92 |
| Axial momentum | 2.04 / 1.92 / 1.61 | 2.08 / 1.93 / 1.55 |
| Radial momentum | 2.08 / 2.07 / 1.85 | 2.06 / 2.07 / 1.77 |
| Total energy density | 2.01 / 2.09 / 1.67 | 2.01 / 2.06 / 1.62 |

On N=64 the FE run at CFL 0.25 reached its 380 s guard with maximum
energy residual \(1.156\,10^{-7}\), above the tight threshold. The N=64
CFL 0.35 run reached its 230 s nominal guard with a maximum energy
residual of \(1.57\,10^{-5}\), and two performance repetitions were
stopped when the reference run failed its convergence gate. A diagnostic
comparison of the incomplete CFL 0.25 field with the tight scalar
solution gives a largest regional ratio of 0.264% and a global ratio of
0.0301%. The incomplete FE field is excluded from the order and
speedup calculations. No broader stability inference is made from
either guard event.

![MMS spatial errors from tight solutions](figures/axisparity-spatial.svg)

### Performance at shared and individually selected CFL

The retained timing runs use the same uninstrumented Release executable
on logical CPU 4, one measured solve at a time, with the method order
reversed for the second repetition. Other independently pinned jobs
could share the processor package. We keep the variability in the
measurements rather than removing individual samples. Every table entry
uses three converged trials and fields were identical between repetitions
at a fixed configuration. The timing window includes iteration and
scheduled observations. End-to-end wall time in the archive additionally
includes mesh, analytical reference, final tracing and output.

| N | Method | CFL | Iterations | Median [min, max] (s) | Standard deviation / median | Median ms / step |
| ---: | --- | ---: | ---: | --- | ---: | ---: |
| 8 | FE | 0.50 | 1,375 | 0.516 [0.510, 0.519] | 0.69% | 0.375 |
| 8 | Scalar | 0.50 | 900 | 0.361 [0.335, 0.362] | 3.44% | 0.401 |
| 8 | FE | 0.60 | 1,325 | 0.494 [0.493, 0.498] | 0.40% | 0.373 |
| 8 | Scalar | 6 | 150 | 0.0555 [0.0555, 0.0565] | 0.85% | 0.370 |
| 16 | FE | 0.50 | 5,600 | 4.807 [4.771, 4.910] | 1.22% | 0.858 |
| 16 | Scalar | 0.50 | 2,100 | 1.963 [1.961, 1.996] | 0.82% | 0.935 |
| 16 | Scalar | 6 | 275 | 0.272 [0.243, 0.274] | 5.16% | 0.988 |
| 32 | FE | 0.50 | 26,825 | 60.232 [59.608, 60.383] | 0.56% | 2.245 |
| 32 | Scalar | 0.50 | 4,050 | 16.705 [10.314, 16.866] | 18.26% | 4.125 |
| 32 | Scalar | 4 | 500 | 2.083 [1.276, 2.083] | 18.25% | 4.165 |
| 32 | Scalar | 6 | 625 | 2.603 [1.596, 2.607] | 18.26% | 4.164 |
| 64 | Scalar | 4 | 725 | 6.401 [6.398, 6.435] | 0.26% | 8.829 |

At common CFL 0.50, the median speedup is 1.43×, 2.45× and 3.61×
on N=8, 16 and 32. Comparing the tested fastest settings at matched
convergence criteria gives 8.90×, 17.69× and 28.92×. The rankings
survive the full spreads of the repeated observations. The Scalar
N=32 timings have a pronounced split even though iteration counts
and fields match exactly. Its cause was not measured, and the reported
precision should not obscure this spread. For N=64 the triplicate
6.40 s scalar result describes a converged solve. The incomplete FE
runs yield no converged denominator for a speed ratio. The N=128 result
extends the scalar accuracy study and is not a repeated timing.

The 500-iteration N=32 instrumented pair at common CFL 0.50 separately
accounts for the following elapsed times, in seconds. Each method
assembled 501 physical residuals. The boundary and reconstruction
breakdowns are subsets of the total physical assembly. Assembly of
the accepted candidate is the normal assembly for the next update.

| Profile piece (s) | FE | Scalar LU-SGS |
| --- | ---: | ---: |
| Physical assembly | 1.060 | 1.057 |
| Reconstruction within assembly | 0.0139 | 0.0140 |
| Boundary flux within assembly | 0.364 | 0.363 |
| Positivity within assembly | 0.0795 | 0.0792 |
| Implicit construction and RHS scaling | — | 0.1549 |
| Diagonal preparation | — | 0.00037 |
| Forward sweep | — | 0.00527 |
| Backward sweep | — | 0.00532 |
| Candidate controls outside assembly | 0.0605 | 0.0590 |

Monitoring is in the solver time, together with the local-step update,
loop and output overhead. This profile does not infer a separate
portable hardware time for monitoring. The dominant added cost in the
profile is constructing the implicit operator. The strong timing
benefit comes from fewer stationary iterations, especially at the
larger converged pseudo-CFLs.

![Solver time by number of cells and pseudo-CFL](figures/axisparity-performance.svg)

### Reproduction and decision

For a standalone run of the qualified scalar setting on N=32, build the
existing Release MMS target with the pinned tools, and run from the
repository root:

~~~bash
source tools/quality-versions.sh
build="$quality_dir/build/gcc-release"
"$cmake_dir/bin/cmake" --build "$build" --target cfd_axisymmetric_euler_mms
timeout --kill-after=3s 132s "$build/cfd_axisymmetric_euler_mms" \
    steady axis 32 quad parity 4 1e-7 100000 120 exact \
    --steady-method scalar-lusgs --positivity contraction --limiter none --timings off
~~~

For the matched tight FE reference use CFL `0.5` and
`--steady-method forward-euler`. The archive at
`output/verification/euler-scalar-axisparity.D3AOClis/` gives all guarded
commands, cell fields and phase logs, numerical budgets, signed balances,
norms by component and region, orders, timing statistics and hashes.
It keeps stopped runs separate from normal convergence. The figures
are regenerated from those records. The 116 archived MMS invocations
used 1,896.38 process wall seconds in aggregate, including concurrent
probes, cancelled replays and driver overhead. That sum is distinct
from campaign wall time. The documented F4 startup is additional.

**Decision.** Retain Scalar LU-SGS as the implicit reference **for the
stationary AxisParity QUAD MMS qualification**, with CFL 4 as the
cross-grid setting supported by the widest evidence. This separates
the operational robustness choice from the fastest measured setting on
N=8 and 16, where CFL 6 is faster. Keep native ForwardEulerLocal as an
independent reference. The data support time acceleration growing over
the matched grids and extend scalar-only spatial verification to
16,384 cells. Establish a tighter fine-grid comparator and the cause of
the downstream density error before making a general spatial-order or
accuracy claim. Extend the next study to geometry and boundary
sensitivity on non-QUAD meshes, then to relevant nonsmooth cases.
Neither this smooth MMS nor the F4 startup establishes a production
default for the full Euler solver.
