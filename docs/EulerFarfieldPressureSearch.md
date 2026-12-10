# Euler farfield pressure search

The reference is the first Farfield optimization, including the prepared
wave curves, cached bisection endpoints and reuse of the evaluated trace.
The current change accelerates the search inside the exact normal
Riemann boundary closure. Its physical equations, final sampling and
spectral bound are those of the established implementation. See the
[boundary formulation](AxisymmetricEulerFarfield.md), [first optimization](EulerFarfieldPerformance.md)
and [steady measurement protocol](AxisymmetricEulerSteadyPerformance.md).

## Bracketing and solution

Let \(p_k,\rho_k,a_k,u_k\) denote the pressure, density, sound speed and
normal velocity on side \(k\). The pressure solves
\[
  F(p) = f_L(p) + f_R(p) + u_R-u_L = 0 .
\]
Each wave function is strictly increasing on positive pressures. In
\(z=\log p\), let \(p_-=\min(p_L,p_R)\), \(p_+=\max(p_L,p_R)\).
For distinct initial pressures, a negative residual at \(p_-\) and a
positive one at \(p_+\) enclose a mixed wave. Bracket selection uses the
computed finite signs. At a side-pressure root the zero value resolves
the search directly. A positive residual at \(p_-\) puts the root below
both pressures. A negative residual at \(p_+\) puts it above both.
In these cases and with equal side pressures, the full lower bound and
the historical upper-bound doubling are available. The program still
checks for vacuum before a search and reports unrepresentable
pressures explicitly.

With \(A=2/((\gamma+1)\rho_k)\), \(B=(\gamma-1)p_k/(\gamma+1)\)
and \(k=(\gamma-1)/(2\gamma)\), the contributions to \(G'(z)\),
where \(G(z)=F(e^z)\), are
\[
\begin{aligned}
  p f'_k(p) &= \frac{a_k}{\gamma}\exp(k(z-\log p_k)),
      && p\le p_k,\\
  p f'_k(p) &= p\sqrt{\frac{A}{p+B}}\left(1-\frac{p-p_k}{2(p+B)}\right),
      &&p>p_k.
\end{aligned}
\]
The rarefaction expression follows by differentiating the power of
\(p/p_k\). The shock expression comes from the product of the
pressure jump and the square-root factor. Both are positive and tend
to \(a_k/\gamma\) at the wave switch when \(a_k^2=\gamma p_k/\rho_k\).
The input sound speed is rounded by the existing double-precision EOS.
Forty-two logarithmic derivatives and six one-sided wave joins were
also checked by differentiating independently in 85-decimal arithmetic.

The accelerated solver proceeds as follows.

1. Attempt Newton only on a verified strict mixed bracket. The value
   and slope share the exponential and square-root factors of each wave.
   The rarefaction derivative uses (1+\operatorname{expm1}\) near zero
   and a direct exponential where that sum would cancel.
2. Use a midpoint if the proposal is nonfinite, lands on an endpoint,
   or leaves the active bracket. A Newton step that shrinks the bracket
   by less than one quarter also triggers a midpoint on the next pass.
3. A correction below four double epsilons in log pressure only
   triggers an extra verification. A representable candidate is accepted
   if its residual is zero or if an adjacent representable pressure
   verifies the other sign. Both logarithms must stay within the original
   mixed bracket, even if rounding puts one outside the active bracket.
   Select the smaller residual magnitude with the existing high-pressure
   tie convention.
4. After 24 accelerated passes, continue with the full historical budget
   of 128 bisection passes. Outside a mixed bracket use bisection directly.
   The exact-zero, adjacent-double and log-stagnation criteria remain
   in force. There is no new tolerance on the residual.

The wave evaluation, signed bracket, Newton and bisection are internal
to the Farfield implementation. Persistent state, allocations per flux
call, product counters and input options are unnecessary.

## Kernel comparisons

The timing protocol is the same as in the first optimization. Each
program warms up for two traversals of each deck, then times four
batches of 160 traversals. Two process orders give eight measures per
variant and deck. The program consumes the returned flux and wave
bound in a checksum. The 16 constructed pairs and the 64 recorded
QUAD N=16 MMS traces are identical to the earlier benchmark. The
instrumented runs are separate from these reference timings.

| Stage | Constructed median (µs/call) | Recorded MMS median (µs/call) | MMS range (µs/call) | MMS search passes mean / median / max | MMS curve evaluations per call |
| --- | ---: | ---: | ---: | --- | ---: |
| Historical bracket, first optimization | 11.50 | 15.07 | 15.05–15.08 | 62.50 / 62.5 / 63 | 129.00 |
| Side-pressure bracket with bisection | 11.16 | 11.36 | 11.35–11.37 | 43.27 / 44 / 45 | 90.53 |
| Guarded Newton on the signed mixed bracket | 11.21 | 4.20 | 4.19–4.21 | 8.39 / 3 / 21 | 29.09 |

On the captured traces the narrowed bisection reduces kernel time by
24.6%. Guarded Newton gives a further 63.1% reduction, for 72.2%
relative to the first optimization. The constructed median is 0.46%
higher than narrowed bisection and still 2.6% below the earlier
optimized implementation. The observed constructed ranges for the
narrow and retained methods overlap (11.14–15.89 and 11.20–12.42 µs).
The separate cumulative comparison also uses the original kernel binary
from before the first optimization. Its recorded MMS median fell from
23.13 to 4.19 µs in that direct comparison, a cumulative reduction
of 81.9%.

Disposable timers isolate the root search and bracket construction.
The pressure-search timings below group the constructed and recorded
decks by the two actual waves. They include counter and timing overhead.
The bracket timer is nested inside the root timer and is about
0.21–0.22 µs per mixed call across the three variants. Counts include
the final two wave evaluations for contact speed and the final stopping
check where it occurs.

| Wave pair | Earlier root (µs/call) | Narrowed bisection (µs/call) | Retained search (µs/call) |
| --- | ---: | ---: | ---: |
| Two expansive waves | 15.19 | 15.06 | 15.09 |
| One compressive and one expansive wave | 14.13 | 10.52 | 4.06 |
| Two compressive waves | 13.42 | 13.35 | 12.94 |
| At least one wave of zero strength | 0.24 | 0.24 | 0.25 |

All 64 MMS pairs have strict mixed brackets. In the repeated mixed
calls, 1,610 of 22,540 reached the bisection continuation after the
Newton budget. A sign bracket and full bisection are useful on difficult
mixed states even with acceleration. Two-shock and two-rarefaction calls
do not benefit materially from the narrowed interval. The equal-pressure
equilibrium and contact still take the endpoint return. The extra sign
probe in two-rarefaction data with distinct pressures can add wave
evaluations without narrowing the initial bracket.

The earlier experimental variants allowed Newton outside a mixed bracket
or required the final double pair to remain inside the active interval.
They are retained as evidence only. Allowing Newton in both same-wave
regimes did not improve those regimes materially, and increased the
measured pressure error of the closest-to-vacuum test. Requiring both
rounded probes to stay in the active, narrowed interval led to more
falling back to bisection even when the original bracket still admitted
an independently signed last-bit pair.

## Independent numerical comparison

The verification-only comparator uses mpmath 1.3.0 at 85 decimal digits.
It starts with the literal rounded EOS and projected normal states and
proves both signs before independently bisecting in linear pressure.
It separately constructs the star states, the entropy trace, physical
flux, Mach and spectral bound. For a stationary contact it permits the
two physical traces while checking the common flux. It does not import
the production wave evaluation or use the previous pressure result as
the correctness oracle.

The preselected pressure checks use 5e-14 relative error and a
long-double conditioning allowance proportional to the characteristic
velocity scale divided by \(G'(z)\). Subnormal pressure can instead
use one double step. Each state and flux component is compared using
its characteristic dimensional scale, with a 5e-13 ordinary
threshold and a conditioning allowance close to vacuum. A subnormal
component may instead use its own storage quantization allowance.
The norm of the pressure residual is scaled by the sum of magnitude of
velocity and acoustic terms. The Mach regime needs to match, with a
tie allowance at zero and the two sonic endpoints. Speed bounds are
compared independently with the physical characteristic and shock
speeds, allowing rounding at their scale.

All 565 valid records and five asserted error records pass. The latter
preserve the exception types and messages. The 64 MMS pressures all
round to the same double as the independent reference, with a maximum
observed relative pressure error of 1.10e-16 and normalized residual
of 1.48e-17. Apart from the closest-to-vacuum and denormal endpoint
cases, the maximum relative pressure error on the full retained deck
is 1.77e-16 and the maximum is one ULP. Near vacuum the star pressure is
about 1e-49. The maximum relative error is 4.84e-13 (2,550 double ULP),
the same as the reference implementation and consistent with amplification
of the rounding in the wave sum. The denormal test has a resolvable pressure
but coarse total-energy quantization, checked separately. For the other
states the maximum normalized trace-state and flux errors are 1.94e-16
and 1.69e-16. The largest Mach error is 6.25e-16. No sampled regime
changed. The largest relative shortfall against the continuous spectral
reference is 1.80e-17. The internal upward rounding and the set of
spectral candidates remain in force.

A unit regression adds a known side-pressure transition and perturbations
of the normal velocity on either side, plus an adjacent-pressure near
contact. The preceding unit and benchmark cases cover rarefaction near
vacuum, unsupported vacuum data, incoming shocks under supersonic
interior conditions, sonic transitions, oblique normals and extreme
scales.

## Fixed and converged steady calculations

The build uses GCC 15.2.0 at `-O3 -DNDEBUG` on the same Lenovo Legion
5 i7-13650HX workstation, with the observed `powersave` governor and
ordinary scheduling. The solver cases use Rusanov, axis-parity
reconstruction, positivity contraction, no slope limiter, local
Euler/Jacobi and CFL 0.50. The 500-step trials have 501 complete
assemblies and no rejected trial. Loop timing excludes setup and file
output. Two opposite process orders per variant and clock setting are
included in the reported medians. Original binaries were remeasured
alongside the intermediate prototype, while the two optimized final
binaries were remeasured together.

| QUAD N | Loop wall with clocks off (original / previous / current, s) | Current vs previous | Current vs original | Assembly with clocks on (original / previous / current, ms/call) |
| ---: | --- | ---: | ---: | --- |
| 8 | 0.426 / 0.298 / 0.184 | −38.0% | −56.7% | 0.845 / 0.584 / 0.359 |
| 16 | 0.936 / 0.686 / 0.407 | −40.7% | −56.6% | 1.847 / 1.333 / 0.779 |
| 32 | 2.248 / 1.736 / 1.123 | −35.3% | −50.0% | 4.373 / 3.342 / 2.119 |

Without internal clocks, the current milliseconds per iteration are
0.369, 0.813 and 2.247, or 5.76, 3.18 and 2.19 µs per cell per iteration.
The fixed sequences measure work per iteration. A separate small
converged QUAD N=8 case reaches the same nominal convergence decision
at 1,375 steps in both versions with the nominal 2e-6 threshold. Its loop takes 0.805 → 0.487 s in that
pair, with changes below 1.4e-15 in every stored conservative component
and ledger closure below 1.9e-16. All twelve global MMS error norms
agree at relative 1e-9, including energy \(L_2=7.630\times10^{-4}\)
to the shown precision. This is a check on a small case initialized
from analytical averages.

In the 500-step runs the largest field difference normalized by its
component maximum is 7.31e-15. The difference in the largest recorded
cell residual across observations reaches 2.22e-13 in normalized
units. The four balance differences are below 3.56e-15. Positivity
activation, minimum coefficient, rejection counts and final observation
indices agree across versions. These are differences in floating-point
trajectories even though the stationary equations and monitor thresholds
are unchanged.

## Checkpoints

The v2 format and the represented model and numerical options are
unchanged. A checkpoint from the old algorithm stays readable.
The mixed-bracket/Newton change alters the continuation trajectory at
roundoff in the verified environment. On a copied QUAD N=32 checkpoint
the two executables completed 25 steps from 5,500 to 5,525. Their largest
absolute conservative-state difference is 8.89e-16 and the new files
differ. The archive at iteration 5,500 is preserved. The current build
also reproduced its own 500-step QUAD 8 output byte for byte after a
475 + 25 split. Exact restart here refers to a fixed implementation and
numerical environment. Explicit initialization remains available when
starting a distinct convergence campaign with a fresh monitor.

## Source references for continuation

| Farfield implementation | Git source with the stationary measurement driver | Archived executable |
| --- | --- | --- |
| Initial log-pressure bisection from `541503e` | `c603b743fb58` | `euler-farfield-performance.B1115uKc/mms-baseline` |
| Optimized log-pressure bisection | `7451e4ba3237` | `euler-farfield-root.MEHrcTKd/mms-wide` |
| Signed mixed bracket and safeguarded Newton | The commit adding this report | `euler-farfield-root.MEHrcTKd/mms-retained` |

The stationary QUAD N=32 checkpoint at 5,500 was produced with the
first row's numerical implementation and the stationary measurement
driver, in the recorded GCC 15.2 Release environment. Its case and
convergence configuration are recorded in the historical replay
recipe, and its SHA-256 is
`b6528e6356acecc984caf24f57f9051ad99e2530e1b290fe521422129d2883ce`.
Use the recorded historical executable and environment to continue
that trajectory. The second row matched the original executable
byte for byte on the tested 25-step continuation. The third row
reads the same v2 checkpoint and preserves its recorded convergence
settings, but changes the trajectory at roundoff on that test.
The original file remains the record of the interrupted campaign.

## Reproduction and decision

The local archive `output/verification/euler-farfield-root.MEHrcTKd/`
contains the reference and retained sources and executables, verified
trace deck, intermediate variants, precision and trajectory data,
quality logs and a SHA-256 manifest. The source of the precise
input checkpoints and the previous archive were hash-verified.

For a Release build configured with `BUILD_VERIFICATION=ON`, the
benchmark and solver targets are `cfd_euler_farfield_performance` and
`cfd_axisymmetric_euler_mms`. Use a new directory for the output and
a time guard for each series.

```bash
ref=output/verification/euler-farfield-root.MEHrcTKd
build=.quality-tools/build/gcc-release
timeout --kill-after=.5s 5s "$ref/bench-wide" time 160 4 "$ref/quad16-traces.txt"
timeout --kill-after=.5s 5s "$build/cfd_euler_farfield_performance" time 160 4 "$ref/quad16-traces.txt"
out=$(mktemp -d output/verification/farfield-pressure-replay.XXXXXXXX)
timeout --kill-after=.5s 8s "$build/cfd_axisymmetric_euler_mms" \
  steady axis 16 quad parity .5 2e-6 60000 40 exact --positivity contraction \
  --timings off --stop-after 500 --checkpoint "$out/quad16.chk"
```

The archive's `retained-ab.sh`, `independent.py`, `derivatives.py` and
`reduce.py` describe the whole-solver, high-precision and reduction
checks. The guarded checks used 97.59 s total. Static analysis used a
separate 4.51 s. Release passed
the six targeted suites and Clang 23.1.7 ASan/UBSan passed five suites
and the 570-record comparator with the existing leak-check setting.
The exhaustive formatting check and strict clang-tidy for both changed
translation units passed. The full test suite, general MMS campaigns
and F4 were not run.

Retain the signed side-pressure bracket with Newton restricted to it
and bounded bisection available throughout. The original timing screen
asked for a lower median on both decks. The retained build misses that
stronger criterion by 0.46% on the constructed deck, with overlapping
observed ranges. Its 63.1% further reduction on recorded traces and the
measured whole-solver gains justify the mixed-only accelerator. The
separate all-regime prototype is rejected. Keep the two-branch
formulas, representation-based stopping and v2 checkpoint format.
