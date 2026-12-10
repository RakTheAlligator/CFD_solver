# Euler farfield CPU performance

The reference is `541503e` with the local stationary MMS profiling driver.
The experiment targets the exact normal Riemann closure used by Farfield.
It retains log-pressure bisection, the adjacent-double stopping rule,
the physical flux at the sample and the existing spectral bound. The
boundary inputs and the handling of inadmissible data retain their
public contracts. See the [farfield formulation](AxisymmetricEulerFarfield.md)
and [steady baseline](AxisymmetricEulerSteadyPerformance.md).

## Changes and measurements by step

The benchmark uses 16 constructed pairs and 64 recorded boundary traces of
the QUAD N=16 stationary MMS. The traces were drawn from four assemblies
in the fixed 500-step run, covering both ends of the tube. The constructed
pairs cover uniform states, stationary contacts, subsonic inflow and
outflow, supersonic states, both signs of pressure jump, a strong entering
shock, symmetric compression and expansion, near-vacuum expansion and
oblique normals. The deck is prepared outside the timed interval. Each
process warms up with two traversals and records four batches of 160
traversals. Each pair of process orders is reversed for the second
measurement. A checksum depends on the returned flux and wave bound.
The numbers are medians, with the full observed ranges in parentheses.

| Kernel stage | Constructed pairs (µs/call) | Recorded MMS (µs/call) |
| --- | ---: | ---: |
| Historical | 17.72 (17.69–22.85) | 23.14 (23.13–23.19) |
| Prepare both wave curves once | 13.80 (13.79–18.48) | 18.98 (18.96–19.01) |
| Also retain evaluated bracket endpoints | 11.52 (11.51–13.05) | 15.11 (15.10–15.12) |
| Also reuse the evaluated sample (paired with bracket stage) | 11.50 (11.49–14.49) | 15.08 (15.06–16.04) |
| Prototype with eager exterior preparation (paired with final) | 11.33 (11.29–14.09) | 14.90 (14.89–14.93) |

The curve stage preserves the expressions for compression and expansion.
It prepares the starting pressure logarithms and the gamma, density
and sound-speed factors in two call-local curve records. The bracket
retains the wave sum and rounded pressure at each endpoint. Each step
replaces one endpoint, so only that endpoint needs a new conversion.
The initial bracket bounds, direction of each update and selection of the
endpoint by the smaller wave-sum magnitude are preserved. The first
two stages reduced the median for the recorded deck by about 18% and a
further 20%, respectively. The sample stage passes the already evaluated
primitive state and its normal velocity to the shared physical flux
helper. This also supplies the Mach and characteristic bound from the
same normal velocity. The separately timed median difference for this
stage was 0.4% on the recorded deck, with overlapping ranges. The code
change removes a duplicate evaluation and retains the flux checks.

There is no persistent storage per group or face in the retained path.
The local curve records contain five additional `long double` values
per side and borrow the two normal states of the call. The bracket
retains two rounded pressures and the two wave sums. The interface makes
no allocations on a valid call.

An exterior prescribed by the current boundary data is immutable. Its
EOS state can be prepared by group, but the normal and tangential
projections and the derived Riemann data depend on the face. The measured
eager prototype stored both the projection and curve coefficients
(160 bytes per prepared face on this platform). It shortened valid
recorded calls by about 1.1% relative to the 15.08 µs median in the
matching final-build comparison. It would also require preserving the
public ordering of EOS/compatibility checks, or deliberately moving
some failures to setup. Preparation is omitted from production. A future
time-dependent exterior would require a distinct lifetime contract.

In the final direct original/final comparison the MMS median was
23.15 → 15.06 µs (35% less wall time per call). The constructed deck
gave 18.17 → 11.51 µs (37% less) with wider dispersion. The first and
last timed processes for each version are separate from the instrumented
observations below.

## Phase and wave work

A disposable translation unit records aggregate calls and optional
nested durations. The phase experiment used 8,160 calls on the combined
deck, including warm-up. These durations include instrumentation
overhead, especially for the frequently timed wave curves. The root
timer includes the wave evaluations it invokes; the wave timer includes
the two additional evaluations used for contact speed. Values from
these timers should not be added together or used as reference timings.

| Phase | Original (ms) | Final (ms) |
| --- | ---: | ---: |
| Whole kernel | 227.76 | 162.44 |
| Public argument validation | 0.18 | 0.19 |
| Interior EOS | 0.66 | 0.62 |
| Exterior conversion and EOS | 1.57 | 1.53 |
| Normal/tangential projection | 0.36 | 0.38 |
| Pressure root | 214.18 | 149.34 |
| Wave curves | 131.02 | 93.49 |
| Both star states | 2.87 | 3.02 |
| Riemann sampling | 0.30 | 0.30 |
| Conversion and EOS for the sample | 1.75 | 1.71 |
| Mach and spectral bound | 0.54 | 0.52 |
| Physical flux and any repeated EOS | 0.80 | 0.24 |

The fixed sequences below used only one clock interval per Farfield call
to measure its share of total assembly and counters to track root work.
At N=16 those counters record 32,064 Farfield calls and 2,008,845
bisection passes in both builds. Curve evaluations drop from 4,338,392
to 4,146,028. The average is about 62.65 bisection passes per call, with
roughly six fewer curve evaluations per call in the final build.
The bisection count includes the stopping check. There were no kernel
hardware counters in this experiment. The previous `perf` permission
restriction was retained together with the workstation settings.

## Full steady solver

Rusanov, parity reconstruction, positivity contraction, no slope
limiter, explicit local Euler/Jacobi and CFL 0.50 were held fixed.
Each comparison used the same compiler, build flags, mesh, initialization
and 500 accepted iterations followed by a controlled pause. The caller
assembled the initial field and each accepted candidate, giving 501
assemblies in each run, with zero rejections. Loop times exclude setup,
checkpoint publication and post-processing. Two original/final pairs
per cell count and clock setting were run in opposite orders. Durations
are medians; the source CSV includes minima and maxima.

| QUAD N | Loop wall, clocks off (s) | Reduction | Time per cell per iteration (µs) | Assembly, clocks on (ms/call) | Farfield as % of assembly, separate trace |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 0.425 → 0.299 | 29.5% | 13.27 → 9.35 | 0.855 → 0.586 | 89.6 → 84.6 |
| 16 | 0.943 → 0.679 | 28.0% | 7.37 → 5.30 | 1.861 → 1.333 | 81.3 → 73.6 |
| 32 | 2.269 → 1.746 | 23.1% | 4.43 → 3.41 | 4.396 → 3.353 | 68.8 → 58.4 |

The median process times with internal clocks disabled, including setup
and checkpoint output, were 0.430 → 0.305 s, 0.960 → 0.700 s and
2.325 → 1.790 s. With the solver's clocks enabled, loop walls were
0.433 → 0.298 s, 0.949 → 0.684 s and 2.266 → 1.743 s. The separate
Farfield-only trace accumulated 0.387 → 0.250 s, 0.763 → 0.494 s and
1.529 → 0.979 s, respectively. All compared checkpoints match the
historical 500-step files byte for byte, including the fields,
residuals, convergence-monitor state and the four balances. Archived
largest cell residuals at the pause are 2.53e-4, 1.58e-3 and 7.43e-4;
the balances in the archive are current stationary diagnostics at
that observation. These measurements reflect fixed iteration
sequences on these tubes. They do not measure time to convergence,
and the fractions depend on the boundary-to-cell ratio.

## Numerical equivalence and continuation

The bit comparator serializes the four conservative trace components,
four flux components, Mach and spectral bound individually as double
bit patterns and records the regime. It also compares exception types
and messages. The 570 records include the two benchmark decks and
additional pressure-ratio/normal-reversal cases, denormal and rescaled
pressures, incompatible boundary data, invalid cell states and the
vacuum contract. All records from the final GCC build match the original.
The independent exact-invariant regression evaluates the expected
density and pressure in a symmetric double rarefaction with finite
positive star pressure close to vacuum. Existing tests also exercise
incoming strong shocks, extreme scales, sonic transitions, contacts and
nonrepresentable EOS input.

The previously paused QUAD N=32 checkpoint at iteration 5,500 was
hash-verified and copied to the new evidence directory. Exact restart
was exercised for 25 more accepted iterations separately with the
historical and final executables. The two outputs at 5,525 match byte
for byte. This verifies compatibility for the tested snapshot, builds
and Linux floating-point environment. It gives no cross-platform or
cross-version trajectory guarantee. The historical checkpoint remains
the original scientific record.

## Reproduction and validation

The workstation was a Lenovo Legion 5 15IRX10 with an i7-13650HX
(6 P-cores, 8 E-cores), Ubuntu 26.04, kernel 7.0.0-44-generic.
Measurements used serial invocations, normal scheduling, the observed
`powersave` governor and GCC 15.2.0 Release at `-O3 -DNDEBUG`.
No affinity control was used. No P-core/E-core attribution or cache
counter is included. Timings and dispersion are specific to this
setup and the tested workloads.

The local archive `output/verification/euler-farfield-performance.B1115uKc/`
contains the reference executable and source, the staged variants, the
trace deck, build and run recipes, raw repeat timings, checkpoint copies,
quality logs and SHA-256 manifest. The detailed tables are in
`kernel-results.csv`, `solver-results.csv` and `farfield-cost.csv`.
The historical profiling archive passed its SHA-256 manifest.

From a Release build with `BUILD_VERIFICATION=ON`, run the benchmark
driver against the recorded deck. Use two processes in each order
for the original/final pair, with a fresh directory for output. For
example:

```bash
ref=output/verification/euler-farfield-performance.B1115uKc
build=.quality-tools/build/gcc-release
timeout --kill-after=.5s 5s "$ref/bench-original" time 160 4 "$ref/quad16-traces.txt"
timeout --kill-after=.5s 5s "$build/cfd_euler_farfield_performance" time 160 4 "$ref/quad16-traces.txt"
out=$(mktemp -d output/verification/farfield-replay.XXXXXXXX)
timeout --kill-after=.5s 6s "$build/cfd_axisymmetric_euler_mms" \
  steady axis 16 quad parity .5 2e-6 60000 40 exact --positivity contraction \
  --timings off --stop-after 500 --checkpoint "$out/quad16.chk"
```

The guarded numerical, performance and targeted verification commands
used 99.86 s in aggregate. The GCC Release tests passed 6/6
(Farfield, checkpoint, Euler, spatial, steady and reconstructed steady).
The Clang 23.1.7 ASan/UBSan tests passed 5/5, omitting the separate longer
steady test, and the 570-record comparator ran successfully under those
sanitizers. Leak detection follows the repository's existing Gmsh
configuration. The full formatting check passed. The pinned clang-tidy
policy passed for the changed production file, regression test and
benchmark driver, retaining advisory diagnostics. Full CTest, historical
MMS convergence campaigns and F4 were outside the validation scope.

## Further pressure-root acceleration

Pressure search remains the largest measured cost. On all 64 captured
MMS pairs the final star pressure lies between the two initial
pressures, with one compressive branch and one expansive branch. A
signed bracket check at both initial pressures is therefore the first
algorithmic experiment to prioritize. It could sharply reduce the
starting log interval on these traces, falling back to the full bracket
when those endpoint evaluations do not enclose the root. A shorter
bracket can alter rounding even with the existing stopping rule.

A Riemann pressure estimate can seed a bracketed Newton iteration in
a separate experiment. It should retain the sign bracket, reject
nonfinite or out-of-bracket proposals and continue by bisection when
the Newton step fails. A closed-form two-rarefaction root applies
only for a pressure below both side pressures. Its numerator is
the difference of the vacuum threshold and the velocity separation,
so cancellation close to vacuum needs explicit treatment. That
branch would not accelerate the captured mixed-wave pairs. Any of
these changes needs a separate numerical comparison of extreme
states, wave classifications, spectral bounds and restart trajectories.
The present measurements justify investigating a tighter verified
initial bracket, with no measured gain yet for a new root algorithm.
