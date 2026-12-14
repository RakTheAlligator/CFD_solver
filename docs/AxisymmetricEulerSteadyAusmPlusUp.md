# Stationary AUSM+-up qualification

**Decision B.** AUSM+-up is a candidate for an explicitly experimental
stationary selection in the tested ForwardEulerLocal configurations.
Scalar LU-SGS with an AUSM+-up residual remains a pilot combination.
The smooth manufactured problem and the aligned constant-reconstruction
shocks support that decision. The nozzle, reconstructed shocks and the
weak-Mach control delimit its scope. The configuration catalogue and
continuation formats still exclude AUSM+-up.

## Operator and numerical contracts

The MMS, CDV and aligned shock pilots accept
`--flux ausm-plus-up --ausm-reference-mach M`. They use the existing
`SteadyExperiment` with the shared Euler spatial operator. The spatial
operator owns the bound flux and its validated context by value. It binds
once at construction and reuses the same face/source quadrature,
reconstruction, limiter, positivity contraction and boundary closure.
Successful candidate assemblies are reused by the next update and by
the raw residual observation. The flux context and trial assembly
introduce no per-iteration allocation on the successful path. The
existing workspace is prepared at construction. This last property was
checked by inspection of the exercised paths.

Local explicit Euler uses the physical wave sums
`dtau_i = CFL * V_i / sum_f(A_f * lambda_f)` and the raw source-minus-flux
residual. Scalar LU-SGS takes the same raw RHS and pseudo-steps into
its existing frozen first-order Rusanov approximation. The Mach cutoff
enters that approximation only through the supplied physical residual
and pseudo-step data. The implicit coefficients, factorization and
sweeps retain their Rusanov formulas. IRS and Block LU-SGS remain
outside the AUSM+-up steady experiments.

The stationary diagnostics use `AUSM_PLUS_UP_MODEL` for a typed
interior flux model failure. A failed trial with this classification
can be retried by global halving. An unusable interior flux at the
accepted state terminates before any candidate retry. Candidate mean
admissibility, reconstructed thermodynamics or positivity reference,
and boundary incompatibility keep their existing classifications.
The tests exercise the common residual and spectrum, the equal and
opposite mass contributions when two cutoffs change a shared face,
uniform flux/source balance, explicit and scalar increments, zero
RHS for the implicit direction, independent solver contexts, and
preservation of the accepted field, residual, ledger, positivity
counters and pseudo-steps through a rejected trial. They also verify
recovery at smaller step, reuse of the accepted assembly, and
rejection of the experimental flux at the public constructor and
exact continuation entry point.

The already qualified Liou kernel still uses strict rejection.
The preceding [local tests](EulerAusmPlusUp.md), [expansion qualification](EulerAusmPlusUpExpansionRobustness.md)
and [transport decomposition](EulerAusmPlusUpExpansionTransport.md) remain
applicable. They establish independent kernel agreement, reference-Mach
sensitivity, hybrid radial perturbations, recoverable SSP-RK2 rejections,
and the reconstructed near-vacuum limitation. The prior face-254 study
closed its balance and isolated excess transport and strong trace
characteristic speeds. Ku amplified that effect over the sampled
window. Disabling Kp had no measurable effect over that window. The
stationary study excludes that reconstructed strong-expansion regime.

## Prespecified reference Mach

Liou defines the cutoff from a characteristic problem Mach. Here the
local interface quantity is the RMS of the two normal Mach numbers,
using the method's interfacial sound speed. The scaling uses
`M_o = min(1,max(M_local,RMS,M_ref))` and `f_a = M_o*(2-M_o)`.
`M_ref` must be finite and strictly positive. A value of one or more
saturates the cutoff. The local Mach can differ from both the cutoff
and a global characteristic Mach. The following values were fixed
before executing the comparisons. The stationary pilots require the
Liou values `Kp=0.25` and `Ku=0.75`.

| Fixture | Primary M_ref | Rationale |
|---|---:|---|
| Axis MMS | 0.40 | Representative of the prescribed smooth field. The central analytic Mach is 0.353 and the sampled interval is about 0.30–0.45. |
| CDV-89 | 0.805 | Subsonic quasi-1D throat Mach 0.8049833. The outlet pressure ratio 0.89 and gamma 1.4 give exit Mach 0.4114357. Solving the isentropic area relation using the 1.5 exit/throat area ratio gives the throat value. |
| CDV-16 and CDV-75 | 1 | The quasi-1D reference is choked at the throat, with a supersonic branch downstream of it. |
| Mach 2 and Mach 6 aligned shocks | 2 and 6 | Prescribed upstream Mach. The cutoff is saturated in both cases. Downstream states satisfy Rankine–Hugoniot. |
| Closed weak-Mach MMS | 0.1 and 0.01 | The imposed velocity scale relative to the reference sound speed, fixed per run. |

The sensitivity controls use cutoff 1 at CDV-89 and cutoff 0.1 at physical
Mach 0.01. No adaptive cutoff is used. See [Liou (2006), Sections 2–3](https://www.sciencedirect.com/science/article/pii/S0021999105004274),
[NASA CDV geometry and conditions](https://www.grc.nasa.gov/www/wind/valid/cdv/cdv.html)
and [NASA normal shock relations](https://www.grc.nasa.gov/www/BGH/normal.html).

## Axisymmetric manufactured tube

All five explicit runs use the same QUAD 8×8 tube, perturbed
manufactured means, AxisParity, no slope limiter, conservative
contraction, the historical sources and closures, and all four
monitor tolerances at `2e-6`. The table gives volume-weighted
mean absolute errors and the largest of the four normalized
raw cell-residual maxima. Solver times exclude the separately
reported setup. Each run converged with zero rejection and zero
activation of contraction. Each used one initial assembly
plus one accepted assembly per iteration.

| Flux or direction | CFL | Iterations | Solve s | Peak residual | L1 rho | L1 rho ux | L1 rho ur | L1 rho E | L1 p |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Rusanov, explicit | 0.5 | 1700 | 0.618 | 1.39e-6 | 1.64e-4 | 2.31e-4 | 1.63e-4 | 5.79e-4 | 2.25e-4 |
| HLLC, explicit | 0.5 | 2275 | 0.837 | 1.76e-6 | 1.33e-4 | 3.12e-4 | 1.80e-4 | 4.59e-4 | 2.12e-4 |
| HLLE, explicit | 0.5 | 2075 | 0.781 | 1.33e-6 | 1.58e-4 | 2.32e-4 | 1.61e-4 | 5.59e-4 | 2.14e-4 |
| SLAU2, explicit | 0.5 | 3475 | 1.373 | 1.59e-6 | 1.30e-4 | 3.06e-4 | 1.75e-4 | 4.66e-4 | 2.03e-4 |
| AUSM+-up, explicit | 0.5 | 2075 | 0.764 | 1.49e-6 | 1.49e-4 | 3.24e-4 | 1.90e-4 | 5.04e-4 | 2.34e-4 |
| AUSM+-up, scalar | 0.5 | 1175 | 0.458 | 9.66e-7 | 1.49e-4 | 3.24e-4 | 1.90e-4 | 5.04e-4 | 2.34e-4 |
| AUSM+-up, scalar | 1 | 650 | 0.253 | 3.19e-7 | 1.49e-4 | 3.24e-4 | 1.90e-4 | 5.04e-4 | 2.34e-4 |
| AUSM+-up, scalar | 2 | 375 | 0.146 | 1.46e-7 | 1.49e-4 | 3.24e-4 | 1.90e-4 | 5.04e-4 | 2.34e-4 |
| AUSM+-up, scalar | 4 | 250 | 0.097 | 4.42e-8 | 1.49e-4 | 3.24e-4 | 1.90e-4 | 5.04e-4 | 2.34e-4 |

AUSM+-up has explicit L1 axial and radial velocity errors
`3.245e-4` and `1.741e-4`. At common CFL, differences between
scalar and explicit solutions in the four volume-weighted L1 norms are
`2.34e-8, 1.03e-8, 1.67e-8, 8.72e-8`, less than 0.018% of the
corresponding explicit discretization errors. The largest pointwise
difference in energy density is `2.75e-7`. All five explicit balances
close algebraically to `5.51e-16` or less in the case units. The
explicit AUSM+-up maximum physical boundary-minus-source imbalance
is `7.53e-8`, which is distinct from the ledger closure.

On this fixture Scalar LU-SGS achieves 1.67× at the common CFL and
7.90× against the tested explicit CFL 0.5 when scalar uses CFL 4.
CFL 4 is the largest tested scalar value. The latter comparison
does not determine the maximum usable explicit CFL. In the common-CFL
pair the assembly takes 0.746 and 0.425 s, respectively, including
0.536 and 0.307 s of boundary flux evaluation and 0.00357 and
0.00209 s of reconstruction. Preparation and sweeps on the scalar
run account for 0.0210 and 0.00117 s, respectively. Timing captures
one pass per configuration on the same core. The pilot's
`update_workspace` statistic covers the update-direction workspace
at its documented scope. It excludes shared geometric and reconstruction
storage.

## NASA CDV nozzles

The quasi-1D reference supplies scales, mass-flow targets and shock
locations. The computed two-dimensional axisymmetric fields may
vary with radius. All runs use 24×12 cells, the historical pressure
closure, and `2e-6` for each steady tolerance. In CDV-89 the
constant explicit comparisons also share exactly the reported
quasi-1D initial conservative means and CFL 1.

| CDV-89 Constant, explicit | Iterations | Solve s | Outlet deficit | Throat flow kg/s | Area-mean throat Mach | Exit/inlet mean p0 |
|---|---:|---:|---:|---:|---:|---:|
| Rusanov | 10350 | 2.268 | 23.336% | 0.017845 | 0.482 | 0.95094 |
| HLLC | 12950 | 3.387 | 16.401% | 0.019459 | 0.574 | 0.96405 |
| HLLE | 12950 | 3.374 | 16.527% | 0.019430 | 0.572 | 0.96446 |
| SLAU2 | 10975 | 2.563 | 15.453% | 0.019680 | 0.569 | 0.96630 |
| AUSM+-up | 12300 | 3.136 | 26.588% | 0.017088 | 0.471 | 0.94279 |

The AUSM+-up exit mass flow is 0.017088 kg/s versus a quasi-1D
reference of 0.0232767 kg/s. This run loses about 396 Pa of the
area-weighted local total pressure between the first and last
cell-center sections, compared with about 338 Pa for Rusanov.
Its last section has mean static pressure 6107.9 Pa. Thus the
constant AUSM+-up profile retains less throughflow and total pressure
than Rusanov here. Outlet deficit alone cannot assess the solution.
For AUSM+-up the signed net mass defect is `-2.16e-8 kg/s`,
relative energy defect `-5.18e-7`, normalized peak raw residual
`1.89e-6` and maximum algebraic ledger defect `5.78e-14` in the
respective equation units. The total pressure record evaluates the
local isentropic stagnation relation before averaging each section.
The throat Mach is an interpolation between adjacent cell strips.

At cutoff 1, the constant explicit solution converges in 12725
iterations, with 26.701% deficit and p0 recovery 0.94250.
This isolated change raises the deficit by 0.113 percentage points.
Constant with Scalar LU-SGS reaches the iteration cap at CFL 0.5
and converges at CFL 2 in 8350 iterations and 3.191 s. Its outlet flow
differs from explicit CFL 1 by `1.24e-7 kg/s`. The time until
convergence is comparable. At CFL 1 the bracketed interior kernel cost
per constant assembly was about 99, 140, 138, 114 and 135 microseconds
for Rusanov, HLLC, HLLE, SLAU2 and AUSM+-up, respectively. AUSM+-up
spent 2.695 s in assembly, including 1.661 s bracketed interior flux
and 0.394 s boundary closure. At scalar CFL 2 the corresponding
assembly, preparation and sweep totals were 2.050, 0.754 and 0.047 s.
Kernel timers include measurement overhead and do not estimate
unprofiled throughput.

For unlimited AxisParity with the historical contraction and archived
conservative means, the explicit CFL 0.5 run stops at iteration 1361
with 100 rejections. Face 71, point 0, owner cell 23 fails the
compatible pressure-outlet trace check. The error reports the combined
backflow or sonic/supersonic condition. It gives no further
classification of that trace. At CFL 0.25 the run stops as
`STAGNATED` at 6250 with residual 0.264. Scalar CFL 0.5 reaches its
wall limit with residual `1.38e-3`. Its 0.594% outlet deficit is
**provisional**. The smaller CFL avoids the fatal boundary event in
the sampled explicit run and leaves the convergence requirement
unmet. The SLAU2 archive used the same archived field and shows a
boundary failure at explicit CFL 0.5 and a scalar residual floor above
the tolerance over a longer run. Rusanov, HLLC and HLLE reference
deficits of 1.539%, 0.1730% and 0.1732% are from converged Scalar
LU-SGS runs at CFL 2. Reported initial means match the archived
seed, with a different historical initialization label. These
are solution comparators across directions and CFLs. No runtime
speedup follows from that comparison.

CDV-16 with parity/R3/Vertex/contraction converges for Scalar LU-SGS
at CFL 2 in 3175 iterations, 3.233 s and residual `1.68e-6`. The
corresponding AUSM+-up explicit and scalar runs at CFL 0.5 reach
their respective caps with residuals 111.65 and `6.81e-6`.
The converged outlet flow is 0.0240971 kg/s, 0.0917% below the
reference. Throat flow is also 0.0240971 kg/s, with mean Mach 0.962
and the area-mean sonic crossing at 0.1297 m versus the geometric
throat at 0.127 m. The final sampled mean Mach and static pressure
are 1.857 and 1104 Pa. The outlet traces are supersonic on the
accepted branch. The net mass defect is `6.60e-11 kg/s` and the
relative energy defect is `2.67e-9`. At common CFL 2 and matching
initial means, Rusanov, HLLC and HLLE converged historically with
outlet deviations +0.315%, +0.00809% and -0.00142%, respectively.
SLAU2 stagnated in the compared run. The analytic choked condition
is a reference for the mass flow and transition. A reconstructed
strip average Mach of one exactly at the geometric throat is
not required.

CDV-75 with the same parity protections and scalar CFL 0.5 reaches
the wall limit from both the quasi-1D and uniform initial fields.
The detected pressure transitions span radial shock positions
0.19249–0.19258 m and 0.19237–0.19246 m, respectively, around the
quasi-1D position 0.19208 m. Mean local 10–90% widths are 0.0163 and
0.0153 m, roughly 1.5 axial cells. The terminal residuals 0.268
and 0.0728, outlet mass-flow errors +1.918% and +0.316%, and
relative energy defects `7.14e-3` and `1.75e-3` distinguish
the two trajectories despite similar shock positions. The profiles
have monotone area-mean Mach and pressure downstream of the detected
shock in both terminal snapshots. The pressure in the first
post-shock strip differs by 128.6 Pa between initializations.
The history is oscillatory. In the quasi-1D-initialized run the
peak residual rises from 0.132 at iteration 2000 to 0.509 at
iteration 5000 before dropping to 0.268 at termination. This
window leaves the asymptotic plateau undetermined. Both runs
end above the steady residual and balance tolerances. Historical Rusanov
did converge at CFL 2 on the quasi-1D initial condition. HLLC,
HLLE and SLAU2 did not in the archived windows included here.

## Aligned normal shocks

These 36×6 QUAD pilots use the same normal-shock states, initial jump
and boundaries as the historical comparisons. Constant and parity
explicit share CFL 0.5. Parity uses R3, Vertex and contraction.
The widths use the 10–90% crossings of area-averaged pressure.
Density L1 is volume weighted with the reference aligned to the
measured phase. Overshoots are relative to the respective exact jump
and are spatial extrema at the final observation.

| Mach 2 flux | Constant width / cells | Constant rho L1 | Parity width / cells | Parity rho L1 | Parity state |
|---|---:|---:|---:|---:|---|
| Rusanov | 7.85 | 0.0632 | 2.33 | 0.0166 | Converged |
| HLLC | 2.20 | 0.0124 | 1.44 | 0.00364 | Converged |
| HLLE | 1.35 | 3.2e-8 | 1.42 | 2.19e-4 | Converged |
| SLAU2 | 2.78 | 0.0171 | 1.24 | 0.0104 | Converged |
| AUSM+-up | 1.27 | 0.00156 | 1.41 | 0.00126 | Iteration cap |

Mach 2 constant AUSM+-up converges in 1125 iterations at residual
`7.14e-7`, in 0.196 s. Its maximum radial speed is `7.54e-17`
in the benchmark units. At the parity explicit cap, the remaining
residual is 0.0811. Its high-side pressure, density and axial
speed excesses are 0.122%, 0.434% and 0.125% of their jumps.
The corresponding low-side excesses are 0.0501%, 0.000745% and
0.102%. The maximum radial speed is `4.90e-11`. Scalar CFL
0.5 and 4 also reach the cap. Their residuals are `2.77e-3`
and `2.70e-5`, with radial speed maxima `8.19e-4` and
`7.41e-4`. The sharper profiles do not establish a converged
solution or an acceleration. The Mach 2 runs use no positivity
contraction or step rejection. Their minimum pressure is at
least 0.17824, minimum density at least 0.99818, and the final
algebraic closure is at roundoff.

At Mach 6 the constant explicit pilot converges in 1025 steps
(0.179 s) with width 1.09 cells and phase-aligned density L1
`2.03e-3`. The AxisParity explicit run reaches 4400 with residual
0.261 and width 1.39 cells. Its minimum pressure is 0.01943 and
its maximum radial speed is `4.39e-11`. Neither run activates
contraction or rejection. The SLAU2 parity explicit comparison
also reaches its cap, with residual 1.72. Historical Mach 6
Rusanov/HLLC/HLLE constant reference runs with Scalar LU-SGS
provide context. Their different direction and CFL preclude
a matched runtime comparison.

The separate historical Mach 6 transient perturbation protocol was
run with AUSM+-up on QUAD 48×16, D, to physical time 0.24.
At matched times 0.06, 0.12 and 0.24 the radial velocity differences
are `3.03e-8, 2.53e-8, 1.55e-8` with an initial relative pressure
seed of about `9.95e-7`. The fitted shock positions differ by
at most `1.04e-8` after the initial snapshot. This finite window
and the aligned stationary results do not establish general
carbuncle resistance.

## Weak-Mach closed-end control

Use the existing closed-end QUAD MMS at 8×8, AxisParity,
historical walls and initial manufactured means. The frozen split
uses the continuous physical flux and exact forcing. Axial defect
RMS is volume weighted and scaled by the dynamic momentum scale.
At Mach 0.1, interior RMS is 0.1165 (AUSM+-up) versus 0.0594
(SLAU2). At Mach 0.01 it is 0.0928 versus 0.0593. The shared
boundary RMS rises from 1.204 to 12.02. The axial end-wall closure
dominates this defect, consistent with the wall response identified
in [the existing SLAU2 study](EulerSlau2LowMachBoundaries.md).
The norms do not add linearly. Cross terms are retained in the
frozen ledger.

At Mach 0.1 and CFL 0.5, none of the four 400-step windows converges.
At their final observations, explicit AUSM+-up and SLAU2 have
normalized peak residuals 0.0177 and 0.176, respectively. Their
pressure RMS errors divided by `rho_ref U_ref^2` are 0.103 and
0.207. Scalar LU-SGS lowers the residuals to 0.00761 and 0.00817,
with normalized pressure errors 0.0225 and 0.0126. At Mach 0.01
with cutoff 0.01 and CFL 0.5, explicit and scalar AUSM+-up exhaust
100 rejections at accepted iterations 42 and 112, respectively,
with a nonpositive candidate density. Both directions reach the
cap without rejection at CFL 0.05, with residuals about 0.00144
and 0.00143 and pressure errors 0.0854 and 0.0871. With cutoff
0.1 and CFL 0.5 both reach the cap with remaining residuals
0.00276 and 0.000418 and pressure errors 0.660 and 0.241.
SLAU2 at CFL 0.5 reaches the cap at 0.0109 and 0.000332 with
pressure errors 1.046 and 0.110.

These tests separate the frozen spatial defects and the observed
pseudo-time behavior. The acoustic envelope provides the implemented
pseudo-step scale. The AUSM pressure-to-mass correction also involves
`1/f_a`; its low-Mach behavior leaves room for a stricter
stability restriction than the acoustic scale. The cutoff and smaller
CFL controls support a stability sensitivity in this window. They
do not isolate a unique cause or establish a universal CFL bound.
The reaction at the end-wall remains separately visible in both fluxes.

## Reproduction and evidence

Use the pinned environment from [Quality tooling](QualityTooling.md)
and build verification targets in Release. The following commands
illustrate the archived configurations. Each command in the archive
has its original guard, arguments, stdout, stderr and status.

```bash
B=output/verification/euler-steady-ausm.Z0CwYuej/release
"$B/cfd_axisymmetric_euler_mms" steady axis 8 quad parity .5 2e-6 5500 3.8 perturbed \
    --timings on --positivity contraction --flux ausm-plus-up --ausm-reference-mach .4 \
    --steady-method forward-euler
"$B/cfd_axisymmetric_euler_cdv" solve 89 24 12 A 1 quasi1d 14000 6 \
    --flux ausm-plus-up --ausm-reference-mach .805 --profile-interior-flux on
"$B/cfd_axisymmetric_euler_steady_shock" 2 quad 36 6 C .5 jump 4400 4.7 \
    --flux ausm-plus-up --ausm-reference-mach 2 --profile-interior-flux on
```

Local evidence is under `output/verification/euler-steady-ausm.Z0CwYuej/`.
See `methods.md` for the prespecified cutoffs, `campaign.sh` for the
phases, `low-mach-steady.cpp` for the closed-end control, and
`reduce.py`, `*-summary.csv`, `*-profiles.csv` and `shock-pairs.csv`
for reductions. Baseline comparators come from the CDV, HLLC,
HLLE, Scalar LU-SGS shock and SLAU2 archives at their original
settings. Profiles preserve reductions independently from solver timing.
The repository's Release build and the 23 selected CTest cases
passed. Clang 23.1.7 ASan/UBSan passed seven suites, including the
new stationary contract cases. The full legacy `axisymmetric_euler_steady`
sanitizer run timed out in Debug and in two guarded optimized runs.
One optimized invocation printed all assertions passed before its
timeout. The result remains a timeout, while the same CTest case
passed in Release. The reconstructed stationary sanitizer suite
passed separately. Complete formatting and 24 Python syntax checks
passed. Clang-tidy 23.1.7 analyzed 22 affected translation units,
including consumers of modified headers, in 57.18 s with zero
blocking diagnostics. Advisory findings are retained in the log.
The executable ledger totals 117.65 s, of which 82.96 s were
scientific commands. At least 25 s remained before final validations.
No full CTest repeat, additional refinement, F4, or strong-expansion
campaign was undertaken.

The new SHA-256 reference matches the previous maintained fingerprint.
A byte-verified snapshot of the 462-entry original maintained tree
preserves the input to this mission for Git consolidation. The
historical manifests were checked again. The final integrity log
records the protected files, index, references and local Git hashes.
GitHub Actions has not run on this uncommitted state.

## Future interface and decision

Future experimental user selection should require an explicit finite
positive reference Mach and identify saturation at one. Liou's
default diffusion coefficients and the formula's other constants can
remain algorithm constants in the first public version. A future
option changing either coefficient, or any parameter that affects
the residual or pseudo-time trajectory, belongs to the exact
continuation identity. Distinct reference Mach choices require
distinct identities even where one fixture saturates the flux.
Existing formats have no slot for that context. The new pilot
therefore refuses exact continuation and leaves the user catalogue
unchanged.

The evidence supports **B** for a future experimental ForwardEulerLocal
entry with constant reconstruction in the tested moderate-subsonic
and aligned normal-shock settings, and with parity reconstruction
on the tested smooth moderate-Mach regime. The qualified scalar
association on the MMS and CDV-16 remains useful in scientific pilots.
Unconverged CDV-89 parity, reconstructed shocks, CDV-75, weak-Mach
stiffness at the tested nominal CFL and the previously documented
near-vacuum limit narrow the recommendation. That scope does not
depend on solving those separate problems before exposing a limited
experimental method.
