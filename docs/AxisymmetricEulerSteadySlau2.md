# Stationary axisymmetric Euler with SLAU2

**Decision B.** The evidence supports a limited future user integration.
Retain the qualified transient combinations. For steady ForwardEulerLocal,
the directly qualified cases are the smooth forced tube, the aligned Mach 2
tube and the two smooth regimes of NASA CDV with Constant reconstruction.
AxisParity on the NASA nozzle, reconstructed Mach 6 and the SLAU2/Scalar
LU-SGS combination remain pilot options. Scalar LU-SGS has useful
case-specific results, including the forced tube and Constant CDV.
This report records the pilot-only state used for the measurements.
The [user integration](AxisymmetricEulerSlau2Integration.md) subsequently
exposes the explicit steady combination with its own continuation identity.

## Solver contracts and experimental selection

The pilots for manufactured solutions, CDV and the normal shock share
the existing `SteadyExperiment` entry point. The verification authorization
opens SLAU2 with ForwardEulerLocal or the existing Scalar LU-SGS direction.
At this study's baseline the public stationary constructor and exact
continuation excluded SLAU2. IRS, block LU-SGS and HLLC fallback were
outside the pilot selection. The CDV import of
archived CSV means is an initialization that checks cell IDs, centers
and revolved volumes, then starts a fresh monitor. The historical
quasi-1D cold start is also available.

On each face the common operator subtracts one quadrature-integrated flux
from the owner and adds it to the neighbor. The solver uses the raw
source-minus-flux residual and the physical face spectral sums. Its
local proposal is `CFL * V / sum_f integral(lambda_f dS)`. SLAU2 uses an
acoustic envelope of the two reconstructed states, including the
applicable boundary speed in the assembled sum. Scalar LU-SGS uses the
same proposals and raw RHS. Its frozen first-order Rusanov
factorization uses accepted cell means. The scalar diagonal, face
coefficients, sweeps and global candidate scale follow the existing
implementation. The convergence monitor observes the raw residual.
[Scalar LU-SGS](AxisymmetricEulerScalarLuSgsIntegration.md) ·
[SLAU2 formulation](EulerSlau2.md)

Tests compare the transient and steady residual summaries and every
cell wave sum. They verify the local pseudo-steps, an independent call
to the existing frozen direction with the SLAU2 RHS, exact zero direction
for zero RHS, compatible uniform flow and axisymmetric pressure balance.
Successful updates retain the candidate assembly. An independent
integrated source fixture drives admissible candidate means to an
unrepresentable interior energy flux. The SLAU2 model failure is typed
and reported as `SLAU2_MODEL`. With one attempt the accepted conservative
state, pseudo-steps, residual, integrals and positivity counts retain
their previous values. The same fixture accepts a smaller global
step when retries are enabled.

Input admissibility is checked on construction. Incompatible
reconstructed states and unavailable positivity references are reported
as reconstruction failures. An inadmissible updated mean is a candidate
failure. Boundary incompatibilities identify the face and its trace
when available. A model failure on the accepted field cannot be resolved
by retrying a candidate. The existing arithmetic failure classification
applies outside those cases. The new status is confined to the pilot
path and is not a serialized continuation identity.

## Manufactured stationary tube

The historical forced tube uses an \(8\times8\) QUAD mesh, AxisParity,
no slope limiter, conservative contraction and the same perturbed
analytical cell means and integrated continuous sources. The native
absolute tolerance is \(2\times10^{-6}\) for the residual, change and
balance tests, with the original relative reduction and three checks
at cadence 25. The first SLAU2 explicit run reached 3400 steps with
peak \(2.33\times10^{-6}\). A fresh rerun extended the cap to 5500 at the
same CFL and reached the original criteria at step 3475. The other
three explicit results reproduce the archived iteration counts.

| Flux and update | CFL | Iterations | Solver s | Final raw peak | Density L1 | Axial momentum L1 | Radial momentum L1 | Energy L1 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Rusanov explicit | 0.5 | 1700 | 0.608 | 1.39e-6 | 1.643e-4 | 2.313e-4 | 1.625e-4 | 5.788e-4 |
| HLLC explicit | 0.5 | 2275 | 0.830 | 1.76e-6 | 1.333e-4 | 3.115e-4 | 1.801e-4 | 4.587e-4 |
| HLLE explicit | 0.5 | 2075 | 0.776 | 1.33e-6 | 1.584e-4 | 2.320e-4 | 1.612e-4 | 5.591e-4 |
| SLAU2 explicit | 0.5 | 3475 | 1.267 | 1.59e-6 | 1.296e-4 | 3.056e-4 | 1.748e-4 | 4.656e-4 |
| SLAU2 Scalar | 0.5 | 1325 | 0.518 | 4.38e-7 | 1.296e-4 | 3.056e-4 | 1.748e-4 | 4.656e-4 |
| SLAU2 Scalar | 1 | 675 | 0.263 | 3.25e-7 | 1.296e-4 | 3.056e-4 | 1.748e-4 | 4.656e-4 |
| SLAU2 Scalar | 2 | 375 | 0.145 | 1.71e-7 | 1.296e-4 | 3.056e-4 | 1.748e-4 | 4.656e-4 |
| SLAU2 Scalar | 4 | 450 | 0.172 | 4.01e-7 | 1.296e-4 | 3.056e-4 | 1.748e-4 | 4.656e-4 |

The errors use physical-volume L1 norms against the analytical
conservative means. The additional primitive norms apply the EOS
to both conservative means, treating both values as representative
cell states. This gives SLAU2 explicit errors of \(2.987\times10^{-4}\),
\(1.597\times10^{-4}\) and \(2.034\times10^{-4}\) for \(u_x,u_r,p\).
Pressure and velocity averages formed from the continuous primitive
fields would have a different projection. SLAU2 and HLLC have similar
spatial errors here, while SLAU2 needs more explicit iterations.
The largest difference between the two converged SLAU2 fields at
CFL 0.5 is \(1.69\times10^{-7}\) across their four conservative
components. The integrated ledger closure stays within \(5.3\times10^{-16}\).
The cases use one initial assembly plus one per accepted step, with
zero rejections and contractions. The single TRI control
at Scalar CFL 2 converges at step 625 with raw peak
\(3.72\times10^{-7}\). It provides a topology check at one level.
[Historical HLLE comparison](AxisymmetricEulerSteadyHlle.md)

On QUAD at common CFL, solver time falls by 2.45× from explicit to
Scalar. Mean costs are 365 and 391 µs per accepted step. At CFL 0.5
the two cases spend 1.238 and 0.481 s assembling. Within these
intervals the boundary flux takes 0.921 and 0.359 s and
reconstruction takes 5.94 and 2.29 ms. Scalar preparation and both
sweeps cost 23.7 and 1.34 ms cumulatively. The measured update
workspace is 512 B explicit and 51,208 B Scalar. The lowest observed
Scalar solver time here is 0.145 s at CFL 2, 8.71× faster than the
completed explicit run at CFL 0.5. The higher sampled CFL 4 is slower.

## NASA CDV

The cases use the historical \(24\times12\) axisymmetric QUAD grid,
total pressure 1 psi, total temperature 100 °R, slip wall and
the historical characteristic conditions. Positive pressure-outlet
data are used on subsonic outflow. Supersonic outflow extrapolates
the interior trace. The archived quasi-1D results provide critical
mass flow, reference geometry and centerline profiles. The numerical
solution resolves both axial and radial variation and the reference
is a quasi-one-dimensional model. [NASA NPARC CDV benchmark](https://www.grc.nasa.gov/www/wind/valid/cdv/cdv.html) ·
[Repository CDV setup](AxisymmetricEulerCDV.md)

### CDV-89

Constant runs start from the same quasi-1D means. The historical
comparators use Scalar CFL 4. The unlimited AxisParity comparisons
use contraction and the same archived Rusanov seed field identified
in the HLLC/HLLE histories. They report the solution reached after a
fresh solve with identical physical data and acceptance thresholds.
The reported reference for this subsonic regime is the
quasi-1D throughflow \(0.023276687\) kg/s.

| Reconstruction and flux | Update, CFL | Status | Steps | Peak | Outlet kg/s | Deficit |
|---|---|---|---:|---:|---:|---:|
| Constant Rusanov | Scalar, 4 | Converged | 3975 | 1.66e-6 | 0.01784479 | 23.34% |
| Constant HLLC | Scalar, 4 | Converged | 5350 | 1.78e-6 | 0.01945890 | 16.40% |
| Constant HLLE | Scalar, 4 | Converged | 4875 | 1.76e-6 | 0.01942964 | 16.53% |
| Constant SLAU2 | Scalar, 4 | Converged | 4725 | 1.68e-6 | 0.01967962 | 15.45% |
| AxisParity Rusanov | Scalar, 2 | Converged | 5775 | 1.59e-7 | 0.02291856 | 1.539% |
| AxisParity HLLC | Scalar, 2 | Converged | 9550 | 1.96e-6 | 0.02323642 | 0.1730% |
| AxisParity HLLE | Scalar, 2 | Converged | 9550 | 1.95e-6 | 0.02323638 | 0.1732% |
| AxisParity SLAU2 | Scalar, 2 | Stagnated | 7500 | 153.1 | 0.02330 | −0.113% |
| AxisParity SLAU2 | Scalar, 0.5 | Iteration cap | 20000 | 1.94e-5 | 0.02312690 | 0.6435% |

For converged Constant SLAU2 at CFL 4 the inlet, throat and outlet
flows agree within \(5.11\times10^{-9}\) kg/s. The energy imbalance is
\(9.13\times10^{-5}\) W in magnitude. At the throat the section Mach
interpolated from the two bracketing profiles is 0.569. The peak
section Mach is 0.583. The exit-most section static pressure is
6122 Pa, and the prescribed boundary pressure is 6136 Pa.
The sampled section total-pressure recovery is 0.9663, compared with
0.9509, 0.9641 and 0.9645 for Rusanov, HLLC and HLLE. Section static
temperature ranges from 52.021 to 55.144 K and total temperature
from 55.532 to 55.556 K. These section values use area averages of the
sampled primitives or their local derived quantities. Ratios above
one in some reconstructed rows describe those sampled values and
cannot certify an increase in streamline total pressure.

The cell-mean discrete internal entropy diagnostic sums
\((\rho_R\mathbf u_R-\rho_L\mathbf u_L)\cdot\mathbf S -
(v_R-v_L)\cdot\widehat{F}\), with \(v\) the gradient of
\(-\rho\log(p/\rho^\gamma)/(\gamma-1)\) and \(\widehat F\)
the integrated conservative face flux. The result is entropy per gas
constant in kg/s. For Constant SLAU2 the signed sum is
\(6.30\times10^{-4}\) kg/s versus \(8.30,6.58,6.62\) in units of
\(10^{-4}\) kg/s for Rusanov, HLLC and HLLE respectively. As an
additional diagnostic, the sum of absolute face differences between
the integrated numerical flux and the centered physical flux evaluated
on the same traces is 0.00501 kg/s for mass and 279.5 W for energy
in Constant SLAU2. For the 20,000-step unlimited endpoint these
figures are 0.000453 kg/s and 24.8 W. The two sets of traces and
convergence states differ. The diagnostic includes all transport
splitting effects and supplies no entropy-stability certificate.
[Historical entropy and section definitions](AxisymmetricEulerCDVDiagnostics.md) ·
[Matched HLLE results](AxisymmetricEulerSteadyHlle.md)

At CFL 1 and 0.5, unlimited ForwardEulerLocal exhausts candidate
attempts or the rejection budget near the axis-side outlet, after
127 and 633 accepts. The final diagnostic names face 71, point 0
and owner 23. The residual was already growing before the terminal
rejection. The CFL 0.25 control stays admissible but stagnates with a
peak of 6.31. R3 at CFL 0.5 postpones the outlet failure to 865
accepted iterations. Unlimited Scalar at CFL 0.5 gives a smaller
residual than Scalar at CFL 2. After 20,000 steps it remains
9.7 times above the absolute threshold with no rejections.
These observations establish weak or insufficient damping for this
reconstructed configuration. They leave the contributions of local
outlet feedback and interior spatial modes unresolved.

In the matched Constant runs at CFL 1, ForwardEulerLocal takes
2.374 s in 10,975 steps and Scalar takes 3.659 s in 11,925 steps.
Scalar CFL 4 takes 1.446 s and 4725 steps for a measured 1.64×
improvement over explicit CFL 1. Assembly is 0.856 s within the
1.446 s, including 0.151 s of boundary flux evaluation. Scalar
preparation and sweeps take 0.395 s and 0.0258 s. The update
workspace is 2304 B explicit and 239,624 B Scalar. The four-flux
Constant table uses archived timings from other sessions, so those
timings do not support a speed ranking. The unlimited endpoints
provide no time-to-convergence factor.

### CDV-16 and CDV-75

The supersonic CDV-16 runs start from the historical quasi-1D field
so both closures are compatible. With Constant, explicit CFL 1 and
Scalar CFL 4 converge in 3050 and 1475 steps, with 0.643 and 0.443 s
of solver time. Both give 0.02411415 kg/s at the outlet, within
0.0213% of the quasi-1D critical flow. On Scalar, section Mach
crosses one near 0.1382 m, downstream of the 0.127 m throat.
The 12 outlet quadrature points are supersonic with normal Mach
1.696–1.720. Last-section area-mean static pressure is 1239 Pa.
The quasi-1D exit reference is 1104 Pa at the physical exit.
The total-pressure recovery is 0.8947 and the energy-imbalance
magnitude at convergence is about \(3.30\times10^{-5}\) W for
Scalar. The throughput agreement coexists with appreciable
dissipation and a delayed transonic crossing.

With AxisParity, R3, Vertex and contraction, Scalar CFL 2 reaches
a plateau of 21.4 after 6250 steps. An apparently close outlet
flow of 0.02413457 kg/s and total-pressure recovery of 1.001
coexist with that raw residual. ForwardEulerLocal CFL 0.5 stops
at 5000 steps with raw peak 396 and relative energy imbalance
6.15% in magnitude. The matched reconstructed Rusanov, HLLC and
HLLE archives converge at Scalar CFL 2 in 1300, 3675 and 1225 steps.
The CDV-89 behavior is therefore not the only evidence limiting
the reconstructed nozzle scope.

CDV-75 starts from the same reference quasi-1D shock profile as the
three archived fluxes. SLAU2 Scalar CFL 2 stagnates at step 6250 and
raw peak 21.45. There is a supersonic pocket and a downward
Mach-one crossing between 0.19192 and 0.19233 m over the rings.
The pressure 10–90% width using the specified quasi-1D jump thresholds
is 16.8 mm. The independent location is 0.19208 m. Throughflow is
0.02413639 kg/s with total-pressure recovery 0.8896 and a mass and
energy outlet-minus-inlet gap of \(-1.78\times10^{-7}\) kg/s and
\(-6.61\times10^{-2}\) W. HLLC and HLLE also stop above the
criteria on the matched run and Rusanov converges. The SLAU2
endpoint supports shock detection only. The bounded study
covers one initialization for this regime.

## Normal shocks

The aligned \(36\times6\) QUAD tube has a prescribed supersonic
upstream state, a subsonic pressure outlet and an analytical
Rankine–Hugoniot jump at a cut through the grid. The cut is
conservatively integrated for initialization. Phase is weakly
constrained by the discrete boundary treatment and the continuous
constant-area solution admits the jump at any interior location.
Widths below are 10–90% pressure widths in axial columns.
Aligned density errors compare the reference jump located using
the mass inventory. [Normal-shock relations](https://www.grc.nasa.gov/www/BGH/normal.html) ·
[Historical tube and stopping protocol](AxisymmetricEulerSteadyLuSgsShocks.md)

| Mach, reconstruction | SLAU2 update, CFL | Status | Steps | Solver s | Raw peak | Width | Max \(|u_r|\) |
|---|---|---|---:|---:|---:|---:|---:|
| 2, Constant | Explicit, 0.5 | Converged | 1800 | 0.265 | 1.34e-6 | 2.78 | 9.9e-16 |
| 2, Constant | Scalar, 0.5 | Converged | 2075 | 0.445 | 1.68e-6 | 2.78 | 2.7e-7 |
| 2, AxisParity/R3 | Explicit, 0.5 | Converged | 2025 | 1.034 | 4.26e-7 | 1.24 | 1.1e-12 |
| 2, AxisParity/R3 | Scalar, 0.5 | Iteration cap | 4400 | 2.534 | 2.51e-3 | 1.24 | 1.19e-3 |
| 2, AxisParity/R3 | Scalar, 4 | Converged | 1725 | 1.007 | 1.37e-6 | 1.25 | 8.74e-4 |
| 6, Constant | Scalar, 2 | Converged | 1475 | 0.314 | 1.63e-6 | 1.78 | 1.44e-7 |
| 6, AxisParity/R3 | Explicit, 0.5 | Iteration cap | 4400 | 2.320 | 1.72 | 1.64 | 3.06e-7 |
| 6, AxisParity/R3 | Scalar, 4 | Iteration cap | 4400 | 2.658 | 8.66e-5 | 1.37 | 6.97e-3 |

The reconstructed selection uses R3 with Vertex bounds, \(K=0.5\)
and conservative contraction. At Mach 2 and explicit CFL 0.5,
Constant widths for Rusanov/HLLC/HLLE are 7.85/2.20/1.35, and
reconstructed widths are 2.33/1.44/1.42. SLAU2's thinner
reconstructed transition has aligned density L1 of 0.0104 of the
jump, versus 0.0166/0.00364/0.000219. The SLAU2 explicit
reconstructed pressure/density overshoots are 0.467%/0.594% of
the respective jumps. Both far pressure plateaux agree within
\(1.3\times10^{-8}\) relative error. The Scalar CFL 4
solution has 0.638%/0.803% overshoots and a measurable transverse
component. The same flux and a smaller width can yield larger
profile or transverse errors depending on the update.

The Mach 6 Constant SLAU2 control is sharper than Rusanov (4.91
columns) and wider than HLLE (1.25). The paired HLLC run ends
above tolerance. Mach 6 reconstructed SLAU2 fails to meet the
same thresholds and needs many contractions. The counts are
22,638 and 26,394 cell activations for explicit and Scalar,
respectively. All eight SLAU2 runs have zero rejected updates,
positive monitored density and pressure, and ledger closure below
\(5\times10^{-16}\) in the native nondimensional integrated rates.
Algebraic closure and admissibility coexist with high raw residuals.

The separate historical Mach 6 transverse check is a short
physical-time SSP-RK2 experiment with a paired seeded/unseeded
aligned \(48\times16\) QUAD calculation using scheme D. Here
the relative pressure seed is \(9.95\times10^{-7}\).
At common times 0.06, 0.12 and 0.24, SLAU2's peak seeded-minus-unseeded
radial speed is \(4.31,3.78,5.18\) in units of \(10^{-8}\).
The final ring marker shift is at most \(4.41\times10^{-9}\).
Both traces use 290 steps, with no rejections, and finish at the
same physical time. This control does not demonstrate general
resistance to carbuncle or qualify stationary reconstructed Mach 6.
[Historical perturbation fixture](EulerFluxRobustness.md) ·
[Kitamura and Shima, SLAU2 pressure flux](https://doi.org/10.1016/j.jcp.2013.02.046)

## Weak-Mach controls and boundary qualification

A fresh bounded ForwardEulerLocal control uses the closed forced MMS
and the exact projected conservative means at \(M=0.1,0.01\) on
\(8\times8\) QUAD. Each flux uses the same historical boundaries,
AxisParity, contraction, CFL 0.5 and 400 updates. All stop at the
iteration cap. At step 400 the pressure RMS scaled by
\(\rho_0 U_0^2\) is 0.207/1.046 for SLAU2, 0.194/1.222 for
Rusanov, 0.289/2.406 for HLLC and 0.196/1.224 for HLLE.
The corresponding SLAU2 axial velocity errors in units of \(U_0\)
are 0.0333/0.0210. Its volume RMS axial residual in dynamic
units is 0.904/4.469, while the peak raw monitor drops from
0.176 to 0.0109 across those two terminal observations. A smaller
raw value with smaller Mach does not establish accuracy on the
dynamic scale. The archived residual decomposition is an
independent frozen diagnostic on the analytical state.

On the archived closed \(16\times16\) MMS at \(M=10^{-3}\), the
normalized axial L2 is 62.96 total, 62.97 from the axial walls,
0.0159 from the interior and zero from the cylindrical wall.
The historical wall term \(\rho a\,\delta u_n\) dominates. The
trace-pressure probe reduces the raw total to 0.0248 and worsens
reflection and alternating-mode damping. A future study should
constrain the boundary fit while preserving conservative means,
axis parity, corner compatibility, admissibility and the
acoustic response to physical perturbations. That task belongs
at the reconstruction/physical-boundary junction and is separate
from BoundaryAware limiter bounds. The acoustic time scale and
nonlinear convergence remain distinct from all-Mach interior flux
accuracy. [Boundary qualification](EulerSlau2LowMachBoundaries.md)

## Reproduction and limits

Use the repository-pinned tools with GCC Release, `BUILD_TESTING=ON`
and `BUILD_VERIFICATION=ON` in a fresh build directory. Example
commands use `build` for the Release directory and `seed` for the
archived CDV-89 seed specified in the evidence directory.

```bash
"$build/cfd_axisymmetric_euler_mms" steady axis 8 quad parity .5 2e-6 5500 3.8 perturbed \
    --flux slau2 --steady-method forward-euler --positivity contraction
"$build/cfd_axisymmetric_euler_cdv" solve 89 24 12 B 4 quasi1d 13000 6.5 --flux slau2
"$build/cfd_axisymmetric_euler_cdv" solve 89 24 12 D .5 quasi1d 20000 15 --flux slau2 \
    --limiter none --seed-csv "$seed"
"$build/cfd_axisymmetric_euler_steady_shock" 2 quad 36 6 C .5 jump 4400 4.7 --flux slau2
```

The [evidence index](../output/verification/euler-slau2-steady.HcL2yVt4/README.md)
contains exact invocations, raw terminal fields, histories, profile
reductions, configuration and timing logs, and baseline file hashes.
GCC Release built the full configured target set and passed the
direct steady contract suite and 17 targeted CTest suites.
Clang ASan/UBSan passed eight targeted suites and an unlimited
reconstructed CDV smoke test. Repository formatting and Python
syntax checks passed. Clang-tidy passed eight affected translation
units under the established blocking and advisory policy, with a
final pass on the two revised CDV units. The initial unlimited CDV
post-processing failure was diagnosed and fixed. Its replay
reproduced the physical outlet failure and exported the last accepted
field. The full hosted CI matrix, full Release and sanitizer CTest
suites, RPA, extra meshes and further CDV initializations are outside
the budgeted qualification.

| Scope | Wall s | CPU user s | CPU system s |
|---|---:|---:|---:|
| Guarded calculations and executable checks | 84.465 | 85.746 | 0.429 |
| Guarded clang-tidy | 50.790 | 95.106 | 1.875 |
| CMake configuration | 3.550 | 2.700 | 0.830 |
| Compilation and link | 78.800 | 447.520 | 31.700 |

The execution and analysis budgets each allow 120 s. Scientific cases
were serial on logical CPU 4. Timings are wall-clock observations
from these runs and include the existing diagnostic instrumentation.
The archive distinguishes setup, physical assembly, candidate work,
implicit coefficients and sweeps, and the outer process budget.
