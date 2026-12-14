# AUSM+-up reconstructed double rarefaction

The nominal run stops when it spends its cumulative rejection allowance.
The spectral restriction leading to those retries is real. It comes from
high characteristic speeds at the reconstructed diaphragm traces, even
though the cell means remain admissible and their characteristic speeds
stay near the physical initial scale. The rejected first attempt at the
terminal state exceeds the second-stage bound by 0.0147%. Replaying that
state confirms that the usual half-step is viable. This separates failure
to reach the requested time from a loss of time-step feasibility.

## Reproduction and analytical reference

The reference is the worktree at `0701afb` with its local AUSM+-up
development. The reproduction uses the unit-length, unit-radius QUAD tube
with 64 axial and two radial cells. The axis has zero revolved face area,
the outer cylinder is an inviscid slip wall and the axial ends use the
transmissive closure. The initial density and pressure are 1 and 0.4,
the radial velocity is zero, and the axial velocities on the left and
right of $x=0.5$ are $-2.5$ and $+2.5$. The gas uses $\gamma=1.4$ and
$R=1$. The numerical method uses the directional critical sound speed of
Liou, $K_p=0.25$, $K_u=0.75$, $\sigma=1$ and $M_{\rm ref}=1$.
D uses AxisParity, Nishikawa R3 with the nominal regularization
$K=0.5$ and unit scales, Vertex bounds, conservative contraction and
SSP-RK2. B uses Constant and SSP-RK2. Both take CFL 0.2, nominal
$\Delta t_{\rm cap}=0.01/64=1.5625\,10^{-4}$ s, time targets
0.0125, 0.025 and 0.05 s, at most 12 attempts per step, 6,000
accepted steps and 1,200 cumulative rejections. An unsuccessful
attempt normally halves the trial step.
[Initial AUSM+-up qualification](EulerAusmPlusUp.md) ·
[Liou, JCP 214 (2006)](https://doi.org/10.1016/j.jcp.2005.09.020) ·
[Consulted full text](https://www.academia.edu/2088838/A_sequel_to_AUSM_Part_II_AUSM_sup_sup_up_for_all_speeds)

With $a_0=\sqrt{\gamma p_0/\rho_0}=0.74833148$ and
$u_0=2.5$, the star sound speed is
$a_*=a_0-(\gamma-1)u_0/2=0.24833148>0$. Thus the exact
solution has two centered rarefaction fans, a uniform middle
state and no vacuum. Symmetry gives $u_*=0$. Isentropy gives
$\rho_*=\rho_0(a_*/a_0)^{2/(\gamma-1)}=0.00402429$,
$p_*=p_0(a_*/a_0)^{2\gamma/(\gamma-1)}=0.000177266$,
and $(\rho E)_*=0.000443164$. The four head and tail speeds are
$-(u_0+a_0),-a_*,a_*,u_0+a_0$. The outward heads remain inside
the tube through 0.05 s. In the right fan, with $\xi=(x-0.5)/t$,
$a=[(\gamma-1)\xi+2a_*]/(\gamma+1)$ and $u=\xi-a$.
Reflection gives the left fan. The energy includes the axial kinetic
term and the pressure contribution $p/(\gamma-1)$.
[Clawpack Riemann book, Euler rarefactions](https://www.clawpack.org/riemann_book/html/Euler.html)

The independent projection integrates each conservative component
over pieces split at those four waves using five-point Gauss
quadrature. Here the fan quantities are polynomials of degree at most
seven in $\xi$ for $\gamma=7/5$. The constant radial cross-section
factor within each QUAD cell cancels in its average
$\int_C 2\pi r U\,dx\,dr/V_C$. The second reference uses the
archived Clawpack Riemann solver and a separate projection. The
two agree over the analyzed fields with relative and absolute
tolerances of $3\,10^{-13}$ and $3\,10^{-14}$. At $t=0.05$ the
smallest exact density and pressure observables of projected means are
0.00411853 and 0.000183404. These differ from the pointwise star
minima. The data report physical-volume-weighted $L_1$ errors
of the four conservative components and of axial velocity and
pressure evaluated from those conservative projections.

An isolated copy of the tube pilot and physical-time solver adds
attempt records and saves selected input and first-stage fields.
The original, reproduced and observed runs have identical numerical
rows once timing and observation-only rows are removed. Replay
uses all four conservative values, with sufficient decimal digits
to recover their binary representations. The primary AUSM+-up
replay checks the original state residual and spectral sums for
exact equality. Separately computing the first Euler update
reproduces the captured first-stage field, its residual and its
spectral sums exactly.

## What exhausts the rejection allowance

Denote
$\tau(U)=\mathrm{CFL}\min_C V_C/\sum_{f,q}w_{f,q}\lambda_{f,q}(U)$.
The solver proposes $\min(\tau(U^n),t_{\rm target}-t^n)$,
forms $U^{(1)}=U^n+\Delta t R(U^n)/V$, and checks
$\Delta t\le\tau(U^{(1)})$ using the completed stage-one
assembly. The face weights carry the revolved area. There is one
volume normalization in the time step and in the update. The first
assembly remains available in a distinct workspace. The solver
repeats the first-stage update from the accepted state and its
residual after a failed attempt. It changes the accepted state and
its assembly ownership only on acceptance. The thermodynamic and
CFL comparisons retain their historical precision and thresholds.
[SSP-RK2 contract](AxisymmetricEulerSspRk2.md)

In the table, the step index counts accepted steps **before** the
trial. Times and step limits are in seconds.

| Accepted index | Current $t$ | Trial | $\tau(U^n)$ | $\tau(U^{(1)})$ | $\Delta t/\tau(U^{(1)})$ | Result |
|---:|---:|---:|---:|---:|---:|---|
| 211 | 0.03296875 | $1.56250\,10^{-4}$ | $1.64675\,10^{-4}$ | $1.52264\,10^{-4}$ | 1.026176 | Rejected |
| 211 | 0.03296875 | $7.81250\,10^{-5}$ | $1.64675\,10^{-4}$ | $1.58589\,10^{-4}$ | 0.492627 | Accepted |
| 300 | 0.03495675 | $1.26102\,10^{-5}$ | $1.26102\,10^{-5}$ | $1.25121\,10^{-5}$ | 1.007839 | Rejected |
| 300 | 0.03495675 | $6.30510\,10^{-6}$ | $1.26102\,10^{-5}$ | $1.25576\,10^{-5}$ | 0.502095 | Accepted |
| 1498 | 0.04737073 | $1.58690\,10^{-5}$ | $1.58690\,10^{-5}$ | $1.58667\,10^{-5}$ | 1.000147 | Cumulative limit |

All 1,200 logged rejections are second-stage CFL violations at
attempt one. The first 1,199 each precede acceptance on attempt two.
The last rejection reaches the cumulative allowance before the
controller performs the usual reduction. The allowance is shared across
the simulation. The separate 12-attempt limit is never reached
on this trajectory. Both a real shortening of the accepted time
steps and the cumulative counter contribute to the stop. In particular,
the last accepted step is $7.9351\,10^{-6}$ s and advances the
clock normally. The two archived cap reductions by two and four
locate the same type of limit near $0.04752$ and $0.04763$ s.

The frozen reductions include $1$, $1/2$, $1/8$, $10^{-3}$,
$10^{-6}$, $10^{-10}$ and zero times the original trial step.
The stage state and the reconstructed density and momentum on the
two diaphragm quadrature points tend to their accepted values.
The recalculated stage CFL tends to the initial limit. On the last
accepted field the half-step gives a stage CFL of
$1.58678\,10^{-5}$ s and a ratio of 0.500038. The second Euler
mean and SSP-RK2 average are admissible. A fresh solver initialized
from that exact field accepts this single half-step with the existing
candidate assembly and conservation checks. This is a local replay
with the recorded physical increment. It does not continue the
original run beyond its rejection allowance.

## Where the CFL reduction originates

In the densely sampled onset window, the maximum point speed moves to
the diaphragm at accepted step 195, $t=0.03046875$ s. It grows from
about 3.250 to 3.299 m/s at face 95, point 0, between inner-ring
cells 31 and 32. By step 205 this point reaches 5.380 m/s. The accepted
density first drops below the exact pointwise minimum at step 203
($t=0.03171875$), with $\rho_{\min}=0.003905$. The stored step-205
mean density is 0.003655 versus an exact projected minimum of 0.005010.
The exact low density and the extra numerical depletion are distinct.
The first contraction occurs much earlier, during accepted step 5,
when characteristic speeds are still close to the initial scale.

As the CFL becomes restrictive, the outer-ring diaphragm face 256
between cells 95 and 96 supplies the largest individual contribution.
The centers are $(0.4921875,0.75)$ and $(0.5078125,0.75)$ m and
both volumes are $0.03681554\,\mathrm{m^3}$. The axial face has
revolved area $2.35619\,\mathrm{m^2}$ and two points at
$r=0.6056624$ and $0.8943376$ m. The outward axial normal from cell
95 is $(1,0)$. Point 1 controls the first rejection and point 0 has
the largest speed at the terminal state. The outer-ring wave sum
limits the step in cell 96 at both the first and terminal rejections.
Some inner- and outer-ring CFL values are nearly tied.

| Snapshot | Largest face 256 point speed (m/s) | Face 256 weighted sum | Limiting outer-cell sum | Binding constraint at the critical trace |
|---|---:|---:|---:|---|
| 211, accepted | 16.0535 | 37.8251 | 44.7130 | Internal energy |
| 211, rejected first Euler stage | 17.6008 | 41.4709 | 48.3574 | Internal energy |
| 1498, accepted | 194.792 | 458.968 | 463.993 | Density |
| 1498, rejected first Euler stage | 194.822 | 459.038 | 464.062 | Density |

The first rejected trial has $\rho\simeq5.25\,10^{-5}$ and
$|u_x|\simeq17.49$ at its limiting trace, with sound speed about
0.113 m/s. At the terminal accepted state, the face trace on cell 95
has $\rho=6.403\,10^{-8}$, $p\simeq7.054\,10^{-4}$,
$u_x\simeq70.60$ and $a\simeq124.19$ m/s.
Its $p/\rho$ is about $1.102\,10^4\,\mathrm{m^2/s^2}$.
The adjacent cell mean has $\rho\simeq5.245\,10^{-4}$,
$p\simeq1.137\,10^{-3}$, $u_x\simeq-0.589$ and
$a\simeq1.742$ m/s. In the terminal field the minimum mean density
is in cell 31, the minimum mean pressure in cell 95 and the largest
axial acoustic characteristic of a mean is about 3.251 m/s in
cell 83. The largest mean radial velocity is $2.54\,10^{-13}$ m/s.
The diaphragm point sets the spectral scale and the time step is
a weighted whole-cell reduction. This amplification chiefly affects
the axial traces.

At accepted step 211, the R3 coefficients in cell 95 are about
$(0.9825,0.9958,1,0.7612)$. At the terminal state they are
$(0.99913,0.99995,1,0.99370)$. The late unlimited and R3 density
traces at the critical face are $-5.805\,10^{-4}$ and
$-5.795\,10^{-4}$. The limiter operates on individual conservative
components and its regularized bounds allow that inadmissible trace.
Contraction uses the basic conservative parity reference with a
coefficient about 0.4750. Density lands on the relative margin
$\epsilon^{1/4}\rho_{\rm ref}$ to the reported precision. The
corrected internal energy per volume is $1.764\,10^{-3}$, well above
its local margin $3.47\,10^{-7}$. At step 211 internal energy binds
at about $1.23\,10^{-6}$ before the trial. A finite internal energy
divided by the small corrected density explains the large late
sound speed. The contraction constrains density and internal
energy. It supplies no bound on $p/\rho$ or $|\mathbf u|$.

Independent tensor-product quadrature reproduces the four volume
means of the corrected polynomials. Odd radial momentum remains
exactly zero on the axis. The replay matches the assembled face
fluxes and spectral sums. The raw traces, R3 traces, reference
margins, corrected values, per-point weights, integrated source and
residual, and both stage fields are archived separately.
[Contraction contract](EulerConservativePositivity.md)

## Flux decomposition and continuity checks

The critical traces are nearly reflections. In the table $M_p$ is
the pressure correction to mass Mach and $p_u$ is the velocity
correction to face pressure. The reflected convective Mach splits
nearly cancel. The CFL speed uses the envelope of $|u_{n,K}|+a_K$
with the physical side sound speeds, independently of the AUSM
interfacial speed $a_f$.

| Accepted index and point | $a_f$ | $(M_L,M_R)$ | $f_a$ | $M_p$ | $p_u$ | $p_f$ |
|---|---:|---:|---:|---:|---:|---:|
| 195, face 95 point 0 | 2.139 | $(0.468,-0.468)$ | 1 | $4.70\,10^{-16}$ | 0.008205 | 0.01920 |
| 211, face 256 point 1 | 2.659 | $(5.999,-5.999)$ | 1 | 0 | 0.008303 | 0.008304 |
| 300, face 256 point 1 | 96.24 | $(-1.803,1.803)$ | 1 | 0 | 0 | 0 |
| 1498, face 256 point 0 | 116.98 | $(0.604,-0.604)$ | 1 | $7.35\,10^{-11}$ | 0.001412 | 0.002743 |

The inward-directed traces drive the dominant positive $p_u$ at
step 211. At step 300 the outgoing supersonic branch sets both
pressure weights and the convective splits to zero, although the
point's CFL speed reaches 244.9 m/s. At the terminal point
$P_L^+\simeq P_R^-\simeq0.9434$. The mass rate is about
$-9\,10^{-15}$ and the energy flux carries that near-cancellation
of transport. On the adjacent asymmetric faces, the transport
and pressure-difference terms need not be small. The saved
cell-95 residual at step 1498 continues to remove mass at
$5.65\,10^{-4}$ kg/s and energy at $2.94\,10^{-3}$ W.

The independent 80-decimal oracle evaluated 5,076 recorded
interior pairs, including sensitivity replays. The largest
absolute differences are $3.88\,10^{-17}$ Pa in numerical
pressure and $1.34\,10^{-15}$ W/m² in energy flux.
Sixty-eight strongly cancelling mass or face-Mach results also
used a bound derived from the sizes of the split terms and the
rounding in the pressure correction. Their largest absolute Mach
difference is $9.21\,10^{-16}$. The separate intermediate
comparisons retain their dynamic scales and resolve both corrections.
There is no observed sign, branch, parameter or representability
error that explains the large spectral envelope. Near-cancellation
of a transport term also cannot account for the large $|u|+a$
computed independently from the traces.

### Frozen comparison

On accepted fields 211 and 1498, all five fluxes with the same
AxisParity, R3 and contraction have identical initial CFL.
Their residuals change the first stage differently under the
same trial increment.

| Accepted field | Rusanov | HLLC strict | HLLE | SLAU2 | AUSM+-up |
|---|---:|---:|---:|---:|---:|
| 211, $\Delta t/\tau(U^{(1)})$ | 1.04229 | 1.17427 | 1.12560 | 0.96353 | 1.02618 |
| 1498, $\Delta t/\tau(U^{(1)})$ | 1.09217 | 1.00454 | 1.05475 | 1.03497 | 1.000147 |
| 1498, face 256 point 0 axial momentum flux | 0.001905 | 0.001905 | 0.001604 | 0.001133 | 0.002743 |

Strict HLLC cannot assemble some of the other frozen states,
including field 300, because of nonpositive model star pressure.
These failures are retained. The bound shared by the five
methods on fields 211 and 1498 comes from the same face states.
The choice of flux affects how those states are generated.

On the same terminal field, changing the reconstruction to
Constant gives an initial CFL step of $4.77246\,10^{-4}$ s.
Nominal parity/R3/contraction gives $1.58690\,10^{-5}$ s.
Removing R3 locally while retaining parity and contraction still
gives $1.61634\,10^{-5}$ s. That small frozen effect contrasts
with the much larger trajectory effect of removing R3 from the
beginning. Changing the reconstruction or limiter on a saved field
does not reproduce the trajectory obtained by changing it at
initialization.

The signed flux balance locates the mass and energy loss on face 254
between the left outer-ring diaphragm cell 95 and the next cell
outward. At step 195 that face supplies essentially all of
$R_\rho=-0.03491$ kg/s and $R_E=-0.14609$ W in cell 95.
At step 211 the rates are $-0.02541$ kg/s and $-0.10412$ W.
The corresponding $d(E_v/\rho)/dt$ is positive, about 62.8 and
159.3 J/(kg s). The diaphragm contributes almost zero mass and
energy transport during that window. Varying the reference at
fixed fields 195 or 211 changes the local pressure force and
leaves this outward mass and energy loss unchanged to the
reported digits. This separates the immediate spectral effect
at the diaphragm from the preceding trajectory.

## Interactions and reference Mach

The matrix starts each control from the original initial data with
the same time cap and tolerances.

| Case | Last time | Accepted steps / rejections | Density and pressure minima over accepted states | Final density / axial speed / pressure $L_1$ |
|---|---:|---:|---:|---:|
| B, Constant RK2, reference 1 | 0.05 | 321 / 0 | 0.002601, 0.001040 | 0.04206 / 0.24678 / 0.02275 |
| D, nominal | 0.0473707 | 1498 / 1200 | 0.0005245, 0.001137 at the last accepted step | Target time not reached |
| Linear with R3, contraction and RK2 | 0.0473707 | 1498 / 1200 | See accepted-step trace | Target time not reached |
| Parity plus contraction, RK2 without R3 | 0.05 | 386 / 69 | 0.002086, 0.0007484 | 0.01988 / 0.21530 / 0.008165 |
| D with Forward Euler | 0.05 | 1082 / 0 | 0.0004952, 0.001086 | 0.02280 / 0.14385 / 0.006144 |
| D without contraction | 0.0007775 | 13 / 65 | See accepted-step trace | Inadmissible reconstructed internal energy |
| D with reference 0.8 | 0.05 | 321 / 0 | 0.001183, 0.001694 | 0.02283 / 0.13395 / 0.006486 |
| D with reference 0.5 | 0.05 | 321 / 0 | 0.008183, 0.007936 | 0.02241 / 0.13431 / 0.006949 |

Linear reproduces the failure at almost exactly the same time,
so the parity basis is unnecessary for this failure on the
rectangular tube. Without R3, there are 5,163 corrected cell-stages
and final radial velocity around $1.59\,10^{-4}$ m/s.
Forward Euler removes the comparison with a second-stage CFL.
It still requires small steps based on the accepted field,
with a minimum accepted step of $2.75\,10^{-6}$ s and 3,772
corrected cell-stages. This separates the rejection mechanism
specific to SSP-RK2 from the reconstructed state pathology
shared by both integrators. Without contraction the pilot
exhausts its 12 attempts in a single step because the reconstructed
internal energy around face 92 becomes inadmissible. Completed
variants close their integral balances near roundoff. Energy
$L_1$ for Constant, parity without R3, Forward Euler and references
0.8 and 0.5 is 0.2215, 0.08500, 0.08431, 0.08819 and 0.08770,
respectively.

The 0.8 and 0.5 reference choices were recorded after examining
the nominal frozen states and before the additional trajectories.
At the late diaphragm point $\sqrt{\bar M^2}\simeq0.604$,
so 0.8 selects the reference branch and 0.5 selects the local
RMS branch. At the first rejection $\sqrt{\bar M^2}\simeq5.999$,
and all three choices give $f_a=1$ at that point. On earlier
field 195, with RMS 0.468, $f_a$ is 1, 0.96, and 0.75,
and $p_u$ changes from 0.008205 to 0.007505 and 0.004623.
The mass correction stays negligible there because the trace
pressures are nearly equal. On the terminal frozen field,
$p_u$ changes from 0.001412 to 0.001304 and 0.001029, while
$M_p$ stays of order $10^{-10}$. The initial CFL is identical.
Thus reference Mach changes the pressure force and the
trajectory, while the initial CFL on each frozen state is
fixed by the traces.

Both lower references complete the case without rejections.
The 0.8 trajectory still has a final minimum density below
the exact projected value and a pressure minimum about nine times
the exact projected minimum. The pressure minimum with reference
0.5 is more than 43 times that reference. These are sensitivity
controls. Reaching the final time is insufficient to qualify
either reference as a robustness remedy.

## Validation and reproduction

No production change was justified by these results. The
instrumentation is compiled in an ignored evidence tree. It links
against the pinned libraries from the initial AUSM+-up investigation,
and the reproduction compares that baseline directly. The root
worktree retains all prior developments byte for byte. The only
additional maintained file is this report. HEAD, the index and
local ignore exclusions match the starting state. Among the
protected entries the sole digest change was `.git/config`,
outside the worktree. The investigation left that file as found.

From the project root, the main commands are

```bash
proof=output/verification/euler-ausm-expansion.66xtJgib
source tools/quality-versions.sh
quality_python_paths
python3 "$proof/instrument.py"
bash "$proof/build-overlay.sh" release
CFD_EXPANSION_TRACE=1 "$proof/discontinuities-release" \
    double D 64 2 quad 1 --flux ausm-plus-up \
    --ausm-reference-mach 1 --snapshots matched
```

The nominal pilot returns exit code 1 with the cumulative rejection
message. The evidence includes individual guarded commands and the
streams for this expected failure, the Constant control, frozen
replays, analytical comparison, and the short isolation matrix.
Run the archived scripts in a fresh evidence directory to retain
the original ledgers.

GCC Release and Clang 23.1.7 ASan/UBSan pass the six targeted suites
for fluxes, spatial assembly, time integration, positivity, slope
limiting and checkpoints. The separate instrumented sanitizer
trajectory reproduces the terminal numerical failure at step 1498
with no sanitizer report, and the sanitized frozen sensitivity
replay succeeds. The first sanitizer suite command stopped at
a missing archived limiter executable. The interrupted portion was
completed with a fresh isolated limiter test binary and the
checkpoint executable. The full format check, overlay formatting,
Python checks and the blocking clang-tidy policy on all four
investigation units passed. No blocking rule was changed.
The previous AUSM+-up validation remains applicable to the
unchanged production sources.

The guarded executable runs consumed 75.08 s and clang-tidy
consumed 21.39 s, against separate 120 s allowances. The ledgers
include the intermediate diagnostic runs and retries. No guard
interrupted a trajectory. Compilation and checksumming of the
protected archive are recorded separately. The study makes no
claim about mesh convergence, other gas models, or stationary
use. No F4 calculation was involved.

## Decision

**C. The identified interaction needs a targeted numerical
investigation before proceeding to stationary qualification.**
The unphysical trace wave speeds and the accumulated recoverable
rejections explain this stop. The kernel matches the published
formula on the measured traces, contraction preserves its documented
invariants, and the step checker correctly rejects the trial. A lower
reference Mach can avoid the problematic trajectory in this case
while still giving a poor pressure minimum. The focused unresolved
question is what drives the pre-rejection axial mass and energy
depletion under componentwise limited reconstruction. The onset
window identifies two diaphragm pairs and their adjacent outgoing
faces for a controlled comparison of their momentum and energy
residuals. Any subsequent change should address that mechanism while
retaining the admissibility and time-step checks.
