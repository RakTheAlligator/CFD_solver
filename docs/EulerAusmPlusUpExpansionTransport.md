# Spatial origin of the AUSM+-up double-rarefaction traces

**Decision B.** The dominant mechanism is identified for this case.
The adjacent cells retain too much axial momentum and specific energy
as they are drained through their outward axial faces. Their
reconstructions then approach a dilute, inward-directed trace at the
diaphragm. In the nominal window, almost all mass and energy loss from
the left outer-ring diaphragm cell 95 occurs through face 254. The
diaphragm face 256 contributes mainly through its axial pressure force.
The velocity correction to face pressure amplifies the trajectory in
this window. The pressure correction to mass has negligible influence
there. These are limitations of the tested combination in a strong
rarefaction. The local flux calculation, conservative update, and
positivity contract pass the checks described below.

## Reference, data and chronology

The configuration is the archived QUAD $64\times2$ unit tube,
with $\gamma=1.4$, $\rho_0=1$, $p_0=0.4$, axial speeds $\mp2.5$,
and a diaphragm at $x=0.5$. The axis has zero revolved face area,
the cylinder is a slip wall and the axial ends are transmissive.
The reference run uses AxisParity, componentwise Nishikawa R3 with
Vertex bounds, conservative contraction and SSP-RK2. The flux uses
Liou's directional interface speed with $M_{\rm ref}=1$,
$K_p=0.25$, $K_u=0.75$, and $\sigma=1$. The physical CFL is 0.2
and the cap is $0.01/64$ s. The unchanged tube pilot supplies the
initial and boundary data. Only an isolated observation copy stops
after accepted step 212. Its 212 numerical step records are identical
to the archived trajectory through the first recovered rejection.
[Initial flux study](EulerAusmPlusUp.md) ·
[Prior diagnosis of the SSP-RK2 rejection](EulerAusmPlusUpExpansionRobustness.md)

The pointwise exact state at the diaphragm is the star state for
all $t>0$. Its velocity is zero, density is 0.00402429, pressure
is 0.000177266 and sound speed is 0.2483315 m/s. The four fan edge
speeds are $\pm0.2483315$ and $\pm3.2483315$ m/s. The star
state is strictly admissible. For the right fan the reported
reference uses $a=[2a_*+(\gamma-1)\xi]/(\gamma+1)$ and
$u=\xi-a$, with $\xi=(x-0.5)/t$. The left fan follows by
reflection. Pressure and density follow the isentropic relations.
Exact cell pressure, velocity and sound speed in the tables are
evaluated from the projected conservative means. Exact face
fluxes use the exact point states.
[Clawpack Euler Riemann reference](https://www.clawpack.org/riemann_book/html/Euler.html)

Cells 31 and 32 lie in the inner ring and cells 95 and 96 in
the outer ring. They meet at diaphragm faces 95 and 256,
respectively. The left cells' outward axial faces are 92 and 254.
Chronology below refers to accepted fields except for the first
contraction and the attempted first stage. Selected complete
accepted fields come from the earlier archive. The new observation
records local means and actual face/source rates for the four cells
and detailed traces at selected indices.

| Accepted index and time (s) | Cell 95 mean density | Face 256 trace density | Face 256 axial acoustic envelope | Observation |
|---|---:|---:|---:|---|
| 0, 0 | 1 | 1 | 3.2483 | R3 already strongly limits the axial momentum slope, with coefficient $7.92\,10^{-7}$ at the initial jump. |
| First Euler stage of step 5, input time 0.000625 | See stage archive | See stage archive | Near initial scale | First contraction, with coefficient about 0.9953 in the four diaphragm cells. |
| 179, 0.02796875 | See local ledger | $3.941\,10^{-3}$, inner-ring face 95 | See trace archive | First accepted diaphragm trace below the exact star density. |
| 180, 0.028125 | 0.007616 | $3.773\,10^{-3}$ | 2.5792 | Mean pressure is 0.01123 versus exact projected 0.0002953. |
| 195, 0.03046875 | 0.005002 | $1.657\,10^{-3}$ | 3.2995 | At the first rise in the densely saved window, the outer left trace is already directed into the diaphragm. |
| 203, 0.03171875 | 0.003905 | $7.673\,10^{-4}$ | 4.5971 | The mean falls below the exact pointwise density minimum. This recorded trace remains admissible without contraction. |
| 205, 0.03203125 | 0.003655 | $5.632\,10^{-4}$ | 5.3801 | The underdense trace has $u_x=+2.321$ and $a=3.060$ m/s. |
| 211, 0.03296875 | 0.002955 | $6.525\,10^{-5}$ | 16.0535 | Raw and R3 densities at this point are negative. The contracted trace is limited by internal energy. |
| First trial from 211 | 0.002848 | $5.249\,10^{-5}$ | 17.6008 | The old study identifies this as the first second-stage CFL rejection. |

A sparse record of the two diaphragm faces at every accepted step
finds a minimum of 0.004113 at step 178 and 0.003941 at step 179.
The first crossing is about 0.005 s before the first CFL rejection.
Early limiting and occasional contraction occur while speeds are
still near their initial scale. The mean is already too energetic
at step 180.
Late thinning and the reversal between the left cell's mean axial
velocity and its trace occur before the terminal spectral amplification.

## Two-stage cell budgets

For an accepted step the observation associates the spatial
assembly at $U^n$ and the successful first Euler stage to the
actual accepted increment. The assembly at $U^n$ is the initial
assembly of the first step or the saved candidate assembly of
the preceding accepted step. In each stage we store the flux
actually returned by the owning face calculation, its quadrature
weight $w_{f,q}$ and the cell's integrated geometric source. With
$\sigma_{if}=1$ for an outward owner normal and $-1$ for the
neighbor, the discrete ledger is

$$
V_i(U_i^{n+1}-U_i^n)=
-\tfrac{\Delta t}{2}\sum_{f,q}\sigma_{if}w_{f,q}
\bigl(F_{f,q}(U^n)+F_{f,q}(U^{(1)})\bigr)
+\tfrac{\Delta t}{2}\bigl(S_i(U^n)+S_i(U^{(1)})\bigr).
$$

The rejected stage is kept for diagnosis and omitted from that
ledger. The maximum local closure errors over 212 steps and
four cells were $2.71\,10^{-18}$ kg, $1.17\,10^{-17}$ N s,
$1.63\,10^{-21}$ N s and $1.22\,10^{-17}$ J. The residual
and first Euler increment were checked separately. Internal energy
is derived from $(\rho,m_x,m_r,E_v)$, where $E_v=\rho E$ is
total energy per volume. It does not enter as an independent
conservative component.

The exact conservative projection integrates each polynomial fan
piece with five-node Gaussian quadrature, using the full revolved
volume. Exact face integrals are computed separately. On an axial
face the physical flux is multiplied by its revolved area. On a
radial face the only nonzero exact rate is the pressure force,
proportional to $2\pi r\int p\,dx$. The radial source is
$2\pi\Delta r\int p\,dx$. Time integration splits at every
fan edge crossing of a relevant face or cell endpoint and uses a
16-node rule on each interval. The independently integrated exact
face and source contributions close the change in exact means
within the prescribed $2\,10^{-15}$ absolute and
$5\,10^{-12}$ relative comparison tolerances.

The table reports signed contributions **to** the left outer-ring
cell 95, from accepted step 180 ($0.028125$ s) to the state
before the first rejected trial ($0.03296875$ s).

| Face or term | Discrete mass (kg) | Exact mass (kg) | Discrete axial impulse (N s) | Exact axial impulse (N s) | Discrete energy (J) | Exact energy (J) |
|---|---:|---:|---:|---:|---:|---:|
| Outward axial face 254 | $-1.71581\,10^{-4}$ | $-2.30581\,10^{-5}$ | $+3.77418\,10^{-4}$ | $+1.15162\,10^{-5}$ | $-7.15013\,10^{-4}$ | $-5.52832\,10^{-6}$ |
| Diaphragm face 256 | $\simeq0$ | 0 | $-2.20605\,10^{-4}$ | $-2.02310\,10^{-6}$ | $\simeq0$ | 0 |
| Net cell change | $-1.71581\,10^{-4}$ | $-2.30581\,10^{-5}$ | $+1.56813\,10^{-4}$ | $+9.49310\,10^{-6}$ | $-7.15013\,10^{-4}$ | $-5.52832\,10^{-6}$ |

The radial contributions are distinct and cancel. Face 96, outer
wall face 257 and the geometric source contribute
$+1.68745\,10^{-6}$, $-3.37489\,10^{-6}$ and
$+1.68745\,10^{-6}$ N s in the discrete ledger. The corresponding
exact magnitudes are $6.17812\,10^{-8}$,
$1.23562\,10^{-7}$ and $6.17812\,10^{-8}$. Cell 31 has one
third of the volume and similar normalized behavior. The right
cells give the reflected balances. This is a conservative spatial
transport error, with no numerical loss of the left/right pair's
shared face rate.

Over the late window, face 254 exports 7.44 times the exact mass
and 129.34 times the exact energy. Its transported energy per unit
mass is 4.167 J/kg, versus 0.2398 J/kg exactly for that window.
For perspective, at its end the exact face speed is
$-0.1880$ m/s, enthalpy 0.2221 J/kg and mass flux
$-0.001531$ kg/(m² s). The nominal flux has $\dot m=-0.01078$
kg/(m² s) and transported enthalpy 4.098 J/kg.
The discrete energy loss is large relative to the exact late
loss, while a larger fraction of the numerical cell's mass than
of its energy is removed. Thus the remaining specific total
energy grows in the sampled cell. From the start up to the
first rejection, the net energy outflow is about 0.0004975 J
*less* than the exact total. At this time the numerical mean in
cell 95 still has $E_v=0.01413$ J/m³, $u_x=-1.648$ m/s and
$p=0.004045$ Pa. The exact projected mean has energy near
$6.15\,10^{-4}$ J/m³, speed near $-0.060$ m/s and pressure
near $2.43\,10^{-4}$ Pa. Both the preceding retained energy
and the late drain matter.

## Local flux mechanism and matched comparisons

On face 254 at step 211, the point normal is axial and
$(M_L,M_R)\simeq(-1.317,-2.491)$. The interface uses the right
state, which is the left diaphragm cell's outward-side trace.
The pressure-difference correction to mass is cut off and the
velocity correction to pressure vanishes. The convective mass flux
is $-0.01078$ kg/(m² s), and its enthalpy flux is $-0.04419$ W/m².
The axial momentum flux consists of $0.01989$ Pa from transport
and $0.004003$ Pa from the split pressure. This excessively fast
outgoing upwind transport differs from the exact subsonic fan rate.
The same basic branch is present at the sampled face 254 points
through the late window.

On face 256 at step 195 the two reflected traces produce almost
zero mass and energy flux, despite a pressure force of 0.01920 Pa.
The pressure splitting supplies about 0.01100 Pa and the velocity
correction supplies 0.008205 Pa. By step 211 at the same point,
the interface Mach numbers are about $+5.999$ and $-5.999$.
Transport still cancels to numerical accuracy. The face pressure
is about 0.008304 Pa, of which 0.008303 Pa comes from the
normal-velocity jump. On cell 95 that pressure force contributes
negative axial momentum, reinforcing the outward motion. The
positive momentum transfer through face 254 reduces the magnitude
of the cell's negative momentum. Both rates differ from the
analytical rates. In particular, the net axial impulse over the
late window has the positive sign, despite the diaphragm's
opposing pressure force.

The decomposition uses
$\dot m=a_f\rho_{\rm up}(M_4^++M_4^-+M_p)$ and
$p_f=P_5^+p_L+P_5^-p_R+p_u$. Decomposition of transported momentum
and energy holds the **actual** selected state fixed. Removing
$M_p$ would also change the selected state where it changes the
sign of the total mass Mach. Among the selected pairs there was
one such near-zero crossing at face 256. The radial transport is
small and the pressure contribution is normal. The actual
pointwise flux agrees with the direct kernel replay on the
recorded states. The independent Decimal reference evaluated 162
selected pairs, with maximum absolute numerical-pressure error of
$2.82\,10^{-17}$ Pa. It checks the four flux components, the
interfacial speed, both Mach values, splits, corrections and CFL
speed. It allows propagated input rounding in the small
differences of pressure and velocity. No formulation discrepancy
was found.
[Liou, AUSM+-up equations (69)–(77)](https://doi.org/10.1016/j.jcp.2005.09.020) ·
[Consulted article text](https://www.academia.edu/2088838/A_sequel_to_AUSM_Part_II_AUSM_sup_sup_up_for_all_speeds)

Frozen fields use exactly the saved conservative inputs. The
five-flux comparison keeps the reconstructed traces, limiter and
contraction fixed. An identical $1.5625\,10^{-4}$ s increment
was used to report the forward Euler trial change $\Delta t R/V$.
These frozen increments are diagnostics, including for fields
where that increment would be too large for advancing the solver.

| Flux, common AxisParity/R3/contraction on field 211 | Cell 95 $R_\rho$ (kg/s) | $R_{m_x}$ (N) | $R_E$ (W) | Face 256 point 0 axial momentum flux (Pa) |
|---|---:|---:|---:|---:|
| Rusanov | −0.01304 | −0.02250 | −0.07072 | 0.03331 |
| HLLC strict | −0.02392 | −0.02186 | −0.10163 | 0.03331 |
| HLLE | −0.02541 | −0.0003153 | −0.10412 | 0.02403 |
| SLAU2 | −0.01822 | +0.04305 | −0.07467 | 0.0001076 |
| AUSM+-up | −0.02541 | +0.03673 | −0.10412 | 0.008304 |

The common cell-95 wave sum in that comparison is 44.713
m³/s. Since the trace is fixed, changing flux does not
remove the excessive characteristic speed here. At step 195
and 211, HLLE and AUSM+-up give the same outer-face mass
and energy drain to the recorded precision. Other fluxes alter
the drain and the momentum balance. Their frozen behavior alone
does not determine the trajectory.

With AUSM+-up on field 211, Constant produces
$R_\rho=-0.01148$ kg/s, $R_E=-0.07058$ W and wave sum
14.49 m³/s. It uses the admissible means directly and the
diaphragm point speed is 3.033 m/s. AxisParity with
contraction and no R3 gives $R_\rho=-0.02520$ kg/s,
$R_E=-0.11379$ W and wave sum 39.95 m³/s. The high
speed remains possible on this input without componentwise
slope limiting. The archived full trajectory without R3
does better than this instantaneous change would suggest,
showing the importance of the preceding evolution.

## Formation and limits of the repaired trace

For cell 95 at the diaphragm, the reconstruction reverses the
sign of axial momentum relative to the cell mean before the
first sustained speed increase. At step 180 the mean is moving
outward with $u_x=-1.199$ m/s. Its raw diaphragm trace has
positive axial momentum and density $0.003614$. The R3 trace
already lies below the exact diaphragm density at 0.003773.
At step 195, R3 moderates the raw inward velocity from 1.098 to
1.000 m/s and raises density from 0.001569 to 0.001657.
It also raises the reconstructed total energy from 0.01341 to
0.01647 J/m³ because the downward energy increment is limited
more strongly than the density increment. Consequently $p/\rho$
rises from 3.176 to 3.777 m²/s², and the acoustic contribution
outweighs the decrease in $|u_x|$. Contraction is inactive at
this point. This is a demonstrated coupling effect of independent
limiter coefficients, with no error in the formula of the
scalar limiter inferred from it.

At the first contraction early in the run, the inadmissible
trace of cell 95 is on face 254. Its R3 density is still about
0.876 and its internal energy per volume is negative. At the
later stage 211, the diaphragm trace is inadmissible before
contraction. The basic conservative reference is admissible and
its even variables equal the means. The reconstruction records
also give its odd radial momentum with the parity scaling.

| Step 211, left trace at face 256 point 0 | Density | Axial momentum density | Radial momentum density | Total energy density |
|---|---:|---:|---:|---:|
| Mean | $2.9554\,10^{-3}$ | $-4.8710\,10^{-3}$ | $2.15\,10^{-20}$ | $1.4128\,10^{-2}$ |
| Unlimited | $-6.4428\,10^{-5}$ | $+1.2239\,10^{-3}$ | $-1.65\,10^{-19}$ | $6.2714\,10^{-3}$ |
| R3 | $-1.1579\,10^{-5}$ | $+1.1980\,10^{-3}$ | $-1.65\,10^{-19}$ | $8.1473\,10^{-3}$ |
| Reference | $2.9554\,10^{-3}$ | $-4.8710\,10^{-3}$ | $1.68\,10^{-20}$ | $1.4128\,10^{-2}$ |
| Contracted and used | $6.5254\,10^{-5}$ | $+1.0408\,10^{-3}$ | $-1.60\,10^{-19}$ | $8.3022\,10^{-3}$ |

The construction raises the density and supplies admissible
internal energy, while retaining inward momentum in a very low
density trace. At step 211, $u_x=15.95$ m/s and $a=0.103$ m/s
there. The pressure calculation involves cancellation. The ratio
$(E_v+E_{\rm kin})/(E_v-E_{\rm kin})$ is approximately
$1.34\,10^4$, so the pressure is sensitive to small input
errors. This sensitivity cannot explain the high axial velocity
$|m_x|/\rho$, which is already present in the conservative ratio.
The independent precision comparison detects no material error
in the recovered flux. On the archived terminal field the
binding constraint becomes density rather than internal energy.
The same basic reference yields $\rho=6.403\,10^{-8}$,
$u_x=70.60$ and $a=124.19$ m/s. In that case the internal
energy per volume is about $1.764\,10^{-3}$, comfortably above
the internal-energy margin. Contraction preserves the conservative
means and admissibility at checked points. This contract does not
control speed, acoustic speed or specific enthalpy.
[Conservative positivity contract](EulerConservativePositivity.md)

## Two short counterfactuals from one field

The complete authenticated step-180 mean field is the common
input. Three runs end at physical time 0.033046875 s with the
same cap and the same nominal reconstruction. The nominal replay
reproduces the first trajectory's accepted endpoint to roundoff.
Its last increment uses the half cap because of the comparison
endpoint. All three short controls take 32 accepted increments
without rejection. They measure spatial sensitivity up to the same
time, with no alteration to the original rejection budget or
controller.

| Diagnostic selection | Final cell 95 density | Final cell 95 $u_x$ (m/s) | Final cell 95 pressure (Pa) | Largest final diaphragm speed (m/s) | Volume-weighted $L_1$ of $u_x$ / pressure |
|---|---:|---:|---:|---:|---:|
| Nominal replay | 0.002902 | −1.652 | 0.003980 | 16.77 | 0.18167 / 0.007728 |
| Pressure-to-mass correction disabled, $K_p=0$ | 0.002902 | −1.652 | 0.003980 | 16.77 | 0.18167 / 0.007728 |
| Velocity-to-pressure correction disabled, $K_u=0$ | 0.003284 | −0.9873 | 0.005354 | 6.506 | 0.15974 / 0.007770 |
| Exact projected | 0.004906 | −0.05939 | 0.0002421 | See exact point characteristics | 0 / 0 |

Disabling $K_p$ leaves the measured result unchanged to roundoff.
The cut-off suppresses it at the supersonic drain and pressure
symmetry makes it negligible at the other end of the cell.
Disabling $K_u$ reduces the excess axial speed and changes the
evolved drain. The observation counts no repaired cell-stages,
versus 16 in the nominal replay. The pressure error remains and
slightly increases in the whole-domain norm. The density and
energy norms barely change. The local conservative budgets close
in all three controls. These single-term removals are diagnostics,
with no proposed replacement for the published flux.

## Scope, evidence and next decisions

The comparisons establish a causal role for the reconstructed state
in producing a high spectral envelope and, on this seeded window,
for $p_u$ in amplifying the trajectory. The exact local budgets
separate the energetic error already present in the accepted means
from the later contraction. They do not prove which spatial
ingredient first creates the earlier pressure and energy error for
other fluxes, meshes or rarefactions. On these saved fields the
componentwise limiter alters the co-variation of the conservative
increments. The observation does not establish that it alone causes
the state, since high speeds can persist when the same field is
reconstructed without R3.

For future methods, admissibility of cell means, trace
admissibility and control of trace characteristic scales need
separate checks. A coupled limiter or a reconstruction based on
primitive or characteristic variables can address the relation
between density, momentum and energy, provided the resulting
conservative means are still reproduced and positivity is verified.
An invariant-domain method requires an admissible low-order update
and a conservative correction strategy. The observed trace
contraction by itself gives neither a time-update invariant
domain nor a control of $p/\rho$. Stronger trace constraints
would need a physically justified reference and independent
tests on ordinary smooth fans as well as very dilute states.

Stationary qualification can proceed as a separate task, with
strong reconstructed rarefactions and near-vacuum outflow excluded
from affirmative robustness claims. A completed run or improved
step count is insufficient for those cases. A future qualification
would need accurate local mass, momentum and energy transport
and bounded characteristic scales against independent references.
This investigation introduces no production correction or
new numerical method.

The ignored evidence tree is
`output/verification/euler-ausm-expansion-transport.2DkhW6yq/`.
It contains the observations, exact reductions, factor checks, the
frozen and short-window comparisons, and the isolated instrumentation
source. Reproduce from the project root using the pinned tools and
the local archives. The principal commands are

```bash
proof=output/verification/euler-ausm-expansion-transport.2DkhW6yq
source tools/quality-versions.sh
quality_python_paths
python3 "$proof/instrument.py"
bash "$proof/build.sh" release
"$proof/release/transport" double D 64 2 quad 1 \
    --flux ausm-plus-up --ausm-reference-mach 1 --snapshots matched
"$cad_dir/python" -B "$proof/budgets.py" \
    "$proof/validation/nominal-prefix.csv" nominal 0
"$cad_dir/python" -B "$proof/frozen-input.py"
"$proof/release/frozen" "$proof/frozen.dat"
```

The overlay builds against the pinned libraries from the initial
AUSM+-up study. The attached guarded command records cover the
ledger reduction, comparison at the first density crossing,
Decimal check and seeded windows. GCC Release and Clang 23.1.7
ASan/UBSan pass the six targeted suites for local fluxes, spatial
assembly, time integration, positivity, slope limiting and
checkpoints. The sanitized observation prefix and frozen replay
also pass. Full repository formatting, overlay formatting,
Python checks and the blocking clang-tidy policy on five
investigation units pass. The wall-clock ledgers record **18.57 s**
for simulations, experiments and executable checks and
**14.25 s** for clang-tidy. Both are below their separate
120 s budgets. The complete trajectory, controller checks and
general flux comparisons are reused from the previous work.
No simulation F4 was involved.

The new protected baseline started with the same `.git/config`
digest recorded at the end of the prior study. Its size, mode
and timestamps also match the prior final observation. The
previous archive contains digests and metadata, rather than a
pre-change copy of the contents or a record of the writing
process. The earlier origin therefore cannot be attributed from
the available evidence. No configuration contents were read
or disclosed and no configuration was restored. The new
before/after comparison records the repository and protected
data separately.
