# Experimental AUSM+-up interior flux

This study starts from `0701afb`. It adds Liou's 2006 flux to physical-time
verification. The default flux remains Rusanov. The four historical fluxes
retain their equations, thermodynamic evaluation, boundary closures, and
time-step policy.

## Formulation and parameters

Liou's 2006 paper, §3.3, equations (69)–(77), specifies the mass and
pressure contributions. It permits both an arithmetic mean of the input
sound speeds and the directional critical sound construction in §2.3.2,
equation (30). This study uses equation (30). The construction in
equation (28) uses a magnitude on each side and can produce an expansion
shock in Liou's test. The split polynomials come from §2.1–2.2, and the
reference Mach and scaling are discussed in equations (13)–(14).
[Liou, JCP 214 (2006)](https://doi.org/10.1016/j.jcp.2005.09.020) ·
[Full text consulted](https://www.academia.edu/2088838/A_sequel_to_AUSM_Part_II_AUSM_sup_sup_up_for_all_speeds)

The original AUSM splits advection and pressure. AUSM+ refines the
polynomials and the interface sound construction. AUSM+-up adds
pressure diffusion to mass transport and velocity diffusion to the
interface pressure, balanced by a Mach-dependent scale. SLAU and
SLAU2 are separately derived low-dissipation fluxes. The SLAU2 already
in CFD_solver uses a signed density-weighted transport speed, a
different pressure diffusion function, and an arithmetic interfacial
sound speed. AUSM+-up2 combines the AUSM+-up mass construction with a
different pressure flux studied alongside SLAU2. This implementation
takes its mass and pressure fluxes from the 2006 paper.
[Original AUSM](https://ntrs.nasa.gov/citations/19930063192) ·
[AUSM+ preprint](https://ntrs.nasa.gov/citations/19940020698) ·
[Kitamura and Shima, JCP 245 (2013)](https://doi.org/10.1016/j.jcp.2013.02.046) ·
[Repository SLAU2 study](EulerSlau2.md)

Use the left-to-right normal $\mathbf n=(n_x,n_r)$, normal speed
$u_K=\mathbf v_K\cdot\mathbf n$, and total specific enthalpy
$H_K=(E_{v,K}+p_K)/\rho_K$. Here $E_v$ is total energy per volume and
includes both velocity components. The critical speed uses that total
enthalpy. The directional denominators and all Mach splits use the
normal speed. For the common calorically perfect gas,

$$
a_{*,K}^2=\frac{2(\gamma-1)}{\gamma+1}H_K,\qquad
a_f=\min\!\left(
\frac{a_{*,L}^2}{\max(a_{*,L},u_L)},
\frac{a_{*,R}^2}{\max(a_{*,R},-u_R)}\right).
$$

Define $M_K=u_K/a_f$, $\bar M^2=(M_L^2+M_R^2)/2$,
$M_o=\min(1,\max(\sqrt{\bar M^2},M_{\rm ref}))$, and
$f_a=M_o(2-M_o)$. For $|M|<1$ the polynomials are

$$
\begin{aligned}
M_2^\pm(M)&=\pm\tfrac14(M\pm1)^2,\
M_4^\pm(M)&=M_2^\pm(M)(1\mp16\beta M_2^\mp(M)),\
P_5^\pm(M)&=M_2^\pm(M)(\pm2-M\mp16\alpha M M_2^\mp(M)),\\
\beta&=\tfrac18,\qquad \alpha=\tfrac3{16}(-4+5 f_a^2).
\end{aligned}
$$

For $|M|\ge1$, use $M_4^\pm=(M\pm|M|)/2$ and
$P_5^\pm=M_4^\pm/M$. Both branches agree at sonic speed. With
$\bar\rho=(\rho_L+\rho_R)/2$ and right-minus-left jumps,

$$
\begin{aligned}
M_p&=-\frac{K_p}{f_a}\max(1-\sigma\bar M^2,0)
                       \frac{p_R-p_L}{\bar\rho a_f^2},\
p_u&=-K_u P_5^+(M_L) P_5^-(M_R)(\rho_L+\rho_R) f_a a_f (u_R-u_L),\
M_f&=M_4^+(M_L)+M_4^-(M_R)+M_p,\
p_f&=P_5^+(M_L)p_L+P_5^-(M_R)p_R+p_u,\
\dot m&=a_f M_f\rho_{\rm up},\
\widehat F&=\dot m(1,v_{x,\rm up},v_{r,\rm up},H_{\rm up})
                   +p_f(0,n_x,n_r,0).
\end{aligned}
$$

The sign of $M_f$ selects the transported state. $M_p$ is dimensionless.
$p_u$ and $p_f$ are in Pa, $\dot m$ is in kg/(m² s), and the last
component is in W/m². The pressure term propagates only along the normal.
A positive pressure jump at rest drives mass from right to left. At
equal pressure an increasing normal velocity reduces the interface
pressure. The numerical pressure term can be negative for admissible
input states. The kernel checks the representability of the flux.

| Parameter | Selection | Contract |
|---|---|---|
| $K_p$ | 0.25 by default | Finite in $[0,1]$. Scales pressure diffusion in the mass Mach. |
| $K_u$ | 0.75 by default | Finite in $[0,1]$. Scales normal-velocity diffusion in the pressure. |
| $\sigma$ | 1 | Original recommended setting. It turns $M_p$ off when $\bar M^2\ge1$. |
| $\alpha,\beta$ | Derived $\alpha$ and fixed $\beta=1/8$ | Part of the chosen polynomials. |
| $M_{\rm ref}$ | Explicit, finite and strictly positive | Simulation-scale Mach. The formula saturates at 1 for values at or above 1. |

The local Mach RMS $\sqrt{\bar M^2}$ and the effective $M_o$ are
separate from the characteristic $M_{\rm ref}$ of the problem.
At rest $M_o=\min(M_{\rm ref},1)$, including a quiescent pressure
jump. Zero reference Mach would make the model singular for such a
pair and is rejected at preparation. There is no machine floor,
adaptive reference, clipping or rescue flux. Liou evaluates shock
tubes with nonuniform leading pressure using $f_a=1$. The matched tube
matrix uses that setting through $M_{\rm ref}=1$ for the complete
comparison, including the contact control.

For equal traces the splits give $M_f=M$ and $p_f=p$.
With equal pressure and zero normal transport, both a density
contact and a tangential shear give $\dot m=0$ and the physical
pressure flux in exact arithmetic. A moving normal contact with equal pressure and normal speed has
equal Mach numbers because it uses one shared face speed. The flux
then upwinds the transported state. The resulting discrete advection
can diffuse the moving contact. The supersonic same-direction branches
give the upwind physical flux when both interface Mach magnitudes
are at least one. Reversing the normal and swapping states preserves
$a_f$, $\bar M^2$, $f_a$, and $p_f$, negates $M_f$, and therefore
negates the conservative flux. Rotation preserves every normal
projection and the enthalpy, rotating the momentum flux as a vector.

## Numerical and software contracts

Each side is evaluated once by the shared EOS. Structural normal and
state errors retain the shared contract. Positive density and internal
energy of both sides say nothing about the sign of a numerical pressure
term or admissibility of a subsequent update. The flux and acoustic
envelope are converted through the same checked representation
functions as the historical kernels. A nonzero flux component that
underflows to zero is a model failure. The implementation uses
extended intermediates on the qualified platform. Very large
condition numbers, pressure differences at the EOS resolution limit,
and ranges on systems without extended `long double` remain
limitations. Optional interface diagnostics are published only on
success.

For two subsonic traces the convective Mach is evaluated as
$(M_L+M_R)/2 + (M_L^4-M_R^4)/8$, with a factored fourth-power
difference. For two outgoing traces close to the sonic branch the
same polynomial is factored in distances to the sonic endpoints.
The opposing pressure polynomial retains the extra sonic zero at
$f_a=1$. The diagnostic split weights minus one half are evaluated
directly to retain dynamic contributions much smaller than a unit
weight. These are algebraic forms of the published polynomials.
Zero corrections skip arithmetic that would otherwise form an
unnecessary small denominator or a vanishing product.

`EulerFluxOptions` carries a typed, experimental AUSM+-up record,
accepted only with that method and the common `Reject` policy.
`select_euler_flux` binds one callable and stores a prepared context
by value in `EulerBoundFlux`. The bound context has no mutating
interface. The historical callable adapters ignore it and enter the
unchanged kernels without selection or option checks inside face
loops. The AUSM+-up callable uses the context directly. Selection,
validation and ownership require no allocation. A separate context
pointer would need an owned lifetime or rebinding on moves. A functor
variant would dispatch on its alternative within each face call.
The single bound call preserves the existing dispatch pattern and
has a fixed storage cost per operator. No flux or cell-field layout
was changed.

The operator integrates each interior flux once, with opposite
signs in the two cells. It uses the same axisymmetric geometry,
quadrature, reconstruction, limiter and positivity machinery.
Boundary closures remain in control of their own face rates.
For the time-step estimate the flux returns
$\max(|u_L|+a_L,|u_R|+a_R)$, using the physical side sound speeds
$a_K=\sqrt{\gamma p_K/\rho_K}$. This encloses the spectral radii of the
Euler flux Jacobians of the two states. It is an unchanged acoustic
restriction for the axisymmetric assembler. It supplies neither an
all-regime nonlinear stability proof for the discrete flux and source
updates nor a justification for relaxing CFL at low Mach. A trial
AUSM+-up model failure participates in the existing transactional
rejection and global step reduction. An accepted-state flux error
still propagates with face context.

The experimental selection is available in the transient
discontinuity and reconstructed MMS pilots and in frozen diagnostics.
Stationary construction, exact restart, checkpoint identity, and
the user catalogue exclude it. A future exact continuation must
include $M_{\rm ref}$, $K_p$ and $K_u$ and the choice of acoustic
formulation if that choice becomes configurable. A multi-phase
application changing such parameters would construct a new bound
operator and start new continuation history. Stationary verification
should first establish limits for ForwardEulerLocal and characterize
CDV-89, CDV-75, CDV-16 and the Mach 2 and Mach 6 normal shocks before
testing a frozen Rusanov approximation in Scalar LU-SGS. Weak-Mach
convergence needs separate coverage of the boundaries and the acoustic
pseudo-step. A successful transient pilot gives no stationary
qualification.

## Local verification and low-Mach scaling

The independent Python oracle evaluates the signed $M_2$ and $M_4$
forms, the two pressure weights, and two signed transport
contributions at 80 decimal digits from the actual binary inputs.
The C++ probe supplies 22 entries per pair including the acoustic
speed, local and scaled Mach, both corrections and the conservative
flux. The oracle compares 140 pairs. It reuses the SLAU2 fixtures
and adds paired references above and below the local Mach, zero and
unit diffusion coefficients, reversed normals and a resolved
$10^{-20}$ transport control. Tests compare $M_p$, $p_u$ and the
centered split biases on their own scales, with a roundoff allowance
propagated from the two pressures or the normal-velocity jump.
The outgoing sonic cancellation cases use a $2\,10^{-6}$ relative
tolerance on the vanishing terms. Conservative low-Mach outputs also
pass tests scaled by $M$ or $M^2$ as appropriate. The largest
error-to-allowance ratio is 0.386 for $M_p$. The registered CTest
runs this comparison without writing data into the source tree.

C++ regressions cover equal states, stationary shear and contact,
normal and input contracts, rotations and orientation, signed
interface pressure, parameters, overflow and underflow, unchanged
inputs and rejection diagnostics. Two operators using reference
Mach 0.1 and 0.5 generate different face rates, maintain separate
contexts, and close local and global balances. Interleaving calls
reproduces the first result exactly. The transient tests include
Forward Euler, an SSP-RK2 unrepresentable trial flux, unchanged
accepted state and diagnostics on rejection, and recovery by reducing
the common step. One-level manufactured controls also exercise linear
and parity reconstruction at their prescribed physical time steps.

For the well-prepared family $\mathbf v=O(M)$, $\Delta p=O(M^2)$
and $a_f=O(1)$. Then $M_p=O(M^2/f_a)$,
$p_u=O(M f_a)$, and each pressure split's bias relative to one half
is $O(M^3+M f_a^2)$. If $M_{\rm ref}$ scales with $M$ or the local
Mach dominates and itself scales with $M$, $f_a=O(M)$. Thus $M_p$
can change the leading mass rate at fixed jump shape. The pressure
error remains on a dynamic $O(M^2)$ scale. A finite fixed reference
eventually holds $f_a$ constant and leads to $O(M)$ pressure biases
and velocity diffusion at a generic velocity jump. This trade-off
affects both pressure and normal momentum. Transported tangential
momentum has an additional velocity factor, while the energy flux
carries the background enthalpy times the mass flux. For smooth and
compression pairs with $H-H_0=O(M^2)$, report dynamic energy after
subtracting $H_0$ times mass. An entropy jump can change $H$ at order
one, so the same dynamic-energy scaling is a comparison unit rather
than an expected regular limit in that family.

Observed slopes between $M=10^{-2}$ and $10^{-4}$ in the compression
pair, with $p_0=1/\gamma$ and $\rho_0=a_0=1$:

| Reference Mach | $f_a$ | $|M_p|$ | $|p_u|$ | Absolute sum of centered split biases |
|---|---:|---:|---:|---:|
| $M$ | 0.999 | 1.001 | 1.999 | 2.998 |
| 0.1 | 0.000 | 2.000 | 1.000 | 1.000 |
| $M/8$, below local RMS | 0.999 | 1.001 | 1.999 | 2.999 |

At $M=10^{-4}$ the axial flux deviation from the centered physical
flux, divided by $M^2$, is about 6000 for Rusanov, HLLC and HLLE,
0.307 for SLAU2, 0.551 for AUSM+-up with reference $M$, and 1098
for AUSM+-up with fixed reference 0.1. The corresponding tangential
deviations are approximately 1500 for Rusanov and HLLE, $-0.075$
for HLLC and SLAU2, and $-0.059$ for scaled AUSM+-up. The scaled
AUSM+-up mass deviation divided by $M$ is 0.0411 versus $1.50\,10^{-5}$
for SLAU2 on that pair. The dynamic-energy deviations divided by $M^3$
are 0.0125 and 0.00125, respectively. All four well-prepared families,
both signs of the local/reference ordering, and all seven Mach
levels are retained in the data.

In the rest pressure-jump control, changing the reference from
0.5 to 0.01 changes $M_p$ from $-0.75$ to $-28.27$ and leaves
$p_f=1.25$. On the compression pair at $M=0.01$, reference 0.1,
$K_p=0$ sets $M_p$ to zero and $K_p=1$ quadruples it relative
to the nominal setting. $K_u=0$ sets $p_u$ to zero and $K_u=1$
changes it from $7.81\,10^{-4}$ to $1.04\,10^{-3}$. Its
change acts on the normal pressure term. The pressure diffusion
change also changes the tangential transport through the upwind
mass rate. The equal-pressure stationary shear control gives zero
mass and tangential transport for each tested parameter set.
No coefficients were fitted to these pairs.

## Frozen axisymmetric benchmarks

Use the existing independently projected axial shear and
axisymmetric MMS on $12\times12$ QUAD, with physical cell volumes,
at $M=0.1,0.01,0.001$. All five kernels receive the same cell means.
Constant and parity use no limiter or positivity contraction.
The wall and Farfield variants use their existing closures.
The decomposition distinguishes interior, axis strip, cylinder,
end walls, open ends, geometric pressure source and corner sets.
Mass is scaled by $M$, momentum by $M^2$, energy by $H_0M$,
and dynamic energy by $M^3$. For example, the closed MMS at
$M=0.001$ has the following volume-weighted axial RMS.

| Flux | Constant interior-face term, interior cells | Parity interior-face term, interior cells | Parity end-wall term, end-wall cells |
|---|---:|---:|---:|
| Rusanov | 484.3 | 80.34 | 210.53 |
| HLLC | 171.1 | 40.26 | 210.53 |
| HLLE | 484.2 | 80.34 | 210.53 |
| SLAU2 | 0.2552 | 0.02967 | 210.53 |
| AUSM+-up, $M_{\rm ref}=M$ | 0.3409 | 0.06306 | 210.53 |
| AUSM+-up, $M_{\rm ref}=0.1$ | 31.41 | 7.374 | 210.53 |

With scaled reference, the AUSM+-up parity interior axial RMS was
0.08156, 0.06490 and 0.06306 on the three Mach levels. At $M=0.001$
the radial geometrical term in the axis strip was 0.003135 for all
parity kernels. The axial end-wall term and the Farfield open-end
term for parity, 210.53 and 105.27 respectively, are independent of
the flux selection. Those terms dwarf the scaled AUSM+-up and SLAU2
interior axial errors. The global norm contains cross terms and a
smaller total can coexist with a larger interior contribution. In the
shear benchmark, the AUSM+-up parity interior axial RMS is
$4.07\,10^{-4}$ versus $1.48\,10^{-6}$ for SLAU2 at the same Mach.
The absolute deviations before scaling by $M^2$ are
$4.07\,10^{-10}$ and $1.48\,10^{-12}$. Exact cancellation at a local
pair does not establish exact equilibrium of projected, reconstructed
and thermodynamically evaluated cell data. These frozen diagnostics
establish neither temporal stability nor spatial convergence order.

## First transient controls

The matched suite uses QUAD $64\times2$, global CFL 0.2, and the
existing prescribed time cap and boundaries. B uses Constant with
SSP-RK2. D uses AxisParity, Nishikawa R3, Vertex bounds, conservative
positivity contraction and SSP-RK2. The Sod, contact and symmetric
double-rarefaction fixtures end at $t=0.05$. The $10^5$ pressure
ratio fixture ends at $t=0.004$. The comparison uses the archived
Clawpack Riemann reference projected on the same cells. The reported
primitive errors use the observables of those projected conservative
means. [Discontinuity verification and reference](EulerDiscontinuityQualification.md)

| Flux | Sod D, density $L_1$ | Sod D, axial speed $L_1$ | Sod D, pressure $L_1$ | Sod D, energy $L_1$ | Contact D, density $L_1$ |
|---|---:|---:|---:|---:|---:|
| Rusanov | 0.008304 | 0.01667 | 0.007933 | 0.01881 | 0.008633 |
| HLLC | 0.007441 | 0.01288 | 0.006741 | 0.01619 | 0.003751 |
| HLLE | 0.006877 | 0.01163 | 0.005956 | 0.01465 | 0.007810 |
| SLAU2 | 0.006988 | 0.01005 | 0.005232 | 0.01336 | 0.003756 |
| AUSM+-up | 0.008595 | 0.01523 | 0.007611 | 0.01828 | 0.003815 |

On Sod, AUSM+-up produced final radial-velocity maxima
$9.04\,10^{-18}$ (B) and $1.65\,10^{-17}$ (D), below the
historical QUAD threshold $10^{-13}$. No rejections or positivity
corrections were needed in either configuration. The D shock core
width was 1.125 cells for AUSM+-up and 1.042 for SLAU2 by the
archived diagnostic. The D shock pressure overshoot was 0.01838 for AUSM+-up
versus 0.01032 for SLAU2.
On the isolated moving contact, B gave a 1.722-cell contact core
with both kernels. D gave 1.250 and 1.249 cells respectively.
The sharper contact had measurable oscillations, including a
density overshoot around 0.00437 with AUSM+-up. The contact D
density and pressure minima over accepted fields were 0.1212
and 0.9958.

The AUSM+-up Constant double rarefaction reached the target
without rejection. Its minimum density and pressure were
0.002601 and 0.001040, compared with SLAU2's 0.02244 and
0.01158. Its final axial-speed $L_1$ was 0.2468, compared
with 0.1260 for SLAU2. In D the strict AUSM+-up run exhausted
1,200 rejections at $t=0.0473707$ with 1,498 accepted steps.
The terminal diagnostic was the SSP-RK2 second-stage CFL bound.
The first accepted step following a retry occurred at $t=0.03305$.
The last accepted step had positive minima and active corrections
in 8 cell-stages, with 28 flux and 16 source points and minimum
contraction about 0.475. Dividing the common cap by two or four
still failed near $t=0.04752$ or $0.04763$. The recorded
failure identifies the time-step restriction that was violated.
It does not establish the underlying nonlinear mechanism.
Strict HLLC failed both double-rarefaction courses at the first
assembly with a nonpositive model star pressure. Rusanov, HLLE
and SLAU2 completed both.

At high pressure ratio AUSM+-up B and D completed with three
rejections each and no contraction. The pressure minima were
0.01000 and 0.0099991. The final D pressure and energy $L_1$
were 11.98 and 46.97, versus 8.010 and 36.93 for SLAU2.
For all completed AUSM+-up tubes, the largest absolute final
balance across the four components was $7.93\,10^{-14}$ in the
reported units. The largest step defect was in the pressure-ratio
energy balance at $4.64\,10^{-13}$. No conservation conclusion
is drawn for the aborted trajectory after its last accepted step.

The targeted hybrid Sod D control at $40\times4$ reached the
same time for all five methods with no rejections. Its final
radial-velocity maximum was 0.02465 with AUSM+-up and
0.0141–0.0182 across the historical fluxes. The mixed topology
carries transverse error in this test, so the successful QUAD
radial-invariance result does not transfer to hybrid.

## Costs

The paired local measurement used six archived state pairs,
GCC Release, and task-local affinity to P-core logical CPU 4.
Four alternating baseline/current runs used seven samples of 16,000
calls per fixture and method. The qualified paths made no allocations
through the instrumented C++ `operator new`. Median AUSM+-up call
time ranged from 208 to 224 ns. The range for two EOS evaluations
alone was 94–95 ns. The rest includes the normal projections,
enthalpies, critical sound speeds, splitting, corrections and checked
flux conversion. The split cost was not instrumented separately.
AUSM+-up took about 17% longer than SLAU2 on the $10^{-3}$
pair (224 versus 191 ns), was comparable to HLLE there, and was
slower than the HLLE and HLLC supersonic short paths. Current
versus baseline historical bound-call medians differed between
$-0.6\%$ and $+1.3\%$. Rebinding and calling on every evaluation
in the setup control differed by $+1.0\%$ to $+1.9\%$ for the
historical kernels. Those comparisons combine wrapper work, code
placement and measurement variation. In actual use the operator
prepares the context once and makes one indirect call per face point.

For matched Sod D, AUSM+-up and SLAU2 took about 0.191 and
0.192 s inside the solve, and about 0.179 and 0.180 s in
spatial assembly. These are short-run timings, which include work
unrelated to the flux kernel. They establish no production
speedup.

## Reproduction, validation and preservation

Use the pinned quality environment with
`BUILD_TESTING=ON` and `BUILD_VERIFICATION=ON`. For an isolated
Release directory in `$build` and a new ignored evidence directory
in `$proof`, representative commands are

```sh
ctest --test-dir "$build" -R '^(euler_flux|euler_ausm_plus_up_reference|axisymmetric_euler_spatial)$'
python3 -B verification/compressible/verify_euler_ausm_plus_up.py \
    "$build/cfd_euler_all_mach_flux_probe" "$proof/local"
"$build/cfd_axisymmetric_euler_all_mach" mms .001 12 .001
"$build/cfd_euler_low_mach_boundaries" farfield .001 12 quad .001
"$build/cfd_axisymmetric_euler_discontinuities" sod D 64 2 quad 1 \
    --flux ausm-plus-up --ausm-reference-mach 1 --snapshots matched
"$build/cfd_axisymmetric_euler_mms" annulus 8 quad 8 4 ssprk2 \
    --flux ausm-plus-up --ausm-reference-mach 1
```

The two optional diffusion switches are `--ausm-kp` and
`--ausm-ku`. Invalid or missing reference Mach and parameters
attached to another flux are diagnosed before evolution.

The evidence directory
`output/verification/euler-ausm-plus-up.j4uEjOxV/` contains
the commands and guarded timing ledger, raw and reduced CSV,
the oracle and sanitizer runs, the paired baseline cost data,
the failure logs and SHA-256 inventories. GCC 15.2.0 Release
passed 77 distinct tests across the broad run, isolated CAD
timeout retry, and newly registered oracle. The expensive
`rpa_nozzle_integration` was excluded. The standalone
`rpa_nozzle` is a mesh/CAD test and passed in 16.84 s on
retry. Clang 23.1.7 ASan/UBSan passed six targeted CTest suites
and the Decimal oracle. Full clang-format 23.1.7, repository
Python syntax, and the blocking policy on 18 clang-tidy units
passed. The advisory policy was retained. The final analysis
followed an initial run that flagged unchecked optional access
and object padding, resolved by locally guarded selection and
the by-value callable context. The initial validation run and
all retries are counted in their ledgers. The cumulative guarded
elapsed time was 84.60 s for executable validations and experiments
and 111.03 s for static analysis, within the separate 120 s limits.

GCC Release on the current tree reproduced all numerical records
of a matched Sod D run for each of the four historical kernels
against the `0701afb` executable, ignoring timing fields.
The SHA-256 manifests from the historical flux and architecture
studies were checked separately. The before/after inventories
record content hashes and modes for maintained and protected files. No F4, spatial refinement,
stationary qualification, external tool update, commit or push
was performed for this study.

## Decision

**C. Resolve the reconstructed double-rarefaction limitation
before advancing to stationary qualification.** The point kernel,
published formulas and parameter binding pass the local verification.
The strong-expansion result exposes a precise limit of the current
transient combination, even with tighter caps. Low-Mach results also
show a substantial dependence on the reference Mach and do not
establish an accuracy advantage over SLAU2. Distinguishing
reconstructed face speeds, positivity contractions and stage CFL
in the failing trajectory is the next scientific question.
The typed context supports multiple coexisting parameter sets
without adding choices to the historical inner loops.
