# Qualification of axial end-wall reconstruction

The reference is commit `7cabe05` and the uncommitted first experiment.
The study compares the historical parity fit, the original pointwise soft
fit, a surface-mean fit (A), and a mean–variance fit (B). All four use the
same Euler operator, geometric source, quadrature and SlipWall closure.
The application retains its historical selection.
[First experiment](EulerBoundaryCompatibleReconstruction.md)

## Why the first soft fit breaks axial invariance

Write the axial momentum polynomial as

\[
m_x=\mu+a\xi+b\eta,\qquad
\xi=x-\bar x,\qquad \eta=(r^2-\overline{r^2})/s,\qquad
s=2\sqrt{\overline{r^2}}.
\]

The bars are volume means for $dV=2\pi r\,dx\,dr$. On a product
cell, the normalized volume measure in $r$ equals the normalized
surface measure $dS=2\pi r\,dr$ on its axial face. In particular,
$r^2$ is uniform under either measure between $r_-^2$ and $r_+^2$,
so $\langle\eta\rangle_f=0$. The even WLS matrix $G$ is diagonal
on these face-neighbor stencils because axial rows have only $\xi$
and radial rows have only $\eta$. At either end $G_{xx}=1$ with a
single normalized axial row. $G_{rr}$ is one or two according to the
ring. For radially constant input the historical slope is $(a,0)$.

At the wall, $\xi=d=x_w-\bar x$ is constant. The original soft
normal matrix $W$ from the wall rows has entries

\[
W_{xx}=\sum_q f_q\frac{d^2}{d^2+\eta_q^2},\qquad
W_{xr}=\sum_q f_q\frac{d\eta_q}{d^2+\eta_q^2},\qquad
W_{rr}=\sum_q f_q\frac{\eta_q^2}{d^2+\eta_q^2},
\]

where $f_q$ are normalized revolved Gauss weights. Two-point Gauss
integrates the first surface moment here since the integrand in $r$
has degree three. Its cancellation $\sum f_q\eta_q=0$ need not hold
with the extra row-length denominator. Both the radial basis scale
and the relative Gauss weights depend on the ring. On the aligned
32 by 4 frozen control, $W_{xx}$ falls from 0.2791 to 0.04709 from
inner to outer ring and $|W_{xr}|$ falls from 0.3352 to 0.03302.

If $g=(a,0)$ and the wall system is invertible, the correction is
$-(\mu/d+a)(G+W)^{-1}W e_x$. A zero radial correction for all
$\mu,a$ requires $G_{xx}W_{xr}-G_{xr}W_{xx}=0$. A second condition
is a ring-independent axial gain $e_x^T(G+W)^{-1}W e_x$ for the
same axial spacing and axial data. For diagonal $G$ and $W$ this
gain is $W_{xx}/(G_{xx}+W_{xx})$. A zero radial slope alone therefore
leaves a separate mechanism for radial variations. If both conditions
hold and the historical radial-data reconstruction and quadratures
preserve the product geometry, the reconstructed values agree across
rings. Interior radial flux and the radial wall pressure then cancel
the pressure source in the radial momentum rate. This construction
uses the native source quadrature and the established axis treatment.
[AxisParity basis](AxisymmetricEulerAxisParity.md)
· [Fit preparation](../verification/compressible/support/EulerAxialWallFit.hpp)

## Candidate weights and independent checks

Variant A normalizes the one row $(d,\langle\eta\rangle_f)$ after
integration. On a product grid it gives $W_{xx}=1$ and the same
axial adjustment as the reflected home-cell equation. Variant B
uses the wall objective

\[
\frac{\langle m_x\rangle_f^2+\operatorname{Var}_f(m_x)}{L^2},\qquad
L^2=d^2+\frac{(r_+-r_-)^2}{12}.
\]

The normalization uses axial distance and the second central moment
of the planar tangential segment. It is fixed from the geometry and
shared by both terms. The **objective** uses revolved moments, with
$\operatorname{Var}_f(\eta)=(r_+^2-r_-^2)^2/(12s^2)$ evaluated
analytically. Standard two-point Gauss is insufficient for this
variance. The mean row is $(d,\langle\eta\rangle_f)/L$ with target
$-\mu/L$. The variance row is $(0,\sqrt{\operatorname{Var}_f(\eta)})/L$
with zero target. On a product grid $W_{xr}=0$ and
$W_{xx}=d^2/L^2$. The gain stays constant when the ratio of wall
width to axial separation and the historical $G_{xx}$ are constant
across rings. Each objective uses mesh-only weights shared by all
Mach numbers and fluxes.

Only $(a,b)$ changes. Each basis function has zero volume mean,
so the adjustment preserves all four means and leaves the odd radial
momentum and its axis trace intact. Independent integration recovered
compatible polynomials about both ends on QUAD, TRI and hybrid
within $2\times10^{-13}$ on unit-scale data. The local tests checked
pointwise admissibility in the assembled operator and a closed uniform
rest residual below $4.6\times10^{-16}$ in test units. The augmented
system rejects reciprocal condition numbers at or below $10^{-8}$.
The smallest measured B value across the archived frozen and
invariance checks was about 0.358.

On the aligned 32 by 4 frozen fixture with axial momentum amplitude
$A=10^{-4}$, pressure primarily varies in $x$ and $m_r=0$.
The following maxima use volume-normalized rates.

| Fit | Absolute radial coefficient of $m_x$ | Axial coefficient range across rings | Cross-ring mass rate range | Absolute radial rate |
| --- | ---: | ---: | ---: | ---: |
| Historical | 0 | 0 | $2.17\times10^{-19}$ | $5.12\times10^{-16}$ |
| Original soft | $2.05\times10^{-3}$ | $1.69\times10^{-3}$ | $4.21\times10^{-4}$ | $3.68\times10^{-8}$ |
| A | 0 | 0 | $7.89\times10^{-31}$ | $5.12\times10^{-16}$ |
| B | 0 | $8.67\times10^{-19}$ | $4.34\times10^{-19}$ | $5.12\times10^{-16}$ |

For the original soft fit, the largest changes versus historical in
interior radial rate, boundary radial rate and radial source rate are
$2.87\times10^{-9}$, $4.60\times10^{-9}$ and $3.97\times10^{-8}$.
These are maxima of separate signed groups and cannot be summed as
scalars. Their B counterparts are nonzero and cancel pointwise in the
net rate to rounding. Unequal axial traces also change the mass update.
Across amplitudes $10^{-6}$ to $10^{-2}$ the original soft radial rate
scales quadratically near rest, consistent with the effect of axial
kinetic energy on pressure. Its cross-ring mass rate spread varies
approximately linearly and supplies an additional route for perturbations
to propagate after the first time stage.

An aligned grid with unequal ring widths gives B zero radial coefficient
but an axial coefficient spread of $3.65\times10^{-3}$ and absolute
radial rate $6.13\times10^{-9}$ at $A=10^{-4}$. It fails the second
invariance condition. TRI and hybrid have no corresponding product-grid
guarantee. Their corner tests assess perturbation growth directly.

## Acoustic checks

The previous tolerances were fixed before this comparison. The standing
and alternating tests use SLAU2, $A=10^{-6}$ and $t=0.5$ on aligned 32
by 2 and 64 by 2 tubes with 512 and 1024 SSP-RK2 steps. The reflected
pulse uses the same step sizes to $t=0.5625$ with an interior probe and
its exact linear two-way delay. The pulse gain is the square root of the
ratio of reflected and incident time-integrated characteristic amplitudes
squared. The peak amplitude ratio is archived separately. Error and mode
RMS are divided by $A$.

| Axial N | Fit | Standing $p$ / $u_x$ RMS | Standing $u_r$ RMS | Alternating $u_x$ / $u_r$ RMS | Pulse gain | Delay error |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 32 | Historical | 7.528e-4 / 4.733e-4 | 2.66e-11 | 0.67658 / 4.89e-11 | 0.92102 | −0.001494 |
| 32 | Original soft | 7.548e-4 / 4.736e-4 | 8.67e-6 | 0.67895 / 1.75e-3 | 0.92151 | −0.002092 |
| 32 | A | 8.247e-4 / 8.535e-4 | 3.00e-11 | 0.75285 / 3.10e-11 | 0.92738 | −0.006339 |
| 32 | B | 7.537e-4 / 4.731e-4 | 4.68e-11 | 0.67759 / 2.58e-11 | 0.92112 | −0.001606 |
| 64 | Historical | 2.061e-4 / 7.953e-5 | 5.18e-11 | 0.78071 / 6.50e-11 | 0.96616 | −0.002392 |
| 64 | Original soft | 2.062e-4 / 7.982e-5 | 3.28e-7 | 0.78099 / 1.96e-4 | 0.96606 | −0.002438 |
| 64 | A | 2.132e-4 / 1.892e-4 | 2.38e-11 | 0.81840 / 6.74e-11 | 0.96521 | −0.003764 |
| 64 | B | 2.061e-4 / 7.964e-5 | 2.66e-11 | 0.78083 / 8.83e-11 | 0.96614 | −0.002400 |

B meets the paired radial gate of $10^{-8}$ and reduces each axial-test
radial RMS by more than 100 times versus the original soft fit. It passes
standing pressure and axial velocity, alternating damping, pulse gain and
the original absolute delay limit of 0.003 at both resolutions. A fails
the standing axial-velocity, alternating-mode and absolute delay gates
at both resolutions. Its delay difference from the historical fit also
exceeds 0.003 at N=32.
The B pulse peak ratios are 0.8262 and 0.9120 versus 0.8258 and 0.9120
historically. In the N=8 corner controls, normalized final radial RMS
for historical, original soft and B are 0.02949, 0.03000, 0.02992 on
TRI and 0.02265, 0.02301, 0.02293 on hybrid, within the prespecified
125% bound. The runs checked admissibility and conservative ledgers.
These tests cover finite windows and selected mesh families.

## Frozen and transient low-Mach checks

The 36 paired frozen assemblies use exact conservative volume means,
analytic sources and exact integrated flux references. Reported boundary
and interior axial defects are RMS of signed grouped rate contributions
normalized by the same acoustic and velocity scales as the first report.
The norms of the groups do not add as scalars. At QUAD N=16 and Mach
0.001 the axial boundary term is common to the three fluxes.

| Fit | Axial boundary | Rusanov total / interior | SLAU2 total / interior | AUSM+-up total / interior |
| --- | ---: | ---: | ---: | ---: |
| Historical | 62.968 | 73.669 / 58.966 | 62.963 / 0.01590 | 62.945 / 0.04432 |
| Original soft | 35.759 | 61.931 / 52.393 | 35.758 / 0.01322 | 35.756 / 0.02129 |
| A | 31.484 | 60.583 / 51.915 | 31.484 / 0.01296 | 31.484 / 0.01872 |
| B | 35.981 | 62.026 / 52.421 | 35.981 / 0.01324 | 35.978 / 0.02144 |

B reduces the wall defect by 42.9%, above the 20% gate and close to
the previous 43.2%. At N=32 and Mach 0.001 the historical, original
soft and B boundary terms are 26.243, 14.966 and 14.996. At N=16 and
Mach 0.01 they are 6.297, 3.576 and 3.598. The measured $1/M$ scaling
at fixed grid persists.
The wall still responds to a finite normal speed through its acoustic
pressure term. In Rusanov an appreciable interior defect remains.
[Five-flux comparison](EulerNumericalFluxComparison.md)
· [Reference fields and scales](../verification/compressible/support/EulerAllMachReference.hpp)

The transient test uses SLAU2 and matched SSP-RK2 sequences to $t=0.125$.
The error RMS uses exact conservative cell means and pressure and velocity
obtained consistently from those means. Pressure is scaled by $M^2$ and
velocity by $M$. The result archives include the original soft trajectory
for each combination.

| QUAD N | Mach | Steps | Pressure historical → B | Axial velocity historical → B | Radial velocity historical → B |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 0.001 | 256 | 2.08533 → 1.73586 | 0.00197917 → 0.00162309 | 0.00172235 → 0.00163108 |
| 16 | 0.001 | 512 | 2.08535 → 1.73587 | 0.00197916 → 0.00162309 | 0.00172235 → 0.00163107 |
| 32 | 0.001 | 512 | 0.37169 → 0.34876 | 0.00061238 → 0.00049760 | 0.00048663 → 0.00047324 |
| 16 | 0.01 | 256 | 0.20927 → 0.17397 | 0.001973 → 0.001621 | 0.001720 → 0.001628 |

At N=16 and Mach 0.001 the change in normalized pressure RMS upon
halving the time step is about $1.5\times10^{-5}$, versus a fit effect
of 0.349. This is a sensitivity of reported scalar norms. A field-level
temporal error bound and an evolved global spatial order remain open.

## First native stationary check

The prototype uses the historical `ForwardEulerLocal` update, with the
same native operator, exact initial cell means, integrated manufactured
forcing and stopping criteria for all fits. The QUAD 8 by 8 case uses
Mach 0.10, SLAU2, conservative contraction and no slope limiter. The
run caps are 6000 accepted iterations and six seconds in each trial.
All tolerances are $2\times10^{-6}$. The control CFL 0.05 was fixed
after the nominal 0.5 result, with all other options held fixed.

| CFL | Fit | Stop and iterations | Solve wall time (s) | Corrected cells summed over assemblies | Final energy max. cell residual | Change in mass / energy |
| ---: | --- | --- | ---: | ---: | ---: | ---: |
| 0.5 | Historical | Stagnation, 4000 | 0.454 | 6307 | $1.68\times10^4$ | −1.87 / −3.95 |
| 0.5 | Original soft | Stagnation, 4000 | 0.452 | 3939 | $1.82\times10^4$ | −1.60 / −3.44 |
| 0.5 | B | Stagnation, 4000 | 0.445 | 4057 | $1.56\times10^4$ | −1.62 / −3.47 |
| 0.05 | Historical | Iteration cap, 6000 | 0.656 | 0 | 9.53 | $-7.41\times10^{-7}$ / $2.73\times10^{-6}$ |
| 0.05 | Original soft | Iteration cap, 6000 | 0.646 | 0 | 5.56 | $-7.17\times10^{-7}$ / $2.25\times10^{-6}$ |
| 0.05 | B | Iteration cap, 6000 | 0.646 | 0 | 5.64 | $-7.26\times10^{-7}$ / $2.26\times10^{-6}$ |

The native residual is unmodified by the update policy and normalized
in the monitor. Each run had zero rejected attempts and used one
assembly per accepted update plus the initial assembly. The net
manufactured source rates were 0 for mass and $-8.47\times10^{-22}$
for energy and the wall transports neither. The instantaneous stationary
mass and energy balance is consequently zero to rounding. An integrated
cell rate $R_i$ contributes $\Delta t_i R_i$ to the inventory increment,
so summation no longer cancels interior exchanges when pseudo-time steps
vary by cell. In particular a conserved physical residual does not enforce
initial mass and energy as invariants of `ForwardEulerLocal`. The low-CFL
control suppresses the drift greatly within its window. All residuals
remain far above the termination criteria. The archive reports endpoint
MMS errors as diagnostics of these trajectories. They cannot compare
converged stationary solutions or establish a speedup.
[Local iteration and raw residual](../src/compressible/solvers/AxisymmetricEulerSteadySolver.cpp)

## Limiters, implementation and extension

The R3/Vertex frozen test at amplitude $10^{-2}$ gives B zero radial
coefficient, zero cross-ring axial coefficient range and a radial rate
of $5.59\times10^{-16}$. R3 changes the fit there and contraction is
inactive. A separate energetic test with means $(1,0.8,0,0.6)$ activates
contraction in eight B cells and preserves the aligned invariant to
rounding, with radial rate $5.87\times10^{-17}$. It leaves a maximum
axial wall speed of 0.505. These cases do not show invariance under
arbitrary limiter decisions. For an exactly zero reconstructed trace,
mean-centered scaling by $\theta$ gives a trace of $(1-\theta)\mu$
when the same mean anchors the scaled polynomial. Retaining a hard
constraint under contraction would require an admissible conservative
reference satisfying the same boundary constraints, whose existence
must be established separately.
[R3 bounds](EulerNishikawaR3Bounds.md)
· [Conservative positivity](EulerConservativePositivity.md)

The alternate rows and their two-by-two maps are prepared once from
the mesh. The update traverses the compact map entries without runtime
factorization, connectivity searches or allocations. Both transient and
stationary verification use the same adjustment ahead of the existing
limiter and contraction. The stationary verification wrapper installs
its owning callback before the initial assembly. The normal application
leaves it empty, and the historical assembly has one empty-hook check
before this step. No production configuration is added.
[Transient pilot](../verification/compressible/EulerLowMachWallDynamics.cpp)
· [Stationary pilot](../verification/compressible/EulerAxialWallSteady.cpp)

Geometry, physical face moments, row construction and rank checks can
also support later boundary fits. No-slip requires velocity constraints
on physical components, with density coupling for a moving wall in
conservative variables. Prescribed temperature adds thermodynamic data.
Prescribed heat flux requires normal physical derivatives and a thermal
constitutive model. Such constraints must be checked together for
compatibility with the conservative means and any parity restriction.
A coefficient in $r^2$ cannot be used directly as a physical radial
gradient. Reconstructed viscous derivatives, axis limits, and possible
independent viscous stencils need separate verification. The cylindrical
and inclined-wall cases require new moment and constraint analysis.
[Numerical architecture](NumericalArchitecture.md)

## Reproduction and decision

Use the pinned quality tools and GCC Release, with `BUILD_TESTING` and
`BUILD_VERIFICATION` enabled. The archive under
`output/verification/euler-wall-qualification.L8csBewE` stores the
prespecified gates, raw CSVs, source snapshot, build and guard commands,
validation ledgers and preservation evidence. Run the study serially.

~~~bash
p=output/verification/euler-wall-qualification.L8csBewE
b="$p/release"
timeout -k .3s 6s "$b/cfd_euler_axial_wall_reconstruction" qualify-local
timeout -k .3s 16s "$b/cfd_euler_low_mach_wall_dynamics" qualify-acoustics
timeout -k .3s 8s "$b/cfd_euler_axial_wall_reconstruction" qualify-frozen
timeout -k .3s 20s "$b/cfd_euler_low_mach_wall_dynamics" qualify-mms
timeout -k .3s 8s "$b/cfd_euler_low_mach_wall_dynamics" qualify-corners
timeout -k .3s 21s "$b/cfd_euler_axial_wall_steady"
timeout -k .3s 21s "$b/cfd_euler_axial_wall_steady" small-cfl
~~~

Seven targeted GCC Release CTests and four Clang ASan/UBSan CTests
passed. The sanitizer stationary control exercised all three fits to
their internal wall limits without sanitizer errors. It serves as a
memory and undefined-behavior check. Pinned repository-wide formatting,
Python checks and blocking clang-tidy on the five affected translation
units passed. The full CTest suite and the transient campaign under
sanitizers were outside this targeted validation. Historical frozen and
wall-law diagnostics matched the first experiment byte for byte.
The before/after manifest compares SHA-256, modes and symlink targets
for private files and historical artifacts; the first experiment's dirty
worktree is separately available with its original bytes and modes.

**Decision A.** Select B for experimental extension and qualification.
It maintains the low-Mach improvement and passes the acoustic and corner
screens while removing the radial artifact on the tested equal-width
product grids. Compare the gain across rings when extending the geometry.
On the tested closed stationary fixture further work is needed to establish
a converged reference with compatible inventories. The mean-only fit
remains a diagnostic control for isolating the effect of axial gain.
