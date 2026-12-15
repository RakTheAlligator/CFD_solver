# Geometric mean–variance reconstruction at impermeable Euler walls

This experiment starts from `7cabe05` and the uncommitted phase-two
reconstruction. It adds a verification-only fit for straight segments in
the meridional mesh. An axial segment revolves into a planar wall, a
positive-radius horizontal segment into a cylinder, and a sloping segment
into a cone or frustum. The production selection, physical SlipWall
pressure, fluxes, axis closure and assembly quadratures are unchanged.
[Phase-two qualification](EulerBoundaryCompatibleReconstructionQualification.md)
· [Numerical architecture](NumericalArchitecture.md)

## Cylinder and parity coordinates

Let $\langle \cdot\rangle_V$ use $dV=2\pi r\,dx\,dr$. Write
$\bar r=\langle r\rangle_V$ and give the four wall-sensitive coefficients
common units of momentum density per length:

\[
\begin{aligned}
 m_x &= \mu_x+h_1 (x-X_e)+h_2(r^2-S_e)/s_e,\\
 m_r &= \frac{r}{\bar r}\bigl[\mu_r+h_3 (x-X_o)+h_4(r^2-S_o)/s_o\bigr].
\end{aligned}
\]

Here $(X_e,S_e)=(\langle x\rangle_V,\langle r^2\rangle_V)$ and
$(X_o,S_o)=(\langle rx\rangle_V,\langle r^3\rangle_V)/\bar r$.
Each $s$ is twice the square root of the corresponding $S$. The odd
historical fit reconstructs $m_r/r$, so $h_3$ and $h_4$ are its two stored
coefficients multiplied by $\bar r$. All four coefficient basis functions
have zero volume mean with their physical prefactors. Changes in $h$
therefore preserve both momentum means; the other two polynomials stay
fixed. For finite coefficients $m_r=0$ at the axis and the even fields
retain zero radial derivative there.

On a cylindrical wall $r=R>0$, $m_n=\pm m_r$ and the odd trace has
factor $R/\bar r$. Its radial basis term is constant along the face,
while its axial term can vary. The surface weight $2\pi R\,ds$ is
uniform along that face. A compatible polynomial such as
$m_r=c\,r(R^2-r^2)$ can have a nonzero cell mean. A constant tangential
$m_x$ is also compatible. The factor and the odd weighted centers are
required to retain the physical radial mean while applying the wall
constraint. The axis has zero revolved area and is excluded from wall
preparation. Radial reflection was not used. Its change to the volume
measure would require reintegration of the reflected means.
[AxisParity basis and physical derivatives](AxisymmetricEulerAxisParity.md)

## Arbitrary normals and multiple faces

At each wall point put $z=(n_x\xi_e,n_x\eta_e,n_r(r/\bar r)\xi_o,
 n_r(r/\bar r)\eta_o)$ and $b=(n_x,n_r r/\bar r)$. Then
$m_n=z^T h+b^T\mu$. The objective combines the historical real-cell fit
with a wall penalty for each incident SlipWall face $f$:

\[
 (h-h_0)^TG(h-h_0) +
 \sum_f \frac{\langle m_n\rangle_f^2+\operatorname{Var}_f(m_n)}{L_f^2},
 \qquad L_f^2=d_f^2+\ell_f^2/12.
\]

$G$ is block diagonal, with the original normalized two-by-two even and
odd WLS matrices. Scaling the odd slope and its real-cell targets by the
same $\bar r$ leaves its normal matrix unchanged. $d_f$ is the signed
perpendicular distance from the volumetric centroid to the wall line and
$\ell_f$ is its meridional length. The tangent RMS scale in $L_f$ uses
planar segment geometry. The objective uses normalized $dS=2\pi r\,ds$
for both mean and variance. Both momentum components use the same
physical length. On a cylinder the factor $R/\bar r$ remains in the
objective. Each face has one term of this form. Subdividing a physical
wall into more faces on the same cell would generally change its total
penalty.

The minimized Hessian divided by two is
$G+\sum_f\langle zz^T\rangle_f/L_f^2$. The right side is
$Gh_0-\sum_f\langle zb^T\rangle_f\mu/L_f^2$. This formulation retains
the mean and covariance through the second moment. Four-point Gauss is
exact for it on straight segments since squaring a degree-three odd trace
and multiplying by $r$ yields degree seven. An independent nine-point
integration of the production polynomial confirmed the first and second
moments within $2.91\times10^{-17}$. Fluxes and pressure sources still
use their original rules. An inclined wall creates cross terms between
the fits. Flipping the normal changes the signs of both rows and leaves
their products invariant. Letting a positive-area face become axial or
cylindrical makes the other momentum block decouple continuously. The
axial block reduces to the phase-two mean–variance objective. This limit
assumes regular geometry and a positive radius scale. Axisymmetry gives
$r$ a distinguished role and supplies no arbitrary rotation invariance.

The four-by-four symmetric positive definite system is checked by its
fixed-size eigenvalues and factored once by Cholesky. A cell with a
nonfinite system, a nonrepresentable map, or reciprocal condition at or
below $10^{-8}$ is rejected explicitly. All incident positive-area
SlipWalls enter the fit. Wall moment matrices are positive semidefinite,
so adding a dependent wall row does not destroy rank of the full-rank
real-cell fit. Even incompatible exact constraints can be penalized.
The code uses no diagonal regularization. The application stores only
one four-by-six linear map per affected cell.
[Preparation and application](../verification/compressible/support/EulerGeometricWallFit.hpp)

The accompanying exact-rank diagnostic samples four points per face.
A cubic trace is fixed by four distinct samples there. For the two
axial–cylindrical QUAD corners, the slope matrix and its augmentation by
the two mean columns both have rank four. Each imposes two independent
equations. Tangential constancy and the normal mean anchors consume all
four slope freedoms. In both skewed QUAD corners with two inclined faces,
the slope matrix has rank four and the augmentation rank six. The unit
mean pair $(1,1)$ gives residual norms 0.01257 and 0.03269 in the
rank diagnostic's unweighted point equations (momentum-density units).
Such means are incompatible with exact impermeability in this
basis on those cells. Redundant point equations on a face are expected.
The soft solve retains every face and the original real-cell data.
[Local and corner checks](../verification/compressible/EulerGeometricWallReconstruction.cpp)

## Frozen checks and geometry scope

Independent volume integration recovered the four means to within
$8\times10^{-17}$ and compatible polynomials within $9\times10^{-16}$.
The tests use the radial cylinder polynomial, an axial affine normal
momentum and the cone-compatible pair $(m_x,m_r)=c(x,r)$ on QUAD, TRI and
hybrid cells. Positive-density and positive-pressure states at the source
and flux points were checked. The axis trace is zero and the largest
uniform-rest integrated residual is $5.04\times10^{-16}$. The minimum
augmented reciprocal condition in the local geometry suite is 0.0374
(skewed TRI and hybrid). This includes TRI next to the axis and stencils
with the existing axis-corner support.
[Axis-corner treatment](AxisymmetricEulerAxisCorner.md)

The geometric and phase-two axial fits agree on the aligned axial
fixture within $1.12\times10^{-16}$ in axial-momentum coefficients,
despite the geometric candidate also fitting the cylinder. The largest
radial rate is $1.07\times10^{-15}$. With unequal ring widths the axial
coefficient differs by 0.232 across rings for the chosen alternating
input while its radial coefficient remains near rounding. The resulting
radial rate is $2.48\times10^{-5}$. This reproduces the phase-two
mechanism in a different-amplitude, differently graded control.

The frozen tests use N=16 conservative volume integration and Mach .001
and .01. The tube uses the historical closed stream function. The cone
uses $\psi=M A(x)r^2(R(x)^2-r^2)$ with $R=x/2$ and
$A=2(x-1)^2(2.4-x)^2$. Thus $(u_x,u_r)=(\partial_r\psi,-\partial_x\psi)/r$
is tangent to the cone, smooth at the axis and zero at axial ends.
The prescribed pressure is $1/\gamma+M^2(x-1)(2.4-x)(1+r^2)$.
Each group compares production flux rates with independently integrated
reference fluxes. The geometric pressure-source error uses independent
meridional pressure integration. The rates are divided by volume before
RMS and the momentum norms are divided by $M^2$. An entry under corner
contains wall faces of cells with two positive-area SlipWalls. The RMS
of each group is computed after its signed accumulation. Group norms
need not sum to the total.

| N=16, M=.001 | Fit | Total axial / radial | Axial-wall axial | Cylindrical-wall radial | Inclined-wall axial / radial | Corner axial / radial |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Tube, SLAU2 | Historical | 62.963 / 58.659 | 62.640 | 58.071 | — | 6.418 / 8.311 |
| Tube, SLAU2 | Axial | 35.981 / 58.659 | 35.794 | 58.071 | — | 3.667 / 8.311 |
| Tube, SLAU2 | Geometric | 35.981 / 32.718 | 35.794 | 32.389 | — | 3.667 / 4.636 |
| Cone, SLAU2 | Historical | 80.270 / 0.346 | 68.023 | — | 0.153 / 0.305 | 42.616 / 0.155 |
| Cone, SLAU2 | Axial | 42.495 / 0.400 | 36.562 | — | 0.153 / 0.305 | 21.646 / 0.253 |
| Cone, SLAU2 | Geometric | 42.123 / 0.367 | 36.562 | — | 0.174 / 0.348 | 20.908 / 0.104 |

Including the axial contributions on the corner cells, the tube axial
wall defect is 62.9675 → 35.9815, a 42.9% reduction. The cylindrical
radial wall term decreases by 44.2%. With Rusanov the tube global radial
RMS is 75.486 → 66.185 and the interior part is 65.795 → 60.974. With
SLAU2 those interior entries are 0.01030 → 0.00837, so the wall term is
far more dominant. The tube radial pressure-source component changes from
$1.79\times10^{-4}$ to $1.73\times10^{-4}$. It is a different term from
the large radial wall traction. The cylindrical wall reduction persists
at Mach .01, where global radial RMS is 5.863 → 3.271. The Mach .001 results
are about ten times larger. The established weak-Mach amplification remains.

In the cone the fitted noncorner inclined-wall radial contribution
increases from 0.305 to 0.348 at Mach .001. The corner contribution drops,
and the global radial term still slightly exceeds historical (0.367
versus 0.346). Rusanov gives 104.06 versus 104.49 in that global component.
These changes demonstrate that a lower total axial error cannot establish
better behavior at inclined walls. The archive retains all face groups,
RMS normal and tangential trace errors and both fluxes.
[Low-Mach wall response](EulerSlau2LowMachBoundaries.md)
· [Historical five-flux comparison](EulerNumericalFluxComparison.md)

## Acoustics and dissipation

The axial standing and alternating controls use 32 by 2 elements and the
phase-two time sequence (512 SSP-RK2 steps to 0.5). The cylinder uses a
3 by 24 grid and the same sequence. Its independent linear standing wave
is $p'=A J_0(kr)\cos(kt)$, $u_r=A J_1(kr)\sin(kt)$ with
$k=3.8317059702$, the first positive zero of $J_1$, $u_x=0$ and
reference sound speed and density both one. The radial alternating
control starts from alternating ring means of order $A$ multiplied by a
radial envelope vanishing at the two ends of the radial interval.

For the cone, an outgoing spherical potential $\phi=F(s-t)/s$ uses
$s=\sqrt{x^2+r^2}$. The compact bump $F(y)=w[1-((y-1.65)/w)^2]^4$
inside its support has $w=0.18$ and vanishes outside. Pressure follows
$-\partial_t\phi$ and velocity $\nabla\phi$, with scaling $A=10^{-6}$.
Velocity is tangent to the inclined wall. The signal cannot reach either
axial cap during the test ($t\le0.12$). Both standing and pulse references
are linearized about uniform rest. Nonlinear reference error is higher
order in amplitude. Exact conservative means of those profiles are
integrated independently at the comparison times. The cone comparison
uses 128 matched steps on 20 by 10 and a follow-up of 256 on 40 by 20.

Final RMS errors below are divided by $A$. Velocity components project
onto the relevant wall-normal and tangential directions. Gain $g$ and
delay $\delta t$ fit the linearized template $g(q-\delta t\,\partial_t q)$
in the volume-weighted pressure–velocity norm. They describe the whole
acoustic field; the cone test contains no reflected pulse at a cap.

| Control | Fit | Pressure / normal / tangent RMS | Gain | Delay |
| --- | --- | ---: | ---: | ---: |
| Axial 32×2 | Historical | 7.528e-4 / 4.733e-4 / 6.79e-11 | 0.999742 | −0.0003341 |
| Axial 32×2 | Axial / Geometric | 7.537e-4 / 4.731e-4 / 3.79e-11–4.31e-11 | 0.999743 | −0.0003346 |
| Cylinder 3×24 | Historical / Axial | 5.659e-4 / 1.213e-3 / 5.47e-11–6.17e-11 | 1.000718 | +0.00004585 |
| Cylinder 3×24 | Geometric | 5.439e-4 / 1.207e-3 / 5.33e-11 | 1.000714 | +0.00004327 |
| Cone 20×10 | Historical | 0.11790 / 0.03808 / 0.14823 | 0.69404 | +0.005855 |
| Cone 20×10 | Geometric | 0.11798 / 0.03846 / 0.14849 | 0.69356 | +0.005879 |
| Cone 40×20 | Historical | 0.04605 / 0.00810 / 0.04147 | 0.92229 | −0.003117 |
| Cone 40×20 | Geometric | 0.04604 / 0.00828 / 0.04143 | 0.92223 | −0.003095 |

Final alternating normal RMS is 0.67658 → 0.67759 axially and
0.61922 → 0.62243 radially, within the historical 0.02 allowance.
The cylindrical and axial controls meet the standing, amplitude and delay
screens. The cone is close to the same-grid historical solution, and
both resolutions exceed the absolute delay threshold of 0.003 for all
three fits. The finer result and the changing sign illustrate the
sensitivity of the pulse observables. They do not establish spatial
order or isolate a wall contribution to the phase error. The previously
archived axial reflection and TRI/hybrid corner trajectories still
qualify the phase-two axial variant. The geometric study checked TRI,
hybrid and skewed corners locally, without a new evolved corner campaign.

## Closed stationary inventories

The experiment uses the phase-two QUAD N=8 closed MMS at Mach 0.10,
SLAU2, conservative contraction and the same initial and manufactured
cell means. The independent integrated initial and target inventories
$(M,P_x,P_r,E)$ are approximately $(3.14159265,0,0,5.63111118)$.
The integrated manufactured source is $(0,0,0.006981317,-8.47\times10^{-22})$.
The impermeable wall's mass and energy fluxes are zero. Its axial and
radial momentum fluxes are physical wall tractions. The radial momentum
ledger additionally contains the geometric pressure source. In the first
historical assembly the wall rates in $(P_x,P_r)$ are
$(6.31\times10^{-7},4.5088722)$ and the geometric radial source is
4.5019709. Combined with the manufactured source these yield the observed
raw momentum rates $(-6.31\times10^{-7},8.00\times10^{-5})$.

For integrated accepted-state residual $R_i$ the ordinary local update
is $U_i^+=U_i+\tau_i R_i/V_i$, with the actual accepted effective
pseudo-step $\tau_i$ exposed by the solver. Summation gives
$\sum_i\tau_i R_i$. A common step gives $\tau\sum_i R_i$. The
experiment uses the minimum proposed cell step at the same fixed CFL
as the common step, assembles the same operator and compares the same
number of accepted updates. These paths differ in their trajectories and
pseudo-time scales. The per-step ledger isolates the effect without
requiring the paths to stay identical after the first step.

Over all 144 steps, the largest raw mass or energy rate was
$4.45\times10^{-17}$. The largest difference between predicted and observed
inventory increments across all four components was $6.70\times10^{-17}$.
In the first historical step at CFL 0.5 the local steps span [0.01486,
0.01556]. The weighted mass and energy increments are $4.03\times10^{-8}$
and $1.03\times10^{-7}$, reproduced in the observed update. Effective
pseudo-time weighting breaks cancellation even though the raw operator is
conservative. Each common-step trajectory retains its mass and energy to
within $1.89\times10^{-16}$ over 12 updates. None of the comparisons
rejected a step.

| CFL | Fit | Local mass / energy drift over 12 steps |
| ---: | --- | ---: |
| 0.5 | Historical | −2.98e-8 / −1.04e-7 |
| 0.5 | Axial | −1.73e-7 / −4.05e-7 |
| 0.5 | Geometric | −9.08e-8 / −1.94e-7 |
| 0.05 | Historical | +4.05e-8 / +1.04e-7 |
| 0.05 | Axial | +3.78e-8 / +9.78e-8 |
| 0.05 | Geometric | +3.70e-8 / +9.59e-8 |

The initialized and manufactured inventories agree, and the manufactured
mass and energy sources are compatible with the closed-domain target.
The momentum components may change under wall forces and sources even
with a common step. These observations identify the mechanism behind
inventory drift in a short reproducible window. They do not prove that
it is the sole cause of the historical stagnation, explain every late
trajectory, or supply a closed steady-state solver. The local and global
control methods had matching first states and used unchanged production
residuals. A future study of closed-domain steady methods should evaluate
the drift and the residual independently.
[Inventory pilot](../verification/compressible/EulerWallInventory.cpp)
· [Native accepted-step implementation](../src/compressible/solvers/AxisymmetricEulerSteadySolver.cpp)

## Limiting, costs and later viscous work

R3 with Vertex bounds retained the tested aligned invariant. On the
limited tube and cone frozen slices the contraction was inactive.
The forced contraction of a high kinetic-energy tube state repaired 16
cells, preserving the four means and zero axis trace. Its maximum wall
normal momentum changed from 0.457 before contraction to 0.673 afterward.
Thermodynamic repair can increase a soft wall defect. For a trace that
was exactly zero, scaling slope terms by $\theta$ produces
$(1-\theta)m_{n,\mathrm{anchor}}$ if the reference has only the mean
anchors. More general parity references replace that expression by their
own wall trace times $1-\theta$. Coupled admissibility and exact wall
compatibility therefore need an independently feasible reference.
[Euler positivity and parity reference](EulerConservativePositivity.md)

Five rotating Release repeats of 101 operations on a pinned P-core (CPU
4) use the same 32 by 32 cone, SLAU2 and native traced assembly. Median
setup/apply/assembly times in µs were 0.017/0.023/1744.39 historical,
167.54/0.148/1732.20 axial and 106.42/0.387/1744.40 geometric. Base
reconstruction takes about 27.8 µs per pass. The measured assembly spread
over the repeats overlaps. The geometric map entry is 208 bytes. Vector
capacity consumes 26,624 bytes for 94 wall cells including two corners
(283 bytes per active wall cell with this capacity). The former axial
maps take 3,584 bytes for 64 cells. The cost harness counted 16 calls
to the C++ allocation operators for geometric setup and zero during the
measured warm apply and assembly loops. The oracle counts normal and
aligned C++ `new` calls. It does not instrument arbitrary `malloc` calls.
Fixed-size factorizations run only during preparation. The comparison
includes tracing and measures neither application end-to-end performance
nor a speedup.

For future viscous work, face moments, scaled row construction, local
rank checks and the separate resolution step are reusable. Stationary
no-slip adds a tangential velocity constraint. A wall moving with known
velocity $u_w$ calls for the relative constraint $m-\rho u_w$ and a
consistent physical closure. Prescribed temperature couples density,
energy and velocity through the EOS. Prescribed heat flux requires
physical normal derivatives and conductivity; an adiabatic condition is
the zero-flux case. The even basis converts an $r^2$ coefficient into a
physical radial derivative via $2r/s_e$. The odd derivative uses the
product rule for its $r$ factor. Limiter-scaled convective coefficients
are not established viscous gradients. Viscous stencils, wall physics
and the regular limits of viscous stresses at the axis require separate
verification.

## Reproduction and decision

Use the pinned CMake and GCC Release with `BUILD_TESTING` and
`BUILD_VERIFICATION` enabled. The local archive contains raw CSVs,
commands, the protocol, a source tree and SHA-256 evidence. The
monotonic validation and clang-tidy ledgers have separate 120-second
limits. Run these invocations serially.

~~~bash
p=output/verification/euler-wall-generalization.EBuXEVOQ
b="$p/release"
timeout -k .3s 8s "$b/cfd_euler_geometric_wall_reconstruction"
timeout -k .3s 14s "$b/cfd_euler_geometric_wall_dynamics" frozen
timeout -k .3s 25s "$b/cfd_euler_geometric_wall_dynamics" acoustics
timeout -k .3s 22s "$b/cfd_euler_geometric_wall_dynamics" cone-fine
timeout -k .3s 9s "$b/cfd_euler_geometric_wall_dynamics" interactions
timeout -k .3s 10s "$b/cfd_euler_wall_inventory"
~~~

Nine scoped Release CTests and six Clang ASan/UBSan CTests passed,
with the complete frozen and limiter-interaction selectors also checked
under sanitizers. The exhaustive C++ formatting check, Python syntax
checks and the blocking clang-tidy policy for the five affected
translation units passed. The full CTest suite, sanitizer transients and
GitHub Actions on these changes remain outside this qualification.
The two earlier study manifests and the exact local phase-two file bytes
are checked separately from the changed experimental code.

**Decision B.** The geometrical formulation is qualified within the
original axial scope and the tested aligned positive-radius cylinders on
QUAD. Local conservation, parity, rank and uniform-rest tests extend to
the studied TRI, hybrid and skewed corners. The cone comparison remains
experimental because the absolute acoustic delay gate is unmet and the
inclined-wall frozen defect did not consistently improve. This decision
is independent of the unresolved convergence of the closed steady case.
