# Low-Mach boundary qualification of axisymmetric Euler

The interior SLAU2 kernel and all production boundary closures retain the
validated bytes from the first study. The investigation starts from
`f7b6f2b` plus that locally validated SLAU2 state. The earlier point
oracle and the 14 discontinuity trajectories remain applicable.
[First SLAU2 qualification](EulerSlau2.md)

## 1. Analytical controls and reference integration

The unit tube uses $a_0=\rho_0=L_0=1$, $p_0=1/\gamma$, $\gamma=1.4$ and
$U_0=M$. Let $s=r^2$ and $A(x)=8x^2(1-x)^2$. The closed manufactured flow is
defined by

$$
\Psi=M A(x)r^2(1-s)^2,\qquad
u_x=2M A(x)(1-s)(1-3s),\qquad u_r=-M A'(x)r(1-s)^2.
$$

Density is one and pressure is $p_0+M^2 x(1-x)(1+s)$. The identities
$ru_x=\partial_r\Psi$ and $ru_r=-\partial_x\Psi$ give zero axisymmetric
divergence. The polynomial limit at the axis is $u_x=2MA(x)$, $u_r=0$.
Even variables are regular in $r^2$ and radial momentum is odd. The
cylinder and both axial ends have zero exact normal velocity. The
closed reference therefore uses SlipWall on three groups. The axis has
zero revolved area.

The Farfield control changes the two axial groups to a prescribed
$(\rho,u_x,u_r,p)=(1,0,0,p_0)$ and uses the same analytical field and
source. The characteristic control adds $0.6M$ to $u_x$ through the
streamfunction term $0.3M r^2$. Both exact end states have
$(\rho,u_x,u_r,p)=(1,0.6M,0,p_0)$. At the inlet the direction is $+x$,
$T_0=T[1+(\gamma-1)(0.6M)^2/2]$ and
$P_0=p_0(T_0/T)^{\gamma/(\gamma-1)}$. At the outlet the prescribed
static pressure is $p_0$. These states are compatible subsonic
inflow and outflow in the outward-normal convention. The cylinder
remains impermeable in each control. At all sampled open faces,
feeding the analytical trace to the historical closure reproduces
its physical flux within $2\,10^{-13}$ per component.
[Boundary contracts](CompressibleBoundaryConditions.md) · [Farfield sampling and wave speeds](AxisymmetricEulerFarfield.md)

The unforced shear control is $u_x=M(1+r^2)/2$, $u_r=0$ with constant
density and pressure. Axial extrapolation is exact for this
$x$-independent field. It supplies a transmissive boundary control
with the same radial pressure balance. The other three fields
are stationary **forced** MMS. Their continuous extra source is

$$
S=\left(0,\ \mathbf u\cdot\nabla u_x+p_x,
\mathbf u\cdot\nabla u_r+p_r,
\mathbf u\cdot\nabla(E_v+p)\right),
\qquad E_v=\frac p{\gamma-1}+\tfrac12|\mathbf u|^2.
$$

Here the radial geometric pressure source is separate. The state and
extra force are integrated with $dV=2\pi r\,dx\,dr$, the geometric
pressure with $2\pi\,dx\,dr$ and the independently integrated normal
flux with $dS=2\pi r\,ds$. The analytical normal is obtained from the
oriented meridional edge. The reference checks the integrated identity
$G_C+\int_C S\,dV-\sum_f\int_f F_n\,dS=0$. The source is formed from
the continuous derivatives before the discrete assembly is called.

The shared fixture retains the original triangle-fan Duffy integration.
A separate QUAD check uses tensor Gauss integration directly on the
rectangle. The source and state integrands have degree at most 15 in
either coordinate after multiplication by the weight $r$. The
9-point tensor rule therefore supplies the polynomial integrals in
exact arithmetic. Across 27 comparisons, the largest difference
in the projected state components is $1.13\,10^{-16}$, the extra
source difference is $4.24\,10^{-21}$, and the geometric integral
difference is $4.75\,10^{-20}$. Independent centered derivatives
of $\Psi$ and of the primitive fields agree with the analytical
expressions to $1.11\,10^{-15}$. The original shear and MMS pilot
outputs at $N=16$, $M=0.001$ are reproduced byte for byte. The
hybrid cases have the independent face-integral closure check.
[Shared analytical fixture](../verification/compressible/support/EulerAllMachReference.hpp) · [Prior MMS and parity conventions](AxisymmetricEulerAxisParity.md)

## 2. Residual and trace budgets

For an owner-oriented face the local residual contribution is
minus the outward flux on the owner and plus that flux on the
neighbor. Integrated residuals have units kg/s, N, N and W.
For an equation with volume-rate scale $s_k$, assign
$e_{C,k}=R_{C,k}/(V_C s_k)$. In each selected cell set,

$$
L_1=\frac{\sum_C V_C|e_C|}{\sum_C V_C},\qquad
L_2^2=\frac{\sum_C V_C e_C^2}{\sum_C V_C},\qquad L_\infty=\max_C|e_C|.
$$

The scales are $\rho_0 U_0/L_0$, $\rho_0 U_0^2/L_0$ for both momenta,
and $\rho_0 H_0 U_0/L_0$ for total energy with $H_0=a_0^2/(\gamma-1)$.
A secondary diagnostic evaluates $R_E-H_0 R_\rho$ against
$\rho_0 U_0^3/L_0$ to expose dynamic energy transport. Point traces
use $U_0$ for velocity and $\rho_0 U_0^2$ for pressure. Their group
norms use face quadrature weights, which differ from cell norms.

Two decompositions use the same production face and source ledger.

- **By location.** The error is the assembled contribution minus its
  independently integrated continuous value. Locations are the
  interior, the left and right axial walls, the cylindrical wall,
  Farfield, inlet, outlet and extrapolation. Axis flux is zero. The
  geometric source error and rounding of the independent forcing
  appear separately, along with the continuous reference closure.
- **By mechanism.** Evaluating the exact physical flux with the
  production face points and weights isolates face quadrature.
  The interior trace term is the remaining error from the numerical
  flux between reconstructed traces. At an open boundary the
  reconstruction term is the physical flux of the interior
  trace minus the exact point flux. The closure term is the
  historical boundary flux minus that interior physical flux.
  At SlipWall the intermediate flux is the pressure-only normal
  traction formed from the trace pressure. The geometric source
  is also separated into quadrature on the exact pressure and
  the change from exact to reconstructed pressure.
- Both decompositions close in every cell. Reports include all
  cells, interior-only cells, axial or cylindrical boundary
  neighbors, open neighbors, axis-touching cells including
  vertices on hybrid grids, and overlapping corners. Each
  norm uses the volume of its own cell set. Signed sums and
  cross terms are evaluated before applying the norms.

Constant uses the mean directly. The point ledger places the
corresponding analytical face sample at the meridional midpoint
with the production revolved face area. For AxisParity the
replay uses the actual Gauss points and the reconstruction
stencil. It stores the mean, the unmodified fit, the limited
trace, the contracted trace, the analytical point state and
the boundary sample. On the unlimited run the last three
numerical trace columns coincide. The limiter probe uses the
existing dimensionless R3 defaults and Vertex bounds. The
final replay matches the face integral returned by the
production assembler. The cylinder normal satisfies $n_x=0$
and its axial traction is checked to be exactly zero.

### Attribution of the original defect

At $M=10^{-3}$, $N=16$, AxisParity and SLAU2, all-domain
$L_2$ values are as follows.

| Error contribution | Mass | Axial momentum | Radial momentum | Total energy |
|---|---:|---:|---:|---:|
| Total | 0.032052 | 62.9634 | 58.6594 | 0.032052 |
| Interior | 0.032052 | 0.0158982 | 0.0102980 | 0.032052 |
| Both axial walls | 0 | 62.9675 | 0 | 0 |
| Left axial wall | 0 | 44.519 | 0 | 0 |
| Right axial wall | 0 | 44.531 | 0 | 0 |
| Cylindrical wall | 0 | 0 | 58.6624 | 0 |
| Geometric source | 0 | 0 | $1.79\,10^{-4}$ | 0 |
| Extra source rounding | 0 | $5.52\,10^{-17}$ | $1.67\,10^{-17}$ | $8.62\,10^{-24}$ |

The ratio 62.9634/0.0158982 is approximately 3960. It compares
two norms defined over the same volume. It is not a boundary
norm or a ratio of flux integrals. The directly isolated axial
boundary contribution has $L_2^2=3964.9104$. The cross term
$2\langle e_I,e_B\rangle_V=-0.52318$ gives a small cancellation,
which explains why the total is slightly smaller than the
boundary contribution alone. The axial face quadrature norm is
$3.02\,10^{-5}$. The axial traction error from reconstructed
pressure alone is 0.01715. The axial wall response from
$p_\mathrm{wall}-p_\mathrm{trace}$ is 62.97.

On cells touching an axis and an axial wall, the axial norm
is 486.3 while the radial norm is 0.00473. On cells touching
the cylindrical wall, the radial norm is 168.6. Corner
categories overlap the face-neighbor categories. The
axis face itself supplies no part of either wall error.

## 3. SlipWall and the reconstructed normal trace

For compression, let $k=(\gamma+1)/4$. The closed form in
the historical flux gives

$$
p_w-p=\rho u_n[k u_n+\sqrt{a^2+(k u_n)^2}]
     =\rho a u_n+\rho k u_n^2+O(\rho |u_n|^3/a).
$$

For nonvacuum expansion at small negative $u_n$, put
$b=(\gamma-1)/2$. The formula is
$p_w=p(1+b u_n/a)^{\gamma/b}$. Expansion and $\gamma p=\rho a^2$
give the same linear and quadratic terms from the negative
side. The pressure and its first derivative at zero are $p$
and $\rho a$. The local pressure-law check from $u_n=-1$ to $+1$
independently evaluates the two branches. At $u_n=\pm 10^{-3}$
the ratios $(p_w-p)/(\rho a u_n)$ are 0.999400 and 1.000600.
Estimating the quadratic coefficient by subtraction loses
precision at $|u_n|=10^{-8}$.

If the exact trace is tangent and the reconstruction leaves
$u_n/U_0=\epsilon_U$, then the dynamic pressure correction is
$(\rho/\rho_0)(a/a_0)\epsilon_U/M+O(\epsilon_U^2)$. This is a
local acoustic response. Its application to the full spatial
budget is tested by the observed trace and pressure norms.

At $N=16$ and $M=0.001$, the axial-end point-weighted normal
velocity RMS increases from 0.006879 in Constant to 0.011149
with AxisParity, even though the tangential RMS improves from
0.08010 to 0.02132 and the dynamic pressure trace RMS from
0.04607 to 0.003114. The corresponding historical pressure
response RMS is 11.149. On the cylinder, the AxisParity
normal defect is 0.010222 and the pressure response is 10.222.
The worst axial points are face 3 point 0 at $(0,0.04929)$
and face 47 point 1 at $(1,0.04929)$, on the two axis–end
corner cells. Their normalized normal-velocity defects are
$+0.03043$ and $-0.03043$. R3 changes the axial RMS by about
$2\,10^{-9}$ in the displayed run. Contraction leaves these
admissible traces unchanged. This localization points to the
unconstrained one-sided reconstruction of the normal
component. AxisParity enforces the axis regularity that
its basis represents, while these outer-face conditions
would require separate constraints.

## 4. Mach, mesh and open-boundary sensitivity

The closed $N=16$ AxisParity axial $L_2$ totals and isolated
interior terms show the following behavior. The pressure-only
column changes only the wall traction.

| Mach | Rusanov interior | HLLC interior | HLLE interior | SLAU2 interior | SLAU2 historical total | SLAU2 pressure-only total |
|---:|---:|---:|---:|---:|---:|---:|
| 0.3 | 0.203 | 0.101 | 0.201 | 0.01593 | 0.207 | 0.02487 |
| 0.1 | 0.593 | 0.299 | 0.591 | 0.01592 | 0.626 | 0.02486 |
| 0.03 | 1.968 | 0.995 | 1.966 | 0.01590 | 2.095 | 0.02485 |
| 0.01 | 5.898 | 2.985 | 5.897 | 0.01590 | 6.293 | 0.02485 |
| 0.003 | 19.66 | 9.95 | 19.65 | 0.01590 | 20.99 | 0.02485 |
| 0.001 | 58.97 | 29.85 | 58.96 | 0.01590 | 62.96 | 0.02485 |
| 0.0001 | 589.64 | 298.48 | 589.64 | 0.01590 | 629.67 | 0.02485 |

The bounded SLAU2 interior term and the inverse-Mach wall
response apply to this fixed family. The extra $10^{-4}$ check
remains above the measured pressure rounding floor. Thermodynamic
pressure normalization would suppress the apparent increase because
it divides by $p_0$ instead of the dynamic scale.

For closed QUAD at $M=0.001$, the axial-end point RMS
$\epsilon_U$ on $N=8,16,32$ is $(0.02455,0.006879,0.001812)$
for Constant and $(0.03031,0.01115,0.003282)$ for AxisParity.
The two successive effective exponents are 1.84 and 1.92
for Constant and 1.44 and 1.76 for AxisParity. The axial
integrated-flux error divided by volume scales in the
one-cell-thick wall layer. The full-volume $L_2$ scaling
for a layer of width $h$ is consequently compatible with
$h^{q-1/2}/M$, while the face pressure response scales with
$h^q/M$. AxisParity gives axial total norms 120.2, 63.0 and
26.2. The corresponding closed hybrid $N=8$ gives 93.7
with an interior contribution of 0.105. These are frozen
mesh sensitivities. Spatial convergence of evolved solutions
and the joint $h,M$ limit still require qualification.

For quiescent Farfield the exact outside and inside states
match at both ends. The computed interior trace still has
an $O(M)$ normal defect. Linearizing the normal Euler
Riemann solution around equal resting states gives

$$
p_*\simeq \frac{p_i+p_e}{2}+\frac{\rho_0 a_0}2(u_{n,i}-u_{n,e}),
\qquad
u_{n,*}\simeq \frac{u_{n,i}+u_{n,e}}2+
                     \frac{p_i-p_e}{2\rho_0a_0}.
$$

At $M=0.001$, the measured Farfield pressure response
RMS is 5.575 in dynamic units, close to half the wall
response at the same end traces. Its axial residual
contribution has $L_2=31.484$ and mass $L_2=0.031484$.
The bound at the sampled ends is about 1.000030, with
unmodified acoustic speeds. The Farfield axial norm is
0.1053, 0.3150, 3.148 and 31.484 for $M=0.3,0.1,0.01,0.001$.
The cylinder pressure term remains radial. In the hybrid
control the Farfield axial contribution is 46.86 compared
with the closed axial boundary contribution of 93.71 on
the same hybrid geometry.

For the through-flow characteristic variant, the pressure
outlet returns the assigned $p_0$ and its axial momentum
defect is primarily transported momentum. The total-inlet
pressure responds to the outgoing invariant and prescribed
enthalpy. At $M=0.001$, the axial boundary $L_2$ values are
0.02639 at the inlet and 0.05285 at the outlet, and 0.05908
for their sum. The combined value stays close to 0.059 over
the six Mach values. The inlet dynamic sample-pressure
RMS is 0.00661 and the outlet value is zero. The two
end mass norms are each about 0.0445 at $M=0.001$,
and the boundary wave bounds are about 1.00061.
The radial cylinder norm is still 58.66. The through-flow
and quiescent cases use different exact states. This
result establishes the behavior of these compatible open
data, with no uniform claim about characteristic boundaries,
inlet regimes or backflow. In the shear control, axial
extrapolation gives no boundary response relative to the
physical interior trace, and the cylindrical normal
velocity is zero in the frozen runs.

## 5. Experimental wall treatments and evolution

The comparison substitutes only the owner-integrated wall
flux in verification. The physical face quadrature, the
interior operator, accepted field storage, source, and CFL
bound supplied by the historical operator are shared.

| Variant | Wall operation | Interpretation |
|---|---|---|
| A | Historical normal Riemann pressure from the reconstructed conservative trace | Acoustic response acts on the reconstructed normal error. |
| B | Preserve $\rho,p,u_t$ and set $u_n=0$. Build the compatible thermodynamic state with $E_v'=p/(\gamma-1)+\rho u_t^2/2$ and use the historical wall flux. | The contraction is a trace operation. It leaves the cell polynomial and mean in place. |
| C | Return $(0,p_\mathrm{trace}n_x,p_\mathrm{trace}n_r,0)$. | Direct traction has the same wall flux as B up to arithmetic on the aligned faces. It removes the linear acoustic enforcement from the flux. |
| F | Use A with the exact analytic tangent trace | Frozen diagnostic separating the wall trace error. |

B and C keep mass and energy wall fluxes exactly zero. Their
momentum flux is parallel to the normal. B verifies the EOS
after projection while preserving pressure and the tangential
component. The uniform tangent tube preserves its field with
either traction, including the radial geometric pressure
balance. All replacements use the original cell source and
interior face fluxes, and the integrated conservative residual
and updated-field balances are checked separately.

At $N=16$, $M=0.001$, B and C both give total axial and
radial norms 0.02485 and 0.01567. F gives 0.01590 and
0.01034, which leaves almost all of the interior and geometric
discretization. B does not produce a distinct trajectory
once its wall traction agrees with C. The time checks
therefore compare A and C. D, a conservative boundary-constrained
fit, would have to modify the cell polynomial used at its
shared interfaces and at the source evaluations. A face-only
projection cannot establish that property. E, a reflective
Riemann flux with SLAU2, would require a separate consistency
and wall stability qualification. It offers no test of the
documented tradeoff that is needed to interpret A, B and C.

### Matched short-time controls

The verification-only SSP-RK2 loop applies the production
assembled residual at both stages. C replaces the traced
wall traction in both residuals. The same historical
spectral sums enforce the acoustic restriction at each stage.
Every conservative stage is checked by the EOS, and the
existing polynomial contraction is enabled. Two accepted
stage assemblies contribute to the conservative ledger of
each accepted step. The verification loop uses fixed
matched steps and stops on a failed stage. The production
transactional tests remain the check of adaptive retries.

The shear and closed MMS use $8^2$ QUAD, 64 steps to
$t=0.25 L_0/a_0$, with $M=0.1,0.01,0.001$. This is
$0.025,0.0025,0.00025$ convective times respectively.
The largest measured acoustic CFL was 0.1314. All 48
smooth runs and four acoustic controls completed without
a failed stage or a contraction. The lowest density and
pressure across the evolution set were 0.99435 and
0.70916. The largest absolute integrated balance
defect across mass, momentum and energy was
$1.72\,10^{-15}$.

Closed MMS $L_2$ of the pressure error divided by $\rho_0U_0^2$
at $M=0.01$ and $t=0.25 L_0/a_0$:

| Interior flux | Historical A | Pressure-only C |
|---|---:|---:|
| Rusanov | 0.8907 | 0.3895 |
| HLLC | 1.5968 | 0.7528 |
| HLLE | 0.8900 | 0.3890 |
| SLAU2 | 0.8131 | 0.3580 |

SLAU2's axial velocity error divided by $U_0$ increases
from 0.00706 to 0.00771 when using C on this MMS.
The largest reconstructed normal-velocity defect rises from
$8.18\,10^{-4}$ to $1.38\,10^{-3}$ during the stages.
At Mach $0.001$, the two pressure errors are 8.07
and 3.56. Thus C reduces the transient pressure error,
but the errors at fixed mesh still grow as Mach decreases.
On unforced shear at Mach $0.01$, the SLAU2 pressure errors
are $4.73\,10^{-4}$ and $2.92\,10^{-4}$, while radial
velocity RMS divided by $U_0$ rises from $8.05\,10^{-6}$
to $2.31\,10^{-5}$. The archived table also records the four
conservative errors and absolute radial perturbations.

For the acoustic reflection control, a standing mode has
$p'=A\cos(\pi x)\cos(\pi t)$, $u_x'=A\sin(\pi x)\sin(\pi t)$,
$\rho'=p'$ and $u_r'=0$, with $A=10^{-6}$ and $a_0=1$.
This is the linear reference for a finite-amplitude
calculation on $32\times2$ QUAD with AxisParity. After
512 steps to half an acoustic crossing time, the
velocity $L_2/A$ is $4.73\,10^{-4}$ with A and
$3.24\,10^{-3}$ with C. The maximum unprojected
normal trace defect is 0.00506 and 0.0206 in units of $A$.
The pressure $L_2/A$ is $7.53\,10^{-4}$ and
$9.83\,10^{-4}$. A Constant control starts with an
alternating axial velocity at the same amplitude and
uniform pressure. The normalized velocity RMS at the
final time is 0.850 with A and 0.99995 with C.
Around rest the alternating velocity nulls the linear
interior mass flux and constant pressure nulls the
linear interior momentum divergence. Removing the
wall acoustic term therefore leaves this mode nearly
undamped. This is a damping control, distinct from an
exact solution for the checkerboard initial field.

The local finite-amplitude compression and expansion
checks cover $|u_n|/a_0$ up to one. The candidate pressure-only
flux removes the corresponding physical Riemann response
to a non-tangent trace. The archived Sod, contact, rarefaction
and pressure-ratio simulations remain the production
baseline. These short wall controls establish no general
stability estimate for the modified treatment and no
validity at nonlinear shock reflection or over convective times.

### Cost observations

The probe times production traced assembly, the extra trace
reconstruction, the wall diagnosis and replacement, and the
complete matched step loop. In the SLAU2 Mach 0.01 closed
run, A and C both use 128 assemblies. The traced assembly
takes 21.65 and 21.62 ms. Replaying the reconstruction takes
2.55 and 2.54 ms. The wall diagnostic and replacement take
0.68 and 1.42 ms. Total loop times are 25.94 and 26.64 ms.
The experimental path pays for a historical assembly and
the subsequent verification correction. Its measured cost
does not estimate the cost of a native boundary method.
The prior local SLAU2 flux timings remain applicable to the
unchanged kernel. The present timings leave the acoustic
step count and the scientific accuracy comparison distinct.
[Prior local flux costs](EulerSlau2.md#local-and-trajectory-costs)

## 6. References and design implications

Hindenlang, Gassner and Kopriva derive the discrete wall
entropy contribution for a DG spectral-element method.
Their Eq. (44) contains $\rho u_n(p^*/p-1)$, Eq. (45)
is the exact Riemann pressure, and Eq. (62) compares the
wall entropy terms. Those equations explain the damping
contrast between a traction using the interior pressure
and a Riemann pressure for nonzero trace velocity. The DG
interior discretization and entropy assumptions differ
from this finite-volume Euler solver. The measured
reflection and alternating-mode results are the evidence
for the present discretization.
[DG wall analysis](https://arxiv.org/abs/1901.04924)

Fiedler and di Mare derive the characteristic variables
in Eqs. (1)–(5) and give a wall-specific compatibility
treatment in §2.2 for their preconditioned, implicit
finite-volume Navier–Stokes method. Hejranfar and
Kamali-Moghadam study matching artificial-boundary
characteristics for three preconditioners in a
cell-centered Roe finite-volume scheme. Both studies
motivate treating waves and boundary data consistently.
The present operator and time stepping retain the original
Euler acoustic characteristics.
[Preconditioned impermeable and far boundaries](https://scispace.com/pdf/low-mach-preconditioned-boundary-conditions-for-compressible-ujtytitlgo.pdf#page=1) ·
[Preconditioned characteristic finite-volume boundaries](https://doi.org/10.1016/j.jcp.2012.01.040)

The WLSQ-GCC section of the constrained-boundary finite-volume
study fits boundary and ghost-cell gradients with coupled face
conditions. It supports exploring a constrained fit as a
distinct design task. Its primitive point constraints and
stencils require adaptation for conservative, revolved means
and the axis parity basis here. The next contract should
retain all four cell means and regular parity, quantify the
normal trace defect at the actual face quadrature, and
preserve shared face fluxes, positivity and geometric
balance. A staged check of acoustic reflection and damping
should precede comparison of Mach-uniform errors. Open
boundary sampling needs its own characteristic conditions.
This work belongs at the reconstruction/physical-boundary
junction and can serve any compatible interior flux.
[Constrained gradients for cell-centered finite volumes](https://www.sciencedirect.com/science/article/pii/S0045793022003668) · [Numerical architecture](NumericalArchitecture.md)

**Decision C.** The dominant mechanism is identified. To
exploit the SLAU2 interior scaling at the walls, a targeted
evolution of trace reconstruction or characteristic enforcement
must reduce the normal-velocity error while retaining a
qualified acoustic response. The pressure-only control is
valuable for attribution and presently fails that tradeoff.
This all-Mach limitation does not condition separate stationary
qualification at Mach numbers and boundary configurations
where the numerical contracts are established.

## 7. Reproduction and validation

The [later user integration](AxisymmetricEulerSlau2Integration.md)
exposes the interior flux with the historical closures. The projected
and trace-pressure wall laws remain verification controls.

Use the repository-pinned tools with `BUILD_TESTING=ON` and
`BUILD_VERIFICATION=ON` in a fresh build directory. Select
the optional targets `cfd_euler_low_mach_boundaries` and
`cfd_euler_low_mach_wall_dynamics`. Example commands from
the repository root, with `build` the fresh Release directory:

```bash
"$build/cfd_euler_low_mach_boundaries" closed .001 16 quad points
"$build/cfd_euler_low_mach_boundaries" farfield .001 16 quad points
"$build/cfd_euler_low_mach_boundaries" characteristic .001 16 quad points
"$build/cfd_euler_low_mach_boundaries" closed .001 8 hybrid points
"$build/cfd_euler_low_mach_wall_dynamics" local
"$build/cfd_euler_low_mach_wall_dynamics" evolve
```

The [local evidence directory](../output/verification/euler-slau2-boundaries.uIgHcpBJ/README.md)
contains the guarded commands, full CSVs, norm definitions per
column, validation scopes and timing ledgers.

GCC Release passed 76 tests with optional verification enabled.
The extended `rpa_nozzle_integration` was excluded. Clang
ASan/UBSan passed 12 targeted tests, an open-boundary diagnostic
and the final eight-trajectory smoke control. The wider
sanitized evolution stopped at its 37 s guard and is
incomplete. The final Release replay reproduced all 52
recorded trajectories numerically after the verification
code quality fixes. The three affected translation units
passed clang-tidy 23.1.7 with the established blocking and
advisory rules. Repository-wide format and Python syntax
checks passed. Hosted GitHub Actions and the full sanitizer
matrix remain outside this qualification.

| Scope | Wall s | CPU user s | CPU system s |
|---|---:|---:|---:|
| Guarded calculations and executable checks | 115.486 | 109.960 | 5.420 |
| Guarded clang-tidy | 11.983 | 23.528 | 1.016 |
| CMake configuration | 4.820 | 3.710 | 1.000 |
| Compilation and link | 134.260 | 708.230 | 45.580 |

The 120 s budgets are separate. The executable budget includes
the interrupted sanitizer run and the final shorter controls.
Configurations and builds used isolated directories. The
protected inventories include the original SLAU2 evidence,
the archived LastTest.log exception, installed tools, private
settings, results and checkpoints. No historical CTest build
was used as a test execution directory. [Evidence and integrity checks](../output/verification/euler-slau2-boundaries.uIgHcpBJ/README.md)
