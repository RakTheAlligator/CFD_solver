# Verification plan for laminar compressible Navier–Stokes

The scope is a fixed axisymmetric mesh, a calorically perfect ideal gas
and constant molecular properties, without swirl. Code verification
tests the implementation against independent solutions. Solution
verification estimates discretization and iterative error for a
specific calculation. Comparison with physical measurements is a
separate validation step. The [formulation](AxisymmetricCompressibleNavierStokes.md)
and [architecture](CompressibleNavierStokesArchitecture.md) define the
operator and its signs. None of the future cases below is evidence
that the present Euler executable solves Navier–Stokes.
[NASA Wind-US V&V](https://www.grc.nasa.gov/www/wind/valid/tutorial/overview.html)
· [Salari and Knupp, SAND2000-1444](https://digital.library.unt.edu/ark:/67531/metadc702130/)

## 1. Constitutive and local algebra tests

| Test data | Independent reference and required observation |
| --- | --- |
| Perfect-gas states at several temperatures, velocities and pressures, including large and small representable scales | Verify $c_p-c_v=R$, $c_p/c_v=\gamma$, $H=E+p/\rho$, and all conversions with scaled error. Test clear domain and representability failures. Compare historical Euler values bit for bit when adding queries. |
| Constant molecular coefficients and separate zero limits | Check units, input validity, $\nu,\alpha$, and $\Pr$ where defined. Test each zero coefficient with the other positive. |
| Uniform rest and uniform axial translation | All stresses and conductive rates vanish. Verify translation only with compatible end conditions. |
| $u_x=a x,\ u_r=b r$ | $\Theta=a+2b$, $\tau_{xx}=4\mu(a-b)/3$, $\tau_{rr}=\tau_{\theta\theta}=2\mu(b-a)/3$, $\tau_{xr}=0$. This detects a missing hoop term and distinguishes a zero deviatoric stress in isotropic expansion $a=b$ from a finite bulk viscosity model. |
| $u_x=A r^2,\ u_r=B x r+C r^3,\ T=T_0+D r^2+F x$ on a positive temperature interval | Exact derivatives exercise odd/even parity, shear $\mu(2A+B)r$, hoop coefficient $Bx+Cr^2$, $\tau_{rr}-\tau_{\theta\theta}=4\mu C r^2$ and $q_r=-2kDr$. Evaluate at $r=0$, a sequence approaching it, and finite radii. Exercise nonzero $\Theta$ and nonzero hoop derivatives at source samples. |
| An oblique unit normal and its opposite | Form traction directly from the 3D stress and compare the normal conservative rate, with zero viscous mass contribution and work evaluated at the same velocity. Reverse the normal and check the sign of all flux components. |
| Pure conduction with $T$ increasing outward and wall heat loss with hot interior | First gives negative $q_n$ (heat enters the chosen control volume), second gives positive $q_n$ (heat leaves). For a stationary wall verify exactly zero stress work even for nonzero shear. |

Use positive and negative derivative signs, nonsymmetric sample
locations and more than one nondimensional amplitude. Long-double
or higher-precision reference calculations should predetermine expected
numbers. For well-scaled small kernels without large cancellation,
use a roundoff target of $128\epsilon$ times the sum of magnitudes of
the participating terms. For fits scale the tolerance by a bound from
the measured matrix conditioning. Near cancellation compare absolute
scaled error and test the sign using deliberately non-negligible signals.

## 2. Geometry and discrete operator tests

- Check constant/affine primitive fields using exact revolved means on
  rectangles, triangles, mixed and skewed stencils. Check even and odd
  polynomial means and derivatives on the first ring and at axis/end
  corners. Repeat with primitives evaluated from exact conservative
  averages and report the conversion contribution. Test deficient
  rank, near-zero normal projection and incompatible wall constraints
  explicitly. A perturbed single-cell or alternating field should
  produce a nonzero restoring diffusion flux. Use this to distinguish
  an interpolated centered gradient from a corrected face gradient.
- Three scalar controls are pure axial heat diffusion, radial
  conduction with cylindrical measure, and axial momentum diffusion
  governed by the same radial scalar Laplacian. Use an exact
  projected mode such as $J_0(\lambda r)$ in a tube, with $\lambda R_o$
  a zero of $J_0$ for Dirichlet data. For constant diffusivity $D$
  the time factor is $\exp(-D\lambda^2t)$, with $\partial_r=0$
  on axis and zero amplitude at the outer cylinder. Initialize from
  weighted means. Axial sine modes with fixed end values are the
  Cartesian control. Use the independent analytic decay and the
  measured eigenvalues of the assembled discrete operator to diagnose
  both the spatial and temporal error.
- Test the vector radial diffusion sub-operator with $u_r=b r$ and
  $u_r=c r^3$, with zero axial velocity and constant coefficients.
  For an $x$-independent flow the viscous radial rate per volume is
  $(4\mu/3+\zeta)(u_r''+u_r'/r-u_r/r^2)$, equal to zero and
  $8c r(4\mu/3+\zeta)$ respectively. Test the face and hoop integrals
  independently and the combined cancellation. Use distinct signs
  for pressure and hoop stress. Check exact zero revolved axis flux.
- Test no-slip wall gradients separately from convective wall traction,
  with manufactured Dirichlet and adiabatic/isothermal data.
  Test positive wall conductance using a linear normal temperature
  field and the owner's outward normal. Read off traction, stress
  work and Fourier heat rate separately at each wall.
- Verify that a single internal integrated viscous face contribution
  is scattered with opposite signs in the two neighbors. Check
  conservation by component, including the radial source in that
  component only. In a closed stationary adiabatic box with
  impermeability the accepted total mass and energy change only by
  external sources and rounding. Test with nonzero viscous work
  internally so that a spurious dissipation source in total energy
  would be visible.

These controls isolate operators. An unforced transient temperature
mode at rest and variable temperature generally induces pressure
and velocity. Likewise a decaying shear heats the gas by dissipation.
Neither scalar model by itself is an exact solution of the nonlinear
compressible system. A linearized test may use infinitesimal modes
and an independent amplitude study, with nonlinear error accounted
for separately.

## 3. Euler invariance and time operations

With the historical Euler model selected, compare baseline and
modified builds with the same compiler, configuration, mesh/ordering
and observation times. Use short constant and reconstructed cases,
including a uniform tube, the axis corner, a wall-compatible case
and a shock tube with positivity/fallback diagnostics. First compare
integrated residuals, wave sums and boundary/source rates, then
accepted fields/steps and cumulative histories. Aim for bitwise
equality of numeric data in the historical path. Elapsed-time data and
host-dependent report headers are separate. Check each selectable
convective flux once on admissible sample states or an existing short
regression. Retain the checkpoint v1/v2 exact and initialization
fixtures and the production catalogue/default snapshots.
[Existing spatial/time suites](../CMakeLists.txt#L658-L679)
· [Continuation](EulerContinuationCheckpoint.md)

For active transport, add tests of positive means with an inadmissible
candidate, one failure triggered in each SSP-RK2 Euler stage and one
invalid fixed boundary. Verify global reduction/retry, exact rollback
of accepted time, field and ledgers, assembly-cache reuse only on
successful acceptance, and the coincidence of stage/balance weights.
Use an integrated source that consumes internal energy, or a hot
cell with a sufficiently cold wall, to trigger the first class of
failures. A fixed incompatible boundary should fail directly. Compare
the total accepted ledger against the change in conserved quantities,
using the same time weights on $q_n$, stress work and momentum
fluxes as on the residual. Publish rejected-attempt diagnostics
separately. This qualifies transactions and sampled admissibility,
with no universal invariant-domain conclusion.

## 4. Full analytical solutions before MMS

Use the following initial data at $t=0$ and exact steady reference
values thereafter. Use compatible exact end states (with stated
numerical closure) or verification-only periodic planes for axially
invariant profiles. Use a tighter reference quadrature for the
conservative means when the exact solution contains logarithms or
reciprocals. The source-free cases can be tested first with their
transport contribution alone, then with the full operator. A physical
flow may be steady even if a discrete convective flux diffuses its
density or energy at finite resolution.

| Case | Exact fields, boundary conditions and limits |
| --- | --- |
| Stationary annular conduction | On $R_i\le r\le R_o$ with $R_i>0$, set $\boldsymbol u=0,p=p_0>0,T=T_i+(T_o-T_i)\log(r/R_i)/\log(R_o/R_i)>0,\rho=p_0/(RT)$. Inner/outer stationary isothermal walls, insulated impermeable ends. $2\pi r q_r$ per unit axial length is constant, giving equal and opposite heat rates on the two walls. Uniform pressure exercises the geometric pressure balance. A full compressible equilibrium with no external source. |
| Axial conduction including the axis | Set $\boldsymbol u=0,p=p_0,T=T_L+(T_R-T_L)x/L,\rho=p_0/(RT)$ on a tube. End-wall temperatures $T_L,T_R$ positive, cylinder adiabatic, regular axis. The flux $q_x=-k(T_R-T_L)/L$ is constant. This is a separate full compressible equilibrium with no radial conduction. |
| Steady annular axial Couette (later moving-wall fixture) | Let $z=\log(r/R_i)$, $\boldsymbol u=(A+Bz,0)$, $p=p_0$, $\rho=p_0/(RT)$, $T=T_i+Cz-\mu B^2 z^2/(2k)$. Pick $A,B,C$ from axial wall speeds and positive endpoint temperatures, with $k>0$. The cylindrical walls slide axially along their fixed surfaces. Since $r\tau_{xr}=\mu B$, $r(u_x\tau_{xr}-q_r)=\mu A B+kC$ is constant. This exact source-free compressible solution exercises wall shear work and conductive transfer without swirl. A rotating-cylinder Couette case would require swirl and lies outside this design. |
| Forced steady tube Poiseuille with energy balance | For $u_x=A(R_o^2-r^2),u_r=0,p=p_0$, $T=T_w+\mu A^2(R_o^4-r^4)/(4k)$ and $\rho=p_0/(RT)$, apply a uniform axial force per volume $f_x=4\mu A$ and volumetric energy rate $f_xu_x$. Use no-slip/isothermal cylinder and regular axis. Momentum diffusion equals $-4\mu A$. The temperature solves $k\,r^{-1}(rT')'=-\mu(u'_x)^2$, so the outward heat balances the total force work. The reference rate per volume uses the analytic force work. When evolving with a body force, use the actual stage velocity for its work and check the induced source-discretization error. This differs from a variable-pressure, constant-density incompressible reference. |

The historical [planar SIMPLE Poiseuille verification](../verification/incompressible/IncompressibleSimplePoiseuille.cpp)
supports mesh generation and scalar comparison practices. Its
pressure gradient/velocity field and absence of an energy equation
do not establish a compressible exact solution. Annular conduction
requires $R_i>0$ for its logarithmic profile. Use the axis tube
controls independently to expose axis errors.

## 5. Axisymmetric manufactured solutions

For a fixed rectangular meridional domain $0\le x\le L$,
$r_i\le r\le R_o$, set
$X=x/L$, $s=(r^2-r_i^2)/(R_o^2-r_i^2)$,
$\sigma=t a_0/L$, and $a_0=\sqrt{\gamma R T_0}$. Take
$H(s)=1-s$ for the axis tube ($r_i=0$) and
$H(s)=4s(1-s)$ for the annulus ($r_i>0$). Define a dimensionless
profile first, for example

$$
\begin{aligned}
\rho/\rho_0&=1+0.12\cos(\pi X)(1+s/2)\cos(\sigma),\\
u_x/a_0&=0.15\sin(\pi X) H(s)(1+s/3)(1+0.2\sin\sigma),\\
u_r/a_0&=0.09(r/R_o)\sin(2\pi X) H(s)(1-s/4)(1+0.2\cos\sigma),\\
T/T_0&=1+0.18\cos(2\pi X) H(s)(1+s/2)(1+0.2\sin\sigma).
\end{aligned}
$$

One reproducible seed takes $(L,R_o)=(1,1)$ m,
$r_i=0$ or $1/4$ m, $\rho_0=1$ kg/m³, $T_0=300$ K,
$R=287$ J/(kg K), $\gamma=1.4$, $\mu=10^{-2}\rho_0 a_0L$
and $k=\mu c_p/0.72$. These values are numerical exercise parameters.
Varying them can be studied separately after the baseline.
The fields are smooth, $\rho,T$ are strictly positive, and
$u_x,u_r$ vanish at the end planes and physical cylindrical walls.
The end planes are adiabatic, since $\partial_xT=0$ there.
Cylinder temperatures equal $T_0$ for the isothermal test, with
generally nonzero heat transfer. Replace the $H$ factor in $T$
by $H^2$ for the complementary insulated cylindrical walls. At
$r_i=0$ impose axis parity. The nonconstant normal and shear
stresses, hoop stress, pressure, conduction and work are active.
Choose the initial field from exact volume means and an early
observation time such as $\sigma=0.25$, with a fixed set of
stage times or output deadlines across resolutions.
For stationary MMS freeze the time factors at a stated phase
and drop the time derivatives. This changes the continuous forcing
and should be an explicitly separate case.

Construct $p=\rho RT,\ \mathcal E=p/(\gamma-1)+
\tfrac12\rho(u_x^2+u_r^2)$. Independently differentiate the
continuous profiles, preferably by symbolically differentiating
a Cartesian lift with $r^2=y^2+z^2$ and
$(u_y,u_z)=(u_r/r)(y,z)$. Evaluate the 3D differential balance at
$y=r,z=0$. As a cross-check simplify the weighted cylindrical
forcing
$b_w=\partial_t(rU^*)+\partial_x(r(F_x^{c,*}-F_x^{v,*}))+
\partial_r(r(F_r^{c,*}-F_r^{v,*}))-(0,0,p^*-\tau_{\theta\theta}^*,0)^T$.
Then provide $2\pi\int_C b_w\,dx\,dr$ to the integrated source API,
evaluated independently of the PDE code. The Cartesian
per-volume forcing gives the same answer when integrated against
$dV$. Use symbolic cancellation or a regular limit at $r=0$,
rather than dividing raw canceling terms by $r$. Include both
zero-coefficient reductions and deliberately nonzero hoop forcing
in the generator cross-check. Archive the independent expressions,
quadrature order, forcing cases and sign convention. A discrete
residual evaluated by the implementation under test is never the
manufactured forcing.

Start with a frozen-state evaluation at fixed $\sigma$, using exact
boundary and, in a separate control, exact derivatives and high-order
flux/source integrals. After connecting the closed physical wall
conditions, reuse those means in short transient MMS. The current
Euler interface takes resident integrated forcing, so a nonautonomous
test needs a stage-time source provider or separate state-independent
time-forcing adapter. Qualify stage forcing with a uniform analytic
heating-in-time ODE before running the full transient field.
Follow with the steady manufactured case at two iterative tolerances.
Keep an open-boundary MMS variant deferred until its physical
closure is defined and reflected errors can be diagnosed.

## 6. Measurement and acceptance

1. **Freeze the protocol.** Begin with regular QUAD and one short tube
   and annulus check, then use three self-similar levels such as
   $N=8,16,32$ in each meridional direction. Repeat on the same
   domains with TRI and a deterministic TRI/QUAD pattern, documenting
   aspect ratio, skewness, projection quality, stencil condition
   and local radial spacing. Qualify stretched/deformed sequences
   separately. Report both a characteristic grid spacing and the
   local spacing next to the axis and walls.
2. **Project reference values.** Use
   $\bar U^*_C=V_C^{-1}\int_C U^*\,dV$. A point sample at the
   geometric center defines a different quantity. For primitive diagnostics compare
   $P(\bar U_C)$ with $P(\bar U^*_C)$, or use true primitive volume
   integrals with a consistently projected numerical primitive
   representation. Report the difference between the two contracts
   independently. For fluxes compare signed integrated rates at
   matching orientation. Distinguish cell/point/wall-area norms.
3. **Measure the errors.** For scaled component errors $e_C$ use
   $\sum_C V_C|e_C|/\sum_CV_C$,
   $(\sum_CV_C e_C^2/\sum_CV_C)^{1/2}$ and $\max_C|e_C|$.
   Use fixed scales $\rho_0,\rho_0a_0,\rho_0a_0^2$ for conserved
   quantities, $\rho_0a_0^2,a_0,T_0$ for pressure, velocity and
   temperature. For wall traction and heat use nonzero fixed
   characteristic scales such as $\mu a_0/L$ and $kT_0/L$.
   Compare boundary integrals as well as local RMS. Report global,
   interior, first ring and wall/corner errors with their support
   weights and maxima. For frozen integrated residual defects
   divide cellwise by volume before aggregation and use rates
   scaled by $a_0/L$. Keep face/source and convective/viscous
   contributions signed before summation. Combine the signed rates
   first when computing the RMS of their sum.
4. **Separate errors.** Increase reference quadrature until changes
   are smaller than 1% of the measured errors or an explicitly
   documented roundoff scale. Compare exact vs computed derivatives
   at identical quadrature and run a higher-order quadrature control
   to isolate the numerical integration. At fixed mesh test
   the time scheme against the same semi-discrete operator
   integrated with much smaller steps (check that halving its
   reference step changes less than 5% of the smallest compared
   temporal error), and optionally against an analytic projected
   scalar mode. For spatial order reduce time error so halving
   a production step changes the chosen norm by less than 5% of
   the spatial error. Frozen exact-mean defects are spatial but
   do not predict solution order directly. With iterative
   evolution tighten tolerances and require at least a tenfold
   margin between the tolerance-driven solution difference and
   the closest measured discretization difference. Repeat with
   exact face boundary fluxes only as an isolation control.
5. **Observe orders and close the balance.** Use
   $p_{\rm obs}=\log(E_{\rm coarse}/E_{\rm fine})/
   \log(h_{\rm coarse}/h_{\rm fine})$, or replace $h$ by
   $\Delta t$. Expect temporal orders 1 and 2 for ForwardEuler
   and SSP-RK2 on a smooth non-rejecting case. As an initial
   engineering gate require the last two resolved temporal
   orders to be within 0.15 and 0.2 of those values, respectively.
   The target for a smooth second-order spatial solution is
   $p_{\rm obs}\ge1.8$ in the two finest resolved comparisons
   in volume $L_1,L_2$ for each declared qualified family and
   primary component. Also report $L_\infty$, first-ring and
   wall errors and their observed orders. Affine exactness alone
   is a local gate, and a WLS physical gradient may only be
   first-order on a general irregular stencil. If a family
   fails the solution-order target, retain its measured scope
   as experimental. A lower-order frozen/near-boundary result
   needs a regional error explanation and further evidence
   before it can support a near-wall accuracy claim. Exclude
   comparisons dominated by the measured reference difference
   or roundoff, and document why a sequence has not reached
   an asymptotic regime. For ledger closure normalize by the
   total magnitude of initial contents and transfers, using a
   rounding bound based on the number and order of accumulated
   terms. Report
   the absolute scale when a reference quantity vanishes.
6. **Keep the cost proportionate.** Validate algebra on small fixtures
   before frozen operators on three levels. Only evolve those cases
   with verified source/face balance. With two meridional directions
   and diffusion-limited explicit steps, halving $h$ can multiply
   work at fixed final time by roughly sixteen (four times as many
   cells and four times as many steps). Measure per-stage work and
   actual stability limits before scheduling larger runs. Keep the
   final exercised levels and operations per stage in the evidence,
   and guard numerical runs in the mission that authorizes them.

Existing independent verification infrastructure includes
[axisymmetric cell quadrature](../verification/common/AxisymmetricCellQuadrature.hpp),
[volume error norms](../verification/common/VolumeErrorNorms.hpp),
[grid convergence helpers](../verification/common/GridConvergenceIndex.hpp)
and the [Euler source/projection fixtures](../verification/compressible/support/AxisymmetricEulerManufactured.hpp).
Reuse it for the metrics and quadratures, with a tighter or independent
analytic quadrature where used as reference.
[NASA Wind-US grid convergence](https://www.grc.nasa.gov/www/wind/valid/tutorial/spatconv.html)

## 7. Future public cases

The [NASA Wind-US laminar plate](https://www.grc.nasa.gov/www/wind/valid/fplam/fplam.html)
provides the low-Mach planar Blasius velocity and skin-friction data.
It is appropriate for a later planar limit comparison of momentum
diffusion. It is not a finite-radius axisymmetric analytical solution.
The [Cohen–Reshotko NACA Report 1293](https://ntrs.nasa.gov/citations/19930092289)
offers compressible laminar boundary-layer similarity solutions with
thermal effects and specified property assumptions. Match those
assumptions before comparing profiles, heat or skin friction. Those
solutions solve boundary-layer equations and do not supply a full
finite-domain compressible NS oracle.
The [NASA Mach 3.85 slender cone-cylinder](https://ntrs.nasa.gov/citations/19930086899)
has public axisymmetric laminar boundary-layer and heat-transfer
comparisons. It is a candidate physical validation once the geometry,
wall and freestream conditions, property model, laminar measurement
range and uncertainties are reproduced. The cone tip, boundary layer
and property variation are reasons to postpone this comparison until
after the simpler axis and wall verification. None of these application
campaigns belongs to NS-1.
