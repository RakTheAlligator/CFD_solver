# Axisymmetric compressible Navier–Stokes formulation

NS-1 design contract for the Euler baseline
`d5420a3949ac96f919a462cb6bcb3c1b0b11884f`. The domain is fixed and
axisymmetric, the velocity has no swirl, and the laminar fluid is Newtonian
with a calorically perfect ideal-gas equation of state. The first
discretization uses constant molecular shear viscosity and thermal
conductivity. Body forces and heating are absent unless supplied as
explicit verification sources. The companion
[architecture](CompressibleNavierStokesArchitecture.md) and
[verification plan](CompressibleNavierStokesVerificationPlan.md) define
the numerical choices and release gates.

## State and thermodynamics

Use axial coordinate $x$ and nonnegative radius $r$.
$U=(\rho,m_x,m_r,\mathcal E)^T=(\rho,\rho u_x,\rho u_r,\rho E)^T$.
$\mathcal E$ is an energy per physical volume [J/m³] and $E$ is per mass
[J/kg]. The stored finite-volume unknown is
$\bar U_C=V_C^{-1}\int_C U\,dV$. A primitive state calculated from
$\bar U_C$ is generally different from the volume average of the
primitive state.

$$
\begin{aligned}
u_j&=m_j/\rho, &
e&=E-\tfrac12(u_x^2+u_r^2), &
p&=(\gamma-1)\rho e=\rho RT,\\
c_v&=\frac{R}{\gamma-1}, &
c_p&=c_v+R=\gamma c_v, &
T&=e/c_v,\\
h&=e+p/\rho=c_pT, &
H&=E+p/\rho, &
a&=\sqrt{\gamma p/\rho}.
\end{aligned}
$$

The energy datum is the one already used by the Euler closure. $\rho$ and
$\rho e$ must be strictly positive and the quantities used numerically
must be finite and representable. $R,c_p,c_v$ have units J/(kg K).
The inverse mapping is $m_j=\rho u_j$ and
$\mathcal E=p/(\gamma-1)+\tfrac12\rho|\boldsymbol u|^2$. The current
gas owns $\gamma,R$, evaluates $e,T,a$ with the primitive state, and
checks representability using wider intermediates. Reuse it for physical
gradients and add capacity/enthalpy queries only where needed. Extra
temperature fields, if used, are scratch data for the current spatial
evaluation. Computing a temperature derivative analytically from an
unlimited conservative polynomial would require the chain rule, e.g.
$\partial_s \boldsymbol u=(\partial_s\boldsymbol m-\boldsymbol u\,\partial_s\rho)/\rho$
and
$\partial_s T=[\partial_s\mathcal E-\boldsymbol u\cdot\partial_s\boldsymbol m+
(\tfrac12|\boldsymbol u|^2-e)\partial_s\rho]/(\rho c_v)$.
[Conservative state](../include/cfd/compressible/state/ConservativeField.hpp#L11-L26)
· [Gas closure](../include/cfd/compressible/state/CaloricallyPerfectGas.hpp#L17-L85)
· [Conversion implementation](../src/compressible/state/CaloricallyPerfectGas.cpp#L39-L96)

For $\rho>0$, $|\boldsymbol m|^2/(2\rho)$ is convex as the
perspective of the squared norm. Its strict epigraph
$\mathcal E>|\boldsymbol m|^2/(2\rho)$ is the convex physical
admissibility set. Thus the exact SSP-RK2 convex combination
preserves admissibility when the two constituent states meet
this condition. The fully discrete NS update still requires
admissible Euler substeps and finite representable states.
The physical-domain inequalities by themselves give no step
bound for stress work or heat transfer.

## Three-dimensional balances and constitutive laws

For the fixed domain let $\sigma=-pI+\tau$ be the Cauchy stress,
$D=(\nabla\boldsymbol u+\nabla\boldsymbol u^T)/2$ and
$\Theta=\nabla\cdot\boldsymbol u$. With constant scalar transport
coefficients initially,

$$
\begin{aligned}
\partial_t\rho+\nabla\cdot(\rho\boldsymbol u)&=0,\\
\partial_t(\rho\boldsymbol u)+
 \nabla\cdot(\rho\boldsymbol u\otimes\boldsymbol u+pI-\tau)&=0,\\
\partial_t\mathcal E+
 \nabla\cdot[(\mathcal E+p)\boldsymbol u-\tau\boldsymbol u+\boldsymbol q]&=0,\\
\tau&=2\mu D+\lambda\Theta I
     =2\mu(D-\Theta I/3)+\zeta\Theta I,\qquad
\zeta=\lambda+2\mu/3,\\
\boldsymbol q&=-k\nabla T .
\end{aligned}
$$

The Stokes hypothesis used initially sets the bulk viscosity $\zeta=0$,
hence the second viscosity coefficient $\lambda=-2\mu/3$. It is a
constitutive choice. In cylindrical coordinates the trace subtraction is
still three-dimensional. For $\mu,\zeta\ge0$ the dissipation is
$2\mu|D-\Theta I/3|^2+\zeta\Theta^2\ge0$. Subtracting the kinetic-energy
balance gives
$\rho De/Dt=-p\Theta+\tau:D-\nabla\cdot\boldsymbol q$.
In the total-energy equation the work and dissipation are accounted for
by the divergence of stress work and the kinetic/internal-energy
conversion. A second $\tau:D$ contribution there would create energy.

$\mu$ [Pa s], $k$ [W/(m K)], $\tau$ [Pa], and $q$ [W/m²] have distinct
units. For positive $\rho,c_p,k$, the kinematic viscosity is
$\nu=\mu/\rho$, the isobaric thermal diffusivity is
$\alpha=k/(\rho c_p)$ [m²/s], and $\Pr=\mu c_p/k$ is dimensionless.
The energy diffusion coefficient at fixed density is
$k/(\rho c_v)=\gamma\alpha$. It matters for estimating explicit
stability in conservative variables. Use finite $\mu,k\ge0$ for
independently disabled sub-operators in tests. Require positive
coefficients for the corresponding active molecular processes.
A constant-Prandtl law can supply $k(T)=\mu(T)c_p/\Pr$ for $\Pr>0$.
A later Sutherland law can supply
$\mu(T)=\mu_{\rm ref}(T/T_{\rm ref})^{3/2}(T_{\rm ref}+S)/(T+S)$,
with validated positive temperature, coefficients and denominator
throughout its declared range. Molecular transport consumes the local
thermodynamic state and returns coefficients. The gas closure continues
to define the equation of state and heat capacities.

## Cylindrical reduction

Use the orthonormal basis $(\mathbf e_x,\mathbf e_r,\mathbf e_\theta)$.
For a vector $b$, its divergence is
$\partial_x b_x+r^{-1}\partial_r(rb_r)+r^{-1}\partial_\theta b_\theta$.
For a symmetric momentum flux tensor $M$, let
$\mathcal D_i(M)=\partial_x M_{ix}+r^{-1}\partial_r(rM_{ir})+
r^{-1}\partial_\theta M_{i\theta}$. Differentiation of
$\partial_\theta\mathbf e_r=\mathbf e_\theta$ and
$\partial_\theta\mathbf e_\theta=-\mathbf e_r$ gives
$(\nabla\cdot M)_x=\mathcal D_x$,
$(\nabla\cdot M)_r=\mathcal D_r-M_{\theta\theta}/r$, and
$(\nabla\cdot M)_\theta=\mathcal D_\theta+M_{r\theta}/r$.
This is the cylindrical version of the three-dimensional balances with
$M=\rho\boldsymbol u\otimes\boldsymbol u+pI-\tau$.
For axisymmetry and zero swirl, $\partial_\theta=0$,
$u_\theta=\tau_{x\theta}=\tau_{r\theta}=0$ and
$M_{\theta\theta}=p-\tau_{\theta\theta}$. The diagonal hoop strain is
$D_{\theta\theta}=u_r/r$, because the radial unit vector rotates, even
though the scalar velocity components have zero azimuthal derivatives.

$$
\begin{aligned}
\Theta &= \partial_xu_x+\partial_ru_r+u_r/r,\\
\tau_{xx}&=2\mu\,\partial_xu_x-\tfrac23\mu\Theta, &
\tau_{rr}&=2\mu\,\partial_ru_r-\tfrac23\mu\Theta,\\
\tau_{\theta\theta}&=2\mu\,u_r/r-\tfrac23\mu\Theta, &
\tau_{xr}&=\mu(\partial_ru_x+\partial_xu_r).
\end{aligned}
$$

Write the weighted equations using the following columns.

$$
\begin{aligned}
F_x^c&=(\rho u_x,\rho u_x^2+p,\rho u_xu_r,(\mathcal E+p)u_x)^T,\\
F_r^c&=(\rho u_r,\rho u_xu_r,\rho u_r^2+p,(\mathcal E+p)u_r)^T,\\
F_x^v&=(0,\tau_{xx},\tau_{xr},u_x\tau_{xx}+u_r\tau_{xr}-q_x)^T,\\
F_r^v&=(0,\tau_{xr},\tau_{rr},u_x\tau_{xr}+u_r\tau_{rr}-q_r)^T,\\
\partial_t(rU)+\partial_x[r(F_x^c-F_x^v)]+\partial_r[r(F_r^c-F_r^v)]
&=(0,0,p-\tau_{\theta\theta},0)^T+r\,b.
\end{aligned}
$$

Here $b$ is an optional additional rate per physical volume. The unweighted
divergence form would have geometric radial source $(p-\tau_{\theta\theta})/r$.
An equivalent unweighted Cartesian-like form moves the radial $1/r$
flux terms to the right as well. In particular
$r^{-1}\partial_r(rp)-p/r=\partial_rp$.
The energy flux is a vector, so it only has the cylindrical divergence
term. No diagonal hoop-stress energy source survives the balance.

NASA/TM-2001-210716 §2 gives an unweighted cylindrical formulation and
splits some $u_r/r$ terms out of its stress definitions.
Its 3D energy flux fixes the sign convention for Fourier heat flux.
Recombining the terms at tensor level avoids carrying either explicit
$1/r$ terms or the report's split stress symbols into the weighted
equations. The equations above follow from tensor divergence. The
curvilinear derivation in the second report provides another check of
the basis and metric terms. Holst and Tannehill use $z$ as the axial
coordinate and retain azimuthal momentum in their cylindrical weak
form. The appendix by Rao and Lundgren uses material derivatives in
the momentum equations. Its radial contribution
$(\tau_{rr}-\tau_{\theta\theta})/r$ combines with the radial
flux derivative to give the weighted hoop term above after moving
$\partial_r p$ into the conservative flux. Their pressure equation
uses a different energy variable. The energy sign here follows from
outward Fourier heat transfer in the total-energy balance.
[NASA/TM-2001-210716, §2](https://ntrs.nasa.gov/api/citations/20010067781/downloads/20010067781.pdf#page=29)
· [NASA NTRS 19910011926, axisymmetric formulation](https://ntrs.nasa.gov/api/citations/19910011926/downloads/19910011926.pdf#page=7)
· [Holst and Tannehill, NASA-CR-143312, §II.A](https://ntrs.nasa.gov/citations/19750020965)
· [Rao and Lundgren, NASA-CR-203838, Appendix](https://ntrs.nasa.gov/api/citations/19970012796/downloads/19970012796.pdf#page=1)

For an outward unit normal $n=(n_x,n_r)$, the viscous traction
$t_v=(\tau_{xx}n_x+\tau_{xr}n_r,\tau_{xr}n_x+\tau_{rr}n_r)$,
$q_n=\boldsymbol q\cdot n$, and
$F_n^v=(0,t_{v,x},t_{v,r},\boldsymbol u\cdot t_v-q_n)^T$.
With one common face state/gradient this changes sign on reversing $n$.
For axial shear $u_x=u_x(r)$ the radial momentum-transport flux for
$m_x$ is $-\mu\partial_ru_x$ and its right-hand-side diffusion is
$\mu r^{-1}\partial_r(r\partial_ru_x)$. At rest the outward energy flux
is $q_n=-k\partial_n T$, and the energy rate is $+k\Delta T$ for constant
$k$. These tests distinguish the physical outward flux from the sign of
the rate. At an impermeable wall the total mechanical traction on the
fluid is $-pn+t_v$ in the continuum. For discrete forces use the actual
numerical convective pressure traction and viscous traction, with the
opposite sign for the force on the wall.

## Finite volumes and the repository sign convention

For a meridional polygon $C$ and edge $f$,

$$
V_C=2\pi\int_C r\,dx\,dr,\quad
A_f=2\pi\int_f r\,ds,\quad
G_C=2\pi|C|,\quad
R_C=V_C\frac{d\bar U_C}{dt}
=-\sum_{f\subset\partial C}\int_f(F^c_n-F^v_n)\,2\pi r\,ds+
2\pi\int_C (0,0,p-\tau_{\theta\theta},0)^T\,dx\,dr+\int_C b\,dV .
$$

`AxisymmetricGeometry` computes $V_C=G_C r_{\rm planar\ centroid}$,
the oriented face vector $A_f n$, and $G_C$. The factor $2\pi$ is
already present. The operator seeds the integrated rate with the pressure
source, subtracts the owner-oriented convective flux from the owner,
adds the same flux to the neighbor, then adds any supplied
**integrated** extra source. A viscous face contribution enters the
owner with a plus sign and the neighbor with a minus sign. Divide by
$V_C$ once, in the update or rate diagnostic. Source weights for the
hoop term are $2\pi\,dx\,dr$, even as $r\to0$. For a manufactured
physical-volume source use $2\pi r\,dx\,dr$.
[Revolved geometry](../src/geometry/AxisymmetricGeometry.cpp#L68-L112)
· [Residual seeds and scatter](../src/compressible/spatial/AxisymmetricEulerSpatialOperator.cpp#L480-L623)
· [Rate-to-update conversion](../src/compressible/solvers/AxisymmetricEulerSolver.cpp#L70-L97)

The geometry checks $\sum_f A_fn_x=0$ and $\sum_f A_fn_r=G_C$ in each
outward orientation. At uniform rest $p$ is constant, all transport
contributions vanish and the convective pressure force cancels the
source to rounding. Test also the viscous geometric identity with the
isolated manufactured stress $\tau_{rr}=\tau_{\theta\theta}=\text{constant}$,
$\tau_{xr}=0$. A useful nontrivial realization is $u_r=b r,u_x=0$,
which has uniform normal stresses with zero radial viscous divergence.
The full flow for this velocity still has convective and temporal terms.
Shared interior rates cancel for all four equations. Mass, axial
momentum and energy have only boundary and explicit external rates in
domain budgets. Radial momentum also has the integrated hoop source
because its projection direction varies in three dimensions. The
integrated meridional radial momentum uses a local projection, whereas
an enclosed fluid's Cartesian momentum uses a fixed direction.

For nonconstant stresses, evaluate a common traction and work state at
each weighted face sample. At cell source points evaluate
$\tau_{\theta\theta}$ from the same **physical** velocity field/derivative
contract. Use the existing pressure-source abscissae initially with
separately tagged weights. The straight-edge two-point Gauss rule
integrates $r(s)$ times a polynomial of degree at most two exactly,
and the triangle source rule integrates planar degree two. Rectangular
source samples use a product rule with axial abscissae shared by the
radial-face samples. These rules integrate a constant exactly, and
higher-order convergence of combined nonpolynomial rates must be
measured. Examine radial face/source defects jointly on the first
ring. A future linearization must differentiate the integrated hoop
stress with its velocity gradients, radius limit and wall dependencies,
and retain the Euler pressure-source derivative as well.
[Face and source samples](../src/compressible/reconstruction/AxisymmetricEulerQuadrature.cpp#L24-L123)

## Regular axis

For smooth three-dimensional axisymmetric fields near the axis set
$s=r^2$. Scalar $\rho,p,T,e,E$ and $u_x$ are even,
$u_x=A(x,s)$, and $u_r=rB(x,s)$ is odd. The momenta have the same
respective parities as the velocities and $\mathcal E$ is even.
Derivatives $\partial_x u_x,\partial_r u_r$ are even,
$\partial_r u_x,\partial_x u_r,\partial_r T$ are odd, and
$\partial_x T$ is even. The exact identities
$u_r/r=B$, $\partial_r u_r=B+2sB_s$ and
$\partial_x u_r=rB_x$ hold. The axis value of the quotient equals
$\partial_ru_r(x,0)$ and the axial/radial shear and radial heat flux
vanish there. The diagonal stresses are even and
$\tau_{rr}-\tau_{\theta\theta}=4\mu s B_s=O(r^2)$.
The perpendicular normal stresses coincide on the axis and the shear
vanishes, so the tensor has a unique Cartesian limit there. Flux through
an edge lying on the axis is exactly zero after revolution even for a
finite axial traction. This edge imposes symmetry of the approximated
physical fields and contributes no boundary rate. Face and cell samples
close to the axis still require their correct gradients and hoop stress.

Evaluate the regular coefficient $B$ directly in axis stencils, including
where a small radius would magnify reconstruction error. At the exact
axis use the regular limits, and enforce parity via the polynomial and
boundary contract. On stencils with positive radial clearance, a
well-resolved velocity can be divided by the actual point radius.
For the parity basis, take physical derivatives by the chain rule.
A radius floor or replacement by a planar cell center changes the
geometric balance or the regular limit. Numerical accuracy of this
design on boundary TRI and mixed cells remains a verification gate.
