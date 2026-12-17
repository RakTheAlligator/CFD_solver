# Axisymmetric viscous constitutive laws

NS-3 supplies pointwise stress, viscous dissipation and Fourier heat
flux for a laminar Newtonian, calorically perfect gas with no swirl.
The functions take physical derivatives and the validated
[`ConstantMolecularTransport`](CompressibleThermodynamicsAndTransport.md).
Neither the tensor nor the heat law depends on a mesh, a numerical
flux or a convective limiter.

## Stokes stress and regular axis

For the physical derivatives
$a=\partial_xu_x$, $b=\partial_ru_r$, $c=u_r/r$, and
$s=\partial_ru_x+\partial_xu_r$,
the divergence is $\Theta=a+b+c$. The third diagonal strain is
present because the cylindrical basis rotates as the azimuth varies.
Under the Stokes hypothesis the bulk viscosity vanishes and the
second viscosity coefficient equals $-2\mu/3$. With
$\bar d=\Theta/3$,

$$
\tau_{xx}=2\mu(a-\bar d),\quad
\tau_{rr}=2\mu(b-\bar d),\quad
\tau_{\theta\theta}=2\mu(c-\bar d),\quad
\tau_{xr}=\mu s.
$$

Velocity derivatives have units s⁻¹, dynamic viscosity is in Pa·s,
and all four stress entries are in Pa. The tensor is symmetric, and
its trace is zero under the stated constitutive hypothesis in exact
arithmetic. Uniform axial translation has zero gradients and hoop
rate. Isotropic expansion $a=b=c$ produces zero deviatoric stress.
For $u_r=rB(x,r^2)$, the correct axis limit is
$c=B(x,0)=\partial_ru_r(x,0)$ and $s=0$ at the axis for regular
even $u_x$. Consequently $\tau_{rr}=\tau_{\theta\theta}$ and
$\tau_{xr}=0$ at the axis. The point law receives this already regular
kinematics. It performs no division by a sample radius.
[Rao and Lundgren, NASA-CR-203838, cylindrical appendix](https://ntrs.nasa.gov/citations/19970012796)
· [Weighted conservative derivation](AxisymmetricCompressibleNavierStokes.md)
· [Gradient parity contract](CompressiblePhysicalGradients.md)

## Local work and heat

The stress contraction in the internal-energy balance is

$$
\Phi=\tau:\nabla\boldsymbol u
=\tau_{xx}a+\tau_{rr}b+\tau_{\theta\theta}c+\tau_{xr}s
=2\mu[(a-\bar d)^2+(b-\bar d)^2+(c-\bar d)^2]+\mu s^2 .
$$

This equals $2\mu\|D-\bar d I\|_F^2$ for the symmetric strain
tensor $D$. It has units W/m³ and is nonnegative for $\mu\ge0$.
The kernel uses the squared form directly, avoiding cancellation
between stress and divergence terms when the deviatoric part is
small. It is an optional point diagnostic and is not added as
an energy source. In the total-energy balance use the conservative
stress work described in NS-1. In a discrete scheme pointwise
nonnegative dissipation alone does not establish an entropy estimate.

Fourier's law is $\boldsymbol q=-k(\partial_x T,\partial_r T)$
[W/m²]. An outward unit normal gives
$q_n=q_xn_x+q_rn_r$. The heat production of entropy at $T>0$ is
$-\boldsymbol q\cdot\nabla T/T^2=k|\nabla T|^2/T^2$
[W/(m³ K)] and is nonnegative. At a regular axis the radial
derivative of $T$ vanishes. For zero conductivity or a zero
temperature gradient the flux vanishes, and a zero viscosity
reduces the stress and dissipation to zero. The constitutive
kernels check the finiteness of input derivatives even with
a disabled coefficient. Wide intermediates and checked
conversion detect result overflow and positive/negative
nonzero results lost on conversion to double. These operations
use no clipping and no dynamic storage. The available range of
the extended intermediates is platform-dependent.
[Point kernels](../src/compressible/viscous/AxisymmetricViscousConstitutiveLaws.cpp)

## Independent checks

The unit tests use closed-form stresses for translation, simple shear,
isotropic dilation, axial extension and radial expansion. A separate
test differences a smooth Cartesian velocity lift along three
independent Cartesian axes, builds the full symmetric stress, and
projects it onto an oblique cylindrical frame. The comparison
includes the exact axis, $r=10^{-12}$, finite radii, and transport
coefficient scales from $10^{-120}$ to $10^{120}$. The normalized
comparison tolerance $2\times10^{-8}$ accounts for a centered
finite difference with step $2^{-16}$ and binary64 arithmetic.
It checks all projections and symmetry, the trace, stress work
and the sign and orientation of the heat flux. Additional tests
check nonfinite gradients and unrepresentable outputs.
[Constitutive tests](../tests/compressible/AxisymmetricViscousConstitutiveTests.cpp)

An independently differentiated nonpolynomial Cartesian lift in
the archive gives exact equality of the four stress components,
dissipation and Fourier flux with the cylindrical expressions.
The physical-gradient tests verify compatible volume means at
interior and boundary Gauss points on QUAD, TRI and mixed grids,
including analytical normal derivative rows, odd cubic radial
velocity and even quadratic radial dependence. The geometrical
study evaluates stress and heat errors from fitted fields instead
of comparing only analytic gradients. The stage does not qualify
viscous flux/source cancellation or full discrete entropy production.
[Symbolic check and validation logs](../output/verification/navier-stokes-gradients.W5FoJ5F8/README.md)

## NS-4 contract and qualification

For each internal quadrature sample, NS-4 can consume a common
physical face gradient with a single oriented normal. Compute
traction $t=\tau n$ in the meridional subspace and use
$\boldsymbol u\cdot t$ and $q_n$ with the sign convention
$F=F_c-F_v$. Compute the hoop term from the physical cell
polynomial at the source quadrature samples. Integrating shear,
heat and stress work uses the revolved face weights. Integrating
the hoop contribution uses $2\pi\,dx\,dr$. The new point laws and
gradient sample contracts do not add a face traversal to Euler.

The proof scope is a first experimental coupling on regular QUAD,
including the axis with parity. Near-axis stretching on curved
TRI can strongly amplify the bias from conservative-to-primitive
averaging, and the face and wall errors on hybrid meshes do not
establish second order. This supports decision C for geometry
qualification. NS-4 should isolate the exact-gradient and fitted
gradient cases before expanding the mesh scope. The NS-2 reserve on
platforms with a narrow `long double` exponent range is unchanged.
