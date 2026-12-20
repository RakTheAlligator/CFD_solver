# Variable molecular transport on the regular axisymmetric annulus

## Decision B

NS-9 qualifies the **frozen variable-viscosity and variable-conductivity
pilot** on a regular off-axis QUAD annulus. Each law passes separately.
The pilot retains the positive-temperature guards, fixed coefficient
reduction, historical step estimate with sampled coefficients, and
transactional constant-history and rejection controls.

The short coupled trial reaches the common time and conserves the
integrated manufactured balances. It fails its predeclared first-layer
temperature refinement criterion for both constant and variable
transport. The coupled driver and its signed attribution remain
archived. The qualification covers neither curved meridional walls
nor near-axis, deformed or mixed cells, open boundaries, discontinuities
or multicomponent mixtures. The production implementation,
configuration and checkpoint formats are unchanged.

## Site contracts

The gas remains calorically perfect with \(R=1\), \(\gamma=1.5\)
and \(c_v=2\) in the fixture units. The velocity and thermal
variables use the historical physical affine WLS fit in
\((x,r)\), applied to decoded conservative volume averages,
the historical tensor-wall polynomial moments, and two-point
revolved face quadrature. There is one shared trace and gradient
on each interior face. On this smooth aligned mesh, Taylor
expansion of the means and the symmetric interior reconstruction
suggests second-order interior trace accuracy. The wall gradient
and its resulting cell residual are measured separately.

| Site | Temperature passed to a variable law | Active coefficients and measure |
| --- | --- | --- |
| Internal face Gauss point | Shared reconstructed trace | One \(\mu\) for traction and work, one \(k\) for heat, \(2\pi r\,ds\) |
| Isothermal radial face Gauss point | Prescribed \(T_w\) | \(\mu,k\); the temperature gradient comes from the tensor wall closure |
| Adiabatic end face Gauss point | Wall closure's owner trace | \(\mu\) for traction; zero Fourier heat without evaluating \(k\) |
| Hoop source Gauss point | Reconstructed cell temperature at that point | \(\mu\) only, \(2\pi\,dx\,dr\) |
| Diffusive step estimate | Samples already evaluated in that assembly | Reuse the largest active sampled \(\mu,k\); no extra calls or center surveys |

The verification laws are
\[
k(T)=0.5\,(T/3),\qquad \mu(T)=0.25\,(2T/3-1),
\quad 2\,\mathrm K\le T\le 5\,\mathrm K .
\]
The reference temperature in each ratio is 3 K. The leading
coefficients carry units of W/(m K) and Pa s respectively.
This closed synthetic domain makes both laws strictly positive
and lets the two effects vary independently. A fixed coefficient
may be zero to disable its contribution. The pilot also tests
variable-law callbacks that return the historical constants.

Before calling a variable law, the guard rejects nonfinite,
nonpositive and outside-domain temperatures. It reports the law,
site, face or cell ID, local quadrature ID, stage and temperature.
An invalid positive-domain callback result is a structural
error with the same context. The finite positive mean and
physical-gradient contracts remain those of the numerical
kernels. There is no clipping. The counters prove that invalid
temperatures never enter either law, and check the number of
active calls per site on a four-by-four annulus. The disabled-law
and insulated-face paths are checked separately.

The accepted, Euler-stage and candidate buffers have distinct
ownership. The candidate must complete both Euler updates,
the gas checks and the final assembly before swapping the
accepted buffer and updating time or the integrated ledger.
A controlled uniform heating test rejects at hoop cell 0,
quadrature 0, in the first SSP-RK2 stage at \(T=3.06\) K for
a deliberately restricted law. The accepted state, time and
balance stay identical. Halving \(6\times10^{-5}\) s to
\(3\times10^{-5}\) s succeeds. An invalid coefficient remains
a structural failure and bypasses the recoverable temperature
handler.

## Analytical cases and discrete references

Velocity traction is \(\tau n\), viscous work is
\(u\cdot\tau n\), and Fourier heat leaving the fluid is
\(Q_f=\int -k(T)\nabla T\cdot n\,dA\). Each integrated
internal contribution is added to the owner and subtracted
from the neighbour. The energy face contribution is work
minus outward heat. The radial geometric source is
\(-2\pi\int_K \tau_{\theta\theta}\,dx\,dr\). Stokes and Fourier
constitutive kernels are reused by the pilot at the evaluated
coefficients. The cell unit-strain hoop source in particular
consumes viscosity at the source quadrature point.

In the radial equilibrium witness the fluid is at rest on
\(0.3\le r\le 1.3\), with wall temperatures 3 and 4 K and
adiabatic ends. With viscosity off,
\[
T^2=9+B\log(r/0.3),\qquad B=7/\log(1.3/0.3).
\]
The analytically integrated heat rates are
\(+\pi (0.5)B/3\) on the inner radius and its negative on
the outer radius. The conductive divergence vanishes.

The smooth witness builds on the verified NS-5 annular
field. With \(f=x(1-x)\) and
\(g=(r^2-0.09)(1.69-r^2)\), use
\[
\rho=1+x/5+r^2/7,\quad u=0.4fg,\quad v=0.25rfg,
\quad T=3+4.8 f^2g .
\]
It has no slip at the solid walls, isothermal radial
faces at 3 K, adiabatic ends and nonzero conductive
divergence, traction, internal work and hoop stress. The
four primary modes are constant, variable \(k\) with fixed
\(\mu\), variable \(\mu\) with fixed \(k\), and both variable.
Two additional modes turn off the other coefficient to
isolate the conductive and viscous effects. The four
primary residual and flux ledgers superpose at roundoff
on the same state.

The independent continuum reference differentiates the
variable coefficients. Writing \(S=\tau/\mu\) for the unit
viscosity stress tensor, viscous momentum adds
\(S\nabla\mu\) to the constant-coefficient divergence at
the local viscosity. Energy adds the associated work
\(\mathbf u\cdot S\nabla\mu\) and includes
\(k\Delta T+k'(T)|\nabla T|^2\). The vector radial
Laplacian and circumferential terms retain their
cylindrical form. The **numerical** operator computes
coefficient variation through the shared fluxes and
hoop quadrature. It has no additional explicit derivative
source. A separately integrated cell divergence is checked
against the reference face and hoop integrals before
evaluating the discrete errors.

Initial conservative means use independent revolved
cell quadrature and are cross-checked against composite
tensor quadrature. References apply one and two
nine-point panels on the face parameter and on each
coordinate for the tensor cell integral. The checks
separate reference sensitivity from native scheme
quadrature. Signed errors are kept before aggregation.
Face comparisons divide by revolved area and weight the
squared error by area. Cell comparisons divide by
revolved volume and weight by volume, including the
meridionally integrated hoop rate. The report's core
excludes cells sharing a wall; the first layer includes
the radial walls and end caps. Two observed orders and
the maxima are available per quantity in the archive.

## Frozen spatial qualification

The acceptance criteria were recorded after the coarse
pair and before evaluating N=32. The expectation is
second-order interior heat and traction on this smooth
tensor grid, approximately second-order core viscous
rates and hoop from the fitted gradients, and broadly
first-order first-layer rates. Dividing a boundary
flux error by the cell width can reduce its order. The
steady log witness's wall rate tends to its exact
signed value, with its fitted cell rate expected to
differentiate the equilibrium flux only asymptotically.
Analytical samples on the native source quadrature add
a check of the coefficient's evaluation location, without
the WLS error. Wall work and adiabatic heat are exact
zeros and have no fitted error order.

| Fitted independent witness | N=8 RMS | N=16 RMS | N=32 RMS | Orders |
| --- | ---: | ---: | ---: | ---: |
| Equilibrium inner heat per area | 2.649e−2 | 5.856e−3 | 1.037e−3 | 2.18, 2.50 |
| Equilibrium outer heat per area | 3.388e−4 | 3.375e−5 | 3.799e−6 | 3.33, 3.15 |
| Equilibrium first-layer energy rate per volume | 9.435e−2 | 5.097e−2 | 2.432e−2 | 0.89, 1.07 |
| Pure conduction core energy rate | 2.942e−2 | 7.218e−3 | 1.801e−3 | 2.03, 2.00 |
| Pure conduction first-layer energy rate | 9.620e−2 | 5.518e−2 | 3.378e−2 | 0.80, 0.71 |
| Pure viscosity core radial rate | 5.544e−3 | 1.484e−3 | 4.394e−4 | 1.90, 1.76 |
| Pure viscosity first-layer radial rate | 3.087e−2 | 1.859e−2 | 1.139e−2 | 0.73, 0.71 |
| Pure viscosity core hoop | 1.161e−3 | 2.889e−4 | 7.215e−5 | 2.01, 2.00 |
| Pure viscosity core radial traction per area | 1.338e−3 | 3.464e−4 | 8.943e−5 | 1.95, 1.95 |
| Pure viscosity first-layer internal work per area | 5.020e−5 | 1.766e−5 | 5.315e−6 | 1.51, 1.73 |

At N=32 the equilibrium wall rates are +2.49760145 and
−2.49958691 versus +2.49955587 and −2.49955587. The net
outward heat error is −1.98545e−3; the cell-energy ledger
balances that heat. The smooth wall results support more
limited orders. For the outer heat flux the observed orders
are 1.06 and 1.00, and for outer radial traction they are
1.30 and 1.06. The constant smooth first-layer energy
rate has last order 0.71 as well. The native N=8 pointwise
viscosity check gives a hoop error RMS of 3.38e−7. Using
only center temperatures in the same integrand gives
5.98e−5; freezing viscosity gives 1.00e−3. These targeted
substitutions separate this result from the fitted gradient
errors.

## Time evidence and limit of qualification

The constant callback path gives bitwise agreement with
the production constant operator for the integrated residual,
all faces, signed boundary loads, hoop, step limits and
three short SSP-RK2 steps. In the variable step estimate,
the geometric conductance from the tensor historical rule
is multiplied by
\(\max(4\mu_{\max}/3,k_{\max}/c_v)/\rho_{\min}\).
The same wall factor and added hoop geometrical scale remain.
This uses the actual evaluated sites and conservatively
maximizes over the sampled coefficients. It is an empirical
estimate for the higher-order reconstruction stencil.
On the small equilibrium annulus, the hot wall has
\(k=0.666667\) versus a largest decoded cell value near
0.657. The site-aware estimated diffusive step is
0.00196599 s versus 0.00199583 s from centers. A centered
finite-difference Jacobian of the whole fitted scalar
diffusion operator gives a linear SSP-RK2 spectral step
of 0.0368861 s. This check is evidence for one frozen scalar
state, not a stability bound for the coupled method.

The archived coupled trial uses the existing first-order
Rusanov Euler assembly, the same conservative initial
averages and the frozen viscous pilot. Independent stationary
manufactured forcing is the negative of the volume-integrated
analytical convective and viscous rates, using the law for
each comparison. The common time is \(1/1024\) s and the
common step \(1/65536\) s. Temperature errors compare the
same EOS decoding of numerical and exact conservative
means. No steps are rejected and the largest integrated
closure defect is 3.97e−15. Across the accepted variable
runs, the final decoded temperatures are between 3.000027
and 3.191235 K. At N=32 the signed boundary heat and summed
hoop rate are 3.09716 and −0.035787 in fixture units.

| Coupled RMS | N=8 | N=16 | N=32 |
| --- | ---: | ---: | ---: |
| Variable, global energy | 1.191e−3 | 7.616e−4 | 5.097e−4 |
| Variable, global temperature | 3.671e−4 | 2.514e−4 | 1.384e−4 |
| Variable, first-layer temperature | 3.450e−4 | 3.703e−4 | 2.865e−4 |
| Constant, first-layer temperature | 3.450e−4 | 3.705e−4 | 2.867e−4 |

The N=16 half-step maximum conservative-component difference is
6.57e−9. The failed first-layer pair occurs in both laws'
runs. An independent frozen diagnostic decomposes the
temperature rate at the initial exact mean state. At N=8/16
for the variable run, the convection-only first-layer RMS
is 0.3759/0.4348, while the viscous part decreases from
0.03852 to 0.02196. In a fixed physical band of width 0.125
the convective RMS already decreases, from 0.3759 to 0.3506.
The changing layer and the historical convective spatial
error dominate the failed comparison. The N=8/16 pair with
constant transport suffices to reproduce it. This does not
identify a local implementation defect in the variable laws.
A subsequent coupling study needs the first-layer
criterion on a configuration with an independently
qualified convective wall error, while retaining the
separate coefficient and quadrature contracts.

The isolated N=16 frozen cost was 384 microseconds per
assembly for constant and 394 for variable transport in
nine alternating timed batches. The observed batch ranges
were 382–631 and 393–592 microseconds. The comparison
includes decoding, gradients, faces and sources and excludes
preparation; the small difference is within overall
observed dispersion.

## Reproduction

Build the optional `cfd_variable_transport_study` target with
`BUILD_VERIFICATION=ON`, then use `controls`, `coarse`,
`spatial`, `stability` and `costs`. The maintained
`axisymmetric_variable_transport_qualification` CTest
runs the independent guards and historical reduction.
The [verification archive](../output/verification/ns9-variable-transport.uAVD54os/README.md)
contains the executed commands, signed rows, criteria,
norms, experimental coupling patch, build logs and
preservation proof.
