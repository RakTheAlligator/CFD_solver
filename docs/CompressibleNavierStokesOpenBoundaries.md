# Experimental open viscous boundaries

NS-6B adds open boundaries to the experimental explicit axisymmetric
Navier–Stokes solver. The inviscid operator still supplies its original
Rusanov interior flux, characteristic inlet and outlet closures, exact
Riemann Farfield flux and impermeable wall pressure. Navier–Stokes obtains
the conservative state and outward normal Mach of the actual boundary flux
evaluation. With reconstruction it uses the same two Gauss points as the
viscous operator. With constant convective states, geometry, interior state
and prescribed data are constant along each straight face. The one
historical flux evaluation then supplies the trace at both viscous points.
The reconstructed single-surface-center rule is rejected on this path.
Trace storage is enabled only with active transport and open patches. Each
transactional assembly owns its traces. Zero transport follows the
historical Euler path, including its original boundary options.

## Physical closure

Let $q$ denote a physical velocity component or temperature,
$q_P(x_f)$ and $\nabla q_P(x_f)$ the owner polynomial sampled at a
Gauss point, and $d_n=(x_f-\bar x_P)\cdot n>0$. The bar denotes the
axisymmetric volume barycenter and $n$ is the outward unit normal.
The distance is constant along a straight edge. The Dirichlet correction is

$$
\partial_n q_f = \nabla q_P(x_f)\cdot n+\frac{q_f-q_P(x_f)}{d_n}.
$$

It is exact for a compatible, exactly reconstructed polynomial with exact
point data. For an approximate polynomial, the face value error enters the
gradient divided by $d_n$. Highly oblique or thin cells can amplify that
error. The correction does not imply second-order wall stresses.

| Viscous patch | Euler partner | Velocity and temperature law |
| --- | --- | --- |
| Axis | Axis | Axis parity and regular $u_r/r$; the face has zero revolved area. |
| Stationary NoSlip | SlipWall | Zero wall velocity, velocity tangential derivative and wall hoop strain. The temperature is constant on an isothermal patch or has zero outward normal derivative on an adiabatic patch. |
| Inlet | TotalConditionsInlet or SupersonicInlet | For a negative trace normal Mach, use velocity and temperature decoded from the Euler boundary state as Dirichlet data. Retain the owner's tangential derivatives. |
| Outlet | PressureOutlet or SupersonicOutlet | For nonnegative trace normal Mach, retain the owner's tangential gradients and set the three normal derivatives to zero. Use its extrapolated velocity for viscous work. |
| Farfield | Farfield | Select the same incoming or outgoing diffusive law at each point, using the sign of the actual Euler trace. Zero is treated as outgoing. |

Total pressure, total temperature and direction constrain the characteristic
subsonic inlet; the static thermodynamic data follow from that closure.
There is no second prescription for static pressure or density on the
viscous side. The supersonic inlet uses its full Euler state. The outlet
law is an extrapolation for flows with small normal gradients at the
computational boundary. The imposed zero normal Fourier flux does not
imply zero traction or work. There is no model here for an arbitrary
outlet backflow or reversal at a prescribed inlet. Unsupported flow
directions raise an explicit compatibility error. A Farfield face can
switch direction at different points or stages. An inward boundary state
at an axis corner must be compatible with radial parity. The current
pairings reject unsupported types, including mass-flow inlets and
transmissive outlets under active open transport.

These are simplified viscous closures used with the existing Euler
conditions. Poinsot and Lele derive viscous characteristic relations for
the coupled system. Their analysis motivates treating diffusion and
reflection explicitly; the present code does not implement their NSCBC
system. Wind-US likewise distinguishes the available characteristic
information and the local normal flow direction. Those references
cannot establish nonreflection for this discretization.
[Poinsot and Lele, JCP 101 (1992)](https://www.sciencedirect.com/science/article/pii/0021999192900462) ·
[NASA Wind-US boundary conditions](https://www.grc.nasa.gov/WWW/winddocs/user/bc.html)

## Conservative accounting

At every advancing stage the integrated outward convective flux is
kept separately from traction $\tau n$, mechanical work $u\cdot\tau n$
and Fourier flux $q_{\rm heat}\cdot n$. The outward total energy rate is
the convective enthalpy flux minus work plus outward heat. Viscous mass
flux is zero. The radial ledger includes both the geometric pressure
source and the viscous hoop source. Internal convective and viscous
face rates each cancel once between owner and neighbor. SSP-RK2 uses the
arithmetic mean of the two advancing-stage rates; a candidate assembly
is checked before committing the new state. Rejected trials do not
replace accepted fields, time or stage ledgers, while rejection counts
remain observable.

## Qualification

The test suite checks uniform subsonic and supersonic through-flow,
exact agreement at zero transport, analytically prescribed normal and
tangential gradient components, nonzero outlet shear, explicit reversal
errors and the Farfield direction switch. The short coupled cases have
axis, a curved NoSlip adiabatic wall, a total-conditions inlet and a
pressure outlet. Initial uniform axial flow is admissible and starts a
wall transient. With Rusanov, SSP-RK2, CFL 0.35, $\mu=0.015$ and
$k=0.032$ in the synthetic units, they advance to $t=0.025$.

| Grid and convective reconstruction | Cells | Accepted / rejected | Minimum density / pressure | Integrated viscous work / outward heat |
| --- | ---: | ---: | ---: | ---: |
| Mapped QUAD, constant | 81 | 13 / 0 | 0.9632 / 2.8525 | $9.05\times10^{-5}$ / $-1.22\times10^{-4}$ |
| Mapped QUAD, parity | 81 | 13 / 0 | 0.9577 / 2.8295 | $9.36\times10^{-5}$ / $-1.17\times10^{-4}$ |
| Mapped hybrid, constant | 122 | 27 / 0 | 0.9515 / 2.8221 | $1.10\times10^{-4}$ / $-2.27\times10^{-4}$ |
| Mapped hybrid, parity | 122 | 26 / 0 | 0.9399 / 2.7802 | $8.97\times10^{-5}$ / $-2.51\times10^{-4}$ |

Heat comes from the open boundary; the adiabatic solid contributes
exactly zero normal heat. The largest cumulative mass, axial momentum,
radial momentum and total energy closure defects over all samples in
the two studies were $8.1\times10^{-16}$, $4.5\times10^{-16}$,
$1.6\times10^{-14}$, and $1.5\times10^{-14}$ in their respective
integrated units.

A second control uses a straight 40-by-4 QUAD tube with a Gaussian
entropy pulse. Initially $\rho=1+0.02\exp(-[(x-0.61)/0.085]^2)$,
$u_x=0.55$, $u_r=0$ and $p=3$. The independent inviscid
reference translates the density at speed 0.55, integrated over each
revolved cell. A finite Gaussian tail samples the boundary before and
after its center crosses at $t\simeq0.71$. The ambient Farfield
outside state is uniform. In the two active-transport controls
$\mu=0.01$ and $k=0.03$, the outside radial patch stays Farfield, and the
end faces use either Farfield or explicit inlet/outlet. All runs reach
$t=1.10$. The density RMS against translated inviscid means at $t=0.2$
is $7.32\times10^{-4}$ in Euler and $2.03\times10^{-3}$ and
$2.04\times10^{-3}$ with active transport. In the latter cases this
difference includes physical diffusion. The upstream pressure RMS
$x<0.4$ at $t=0.72$ is $8.13\times10^{-5}$ with Farfield and
$1.85\times10^{-4}$ with inlet/outlet. The pressure-equilibrated
inviscid pulse gives $8.28\times10^{-16}$ at that sample.
The viscous pressure signal includes thermoviscous generation and
boundary response; the experiment does not isolate a reflection
coefficient. The two active runs accepted 2,298 steps each without
rejection. The Euler control accepted 1,151 steps and recorded 850
CFL/trial rejections. Its historical stage controller uses a different
step estimate; these counts do not measure boundary reflectivity.

Use the mapped constant-convective path as the first exploratory control.
The short runs with parity reconstruction do not override the growing
modes found in a separate linearized test. More demanding flow
reversal, acoustic radiation, wall stress and heat-transfer accuracy
remain separate qualification problems.
[Geometry and stability qualification](CompressibleNavierStokesRpaGeometryQualification.md)

## Local evidence and commands

The local archive `output/verification/navier-stokes-rpa-readiness.6n5r5DfM/`
contains the CTest/SSP-RK2 logs, case formulas, raw ledgers and reproduction
scripts. In GCC Release on the local workstation, the 81-cell constant
duct used 145,392 bytes of reported transport workspace, including both
trace buffers. One instrumented run of 27 assemblies spent about 2.0 ms
in the viscous path, 0.013 ms on step-limit evaluation and 0.48 ms
in the Euler boundary flux calls. These counters have different scopes.
A separate allocation probe counted zero calls to the interposed C/C++
allocation entry points during 32 unrejected steps, for both the mapped
81-cell open path and the closed tensor control. The observed mean step
times were 0.27 and 0.19 ms respectively in that short run. The two
configurations differ in geometry, boundary treatment and state.

~~~sh
a=output/verification/navier-stokes-rpa-readiness.6n5r5DfM
bash "$a/build.sh" release 8 cfd_navier_stokes_open_boundary_tests
bash "$a/build-probe.sh" trajectories
timeout -k .3s 20s "$a/trajectories"
~~~
