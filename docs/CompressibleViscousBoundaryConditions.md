# Stationary viscous and thermal boundary conditions

NS-5 adds closed stationary walls to the experimental frozen
axisymmetric Navier–Stokes operator at the NS-4 reference 59ec90c.
A caller supplies an explicit mechanical/thermal patch law and
assembles a spatial rate on a prescribed state. The user application
continues to assemble Euler. The first measured families are regular
aligned tensor QUAD annuli and tubes. Slip for viscous flow, open
viscous boundaries, moving walls and time integration remain outside
this interface.

## Physical data and convective flux

Each patch is either **Axis** or a fixed **NoSlip** wall. Fixed walls
carry an independent thermal choice.

| Law | Imposed trace or flux | Data retained at the wall |
| --- | --- | --- |
| NoSlip | \(u_x=u_r=0\) | Physical velocity gradients and stress traction. The velocity derivatives along the wall are zero. |
| Adiabatic | \(q_n=-k\,\partial_n T=0\) | For positive \(k\), impose \(\partial_n T=0\) and retain the sampled tangential gradient. Temperature is represented by the unlimited owner polynomial. |
| Isothermal | Static absolute temperature \(T_w>0\) | Compute the normal derivative using \(T_w\) and cell data. The tangential derivative of the constant wall temperature is zero. |
| Axis | Odd \(u_r\), even \(u_x,T\) | The existing parity polynomial supplies the axis limit. There is no wall sample or flux at zero revolved area. |

The closed path pairs each solid patch with the existing Euler
`SlipWall` flux and each axis patch with `Axis`. The Euler wall
closure applies its exact normal Riemann pressure to the reconstructed
interior state, with zero mass flux and zero convective energy flux.
There is no imposed wall pressure, normal pressure derivative or
density. The pressure in the numerical flux is a traction
approximation, and static \(T_w\) supplies thermal data only. The
stagnation-temperature convention in compressible gas tables describes
a different thermodynamic quantity. The Euler flux, its limiting and
MeanVariance path retain their behavior. The physical gradient
calculation uses independent unlimited data. Wind-US documents the
same mechanical and thermal types, while its optional pressure
gradient treatment illustrates a separate numerical decision.
[NASA Wind-US boundary conditions](https://www.grc.nasa.gov/www/winddocs/user/bc.html#ViscousWall)
· [NASA Wind-US heat transfer](https://www.grc.nasa.gov/WWW/winddocs/user/physical.html)
· [NACA Report 1135, notation and perfect gas relations](https://www.grc.nasa.gov/www/k-12/airplane/Images/naca1135.pdf#page=5)
· [Existing Euler wall pressure law](../src/compressible/boundary/EulerSlipWallFlux.cpp)

## Traction, heat and integrated rates

The normal \(n\) points out of the fluid. The boundary contribution to
the fluid momentum rate is \(-p_{\rm num}n+\tau n\). Its negative is
the force the fluid exerts on the wall. The two components exposed
by `wall_load` are **pressure on the fluid** and **viscous traction
on the fluid**. The first uses the actual integrated Euler flux from
a caller-owned trace. The second uses the stored viscous face ledger.
An axisymmetric radial entry is the integral of a local radial
component over the surface of revolution. The vector integrals
of the radial directions cancel azimuthally in three dimensions.
An axial component directly gives an axial force.

The outward heat-flux density \(q_n=-k\partial_nT\) has units
\({\rm W\,m^{-2}}\). A positive integrated value
\(Q_{\rm out}=\int q_n\,2\pi r\,ds\) is power leaving the fluid.
The integrated energy rate uses \(-Q_{\rm out}\), since
\(\boldsymbol u_w\cdot\tau n=0\) exactly on a stationary wall.
The traction can remain nonzero. The integral of interior
stress work transfers energy across control-volume faces.
With \(k=0\) the heat rate is identically zero for either thermal
choice. The supplied isothermal temperature must still be admissible
when the wall is configured. The cell conserved means remain fixed
throughout the assembly.

Each internal face uses one shared NS-4 viscous flux. Solid wall
traction and heat use the same two-point quadrature and the same
integration and residual accumulation as the rest of the operator.
The viscous radial contribution includes
\(-\int \tau_{\theta\theta}\,2\pi\,dx\,dr\), and the pressure
source still belongs to Euler. These are meridional measures.
There is no additional energy source from viscous dissipation
in the total energy equation. At the axis,
\(\lim u_r/r=\partial_r u_r\), hence
\(\tau_{rr}=\tau_{\theta\theta}\) and \(\partial_r T=0\) for the
regular profiles. Axial velocity on the axis is supplied by the
regular even polynomial.
[NS-4 sign and balance contracts](AxisymmetricViscousFluxAssembly.md)
· [Cylindrical formulation](AxisymmetricCompressibleNavierStokes.md)
· [Constitutive laws and regular limit](AxisymmetricViscousConstitutiveLaws.md)

## Prepared gradients and corner contracts

`AxisymmetricViscousWalls` owns the coefficient tables for the
wall quadrature points. The `AxisymmetricViscousOperator` wall
constructor also prepares the NS-3 interior/source gradients,
using real-cell rows. A separate analytic-sample constructor
retains the NS-4 verification path. The historical NS-4 WLS
value-row method remains a diagnostic comparison. The production
wall fit uses the typed boundary value directly in the normal
derivative. At adiabatic faces the normal thermal contribution
is eliminated from the sampled gradient, while its tangential
component comes from the same existing WLS field. For the
axis-aligned normals this makes \(q_n\) exactly zero. The sampled
owner temperature must satisfy the existing positive finite
point-state contract. The formulation does not require prescribing
a temperature for this Neumann condition.

Setup validates patch coverage, physical temperature, tensor
connectivity, external wall location, stencil size and conditioning.
The polynomial method requires at least three intervals in both
directions. The independent physical WLS fit retains its own
rank requirements. Different isothermal temperatures meeting at
a mesh vertex are rejected. Adiabatic–isothermal and compatible
isothermal corners are accepted, with each open face taking its
own normal and thermal law. The axis has zero face measure
and a distinct parity condition. Finite-volume rates use Gauss
points inside the segments rather than the corner vertices.
Regular corner fields are checked in the frozen MMS. A singular
corner can have different accuracy and stability. Reversing
cell and patch numbering preserves the integrated assembly within
the stated comparison tolerance.

The setup accepts complete coordinate-aligned tensor grids,
including some nonuniform spacing. The science scope is narrower
than this geometry contract. The regular tube and annulus are the
qualified families. A moderately stretched straight tube is a
supplementary comparison. General TRI, hybrid and curved meshes
remain outside this wall implementation. The NS-3 analysis and
Mavriplis–Thomas results both motivate separate tests for gradients
on strongly stretched curved grids.
[Mavriplis and Thomas, NASA/CR-2003-212683](https://ntrs.nasa.gov/citations/20040070704)
· [Interior face gradients in VULCAN-CFD, §3](https://ntrs.nasa.gov/api/citations/20200002672/downloads/20200002672.pdf#page=9)

## Use from a spatial driver

Create a `ViscousWallConfiguration` with a patch-indexed array of
`ViscousAxis` and `NoSlipWall` values. A `NoSlipWall` takes
`AdiabaticWall` or `IsothermalWall{temperature}`. The geometry
must match the Euler mesh. Select `PolynomialMoments` for the
high-order wall derivative or `OneCell` for the inexpensive
comparison. Fitted wall assembly takes empty analytic boundary
spans. The caller can supply a preallocated
`EulerSpatialAssemblyTrace` to `assemble_frozen_compressible`
when wall pressure loads are required. The viscous wall ledger
and the trace must represent the same successful assembly of the
same state. Pressure and viscous load diagnostics read these
ledgers without recomputing the stress or the Riemann problem.
The rate returned is integrated, in the existing update convention.

The disabled-transport path does no viscous assembly and
allocates no viscous workspace. It returns the accepted Euler
assembly storage. The library stores no extra wall fields in
the historical Euler solver. Production configuration and
checkpoint support belong to later phases.

[Wall API](../include/cfd/compressible/viscous/AxisymmetricViscousWalls.hpp)
· [Frozen spatial composition](../include/cfd/compressible/viscous/AxisymmetricViscousAssembly.hpp)
· [Wall gradients, data representation and measured costs](CompressibleWallGradientQualification.md)
