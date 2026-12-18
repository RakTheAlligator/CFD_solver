# Readiness of the historical RPA geometry for an explicit viscous pilot

NS-6 verified short closed transients on coordinate-aligned tensor
grids. A read-only audit of existing RPA mesh and flow artifacts
shows two independent blockers for a trajectory on the historical
layout. Its walls require a geometry outside the NS-5 tensor stencil,
and its inlet and ambient boundaries require open viscous contracts.
No RPA solve or remeshing was used to reach this conclusion.
[Explicit solver scope](CompressibleNavierStokesExplicitTimeIntegration.md)
· [Prepared wall scope](CompressibleViscousBoundaryConditions.md)

## Available geometry and snapshots

The maintained preview uses `cases/rpaNozzle/system/meshDict`
and `constant/geometry/engine.dxf`. The latter supplies the
meridional geometry. The case selects hybrid generation with a
base cell size of 0.01 m. The existing generator and preview
support mapped QUAD blocks and TRI transition or exterior regions.
The F4 documentation describes separate choices for ENGINE,
BAND, PLUME, FARFIELD and the connecting TRI region. Their mapped
QUAD cells follow the meridional geometry and do not form the
global coordinate-aligned tensor product required by NS-5.
The mesh audit documentation also records abrupt size transitions
near the throat and a small near-throat volume-to-area scale.
That scale alone supplies neither a convective spectral estimate
nor a diffusive time-step guarantee.
[Maintained mesh dictionary](../cases/rpaNozzle/system/meshDict)
· [RPA mesh generation](RpaNozzle.md)
· [Archived geometry controls](AxisymmetricEulerRpaF4.md)
· [Topology and axis-metric audit](RpaMultiblockPlume.md)

The local audit reads stored VTU connectivity. The shape ratio
below is squared longest edge divided by meridional cell area
for a QUAD, and divided by twice that area for a TRI. It is
a shape diagnostic distinct from the existing angular quality
or minimum axisymmetric cell scale.

| Stored artifact | QUAD | TRI | Cells with a vertex on the axis | Maximum shape ratio overall / axis cells |
| --- | ---: | ---: | ---: | ---: |
| Historical mesh preview | 6,114 | 1,536 | 310 | 7.46 / 3.96 |
| First local Euler run, final VTU | 2,240 | 0 | 167 | 18.18 / 3.92 |
| Local 1000 Pa variant, final VTU | 7,608 | 1,827 | 340 | 6.29 / 4.44 |

The 2,240-cell artifact is quadrilateral yet uses the historical
mapped wall geometry. Merely choosing QUAD leaves the coordinate
and stencil constraints unresolved. The 1000 Pa and first-run
artifacts represent different variants. Keep the case dictionary,
EOS, mesh numbering, boundary metadata and artifact together
during any later transfer. The two inspected historical output
folders contain iteration diagnostics and Euler VTU fields,
including \(\rho,\rho u_x,\rho u_r,\rho E\), and no checkpoint
file. The existing exploratory driver can read and write Euler
checkpoints when matching data have been saved. A file belonging
to a different geometry, configuration or ambient assumption
needs a separate initialization decision.
[Historic exploratory conditions and initialization](AxisymmetricEulerRpaExploratory.md)
· [Existing exploratory driver](../verification/compressible/AxisymmetricEulerRpaExploratory.cpp)
· [Euler continuation contract](EulerContinuationCheckpoint.md)

## Boundary and physical data compatibility

| Historical patch | Contract currently available | Work before using it with active transport |
| --- | --- | --- |
| `axis` | Axis and regular \(u_r/r\) in the closed explicit solver | Qualify first-ring and end/axis stencils on the selected mapped geometry. |
| `inner_wall`, `outer_wall`, `nozzle_lip` | Euler impermeability and experimental stationary NoSlip laws on tensor QUAD | Support physical normals, weighted moments and compatible mechanical/thermal data on sloping or curved segments. Check shear, heat flux, local rates and the new diffusive scale. |
| `inlet` | Euler `TotalConditionsInlet` | Define which viscous velocity/stress and thermal data enter the model and prove consistency with the incoming characteristic data. |
| `farfield_upstream`, `farfield_radial`, `farfield_downstream` | Euler `Farfield` with local normal flow regimes | Establish an explicit viscous open-boundary treatment with a compatible inflow/backflow state and traction/thermal closure. Qualify backflow, conservation and finite positive thermodynamic states. |

The historical exploratory inputs supply an equivalent calorically
perfect \(\gamma,R\) and derived stagnation conditions from
a static inlet state and Mach number. They are bookkeeping
for the existing equivalent-gas experiment. They do not determine
constant \(\mu\) and \(k\) for the hot product gas and the exterior,
the effective mixture law across their transition, or the wall
thermal model. Record the provenance and temperature/pressure
range of any transport coefficients. Use one mutually consistent
EOS and state definition for the chosen laminar exploration.
A separate continuum assessment is required for the very dilute
historical ambient. Choosing the documented 1000 Pa comparison
would specify a different case and retains its own physical
and mesh provenance.
[Available thermodynamic and boundary data](RpaCompressibleBoundaryConditions.md)
· [Historical ambient and model assumptions](AxisymmetricEulerRpaExploratory.md)

## NS-6B sequence

**A. Before any trajectory.**

1. Select one archived geometry and ambient variant with explicit
   thermal and transport assumptions. Preserve the DXF, topology
   evidence and existing outputs. If the required compatible mesh
   is a new derivative, record its mapping and quality separately.
2. Qualify a minimal physical-gradient and wall path on mapped QUAD
   with the required sloping/curved wall segments and axis corners.
   Select one real topology. If it contains a TRI transition,
   include that topology in the validation. A manufactured mapped
   mesh, followed by a read-only preflight on the selected grid,
   should check distance projections, conditioning, wall fluxes,
   integrated conservation and the adopted step scale near the axis
   and walls.
3. Qualify the required inlet and outlet/farfield closures in
   small tests with compatible thermodynamic traces and independent
   traction and heat balances. Establish expected subsonic,
   supersonic and backflow behavior for the selected patches.
   Preserve the Euler characteristic and impermeability contracts.
4. Choose an explicit initialization route. The shortest route uses
   a documented admissible same-EOS conservative field and validated
   boundary data. A later Euler transfer can import vetted conservative
   fields after matching \(\gamma,R\), mesh identity, admissibility
   and boundary data. A remap requires conservative projection
   and revalidation. Both transfers are **initialization** of a
   different model, with new time bookkeeping and ledgers. VTU
   geometry and field arrays alone do not authenticate restart history.
5. Assemble one frozen coupled residual before stepping. Check
   wave/transport scales and boundary orientation, smallest
   admissible positive step, separate ledgers and storage of accepted
   fields. A future short driver should enforce bounded steps/rejects
   and an elapsed-time guard with independent output paths.
   Keep the existing VTU and separate wall CSV for a matched
   Euler/Navier–Stokes visualization when qualification permits it.

**B. Before a long trajectory.** Characterize step feasibility near
the small cells and hot/cold interface, iterate on wall accuracy
and boundary sensitivity, and retain representative accepted state
and provenance. Establish persistent reproducibility for long runs.
The short closed-tube timings give no throughput estimate for
the historical geometry.

**C. Before a quantitative physical comparison.** Check continuum and
laminar applicability, wall thermal data, transport/thermochemical
assumptions, initialization sensitivity, resolution and boundary
independence. Use staged comparisons with a documented Euler
reference and independent physical data.

**D. After the first exploratory visualization if beneficial.**
Viscous LU-SGS, turbulence closures, full user configuration and
a viscous checkpoint format can follow the qualified explicit
pilot. A visualization can illustrate a selected model while
physical validation and accuracy qualification remain separate.

NS-6 therefore ends at the closed-domain solver and the read-only
RPA compatibility assessment. The priority for the next mission is
the smallest shared-boundary and mapped-geometry qualification that
passes item A, with the historical RPA results kept as reference.
