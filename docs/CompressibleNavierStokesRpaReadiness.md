# Readiness of the historical RPA geometry for an explicit viscous pilot

NS-6B qualifies a projected wall and open-boundary path on small
representative grids. The stored 2,240-cell mapped QUAD topology
passes the read-only geometry and physical-gradient preflight.
The first RPA trajectory remains conditional on selecting and
documenting one internally consistent physical case. No RPA flow
solver was run in this stage.
[Open boundary qualification](CompressibleNavierStokesOpenBoundaries.md)
· [Geometry and stability qualification](CompressibleNavierStokesRpaGeometryQualification.md)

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
including $\rho,\rho u_x,\rho u_r,\rho E$, and no checkpoint
file. The existing exploratory driver can read and write Euler
checkpoints when matching data have been saved. A file belonging
to a different geometry, configuration or ambient assumption
needs a separate initialization decision.
[Historic exploratory conditions and initialization](AxisymmetricEulerRpaExploratory.md)
· [Existing exploratory driver](../verification/compressible/AxisymmetricEulerRpaExploratory.cpp)
· [Euler continuation contract](EulerContinuationCheckpoint.md)

## Reference case and physical inputs

Use the first historical 2,240-cell mapped QUAD layout as the
geometric target. The richer 1000 Pa layout is a comparison
artifact, not a way to reuse the first run's case identity.
The archived Euler driver has the smallest known footprint and
documents the available patches. Check the original geometry,
the private mesh dictionary, the eight boundary-group identities
and the cell-by-cell correspondence before accepting a geometry
for NS-RPA-1. The VTU does not contain patch definitions. A
preview or equal cell count does not establish a match.
[Historical exploratory driver](../verification/compressible/AxisymmetricEulerRpaExploratory.cpp)
· [Historical exploratory setup](AxisymmetricEulerRpaExploratory.md)

| Input | Provenance and status |
| --- | --- |
| Gas constants | Historical equivalent calorically perfect gas uses `gamma=1.177` and `R=414.2 J/(kg K)`. These imply $c_v=R/(\gamma-1)$ and $c_p=\gamma c_v$. No chemistry or composition model is implied. |
| Inlet | Historical static $p=1.1700$ MPa, $T=3343.5658$ K and $M=0.1508$ were converted by that EOS to approximately 1.185747 MPa total pressure and 3350.295 K total temperature, with direction +x. Use the existing total-conditions characteristic patch and select whether these values apply to the approved exploratory case. Reference mass flow is an observable. |
| Axis and solid patches | `axis` retains parity. `inner_wall`, `outer_wall` and `nozzle_lip` use the historical impermeable Euler pressure response with stationary viscous NoSlip. Each patch needs an explicit adiabatic or constant isothermal law, with temperature in K for the latter and compatible data at corners. |
| Ambient | The historical Farfield patches are `farfield_upstream`, `farfield_radial`, and `farfield_downstream`. The first run used a static 300 K ambient at $10^{-4}$ Pa with the equivalent gas and the 1000 Pa archive is a different variant. The first density is about $8.05\times10^{-10}$ kg/m³. Select a documented boundary state and assess continuum applicability for that selection. |
| Transport | Approve a constant $\mu$ in Pa·s and $k$ in W/(m·K) for the model and range in question. No applicable constant pair is authenticated. If using a documented Prandtl number, $k=\mu c_p/Pr$ for this model; $Pr$ alone does not determine $\mu$. Record assumptions for both the hot nozzle fluid and the ambient. |

The hot-gas EOS does not establish transport validity, continuum
applicability, or equivalence to the real exhaust. In particular
the documented near-space pressure raises a continuum question
that numerical admissibility cannot answer. Establish an actual
molecular/length-scale basis before treating that ambient as a
laminar continuum. Keep source provenance, model range, units
and the decision on wall thermal treatment with the run record.
[Historical boundary data and reference assumptions](RpaCompressibleBoundaryConditions.md)

## Initialization and export contract for NS-RPA-1

- On the same mesh the field can be initialized explicitly from
  `rho`, `rho_ux`, `rho_ur` and `rhoE` in the archived VTU.
  All 2,240 primary and 9,435 ambient-variant cell records were
  thermodynamically admissible with the archived EOS. Recomputed
  $p,T$ agree with the stored fields within $5.6\times10^{-16}$
  in relative error. ASCII density tokens had 14–17 significant
  digits after dropping zeros at the leading end. This is a
  serialization observation, not an independent accuracy proof
  nor a bitwise checkpoint contract.
- Within each inspected first/final VTU pair, point coordinates,
  connectivity, cell offsets and types have identical stored
  sequences. Check those sequences and the gas/units identity
  again against the actual target mesh. If cell order differs,
  require a unique cell map by vertex identity and oriented
  geometry. Region fields alone do not authenticate the patches.
  Neither inspected output folder supplies a checkpoint for this
  initialization. VTU conversion and restart history are separate.
- Keep an independently defined admissible conservative initial
  field as a second option. On a different grid, defer Euler-field
  transfer until a conservative projection protects volume
  inventories and admissibility. Do not copy by index or pass
  nearest-cell interpolation off as conservative.
- Treat any imported field as a new Navier–Stokes initial state.
  Reset time integration history, convergence/step counters and
  balance ledgers, then assemble the first residual and record
  its stage rates and limits. A slip-wall Euler field can start a
  strong NoSlip and thermal transient even when all cell means
  are admissible.
- The experimental pilot should explicitly select the mesh, patch
  groups, gas, transport, mechanical and thermal laws, seed
  provenance, spatial mode, flux, positivity policy, integrator,
  CFL, step and rejection caps, final time, output schedule and
  fresh archive path. Start with Rusanov, constant convective states
  and SSP-RK2, the projected viscous path and stage admissibility
  checks. Positivity contraction is applicable to reconstructed
  traces when a supported polynomial mode is selected. Record
  configuration, units, build ID, mesh/seed hashes, enabled
  controls, runtime limits, failure reason, accepted steps and
  actual stage limits.
- Before a trajectory, evaluate the initial convective, viscous
  and source rates with the exact selected patches, and report
  the limiting cells, finite step estimate and balance components.
  Start a bounded trajectory only after that check. Reject invalid
  states or boundary incompatibilities, and retain every accepted
  field and ledger preceding a rejection or stop.
- Use the existing cell-centered VTU export (conservative fields,
  $p$ in Pa, $T$ in K, $\rho$ in kg/m³, $u_x,u_r$ in m/s,
  velocity magnitude and Mach from the same EOS). Complement it
  with boundary-face IDs, patch names, revolved area, traction in
  N or traced stress in Pa, and signed outward heat in W for
  integrated faces or W/m² for point samples. Record physical
  gradient units (s⁻¹ or K/m). Compare Euler and Navier–Stokes
  on the identical geometry and ranges for like quantities;
  use a documented shared log scale for wide positive ranges.
  Mark wall stresses and heat-transfer plots exploratory.
  [Existing transient VTU and wall CSV](../verification/compressible/NavierStokesExplicitStudy.cpp)

## Availability matrix

| Component | Evidence | Status and remaining action |
| --- | --- | --- |
| Geometry and topology | Authenticated stored connectivity, positive distances and one connected component | Geometry accepted. Recover and authenticate the eight patch groups for the selected mesh. |
| Physical gradients and axis | Constant/parity reproduction on all stored meshes, independent smooth norms and short synthetic coupled tests | Usable on the selected topology. Retain the coarse exterior and first-ring diagnostics. |
| Diffusive step | Independent spectra with separately active thermal and momentum terms, skewed QUAD and hybrid controls | Applicable as an empirical estimate with constant convection, stage checks and actual coefficients. Audit limiting cells and the first step on the chosen physical state. |
| Mechanical walls | Projected gradient, NoSlip and geometric ledger tests | Numerically available for stationary walls. |
| Thermal walls | Exact normal insulation, isothermal boundary gradient and thermal spectrum | Numerically available. Physical law/data for the selected wall patches require a decision. |
| Inlet and Farfield | Uniform tests, flow direction tests, pulse and short coupled cases | Exploratory closure available. Authenticate physical in/out states and match the actual patches. |
| Physical data | Historical inlet/EOS and ambient documentation | Case selection, constant transport provenance and wall thermal model pending. |
| Initial state and admissibility | Archived arrays and EOS consistency, with no compatible checkpoint in either directory | Same-mesh initialization is feasible. Authenticate actual mesh order and decide seed, then validate the selected state. |
| Initial assembly and transactional checks | Full stage accounting and reject logic checked on synthetic fixtures | Implementation available. Frozen assembly on the selected inputs is a required NS-RPA-1 preflight. |
| Diagnostics and export | Existing VTU and face loads, phase-resolved logs in local archive | Export machinery available. Populate run metadata, controls and common scales in the experimental pilot. |

**Decision B.** The outstanding prerequisite is one approved and
traceable RPA case package, comprising the reference mesh and boundary
map, an ambient compatible with the intended continuum model, constant
transport and wall thermal data, and the matching seed. The first
assembly with that package is the acceptance gate for NS-RPA-1.
There is no demonstrated requirement to remesh the selected QUAD
layout. Short synthetic trajectories and local spectra do not qualify
long RPA runs, high-order reconstruction on that flow, or quantitative
heat-transfer and traction predictions.
