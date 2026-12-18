# Numerical architecture

The compressible solver is a cell-centered, finite-volume axisymmetric Euler
solver for a calorically perfect gas without swirl. The incompressible SIMPLE
solver shares mesh and numerical infrastructure with it. The model equations,
boundary closure and solution controls are separate.

## Repository map

Planar SIMPLE and axisymmetric Euler share foundations and infrastructure.
Each owns its physical discretization and convergence controls.

| Layer | Location and contract |
|---|---|
| Math and fields | `include/cfd/math` provides geometry value types. `field` owns ordinary cell and face arrays and exposes borrowed views. Callers supply the matching index order. |
| Mesh | `mesh` owns nodes, cells, faces, connectivity and group IDs. `src/mesh/detail` validates and builds topology and geometric data for that storage. `meshing` prepares raw meshes from structured inputs, Gmsh and RPA geometry. |
| Geometry | `geometry` owns metric and moment calculations. Face projection gives an owner-oriented interpolation factor. Revolved geometry adds axisymmetric area and volume weights independently of thermodynamics. |
| Generic numerics | `numerics` contains WLS, cell-initialization transfer, mass-balance reduction, scalar limiters and `transport` operators. `linear_algebra` covers scalar sparse systems, Eigen patterns and linear solvers. |
| Incompressible | `incompressible/boundary` holds pressure-correction boundary data. `pressure_velocity` provides momentum response, Rhie–Chow, pressure-reference and correction. `spatial` provides momentum assembly, and `solvers` owns the SIMPLE iteration. |
| Compressible | `compressible` contains the Euler states, fluxes, boundaries, reconstruction, residual, update directions and monitors detailed below. |
| Configuration and applications | `input` parses the OpenFOAM-like dictionaries and the original SIMPLE inputs. `configuration` resolves typed Euler case options using the existing catalogue. `src/app` contains both production entry points and the mesh preview, with their initialization, reporting and publication. |
| File boundaries | `io` exports mesh and field data, logs numerical summaries and owns Euler checkpoint persistence. The application decides when to write. |
| Tests | `tests/{app,compressible,field,incompressible,io,mesh,numerics}` hold CTest software regressions and conformance fixtures. Common assertions and fixtures remain in `tests/support`. |
| Scientific verification | `verification/{compressible,incompressible,mesh,numerics}` groups drivers and case-specific reference code. `verification/common` holds analytical projection, convergence and error-reduction helpers. Analysis scripts stay with their scientific family. |
| Cases and documentation | `cases` preserves working-directory conventions for Poiseuille, backward-facing step, the two Euler tube examples and the tracked RPA inputs. `docs` preserves stable links to numerical qualifications and retained results. |
| Development | `tools` holds pinned installation and quality scripts, the CAD adapter and report and plot tools. The root build and style configuration and `.github/workflows` apply across the project. |

```mermaid
flowchart TD
    AP[Applications and resolved configuration] --> S[SIMPLE solver]
    AP --> E[Euler physical time and steady solvers]
    AP --> IO[File adapters]
    IO --> S
    IO --> E
    S --> I[Incompressible momentum and pressure velocity]
    E --> A[Euler spatial operator and update directions]
    I --> N[Generic finite volume and linear algebra]
    I --> G[Fields, mesh, geometry and math]
    A --> N
    A --> G
    N --> G
    T[Tests and verification drivers] --> AP
    T --> N
    T --> G
```

`cfd_core` still compiles the generic infrastructure and SIMPLE together.
`cfd_compressible` uses that library, including the shared field and mesh
infrastructure. Its checkpoint and CSV adapters remain in the established
target. The Euler configuration and application are separate consumers.
The experimental LU-SGS verification target, analytical support and
scientific drivers consume existing production interfaces. A future target
split is warranted if a separate consumer needs dependency isolation,
such as reusing transport without linking a solver.

### Shared numerical and SIMPLE contracts

Cell and face arrays follow global mesh IDs. An internal signed face
value is positive from owner to neighbor. A positive boundary value
denotes outward transport. `FaceFluxField` stores an integrated carrier
rate whose units come from the supplied model. `MassFluxBalance`
accumulates equal and opposite internal contributions without volume
normalization. A scalar finite-volume assembler uses the same face
orientation and the supplied coefficients and boundary data. Its
additive output belongs to the caller, which clears it for another
assembly and discards a partially written system after arithmetic
failure. Generic field views require compatible, disjoint storage where
the operation writes alongside its inputs.

The WLS gradient uses cell and neighbor coordinates with boundary
information. Its output has the units of the input field divided by
length. The Euler reconstruction uses its own revolved centroids,
weighted moments and parity representation. Joining these fits would
require an explicitly shared geometry and boundary contract and new
qualification. Scalar convection and diffusion, linear algebra,
field storage, topological checks and analytical verification norms
already provide reusable components. The planar face measure used by
SIMPLE and the revolved measure used by Euler serve different balances.

An assembled sparse system has a fixed mesh-derived pattern and a
numerical matrix and right-hand side. Reusable Eigen preparation and
workspaces own that sparse representation. Values and residuals carry
the units of the assembled equation. A reported linear residual
compares the solved equation with its RHS, independently of the
nonlinear convergence criterion. `CellFieldTransfer` is an
initialization-only mapping with the contract described below.

The SIMPLE solver uses prescribed velocity and physical pressure
fields, a matching pressure-correction boundary classification and
positive fluid properties. Momentum assembly supplies the provisional
velocity and algebraic response. The coupling family computes the
owner-oriented Rhie–Chow mass rate per unit depth, pressure response
and corrected velocity, pressure and mass flux. For a closed pressure
system the solver applies its existing zero pressure-correction gauge.
An imposed pressure boundary anchors the system through its closure.
Generic scalar boundary data and Euler characteristic conditions
represent separate physical contracts. The solver owns its persistent
iteration workspace, measures external continuity and physical momentum
and reports completed iterations. The caller owns the current fields,
which are modified during solving. An inner failure terminates the
iteration and the application preserves its publication contract.
[SIMPLE production contract](IncompressibleSimpleV1.md)

### Placement guide

| Component to add | Placement and first verification |
|---|---|
| Math operation or value type | `math` for small local operations, `linear_algebra` for equation systems. Test the invariant independently of a CFD case. |
| Field | `field` for generic storage or view, `compressible/state` or `incompressible/pressure_velocity` for physical quantities. Document ordering, ownership and units. |
| Mesh generator or geometry operation | `meshing` for raw generation and imports from Gmsh, `mesh/detail` for topology construction, `geometry` for metrics that consume geometry. Test orientation, degeneracy and indexing. |
| Gradient or interpolation | `numerics` or `geometry` for generic operations, otherwise the physical reconstruction or coupling family. Test reproduction on representative meshes. |
| Linear solver | `linear_algebra` for a general system, the governing method family for physics-specific approximations. Test the explicit residual contract. |
| Incompressible scheme or boundary | `incompressible` in the relevant family. Test prescribed data, balances and pressure gauge before the end-to-end case. |
| Compressible flux, limiter or boundary | Use the Euler family documented below. Put a genuinely scalar limiter function in `numerics/limiters`. |
| Software test, benchmark or script | Put unit and integration tests in the matching `tests` family and drivers and scientific analyses in `verification`. Use `tools` for cross-project development, reporting or installation. |

Use the owning family in C++ includes and the existing recursive checks
under `include`, `src`, `tests` and `verification`. CMake lists compiled
sources and test registration explicitly. Public case commands and CMake
target names carry across the migration. Scientific Python commands use
the family-qualified path, for example
`verification/compressible/analyze_axisymmetric_euler_discontinuities.py`.
Published scientific archives retain the paths of their recorded
revision. [Quality commands](QualityTooling.md)

## Compressible organization and dependencies

The public C++ headers live under `include/cfd/`. Source paths under
`src/compressible/` follow the same numerical families. The repository uses
lower-case directory names and underscores between words. Class names and
namespaces retain their established spellings. Implementation headers in
`src/` belong to selected translation units. Headers in a family's
`include/.../detail/` support composition in other units and focused
verification. They do not carry the same API expectations as a solver,
canonical state, or local flux entry point.

C++ consumers should update include paths to the owning family. For example,
`cfd/compressible/fluxes/EulerFlux.hpp` is the canonical flux header and
`cfd/compressible/solvers/AxisymmetricEulerSolver.hpp` is the canonical
physical-time entry point. The build uses a single header location for
each interface. File-based case and checkpoint interfaces are unchanged.

| Directory under `cfd/compressible/` | Ownership and responsibility | Dependencies and scope |
|---|---|---|
| `state` | `ConservativeField` owns the four arrays. `CaloricallyPerfectGas` evaluates one state and owns only gas parameters. The internal-energy calculation stays next to the EOS implementation. | Field storage and scalar arithmetic. Euler, with no axisymmetric dependency. |
| `fluxes` | Local physical flux, Rusanov, HLLC, HLLE, SLAU2, AUSM+-up, selected policy and result. Kernel-local side and Roe computations are shared in `src/compressible/fluxes/detail`. | States, EOS and a normal. Euler, with no mesh dependency. |
| `boundary` | Typed prescribed data and independent wall, characteristic and Farfield closures. Boundary data are owned by the spatial operator. | State, physical-flux infrastructure, boundary IDs and normal. The spatial operator enforces axis geometry. |
| `reconstruction` | WLS reconstruction owns geometry-derived coefficients and stencils. Caller owns the field-dependent coefficients. Geometry-only flux/source points live here because the fit, limiter, contraction and assembly use the same locations. | Axisymmetric metrics, moment geometry, connectivity and conservative means. |
| `limiters` | The compressible limiter owns compact bound stencils and regularization scales, and selects a scalar coefficient function. | Axisymmetric fit, quadrature and field. Generic scalar rule lives in `cfd/numerics/limiters`. |
| `positivity` | Selected policy and diagnostics, plus a contraction that modifies coefficients in place without retaining field data. | EOS, axisymmetric basis and control points. |
| `spatial` | Operator and persistent assemblies. It binds the interior kernel once, prepares and uses reconstruction, chooses boundary closures and integrates fluxes and sources. | Mesh, axisymmetric geometry, state and all local Euler components above. Internal to numerical assembly. |
| `solvers` | Physical time and local stationary solver. Each owns accepted and candidate fields, conditional work buffers, clocks or pseudo-steps and diagnostics. | Shared spatial operator. Steady uses the local monitor and optional update operators. |
| `pseudo_time` | Steady method identity, Scalar LU-SGS and the low-level block/scalar approximation and sweeps. Coefficients and work arrays persist. | Mesh topology, revolved geometry, accepted means and integrated RHS. The block direction is a verification experiment. |
| `residual_smoothing` | Implicit-Jacobi options and implementation. Owns graph, invariant weights and sweep arrays. | Mesh topology, volumes and integrated residual. |
| `monitoring` | Observations, scales, prior accepted fields and convergence windows. The local monitor is internal. The physical-time observer is an optional outer consumer of the transient solver. | Accepted solver state, physical residual and configured thresholds. |
| Root `EulerDiagnostics.hpp` | Shared value records for integrated quantities, residual summaries, timers and fallback counts. | Index and standard value types. |

The mesh and geometry layers own geometry or provide checked borrowed access.
`BorrowedMesh` requires the backing mesh to remain alive, at the same address
and with the same storage. A view over fields or work arrays does not extend
the owner's lifetime. Field layout and mesh ordering are explicit contracts.
Gmsh generation and topology construction stay outside the numerical loops.
`geometry/AxisymmetricGeometry` and `geometry/AxisymmetricReconstructionGeometry`
provide volume and moment calculations independently of EOS or Euler options.

`cfd_core` still contains generic cell and face storage, finite-volume
geometry, scalar transport, WLS gradients, sparse systems and the existing
SIMPLE implementation. The scalar limitation function can be used without
Euler. Incompressible pressure correction, Rhie–Chow and pressure-reference
logic belong to the pressure–velocity family. `cfd_compressible` depends on
`cfd_core`. `cfd_euler_configuration` and the applications compose the
solver and I/O. The checkpoint code knows the accepted state and parsing
format. Numerical components never read a dictionary or a checkpoint.

```mermaid
flowchart TD
    APP[Application and configuration] --> S[Physical and steady solvers]
    IO[Checkpoint and output adapters] --> S
    S --> A[Axisymmetric spatial assembly]
    S --> U[Local monitor, Scalar LU-SGS and IRS]
    A --> R[Reconstruction and quadrature]
    A --> L[Limiter and contraction]
    L --> R
    A --> B[Boundary closures]
    A --> F[Local interior fluxes]
    B --> F
    F --> E[Conservative state and EOS]
    R --> G[Axisymmetric geometry, mesh and moments]
    U --> G
    G --> C[Mesh primitives, fields and math]
```

The graph describes runtime composition. Some compile-time edges are wider.
The solvers own the spatial operator by value and expose a few detail
types for the accepted diagnostics. The local monitor implementation reads
steady state and option records declared in the solver header. That is a
source-level dependency back to the solver, with forward declarations
preventing a header cycle. Friends couple the limiter and positivity to
the parity basis. Farfield and the implicit Rusanov approximation access a
shared evaluation header in the flux implementation. The experimental
`SteadyExperiment` has a restricted friend attachment and consumes the
same residual. None of these edges require a dependency from a production
target to a verification target. Splitting the state/monitor records or
making the basis contract narrower can wait for an independent consumer.

The dictionary catalogue is generated by the configuration registry.
`fvSchemes` supplies common spatial choices, `fvSolution` controls the
regime and integrator, and `controlDict` controls initialization and output.
The resolved report, terminal and HTML all consume that configuration.
Existing option records and checkpoint identities stay in place.

## Contracts

### State, flux and spatial balance

The state order is `[rho, rho ux, rho ur, rho E]`. Units are
kg/m³, kg/(m² s), kg/(m² s) and J/m³. The EOS evaluates pressure,
temperature and sound speed from a finite state with positive density
and internal energy. Mathematical admissibility and representability in
the required arithmetic both matter. The owning field has fixed
cardinality and four contiguous arrays. Copies are explicit when needed
for initialization, accepted observations or owned continuation state.

An interior kernel receives two admissible point states, a unit normal
from left to right and the EOS. It returns one normal flux per unit
area, a nonnegative spectral bound in m/s and the applicable rescue
diagnostics. Equal states give the physical flux. Swapping the states
and reversing the normal negates the flux and keeps the bound.
Rotation changes the momentum flux as a vector. Flux units are
kg/(m² s), Pa, Pa and W/m². The same flux integral is subtracted from the
owner and added to the neighbor. The kernel does not mutate its inputs
or allocate on the normal path. Structural input errors are diagnosed
before model failures can invoke a rescue.

Rusanov uses symmetric dissipation. HLLC resolves its model contact,
can reject inadmissible model star states and defaults to `Reject`.
Its opted-in HLLE rescue handles `StarPressure` and `StarState`,
and propagates a failed rescue without a cascade. The result gives
the bound of the flux actually used. HLLE uses an enclosing two-wave
model and checks its intermediate state where applicable. These are
method-specific facts. A speed estimate supplies a step restriction
in the implemented discretization. A general nonlinear stability or
positivity guarantee for the fully discrete axisymmetric scheme
requires additional hypotheses. [HLLE verification](EulerHlle.md)
· [HLLC verification](EulerHllc.md)

SLAU2 splits pressure and convected transport and returns an acoustic
envelope with the same interface. It uses `Reject` on a model failure.
The user registry allows it for physical ForwardEuler and SSP-RK2, and
for stationary ForwardEulerLocal with smoothing `None`. Scalar LU-SGS
uses the SLAU2 residual only in its scientific comparisons.
[SLAU2 integration and limits](AxisymmetricEulerSlau2Integration.md)

The experimental AUSM+-up binding owns a validated numerical context.
The registry requires a reference Mach for transient ForwardEuler,
SSP-RK2 and steady ForwardEulerLocal with smoothing `None`, using
Constant or AxisParity. The two
diffusion coefficients use Liou's reference values in file-based cases.
The version 2 continuation identity records the formulation tag and
the entire flux context. Scalar LU-SGS with the AUSM+-up residual
remains available to stationary verification pilots.
[AUSM+-up integration](AxisymmetricEulerAusmPlusUpIntegration.md) ·
[Stationary qualification](AxisymmetricEulerSteadyAusmPlusUp.md)

With full revolution, $dV=2\pi r\,dx\,dr$ and
$dS=2\pi r\,ds$ on a meridional edge. The raw cell residual is the
integrated source minus outward integrated flux. Its units are kg/s,
N, N and W. The radial pressure source integrates a meridional-area
term proportional to $2\pi p$. Axis faces contribute zero integrated
area flux. The operator integrates the spectral bound over the same
nonzero faces, producing the denominator for local or global CFL
proposals. Volume normalization belongs to the update or the monitor.
An unavailable assembly supplies no residual diagnostic. Failed scratch
assemblies cannot be consumed. A successful assembly invalidates
borrowed scratch views on the next assembly or move.

Wall pressure forces, axis symmetry and characteristic boundaries
have their own closures. Prescribed thermodynamic data, reconstructed
interior trace and exterior or boundary state are distinct values.
Geometric group validation, direction conventions and incompatible
characteristic states are reported by the owning components. The
interior flux selection never replaces these physical closures.

### Reconstruction, bounds and contraction

The fit builds a per-cell representation from volume means on a
fixed mesh. `Constant` uses that mean directly. `Linear` uses
volume-centered affine reconstruction, with an available regular-axis
variant in the numerical implementation. `AxisParity` fits even
fields in a centered, scaled $(x,r^2)$ basis. For odd radial momentum
the fit represents $m_r/r$ with its corresponding weighted moments
and multiplies the point value by $r$. Each branch integrates back
to its supplied conservative mean up to arithmetic error.
Topological neighborhoods and conditioning checks belong to setup.
Means and coefficient spans must match the cell ordering and have
the stated cardinality. A failed arithmetic fit can leave scratch
incomplete. Point evaluation accepts finite coordinates with
nonnegative radius. The caller supplies a point belonging to the
cell and its matching mean and coefficients.

`ConservativeGradient` carries physical derivatives for an ordinary
linear polynomial. The same storage carries basis coefficients in
AxisParity. Its member names alone do not define units or derivative
semantics for parity. `point_gradient()` applies the actual
basis derivatives and returns physical derivatives. Thus a future
quadratic or nonlinear reconstruction can own a different coefficient
representation and still expose point states and supported derivatives.

A bound policy selects Face, WLS or Vertex neighbors. WLS uses the
active fit and can differ by parity. Bounds are real-cell data in the
relevant representation, including the odd field's scaled anchor.
The scalar Nishikawa R3 function receives a permitted variation,
requested variation and regularization in compatible units. The Euler
layer constructs per-component regularization from reference density,
velocity and length, the local geometry and the dimensionless $K$.
The local length is $h=2\sqrt{A/\pi}$ for meridional cell area $A$.
The dimensional scales multiply $(Kh/L_{ref})^{4/3}$. The radial
momentum scale uses an additional inverse reference length in the
odd representation. Without regularization the scalar limited
increment respects the given allowance. For a nonzero increment the
unit-coefficient branch starts at allowance divided by increment
magnitude equal to two. Regularization changes the hard allowance
property.
Coefficient scaling leaves the mean-centered basis and parity intact.
Limitations near extrema and boundaries remain case-dependent.
[Limiter verification](EulerDiscontinuityQualification.md)

Contraction follows slope limiting. It checks reconstructed traces on
both sides of interior interfaces, active boundary flux points and the
geometric pressure-source points. An admissible reconstruction is left
alone. A successful correction uses a conservative contraction toward
a reference representation satisfying the same parity where required.
The reference can fail to be admissible. That failure is reported
rather than replacing the field with clipped values. Boundary-generated
states and updated cell means are validated by their owners.
[Positivity scope](EulerConservativePositivity.md)

### Optional wall reconstruction

The experimental `MeanVariance` policy in the compressible reconstruction
module prepares a compact map for each cell incident to a selected
SlipWall. The transient options describe a named patch set, and spatial
preparation checks the actual mesh against the qualified uniform
axis-touching QUAD tube scope. The preparation uses the existing even
and odd parity moments and real-cell WLS normal matrices. During
assembly the map adjusts the momentum slopes before R3 and positivity.
Fluxes and pressure sources use that same final polynomial. SlipWall,
the axis treatment and the interior face ledger keep their contracts.
The verification pilots share the local fit and can select geometries
outside the user-facing scope for research. The file application handles
parsing and reporting; the mesh and solver own geometric validation.
Continuation identifies the scheme and canonical patches in v2.
[Wall reconstruction integration](EulerBoundaryCompatibleReconstructionIntegration.md)

### Physical integration, pseudo-time and monitoring

Physical Forward Euler uses a single advancing assembly. SSP-RK2 uses
an intermediate field, its assembly, and a second Euler update combined
with the accepted field. The first-stage field is conditional. The
alternate assembly also serves candidate validation in reconstructed
Forward Euler when required by its path. A common global step in
seconds is capped by the requested physical time and by the applicable
stage checks. Conservation accounting combines the actual stage fluxes
and sources using the time weights. Rejection preserves accepted fields,
time and accepted diagnostics, with rejection counters advancing under
the documented contract. An error in the current accepted-state
assembly cannot always be resolved by reducing a trial step.

The steady solver integrates the same raw residual with local
pseudo-steps. Explicit local Euler uses the residual direction directly.
Scalar LU-SGS computes an increment with a frozen first-order Rusanov
implicit approximation, even on a pilot using a different physical
residual. Its topology and buffers persist. The coefficients that
depend on the current accepted state or local step are prepared for
that update. A zero RHS gives a zero implicit increment in the
verified regime. The scalar sweeps calculate a direction and the
steady solver centrally validates the candidate and commits it using
a global rejection scale. The residual solved at convergence comes
from the physical operator. The current LU-SGS approximation,
factorization and sweeps are concrete components. A future general
linear solver or preconditioner would need its own operator and
application contract and independent validation.

Implicit Jacobi residual smoothing filters raw volume rates over
a symmetric weighted face graph and returns an integrated direction.
The prepared graph and coefficients are owned by the filter, and
its reused sweep buffers restart from the current input. A zero
residual gives zero direction. Neither convergence nor boundary
balances are evaluated on the filtered direction. IRS stays optional
and retains its established compatibility constraints.

The physical-time observer and the stationary monitor have different
sampling contracts. Both use a physical residual or its documented
scaling. The stationary monitor additionally applies global and
regional criteria and records raw cell maxima and convergence windows.
Residual, update increment, field change and evidence of steady balance
are separate quantities. None of the numerical directions owns
termination or decides whether to persist a candidate.

## C++ extension decisions

| Family | Current and near-term mechanism | When a different boundary may be useful |
|---|---|---|
| Local fluxes | Typed options bind one callable and own the prepared AUSM+-up context by value. Historical callables ignore the context. The kernels share state evaluation and normal conventions. | A new parametrized method needs its own validated type and continuation identity. An independently mutable model would require explicit ownership and lifetime contracts. |
| Reconstruction | Ordinary owning fit plus borrowed input/output work spans and method-specific basis. | A separate representation for higher polynomials can expose only the point and derivative services it implements. Splitting the coefficient type today would change interfaces broadly. |
| Limitation and positivity | A scalar coefficient function for R3 and independent explicit selection of bounds and contraction. | Move a bound policy out once it has independent data and consumers. A callable or template is appropriate when shared by a real algorithm. |
| Physical and steady solver | Typed integrator, ordinary composed operators and conditional `optional` workspaces. The app uses a `variant` for the two regime configurations. | Extract reusable step machinery when another method needs meaningful sharing. Keep stage-specific allocations and the transactional owner explicit. |
| Monitoring and continuation | Concrete observers and typed payloads. Runtime dispatch is confined to setup and selected verification directions. | Split public observation records from the solver if another runtime consumer warrants the narrower compile dependency. |

Templates are useful for existing fixed-size component operations.
Concepts can express requirements for an actual generic algorithm,
but cannot establish a numerical invariant. No new hierarchy,
type-erasure layer or templates are required by the current move.
Workspaces remain persistent and contiguous. Setup owns invariant
geometry and options, with no locality or performance claim implied
by a new file location.

### Adding methods

1. **Interior flux.** Add a kernel in `fluxes` and register its CMake
   source, typed method, binding and invalid option checks. Document
   returned spectral bounds and failure policy. Extend the common
   local-flux tests and add an independent method reference. Expose a
   qualified selection through the existing registry and continuation
   identity with explicit compatibility tests.
2. **Scalar limiter.** Add and test the pure coefficient in
   `numerics/limiters`, including limiting and saturation behavior.
   Bind it in the Euler application layer with its dimensional scales
   and test conservative means, parity and meaningful field cases.
3. **Bound policy.** Extend the Euler bound preparation and test its
   neighborhood and anchors. Distinguish flux and source control
   points and test boundary corners. Keep the scalar function
   exchangeable and verify old policies independently.
4. **Reconstruction.** Define the cell representation and its mean
   invariant. Reuse moments and connectivity when their contracts
   match. Verify constant and polynomial reproduction, volume means,
   supported point derivatives, parity and invalid inputs. Integrate with
   quadrature, limiter and contraction through actual representation
   contracts before exposing it as a user option.
5. **Physical integrator.** Extend the time selection and the stage
   ownership in the transient solver. Keep a single update and
   accounting path where the formulas agree. Test stages, balance,
   rejected attempts, time order and split continuation.
6. **Pseudo-time method.** Implement the direction against the existing
   raw RHS and accepted state. Verify zero RHS and expected failure
   behavior, assembly reuse, capped transactions and the same
   converged raw operator. Extend the registry and continuation
   contract only when the combination is qualified.

## Change of field, phase or mesh

| Data | Change only the field | Change of phase | Change of mesh |
|---|---|---|---|
| Numerical settings and bound kernel | Fixed in an existing solve | New tools/settings as needed. A flux-only change can retain geometry mathematically, but current construction creates a fresh solver. | Select options for the new mesh. |
| Accepted conservative means | Replace on commit only | Use as initial means with the same mesh/EOS/BC identity. | Requires an independently qualified conservative transfer. |
| Geometry, quadrature, stencils and topology | Reusable | A new reconstruction may need different moments, quadrature, stencils, limiter graph and buffers. | Rebuild all geometric and index-based data. |
| Coefficients, residual and update buffers | Recompute contents, reuse storage | Reassemble for the new physical and update method. Capacity depends on the selected representations. | Reallocate with the new cardinalities. |
| Diagnostics, convergence history and continuation | Update on accepted steps or documented observations | Begin fresh for a changed method. `Resume` means same identity and continuation state. | New time/monitor state belongs to the receiving application. |

v2 stores accepted field and the applicable numerical identity, monitor,
counters and ledgers. Rebuilt spatial, geometric and implicit workspaces
are derived data. `InitializeFrom` copies accepted means for a matching
mesh, EOS and boundary identity and starts a new solve. It has no mesh
transfer semantics. The existing scalar `CellFieldTransfer` is a
center-based initial guess without an integral-conservation guarantee.
It is not a conservative Euler remapping. [Checkpoint contract](EulerContinuationCheckpoint.md)

SLAU2 and AUSM+-up use the local flux family. They share state and normal
conventions and each evaluates its own mass and pressure splitting. BoundaryAware and further limiters are
future choices to qualify, not current options. Named combinations,
multi-phase control and Grid Sequencing belong above the solvers,
with conservative transfer separated from the checkpoint adapter.
A future GMRES would manage a linear system and preconditioner below
the stationary acceptance policy. None of these mechanisms is
introduced here.

Compressible Navier–Stokes can reuse thermodynamics, fields, convective
fluxes, mesh geometry, quadrature, point reconstruction where verified,
and temporal ownership. Viscous traction and heat transport require
physical derivatives, transport properties and wall closures, including
viscous geometry terms at the axis. Keep the convective and viscous
operators separate and assemble their integrated contributions with
documented signs and units. AxisParity coefficients are not viscous
gradients. A first design should verify physical gradients and wall
contracts before extending any implicit approximation.

## Public design references

OpenFOAM's v13 convection and v11 time schemes select concrete
families from dictionary data through runtime interfaces. This
supports separating scheme selection from evaluation. The existing
Euler bindings here work at the local state and normal level.
[OpenFOAM convectionScheme v13](https://cpp.openfoam.org/v13/classFoam_1_1fv_1_1convectionScheme.html)
· [OpenFOAM ddtScheme v11](https://cpp.openfoam.org/v11/classFoam_1_1fv_1_1ddtScheme.html)

SU2's v8.3.0 AUSM/SLAU source groups related convective formulations
and shares the mass/pressure flux calculation interface where it is
appropriate to that family. The Riemann solvers and their policies
in CFD_solver retain their existing contract.
[SU2 v8.3.0 AUSM/SLAU](https://github.com/su2code/SU2/blob/v8.3.0/SU2_CFD/src/numerics/flow/convection/ausm_slau.cpp)

In the consulted development sources, PeleC's `pc_consup` shows
the separation between a driver and the update kernel operating on
array views. AMReX's `Array4` illustrates a light view with explicit
storage owned elsewhere. These examples inform the distinction
between data, views and operators. The C++ Core Guidelines provide
the criteria for RAII, nonowning references and justified hierarchies.
[PeleC Hydro.cpp](https://github.com/Pele-Suite/PeleC/blob/development/Source/Hydro.cpp)
· [AMReX Array4](https://github.com/AMReX-Codes/amrex/blob/development/Src/Base/AMReX_Array4.H)
· [C++ Core Guidelines C.120 and R.1–R.5](https://isocpp.github.io/CppCoreGuidelines/CppCoreGuidelines)
