# Typed compressible case configuration

NS-7A adds an internal, typed configuration entry point for axisymmetric Euler
and laminar compressible Navier–Stokes. Its input, parameters and model choices
are resolved before creating an operator. The historical Euler executable,
catalogue, reporting schema, numerical update and checkpoints retain their
existing contracts.

## Initial architecture and reuse

| Owner | Reused contract | Model-specific responsibilities |
| --- | --- | --- |
| [Dictionary reader](../include/cfd/input/CaseDictionary.hpp) and [mesh input](../include/cfd/input/OpenFOAMCaseReader.hpp) | Syntax, SI numbers, source provenance and mesh parameters | The case resolver supplies the accepted keys and rejects unknown, duplicate or inactive entries. The old mesh schema validates and prepares the supported domains. |
| [Euler case resolver](../src/configuration/EulerCase.cpp) and [legacy case API](../include/cfd/configuration/EulerCase.hpp) | Catalogue records, typed gas, geometry, convective options, physical time and output controls | The legacy entry accepts Euler and retains its exact parameter selection, defaults and document order. Euler local pseudo-time and checkpoint output remain Euler features. |
| [Euler application](../src/app/EulerCaseMain.cpp) and [reports](../src/configuration/EulerCaseReport.cpp) | Application orchestration, run layout, provenance, checkable metadata, resolved JSON/summary | The historical executable, JSON schema and metadata are Euler-specific. A future compressible entry can reuse the common orchestration and presentation where applicable. |
| [Gas and transport](CompressibleThermodynamicsAndTransport.md) | Calorically perfect EOS with the existing conservative/primitive conversions, heat capacities and enthalpy | Laminar NS owns two constant transport coefficients. The gas is a single common object. Viscosity, thermal diffusivity and Prandtl queries retain their existing handling of zero coefficients. |
| [Viscous walls](CompressibleViscousBoundaryConditions.md) and [open boundaries](CompressibleNavierStokesOpenBoundaries.md) | Euler BC values, viscous mechanical and thermal variants, the shared compatibility predicate, mesh-dependent preparation | A convective closure and a viscous law are paired on each patch. Open viscous data come from the actual convective trace with the documented inflow/outflow rule. |
| [Physical gradients](CompressiblePhysicalGradients.md) and [viscous assembly](AxisymmetricViscousFluxAssembly.md) | Conservative fields, revolution geometry and face metrics, physical gradients, shared face traction and heat rates, hoop source | Weighted least squares, parity expectations, internal face corrections and quadrature remain owned by the operator. They do not inherit convective slope limiting. |
| [Explicit coupling and state checks](CompressibleNavierStokesExplicitTimeIntegration.md) | ForwardEuler and SSP-RK2 stage engine, transactional candidate and accepted diagnostics | Active NS adds viscous assembly and diffusive/combined step bounds. The empirical safety factors remain internal constants. |
| [Euler continuation](EulerContinuationCheckpoint.md) | Existing v1/v2 readers and serializers for Euler, atomic publication as a reusable design | The equations, transport and NS wall laws need their own continuation identity and dynamic-state contract. |

This follows the separation described in [NumericalArchitecture](NumericalArchitecture.md),
the [NS architecture](CompressibleNavierStokesArchitecture.md) and the
[axisymmetric equations](AxisymmetricCompressibleNavierStokes.md). The original
map used to delimit the changes is also in the local NS-7A evidence.

## Choice of configuration architecture

| Strategy | Trade-off |
| --- | --- |
| A. Two independent applications and configurations | An independent Euler application gives a predictable compatibility surface. Independent schemas would duplicate parsing, phase activation, units, defaults, provenance, boundary matching and reporting. Fixes could diverge even on shared data. |
| B. Common compressible configuration with model-specific values | Shared settings and dictionary machinery are resolved once per case. A value variant carries the appropriate physics, with validation at its owning interface. Separate entry points can use the same machinery. |
| C. Extend the Euler case with optional viscous fields | The initial patch is short. Independent optional fields allow partially configured transport and BCs, make it harder to distinguish Euler v1/v2 provenance from active viscosity, and bind future features to an Euler-specific CLI and reporting schema. |

**B is implemented.** The legacy `EulerCase` retains its existing interface
and the original `EulerCaseSettings` carrier. The common API names that
same type `CompressibleCaseSettings`. The [internal reader and owning case](../include/cfd/configuration/CompressibleCase.hpp)
combine that carrier with `variant<EulerModel, LaminarNavierStokesModel>`.
The private constructors accept only reader-validated states. A const reference
or short-lived span views each owning case's data.

```mermaid
flowchart TD
    legacy["read_euler_case"] --> resolver["Shared Registry and case resolution"]
    common["read_compressible_case"] --> resolver
    resolver --> syntax["CaseDictionary and mesh input"]
    resolver --> gas["CaloricallyPerfectGas and existing solver options"]
    resolver --> model["Euler or laminar NS"]
    model --> transport["NS constant transport and named patch laws"]
    legacy --> app["Historical Euler executable and reports"]
    transport --> binding["Bind laws in mesh boundary ID order"]
    gas --> setup["Operator preparation in a caller"]
    binding --> setup
    setup --> stages["Existing spatial operators and transactional time stages"]
```

The shared carrier owns the mesh input, EOS, named convective BCs, transient or
Euler steady options, initialization and output options. The laminar
alternative adds `ConstantMolecularTransport`, `WallNormalGradient`, and one
owned viscous law per existing named convective patch. The laws are initially
kept in the common patch order, so names and counts have one source of
truth. `resolve_viscous_patches` returns owned laws in prepared mesh boundary
ID order. The caller retains that vector while passing its view to the
operator constructor. No iteration receives a dictionary or a model variant.

The result exposes deterministic `Parameter` records in schema traversal
order, including actual, default, active and derived values, qualifications,
units, source file and line. The shared reader resolves the model before
selecting the appropriate schema. The separate historical Euler reader
retains its legacy ordering and catalogue. NS-7A exposes the typed result
and its records to library callers and tests.

## Exercised configuration grammar

The examples are based on the tested [closed fixture](../tests/app/fixtures/compressible/closed)
and the [open overlays](../tests/app/fixtures/compressible/open). Use the
existing four patch names `axis`, `wall`, `inlet` and `outlet` of the
rectangle mesh. In a closed case the names `inlet` and `outlet` identify
mesh groups whose convective laws can be walls.

```text
// constant/thermophysicalProperties
physics { equations NavierStokesLaminar; geometry Axisymmetric; gas CaloricallyPerfect; }
transport { model Constant; mu 0.002; k 0.05; }

// system/fvSchemes
convection { flux Rusanov; reconstruction Constant; }
viscous { wallNormalGradient PolynomialMoments; }

// constant/boundaryConditions, within boundaries
axis { type Axis; viscous { mechanical Axis; } }
wall { type SlipWall; viscous { mechanical NoSlip; thermal Adiabatic; } }
inlet { type SlipWall; viscous { mechanical NoSlip; thermal Isothermal; temperature 320; } }
outlet { type SlipWall; viscous { mechanical NoSlip; thermal Adiabatic; } }
```

For `OneCell` or `PolynomialMoments`, the case schema requires the
rectangle with `mesh/uniformTensor true`. The latter requires enough
rows and columns for its moment stencil. `ProjectedOwner` uses the
existing physical WLS slopes, with `AxisParity` derived from the accessible
axis-touching domain. For an open rectangle, choose `ProjectedOwner` and
the corresponding convective and viscous conditions. For example:

```text
inlet
{
    type TotalConditionsInlet;
    totalPressure 101330;
    totalTemperature 291.2;
    directionX 1;
    directionR 0;
    viscous { mechanical Inlet; }
}
outlet { type PressureOutlet; pressure 101325; viscous { mechanical Outlet; } }
```

`physics/equations` defaults to Euler when absent. Existing explicit
`Euler` files also remain valid. Euler cases reject transport and
viscous keys. For laminar NS the transport law and coefficients, viscous
wall-normal method and mechanical laws are explicit. A NoSlip wall
requires exactly one thermal law; its temperature is required for
Isothermal and inactive otherwise. The NS scope accepts either
ForwardEuler or SSP-RK2 and uses the existing transient settings.
The focused profile accepts Uniform initialization and zero/disabled
checkpoint output. An explicit `CompressibleCaseUse::Verification`
can read a laminar case with both coefficients zero. Its physical
model identity remains laminar, and the zero-transport control takes
the existing inviscid path in the solver.

## Compatibility and preparation

Model compatibility is the independent physical/discretization judgement.
Implementation means a corresponding code path exists. Tests exercise
specific inputs and invariants. Scientific qualification is confined to the
cases and diagnostics in the referenced studies. The case column describes
only what the internal NS-7A reader accepts. Existing C++ verification
pilots have a wider scope.

| Combination | Physically compatible | Implemented and tested | Scientific qualification | NS-7A |
| --- | --- | --- | --- | --- |
| Euler historical fluxes, transient and steady | Yes within the closure assumptions | Rusanov, HLLC, HLLE, SLAU2, AUSM+-up with their existing configuration tests | Method-specific; the [Euler case guide](EulerCaseConfiguration.md) records limitations | Historical Euler contract |
| NS Rusanov + Constant, FE or SSP-RK2 | Yes | Explicit NS tests, closed and open configuration-to-operator tests | Closed QUAD cases; open and hybrid experiments within NS-6B bounds | Internal profile |
| NS Rusanov + convective AxisParity or linear, slope limiting and contraction | Candidate with the independent viscous gradients | Some open NS tests use AxisParity and contraction; generic Euler options are present | Limited open/transient evidence, with broader combinations unresolved | Wider pilot scope |
| NS active transport with HLLC, HLLE, SLAU2 or AUSM+-up | Candidate for separate qualification | Active NS constructor currently requires Rusanov | No NS qualification | Unsupported |
| NS steady, IRS, Scalar LU-SGS or MeanVariance | Separate modelling/discretization work | The first three are Euler update methods; MeanVariance is a SlipWall Euler reconstruction | No NS qualification | Unsupported |
| Independent positive or singly zero constant transport | Yes within Stokes/Fourier assumptions; zero terms are sub-operator controls | Existing transport tests and short closed/open typed cases | The tested transport and diffusion bounds remain empirical | Internal profile |
| Laminar identity with zero transport | Mathematical inviscid control | Direct equality of short Euler/NS histories and zero viscous workspace | Control for regression | Explicit verification profile |
| Axis, NoSlip + Adiabatic or Isothermal | Yes on compatible patches | Wall moments, projected correction, and heat and momentum balances | Mostly tensor QUAD wall accuracy; decoded primitive plateau remains | Internal profile |
| Inlet/Outlet/Farfield with projected owner | Yes with compatible Euler traces and axis data | NS-6B and configuration tests; Inlet uses TotalConditionsInlet or SupersonicInlet; Outlet uses PressureOutlet or SupersonicOutlet; Farfield pairs with Farfield | Open reflection and deformed-mesh stability remain limited | Internal profile |
| Rectangle tensor QUAD, or rectangle TRI/QUAD with projected owner | Yes with required stencil and geometry | Mesh types and necessary geometry checks exist; typed examples exercise tensor QUAD; NS-6B includes mapped TRI/hybrid geometry evidence | Numerical precision varies by mesh | Internal profile, with geometry still checked at setup |
| Hybrid and RPA input; other application geometries for NS | Geometry-specific | Existing NS pilots and mesh tools exercise hybrids and exploratory RPA | Not a general application qualification | Pilot-only |
| State-dependent transport, species, turbulence | Model-dependent | Outside the current laminar operator | Unqualified | Unsupported |

Dictionary validation checks required SI data, inactive entries, equations,
method combinations, transport, thermal values, and patch law compatibility
before mesh creation. Mesh binding checks named coverage. Existing wall and
operator preparation then checks the exact placement of axis faces, radial flow
at open axis corners, tensor stencil shape and depth, projected separation,
and conflicting isothermal values at shared nodes. The test suite verifies that
incompatible corner data fail at construction before the first update.

## Memory and compatibility

Only preparation owns configuration strings, vectors and the model
selection. The laminar law vector is small relative to a mesh field and is
reordered once when binding it. The model stores coefficients using their
existing value type, with no duplicate EOS evaluation. Transport activates
the existing numerical workspace inside the NS solver. The Euler executable,
solver and file I/O paths receive the same solver settings and allocate no
physical-gradient or viscous buffers on Euler's behalf. Short baseline
comparisons cover configuration records, fields, accepted steps, residuals,
ledger data and checkpoint files. Local timing and storage observations
are recorded in the verification archive.

## NS-7B and NS-7C handoff

For NS-7B distinguish three responsibilities:

- **Physical identity.** Fingerprint the actual ordered mesh and groups, EOS
  and energy convention, equation choice, transport law and effective
  coefficients, and complete convective, mechanical and thermal closures.
  Explicit configured forcing must have a stable identity.
- **Numerical identity.** Capture flux, fallback, reconstruction, limiter,
  bounds, positivity, physical gradient and wall options, quadrature and
  diffusion formulation identity, time integrator and tolerances and limits.
  Record rules that are derived or fixed by the implementation as versioned
  identity, rather than user options.
- **Accepted dynamic state.** Preserve conservatively stored cell values,
  time, last accepted step and any state that affects the next proposal,
  rejection and stage counters, and the required continuation diagnostics,
  output schedule and conservation history. Decide each field with
  interrupted versus uninterrupted bitwise trajectory tests. Mesh geometry
  tables, prepared quadrature, stencil weights, and trial buffers are
  reconstructible. Timings and other purely observational counters normally
  start afresh. Determine whether recomputing the accepted operator cache
  reproduces its exact next proposal and ledger before choosing its storage.

Maintain the Euler v1/v2 readers/writers and keep equation identity explicit.
Euler-to-NS field initialization will need its own policy for matching source
identity, mesh/EOS compatibility and admissibility under the receiving model.
It should begin a new time and diagnostic history. Neither an exact NS restart
nor an NS field import exists in this phase.

For NS-7C preserve `cfd_euler_case` and its command line as the specialized
Euler compatibility entry point. Prefer a separate thin `cfd_compressible_case`
entry with shared dictionary setup, archive writer and reporting components.
Extending the Euler executable directly reduces binary count, at the cost of
visible model-dependent CLI behavior and greater pressure on the versioned
Euler schema. Independently implementing another runner duplicates reporting,
output lifecycle and setup unnecessarily. Establish the missing continuation
contract first and report actual active and experimental features per model.

An admissible configuration is a software check. It does not resolve the
near-wall decoded-primitive error plateau, the thermal WLS undershoot on F4,
general open-boundary acoustic response, the empirical diffusion bound,
precision on strongly deformed meshes, or physical validation of an RPA
application.
