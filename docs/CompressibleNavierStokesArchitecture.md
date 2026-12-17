# Compressible Navier–Stokes architecture

The reference is Euler commit d5420a3949ac96f919a462cb6bcb3c1b0b11884f.
This audit follows data from the mesh through assembly and accepted
updates to output and continuation. The
[formulation](AxisymmetricCompressibleNavierStokes.md) defines units and
signs. The [verification plan](CompressibleNavierStokesVerificationPlan.md)
defines the evidence needed to qualify implementation choices.

## Reuse matrix

**A** means directly reusable. **B** means a limited extension or adapter
at the existing boundary. **C** means a justified separation of coupled
responsibilities. **D** means new code. A refers to reuse of the stated
contract. An existing component can also remain independent of the NS
path when its contract is specific to SIMPLE. Counts use $N_c,N_f,N_b$
for cells, faces and boundary groups. Any nonowning views require the same
mesh numbering and owner lifetime, including after a solver move.

| Component and owning code | Current contract, ownership and recurring cost | Class, change and regression risk |
| --- | --- | --- |
| [Mesh and topology](../include/cfd/mesh/Mesh.hpp#L22-L120), [BorrowedMesh](../include/cfd/mesh/BorrowedMesh.hpp#L11-L43) | Mesh and its builder own validated QUAD/TRI connectivity, oriented owner/neighbour, group IDs and planar metrics. Fixed-order spans and a checked borrow are allocation-free to use. Construction owns the arrays, consumed also by SIMPLE. | **A.** Reuse the same mesh and IDs, check lifetime before deriving views. Diffusion can impose stricter quality criteria than topology. |
| [AxisymmetricGeometry](../src/geometry/AxisymmetricGeometry.cpp#L68-L112) | Borrows Mesh, owns physical $V,A_fn,G$ arrays, checks the face/source identities and zero axis areas. Setup $O(N_c+N_f)$, views allocate nothing. | **A.** Its measures are the flux/source contract. A new operator must select the correct measure and avoid normalizing zero-area edges. |
| [Reconstruction metrics](../src/geometry/AxisymmetricReconstructionGeometry.cpp#L46-L68), [face projection](../include/cfd/geometry/FiniteVolumeFaceGeometry.hpp#L16-L52) | Volume centers and revolved surface centers come from the moment geometry. Generic face projection consumes supplied centers and face geometry and returns checked displacements and interpolation factors. | **A** for metrics and projection where their geometric assumptions hold. Physical sample offsets and axis moments may need supplementary cached data (**B**). Planar and revolved centers differ in the first ring. |
| [Face and source quadratures](../src/compressible/reconstruction/AxisymmetricEulerQuadrature.cpp#L24-L123) | Prepared tables own fixed face samples and a contiguous offset-indexed set of source samples. Weights encode either physical area or $2\pi$ meridional area. The Constant Euler path needs no reconstruction tables. | **B.** Share the point and typed measure contract. Split construction if a viscous Constant path needs just face/source samples. Preserve the existing Gauss weight arithmetic and rectangular pairing. |
| [ConservativeField](../include/cfd/compressible/state/ConservativeField.hpp#L11-L83) | Four contiguous arrays owned by the field, four allocations at nonempty construction, deep copy on explicit copy. State loads and indexed stores use fixed mesh cardinality, without allocation or EOS validation. Also used for integrated residual storage. | **A.** Same four equations and storage. Distinguish state and rate in interfaces, especially when using the same storage type. |
| [Gas](../src/compressible/state/CaloricallyPerfectGas.cpp#L39-L96) | Value type owns $\gamma,R$. Allocation-free point evaluation maps a finite admissible conservative value to primitive variables, $e,T,a$ with range checks. | **B.** Add only required capacities/enthalpies with representability checks. Keep the existing evaluation and arithmetic unchanged. Separate molecular transport (**D**). |
| [Convective fluxes](../include/cfd/compressible/fluxes/EulerFlux.hpp), [dispatch use](../src/compressible/spatial/AxisymmetricEulerSpatialOperator.cpp#L510-L542) | Flux and immutable options selected at setup. Face calls consume two admissible traces, a normal and gas. Return oriented convective rate per area, wave bound and HLLC fallback reporting. Rusanov, HLLC, HLLE, SLAU2 and AUSM+-up have no diffusion dependency. | **A.** Keep all five and their options. Start scientific verification with the already-qualified smooth convective modes. Convective wave bounds alone are incomplete for time integration. |
| [Convective reconstruction](../include/cfd/compressible/reconstruction/AxisymmetricEulerReconstruction.hpp#L39-L161), [wall fit](../src/compressible/reconstruction/AxisymmetricEulerWallReconstruction.cpp) | Owns geometry and cached weighted stencil rows with rank and axis support. Reads conservative volume means, writes coefficients to caller buffers, evaluates values and point derivatives. Optional convective wall fit adjusts slopes. | **A** as convection. **B** to expose reusable geometry or row preparation if a physical fit shares the same representation. Limited or contracted coefficients, and its wall-adjusted coefficients, have a different contract from physical gradients. |
| [Limiters and bounds](../src/compressible/limiters/AxisymmetricEulerLimiter.cpp), [scalar laws](../src/numerics/limiters/ReconstructionLimiter.cpp) | Cached neighborhood inputs and reusable scratch. Scalar laws and bound policies are separate. Convective fit is adjusted in place about conservative means, including experimental Venkatakrishnan in drivers. | **A** for convection. Ensure viscous calculations cannot accidentally read the adjusted coefficients. |
| [Conservative positivity](../src/compressible/positivity/AxisymmetricEulerPositivity.cpp#L48-L174) | Tests reconstructed states at selected quadrature points and contracts coefficients about a mean-preserving reference, with regular parity references when available. It can fail if no admissible reference is available. | **A** for its current convective control points. Keep independent checks on physical means, wall states, viscous samples and the full candidate. This is a pointwise admissibility check, with no parabolic update guarantee. |
| [Planar WLS](../src/numerics/LeastSquaresGradient.cpp#L44-L177), physical gradients | The planar routine takes scalar views and face-group Dirichlet/normal-derivative values, recomputes 2×2 normal equations from planar centers on every call, and fills caller storage without overlap. | **D** for the physical primitive gradient operator. Small row algebra and projection can be reused after a focused **B** extraction if the representation matches. Repeated scalar calls would repeat geometry, miss parity and mix incompatible BC semantics. |
| [Euler boundary closure](../include/cfd/compressible/boundary/EulerBoundaryConditions.hpp#L22-L38), [wall pressure law](../src/compressible/boundary/EulerSlipWallFlux.cpp) | Typed owning group conditions, with characteristic/exterior closures and regime checks. SlipWall supplies zero mass/energy and an exact-normal-Riemann pressure flux. The spatial operator owns group areas. | **B** for adapting existing convective closure to a compatible wall and qualified open boundaries. **D** for mechanical/thermal data, physical trace, wall gradients and wall flux. Do not infer viscous data from a convective ghost or numerical wall pressure. |
| [Pressure source and spatial assembly](../src/compressible/spatial/AxisymmetricEulerSpatialOperator.cpp#L432-L625) | One assembler already serves physical and steady solvers. It owns selected options, geometry, optional linear workspace and accepted output storage. Reconstruction/adjustment/limiting precede geometric pressure and owner-oriented face scatter. Output has integrated rate field, wave sums, boundary rates and optional trace diagnostics. | **C.** Separate reusable face/source traversal and assembly bookkeeping from constitutive contributions where required. **D** for hoop stress and viscous kernel. Keep the pressure path and historical summation order. A second independent convective assembler would risk balance and fallback drift. |
| [Residuals and monitors](../include/cfd/compressible/EulerDiagnostics.hpp#L23-L51), [steady monitor](../src/compressible/monitoring/EulerLocalSteadyMonitor.cpp) | Integrated residuals have distinct summaries and volume-normalized updates. Accepted monitor state owns history. Optional trace arrays/reductions support scientific diagnostics. | **B.** Feed the full unsmoothed residual, include explicit viscous boundary and hoop diagnostics, keep signed boundary terms and convergence semantics. Physics-dependent normalization and previously absent diagnostics must be explicit. |
| [ForwardEuler and SSP-RK2](../src/compressible/solvers/AxisymmetricEulerSolver.cpp#L367-L526) | Solver owns accepted/trial fields, optional stage storage, trial assemblies, time/diagnostics and the spatial operator. One positive shared physical step from volume/wave sums, limited by end time. Admissibility and trial assembly determine acceptance, with assembly caching and matching stage weights for budgets. | **B** for separate diffusive time scales and stage checks. **C** for extracting a reusable stepping kernel only when the NS residual is wired. Preserve accepted state and ledger on rejection, including second-stage failure. |
| [ForwardEulerLocal](../src/compressible/solvers/AxisymmetricEulerSteadySolver.cpp#L703-L823) | Local pseudo-steps from volumes and waves. Solver owns candidate/global reduction and optional work arrays, and can adopt the accepted trial assembly. Physical time is absent. | **B.** Limit local pseudo-steps with the combined scale and preserve the common rejection factor. Report the full residual. Cell-local pseudo-updates are not a physical conservative time step. |
| [IRS](../src/compressible/residual_smoothing/EulerImplicitResidualSmoothing.cpp#L30-L109) | Graph of interior neighbors with volume-based conductance, cached links and fixed two/four Jacobi sweeps over normalized residuals. Returns an integrated direction, using reusable scratch and no sweep allocations. | **A** as direction machinery. **B** after NS explicit qualification to bind the full residual and qualify smoothing. Graph weights carry no stress, heat, wall or stiffness model. |
| [Scalar LU-SGS](../src/compressible/pseudo_time/EulerScalarLuSgs.cpp#L35-L173), [sweeps](../src/compressible/pseudo_time/EulerLuSgs.cpp#L100-L185) | Sparse row couplings, scaled four-component work and a scalar diagonal. The approximation uses $V/\Delta t$, frozen Rusanov convective blocks and a slip-wall contribution. Open closures and radial source are not differentiated by this approximation. Storage and sweeps scale with cells and links. | **A** for sweep/storage mechanics. **C** for an NS preconditioner with a different Jacobian contract. A scalar diffusion spectral supplement alone misses coupled traction, conduction, boundary and hoop terms. |
| [Balance ledgers](../src/compressible/solvers/AxisymmetricEulerSolver.cpp#L100-L128), [VTU writer](../include/cfd/io/VtkWriter.hpp#L18-L83) | The solver accumulates accepted boundary/source terms. The export adapter builds transient arrays and passes borrowed scalar/vector spans ordered by cells. | **B** for split rates, thermal/mechanical diagnostics and new field choices. **A** for VTU serialization. Document that the mesh visualization remains meridional while face and volume metrics are revolved. |
| [Euler checkpoints](../include/cfd/io/EulerCheckpoint.hpp#L18-L104), [v2 identity and field reader](../src/io/EulerContinuationCheckpoint.cpp#L21-L113) | I/O owns format parsing and publication. v1 retains legacy exact restrictions. v2 matches mesh/EOS/BC, model context and numerics, validates represented history and distinguishes exact restore from initialization. The v2 field importer still checks the Euler model identity. | **B** for common I/O primitives and a deliberate field-import adapter. **D** for any future NS exact identity/schema. Keep old identities and formats intact. |
| [Dictionaries](../include/cfd/input/CaseDictionary.hpp#L13-L34), [case settings](../include/cfd/configuration/EulerCase.hpp#L54-L110), [catalogue](../src/configuration/EulerCase.cpp#L850-L880), [application](../src/app/EulerCaseMain.cpp#L580-L641) | Parsing and schema resolution happen at setup, producing typed settings, model binding and metadata. Application dispatch creates solvers, controls observation and exports. Catalogue, JSON, HTML and terminal share resolved options. | Parser **A**, model-specific schema and reporting **B**, application orchestration **C** only when adding a second physical model. Existing defaults, activation/qualification, path resolution and fail-fast validation are regression gates. |
| [SIMPLE](../include/cfd/incompressible/solvers/IncompressibleSimpleSolver.hpp#L153-L184), [scalar transport](../src/numerics/transport/ScalarTransportAssembler.cpp), [diffusion](../src/numerics/transport/ScalarDiffusionOperator.cpp#L55-L129), [momentum assembler](../src/incompressible/spatial/IncompressibleMomentumAssembler.cpp#L86-L146) | SIMPLE owns planar momentum/pressure-correction iteration, Rhie–Chow response and linear systems. Scalar operators use planar areas, prescribed carrier flux, a constant scalar diffusivity and scalar Dirichlet/Neumann conditions. Geometry/projection and shared-face scatter are reusable ideas. | **A** as an independent solver and for shared foundations. The NS operator needs tensor traction, energy work, Fourier flux and hoop stress (**D**). No direct reuse of the planar transport assembler, Rhie–Chow or pressure-correction state in this compressible formulation. |

Build boundaries are `cfd_core` (including shared geometry/numerics and
SIMPLE), `cfd_compressible` (including checkpoint I/O), and
`cfd_euler_configuration` consumed by the application. Add small
compressible components within these boundaries until a concrete linking
consumer warrants target separation. [Current targets](../CMakeLists.txt#L69-L194)

## Physical reconstruction and diffusion

A planar Green–Gauss gradient is exact for an affine field with exact
integrated face values. A revolved-area Green–Gauss radial gradient also
requires the metric term
$V_C\langle \partial_r\phi\rangle=\sum_f\int_f\phi n_r\,2\pi r\,ds
-2\pi\int_C\phi\,dx\,dr$. The axial sum has no such correction. Arithmetic
interpolation of cell values can miss the face mean on skewed grids,
making the gradient inconsistent even with valid topology. Iterated
Green–Gauss increases work and needs a stopping or fixed-sweep policy.
Retain it as a comparison rather than the first implementation.
[Syrakos et al., gradient consistency and skewness](https://arxiv.org/abs/1606.05556)

A normalized local weighted least-squares fit can reuse cell moments,
validated real neighbors and explicit boundary rows. Precompute
rank/condition, row multipliers and any enlarged stencils. For exact
affine **primitive** averages, weighted volume centroids give exact
linear data. For evolved states use $(u_x,u_r,T)(\bar U_C)$ as a
second-order smooth-field proxy at the volume centroid, documenting
the difference from exact primitive averages. Compare both inputs in
operator tests. The unlimited conservative fit with its physical
point derivatives and the gas chain rule is a second diagnostic
candidate. It needs a valid point state and a fit boundary contract,
and its derivatives may amplify energy subtraction errors. Direct
primitive fitting gives independent control of velocity and temperature
wall rows and avoids repeatedly differentiating the EOS at faces.
Near the axis use separate even $A(x,r^2)$ and odd
$rB(x,r^2)$ fits, integrating the corresponding basis against $r\,dx\,dr$.
For the odd fit the appropriate moment ratios come from
$\langle r B\rangle/\langle r\rangle$, including the moment
$\langle r^3\rangle/\langle r\rangle$. Retain geometry-dependent
oversampling/rank diagnostics at the axis corner. Use natural parity
as a fit condition even on the first ring away from the zero-area edge.
From a smooth conservative average the primitive-conversion mismatch
is also governed by covariance, for example
$u_j(\bar U)-\langle u_j\rangle=\operatorname{cov}_V(\rho,u_j)/\bar\rho$.
Test this conversion on first-ring cells before treating the proxy as
an exact parity moment in a flux correction. A second-order
approximation of the input value does not by itself give a
second-order derivative when divided by a cell spacing.
Require polynomial recovery, convergence and no spurious axis radial
stress before expanding to skewed/anisotropic grids. WLS is affine
exact on full rank rows in its stated data representation. This alone
gives no guarantee on gradient order for stretched curved TRI.
[Mavriplis, NASA/CR-2003-212683](https://ntrs.nasa.gov/citations/20040070704)

Pure interpolation of cell gradients is a useful diagnostic but may
miss short-wavelength differences. Two-point normal diffusion controls
those differences and is consistent on orthogonal faces, while
$\Delta\phi/(n\cdot d)$ alone is inconsistent when the center chord $d$
has a tangential component. Start off the axis with WLS plus a
two-point-compatible full-gradient correction. For a face sample let
$g_0$ be a geometry-weighted interpolation of unlimited cell gradients,
$d=x_N-x_P$ between representative points, and
$g_f=g_0+n(\phi_N-\phi_P-g_0\cdot d)/(n\cdot d)$.
Then $g_f\cdot d=\phi_N-\phi_P$ and exact affine gradients are retained.
This is the over-relaxed normal correction expressed per area.
Interpolate a common velocity at the same face location for work.
For Dirichlet use the owner-to-sample displacement and prescribed
sample value, then verify wall accuracy independently. For near-axis
faces the same correction must operate on residual mean differences
of the appropriate parity polynomial. Concretely, form a common
provisional primitive polynomial from the two fits in a shared parity
basis, with velocity and temperature units retained by scaling the
basis itself. For the first comparison take the smallest Euclidean
coefficient change in this scaled basis. With coefficient vector $c_0$,
mean-difference row $z^T$ and data difference $\Delta\bar\phi$, use
$c=c_0+z(\Delta\bar\phi-z^Tc_0)/(z^Tz)$. Form $z$ from the
exact difference in basis means on the two cells. The constraint uses
the same data representation as the cell fit. Differentiate and
evaluate the corrected polynomial, including the quotient at every
axis-related face point. Use the cell physical polynomial at hoop
source points. For a prescribed wall value the analogous row pairs
the owner's cell mean with the actual wall sample value. For
prescribed heat flux the resulting normal heat rate is imposed directly.
The away-from-axis kernel uses the ordinary normal
correction above. For a pure
$u_r=br$ the provisional polynomial already satisfies the difference,
so no correction may disturb the identity $\partial_r u_r=u_r/r$.
Check normalization/rank and compare against an uncorrected parity fit
in the axis diffusion probe before selecting a production
reconstruction. For severe distortion report invalid projection or
conditioning explicitly. A long projected stencil and non-orthogonal
corrections can remove diagonal dominance. A coercivity result for the
scalar scheme under mesh assumptions does not establish one for
cylindrical coupled stress.
[Bonaventura and Della Rocca, scalar corrected diffusion](https://arxiv.org/abs/1806.09180)

## Boundary contracts

Separate the convective closure from immutable physical wall/reservoir
data and the evaluation of traction and $q_n$. The geometric boundary
ID and oriented unit normal serve all three consumers. Setup resolves
allowed combinations and allocates group data once. Gradients use
Dirichlet rows with actual sample locations or physically justified
normal-derivative rows (with scaling), plus consistent corner handling.
Viscous wall work is built with wall velocity. Production inviscid
boundary pressure and mass flows keep their current contracts.

| Physical boundary | Convective treatment | Viscous and thermal treatment |
| --- | --- | --- |
| Axis | Zero integrated flux and wave contribution. | Regular even/odd fields, limiting stresses and $q_r=0$. No material wall BC and no fit row obtained by dividing zero area. |
| Slip impermeable stationary wall | Current numerical wall pressure, zero mass and convective energy flux. | If used with viscosity, explicitly impose zero tangential traction, allowing normal traction. Prescribe adiabatic or isothermal separately. Zero tangential traction is a stress condition and can couple derivatives on a curved wall. |
| Stationary no-slip | Same impermeability closure for convection, using the qualified interior trace. Keep the normal pressure response and test its effect near the viscous wall. | $\boldsymbol u_w=0$ at the physical boundary samples, a Dirichlet condition on both components. Compute traction from physical gradient, and set wall stress work to zero through $\boldsymbol u_w$. |
| Thermal options | A wall thermal option adds no convective energy flux at an impermeable wall. | Adiabatic walls impose $q_n=0$ exactly. Isothermal walls impose a finite positive $T_w$ and a Dirichlet gradient with heat flux computed from Fourier's law. Later allow prescribed outward $q_n$ [W/m²]. For $k>0$ the normal derivative is $-q_n/k$. A nonzero prescribed heat flux requires $k>0$. Do not derive a wall density or pressure from an independently specified extra condition unless the closure needs it. |
| Moving material wall, future | A purely tangential motion can preserve the fixed geometry. A moving normal boundary requires a different geometric and convective balance. | Set tangential/normal velocity consistently and include $\boldsymbol u_w\cdot t_v$. The heat condition remains independent. |
| Imposed analytic boundary (verification) | Exact exterior/face data and separate runs with the selected numerical closure. | Test analytic sample data, gradients or traction/heat when isolating a kernel. Use physical prescribed BCs in evolved MMS to test the full operator. |
| Farfield, characteristic inlet/outlet | Reuse qualified inviscid incoming/outgoing characteristic or exterior-state closure with regime checks. A prescribed stagnation temperature is not a static wall temperature. | Qualify a separate open-boundary family. For initial controlled tests supply viscous Dirichlet velocity/static temperature at fully prescribed inflow, and explicitly chosen extrapolated or traction/heat conditions at a sufficiently remote outflow. Backflow needs explicit reservoir data and a compatible viscous policy. Do not blindly add Dirichlet conditions to every Euler characteristic or assume zero normal gradient is nonreflecting. Test reflection, boundary work/heat and regime changes before user exposure. |

Use the characteristic count for the convective part and specify a
well-posed condition for the coupled viscous model. The number of
prescribed Euler characteristics is insufficient by itself to
derive a viscous boundary closure. Start with physically prescribed
closed walls. Qualify an explicit viscous open-boundary formulation
when the application requires it.
[Poinsot and Lele, compressible viscous boundary conditions](https://doi.org/10.1016/0021-9991(92)90046-2)

A zero-coefficient test of the **Euler model** uses the exact historical
dispatch and matched configuration. A comparison with a viscous
no-slip solution as $\mu,k\to0$ is different: wall layers and heat
gradients can remain dynamically relevant as their thickness tends to
zero. Compare inviscid-compatible boundaries and smooth solutions away
from layers for a limiting study. Even with transport disabled, a
different convective wall-reconstruction policy can change discrete
Euler results.

## Assembly and data contracts

```mermaid
flowchart TD
    G[Mesh and revolved metrics] --> C[Convective preparation]
    G --> D[Optional molecular preparation]
    U[Current conservative field] --> C
    U --> D
    C --> F[Shared oriented face integration and scatter]
    D --> F
    C --> S[Integrated cell source]
    D --> S
    F --> R[Integrated rates and boundary ledger]
    S --> R
    R --> I[Physical stages or steady update]
    I --> A[Accepted state and history]
```

A bounded two-pass prototype can assemble Euler once and add viscous
face/source contributions to the same trial assembly. This makes
sign/conservation checks independent and needs no second solver. It
adds a face pass only for active NS. If a fused path is justified, use
composition and construction-time selection of a concrete no-transport
or active transport policy, branching outside the mesh traversal (as
the current Linear/Traced dispatch does). Maintain an end-to-end
Euler specialization with identical operation order, quadratures,
ledger meanings and fallback reports. It needs no physical gradient
calculation, transport allocation or additional face pass. A
face-per-call runtime virtual dispatch or duplicating the complete
Euler traversal would incur costs without a demonstrated need. Measure
Euler timing on matched releases only when the wiring changes, and
report setup, hot-path allocations and assembly separately.

The convective and viscous signed cell rates are
$R_C^c=-\sum_f\Phi_f^c$ and $R_C^v=+\sum_f\Phi_f^v$ in each cell's
outward orientation. Place both pressure and hoop terms in the
integrated source ledger. The assembled physical rate is
$R_C^c+R_C^v+S_C^{\rm geom}+S_C^{\rm ext}$, while boundary totals
store outward $\Phi^c-\Phi^v$. Keep split terms available to diagnostics
without requiring a second complete residual field in the Euler path.

| Proposed responsibility | Contract, ownership and work | Unit or operator gate |
| --- | --- | --- |
| Gas thermodynamic queries | Own $\gamma,R$ as today. Validated scalars in, capacities and needed enthalpy out. $O(1)$ without allocation. Keep conversions shared, explicit units and finite positive state preconditions. | Round-trip, independent thermal identities and extreme range checks. Check identical Euler conversions. |
| Molecular transport | Own coefficients at construction, return finite admissible $\mu,k$ at a thermodynamic sample. Constant policy initially. Resolve any future temperature dependence outside the kernel API. $O(1)$ and allocation-free. | Independent SI values, zero/invalid inputs and capacity-domain tests. |
| Physical gradient workspace | Borrow fixed geometry, own compact fit rows and $(u_x,u_r,T)$ values/coefficients. Gather once per stage and solve three RHS in one stencil traversal. Require nonoverlapping views and reuse buffers after setup. Complexity $O(N_c+N_{\rm links})$. | Affine and parity recovery, rank/anisotropy, short-wave damping and wall data, with supplied exact gradients as controls. |
| Stress, heat and face flux | Value kernels take physical gradient, $u_r/r$, coefficients, velocity and oriented unit normal. Return stress/heat/traction/work with unique shared face rate and zero mass contribution. No heap storage. $O(1)$ per sample. | Analytic tensor/normal tests, antisymmetry, work and heat signs, independent angle of the meridional normal. |
| Physical boundary | Immutable group data. The prepared operator owns the geometry rows. Sample evaluation supplies compatible wall velocity, thermal value or flux and face traction. $O(N_b)$ resolved data and $O(1)$ per fixed sample. | Wall adhesion/shear, thermal sign, corner compatibility, unsupported regime rejection. |
| Hoop source and assembled rates | Source kernel receives the same physical stress contract and integrates with planar $2\pi$ weights. Spatial operation owns per-assembly rate, wave sums, optionally diffusion sums and tagged diagnostics. Each interior signed flux computed once. $O(N_f+N_c)$ for a fixed quadrature. | Cancellation on constant states, isolated hoop stress, manufactured integrated sources, stage rollback and cached trial reuse. |

For a double-based implementation the primitive scratch alone can
start at three doubles per cell (24 bytes) and an affine 2D derivative
scratch at six doubles (48 bytes). Add parity and optional per-face
diagnostic data only where needed. Measured memory totals must also include the geometry, allocation and
workspace overhead. Constitutive values can be local to
quadrature calls. Use bounded diagnostics and report storage and
allocations separately for accepted and trial work. Validate mesh
cardinality and finite/projectable geometry at setup.

## Explicit time and steady directions

The current convective scale is
$\lambda^c_C=\sum_f\int_f a_{\rm sig}\,dA/V_C$ in s⁻¹.
On a regular family this is $O((|\boldsymbol u|+a)/h)$.
For constant coefficients the longitudinal viscous kinematic scale is
$(4\mu/3+\zeta)/\rho$, the shear scale is $\mu/\rho$, and the
fixed-density energy diffusion scale is $k/(\rho c_v)$.
A practical initial $\nu_{\rm eff}$ is the maximum of these, with
face/adjacent-cell envelope values. The continuous scales alone do
not bound the discrete Jacobian. For scalar two-point diffusion
$\lambda^d_C=\sum_f A_f\nu_f/[V_C(n\cdot d)_f]$, including Dirichlet
owner-wall distances, is the diagonal positive magnitude in s⁻¹.
With nonnegative neighbor coefficients, Forward Euler maps into a
convex combination when $\Delta t\,\lambda_C^d\le1$ (including fixed
boundary contributions), and on a uniform two-sided 1D grid this gives
$h^2/(2\nu)$. A nonzero normal-gradient flux is a forcing and requires
a separate admissibility analysis.

Use this geometry as a first estimate for the actual NS operator,
enlarged where the correction, wall rows or axis source dominate.
For small verification meshes assemble finite-difference Jacobian
blocks of the full residual about admissible states, with
volume normalization and conservative variable scaling. Compare the
physical restrictions from convection, scalar diffusion and the
full operator. In particular write the frozen viscous row as
$\partial R_C^v/\partial U_J$ using face derivative contributions
and the hoop term, and form
$\hat d_C=(2V_C)^{-1}\sum_J\|D^{-1}(\partial R_C^v/\partial U_J)D\|_\infty$
for a fixed diagonal variable scale $D$. This reproduces the scalar
two-point magnitude for a homogeneous interior row. Inspect how
this estimate changes at walls and the axis, and compare it with
the cheaper conductance estimate before fixing recurring step code.
For a normal linear operator the Forward Euler modal requirement is
$|1+\Delta t\,\lambda|\le1$ for each eigenvalue $\lambda$. An imaginary
or nonnormal mode needs a different stability assessment than a
negative real scalar diffusion eigenvalue.
A hoop derivative near the axis can be
$O(\nu/h_r^2)$ in the first ring and belongs in that comparison.
Use a combined candidate restriction
$\Delta t\le C/\max_C(\lambda^c_C+\widehat{\lambda}^d_C)$,
or separate qualified bounds with the agreed margins. Keep the
estimate, geometry/conditioning factors and safety coefficient
visible. For a nonnormal or nonmonotone discrete operator, an
absolute row norm is a magnitude estimate, without a Forward Euler
contractivity proof. Check the amplification and perturbation
growth on representative grids and reject unsupported cases.
On smooth regular cells $\Delta t_d=O(h^2/\nu_{\rm eff})$.
Thin cells and the first ring can set the shortest scales. Low Mach
couples slow flow to acoustic propagation and can magnify the number
of required steps. Hot or low-density regions can give large local
diffusivities, particularly once transport depends on temperature.
Compare QUAD, TRI and mixed connectivity explicitly.

One common physical step is used on all cells. For SSP-RK2 use
$U^{(1)}=U^n+\Delta t L(U^n)$,
$U^{(2)}=U^{(1)}+\Delta t L(U^{(1)})$ and
$U^{n+1}=(U^n+U^{(2)})/2$, checking both trial states, stages and
the accepted final combination. In the Euler code the isolated second
Euler substep is checked when ConservativeContraction is selected.
The proposed NS contract checks it for every active transport case
while preserving the historical Euler behavior. Evaluate time-dependent
prescribed data at the corresponding stage times. Reduce the
common trial step when a trial-stage state fails an admissibility or
step-scale check. Preserve accepted time, field, flux ledger and
monitor on rejection. Increment attempted-work diagnostics such as
rejected-attempt counts. Validate the final assembly and recycle it
after acceptance. Separate recoverable candidate failure from
invalid initial/BC/model data, nonrepresentable rates and exhausted
positive, representable steps. For physical time a usable minimum
also requires $t+\Delta t>t$ and a finite $t+\Delta t$.
A user-visible minimum or retry cap, if used, must fail explicitly
with the limiting cell, mechanism, attempted step and stage.
Report accepted convective and diffusive bounds separately. SSP arguments inherit a Forward Euler
property under its step restriction. They provide no independent
positivity guarantee for this discretization.
[Gottlieb, Shu and Tadmor, SSPRK(2,2)](https://www.math.umd.edu/~tadmor/pub/linear-stability/Gottlieb-Shu-Tadmor.SIREV-01.pdf)

Density and internal-energy positivity of an isolated state, admissible
convective traces, physical boundary values and admissible accepted
updates are separate checks. For example, a momentum increment at
fixed $\rho E$ can decrease internal energy, and energy conducted out
of a cell can do likewise. A converging steady run and admissible
stage tests do not establish invariant-domain preservation. Use the
transactional machinery and diagnose the failure mode. Keep signs and
stage weights on outward $q_n$, inward $\boldsymbol u_w\cdot t_v$,
convective flux and both parts of the geometric radial source, so
accepted balance defects are auditable. A wall traction can exert an
axial/radial force with zero mechanical power on a stationary wall.

ForwardEulerLocal can use the same local stability estimates and
a global rejection factor. IRS can smooth the full normalized residual
as an experimental update direction, with convergence measured on the
raw full residual and with no claim of general benefit. Scalar LU-SGS
can retain its graph, sweep storage and variable scaling. An NS
approximation should test direct $A_f\mu/(n\cdot d)$ and
$A_fk/(n\cdot d)$ couplings, coupled work/traction, wall rows, and
the integrated hoop/source Jacobian. A wider physical WLS stencil
changes the derivative footprint. Compare a compact approximation
with a differentiated full small-mesh residual and measure damping,
rejects and memory before qualification. Keep historical Euler
Scalar LU-SGS unchanged, and qualify explicit NS before this work.

## Configuration and continuation

The existing resolved dictionary/catalogue infrastructure can validate
an equation choice independently of the flux, reconstruction, limiter,
positivity, gradient discretization and stepping method. A future
typed physical block contains gas data, molecular transport and physical
wall/reservoir data. Numerical controls contain face-normal/gradient
methods, quadrature and convective/diffusive step controls. Validate
finite positive active data, mutually compatible thermal/mechanical
conditions and qualified combinations before allocation or run. Keep
the historical default as Euler, all current Euler report fields and
the existing executable until successful configuration tests guide an
application extension. Report effective active/derived values,
units, qualification, stability/rejection and flux/heat history
through the existing report infrastructure.

Exact restart must match physical equations, coefficients/constitutive
laws, mesh/EOS, all boundary functions and forcings, numerical
options and stage/monitor and ledger identity. The current v1/v2
formats remain Euler formats. NS continuation needs its own
versioned identity and acceptance tests. The present
`read_euler_initial_field` still matches the Euler mesh/EOS/BC
identity. A future explicit cross-model import can validate the source
payload against its **source** identity, require same mesh/ordering
and EOS/energy convention, verify field admissibility and resolve NS
walls separately. Begin with fresh time/iteration/monitor/balance
history and reassemble the full residual. No v1/v2 relabeling or
present-day promise of remapping. The generic planar field transfer
is not a conservative revolved remapping contract.
[Existing restart and initialization contracts](EulerContinuationCheckpoint.md)
· [Resolver and reports](EulerCaseConfiguration.md)

## Implementation order

| Mission | Scope and exit gate |
| --- | --- |
| NS-2 | Add calorically perfect gas capacity/enthalpy queries needed by transport and a validated constant molecular transport value type. Tests cover units, extreme inputs and exact historical Euler conversion behavior. |
| NS-3 | Prototype physical gradients and axis-regular stress/heat kernels with independent tests. Use manufactured Dirichlet/axis rows to assess WLS, face correction and conditioning before selecting the axis-face rule. |
| NS-4 | Add shared viscous face rates and hoop source to an isolated residual path. Test cancellation, quadrature and the disabled Euler path. Use supplied exact gradients to separate integration from differentiation first. |
| NS-5 | Add physical wall contracts, no-slip, isothermal and adiabatic conditions, then qualify open conditions one at a time. An initial closed manufactured case can be assembled before general open boundaries. |
| NS-6 | Connect ForwardEuler and SSP-RK2 to the full operator, stage diagnostics, combined step bounds and rollback. Use the existing Euler transactions and test the full physical boundary before accepting a trial. |
| NS-7 | Execute the staged verification plan on regular QUAD, TRI and hybrid first and separately on stretched/skewed families. Freeze the accepted numerical scope and report failures as unresolved evidence. |
| NS-8 | Extend local steady stepping, then consider IRS and a separately qualified NS LU-SGS approximation. Keep raw convergence and exact continuation checks distinct from acceleration. |
| NS-9 | Expose qualified options through configuration, reports and a deliberate NS continuation/initialization contract. Preserve Euler defaults and checkpoint compatibility. |

This order allows constitutive verification before selecting the
difficult near-axis face gradient and postpones solver generalization
until a coupled residual and its boundary data are exercised.
