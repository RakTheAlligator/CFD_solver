# Experimental mean–variance Euler wall reconstruction

The reference is `7cabe05` and the three preceding uncommitted studies.
The default boundary reconstruction is `None`. `MeanVariance` enables
an experimental change to the reconstructed momentum on named SlipWall
patches. The interior face fluxes, geometric pressure source, physical
wall flux, and time integrators use their existing implementations.
[Axial study](EulerBoundaryCompatibleReconstruction.md)
· [Axial qualification](EulerBoundaryCompatibleReconstructionQualification.md)
· [Geometric qualification](EulerBoundaryCompatibleReconstructionGeneralization.md)

## Exposed geometry

The accepted geometry is a straight, axis-touching, uniform tensor-product
QUAD tube with at least two cells in each direction. Both axial ends
are plane patches. The outer wall is a cylinder of positive radius.
The axis must remain identified by `Axis`. It has no revolved wall area
and cannot be selected. Transmissive axial ends and SlipWall axial ends
are supported for the unlimited fit. The outer cylindrical patch must
have a SlipWall closure.

Only named patches in `boundaryReconstruction/patches` contribute rows.
All faces in each selected patch contribute, and other patches retain the
historical reconstruction. The physical closure must be SlipWall on
selected patches. Unknown names, duplicate names, empty selections and
non-SlipWall selections are rejected. There is a dedicated early option
check and a separate check on the actual prepared mesh, including face
alignment, uniform spacing in both directions and coverage of the four
sides. These geometric comparisons scale with the local edge or domain
length in the relevant direction. A rectangle described in the input
alone does not qualify its mesh. No fallback is performed.

The axial-plus-cylindrical corner has one wall face in each orientation
on an aligned corner cell. The two normal-momentum blocks decouple on
that geometry. Both fits still act on the same thermodynamic trace and
can influence its pressure together. The combined selection was tested
with independent frozen ledgers and evolved closed MMS, keeping the
conservative flux and geometric source assembly in both.
Inclines, skewed or graded grids, TRI and hybrid configurations are
outside the exposed geometry. The inclined and exact-fit controls
remain in the verification programs. The tests exercise rejected mesh
shapes and accepted uniform meshes scaled by $10^{-3}$, $1$ and $10^3$.
[Geometric preparation](../src/compressible/reconstruction/AxisymmetricEulerWallReconstruction.cpp)

## Compatibility

All exposed configurations require `AxisParity`, `SSP-RK2`,
`Contraction` and the standard automatic real-cell stencil.

| Option | File-driven `MeanVariance` scope |
| --- | --- |
| Rusanov | Unlimited or Nishikawa R3 with Vertex in the restricted cylindrical case below |
| SLAU2 | Unlimited with `Reject` fallback |
| HLLC, HLLE, AUSM+-up | Outside the exposed matrix |
| SSP-RK2 | Supported in physical time |
| ForwardEuler | Outside the exposed matrix |
| ForwardEulerLocal | Stationary verification pilot |
| Scalar LU-SGS and ImplicitJacobi | Outside the exposed matrix |
| Nishikawa R3 and Vertex | Rusanov with one selected cylindrical SlipWall patch and two Transmissive axial ends |
| Face and WLS R3 bounds | Outside the exposed matrix |
| ConservativeContraction | Required for both exposed configurations |

This scope keeps the Rusanov Sod result separate from the limited closed
wall and inclined experimental results. The Sod setting uses the
historical R3 defaults and reference scales. Its qualification supplies
no general shock or near-vacuum guarantee.
[Transient compatibility](../src/compressible/solvers/AxisymmetricEulerSolver.cpp)

## Case setup and reporting

In `system/meshDict` choose `geometry/type rectangle`, positive length and
height and `mesh/cellType quadrilateral`. Add the explicit option
`uniformTensor true;` inside the `mesh` block. The independent panel
counts are $\max(2,\lceil L/h\rceil)$ and $\max(2,\lceil R/h\rceil)$ for
`mesh/size h`. The historical generator remains the default. The `axis`
patch is extracted from the lower side using the same application rule
as for the historical mesher. The option can also construct a tensor
mesh when `boundaryReconstruction/type` is `None`.

For a closed tube with `SlipWall` on `inlet`, `outlet` and `wall`, a
smooth `system/fvSchemes` selection is

~~~text
convection
{
    flux SLAU2;
    fallback Reject;
    reconstruction AxisParity;
    limiter { type None; }
    positivity Contraction;
}
boundaryReconstruction
{
    type MeanVariance;
    patches "inlet outlet wall";
}
~~~

Use the existing `solver/regime Transient` and `timeIntegration/scheme
SSP-RK2` options. A single patch can be written `patches wall;`.
Multiple names are space-separated inside one quoted dictionary value.
Names are case-sensitive. The ordering has no numerical significance.
Older dictionaries can omit the entire block. The terminal and JSON
option catalogues show `None` and `MeanVariance` with their
qualification. Resolved JSON and HTML show the input patch selection,
the derived `WallMeanVariance-1` formulation and the scientific scope.
A dry-run validates options and leaves the mesh field null. Preparation
constructs the mesh, resolves physical conditions and checks actual
geometry and initial residual. A completed or paused active run includes
the canonical patch set and qualification in metadata. Historical run
metadata retains its previous representation.
[Configuration guide](EulerCaseConfiguration.md)

## Common numerical implementation

The mean–variance preparation in `cfd_compressible` constructs the
normalized normal-momentum face rows and solves the four-by-four local
systems from the geometric qualification. It stores a contiguous list
of maps for cells owning selected faces. Adjustment preserves each
mean-centered polynomial's volume mean and the odd trace at the axis.
On an axial or cylindrical-only cell only its active momentum pair is
written. The spatial operator applies the map after its real-cell WLS
and before the existing slope limiting and contraction. The same final
coefficients feed both flux and pressure-source quadratures. Its
historical path holds an empty pointer in the linear workspace and
performs no extra fit preparation or cell pass. The geometric and
axial mean–variance verification controls use the same local operator.
The latter selects only axial faces, while the former can deliberately
construct the research-only inclined cases. Reflected, exact,
surface-mean and original pointwise soft fits remain separate controls.
[Spatial assembly](../src/compressible/spatial/AxisymmetricEulerSpatialOperator.cpp)

The condensed maps retain the earlier means, parity, uniform-state
balance and shared-face conservation checks. The integrated matched
frozen points reproduce the phase-three geometric pilot for both fluxes.
The axial-wall component including its corners stays at 35.98 versus
62.97 historically. The cylindrical-only radial wall component is
32.39 versus 58.07 historically on QUAD N=16 at Mach 0.001. The 32 by 2
axial standing/alternating and 3 by 24 cylindrical standing/alternating
SLAU2 records also reproduce the archived pilot. Axial standing radial
RMS divided by amplitude is $4.31\times10^{-11}$. The fitted delay is
$-3.35\times10^{-4}$ in the axial and $+4.33\times10^{-5}$ in the
cylindrical standing controls. Their previously defined screens pass.
The previous reflected-pulse and corner results remain in their own
qualification archive.

Native `SSP-RK2`, a common 256-step sequence to $t=.125$ on N=16, and
exact closed-MMS conservative cell means give the following RMS
errors. Pressure is divided by $M^2$, velocities by $M$.

| Flux | Mach | Pressure historical → geometric | Axial velocity historical → geometric | Radial velocity historical → geometric |
| --- | ---: | ---: | ---: | ---: |
| SLAU2 | 0.001 | 2.08533 → 1.45572 | 0.00197917 → 0.00153860 | 0.00172235 → 0.00132173 |
| SLAU2 | 0.01 | 0.209266 → 0.145766 | 0.00197287 → 0.00153604 | 0.00171970 → 0.00132003 |
| Rusanov | 0.001 | 2.92405 → 1.32411 | 0.00512526 → 0.00478748 | 0.00572669 → 0.00533002 |
| Rusanov | 0.01 | 0.292426 → 0.132388 | 0.00512646 → 0.00478856 | 0.00572774 → 0.00533097 |

Every combined-wall MMS trajectory closes its integral ledger within
$5\times10^{-16}$ in the test units, with zero rejections and zero
contraction activations. Weak-Mach amplification of the normalized
errors persists. Uniform ring widths in the aligned axial control
support invariance to rounding, while the prior graded-ring
counterexample remains valid. The scope does not include global order
claims. Inclined wall defects and the acoustic delay issues remain as
documented in the geometric report.

Rusanov Sod at N=100 by 4 and $t=0.05$ uses the established short
reference and the same SSP-RK2 step cap. With R3, Vertex and contraction,
RMS and maximum errors match the historical-fit comparison at reported
precision. The maximum radial speed is $8.83\times10^{-17}$, below
the historical $2\times10^{-12}$ criterion. Density and pressure minima
are 0.1231 and 0.09834. No positivity repair occurs. The earlier active
stress check demonstrates that a successful contraction can change or
increase the wall-normal defect even when means and parity hold. An
exact trace under a contraction needs its own compatible admissible
reference.
[Native MMS](../verification/compressible/EulerWallIntegration.cpp)
· [Sod pilot](../verification/compressible/AxisymmetricEulerSod.cpp)

## Continuation and historical non-regression

Version 2 already has a length-delimited numerical identity block. With
`MeanVariance` it appends the formulation tag `WallMeanVariance-1`
and a count followed by the sorted patch names. The selection becomes
part of the typed in-memory restart state as well. Altering the type or
selected patch set invalidates exact restart. The same patch names in
a different order retain identity. The physical block, native payload
and integrity footer use their existing layouts. With `None`, the
additional identity block content is absent and historical v2 writes
remain byte-identical. v1 retains its historical range.

For each exposed flux, a nonuniform public field initialized a closed
case on the tensor mesh. Continuous and interrupted/resumed SSP-RK2
runs gave byte-identical final checkpoints, fields, balance ledgers and
metadata. The observations over their shared segment match exactly.
Changing the policy and changing the patch set both reject `Restart`.
`InitializeFrom` accepts the same physical identity with changed patch
selection. The authentic phase-three reader also rejects a selected
MeanVariance v2 checkpoint for exact restart and accepts its physical
initialization. It can read the historical v2 written by the new
binary. Separate app witnesses with each of the five historical fluxes
and a steady Rusanov witness have byte-identical checkpoint, field,
residual, balance and metadata files against the phase-three executable.
[Continuation contract](EulerContinuationCheckpoint.md)
· [Application regression](../tests/app/EulerCaseWorkflowTests.py)

## Performance and future stationary work

A paired Release probe compiles the authentic phase-three and current
operators on the same 32 by 32 mesh. It measures setup and repeated
untraced spatial assembly separately on P-core 4, with five interleaved
repeats of 101 assemblies. The median setup time was 614 µs for the
phase-three binary, 605 µs for the current historical path and 624 µs
with the fit selected. Median assembly times were 1512.60, 1515.57 and
1513.39 µs respectively. Sample ranges overlap and the 0.20% change in
the historical median is smaller than the measured run-to-run spread.
The probe counted 31 setup calls to ordinary or aligned C++ `new` for
both historical paths and 54 for the active options and operator. It
observed zero allocation calls in the warm assembly loops in all three
paths. It does not instrument arbitrary `malloc` or measure end-to-end
application throughput. The earlier study contains the per-map cost and
storage breakdown. Boundary row construction and fixed-size solving can
be reused independently for future boundary fits. The scaled convective
coefficients remain separate from physical viscous gradients.

The prior closed stationary investigation found agreement between
pseudo-step-weighted residuals and observed inventory increments to
$6.70\times10^{-17}$. A common step preserves mass and energy to
$1.89\times10^{-16}$. The local pseudo-time weighting explains the
drift observed on short trajectories. The cause of long-term stagnation
remains unestablished. Treat global inventory constraints in closed
domains as a separate steady-method project, with per-step integrated
ledgers and independent residual and convergence criteria. The current
transient qualification is independent of that question.
[Stationary inventory investigation](EulerBoundaryCompatibleReconstructionGeneralization.md#closed-stationary-inventories)

## Reproduction and decision

The ignored archive `output/verification/euler-wall-integration.pIcqnzM3`
records the exact commands, source snapshots, raw numerical files,
preservation fingerprints and separate monotonic 120-second guards.
With pinned CMake, GCC Release, `BUILD_VERIFICATION=ON`,
`BUILD_TESTING=ON`, run the new pilots serially.

~~~bash
p=output/verification/euler-wall-integration.pIcqnzM3
b="$p/release"
timeout -k .3s 12s "$b/cfd_euler_geometric_wall_dynamics" integrated
timeout -k .3s 14s "$b/cfd_euler_wall_integration"
timeout -k .3s 12s "$b/cfd_axisymmetric_euler_sod" "$p/new-sod-check" wall-parity ssprk2 short \
  --limiter nishikawa-r3 --limiter-bounds vertex --positivity contraction
ctest --test-dir "$b" --output-on-failure -R 'euler_case_workflow_wall_reconstruction|euler_checkpoint'
~~~

The configured GCC Release CTest suite passed 86/86, including the new
workflow. After the final targeted static-analysis corrections, three
affected Release CTests and five Clang ASan/UBSan CTests passed. The
repository-wide format check and Python syntax check passed. The scoped
clang-tidy comparison covers directly changed and relevant dependent
translation units. Earlier archives are verified by SHA-256. The full
scientific campaigns, a full sanitizer suite and GitHub Actions on these
local changes remain outside the validation scope.

**Decision A.** The option is available experimentally within the
explicit geometry and compatibility matrix above. The original boundary
reconstruction remains the default. Broader geometry and steady methods
retain their pilot status and their documented caveats.
