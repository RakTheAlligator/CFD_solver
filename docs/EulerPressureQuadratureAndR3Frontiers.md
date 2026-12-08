# Compatible pressure quadrature and R3 boundary qualification

## A rectangular cell with axial flow

For \(C=[x_-,x_+]\times[r_-,r_+]\), let \(x_i,r_j\) be the two-point Gauss abscissae in each coordinate and let \(\Delta x=x_+-x_-\), \(\Delta r=r_+-r_-\). The rule on each radial face has weight \(\pi r_\pm\Delta x\) per \(x_i\). For identical radial-face traces at a given \(x_i\), zero radial momentum, and an axial state independent of radius, the radial components of the physical and Rusanov fluxes reduce to \(p(x_i)n_r\). In particular Rusanov dissipation in the radial momentum equation is zero for this state. On an outer slip wall aligned with the axial flow the wall pressure equals the interior pressure. At \(r_-=0\) the inner radial face has zero area. Axial faces have no radial pressure term and their radial momentum flux vanishes under compatible boundary data.

The geometric source uses the meridional measure \(2\pi\,dA\). With the tensor rule its weight at each \((x_i,r_j)\) is \(\pi\Delta x\Delta r/2\). Thus the contribution from its two radii at fixed \(x_i\) is \(\pi\Delta x\Delta r\,p(x_i)\), exactly the pressure-flux weight difference at that abscissa in real arithmetic. This holds for arbitrary \(p(x_i)\), including the rational pressure of a conservative affine state with varying density. It is a property of the assembled radial pressure terms. It requires the reconstruction and boundary closures to deliver the compatible traces and does not imply radial invariance on arbitrary meshes.

The tensor rule is the default in the Gauss-two-point reconstructed operator on every axis-aligned rectangular QUAD, including rectangles in mixed meshes and any cyclic first node. The exact geometric predicate tests coordinate equality on opposite edges. It does not approximate a distorted cell by its bounding box. Skewed QUAD and TRI retain the positive degree-two triangle rule, as does the historical one-point face comparison. The constant state reconstruction with Forward Euler keeps its cell-constant geometric source. The rectangle changes the experimental Gauss-two-point operator for both the limited and unlimited cases.

Two-point Gauss quadrature integrates cubic polynomials in one coordinate exactly. The rectangle source therefore remains exact for \(p\) quadratic in \(r\); the radial face formula integrates \(rp\) of degree three along a straight segment. A regular representable \(p=p_0+\beta r^2\) gives the volume-normalized acceleration \(-2\beta\langle r\rangle_V\) including in the first radial row. For the other supported shapes the existing triangle rule includes \(r^2\) in its exact polynomial space. The affine and quadratic radial operator tests cover skewed QUAD, both TRI orientations and hybrid cells. No artificial cancellation is applied when \(p\) has genuine radial variation. [NIST DLMF §3.5(v)](https://dlmf.nist.gov/3.5#v)

The divergence identity \( \int_C p\,dA=\int_{\partial C}rp n_r\,ds-\int_C r\,\partial_r p\,dA\) also holds before discretization. A split based on that identity would have to use each cell's own reconstructed pressure in its surface term. Using the shared numerical pressure in that identity would cancel part of the discretization and could alter pressure-jump effects. The split also requires a pressure derivative and a sufficiently accurate volume rule. The tensor construction is smaller and addresses the demonstrated defect directly. On triangular and skewed grids, there is generally no shared axial Gauss abscissa for the relevant edges. A compatible source rule alone would also leave the trace and boundary discrepancies on those grids.

The source weights and points are set up with the pre-existing quadrature storage. Each rectangular pressure source now evaluates four states instead of six; other cells retain their counts. In the two matched unlimited short runs at \(N=32\), elapsed assembly times were 0.309 to 0.302 s on the annulus and 0.285 to 0.275 s in the tube. These paired observations include the rest of the operator and do not establish a general speedup.

## Independent tests and Sod

The new regression uses \(\rho=1+0.8x,\ m_x=0.15+0.9x,\ m_r=0,\ \rho E=3+0.2x\) on a rectangular annulus and tube. Its cell means are exact and its pressure is rational. The test checks the radial residual over the whole mesh using both linear and parity bases and the existing \(4\times10^{-13}\) rate tolerance. It exercises a cyclic rotation of the rectangular connectivity on the tube. The independent balance reconstruction sums the geometric source and the shared oriented face fluxes. Replacing only the new quadrature object with the object from `db6a607` makes this test fail on a radial rate of order \(10^{-6}\). The other spatial tests in that run pass.

In the original \(100\times4\) Sod diagnostic at \(t=0.05\), vertex R3 with the native matched rule now gives \(\max|u_r|=8.834874115\times10^{-17}\) against the historical \(2\times10^{-12}\) guard. The initial result with the fan rule was \(1.050801251\times10^{-6}\). The corrected run accepts all 500 steps, with no rejection. Density stays positive (reported range \(0.123288\) to \(1.00304\)) and pressure stays positive (reported range \(0.0984320\) to \(1.00376\)). The maximum per-step balance defect is \(8.89\times10^{-16}\). These results qualify the rectangular pressure balance independently of the bounds policy, and leave the general admissibility question open.

On the unlimited QUAD annulus and tube at \(N=32\), same-state comparisons to the historical rule over \(t\le1/16\) change any archived regional error norm of the four fields by at most \(5.39\times10^{-13}\) and \(1.08\times10^{-10}\), respectively. The experiment aligns the initial means, SSP-RK2 step sizes, boundaries and forcing. The change is measurable, and reconstructed QUAD results in general are no longer bitwise identical across the two quadratures. Pure TRI uses exactly the previous assembly rule.

## Localization during evolution

The diagnostic executable reuses the MMS fixture, exact volume means, additional sources and the production SSP-RK2 integrator. It samples accepted states at \(t=0,1/64,1/32,1/16\). The boundary region consists of all cells in the first row of parents next to an axial end, radial wall or axis; corners are also tabulated separately. The fixed interior is at least \(1/8\) from all boundaries, the next band is between one and two parent rows, and hybrid cells on the two sides of the interface have their own category.

Each snapshot records the ratios with the actual parity-dependent anchors, separately for flux and source. It reports volume-weighted \(L_1,L_2,L_\infty\) of \(1-\phi\), as well as the norms of the physical conservative trace correction. For the trace norm, each cell contributes its maximum absolute limited-minus-unlimited point value in that point family. These corrections and the solution error use different scales. In the odd component the ratio belongs to the reduced variable \(m_r/r\) while the trace correction is reported in physical momentum density.

To isolate the boundary forcing, a separate diagnostic binary can suppress the contraction inside or outside the boundary-parent band. The mask is applied at all assembly stages. A snapshot measures the candidate full limiter on every cell even when the trajectory uses a restricted mask. Neither mask is present in the solver. On the TRI tube at \(N=32\), with 64 fixed steps, the radial solution errors at \(t=1/16\) are:

| Contraction enabled | Global \(L_2\) | Fixed interior \(L_2\) | Four corners \(L_2\) |
|---|---:|---:|---:|
| All cells | 5.4647e-4 | 4.5854e-5 | 1.6285e-3 |
| Boundary parents | 5.4633e-4 | 4.5544e-5 | 1.6290e-3 |
| Cells outside boundary parents | 1.0023e-5 | 2.8288e-6 | 1.7706e-5 |
| Unlimited | 1.0023e-5 | 2.8288e-6 | 1.7706e-5 |

The fixed interior sees the boundary-driven error with all four variables still saturated at every sampled flux and source point. For radial momentum in the next band, the flux counts in the three ordered ratio classes are \(0/0/1392\) initially, \(2/2/1388\) at \(1/64\), and \(0/7/1385\) at \(1/16\). At the final snapshot the maximum resulting flux trace change there is \(2.72\times10^{-5}\); the source change is \(1.46\times10^{-5}\). In boundary parents the volume-weighted radial RMS of \(1-\phi\) is 0.484 at the end and the RMS physical flux-trace contraction is \(2.77\times10^{-3}\). Energy still has the smallest coefficient in the corner region. Thus secondary activations occur close to the boundary, but they are not needed to explain the much larger error in the fixed interior of this TRI case. On the \(N=16\) hybrid, at the end 16 of 1,440 fixed-interior radial flux samples have \(1\le y<2\), with a maximum radial correction of \(4.88\times10^{-6}\). At the hybrid interface the radial flux RMS correction is \(2.07\times10^{-3}\). The diagnostic establishes a mechanism on these short evolutions and does not exclude other mechanisms on longer or rougher runs.

The three targeted resolution pairs use \(t=1/16\) and halve the time step from \(N=16\) to 32. The listed quantities are global error norms for radial momentum at \(N=32\) and the two-level slopes:

| Case | \(L_1\) | \(L_2\) | \(L_\infty\) | Orders \(L_1,L_2,L_\infty\) |
|---|---:|---:|---:|---:|
| Annulus QUAD | 5.61e-4 | 1.07e-3 | 3.37e-3 | 0.86, 0.60, 0.57 |
| Tube QUAD | 5.04e-4 | 1.05e-3 | 3.39e-3 | 0.88, 0.61, 0.55 |
| Tube TRI | 2.33e-4 | 5.46e-4 | 2.49e-3 | 1.40, 1.10, 0.86 |

The raw evidence lists the norms of all four components and the regional errors. At \(N=32\) tube QUAD, halving the time step again changes the radial global norms by 0.0059%, 0.0267%, and 0.0729%. The archived longer runs provide step-division checks for the other mesh families. These short slopes are separate from the archived \(t=1/8\) slopes. All complete short runs accepted every requested step, maintained positive reported cell means, and had maximum per-step balance defects below \(1.8\times10^{-15}\). An initial diagnostic attempt at the coarser TRI \(N=32\) step size hit the existing second-stage CFL bound. Those records are retained and excluded from the error comparison. The earlier corner-instability regression also passes with the source change. No new spectral claim follows.

## Boundary bounds and selection

For a left boundary at \(x=0\) and a real cell centered at \(h/2\), an increasing affine conservative component \(q\) attains its real-cell mean minimum in the first cell. With \(q(x)=q_0+g(x-h/2)\) and \(g>0\), the exact trace is \(q_0-gh/2\). Real-cell bounds give \(a=0\); an envelope enforcing them cannot keep the exact conservative affine polynomial. An axis contact term can have the same issue for \(q(r)=q_0+\beta r^2\) with \(\beta>0\), since the first weighted mean exceeds the axis value. The odd reduced variable follows the analogous \(r^2\)-weighted mean relation.

A virtual mean obtained by a full-cell affine extension supplies \(a=gh\) in the axial example, just enough for \(y=2\). Its safety depends on the extrapolation. For a first cell on a density plateau of 0.1 and a second cell on a plateau of 1.1, the identical two-cell extrapolation interprets the jump as \(g=1/h\), produces a virtual mean of \(-0.9\), and admits the face trace \(-0.4\) with \(y=2\). This exact two-cell counterexample applies even to strict R3, and shows why a ghost or geometry-based enlargement inferred from that stencil alone cannot serve as a general bound correction. At an oblique boundary or a two-boundary corner, additional directional information would be required. Restricting the extension to small or apparently smooth slopes would need a separate, independently verified mechanism for distinguishing gradients from unresolved waves.

| Boundary | Information available to a bound construction |
|---|---|
| Axis | Parity of the analytical continuation. Reflecting radius duplicates the reduced means used in \((x,r^2)\); it adds no radial span to the envelope. The flux measure is zero at the axis. |
| Slip wall | Impermeability and the interior-driven wall pressure. Reflection supplies a candidate normal momentum sample at a flat wall under an appropriate symmetry assumption. Tangential components and pressure are still determined by the flow; an arbitrary wall flux state cannot act as an exterior volume mean. |
| Farfield | A prescribed exterior primitive state for the Riemann problem. At a subsonic interface the trace also contains outgoing interior information. The exterior state need not equal a smooth continuation of the interior cell averages. |
| Total-conditions and mass-flow inlets | The given stagnation data and direction or the imposed group mass flow. The code combines these with an outgoing invariant, and the recovered state depends on the sampled interior. |
| Supersonic inlet | The full imposed primitive trace is available. Converting that trace into a second-order ghost mean still requires a normal extension and compatible tangential variation. |
| Pressure outlet | Static pressure is prescribed for subsonic outflow. Other outgoing characteristics are interior quantities. The prescribed pressure is ignored in the supersonic regime. |
| Supersonic outlet and transmissive | Interior extrapolation is the flux closure. There is no independent exterior conservative mean to add to a stencil. |

The distinction between prescribed and outgoing information follows the normal characteristic formulation. [Poinsot and Lele, *Boundary Conditions for Direct Simulations of Compressible Viscous Flows*](https://ntrs.nasa.gov/citations/19920065566)

No general boundary enlargement was found that keeps the demonstrated conservative, regular contraction and excludes the jump counterexample while respecting these boundary contracts. The current bounds and the independent R3 scalar function are retained. R3 remains useful as a reference candidate for a shock-limiting slope contraction. Its one-sided accuracy loss precludes qualifying it as the sole default for second-order smooth flow. Positivity development can proceed independently on the evidence above. It needs an admissible anchor at every sampled face and source point, an admissibility check or certified contraction for reconstructed traces, and a stage-wise condition on conservative means. These are separate from the issue of extending the bounds at a boundary.

## Reproduction and limits

The corrected diagnostic uses the configured GCC Release build with the optional verification targets enabled.

```bash
b=.quality-tools/build/gcc-release
mkdir -p output/verification
out=$(mktemp -d output/verification/euler-r3-source-frontiers.XXXXXXXX)
timeout --kill-after=.1s 2s "$b/cfd_axisymmetric_euler_sod" "$out/sod" \
  parity ssprk2 short --limiter nishikawa-r3 --limiter-bounds vertex
```

Local evidence is under `output/verification/euler-r3-source-frontiers.LCwe4De9/`. It includes the diagnostic source and mask patch, build commands, exact arguments, timings, CSV output, the regression's negative control and checksums. Previous evidence under `euler-r3-bounds.VNKPzS6U` and `euler-nishikawa-r3.Q9h3FPLG` was reused without modification.

The complete formatting check passes. The two affected suites pass in GCC Release and in pinned Clang ASan/UBSan, and pinned clang-tidy passes its blocking rules on the three changed C++ translation units. Earlier checks of the rest of the R3 implementation are reused. The budget ledger includes the earlier 108.59 s of numerical work and 93.70 s of static analysis. No \(N=64\), F4, general benchmark, exhaustive CTest suite, or new full-duration MMS campaign was run.
