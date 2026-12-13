# Quadrature control points and bounds for Nishikawa R3

This note qualifies the construction of bounds for the opt-in R3 limiter. [EulerNishikawaR3.md](EulerNishikawaR3.md) defines the scalar function, conservative application, and reference face-neighbor results. The three neighborhoods use the same scalar function, quadrature points, increments, and conservative contraction.

The results here use the historical six-point source rule on QUAD. The [pressure quadrature and boundary follow-up](EulerPressureQuadratureAndR3Frontiers.md) incorporates the compatible rectangular rule and measures boundary forcing in short limited evolutions.

## Analytic check on square cells

Let \(a\) be the excursion allowed on the sign of the reconstructed increment and \(b\) its absolute magnitude. In [Nishikawa's original paper, Eq. (3.11) and Appendix A](https://doi.org/10.2514/6.2022-1374) ([full paper](https://www.researchgate.net/publication/357557100_New_Unstructured-Grid_Limiter_Functions)), the unregularized R3 function for \(0\le y=a/b<2\) is
\[
  \phi_3(y)=1-\frac{(2-y)^2}{y^3+y^2+4}.
\]
It saturates at \(y=2\). The Barth–Jespersen function \(\min(1,y)\) saturates at \(y=1\). CFD_solver returns exactly one when \(b=0\) or \(a\ge 2b\). The [SU2 source for R3](https://github.com/su2code/SU2/pull/2006/files) uses the same saturation convention. No SU2 source is incorporated.

On a Cartesian square of side \(h\) with \(q=x+r\), the cell means coincide with midpoint values. The maximum absolute face-Gauss increment is \(b=(1/2+1/(2\sqrt3))h\). At an interior cell, face neighbors give \(a=h\), so \(y=1.267949192\) and \(\phi=0.929912843\). The trace changes by \(0.055276\,h\) at that point even with an exact fitted slope. The diagonal neighbor gives \(a=2h\), \(y=2.535898385\), and \(\phi=1\). The largest increment at the six points of the fan rule for the geometric source is \(h/2\) for this field and this diagonal, which already gives \(y=2\) with face neighbors. Using the full WLS stencil gives the face result on this interior square because the fit uses the first face ring there.

Let \(R\) denote the meridional midpoint radius. The axisymmetric volume measure has weight \(r\), so the exact mean of \(q=x+r\) is \(x_C+R+h^2/(12R)\). For the parity basis take \(q=x+r^2\) and use either the even conservative mean or \(m_r=rq\) in the odd basis. The corresponding anchors are
\[
 q_C^{\mathrm{even}}=x_C+R^2+h^2/4,\qquad
 q_C^{\mathrm{odd}}=x_C+\frac{R^4+R^2h^2/2+h^4/80}{R^2+h^2/12}.
\]
The odd anchor uses weight \(r^2\), as required by preservation of the physical mean of \(m_r\). The oracle uses the analytic traces with these anchors and computes both real-cell envelopes independently of the C++ implementation. On \(N=32\) squares of the unit tube, it gives the following interior ratios for the point with the lowest coefficient (ties among fully saturated points are reported by smallest \(y\) in the oracle).

| Field | Face points, face / vertex bounds | Source points, face / vertex bounds |
|---|---:|---:|
| \(x+r\) | 1.2599 / 2.5194 | 1.9800 / 3.9594 |
| Even \(x+r^2\) | 1.2433 / 2.4866 | 1.9427 / 3.8853 |
| Odd \(m_r/r=x+r^2\) | 1.2353 / 2.4706 | 1.9232 / 3.8464 |

In the first radial row \(R=h/2\), for the linear axisymmetric case the bound toward negative values is \(h\), and the corresponding face increment has magnitude \((1/2+1/(2\sqrt3)+1/6)h\). No vertex neighbor extends the envelope in that direction. This gives \(y=1.046746\) and \(\phi=0.854436\) at every resolution of these squares. The field \(x+r\) tests the unconstrained basis and has nonzero radial derivative at the axis. The regular even and odd examples give first-row face minima \(y=1.944657\) and \(1.932911\) at \(N=32\) for both neighborhoods. At the inlet-axis corner all available cells have larger means for these increasing fields, so \(a=0\) on a negative trace excursion even with vertex neighbors. This effect applies to source points as well as flux points.

## Regularization, extrema and jumps

For positive fixed \(K\) and fixed units the regularization has \(\epsilon^3\propto h^4\). The following conclusions follow by comparing it to the homogeneous cubic in the published expression (Eq. (5.5) and (5.7)).

- At a generic smooth gradient with \(a,b=O(h)\), \(b/h\) bounded away from zero and \(a/b\to y_0<2\), the relaxation scales relative to the cubic as \(O(h)\). The coefficient tends to \(\phi_3(y_0)<1\). The resulting trace perturbation is \(O(h)\) with a nonzero leading term. A one-sided zero allowance with a nonzero linear increment gives \(\phi=O(h)\).
- At a smooth extremum with \(a,b=O(h^2)\), \(1-\phi=O(h^2)\). The limited trace differs from the underlying reconstruction by \(O(h^4)\). For an explicit example take \(q=-(x-h/4)^2\) with the central cell centered at \(x=0\). Its exact means give zero positive allowance and its fitted axial derivative is \(h/2\), hence \(b=h^2/4\) on the right face. The oracle gives \(1-\phi=6.02\times10^{-4}\) at \(N=32\) and \(2.35\times10^{-6}\) at \(N=512\). With \(K=0\), the same positive excursion is removed completely.
- At a unit step, the cell next to the jump has \(a=0\) toward values below its own lower plateau. A centered fit produces an exterior-facing increment \(b=1/4\) in magnitude. The regularized coefficient is \(O(h^4)\), from \(1.55\times10^{-6}\) at \(N=32\) to \(2.36\times10^{-11}\) at \(N=512\). These one-dimensional examples also apply to axisymmetric squares for \(q\) depending on \(x\) only. Independent C++ fixtures cover jumps and extrema on distorted QUAD, both TRI orientations and hybrid meshes, with both parity and unconstrained fits.

This analysis concerns point traces before time integration. A smooth frozen state may have saturated stencils in a fixed interior region while boundary perturbations propagate into that region during evolution. Saturation is insufficient to infer global solution order.

## Frozen MMS

The diagnostic records the actual pre-limiter projection and the allowance selecting its sign, including \(m_r/r\) with its odd anchor. For each cell, component and point family, it counts \(y<1\), \(1\le y<2\), and \(y\ge2\). Zero increments are recorded separately and excluded from the percentages. It also records the smallest regularized coefficient, its ratio and the local index of the control point. Ties in that record keep the first point. The coefficient applied in production is the minimum over both families. Frozen probes cover \(N=8,16,32\) for annulus QUAD with linear reconstruction and for tube QUAD, both TRI orientations and hybrid with parity. The fixed interior excludes a band of width \(1/8\) in the meridional coordinates along each domain boundary.

The table gives percentages in the three ratio classes, pooled over the four components in the fixed interior at \(N=32\). WLS and face bounds give the same numbers in this region.

| Mesh | Flux, face bounds | Flux, vertex bounds | Source, face bounds | Source, vertex bounds |
|---|---:|---:|---:|---:|
| Annulus QUAD | 0 / 45.74 / 54.26 | 0 / 1.34 / 98.66 | 0 / 5.15 / 94.85 | 0 / 0 / 100 |
| Tube QUAD | 0 / 43.65 / 56.35 | 0 / 0 / 100 | 0 / 5.80 / 94.20 | 0 / 0 / 100 |
| Tube TRI | 5.38 / 52.25 / 42.37 | 0 / 0 / 100 | 0.14 / 33.08 / 66.78 | 0 / 0 / 100 |
| Tube TRI reversed | 16.33 / 36.00 / 47.67 | 0 / 0 / 100 | 0.37 / 32.95 / 66.68 | 0 / 0 / 100 |
| Tube hybrid | 3.39 / 48.41 / 48.20 | 0 / 0.07 / 99.93 | 0.05 / 19.52 / 80.43 | 0 / 0 / 100 |

For TRI with face bounds, the interior flux saturation rates are 43.23%, 42.64%, and 42.37% over the three levels. The \(N=32\) interior limiting flux point belongs to the radial odd variable at \((x,r)=(0.8542,0.8646)\), with \(y=0.7843\) and \(\phi=0.7144\). The corresponding source minimum is \(0.8728\), at the same cell. The reversed TRI orientation has its minimum for energy, with \(\phi=0.6671\) at an interior flux point of cell center \((0.8542,0.5104)\). At the hybrid interface layer, vertex support raises saturation from 48.00% to 98.00% for flux and 79.30% to 98.83% for source. The remaining minimum there occurs for the radial odd variable where the interface meets the outer boundary, with \(\phi=0.0585\) for flux and \(0.2983\) for source.

Using the complete WLS support reduces the proportion of TRI first-row flux ratios below one from 27.11% to 16.88% at \(N=32\). The vertex policy reduces it to 2.81%. In the original TRI inlet-axis corner, the most limited component is still energy under all three policies, with \(y=0\) and \(\phi=0.03847\) for flux, \(0.18058\) for source. The global vertex-bound minimum lies at the outer right corner of the TRI mesh, for energy at \(y=0\): \(\phi=5.98\times10^{-4}\) on flux points and \(2.69\times10^{-3}\) on source points. For QUAD tube that outer corner likewise limits energy most strongly. Both examples persist with the larger real-cell neighborhood. More detail by level, region, equation and point family is in `ratios.csv`.

## Bounds policy

The default envelope **when R3 is selected** uses the cell and the real cells sharing any of its vertices. The diagonal contribution extends the sampled envelope in directions absent from face-only support. It corrects the demonstrated artificial attenuation in the interior square example and in the interior of the studied tube families. This construction supports tests across the same physical flux and source points, and leaves both the saturation threshold and the local bound magnitudes unchanged. Linear exactness on arbitrary meshes would also require enough directional support or a different admissible boundary closure.

`EulerLimiterBounds` independently selects `VertexNeighbors`, `FaceNeighbors` or `ReconstructionStencil`. Face bounds reproduce the prior R3 comparison. The WLS policy isolates the effect of the fitted stencil extension at the axis and uses the actual even and odd support separately. The three share one precomputed connectivity representation and one limiting traversal. The larger vertex stencil reads more neighboring means. Real-cell bounds use neither extrapolated boundary data nor manufactured values, and no boundary or corner bypass is applied. `None` still follows its original path and remains the default limiter method.

## SSP-RK2 and Sod

Three evolved MMS pairs at \(N=16,32\) use the same physical time \(1/8\), spatial bases, \(K=0.5\), and three step sizes per level as the archived face-bound reference. The table gives the radial global \(L_2\) error at \(N=32\) and the observed order from 16 to 32. These errors are relative to analytic volume means.

| Case | \(L_2\) face / vertex / unlimited | Order face / vertex |
|---|---:|---:|
| Annulus QUAD | 1.13e-3 / 1.18e-3 / 1.11e-4 | 1.06 / 1.06 |
| Tube QUAD | 1.11e-3 / 1.16e-3 / 1.32e-5 | 1.10 / 1.11 |
| Tube TRI | 7.62e-4 / 5.48e-4 / 1.20e-5 | 1.09 / 1.32 |

Global \(L_2\) orders across components range from 1.06 to 1.32 with vertex bounds. The largest raw step-division ratio is 0.0467% and the largest qualified Richardson ratio is 0.0156% in the reported regions. The 18 integrations accepted all 2,688 steps. Minimum cell density and pressure were 1.00053 and 1.00194, and maximum per-step balance defect was \(1.75\times10^{-15}\). In the \(N=32\) TRI corner history, the maximum radial error over time in the inlet-axis parent is \(4.03\times10^{-4}\) with vertex bounds and \(3.81\times10^{-4}\) with face bounds, compared with \(5.56\times10^{-7}\) at final time for the archived unlimited solution. The global maximum with vertex bounds is \(2.61\times 10^{-3}\) at the outer right corner. This record leaves the corner behavior under further refinement and the second-order accuracy of the limited scheme open.

On the finest-step \(N=32\) calculations, elapsed time advancing the solution was 2.82 s on annulus QUAD, 2.73 s on tube QUAD and 7.14 s on tube TRI. Limiting accounted for 0.321, 0.427 and 1.896 s of those measurements. The gradient timings were 0.010, 0.014 and 0.050 s, and setup after reference preparation was 0.00066, 0.00091 and 0.00168 s. These are inclusive measurements recorded on the targeted verification runs.

In the \(100\times4\) Sod tube, parity reconstruction with vertex bounds yields \(\max|u_r|=1.050801251\times10^{-6}\) and fails the unchanged \(2\times10^{-12}\) guard. A diagnostic-only executable substitutes tensor Gauss-2×2 for the geometric pressure source on the axis-aligned rectangular cells of this fixture, keeping the same scalar R3, bounds, initial data, fluxes and SSP-RK2. For radially invariant traces, \(p=p(x)\). The discrete difference of the radial-face pressure weights at each common Gauss abscissa is \(2\pi (r_+-r_-)\Delta x/2\). Summing the two radial source weights at that abscissa gives precisely the same value. The geometric pressure cancellation therefore holds for any sampled \(p(x)\), including the nonlinear pressure from reconstructed conservative variables.

Both runs accept 500 steps of at most \(10^{-4}\) up to \(t=0.05\), with minimum density about 0.1233, minimum pressure about 0.0984 and maximum step balance defect \(8.89\times10^{-16}\). The matched experiment gives \(\max|u_r|=5.697360084\times10^{-17}\), isolating the pressure quadrature mismatch as the source of the observed transverse excitation on this fixture. The tensor substitution is archived as a patch and was left outside production. Its applicability to curved or nonrectangular meshes, general source balance, and admissibility under strong shocks remain separate questions. R3 alone provides no thermodynamic positivity guarantee.

## Reproduction and validation

The following commands assume the configured pinned GCC Release build with the optional verification targets enabled. Choose a new output directory per execution. The pre-existing face results use an explicit `--limiter-bounds face` when reproduced.

```bash
b=.quality-tools/build/gcc-release
mkdir -p output/verification
out=$(mktemp -d output/verification/euler-r3-bounds.XXXXXXXX)

for case in 'annulus quad' 'axis quad' 'axis tri' 'axis tri-reversed' 'axis hybrid'; do
  read -r domain topology <<< "$case"
  for bounds in face wls vertex; do
    timeout --kill-after=.25s 3s "$b/cfd_axisymmetric_euler_mms" \
      "$domain" 32 "$topology" 8 8 limiter-frozen --limiter nishikawa-r3 --limiter-bounds "$bounds" \
      > "$out/frozen-$domain-$topology-$bounds.csv"
  done
done
source tools/quality-versions.sh
quality_python_paths
timeout --kill-after=.25s 8s "$cad_dir/python" -B \
  verification/compressible/analyze_axisymmetric_euler_limiter_bounds.py "$out"

for case in 'annulus quad 4 ssprk2 8' 'axis quad 4 ssprk2-axis 8' 'axis tri 8 ssprk2-axis 15'; do
  read -r domain topology steps mode guard <<< "$case"
  timeout --kill-after=.25s "$guard"s "$b/cfd_axisymmetric_euler_mms" \
    "$domain" 32 "$topology" 16 "$steps" "$mode" --limiter nishikawa-r3 --limiter-bounds vertex \
    > "$out/evolved-$domain-$topology-vertex.csv"
done
timeout --kill-after=.25s 6s "$b/cfd_axisymmetric_euler_mms" \
  axis 32 tri 32 8 corner-history --limiter nishikawa-r3 --limiter-bounds vertex \
  > "$out/corner-tri-32-vertex.csv"
timeout --kill-after=.25s 5s "$b/cfd_axisymmetric_euler_sod" \
  "$out/sod-native" parity ssprk2 short --limiter nishikawa-r3 --limiter-bounds vertex
```

The retained local evidence is in `output/verification/euler-r3-bounds.VNKPzS6U/`. It contains the analytic oracles, ratio counts, raw point and cell diagnostics, evolved errors, short Sod outputs, the experiment-only patch and reproduction script, and checksums. The format and Python checks cover the repository. Seven targeted CTest suites pass under GCC Release and under pinned Clang with ASan/UBSan. A sanitized frozen hybrid pilot passes. Both unlimited QUAD sentinel records are byte-identical to the previous records after excluding elapsed-time fields. The blocking clang-tidy policy passes for all 40 affected translation units including transitive callers and verification drivers. Existing advisories were retained. No full CTest suite, F4, or benchmark was run. The two budgets include the previous work and are recorded separately in `budget.csv`.
