# Conservative linear reconstruction for axisymmetric Euler

The reconstruction is an independent operator on a fixed mesh. The
[first-order MMS](AxisymmetricEulerManufactured.md#targeted-checks-before-second-order-reconstruction)
and [analytical Euler verification](AxisymmetricEulerVerification.md)
provide its reference field and projection. The production spatial operator,
boundary conditions, radial source and integrator continue to use their existing paths.

## Geometry and conservation

For a meridional cell \(C\) and a straight face \(f\), use
\(dV=2\pi r\,dA\) and \(dS=2\pi r\,ds\). The planar cell center
\(c_A=\int_C (x,r)\,dA/A_C\) and the segment midpoint remain in
`Mesh`. `AxisymmetricReconstructionGeometry` stores the volume
center \(c_V=\int_C (x,r)\,dV/V_C\) and the optional surface center
\(c_S=\int_f (x,r)\,dS/S_f\) in cell and face ID order.
The geometry validates the input through the existing
`AxisymmetricGeometry` contract and owns its computed arrays.
First-order callers incur no additional precomputation or storage.

The cell integral uses a triangular fan of the validated polygon.
For a triangle \(T\), any affine coordinate \(q\), and its vertex
values \(q_i,r_i\), the exact moments are

\[
\int_T r\,dA=\frac{A_T}{3}\sum_i r_i,\qquad
\int_T qr\,dA=\frac{A_T}{12}
  \left[\left(\sum_i q_i\right)\left(\sum_i r_i\right)+\sum_i q_i r_i\right].
\]

Accumulate \(q\) as offsets from the first vertex before restoring
the origin. On a face with endpoints \(a,b\), the weighted segment
coordinate is \((r_a+2r_b)/(3(r_a+r_b))\). There is no \(c_S\)
for an axis face. Its zero measure has an empty optional and its
planar midpoint is still available.

The radial pressure source integrates with **\(2\pi\,dA\)**.
For its zeroth and first moments about \(c_V\), reuse
\(G_C=2\pi A_C\) from `AxisymmetricGeometry` and
\(G_C(c_A-c_V)\) from the two centers. These suffice for an
affine pressure \(p\); the integral is \(G_C p(c_A)\). In
general the pressure evaluated from a linear conservative state
is nonlinear and needs planar quadrature points and weights.

The point state is
\(U_C^{rec}(x,r)=\bar U_C+g_x(x-x_V)+g_r(r-r_V)\).
Since \(\int_C((x,r)-c_V)\,dV=0\), its volume mean is
\(\bar U_C\) for any finite gradients in exact arithmetic.
`ConservativeField` holds the input averages,
`ConservativeGradient` holds the two directional derivatives,
and `evaluate` returns a conservative point state.
Thermodynamic conversion of a point state is separate from
reconstruction. The primitives obtained from the mean represent
a conversion of that mean, and generally differ from the
volume averages of the analytical primitive fields.

## Weighted least squares

For every neighbor \(J\), let \(d_J=c_{V,J}-c_{V,C}\) and
\(v_J=d_J/|d_J|\). For each component the local problem minimizes
\(\sum_J (v_J\cdot g-(\bar U_J-\bar U_C)/|d_J|)^2\).
The weights are \(1/|d_J|^2\) in the unscaled equations. This
normalization removes the length factor from the directional
leverage and keeps the rank check independent of mesh units.
For an affine field, differences of volume means equal
\(g\cdot d_J\), so a full-rank stencil recovers the gradient.

Use the face-neighbor ring first. At a corner, for example on a
triangle with only one interior face, add the distinct real
neighbors of that ring if necessary. Let
\(M=\sum_J v_Jv_J^\mathsf{T}\). Require
\(\det M > 10^{-8}\operatorname{tr}(M)^2\) in either stencil.
That gate bounds \(\kappa_2(M)\) by roughly \(10^8\) and
\(\kappa_2\) of the scaled row matrix by roughly \(10^4\).
It is a conservative numerical guard on the inexpensive analytic
2-by-2 inverse. It does not guarantee roundoff-level errors on
every accepted highly stretched mesh. If the second ring also
fails, construction reports the cell and rejects the mesh for
this reconstruction. Invalid separations and unrepresentable
coefficients likewise report a failure.

The traversal reuses the same mesh cell-to-face connectivity as
`compute_least_squares_gradient`. It shares the inverse-distance
least-squares formulation. The incompressible implementation
uses planar centers and scalar Dirichlet/Neumann equations, so
its input and boundary contracts differ. The Euler operator
precomputes \(M^{-1}v_J/|d_J|\) as contiguous stencil entries
with row offsets. It snapshots the coefficients and centers,
with no borrow of the mesh after setup. One stencil serves all
four components, and a caller-owned gradient span can be reused
without allocation. Cardinality and input finiteness are checked
before any gradient is written. Arithmetic overflow can leave
partial gradients and requires a successful recomputation before
they are used.

## Boundaries and axis

The stencils are one-sided at geometric boundaries and use no
boundary data, ghost cells or analytical states. This isolates
the fitted gradient from the future Euler closure and preserves
the affine test even for fields without axis parity. A reflected
stencil would require the reflected volume center \((x_V,-r_V)\)
and reflected means using the mirror image of the positive-cell
measure, \(2\pi|r|\,dA\). Reflection would apply an even parity
to \(\rho,\rho u,\rho E\) and an odd parity to \(\rho v\). These
are constraints for regular fields, not for the general affine
test. Even with parity-aware samples, each local linear
polynomial would need separate consideration when prescribing
the exact trace or derivative at \(r=0\).

For the regular polynomial test, use

\[
(\rho,\rho u,\rho v,\rho E)=
(1+0.2x+0.3r^2,\ 0.3+0.1x^2+0.2r^2,\ 0.4r,\ 3+0.14x+0.11r^2).
\]

All first-row cells use independently projected volume averages.
Both derivatives of \(\rho v=0.4r\) and its zero axis trace are
reproduced to the test tolerance. The largest radial \(c_V-c_A\)
shift equals \(h/6\) in each family. From \(N=8\) to \(32\), the
maximum first-row gradient error decreases from 0.0295–0.0344
to 0.00738–0.00859, and the maximum value error on the axis
from 0.00394–0.00469 to 0.000246–0.000293. These give orders
one and two for this polynomial test. The reconstructed radial
derivative of density at \(r=0\) is 0.0180–0.0211 in magnitude
at \(N=32\), although the exact derivative there vanishes.
For the nonaffine MMS, the largest \(|(\rho v)^{rec}|\) at
axis-face Gauss points is \(3.57\text{–}4.15\times10^{-5}\)
at \(N=32\), against an exact zero. The axis has zero revolution
area; those samples are excluded from physical face norms.

## Independent checks

The test uses the verification-only Duffy/Gauss cell projector
from vertex coordinates and independent two-point Gauss face
integrals for \(c_S\). It compares \(c_A\), \(c_V\), the affine
pressure-source moment and the axis-face optional. Tests cover
QUAD, both TRI diagonals and both orientations of the TRI/QUAD
interface on the annulus and tube, and a skewed hybrid mesh
with nonrectangular quadrilaterals. For affine inputs the test
checks derivatives, both face Gauss values of every cell and
an independent re-integration of its reconstructed volume mean.
The constant test requires exactly zero gradients and point
errors. The largest affine gradient and point errors on GNU
Release were \(1.01\times10^{-14}\) and \(1.05\times10^{-15}\).
The largest defect in the re-integrated affine mean was
\(5.34\times10^{-17}\).

For the nonaffine test, project the existing steady MMS and
evaluate its exact values directly. Its conservative polynomial
has degree at most three in \(x\) and eight in \(r\). An independent
centered degree-eight differentiation rule in long double
therefore supplies the reference derivatives up to roundoff.
There is no spatial assembly or time evolution in this test.
At \(N=8,16,32\), compare the constant and linear estimates at
two Gauss points on each nonzero-area face, using both cell
traces of each internal face. Normalize the RMS by sampled
area, with weights \(2\pi r\,\ell\,w_q\), and report maxima.
For gradients use the Euclidean derivative error for each
conservative component at \(c_V\), with cell-volume RMS weights.
Regional face norms include all faces of cells in the region,
including on the interior side of those cells. The interface
region consists of cells sharing a TRI/QUAD face; the
boundary region consists of cells having an exterior face.

The table gives ranges of \(\log_2(e_{16}/e_{32})\) across the
four components and applicable mesh configurations.

| Region | Constant face RMS | Linear face RMS | Linear face maximum | Gradient RMS |
|---|---:|---:|---:|---:|
| Global | 0.99–1.00 | 2.03–2.29 | 1.91–2.00 | 1.07–1.50 |
| Boundary cells | 0.91–0.99 | 1.95–2.02 | 1.91–2.00 | 0.94–1.03 |
| TRI/QUAD interface cells | 1.00–1.01 | 2.06–2.16 | 1.95–2.00 | 1.21–1.36 |
| First axis row | 0.99–1.02 | 1.98–2.32 | 1.93–2.40 | 0.94–2.00 |

At \(N=32\), the global linear face RMS is 24.8–140.9 times
smaller than the piecewise-constant RMS. The automated test
requires the linear RMS to improve over the constant RMS in
every sampled region and component, and the finer global
linear slope to exceed 1.8. The global gradients can converge
more slowly than the face values because their errors multiply
an \(O(h)\) displacement. In this example the global maximum
gradient error has slopes of 0.91–0.99. These results characterize
the reconstruction of the projected field on these mesh families,
and do not establish an order for the coupled Euler scheme.

The robustness tests reject a single isolated cell, a one-row
strip with collinear volume centers, and a geometrically valid
sheared mesh with nearly collinear stencil directions. Other
tests cover incorrect input and output sizes, nonfinite means,
an overflowing numerical gradient, invalid cell IDs, negative
radii and nonfinite evaluation data. Unlimited extrapolation can
produce inadmissible density or pressure from admissible means.
No limiter or positivity correction is applied.

## Next integration step

The component is ready to integrate experimentally into the Euler
spatial operator. The next verification gate should cover the
coupled flux, source and boundary treatment.

1. Evaluate the left and right point states at the same face
   quadrature locations, convert them thermodynamically and
   check admissibility. Use the same oriented integrated
   numerical flux with opposing signs for the two cells.
   The face midpoint and \(c_S\) describe different measures;
   a single barycenter evaluation does not integrate a general
   nonlinear Riemann flux exactly.
2. Evaluate pressure at cell quadrature points from the same
   reconstruction and integrate with \(2\pi\,dA\), without
   dividing by \(r\) at any quadrature point. Verify the constant
   pressure identity \(\sum_f S_f n_{f,r}=G_C\), then test
   affine pressure and regular axis fields. Near the axis a
   planar mean pressure error is amplified by \(G_C/V_C=O(1/h)\)
   in the normalized source. Check the combined flux/source
   defect there, rather than inferring its order from face-state
   accuracy.
3. Keep the physical axis flux zero. Define trace parity where
   required by the boundary or source treatment. Use a boundary
   closure compatible with reconstructed interior states,
   incoming characteristics and wall impermeability. Check
   one-sided stencils, corners, the axis row and the hybrid
   interface before using global solution norms to assess order.

## Reproduction and validation

Run from the repository root with the pinned tools. Reuse the
build settings in the [MMS procedure](AxisymmetricEulerManufactured.md#reproduction-artefacts-et-points-ouverts).

```bash
source tools/quality-versions.sh
build="$quality_dir/build/gcc-release"
mkdir -p output/verification
out=$(mktemp -d output/verification/euler-linear-reconstruction.XXXXXXXX)
"$cmake_dir/bin/cmake" --build "$build" --parallel 5 --target \
  cfd_axisymmetric_euler_reconstruction_tests cfd_axisymmetric_euler_tests \
  cfd_axisymmetric_geometry_tests cfd_axisymmetric_euler_verification_tests \
  cfd_least_squares_gradient_tests
timeout --kill-after=.25s 25s "$cmake_dir/bin/ctest" --test-dir "$build" --no-tests=error -V \
  -R '^(axisymmetric_euler(_reconstruction|_verification)?|axisymmetric_geometry|least_squares_gradient)$' \
  > "$out/ctest-final.log"
timeout --kill-after=.25s 5s bash tools/check-format.sh
```

The durable local record is
`output/verification/euler-linear-reconstruction.bV1KOQjI/`.
`orders.csv` contains both refinement pairs and all regional
MMS metrics. `reduce.py` extracts and computes the slopes
from `ctest-final.log`. `qualify-tidy.py` reproduces the
three-unit check using the same advisory and blocking selection
as `tools/check-quality.py`. With the pinned GCC Debug compile
database configured, use the following commands from the same
working directory.

```bash
evidence=output/verification/euler-linear-reconstruction.bV1KOQjI
cp "$evidence/reduce.py" "$evidence/qualify-tidy.py" "$out/"
timeout --kill-after=.25s 3s python3 "$out/reduce.py"
timeout --kill-after=.25s 15s python3 "$out/qualify-tidy.py"
```

All five targeted Release CTest checks passed, including the
existing analytical Euler verification, the production Euler
tests, the geometry tests and the planar gradient tests.
The final reconstruction test was rechecked after a portability
improvement to the constant-field assertion. Its numerical rows
matched the previous Release run byte-for-byte. The complete C++
formatting check and the three scoped clang-tidy units passed
with LLVM 23.1.7. The advisory diagnostics on indexed access
follow the existing policy. Mesh connectivity is bounded by the
validated mesh invariants, the stencil indices by construction,
and field and output indices by the explicit size check.

The reconstruction test also passed with LLVM 23.1.7 ASan and
UBSan. Use the existing `clang-sanitizers` configuration from
`tools/quality.sh`, including its disabled leak check, and select
just the reconstruction target and test.

```bash
san="$quality_dir/build/clang-sanitizers"
"$cmake_dir/bin/cmake" --build "$san" --parallel 4 --target cfd_axisymmetric_euler_reconstruction_tests
ASAN_SYMBOLIZER_PATH="$llvm_dir/bin/llvm-symbolizer" \
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1 \
  timeout --kill-after=.25s 12s "$cmake_dir/bin/ctest" --test-dir "$san" --no-tests=error \
    --output-on-failure -R '^axisymmetric_euler_reconstruction$'
```

Cumulative guarded scientific and quality-check execution was
8.41 s excluding compilation and static analysis. The last
Release and sanitizer runs of the reconstruction test took
0.23 s and 2.22 s respectively, including the CTest command.
The targeted static-analysis checks used 11.63 s cumulative
elapsed time, with at most three concurrent clang-tidy jobs.
Release builds took 11.22 s in total, the sanitizer builds
6.73 s and the Debug analysis database regeneration 0.92 s.
The full CTest and clang-tidy suites, full sanitizer suite,
evolving MMS campaigns and F4 were outside this validation.
