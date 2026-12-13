# Experimental reconstructed Euler spatial operator

The [conservative reconstruction](AxisymmetricEulerReconstruction.md)
can be selected explicitly in the internal spatial operator. The
unsteady and steady production solvers keep the constant path by
default. The [experimental local steady path](AxisymmetricEulerSteadyReconstruction.md)
can use the same reconstructed residual and characteristic speeds. The `spatial` mode of the
[manufactured-solution driver](AxisymmetricEulerManufactured.md)
assembles projected steady states without advancing in time.

## Discrete rates and data ownership

For each cell \(C\), the integrated rate is

\[
 R_C=-\sum_{f\subset\partial C}\Phi_{Cf}
       +\left(0,0,G_C^{h},0\right)+S_C^{MMS}.
\]

\(S_C^{MMS}\) is the existing caller-supplied integrated conservative
rate. The residual, fluxes and spectral sums are integrated quantities.
The experimental modes share the cell and face assembly with the
constant mode. The latter uses one numerical flux or boundary evaluation per
nonzero-area face and does not allocate gradients or quadrature storage.
Only the selected linear modes own a workspace of reconstruction
coefficients, gradients, face samples and pressure-source samples.
Setup is mesh-dependent. Repeated assemblies reuse that storage.

The owner normal comes from the oriented meridional edge vector
divided by its length. At each face quadrature point, use the two
reconstructed conservative traces in the selected numerical flux. The
default is Rusanov. The transient solver also supports experimental
[HLLC](EulerHllc.md) with an independently selected fallback policy.
With a boundary, use the reconstructed owner trace and the existing
boundary closure. The numerical flux and the wave speed are both
integrated with the same weights. One signed flux integral is added
with opposite signs to the two neighbors. The boundary balance uses
the same integrals, and its inward and outward mass rates split the
sign of each integrated face rate. The spectral sum is a diagnostic
for this assembly, and its use as a stability or admissibility bound
for a higher-order time step requires separate verification.

An optional verification trace exposes the integrated flux, oriented
out of the owner, and the geometric radial source used for each cell.
The caller supplies the trace storage. The normal production call
allocates no trace. The trace and residual are valid after successful
assembly. An invalid trace cardinality or overlap with the additional
source span is rejected before assembly.

## Quadrature

Let \(s\in[0,1]\) run along a straight edge of meridional length
\(\ell\), with \(r(s)=(1-s)r_a+sr_b\). For the reference face
rule use \(s_\pm=(1\pm1/\sqrt3)/2\) and physical weights
\(w_\pm=\pi\ell r(s_\pm)\). The weights sum to the geometric
face area \(2\pi\ell(r_a+r_b)/2\). The computed second weight
is the complement of the first with respect to that area.
The rule integrates degree-two flux densities exactly when
multiplied by the linear radial measure. The optional one-point
comparison uses the area and weighted surface centroid of the
same geometry. It integrates affine flux densities exactly.

The geometric source is \(G_C^h=2\pi\int_C p(U^{rec})\,dA\).
For two-point face quadrature on rectangles aligned with the
axial and radial coordinates, the source uses a two-by-two
Gauss product. The common axial abscissae preserve the discrete
radial pressure balance for axially varying, radially invariant
traces. The [pressure quadrature qualification](EulerPressureQuadratureAndR3Frontiers.md)
gives the derivation and the scope of this property. On other
cells and in the one-point face comparison, integrate on each
triangle of the cell's convex fan, with the
three permutations of barycentric coordinates
\((2/3,1/6,1/6)\) and equal weights \(2\pi A_T/3\).
Both rules have positive weights and are exact for planar polynomials of degree two.
This includes constant and affine representable pressures;
pressure from a general linear conservative state is nonlinear.
The weight \(r\) belongs to the conservative volume means and
the face integration. The pressure source uses planar weights
and never divides by a point radius.

Tests compare face moments with closed segment integrals and
planar moments with the independent Duffy/Gauss cell integral,
including on a skewed TRI/QUAD mesh. The affine-pressure test
uses \(\rho=1\), zero momentum and
\(\rho E=(1+0.2x+0.3r)/(\gamma-1)\) on the skewed annulus.
It recovers the analytical volume-normalized radial and axial
rates of \(-0.3\) and \(-0.2\), respectively. Uniform rest and
compatible axial uniform states close in every cell within the
test tolerance of \(4\times10^{-13}\) in volume-normalized
rates. Oriented per-face and global balances are checked for all
four components, including nonzero additional cell sources.

## Axis, boundaries and admissibility

Axis faces are skipped before face-state or normal evaluation.
The zero revolution area gives these faces zero flux and spectral
contribution. The statement says nothing about the neighboring
radial momentum balance, which is tested separately.

The `Linear` mode uses unconstrained WLS. The
`LinearRegularAxis` mode additionally projects the gradients
of all cells touching the axis, including triangles touching it at
only one vertex. It keeps the WLS axial slope of the three even
variables and sets their radial slope to zero. For radial momentum
it uses \(\bar m_r\,r/r_V\). This is the same centered linear
polynomial with \(g_x=0\) and \(g_r=\bar m_r/r_V\). The
projection preserves the mean, reproduces axis-compatible affine
components, and gives a vanishing radial momentum trace at
the axis to rounding accuracy. The removed even radial variation
and odd mixed axial/radial variation are \(O(h^2)\) in the first
row for smooth regular fields. This is a pointwise argument:
the normalized flux or source defect can magnify those errors.
No ghost data are imposed.

An independent regular polynomial test includes \(r^2\) in the
even components and \(0.4r+0.05xr+0.03r^3\) in radial momentum.
At the nonzero-area face Gauss points of first-row cells, the
observed maximum-error slopes from \(N=16\) to \(32\) are
1.86–2.15 without constraints and 1.98–2.02 with the regular
projection. The test also checks the axial gradients of the
axis-compatible affine fields separately from their axis values
and re-integrated means.

The spatial operator uses the existing Axis, SlipWall, Transmissive,
Farfield, TotalConditionsInlet, MassFlowInlet, SupersonicInlet,
PressureOutlet and SupersonicOutlet contracts. A mass-flow inlet
uses the area's sum over its entire boundary group, including
when evaluated at individual samples. It therefore integrates
the prescribed group rate once. Both rules pass the uniform
characteristic inlet and outlet regressions. The mass-flow case
also passes with nonuniform interior density and pressure.
A nonuniform total-condition test compares the actual face
integral with the existing closure evaluated on independent
affine point states and distinguishes it from the cell-mean
evaluation. These tests establish consistent boundary sampling.
They do not assign an accuracy order to each family of boundary
conditions.

The existing gas validation checks finite conservative components
and positive density before primitive recovery. It rejects
nonpositive recovered internal energy and unrepresentable or
nonpositive pressure and derived properties. This check is applied
at both flux traces and at every pressure-source sample.
Flux failures report the face, sample and adjacent cell IDs.
Source-point failures report the cell and sample. Targeted
tests reject a negative reconstructed pressure at a source sample,
a negative reconstructed face density with admissible source
samples, and a nonfinite input mean. Optional slope limiting and
conservative contraction act before flux evaluation. HLLC fallback
requires admissible input traces. Pointwise admissibility does not imply
admissibility of a subsequent time-integration stage.

## Frozen manufactured-solution evidence

Project the same smooth steady field and use the same integrated
analytical sources as in the earlier MMS. Run \(N=8,16,32,64\)
on the tube and annulus with QUAD, both TRI diagonals and both
hybrid orientations. Compare constant and Gauss-linear in all
cases, regular-axis linear on the tube, and surface-center
linear on the QUAD annulus.

The signed face defect \(F^*_{\rm high}-F^N\) first splits into
the sibling diagonal, other coupled faces and physical boundaries.
At the same samples use the independent exact physical flux
to form \(F^*_{\rm rule}\). A second decomposition uses

- \(F^*_{\rm high}-F^*_{\rm rule}\) as the quadrature effect
  for the analytical flux.
- On internal faces, \(F^*_{\rm rule}-F^{rec}_{\rm centered}\)
  as the physical flux error of the reconstructed states, and
  \(F^{rec}_{\rm centered}-F^N\) as the signed Rusanov contribution.
- On external faces, \(F^*_{\rm rule}-F^{BC}(U^*)\) as the
  closure discrepancy with exact interior sampling, and
  \(F^{BC}(U^*)-F^N\) as the effect of replacing exact interior
  traces by reconstructed traces. The prescribed boundary data
  are the same in both evaluations.
- For the pressure source, the high-order planar integral of
  the fitted-state pressure minus the exact analytical pressure
  integral measures the reconstruction effect. The production
  rule minus the high-order fitted-state integral measures the
  source quadrature effect. The verified analytical balance
  remainder is reported separately.

These are signed contributions to the cell rate. Their norms
do not add. In particular, the first face quadrature comparison
measures integration of the analytical flux. Changing the
quadrature of a reconstructed-state Riemann flux can also
affect the reconstruction and dissipation terms. The two
linear face rules are compared directly on the annulus to
characterize that sensitivity.

For \(L_1\) and \(L_2\), normalize integrated defects by the
physical volume and weight the norm by that volume. Also report
the maximum normalized defect and the unnormalized integrated
\(L_1\) and maximum. To aggregate a split parent, sum the
integrated defects and volumes before normalizing. The diagonal
cancels by flux conservation. The interior is the fixed-width
region excluding a \(1/8\)-width strip along each side. The
boundary and axis-row norms are on the corresponding parent layer.
The hybrid interface norms include the two adjacent parent
columns, and the interface strip has fixed width \(1/4\).
The maxima table includes the cell and parent locations and
signed rates. Parent aggregation measures the cancellation of
frozen defects, with no inference about the time-evolved solution.

The table gives ranges of observed slopes from \(N=32\) to \(64\)
for the unconstrained Gauss-linear mode, across the components
and relevant configurations.

| Region | Cell \(L_1\) | Cell \(L_2\) | Cell \(L_\infty\) | Parent \(L_2\) |
|---|---:|---:|---:|---:|
| Global | 0.93–1.98 | 0.95–1.49 | 0.95–0.98 | 1.45–1.66 |
| QUAD interior | — | 2.00–2.31 | — | 2.00–2.31 |
| TRI interior | — | 0.99–1.12 | — | 1.82–2.00 |
| Hybrid interior | — | 1.00–1.43 | — | 1.51–1.80 |
| Boundary layer | 0.95–1.10 | 0.96–1.10 | 0.95–0.98 | 1.00–1.17 |
| Immediate TRI/QUAD interface | 0.99–1.07 | 0.98–1.09 | 0.93–1.02 | 1.01–1.38 |
| Fixed-width interface strip | 1.09–1.70 | 1.01–1.42 | 0.94–1.01 | 1.42–1.47 |
| First axis row | 0.73–1.18 | 0.73–1.32 | 0.74–1.05 | 0.73–1.28 |

At \(N=64\), the linear global RMS defects are 24.8–170
times smaller than the constant defects. The constant global
RMS slopes range from 0.008 to 0.547. In the TRI interior,
96.1–99.4% of the integrated \(L_1\) defect of the linear
mode cancels inside sibling pairs, compared with 86.1–97.6%
for the constant mode. Across the hybrid interface the
parent sum retains an approximately first-order defect in
the adjacent layer. At \(N=64\), 36 of the 40 global linear
cell maxima are in the outer downstream \(1/8\)-square patch.
An exception is radial momentum on the standard hybrid tube,
whose maximum is near the outer upstream corner.

On the QUAD annulus at \(N=64\), the global axial momentum RMS is
\(3.948\times10^{-2}\) in constant mode and \(5.282\times10^{-4}\)
with either reconstructed face rule. The surface-center rule's
global RMS differs from the Gauss rule by at most 0.052% across
the four components. Yet the isolated axial analytical face
quadrature term is \(4.69\times10^{-6}\) with the center and
\(4.10\times10^{-11}\) with Gauss. With Gauss, the two axial
interior-face contributions from physical reconstruction and
Rusanov dissipation have global RMS \(3.05\times10^{-4}\)
and \(2.52\times10^{-4}\). In boundary cells the Rusanov
term has RMS \(6.71\times10^{-4}\), versus \(2.45\times10^{-4}\)
for the boundary-trace term and \(1.09\times10^{-4}\)
for closure on exact interior data. Thus this boundary-layer
defect cannot be attributed solely to the exterior closure.
In this MMS the Farfield exterior states are fixed per face
at the analytical value at the surface centroid, which explains
the near-zero closure term when sampling only that centroid.
The two-point rule remains the reference for further work.

On the reversed TRI tube at \(N=64\), the radial first-row
source reconstruction error is \(3.50\times10^{-4}\) RMS
with unconstrained traces, and its quadrature contribution
is \(3.50\times10^{-10}\). With regular traces the
values are \(6.52\times10^{-4}\) and \(3.62\times10^{-10}\).
The total first-row radial RMS at \(N=64\) is
\(4.19\text{–}8.77\times10^{-4}\) over all tube configurations
with the unconstrained linear mode and
\(1.40\text{–}2.85\times10^{-3}\) with the regular mode.
The regular mode reduces the axis extrapolation of
\(\rho v\) from \(2.26\text{–}8.74\times10^{-6}\) to
\(4.34\times10^{-19}\) (maximum over the first row) and the
even radial derivatives from at most \(2.02\times10^{-2}\)
to zero. The first-row even axis value errors have slopes
of 1.98–2.00 for both modes. Exact parity improves the trace
test, but the constrained polynomials increase the measured
first-row rate defect in this MMS. The global rates are
nearly unchanged. The regular projection remains a comparison
mode and was not selected as the sole treatment of the axis.

Across all 104 mode/mesh/level assemblies, the local recovery
of signed contributions agrees with the actual integrated
rate within \(3.02\times10^{-16}\), and global balances
close within \(1.16\times10^{-15}\). No MMS sample generated
an admissibility failure. Such failures were demonstrated
with the separate artificial data in the unit test.

## Next step

The conservative balances, smooth-data admissibility and QUAD
interior defects support introducing SSP-RK2 in a separate
experimental configuration. Start with Gauss-linear on the
QUAD annulus and perform a fixed-mesh time-step study, then
isolate spatial errors with matched final times and a
subdominant time error. Re-evaluate the spatial operator and
all trace/source states at each stage. The frozen measurements
do not specify a stable time-step bound.

Full-domain second-order accuracy remains to be demonstrated.
Retain local and global norms in the evolution tests. To improve
the lower-order defects, examine the one-sided and interface
stencils as well as boundary traces. For the axis, a separate
targeted change could retain leading even \(r^2\) variation and
odd \(x r\) variation with their exact volume moment shifts.
Test that coupled change against the present characteristic
and slip closures and both triangle orientations. The constant
pressure identity and affine-pressure rate are acceptance tests
for any subsequent modification of the geometric source.

## Reproduction and bounded validation

The local record is
`output/verification/euler-spatial-experiment.tCDXUscr/`.
It contains raw `spatial-*.csv` files, `norms.csv` and
`maxima.csv`, unit and quality checks, and `SHA256SUMS`.
The comparison preserves the earlier MMS result directories.
With the pinned tools and the documented GCC Release
configuration, reproduce the frozen study from the repository root.

```bash
source tools/quality-versions.sh
build="$quality_dir/build/gcc-release"
evidence=output/verification/euler-spatial-experiment.tCDXUscr
mkdir -p output/verification
out=$(mktemp -d output/verification/euler-spatial-recheck.XXXXXXXX)
"$cmake_dir/bin/cmake" --build "$build" --parallel 5 --target \
  cfd_axisymmetric_euler_mms cfd_axisymmetric_euler_spatial_tests
cp "$evidence/run-spatial.py" "$out/"
timeout --kill-after=.25s 42s python3 "$out/run-spatial.py"
timeout --kill-after=.25s 26s python3 -B verification/compressible/analyze_axisymmetric_euler_spatial.py "$out"
timeout --kill-after=.25s 8s "$cmake_dir/bin/ctest" --test-dir "$build" --no-tests=error \
  --output-on-failure -R '^axisymmetric_euler_spatial$'
```

The frozen campaign took 2.42 s elapsed and 5.83 s cumulative
across its ten cases, with three independent processes at most
and a four-second guard per case. The reducer took 9.38 s.
Across the \(N=64\) campaign cases, the median setup and traced
assembly were about 0.47 and 5.90 ms for constant mode, versus
1.29 and 12.55 ms for Gauss-linear mode. These timings describe
single traced assemblies under the campaign load. They give no
benchmark estimate for an untraced evolution.

The eight Release CTest checks cover Euler, steady and its
history, analytical verification, reconstruction, spatial
assembly, characteristic boundaries and Farfield. The new
spatial test passed again on the final build, including the
regular polynomial check. The legacy TRI
tube \(N=8\) frozen rows agree byte-for-byte before and after the
change after removing elapsed-time rows. ASan and UBSan with the
repository's pinned Clang configuration passed on the production
Euler and new spatial test executables. The complete C++ format
check and the Python syntax check passed.

Targeted clang-tidy with LLVM 23.1.7 qualified all 34 affected
translation units using the existing blocking/advisory rules.
The retained script selects the transitive changed-header scope
in the existing GCC Debug compilation database. The complete
scope and the two incremental rechecks took 36.28 s cumulative
wall time. To repeat the entire scoped analysis with a fresh
result directory, copy `tidy-targeted.py` from the evidence
directory and invoke it with `timeout --kill-after=.25s 82s
python3 "$out/tidy-targeted.py"` from the repository root.

The guarded numerical and scientific validation and
format/syntax commands took about 23.9 s cumulative. Interactive
CSV summaries added about 8 s. Both figures exclude compilation
and static analysis. Release build attempts took
20.00 s in total, the sanitizer builds 7.33 s and Debug database
regeneration 0.92 s. The full test, full sanitizer and full
clang-tidy suites, new evolving MMS and F4 were outside this
validation.
