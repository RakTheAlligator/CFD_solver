# Conservative parity reconstruction at the Euler axis

`EulerSpatialDiscretization::PolynomialParity` is an explicit
experimental option. The steady solver and the production
constant/forward Euler path retain their previous defaults.
The existing unconstrained linear and regular-axis modes remain
available for comparison. The new `ssprk2-axis` MMS entry uses
the historical field and boundary data on the QUAD tube.

## What causes the first-ring pressure defect

The radial pressure residual on a meridional polygon is

\[
 -2\pi\int_{\partial C} rp\,n_r\,ds + 2\pi\int_C p\,dA
 = -2\pi\int_C r\,\partial_r p\,dA .
\]

The pressure source uses planar area, while the pressure flux
uses the radius of the surface of revolution. The diagnostic
checks the identity with independent quadrature on the analytic
field. The numerical operator continues to apply one shared
integrated flux with opposite signs at an internal face.

Consider a uniform QUAD tube and \(p=p_0+\beta r^2\) at rest,
away from the axial ends. On the first cell, the volume mean of
\(r^2\) is \(h^2/2\), \(r_V=2h/3\), and the ratio of the source
coefficient to the volume is \(2/h\). The WLS radial slope is
\((9/4)\beta h\), obtained from the means and centers of the
first two cells. The linear profile gives a planar source defect
of \(-5\beta h/12\) after volume normalization. The pressure
flux defect is \(+\beta h/88\), using the average of both WLS
traces at \(r=h\). The radial Rusanov momentum term vanishes
because both reconstructed radial momenta are zero. The
combined linear defect is \(-107\beta h/264\).

Setting the first radial slope to zero raises the normalized
source by \(3\beta h/4\). It also lowers the first cell's
pressure trace at \(r=h\) by \(3\beta h^2/4\). Averaging the
two traces and subtracting the outward integrated flux raises
the first-cell rate by another \(3\beta h/4\). The two changes
reinforce one another, giving \(+289\beta h/264\) in the
regular-axis mode. The same shared face changes the second
cell's normalized rate by \(-\beta h/4\). The second cell's
geometry and reconstruction are identical in the two modes.

For \(\beta=0.22\) at \(N=64\), the measured first-ring
normalized defects are \(-1.3932\,10^{-3}\) and
\(+3.7630\,10^{-3}\), in agreement with the expressions above.
The second-ring defects are \(+6.4637\,10^{-4}\) and
\(-2.1301\,10^{-4}\). In this example the change comes from
coupled pressure reconstruction even though both modes already
have an exactly zero radial momentum trace.

## Polynomial basis and moments

For the even quantities \(\rho,m_x,E\), define averages
\(\langle\cdot\rangle_e\) with weight \(r\,dA\). Use

\[
u_e(x,r)=\bar u_e + b_e(x-X_e)+c_e(r^2-M_e),\qquad
(X_e,M_e)=(\langle x\rangle_e,\langle r^2\rangle_e).
\]

For radial momentum write \(m_r=r\,q\). Define
\(\langle\cdot\rangle_o\) with weight \(r^2\,dA\).
Then \(q_0=\overline{m_r}/\langle r\rangle_e=\langle q\rangle_o\)
and use

\[
m_r(x,r)=r[q_0+b_o(x-X_o)+c_o(r^2-M_o)],\qquad
(X_o,M_o)=(\langle x\rangle_o,\langle r^2\rangle_o).
\]

Each reconstruction recovers the supplied conservative volume
mean. Its radial trace is exactly zero at \(r=0\) for the odd
component, and the even components have exactly zero radial
derivatives there. The basis reproduces the even \(1,x,r^2\)
terms and the odd \(r,xr,r^3\) terms. The latter preserve an
axially varying leading radial velocity and radial curvature
without requiring additional degrees of freedom in the local
fit.

For smooth axis-regular data, the even field has the form
\(a(x)+b(x)r^2+O(r^4)\). The odd field divided by \(r\)
has the same regular expansion. At fixed ring index,
omitting axial curvature leaves a generic \(O(h^2)\)
even point error and an \(O(h^3)\) odd point error because
the latter is multiplied by \(r=O(h)\). At fixed positive
radius the change of radial coordinate is smooth and both
fits reproduce the local linear variation to leading order.
The errors of a coupled residual depend also on flux/source
cancellation and on boundary traces. Those pointwise
arguments give no uniform residual or evolved-solution order.

Both fits use the existing WLS face-neighbor traversal. With
features \(X,M\), the radial difference in the row is
\((M_j-M_i)/(2\sqrt{M_i})\), an \(O(h)\) length near the axis
and an approximation of the radial distance away from it.
The weight is the inverse squared length in these scaled
features. The same rank test on the normal matrix,
\(\det>\!10^{-8}\operatorname{tr}^2\), applies to both fits.
An insufficient first stencil expands by one real face-neighbor
ring. A rank-deficient expanded stencil fails explicitly.
The [axis/end follow-up](AxisymmetricEulerAxisCorner.md) adds an automatic second ring for a parity triangle touching the axis when its first ring has at most two neighbors. The historical minimal-stencil results in this document predate that change.
The scale and both sets of coefficients are precomputed.
The extra moments are ratios of meridional integrals through
\(\int r^4\,dA\) and \(\int xr^2\,dA\). A Gauss-3 product
rule on the Duffy map of each triangle of the cell fan is
exact for these polynomials, including the linear Jacobian.

The same fit is used throughout the domain. This avoids
introducing a radial switch between polynomial spaces at a
chosen ring. The measured effect away from the axis is still
topology-dependent. The momentum unknown for odd fitting is
scaled by its positive volume-average radius, so no division
by the radius of a quadrature point is needed. The time
integrator and physical boundary closures are shared with
the existing modes. The source continues to use the planar
degree-two quadrature. For \(p=p_0+\beta r^2\), it integrates
the reconstructed pressure exactly, as does Gauss-2 on the
face once multiplied by the linear face radius.

## Frozen verification

`cfd_axisymmetric_euler_axis` uses seven fields on the QUAD
tube at \(N=8,16,32,64\). All starting averages are computed
with the independent high-order meridional/revolution
quadrature. Rest and uniform axial velocity test exact
balance. The other elementary fields are quadratic pressure
at rest, \(v=0.14r\), mixed \(v=r(0.14+0.09x+0.025r^2)\)
with nonzero axial velocity, and axially/radially varying
even density, velocity and pressure with \(v=0\). Their
residuals are compared with the integral of the continuous
flux divergence and source. The complete historical MMS is
also tested on both TRI orientations and the hybrid layout.
For its frozen error the same manufactured forcing would
appear on both sides of the comparison and cancel.

For each oriented face, the diagnostic separates the analytic
flux quadrature error from the difference at the quadrature
points. The latter splits into errors in the central convective
and pressure fluxes of the reconstructed states, plus the
Rusanov term, or the boundary closure correction on exterior
faces. In the source, a high-order integral of pressure from
the reconstructed state separates the reconstruction and
source quadrature terms. Report flux interactions with the
adjacent radial rings as signed lower and upper face defects.
The total radial rate recovers all these signed terms once;
their individual norms should not be added. In the complete
domain, a test of the summed numerical rates uses the actual
boundary rates and geometric sources from the operator.

The normalized rates divide the integrated defects by the
physical volume. Their norms are volume-weighted. The
integrated \(L_1\) and signed sum are also retained. Rings
are layer indices. The ring cores exclude the first and last
\(1/8\) in the axial direction. The axis strip has fixed
width \(1/8\). The fixed-distance interior excludes strips
of width \(1/8\) at all four edges. The hybrid near-axis
interface uses the two parent columns along the join,
restricted to the first three rings.

The maximum integrated analytical pressure identity defect
was \(1.97\,10^{-17}\). The largest discrepancy between the
radial decomposition and the assembled residual was
\(2.85\,10^{-16}\), and the largest global conservative
closure across the 120 cases was \(6.35\,10^{-15}\).
The parity regressions independently verify conservative
mean preservation, exact represented fields, point gradients,
and zero even radial derivatives and odd value at the axis,
including on skewed TRI and QUAD and hybrid cells. They also
recover \(-0.44 r_V\) for the volume-normalized quadratic
pressure residual there. No frozen case failed admissibility.

### Results and selection on QUAD

The following \(N=64\) values are RMS radial defects in the
first-ring core. The uniform fields balance to roundoff.

| Analytical field | Linear | Previous regular | Polynomial parity |
|---|---:|---:|---:|
| Quadratic pressure | \(1.39\,10^{-3}\) | \(3.76\,10^{-3}\) | \(3.65\,10^{-14}\) |
| \(m_r=0.14r\) | \(2.48\,10^{-5}\) | \(6.71\,10^{-5}\) | \(1.68\,10^{-14}\) |
| Mixed odd variation | \(6.22\,10^{-5}\) | \(1.12\,10^{-4}\) | \(1.18\,10^{-8}\) |
| Even variation | \(6.97\,10^{-4}\) | \(1.88\,10^{-3}\) | \(4.92\,10^{-9}\) |
| Full MMS | \(8.72\,10^{-4}\) | \(2.83\,10^{-3}\) | \(1.02\,10^{-7}\) |

For \(m_r=0.14r\) the increased defect in the old regular
mode comes from the even energy and its inferred pressure.
The exact pressure is constant. The same scheme gives
quadratic-order point errors for quadratic pressure while
its first-ring normalized rate has order one. Multiplying
that error by the area-to-volume factor \(O(h^{-1})\) is
material. For the mixed odd case, retaining \(xr\) and
\(r^3\) avoids a radial trace error. The remaining parity
first-ring point and gradient RMS errors are about
\(1.49\,10^{-8}\) and \(2.27\,10^{-7}\) at \(N=64\), with
observed orders 3.03 and 2.00.

In the full MMS first-ring core, the regular mode has
\(2.75\,10^{-3}\) RMS coupled pressure error at \(N=64\).
Its pressure flux reconstruction part is \(1.91\,10^{-3}\)
and its source reconstruction part is \(8.39\,10^{-4}\).
The corresponding Rusanov term is \(7.89\,10^{-5}\) and
convective fit error \(7.16\,10^{-7}\). The original linear
mode actually has the larger Rusanov RMS contribution
\(1.48\,10^{-4}\). The pressure/source change explains the
increase, consistent with the elementary pressure case.
The analytical pressure flux quadrature error is about
\(5.4\,10^{-15}\) in that core, and the regular source
quadrature error is \(1.4\,10^{-12}\).

With parity, the full MMS radial defects in rings 1, 2 and 3
at \(N=64\) are \(1.02,2.24,3.19\,10^{-7}\) in the cores.
The observed orders there are 2.87, 2.87 and 2.83, in
addition to reduced point and gradient errors. The coupled
pressure RMS in ring 1 is \(1.10\,10^{-7}\), and the source
quadrature component is \(5.31\,10^{-10}\). Away from the
axis, parity/linear RMS defect ratios at this resolution
are 0.10–0.27 across the four components in the QUAD
fixed-distance interior and 0.10–0.18 globally. The quadratic
pressure and mixed analytic regressions justify this basis
independently of the MMS error reductions. These results
qualify it for the first evolving QUAD tube study.

### Topology sensitivity

At \(N=64\), parity reduces the radial RMS defect in the
first-ring core from \(5.78\,10^{-4}\) to \(8.83\,10^{-6}\)
on the standard TRI and from \(3.95\,10^{-4}\) to
\(1.76\,10^{-5}\) on reversed TRI. In the hybrid near-axis
interface it reduces \(4.16\,10^{-4}\) to \(1.57\,10^{-5}\).
The first-core parity orders for radial momentum are 0.62,
1.41 and 0.68 on these three layouts. The second-core
orders are 2.21, 1.83 and 2.22. Shared face geometry,
the one-sided axial end stencils and subdivision orientation
remain relevant.

In the fixed-distance interior away from the axis, the
standard TRI radial RMS *increases* by a factor 2.28, and
its axial RMS increases by 25%. In the hybrid layout those
increases are 12% and 21%. Reversing the TRI diagonals
instead reduces all four interior defects. These results
support extending the frozen checks first. A follow-up should
compare wider or more symmetric least-squares stencils and
conservative parent sums for both orientations. If a
near-axis-only fit is considered, its transition needs its
own consistency and shared-flux tests. Evolving TRI and
hybrid MMS need those choices to be understood.

## Evolving tube with SSP-RK2

The numerical reference uses the same stationary manufactured
solution and unit scales as the historical tube. The cells
start from analytical conservative volume means. The independent
manufactured source rates, Farfield data, slip wall and physical
axis are unchanged. Each resolution uses exactly \(2N,4N,8N\)
steps to \(t_f=1/8\), and the SSP-RK2 CFL guard is 0.4 at
both evaluations. The \(N=8,16\) trajectories were checked
before advancing to 32 and 64. All 12 trajectories reached
the exact common final time with **1680 accepted steps and
zero rejects**. Minimum accepted density and pressure were
1.00094494 and 1.00125979. The stage evaluations also passed
admissibility. The largest per-step integrated balance defect
was \(1.74\,10^{-15}\), and the largest independently
accumulated defect was \(7.54\,10^{-16}\).

Global volume-weighted RMS errors at the fine step are

| \(N\) | \(\rho\) | \(m_x\) | \(m_r\) | \(E\) |
|---:|---:|---:|---:|---:|
| 8 | \(1.437\,10^{-4}\) | \(1.412\,10^{-4}\) | \(1.345\,10^{-4}\) | \(6.079\,10^{-4}\) |
| 16 | \(4.567\,10^{-5}\) | \(4.356\,10^{-5}\) | \(5.046\,10^{-5}\) | \(2.144\,10^{-4}\) |
| 32 | \(9.930\,10^{-6}\) | \(1.008\,10^{-5}\) | \(1.317\,10^{-5}\) | \(4.862\,10^{-5}\) |
| 64 | \(1.864\,10^{-6}\) | \(2.307\,10^{-6}\) | \(2.924\,10^{-6}\) | \(9.778\,10^{-6}\) |

The observed global RMS ranges for the successive pairs are
1.41–1.70, 1.94–2.20 and 2.13–2.41. For the last pair:

| Region | \(L_1\) order | \(L_2\) order | \(L_\infty\) order |
|---|---:|---:|---:|
| Global | 2.22–2.30 | 2.13–2.41 | 1.47–2.45 |
| Fixed-distance interior | 2.10–2.42 | 2.10–2.36 | 2.18–2.26 |
| Boundary layer | 1.71–3.05 | 1.68–2.99 | 1.47–2.45 |
| First axis ring | 2.00–2.78 | 1.99–2.69 | 1.98–2.42 |
| Second axis ring | 2.04–2.76 | 2.05–2.73 | 1.99–2.53 |
| Third axis ring | 2.05–2.73 | 2.07–2.74 | 1.99–2.52 |
| Fixed-width axis strip | 1.88–2.15 | 1.90–2.17 | 1.52–2.08 |
| Downstream outer patch | 2.25–2.48 | 2.21–2.60 | 1.77–2.54 |

The first-ring \(m_r\) RMS is \(3.61\,10^{-8}\) at \(N=64\),
compared with \(6.00\,10^{-8}\) and \(7.16\,10^{-8}\) in
the following rings. Its first-ring maximum is
\(1.81\,10^{-7}\) at \((x,r)=(0.0078125,0.0078125)\).
The global maxima all lie on physical boundary cells at
positive radius. Their fine-level locations are

| Component | Absolute peak | \(x\) | \(r\) |
|---|---:|---:|---:|
| \(\rho\) | \(5.49\,10^{-6}\) | 0.9921875 | 0.8515625 |
| \(m_x\) | \(1.67\,10^{-5}\) | 0.9921875 | 0.9921875 |
| \(m_r\) | \(1.27\,10^{-5}\) | 0.0078125 | 0.9296875 |
| \(E\) | \(5.47\,10^{-5}\) | 0.9296875 | 0.9921875 |

The slowest global maximum slope, 1.47, is for radial
momentum at the upstream end. The final radial global
maximum is about 70 times the first-ring maximum. This
further limits what can be inferred from global maxima
about axial regularity. At \(N=64\) parity/SSP-RK2 global
RMS errors are 356–791 times smaller than the published
constant/forward Euler tube values. They are 8.9–14.3%
of the historical unconstrained linear/SSP-RK2 annulus
values. The annulus comparison changes both the domain
and approximation and cannot isolate either effect. The
study supports approximately second-order accuracy in
integral norms on this QUAD tube, with variable regional
orders and boundary maxima.

### Time separation and measured cost

The maximum raw time difference divided by fine error is
0.0884%. The existing Richardson rule divides the coarse-to-fine
difference by three for \(p\) within 0.25 of two and difference
norms above the floating-point floor. It qualifies 426 of 432
region/component/norm comparisons, with a maximum estimated
temporal contamination of 0.0295%. The other six comparisons
have a maximum raw ratio of 0.00255%. Thus the measured
time contamination is well below the 10% reference, without
requiring an assumption of order two for those six cases.

The \(N=8,16\), 32 and 64 commands took 1.06, 4.11 and
21.97 s respectively, including reference preparation and
reporting. For \(N=64\) the mesh and analytical reference
took 0.127 s, and solver setup for the fine run took
0.0020 s. The fine 512-step run took 12.46 s, or 24.3 ms
per accepted step. Of that, 11.98 s were spatial
assembly/CFL, including 0.121 s for fitting coefficients and
6.12 s for boundary flux evaluations. Time updates and
checks outside assembly took 0.482 s. Per-point evaluation is
part of assembly. The timings are from the qualified
trajectory, including the existing timing instrumentation.

## Reproducibility and validation

The durable local record is
`output/verification/euler-axis-parity.J8Kbe77N/`.
It contains independent integrated defects, frozen regional
norms, evolving tube data, the comparisons with the historical
tube and annulus, and logs with file hashes. From the repository
root, with the pinned Release tools and configurations described
in the [SSP-RK2 study](AxisymmetricEulerSspRk2.md), use a fresh
result directory.

```bash
source tools/quality-versions.sh
build="$quality_dir/build/gcc-release"
mkdir -p output/verification
out=$(mktemp -d output/verification/euler-axis-recheck.XXXXXXXX)
"$cmake_dir/bin/cmake" --build "$build" --parallel 5 --target \
  cfd_axisymmetric_euler_axis cfd_axisymmetric_euler_mms cfd_axisymmetric_euler_spatial_tests
timeout --kill-after=.25s 11s "$build/cfd_axisymmetric_euler_axis" quad 64 all > "$out/frozen-quad.csv"
pids=()
for mesh in tri tri-reversed hybrid; do
  timeout --kill-after=.25s 6s "$build/cfd_axisymmetric_euler_axis" "$mesh" 64 mms > "$out/frozen-$mesh.csv" &
  pids+=("$!")
done
for pid in "${pids[@]}"; do
  wait "$pid" || exit 1
done
timeout --kill-after=.25s 15s python3 -B verification/compressible/analyze_axisymmetric_euler_axis.py "$out"
timeout --kill-after=.25s 7s "$build/cfd_axisymmetric_euler_mms" axis 16 quad 8 4 ssprk2-axis > "$out/tube-8-16.csv"
timeout --kill-after=.25s 12s "$build/cfd_axisymmetric_euler_mms" axis 32 quad 32 4 ssprk2-axis > "$out/tube-32.csv"
timeout --kill-after=.25s 38s "$build/cfd_axisymmetric_euler_mms" axis 64 quad 64 4 ssprk2-axis > "$out/tube-64.csv"
timeout --kill-after=.25s 5s python3 -B verification/compressible/analyze_axisymmetric_euler_axis.py "$out" --evolution
```

The guarded frozen execution cost was 5.18 s cumulative,
including the failed verification fixture before correction.
At most three frozen runs executed concurrently. The guarded
scientific/validation commands took 40.31 s cumulative,
excluding build and static work. The targeted clang-tidy
scope passed on all 34 affected units with LLVM 23.1.7 in
34.74 s elapsed. `tidy-targeted.py` in the evidence directory
reconstructs that scope using the pinned GCC Debug compile
database, at most five workers and the existing rules. The
Release compile commands took 10.27 s, Debug database
regeneration 0.97 s and the sanitizer build 6.68 s.

Four targeted Release tests passed, including legacy Euler,
the spatial operator, reconstruction and time integration.
ASan/UBSan passed the spatial and time integration tests under
the pinned Clang configuration. Exhaustive C++ formatting and
Python syntax checks passed. The old TRI frozen \(N=8\)
sentinel agreed byte-for-byte after removing elapsed-time rows.
The full suites, repeated annulus campaign, evolving TRI
and hybrid campaigns, and F4 were outside this validation.
