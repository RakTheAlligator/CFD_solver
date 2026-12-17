# Physical velocity and temperature gradients

NS-3 implements an unlimited gradient operator for compressible
axisymmetric flow at fixed mesh geometry. It consumes only $u_x,u_r,T$.
The convective reconstruction, its wall adjustments, limiters and
positivity contraction continue on the historical path. An NS-4
caller can prepare geometry at construction, decode the conservative
field into a reusable primitive buffer, fit both velocities and
temperature together, then sample the physical derivatives as needed.
The operator does not assemble fluxes and sources.

## Cell data and least squares

For $dV=2\pi r\,dx\,dr$, let $\langle q\rangle_V$ denote the volume
mean. A scalar affine in $(x,r)$ has
$\langle q\rangle_V=q(\langle x\rangle_V,\langle r\rangle_V)$.
The planar centroid uses the unweighted measure and gives different
data in general. The compressible solver stores $\overline U$, and
the primitive proxy $P(\overline U)$ returned by
`decode_physical_primitives` is a nonlinear transform. In particular

$$
u_j(\overline U)-\langle u_j\rangle_V
=\frac{\langle \rho u_j\rangle_V-\langle \rho\rangle_V\langle u_j\rangle_V}
       {\langle\rho\rangle_V}.
$$

With the NS-2 energy datum, $T(\overline U)$ also contains a
density-weighted temperature bias and a positive unresolved
kinetic-energy contribution. With $\widetilde q=\langle\rho
q\rangle_V/\langle\rho\rangle_V$,
$T(\overline U)=\widetilde T+(\widetilde{|\boldsymbol u|^2}
-|\widetilde{\boldsymbol u}|^2)/(2c_v)$. Smooth bounded derivatives
usually give second-order errors in these scalar values on a
shape-regular family. A small direction spacing or a large slope
amplification can change the observed derivative error. In
particular, $\langle u_r\rangle_V/\langle r\rangle_V$ and the
normalized proxy can differ significantly in the first ring.

For a centered polynomial with slope $g$, fit the differences
$b_i=\phi_i-\phi_0$ and rows $d_i$ by solving
$\min_g\sum_i w_i(b_i-d_i^Tg)^2$.
The uniform option uses a common row scaling and $w_i=1$ up to
a common multiplier. The geometric option scales each row and
its right-hand side by $1/\|d_i\|$, giving $w_i=1/\|d_i\|^2$.
This is the convention used by the historical Euler fit. The
NS-3 implementation uses column-pivoted Householder QR on the
two columns. The reciprocal condition estimate
$|\det R|/\sigma_{\max}(R)^2$ avoids numerical rank estimation
via a determinant of normal equations. It is measured after row scaling.
A first-ring failure below $10^{-8}$ triggers one explicitly
extended face-neighbor ring. A second failure reports the cell.
The threshold bounds condition amplification in the scaled system
to order $10^8$ before further amplification from the input data
or scales. It is a rank/conditioning guard, not an accuracy
criterion for distorted meshes. A standalone one-cell stencil
without prescribed boundary rows is intentionally rejected.
No artificial diagonal is added. Only the resulting per-row gradient
multipliers are retained. The axial velocity and temperature use
the same even map, and affine radial velocity uses the same fit
geometry as the other fields.

The planar SIMPLE gradient computes rows on planar centers and uses
scalar patch data. Euler uses exact revolved centers and normalized
two-column normal equations with a convective stencil policy.
NS-3 reuses the revolved geometry, face projections and the exact
parity moment calculation extracted from Euler without changing its
arithmetic. QR preparation and physical wall rows have separate
contracts. The new operator owns flat tables and borrows mesh storage
with the same lifetime and epoch rules as other operators. It checks
cardinality and aliasing before mutating output. Polynomial buffers
are caller-owned scratch for the same operator and numbering.
[Existing planar gradient](../src/numerics/LeastSquaresGradient.cpp)
· [Reused moments](../src/geometry/AxisymmetricReconstructionGeometry.cpp)
· [Physical gradient implementation](../src/compressible/viscous/AxisymmetricPhysicalGradients.cpp)
· [Mavriplis, NASA/CR-2003-212683](https://ntrs.nasa.gov/citations/20040070704)

## Axis and boundary rows

The affine basis requires a mesh with strictly positive radii.
AxisParity is an explicit choice on a mesh that touches the axis.
It uses $A(x,r^2)$ for axial velocity and temperature, and
$rB(x,r^2)$ for radial velocity. Fit $A$ data with even moment
coordinates $(\langle x\rangle_V,\langle r^2\rangle_V)$.
Fit $B$ data $\langle u_r\rangle_V/\langle r\rangle_V$ using the
normalized measure $r\,dV$, whose coordinates are
$(\langle xr\rangle_V/\langle r\rangle_V,
\langle r^3\rangle_V/\langle r\rangle_V)$.
Cellwise scaling of the $r^2$ coordinate by twice the square root
of its mean gives the two fitted coordinates matching length units.
The odd coefficient is evaluated directly at the sample. In
particular $u_r/r=B$ and $\partial_r u_r=B+2r^2 B_s$ for $s=r^2$.
At $r=0$ the two values coincide, and $\partial_x u_r$,
$\partial_r u_x$ and $\partial_r T$ vanish. The same polynomial
evaluation applies in the first ring and exactly on the axis.

A physical boundary face may contribute one value or outward normal
derivative row at its revolved surface barycenter. This row can
coexist with data from other faces on a corner cell. In an even fit,
a prescribed value subtracts the cell mean, and a derivative uses
the physical chain-rule projection of the two basis derivatives.
In the odd fit a value is normalized by the sample radius.
A derivative of $rB$ uses $n_rB+r\,\partial_n B$, retaining the
term from differentiation of $r$. A derivative row is scaled
by the distance from the cell volume center to the boundary sample,
with the odd normalization included in the weighted RHS.
Boundary rows enter the fit in least-squares sense. The surface
sample of the fitted solution need not equal a prescribed value
for data outside the fitted basis. A material wall law in NS-5
still has to impose its actual velocity/thermal data for wall
traction, work and heat. The study passes analytic values and
derivatives to isolate row consistency. The axis has zero
revolved face area and enforces symmetry through the basis.
This implementation uses the same row kind for the three fields
on a given face. NS-5 will need separate data for mixed
mechanical and thermal conditions and the actual boundary flux rule.

## Interior face correction

Away from the axis, let $d=x_N-x_P$ use the volume centers.
Prepare the face-plane intersection weight from the existing
geometry contract and interpolate the two slopes to $g_0$.
With owner normal $n$, form
$g_f=g_0+n[\phi_N-\phi_P-g_0\cdot d]/(n\cdot d)$.
This leaves the tangential derivative of $g_0$ intact,
reproduces affine gradients and gives $g_f\cdot d=\phi_N-\phi_P$.
The projection must pass the existing positive representability
and interpolation checks. As non-orthogonality increases the
division magnifies inconsistent data, so the geometry check and
the measured shape coverage are both relevant.

For AxisParity, interpolate the two even or odd polynomial slopes
in a common face basis $(x,r^2/s_f)$ with
$s_f=2r_{\rm surface\ center}>0$. Use the actual difference
of the appropriate mean coordinates for $d_m$ and correct with
$d_m(\Delta\phi-g_0\cdot d_m)/|d_m|^2$. For the odd term
$\Delta\phi$ is the difference of the normalized $B$ means,
under the $r\,dV$ contract above. This is the least Euclidean
change to the slope in that scaled basis. It avoids requiring a
positive normal projection of the **transformed moment** chord.
Differentiation back to physical space keeps the radial derivative
of the even variables and the cross derivatives of the odd velocity
regular. The face value is the geometry-weighted interpolation of
the two polynomial values. In particular the interpolated $B$
supplies the hoop rate used together with the corrected derivative.
This adapts the NS-1 difference correction to the same normalized
odd moment space used in the actual fit. A finite face gradient
from a parity case is evaluated from one common face sample and
can be used with either adjacent orientation.

The comparison pilot uses arithmetic and geometric interpolation,
intercellular correction parallel to $d$, the normal correction,
and a separate alpha-damped diagnostic with the reconstructed
face-value jump and $\alpha=4/3$. Its uncorrected reference
for the latter is arithmetic. These are local controls on the
current volume means. Published recommendations about damping and
robustness on skew meshes motivate the comparison. Their effective
scales and rates are not assumed to transfer to the revolved NS
operator. With arithmetic gradients and the jump evaluated halfway
along the center chord, the face-tangent augmentation has the
same normal correction form at $\alpha=1$ and positive projection.
Our normal branch uses the projected interpolation weight and
the cell-mean difference directly. The edge-normal correction
acts along the chord and contributes the extra factor
$(n\cdot d)^2/|d|^2$ to the normal short-wave damping relative to
the normal correction with the same base gradient.
[NASA VULCAN-CFD, viscous face gradients](https://ntrs.nasa.gov/api/citations/20200002672/downloads/20200002672.pdf?attachment=true#page=9)
· [Nishikawa face damping in the VULCAN comparison](https://ntrs.nasa.gov/api/citations/20200002771/downloads/20200002771.pdf#page=4)

## Geometry and data qualification

The pilot uses straight-sided QUAD, TRI and deterministic TRI/QUAD
cells generated from rectangles and mapped by
$x=\xi+\text{skew}\,s$, $r=r_i+s(1+\text{curve}\sin(\pi\xi))$,
with $s=\eta$ or $s=(e^{a\eta}-1)/(e^a-1)$.
At $N=32$ the largest local edge ratios include 12.58 on
stretched QUAD and 27.13 on the stretched curved TRI family.
The smooth and quadratic profiles are given in
[PhysicalGradientCases.hpp](../verification/compressible/support/PhysicalGradientCases.hpp).
The pilot compares (A) independent revolved primitive volume means,
(B) primitive proxies from independent exact conservative means,
and (C) planar centroid samples. Norms use $V$ for cell quantities,
revolved area for face values and meridional edge length for the
separate axis line. All regions include $L_1$, $L_2$ and $L_\infty$
of the component or vector error at the stated sample points.
Using the surface barycenter for the convergence study isolates
the gradient from flux quadrature. Unit tests additionally compare
the two native straight-edge Gauss locations for fields in the
fitted basis. Stress error uses the tensor Frobenius norm. Heat
error uses the vector norm. No scalar diffusion result is a full
viscous update.

With analytic wall data, the affine or parity-compatible profiles
reproduced values, derivatives, hoop rates and constitutive
outputs to within about $1.01\times10^{-12}$ in the largest reported
absolute error across the eight families and three levels.
All weighted fits in that matrix passed on the first ring.
On the stretched curved TRI family the minimum scaled reciprocal
condition at $N=32$ was 0.0217 for the even fit and 0.0134 for the
odd fit. Separate unit cases force a real two-ring expansion and
rejection of a deficient stencil.

For the smooth profile with exact primitive means and geometric
weights, the temperature normal derivative RMS on internal faces
behaved as follows.

| Family | $N=8$ | $N=16$ | $N=32$ | Observed pairwise orders |
| --- | ---: | ---: | ---: | --- |
| Orthogonal QUAD annulus | 0.01135 | 0.002893 | 0.0007284 | 1.97, 1.99 |
| Stretched QUAD annulus | 0.05543 | 0.02602 | 0.008348 | 1.09, 1.64 |
| Skewed QUAD annulus | 0.02647 | 0.009460 | 0.003311 | 1.48, 1.51 |
| Axis QUAD | 0.007057 | 0.001910 | 0.0004949 | 1.89, 1.95 |
| Axis TRI | 0.004644 | 0.001410 | 0.0004362 | 1.72, 1.69 |
| Axis hybrid | 0.009363 | 0.004818 | 0.002506 | 0.96, 0.94 |
| Curved hybrid | 0.02706 | 0.01395 | 0.007078 | 0.96, 0.98 |
| Stretched curved TRI | 0.06744 | 0.03628 | 0.01446 | 0.89, 1.33 |

The full gradients and stresses have different orders. On axis QUAD
the finest observed order of internal stress is 1.56, and wall
temperature gradient RMS is 0.0430 with order 0.94. On curved
hybrid, the corresponding internal stress order is 1.00.
Geometric weighting improves global cell gradient RMS on these
two $N=32$ cases by factors 2.05 and 2.72 compared with uniform.
Local benefits vary. The proxy-to-exact-mean ratio of temperature
normal error on near-axis faces at $N=32$ is 3.27 on axis QUAD,
12.3 on curved hybrid and about 897 on stretched curved TRI.
For the last family the absolute $L_2$ changes from
$5.28\times10^{-6}$ to about $4.74\times10^{-3}$. Its global
internal-face temperature normal error changes much less.
This identifies a first-ring input bias distinct from WLS rank
failure. Planar centroid samples occasionally lower a global
error by cancellation while raising some axis/corner norms by
orders of magnitude. They are a diagnostic, not a compatible
replacement for the primitive means.
[Convergence figure](../output/verification/navier-stokes-gradients.W5FoJ5F8/gradient-convergence.pdf)
· [All measured errors and condition estimates](../output/verification/navier-stokes-gradients.W5FoJ5F8/validation/mesh-qualified.csv)

For scalar flux $\kappa A_f g_f\cdot n$ into the owner, the two
cells receive opposite rates. Thus $\sum_C \phi_C R_C =
-\sum_f \kappa A_f(\phi_N-\phi_P)g_f\cdot n$ over the included
faces. The alternating control uses an axial $+1,-1$ perturbation
and excludes the end strips where one-sided fits break the ideal
mode. Both interpolations give zero damping to roundoff on the
tested families. The normalized damping is 1.00 for the normal
correction and 1.00 for the parity-moment correction on the axis
QUAD. On skew QUAD it is 0.768 for the chord correction, 1.00 for
the normal correction, and 1.333 for the alpha-damped diagnostic.
In the skewed smooth control the RMS normal errors for those three
are 0.01294, 0.01284 and 0.01313. On stretched QUAD alpha damping
slightly lowers smooth $L_2$ relative to the normal correction
(0.00591 vs 0.00620), with a larger $L_\infty$. The tests justify a
jump correction locally, without proving coercivity for other
spectral modes, for boundary rows or for coupled viscous stresses.
[Alternating-mode figure](../output/verification/navier-stokes-gradients.W5FoJ5F8/alternating-damping.pdf)
· [Scalar controls](../output/verification/navier-stokes-gradients.W5FoJ5F8/validation/diffusion-qualified.csv)

## Local cost and integration scope

A Release probe on local P-core CPU 4 rotated seven repeats of
the two $N=32$ meshes. Medians were about 0.53 ms for affine
geometry preparation and 1.44 ms for axis-hybrid parity preparation.
These include small QR setup allocations. The three-field fit
cost about 20.0 and 21.5 ns per cell, respectively. Cell sampling
cost about 17–18 ns per sample and corrected interior-face sampling
53–56 ns. Measured recurring loops allocated nothing. Prepared data
use about 104 bytes/cell and 120 bytes/face for the metric tables,
plus 72 bytes per capacity entry in the shared stencil.
The caller uses 24 input bytes and 72 polynomial bytes per cell.
Reported prepared bytes exclude the existing mesh and
`AxisymmetricGeometry`. The setup count and costs are archived
separately from recurring rates. These are local point costs and
memory measurements.
[Cost and allocation evidence](../output/verification/navier-stokes-gradients.W5FoJ5F8/validation/costs.csv)

Start NS-4 with the regular QUAD annulus and tube and keep smooth
TRI and hybrid as explicit operator-verification cases. Keep strongly
stretched or curved near-axis meshes outside the initial qualified
scope pending a primitive-moment correction or a demonstrated
alternative. Wall traction order and the full viscous time-step
restriction still require their own operator tests. Euler's
historical state and flux path has no physical gradient workspace.
