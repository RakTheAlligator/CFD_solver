# Mapped geometry and the explicit viscous step

The primary geometry reference is the stored 2,240-cell mapped QUAD
mesh of the first historical Euler run. NS-6B reads its VTU geometry
and conservative fields and two additional stored meshes. It does not
run a flow solver on those meshes. The analytical gradient fields
below are evaluated independently of historical flow data. In this
audit the VTU boundary edges are labeled axis or other; region IDs
come from cell data and do not identify boundary patches. The actual
eight-group map must be authenticated separately before coupled
assembly. See the [RPA preflight](CompressibleNavierStokesRpaReadiness.md).

## Geometry and local reconstruction

The audit builds validated connectivity from the stored cell node
lists and tests connectedness across internal faces. Each of the
three grids has one connected component. Full-revolution cell volumes
and face areas use the radius weight. Orthogonality is the angle
between the owner-to-neighbor volume-barycenter chord and the face
normal. Boundary clearance is measured from the owner volume
barycenter to the meridional edge along the face normal.

| Grid | QUAD / TRI | Axis-touching cells | Maximum shape ratio | Minimum projected internal / boundary distance [m] | Largest chord angle | Minimum WLS reciprocal condition even / odd |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Historical primary | 2,240 / 0 | 167 | 18.18 | 0.000814 / 0.000356 | 69.63° | 0.4321 / 0.4329 |
| Stored preview | 6,114 / 1,536 | 310 | 7.46 | 0.000402 / 0.000188 | 58.97° | 0.3659 / 0.4000 |
| Historical 1000 Pa variant | 7,608 / 1,827 | 340 | 6.29 | 0.000513 / 0.000235 | 38.20° | 0.4337 / 0.3337 |

The primary grid spans $5.48\times10^{-8}$ to $0.328$ m³ in cell volume.
The internal chord lengths span 0.000896 to 0.208 m. Its highest aspect
ratio is at cell 1071, near the axial location of the narrow passages,
while the largest angle is at cell 1795 in the exterior. Cell 655 is a
small solid-side geometrical boundary cell in the vicinity of the
throat and has the largest estimated diffusion rate per unit
diffusivity. The smallest WLS reciprocal condition is at cell 1792.
The axis ring is relatively orthogonal, with a maximum angle of
10.32° and reciprocal conditions above 0.688. Its small volumes and
circumferential terms still reduce local step scales. The full archived
maps include the region IDs, boundary-adjacent cells, mixed interfaces,
distances, stencil row counts and a boundary turn measure. The
largest non-axis turns at connected edges are about 100° and include
corners. A turn angle from linear segments and unlabelled patch
junctions is neither a smooth-wall curvature estimate nor a
boundary-layer resolution measure.

The NS-3 reconstruction uses unlimited physical primitive gradients
with 1/distance row weights. The cylindrical basis reconstructs
even fields on weighted $x,r^2$ moments and the odd radial velocity
as $r$ times a polynomial with the corresponding odd moments. It
keeps the zero radial trace and finite $u_r/r$ at the axis. The
shared face correction uses the two neighboring means in the
respective coordinates. A separate mapped annular TRI mesh uses
the affine basis. The probes reproduce constants exactly, a compatible
parity polynomial on all three stored grids to at most
$3.29\times10^{-12}$, and affine data on the synthetic annular TRI
grid to at most $6.01\times10^{-14}$. These maxima cover cell and face
gradient quantities. The hybrid annular/axis tests also cover both
kinds of internal face and exact zero trace at the axis.
[NS-3 contracts](CompressiblePhysicalGradients.md)

The smooth test uses three distinct data paths, A with independently
quadrature-integrated primitive volume means, B with primitives
decoded from independently integrated conservative means, and C with
point values at the volume barycenter. The same closed analytic
temperature, axial velocity and odd radial velocity profiles are used
for all three, and B has strictly positive spatially varying density.
The per-cell scalar is the maximum absolute error in the dimensionless
velocity/temperature derivatives and hoop term. The face statistic
takes the maximum over each cell's incident non-axis faces, sampled at
their surface barycenters. Boundary entries for this geometry test use
the owner polynomial before imposing wall laws. The reported RMS is
volume-weighted over those per-cell quantities.

| Primary QUAD cohort | A cell / face RMS | B cell / face RMS | C cell / face RMS |
| --- | ---: | ---: | ---: |
| All cells | 0.2510 / 0.5959 | 0.2517 / 0.5963 | 0.2678 / 0.6160 |
| Axis-touching | 0.003074 / 0.006716 | 0.003084 / 0.006718 | 0.003107 / 0.006796 |
| Non-axis-boundary adjacency | 0.4188 / 1.0098 | 0.4197 / 1.0106 | 0.4512 / 1.0460 |

The coarsest outer cells dominate the global smooth-profile norm. For
example, cell 1785 has reciprocal condition 0.707 and the largest A
error. Geometry, resolution and nonlinear averaging all matter.
This test does not determine the order on a family of RPA grids.
Mavriplis and Thomas show why least-squares gradients require care on
stretched curved grids even when linear reproduction is satisfactory.
NASA VULCAN compares Green–Gauss and weighted least-squares variants.
Neither source gives a transferable error bound for these moments.
[Mavriplis and Thomas, NASA/CR-2003-212683](https://ntrs.nasa.gov/citations/20040070704) ·
[NASA VULCAN-CFD gradient comparison, §3](https://ntrs.nasa.gov/api/citations/20200002672/downloads/20200002672.pdf#page=9)

## Step estimator and independent diagnostics

The projected option uses $A_f \ell_f/d_f^2$ per internal face, with
revolved area $A_f$, chord length $\ell_f$ and positive projection
$d_f$. It gives the usual $A_f/d_f$ for orthogonal chords. The extra
factor $\ell_f/d_f$ reflects the increasing scale of a directional
correction with obliquity. Boundary terms use twice that scale, with
the chord from the owner barycenter to the face midpoint. That
factor estimates the owner-fit plus normal-correction scale. It does
not bound every wide WLS coefficient. The radial momentum metric
adds $(\int_i 2\pi\,dx\,dr)/\bar r_i$ inside the cell sum. Divide both
metrics by the volume and multiply by the conservative diffusivity
scale $\max(4\mu/3,k/c_v)/\rho_{\min}$. This scale and the convective
surface-wave sum give the local combined rate, with the established
0.85 controller margin and RK2 trial recheck. The previous tensor
options retain their step calculations. The projected estimate is
a measured safeguard with transactional rejection, not a proof of
absolute or nonlinear stability.

The primary grid's maximum momentum geometry metric is
$1.244\times10^7$ m⁻² and its axis-ring maximum is
$1.243\times10^6$ m⁻². The preview and 1000 Pa meshes give maxima
$4.642\times10^7$ and $2.917\times10^7$ m⁻² respectively. In
particular, the primary geometry-only momentum estimate cannot
supply an actual time step without the transport coefficients and
minimum density. Using the full frozen scale and boundary-condition
map remains necessary.

A separate small-grid test forms the centered finite-difference
Jacobian of the volume-normalized coupled operator about uniform
rest with stationary walls. It also forms the diffusion-only
matrix from the viscous operator, independently of the step
estimate. Perturbations of $2\times10^{-6}$ and $10^{-6}$ give
the same classifications. The RK2 update polynomial is
$1+z+z^2/2$. We compared its eigenvalue and singular-value
amplifications and a nonlinear step for a smooth radial/axial
perturbation at CFL 0.3 and an alternating axial perturbation
with first-axis-ring radial support at CFL 0.9. FE was also checked.
Weighted singular values rescale conservative components with
$\rho_{\rm ref}=1$ and the reference sound speed, then use the
square roots of revolved cell volumes. This makes the reported
nonnormal one-step amplification norm-dependent. The nonlinear
step matched the linear prediction to relative errors below
$3\times10^{-7}$ in the recorded volume norm.

| Closed grid and operator | Coupled spectral abscissa | Diffusion-only RK2 modal limit | Coupled RK2 modal limit | Accepted RK2 step at CFL 0.9 |
| --- | ---: | ---: | ---: | ---: |
| Mapped QUAD, Euler parity | +0.2200 | Infinite | None | 0.01183 |
| Mapped QUAD, parity with thermal diffusion | Roundoff | 0.07745 | 0.04381 | 0.00877 |
| Mapped QUAD, parity with momentum diffusion | Roundoff | 0.04020 | 0.02435 | 0.00566 |
| Mapped QUAD, parity with both | Roundoff | 0.04020 | 0.02430 | 0.00566 |
| Mapped hybrid, Euler parity | +7.651 | Infinite | None | 0.00645 |
| Mapped hybrid, parity with both | +4.080 | 0.007185 | None | 0.00250 |
| Mapped hybrid, constant convection with both | Roundoff | 0.007185 | 0.006237 | 0.00250 |
| Strongly skewed and stretched QUAD, constant convection with both | Roundoff | 0.008004 | 0.006398 | 0.000318 |

The hybrid heat-only and stress-only controls give coupled abscissae
+0.3893 and +7.651. Their isolated diffusion matrices have dissipative
modal spectra. The coupled positive modes are already present in the
historical unlimited convective parity operator on these closed
meshes. This rules out a purely diffusive step restriction as the
remedy for those modes. Some sampled perturbations still decay over
one step. Positive real parts of the semidiscrete spectrum predict
growth for sufficiently small steps even when a short trajectory
passes. With constant convection and both transports, the hyperbolic
and diffusive combination has no such measured growing mode. The
rescaled operator 2-norm at CFL 0.9 was about 1.016 on the hybrid and
1.004 on the highly skewed QUAD, so modal stability does not imply
one-step contraction. The latter case uses only 5% of its measured
coupled modal limit, which exposes the estimator's possible cost
on a stiff skewed grid. The time limit scales reported here pertain to
the finite probes and chosen reference states.

The primary QUAD topology is supported and no geometric defect
requiring remeshing was demonstrated. Use the constant-convective
branch as the first exploratory control with the actual coefficients
and patch map, and retain the positive-distance, admissibility and
transactional tests. Quantitative wall accuracy, the practical step
on the selected hot/cold field, and higher-order stability there
remain open. The local excluded archive
`output/verification/navier-stokes-rpa-readiness.6n5r5DfM/`
contains per-cell CSVs, mesh maps, both matrix sets, analyses and
reproduction commands.
