# Spatial verification of axisymmetric viscous fluxes

## Decision B

The tested smooth grids support decreasing viscous face errors on
QUAD, TRI and the aligned TRI–QUAD transition. The qualification of
the **volume-normalized viscous residual** is narrower. The tensor
tube has second-order core energy-rate convergence in this study.
The curved QUAD annulus retains good core convergence but shows a
wall-layer plateau. TRI and mixed grids show slower convergence near
the axis and the transition. On the skewed hybrid the wall residual
grows under refinement. These limits persist with exact primitive
means and cannot be attributed solely to the conservative-to-primitive
conversion.

The NS-8B moment correction is beneficial for the isothermal heat
flux of the regular tensor tube. It largely removes the input bias
across the matrix while sometimes exposing a larger operator error.
It provides no general wall, axis or transition recovery and remains
confined to verification.

## Basis of the comparison

Thomas, Diskin and Rumsey use local computational windows to separate
interior, boundary and singularity effects. This study uses regional
norms on globally refined meshes, with both a layer of shrinking
thickness and fixed physical bands. It does not impose their local
downscaling boundary conditions. Diskin et al. distinguish face
gradient error, truncation error and solution error of viscous
finite-volume operators on irregular and mixed grids. That separation
applies here. The present operator has axisymmetric weighting,
physical wall closures, a hoop source and coupled velocity and
temperature gradients. The cited Cartesian scalar results cannot
supply an expected solution order for this solver.
[Thomas, Diskin and Rumsey](https://ntrs.nasa.gov/citations/20080008295)
· [Diskin et al.](https://fun3d.larc.nasa.gov/papers/ccvsnc_aiaaj.pdf)

The tube uses the NS-5 manufactured field from
`verification/compressible/support/ViscousWallCases.hpp`. The curved
annulus preserves its polynomial structure by shifting both wall
values of \(r^2\) by \(d(x)=16\alpha[x(1-x)]^2\), with
\(\alpha=0.16\). Its exact field is
\[
s=r^2,quad f=x(1-x),\quad
g=(s-d-0.09)(1.69-s+d),\qquad
u_x=0.4fg,quad u_r=0.25rfg,\quad
T=3+0.3f^2g,\quad \rho=1+x/5+s/7.
\]
The ideal annular walls are no-slip and isothermal at \(T=3\).
The ends are no-slip and adiabatic. The tube has the zero-radius
axis in place of the inner wall. The two radial-wall meshes use
straight meridional chords. At quadrature points on a curved-wall
chord the exact continuation of the smooth field can differ from
the prescribed wall data. We measure both the chord distance and
the boundary trace mismatch. Curvature, changes in the analytical
profile and the error from representing the curved wall by chords
are combined when comparing the tube with the annulus. Comparisons
between topologies on one domain avoid that confounding.

With \(\gamma=1.5\), \(R=1\), \(c_v=2\), \(\mu=0.25\) and
\(k=0.5\), the exact state uses conservative volume means under
\(dV=2\pi r\,dx\,dr\). The reference uses the owner-normal sign
for \(\tau n\) and \(q\cdot n\), with \(q=-k\nabla T\).
The viscous energy rate from a face is wall work minus outward
heat. The radial hoop contribution is
\(-2\pi\int_K \tau_{\theta\theta}\,dx\,dr\) and uses the
meridional area measure. The axis trace is zero for \(u_r\).
The finite local hoop strain is \(\lim_{r\to0}u_r/r\).

| Label | Input and operator |
| --- | --- |
| H | Historical decoded primitives, physical WLS, shared face correction and projected-owner walls |
| A | NS-8B moment-corrected primitive means with the same physical operator |
| M | Independently integrated exact primitive means, with the same physical operator |
| G | Exact sampled values and derivatives on the production face and source quadratures |
| Qref | Checks of the independent cell integration and analytical divergence identities |

H, A and M use the same `PositiveTrace` policy and wall modes at every
level, including the regular tensor reference. The use of
`ProjectedOwner` on all domains isolates topology in comparisons.
It differs from the moment wall closure used for the regular
annulus in NS-8B. All open-boundary options and production defaults
are outside this matrix. The analytical test checks that the H
face fluxes and cell rates match the production conservative-entry
path exactly on two closed fixtures.

## Grids and regions

Eight deterministic series use \(N=8,16,32\) divisions in both
logical coordinates. QUAD and TRI use the same vertices on each
common domain. The hybrid splits the left half into TRI and leaves
the right half QUAD, with the same axial transition at each level.
The tube TRI degradation varies the radial spacing alone through
\((e^{2.5\eta}-1)/(e^{2.5}-1)\). The hybrid annulus degradation
moves only interior abscissae by \(0.14(16x(1-x)\eta(1-\eta))\).
Its wall chords are identical to the unskewed hybrid. The
deformations change cell anisotropy and non-orthogonality
together within the affected mesh. This study does not separate
their individual effects.

| Family at N=32 | TRI / QUAD | h | Max aspect proxy | Max non-orthogonality |
| --- | ---: | ---: | ---: | ---: |
| Tube QUAD | 0 / 1024 | 0.03125 | 1.00 | 0.0° |
| Tube TRI | 2048 / 0 | 0.02210 | 4.00 | 26.6° |
| Tube hybrid | 1024 / 512 | 0.02552 | 4.00 | 26.6° |
| Tube stretched TRI | 2048 / 0 | 0.02210 | 9.07 | 68.1° |
| Curved annulus QUAD | 0 / 1024 | 0.02996 | 1.49 | 31.8° |
| Curved annulus TRI | 2048 / 0 | 0.02119 | 7.40 | 53.5° |
| Curved annulus hybrid | 1024 / 512 | 0.02446 | 7.40 | 53.5° |
| Curved annulus skewed hybrid | 1024 / 512 | 0.02446 | 12.58 | 65.6° |

Here \(h=\sqrt{\sum_K A_K/N_{\rm cell}}\) uses meridional areas.
The aspect proxy is the maximum squared edge length divided by
cell area. Non-orthogonality is the acute angle between a face
normal and the chord of the two revolved cell barycenters.
The CSV also records RMS angles, minimum and maximum
\(\sqrt{A_K}\), WLS condition estimates, and mesh counts at all
levels. The bowed chords have maximum midpoint radial deviation
\(9.35\times10^{-4}\) at N=32. The refined stretched TRI does
not lose WLS rank. Its minimum reported reciprocal condition
at N=32 is 0.102. [Geometry matrix](../output/verification/viscous-spatial-ns8c.NtBsbdyh/validation/geometry.csv)

Regions were fixed before measurement. Axis-layer cells touch
\(r=0\) by a vertex or face. The fixed axis band selects
volume barycenters below \(r=0.125\). The wall layer contains
cells sharing a solid face. The fixed wall band uses barycenters
with axial or radial clearance below 0.125 from the ideal walls.
A corner cell touches a vertex common to two patches. Interface
cells share a TRI–QUAD face. Core cells exclude all these
topological exceptions. Face regions include the interface,
faces adjacent to the axis layer, wall types and wall corners.
Regions can overlap. Volumes weight cell errors, revolved areas
weight face errors, and meridional lengths weight the zero-area
axis line. We report RMS, sample maxima and both pairwise orders.
The rate errors are divided by actual cell volume. RMS values from
unequal-width regions do not estimate the same norm.

## Independent references and budget checks

A nine-point Gauss–Legendre product rule on the Duffy map integrates
cell references and all face fluxes use a separate nine-point
line rule. In exact arithmetic the cell rule integrates total
polynomial degree 15 with the revolution weight. Subdivision via
a centroid fan checks the reference against the independent
cell decomposition. Cartesian symbolic differentiation of
\((u_x,yu_r/r,zu_r/r)\), with \(s=y^2+z^2\), checks the
curved field, stress divergence and energy rate at 16 points.
All differences are at most \(6.7\times10^{-16}\).
The maximum volume relative defect is \(4.05\times10^{-16}\),
the subdivision mean defect \(5.64\times10^{-16}\), and the
pointwise-in-cell defect of the independently integrated boundary
flux plus hoop identity \(7.26\times10^{-15}\) per volume.

The G residual RMS is below 0.83% of the smaller H/A error for
core and wall energy, interface energy and axis-layer radial
momentum over the reported levels. G traction is at most 0.057%
of the smaller H/A wall traction error. One near-cancellation
exception is the improved tensor-tube isothermal heat error.
G is 7.75%, 1.87% and 0.44% of A's heat RMS across the levels.
Replacing the high-order face reference by the exact values on
the native quadrature changes A's heat RMS from
\(5.25\times10^{-6}\) to \(5.62\times10^{-6}\) at N=8 and
from \(3.63\times10^{-7}\) to \(3.64\times10^{-7}\) at N=32.
The improvement over H and its interpretation survive this
comparison. Very small errors in M's regular-tube heat flux
are cancellation-sensitive and are not used to assign an order.

Independent accumulation of the emitted integrated face fluxes
adds to the owner and subtracts from the neighbour. Including the
hoop rate, its maximum cell-rate disagreement is
\(4.23\times10^{-15}\) per volume. The global balance
disagreement is at most \(8.76\times10^{-17}\).
Numerical adiabatic heat, axis flux, axis radial velocity
trace, and stationary-wall mechanical work are identically
zero on this matrix. These checks do not imply local
consistency of the reconstructed stress or heat flux.

## Refinement results

The table gives N=32 RMS and the last observed L2 order for the
energy rate per volume. Each cell reports H followed by A.
The first pair of orders and the full L-infinity data are in the
[regional tables](../output/verification/viscous-spatial-ns8c.NtBsbdyh/orders.csv).

| Family | Core H / A | Wall layer H / A |
| --- | --- | --- |
| Tube QUAD | 1.92e−4 (2.02) / 1.93e−4 (2.00) | 1.95e−3 (0.93) / 1.90e−3 (0.93) |
| Tube TRI | 4.18e−3 (0.77) / 4.26e−3 (0.78) | 9.19e−3 (−0.00) / 9.08e−3 (−0.02) |
| Tube hybrid | 3.14e−3 (0.84) / 3.20e−3 (0.85) | 5.68e−3 (0.17) / 5.61e−3 (0.16) |
| Tube stretched TRI | 5.83e−3 (0.64) / 5.88e−3 (0.65) | 1.49e−2 (0.22) / 1.49e−2 (0.22) |
| Curved annulus QUAD | 2.77e−4 (1.69) / 3.01e−4 (1.62) | 1.60e−2 (0.11) / 1.74e−2 (0.07) |
| Curved annulus TRI | 4.57e−3 (0.71) / 4.56e−3 (0.71) | 2.19e−2 (−0.04) / 2.42e−2 (−0.06) |
| Curved annulus hybrid | 3.93e−3 (0.77) / 3.90e−3 (0.77) | 1.87e−2 (0.10) / 2.03e−2 (0.07) |
| Curved annulus skewed hybrid | 8.65e−3 (0.45) / 8.61e−3 (0.45) | 3.16e−2 (−0.06) / 3.32e−2 (−0.06) |

- **Input conversion.** A reduces N=32 primitive-temperature RMS
  by about 12–29 times across these series. The last observed
  input order is about two in H and 2.9–3.4 in A. This is a result
  for the supplied cell data. It is not the error order of the
  resulting viscous operator.
- **Face gradients and loads.** Interior normal and tangential
  diagnostics, wall-normal and wall-tangent diagnostics,
  heat and traction are in the paired CSV. At the TRI–QUAD
  interfaces the temperature-normal RMS is close to first
  order, with similar H/A values. The last tangential and
  normal orders can differ and cannot stand in for the rate
  order. The regular tube outer heat RMS decreases from
  8.12e−6 to 3.63e−7 with A at N=32. The last order changes from
  0.90 to 1.91. The corresponding wall traction changes by less
  than 1%. On all four curved annulus meshes A worsens the
  isothermal heat RMS by about 8–10%. Wall traction nonetheless
  improves slightly.
- **Axis and transition.** The stretched TRI N=32 near-axis
  normal-temperature errors are 6.84e−3 in H and 6.79e−3 in A.
  The first-ring radial residual RMS stays near 0.223 with
  last order 0.14. A fixed axis band dilutes the localized defect.
  For M its N=32 radial residual RMS is 0.0142 in the band
  and 0.222 in the first ring, with the same maximum of 0.619.
  In the tube hybrid the interface-layer energy-rate RMS is
  near 0.016 with last order around 0.09. A has negligible
  influence there. Maxima and corner data are reported
  separately so the small weights of near-axis cells cannot
  hide those errors.

![Regional viscous refinement](../output/verification/viscous-spatial-ns8c.NtBsbdyh/regional-convergence.png)

## Localization with exact component substitutions

Starting from M, the verification driver replaces selected
integrated fluxes or the hoop source with their analytical
integrals **in the diagnostic ledger**. Interior replacements
always modify both neighbours using the oriented shared flux.
The substitution does not enter any evolution or production
operator. It exposes the actual component contribution with
the other errors and possible cancellations still present.

| Witness at N=32 | M RMS | Exact component substituted |
| --- | ---: | ---: |
| Curved annulus QUAD, wall-layer energy rate | 1.79e−2 | 1.94e−3 with wall fluxes |
| Skewed curved hybrid, wall-layer energy rate | 3.34e−2 | 2.37e−2 with wall fluxes |
| Tube hybrid, interface-layer energy rate | 1.60e−2 | 3.14e−3 with transition fluxes |
| Stretched TRI, axis-layer radial rate | 2.22e−1 | 1.62e−1 with the hoop source |

On the curved QUAD annulus, exact wall fluxes restore a last
wall-rate order of about 0.96 alongside the unchanged interior
error. The actual closure reduces M's wall-normal temperature
RMS from 4.98e−3 (owner derivative) to 1.32e−3. Its remaining
flux error is sufficient to explain the plateau after dividing
by cell volume. The corresponding RMS of the ideal-to-chord
temperature trace mismatch is 3.33e−6. The chord and the closure
errors are not individually removed in this diagnostic.

On the skewed hybrid the exact-wall substitution leaves a
plateau. The skew moves the interior nodes while holding the
wall chords fixed, so the stronger defect cannot be ascribed
to a change in wall geometry alone. On the tube hybrid the
transition replacements restore about 0.71 last RMS order,
while the maximum stays high at 0.149. On the skewed annulus
hybrid, exact interface fluxes have little effect on N=32 RMS
in the interface layer and worsen its maximum. The regular
transition result therefore does not transfer to the skewed
case. The hoop substitution on the stretched TRI lowers the
first-ring error but leaves substantial face-related error and
does not restore even first-order local convergence.

![Localization by exact flux and source substitutions](../output/verification/viscous-spatial-ns8c.NtBsbdyh/component-substitutions.png)

## Short trajectories and robustness

SSP-RK2 advances the viscous operator alone to the common physical
time \(t=2\times10^{-4}\). Density is held fixed and a time-independent
source is the negative of the analytically integrated viscous rate.
The continuous manufactured solution is therefore steady. The
discrete operator is not used to construct the forcing. These controls
isolate the propagation of viscous spatial errors, without convective
transport. For each H/A pair the starting conservative averages,
source, quadratures and closures are identical. Each step uses a
separate candidate state. The accepted increments balance the
time-integrated wall fluxes, hoop source and independent forcing.
All runs reach the requested time with zero rejected updates.
The maximum absolute balance defect is 3.95e−16 and the decoded
temperatures stay within [3.0000094, 3.018658].

On N=16 the step is halved from 8 to 16 steps on the two annuli
and from 16 to 32 on the stretched TRI. To report a resolved
benefit, the change in exact-solution error must exceed four times
the largest H or A difference between the two step sizes. This is
a discrimination criterion for these comparisons.

| Witness | H temperature RMS | A temperature RMS | H–A RMS | Max step-halving RMS |
| --- | ---: | ---: | ---: | ---: |
| Stretched TRI tube, all cells | 1.11e−6 | 1.11e−6 | 2.31e−8 | 5.43e−10 |
| Stretched TRI tube, first axis ring | 4.86e−5 | 4.83e−5 | 6.52e−7 | 3.58e−8 |
| Curved QUAD annulus, wall layer | 1.17e−6 | 1.25e−6 | 8.24e−8 | 3.73e−12 |
| Skewed curved hybrid annulus, wall layer | 2.32e−6 | 2.42e−6 | 1.58e−7 | 2.41e−10 |

The small first-ring temperature benefit on stretched TRI was
unresolved with 8/16 steps and was resolved at 16/32. The all-cell
temperature error increases by about 0.22% there. The two curved
wall-layer temperature errors increase by about 6.6% and 4.2%.
No transferable global temperature gain is established by these
short trajectories. The traction change on the regular tube is
below 1% in RMS and supplies no evidence of an improved traction
order. A benefit on fully coupled compressible trajectories or a
stability limit for the full nonlinear scheme remains unresolved.
The tables include velocity-momentum and energy errors as well as
the temperature differences.
[Trajectory comparison](../output/verification/viscous-spatial-ns8c.NtBsbdyh/trajectory-comparison.csv)

The authenticated NS-8B jump control remains a limitation. At a
face-aligned velocity and thermal jump H reproduces the given
primitive means and A changes the largest axial velocity and
temperature means by 0.810 and 0.0806 in fixture units. In the
historical insulated scalar heat control the rate convention is
\(\dot T_K=R_{E,K}/(V_K\rho_K c_v)\), with positive viscous energy
rate for heating and density frozen. At uniform T and nonuniform
density H has no negative off-diagonal entries on the 25-cell
tensor QUAD and A has 47. At the historical combined step estimate
\(\Delta t=0.00201235\), the mean-free, energy-weighted Forward Euler
and SSP-RK2 norms for A are 0.995968 and 0.995976. Dissipation and
loss of the off-diagonal sign property coexist. NS-8C makes no new
monotonicity, discontinuity or nonlinear stability claim.
[NS-8B stability data](../output/verification/primitive-mean-ns8b.BBtnnyox/stability.csv)
· [NS-8B report](CompressiblePrimitiveMeanReconstruction.md)

## Assembly cost

The GCC Release timer for the N=32 skewed annulus hybrid (1536 cells,
2624 faces) runs nine alternating batches with 20 assemblies per
method and excludes preprocessing. The timed operation includes
primitive decoding, WLS and full viscous assembly. A also performs
the mean correction. H costs a median 1.073 ms per assembly, with
batch means from 1.066 to 1.081 ms. A costs 1.135 ms, from 1.128
to 1.148 ms. The median difference is 5.8% on this small fixture.
[Batch measurements](../output/verification/viscous-spatial-ns8c.NtBsbdyh/validation/cost-final.csv)

## Scope of qualification and reproducibility

Resolved on these fixtures are the regular tube QUAD core energy
rate, its isothermal heat-flux gain with A, the shared-flux and hoop
balances, and the adiabatic and zero-radius traces. Curved-wall,
near-axis TRI and mixed-grid transition rates remain only partially
qualified. A minimal follow-up witness is curved annulus QUAD with
N=16/32 and M input. On the same chords, compare the existing
projected-owner closure using ideal-wall data and exact chord trace
data, then substitute the analytical normal derivative alone.
This would distinguish the contribution of the chord boundary data
from that of the discrete normal derivative before choosing any
production correction. The stretched TRI first ring and the skewed
hybrid require separate investigations. Their remaining defects
are not isolated to one wall or source term by the present evidence.

The optional target `cfd_viscous_spatial_study` is enabled by
`BUILD_VERIFICATION`. Its deterministic fixtures have no private
inputs. The local archive contains separate Release and sanitizer
build commands, guarded invocations, raw results, both pairwise
orders, figures and integrity proofs. Reproduce the study and
history-independent analytical controls with the following
subcommands of that target. Use a separate output directory for
regeneration.

```sh
timeout 15s cfd_viscous_spatial_study controls
timeout 15s cfd_viscous_spatial_study study > study.csv
timeout 15s cfd_viscous_spatial_study geometry > geometry.csv
timeout 15s cfd_viscous_spatial_study symbolic-samples > symbolic-samples.csv
timeout 15s cfd_viscous_spatial_study time > time.csv
timeout 15s cfd_viscous_spatial_study costs > cost.csv
```

[Local evidence and exact invocations](../output/verification/viscous-spatial-ns8c.NtBsbdyh/README.md)
