# Thermal wall-error plateau on the curved QUAD annulus

## Decision A and prototype status

The isothermal normal-gradient closure is the dominant contribution
to the NS-8C wall-layer plateau. This holds at all three tested
resolutions with both the historical decoding H and independently
integrated primitive means M. Replacing the temperature gradient
on the existing face quadrature nearly reproduces the effect of
replacing the entire wall energy flux by its analytical integral.
The chord geometry and two-point integration have separately
measurable effects. The analytical chord-temperature correction
reduces the error on the inner wall and increases it on the outer
wall.

The single experimental two-cell closure lowers the annular wall
RMS but fails to restore wall-layer convergence. It also worsens the
isothermal heat flux on the H tube. It remains a diagnostic only.
The production viscous operator, its options and the checkpoint
formats are unchanged.

## Geometry, reference and error conventions

This study reuses the NS-8C axisymmetric manufactured fields,
conservative cell averages, `PositiveTrace` policy and
`ProjectedOwner` closure. The grid and rates are in the same fixture
units as NS-8C. In dimensional variables, integrated Fourier heat
and wall work are rates of energy, in W. A face flux divided by
the revolved area is in W/m². An integrated energy residual divided
by the revolved cell volume is in W/m³.

For the annulus, the *physical* meridional wall radii are
\[
R_\pm(x)=\sqrt{r_\pm^2+d(x)},\quad
(r_-,r_+)=(0.3,1.3),\quad d(x)=16(0.16)[x(1-x)]^2 .
\]
The discrete boundary is the polygon consisting of straight chords
through the wall vertices. Even the unskewed annular QUAD has
curved physical walls and non-orthogonal interior faces. There is
no added interior-only skew in this witness. The tube QUAD has
a straight outer wall and unchanged geometry under the arc check.
The solid end faces are planar meridional segments and adiabatic
in both fixtures. Each wall comparison uses the same manufactured
fields, constant transport and thermal boundary types.

On a discrete chord the normal is the fixed outward meridional
unit normal. The two samples are at the Gauss abscissae along
the chord with weights proportional to the radius at each point.
Their sum is the revolved area
\(A_f=2\pi\ell_f(r_a+r_b)/2\). The volume is
\(V_K=2\pi\int_{K_h}r\,dx\,dr\). The owner sample evaluates the
polynomial at each chord Gauss point; the projection distance is
\(d_f=n\cdot(m_f-c_K)\), where \(m_f\) is the chord midpoint and
\(c_K\) is the revolved owner barycenter. This distance is
constant along the chord. The condition provides \(T_w=3\) at
each of these chord points although the analytical continuation of
the MMS attains 3 on the physical curve. The heat flux is zero by
construction on the adiabatic ends. Stationary wall work is zero
in the fitted operator.

The sign convention is \(Q_f=\int -k\nabla T\cdot n\,dA\), positive
for heat leaving the fluid. The owner viscous energy rate
receives \(W_f-Q_f\). A substitution adds the change of this
signed contribution to the owner before subtracting the analytical
cell rate. The energy equation has no separate hoop source. The
first solid layer is the NS-8C set of cells sharing a solid face,
including the end caps. The tables also report the isothermal
subset and the NS-8C fixed band of distance in the axial or radial
coordinate less than 0.125 from the solid boundaries. Face norms
operate on signed heat differences divided by the chord area and
use that area as weight. Cell norms apply the cell volume to
squared volume-normalized errors. Maxima are unweighted.

## Four wall comparisons

The C++ pilot records signed contributions for each solid face
before taking any norms.

1. **H or M** uses the fitted gradient, original isothermal or
   adiabatic condition, and native points and weights.
2. **G** uses analytical temperature gradients at those same
   points. The gradient-only substitution preserves the fitted
   zero mechanical work.
3. **D** uses direct Gauss–Legendre integration of the analytical
   flux on the same straight chord with measure \(2\pi r\,ds\).
   A separate substitution adds analytical work as well as heat.
   The work can be nonzero on the chord because the analytical
   velocity vanishes on the curve.
4. **C** uses \(r=R(x)\), measure
   \(2\pi R\sqrt{1+R'^2}\,dx\), and the corresponding arc normal.
   The inner and outer normals have opposite orientations. The
   arc integral is a face comparison. It is not inserted into a
   numerical residual per unit *chord* volume.

For a separate exact geometry check, the other three cell
faces are held fixed and the signed cap between chord and arc is
integrated. The exact curved-cell volume is \(V_h+\delta V\);
its exact integrated energy rate is \(R_h^\star+\delta R^\star\),
where \(\delta R^\star\) is the independently evaluated viscous
energy divergence integrated over the cap. The difference in
analytical arc and chord contributions \(W-Q\) agrees with
\(\delta R^\star\) within \(6.8\times10^{-18}\) in fixture units.
The wall-face RMS of the change in exact normalized energy rate
at N=32 is \(2.95\times10^{-5}\) on the inner wall and
\(3.80\times10^{-5}\) on the outer wall, using the corresponding
volumes and rates. There is no numerical evolution or numerical
reconstruction on the curved cells.

The reference formulas reuse the NS-8C analytical constitutive
and divergence expressions and do not call production flux
projection. The chord rule reproduces the archived integral.
Comparing one nine-point panel with four subdivided nine-point
panels gives maximum changes of \(4.6\times10^{-18}\) in chord
heat, \(7.7\times10^{-18}\) in arc heat and \(5.1\times10^{-18}\)
in cap energy rate. This convergence check is separate from the
difference between the two-point scheme and the reference rule.

## Reproduction and localization

### NS-8C reproduction with exact primitive means

The following first-layer RMS values reproduce the NS-8C M and
M-exact-walls entries at all three levels.

| N | M | M with exact chord heat and work |
| ---: | ---: | ---: |
| 8 | 2.16304e−2 | 6.80057e−3 |
| 16 | 1.89780e−2 | 3.77431e−3 |
| 32 | 1.78639e−2 | 1.94336e−3 |
| Pairwise RMS orders | 0.19, 0.09 | 0.85, 0.96 |

### Historical input and signed differences

| N | Closure \(Q_H-Q_G\) | Integration \(Q_G-Q_D\) | Geometry \(Q_D-Q_C\) | Change from analytical trace in the closure |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 2.417e−3 | 1.126e−6 | 1.347e−4 | 4.852e−4 |
| 16 | 1.197e−3 | 7.146e−8 | 3.406e−5 | 2.470e−4 |
| 32 | 5.942e−4 | 4.487e−9 | 8.541e−6 | 1.241e−4 |
| Pairwise RMS orders | 1.01, 1.01 | 3.98, 3.99 | 1.98, 2.00 | 0.97, 0.99 |

Values are area-weighted RMS of per-area heat differences on both
isothermal walls. At N=32 the closure contribution is 70 times the
direct chord-to-arc flux difference and roughly \(1.3\times10^5\)
times the quadrature contribution. The cancellation ledger uses
signed components. For the H first layer at N=32 the closure
increment and the remaining residual have RMS 0.01560 and
0.001954 and a normalized inner product of +0.157. Their
combined RMS is 0.01603. Differences between reported RMS
values are not additive error components. The straight tube
provides a second check. With M, the closure and native
integration contributions are both about \(1.59\times10^{-9}\)
at N=32 and cancel to the rounding scale against the
high-order chord reference.

At each chord point, the historical projected-owner derivative
can be written as
\[
g_n^{\rm wall}
 = g_n^{\rm WLS}+\frac{T_w-P(q)}{d_f}
 = \frac{T_w-\bar T + g_t^{\rm WLS}\,t\cdot(c_K-q)}{d_f}.
\]
The WLS normal coefficient cancels algebraically. The resulting
cell-mean-to-wall secant has an error of order \(h\) for a
generic quadratic normal temperature term. The wall trace error
on a chord is of order \(h^2\), but its contribution through
the closure is divided by \(d_f=O(h)\), so it too can contribute
at order \(h\). The direct arc-to-chord flux difference and the
trace error as seen by the closure are different effects.

Using the analytical chord temperature only inside that historical
closure reduces the H N=32 gradient RMS on the inner wall from
\(4.49\times10^{-4}\) to \(3.47\times10^{-4}\), while increasing
it on the outer wall from \(1.35\times10^{-3}\) to
\(1.58\times10^{-3}\). With M, the corresponding changes are
\(4.74\to3.55\) in units of \(10^{-4}\), and \(1.50\to1.73\)
in units of \(10^{-3}\). The perturbation therefore exposes a
partial cancellation on the outer wall. It provides no general
recovery. Replacing the gradient itself restores a last RMS
order of 0.95 in the H first layer and 1.46 in its fixed band.

## The single two-cell prototype

The prototype replaces the isothermal normal derivative only.
It keeps the owner tangential WLS derivative \(g_t\) and fits the
two remaining coefficients in
\(T=T_w+g_t\eta+a z+b z^2\) using the first two cells in the
same logical QUAD column. Here \(z\) is inward distance from the
chord, and \(\eta\) is tangential displacement from the Gauss
point. The fit uses the cell volume moments of \(z\), \(z^2\)
and \(\eta\) with revolution weighting. It evaluates \(-a\)
as the outward normal derivative. The fit uses the same
specified wall temperature and no analytical-field values.
The analytic quadratic test evaluates the exact cell means
independently in a straight tube. The resulting heat substitution
touches neither interior faces nor the historical stress and
wall work. Quad-column support is specific to these verification
fixtures.

| H annulus first-layer energy RMS | N=8 | N=16 | N=32 | Pairwise orders |
| --- | ---: | ---: | ---: | ---: |
| Historical | 2.024e−2 | 1.724e−2 | 1.603e−2 | 0.23, 0.11 |
| Exact gradient on native points | 6.851e−3 | 3.783e−3 | 1.954e−3 | 0.86, 0.95 |
| Exact chord heat and work | 6.673e−3 | 3.722e−3 | 1.930e−3 | 0.84, 0.95 |
| Historical with analytical chord trace | 2.291e−2 | 1.983e−2 | 1.855e−2 | 0.21, 0.10 |
| Two-cell prototype | 8.752e−3 | 9.327e−3 | 9.828e−3 | −0.09, −0.08 |

For H on the annulus, the prototype reduces the combined
isothermal face RMS from \(5.94\times10^{-4}\) to
\(3.70\times10^{-4}\) at N=32. Its face orders are 0.61 and
0.84. The outer wall benefits while the inner wall error
increases from \(2.18\times10^{-4}\) to \(3.34\times10^{-4}\).
Its first-layer maximum grows from 0.01491 to 0.01751 between
N=8 and N=32. The fixed band improves from 0.00822 to 0.00505
at N=32, with prototype orders 0.35 and 0.45. This improvement
does not extend to the first-layer or isothermal-layer order.
For M, the prototype first-layer orders are 0.10 and −0.02 and
the maximum grows. On the regular tube with H it changes the
N=32 heat RMS from \(8.12\times10^{-6}\) to
\(1.25\times10^{-5}\). The tube first-layer orders remain
close to the historical ones (0.83, 0.92 versus 0.84, 0.93).
The tube M heat error remains at the rounding scale.

The maximum absolute energy balance defect is \(2.0\times10^{-17}\)
for both fitted heat variants, using the sum of all cell
integrated energy rates plus signed boundary heat. All numerical
adiabatic heat and stationary wall work remain exactly zero.
The analytical trace and quadratic witnesses separate several
mechanisms, but do not establish which mixed or tangential
curvature terms dominate the prototype's remaining defect.

## Reproduction and validation

The NS-8C pilot gains the subcommand `wall-plateau`. Use the
existing optional `cfd_viscous_spatial_study` target with
`BUILD_VERIFICATION=ON`.

```sh
timeout 20s path/to/cfd_viscous_spatial_study wall-plateau > wall.csv
ctest --test-dir path/to/build --output-on-failure -R '^axisymmetric_viscous_spatial_qualification$'
```

The archive contains both pairwise orders for area/volume RMS
and maxima, both wall patches, both inputs and every
substitution in the three regions, with signed raw data.
The report [NS-8C spatial qualification](CompressibleViscousSpatialQualification.md)
and its authenticated archive provide the historical witness.
The final diagnostics and registered pilot control were run in
isolated GCC Release and Clang ASan/UBSan builds. The signed
Release and sanitizer ledgers agree on all 46,520 rows.
Formatting was checked repository-wide and clang-tidy was
targeted at the changed pilot and its included headers.

[Evidence, commands and complete tables](../output/verification/viscous-wall-ns8c1.3AzdngVX/README.md)

![Flux differences and first-layer energy rate error](../output/verification/viscous-wall-ns8c1.3AzdngVX/wall-diagnostics.png)
