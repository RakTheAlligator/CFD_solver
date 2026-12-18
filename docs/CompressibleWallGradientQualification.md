# Qualification of physical wall gradients

The frozen NS-5 study compares the NS-4 analytic-value WLS row,
the same cell fit using real-cell rows alone, a one-cell Dirichlet
formula and a tensor product wall polynomial. It also integrates
exact point samples with the NS-4 operator to separate quadrature
and constitutive assembly from reconstruction. In every case
the flux uses the same revolved face measure. No manufactured
rate is derived by cancelling the discrete operator.

## Weighted cell moments at the wall

Let \(n\) be outward, \(t\) the dimensionless inward distance
from the wall and \(H\) the width of the normal stencil.
For fixed \(f_w\), fit
\(f=f_w+a_1t+a_2t^2+a_3t^3\)
to the means in the first three normal layers. The row at layer
\(j\) contains \(\langle t^m\rangle_j\), \(m=1,2,3\), with the
one-dimensional measure \(dx\) in the axial direction or
\(r\,dr\) in the radial direction. On tensor cells the volume
measure separates. The wall derivative is \(-a_1/H\).
The one-cell comparison retains just \(m=1\) and the
first normal strip. Its distance is the relevant mean inward
coordinate, not the midpoint of a radial interval.

For the polynomial method, interpolate the three tangential cell
means to the Gauss abscissa. Axial tangents use a quadratic
polynomial in \(x\). Tangents on axial walls use a quadratic in
\(r\) on the annulus. On a tube the even tangential basis is
quadratic in \(r^2\), and the odd basis for \(u_r\) is \(r\)
times the same even basis. In the odd projection one fits
physical primitive means directly using moments of \(rP(r^2)\)
in the revolved measure. This is equivalent to dividing the
means and moments by the first radial moment, then interpolating
the normalized polynomial. The two one-dimensional maps give
one weight per cell across the local three-by-three stencil.
Adiabatic faces need no Dirichlet stencil for the normal heat
flux. They retain the existing WLS tangential derivative.

The moments are formed in normalized coordinates with a
four-point Gauss rule, which integrates the basis moments with
their density \(r\). The transposed moment systems are solved
during preparation with full-pivot LU. A scaled reciprocal
condition below \(10^{-8}\) is refused. At runtime the wall performs
weighted contractions and reuses the NS-4 flux kernels. For a
compatible field in the represented normal and tangent bases,
the normal derivative is reproduced up to rounding. On a smooth
grid with true volume means, the cubic normal fit gives a
third-order derivative in the normal direction, provided the
tangential interpolation error is no larger. A cell-average rate
divides the face error by a width of order \(h\). Even a
third-order wall flux does not make the entire local rate
third order. At the first interior face, the error from the
shared NS-3 correction can still scale as \(h^2\), leading to an
\(O(h)\) wall-cell defect if the leading errors do not cancel.

## Analytic cases and means

The one-unit-long annulus has \(r_i=0.3,\ r_o=1.3\).
The tube has \(0\le r\le1\). The logarithmic conduction case uses
\(T_i=3,\ T_o=3.4\), and adiabatic ends. Its inner and outer
heat rates are \(\pm 2\pi L k(T_o-T_i)/\log(r_o/r_i)\).
The tube conduction test uses \(T=3+0.4r^2\), with wall
temperature 3.4 and adiabatic ends. The exact rate per volume is
\(1.6k\) and \(q_r=-0.8kr\), including the regular axis limit.
The work of stationary walls vanishes in both controls.

The manufactured fields use \(X=x(1-x)\), \(s=r^2\), and
\(G=1-s\) in the tube or \(G=(s-r_i^2)(r_o^2-s)\) in the annulus.
The velocities are \(u_x=0.4 XG,\ u_r=0.25r XG\).
The temperature is \(T=3+0.3X^2G\) and the density is
\(1+x/5+s/7\) or constant one for the density control.
The walls are stationary, the radial solid boundaries have
\(T_w=3\), and the axial ends are adiabatic. The polynomial
also satisfies an isothermal trace at those ends. The
manufactured check uses \(\gamma=1.5,\ R=1,\ \mu=0.25,\ k=0.5\).
An independent symbolic Cartesian lift with
\(r^2=y^2+z^2\) verifies the derivatives in the continuous
momentum and energy rates and the boundary data. The cell and
face reference integrations use a nine-point rule, independent
of the numerical face rule. The coupled results include
the existing Euler convective wall flux and the pressure source.

The tests also check equilibrium, conservation signs, incompatible
patches and reordered mesh geometry. In the tube, the exact
outer axial shear force of the manufactured profile is
\(-0.8\mu(2\pi/6)\). The scalar integrated radial traction is
\(-(4/3)(0.5)\mu(2\pi/6)\). Both are recovered within
\(10^{-13}\) in fixture units. The same wall has zero work.
A separate adiabatic sample preserves a nonzero tangential
temperature derivative and eliminates its normal component.
[Verification profiles](../verification/compressible/support/ViscousWallCases.hpp)
· [Wall tests](../tests/compressible/AxisymmetricViscousWallTests.cpp)

## Accuracy and local defects

The CSV reports weighted L1, RMS and maximum errors for face
flux densities and cell rates. Rates are assessed both integrated
and divided by volume. The interior, physical walls, axis first
ring and corners are distinct. Corners are cells with two
boundary faces, including the end–axis corner. The MMS sweeps
use \(N=8,16,32,64\) intervals in each direction.

| Case and measure | WLS rows with true means at \(N=64\) | One cell with true means at \(N=64\) | Moments with true means at \(N=64\) | Moments with decoded means at \(N=64\) |
| --- | ---: | ---: | ---: | ---: |
| Annulus conduction, wall \(T_n\) RMS | 9.30e-3 | 4.76e-3 | 1.95e-5 | 1.95e-5 |
| Annulus conduction, wall energy rate RMS | 0.296 | 0.152 | 2.41e-3 | 2.41e-3 |
| Annulus MMS, wall \(T_n\) RMS | 2.42e-3 | 8.27e-4 | 1.26e-6 | 9.28e-5 |
| Annulus MMS, wall energy rate RMS | 7.78e-2 | 2.17e-2 | 7.90e-4 | 3.14e-3 |
| Tube MMS, wall \(T_n\) RMS | 2.45e-3 | 2.78e-4 | 6.67e-7 | 1.12e-5 |
| Tube MMS, wall energy rate RMS | 8.02e-2 | 3.03e-3 | 9.65e-4 | 1.07e-3 |

The logarithmic case reproduces the NS-4 WLS local wall plateau.
The no-row WLS control increases that plateau to 0.439 on the
last grid. One-cell elimination of the wall value reduces the
constant but leaves a wall-rate plateau. The moment method
gives final observed order 2.75 for the wall heat flux and 1.13
for the wall rate in this case. The regular tube's pure conduction
rate with exact primitive means is recovered to rounding by both
WLS and the polynomial method. The one-cell linear stencil
exposes the radial quadratic defect.

For the MMS with true primitive means, the final wall
temperature derivative order is 3.06 in both geometries and
the wall energy rate order is 0.98. The annular wall velocity
derivative is close to order three. The tube velocity field is
in the fitted bases and the errors are at roundoff. Actual
decoded data reduce the wall thermal and traction orders toward
one. Exact samples give about order four in the global energy
rate on these profiles. Interior heat flux with decoded inputs
approaches order two, and the adiabatic tangential derivative
also approaches order two in the MMS. The decoded tube
first-ring energy rate reaches order 1.80 and the radial
momentum rate order 0.95 across the last refinement. The
combined global energy-rate errors have final orders about
1.37 and 1.46 in the annulus and tube, respectively. Their
integrated momentum and energy balances close below
\(4\times10^{-15}\) in the fixtures. A supplementary tube
with mild radial exponential spacing shows a decoded wall
energy rate order 0.94 from \(N=16\) to \(N=32\). It does not
qualify highly stretched or curved meshes.
[Existing NS-4 frozen reference](AxisymmetricViscousFluxAssembly.md)
· [Study driver](../verification/compressible/ViscousWallStudy.cpp)

## Why decoded means change the result

With an overbar denoting the revolved volume mean and a tilde
the density-weighted mean,
\[
\tilde{\boldsymbol u}=\bar{\boldsymbol u}
 + \frac{\overline{(\rho-\bar\rho)(\boldsymbol u-\bar{\boldsymbol u})}}{\bar\rho},
\qquad
T(\bar U)=\bar T+
 \frac{\overline{(\rho-\bar\rho)(T-\bar T)}}{\bar\rho}
 + \frac{\overline{\rho\lvert\boldsymbol u-\tilde{\boldsymbol u}\rvert^2}}
        {2c_v\bar\rho}.
\]

The first thermal term can have either sign. The last is
nonnegative and remains at constant density. For an axial
affine velocity \(u=\beta x\) at constant density it equals
\(\beta^2 h_x^2/(24c_v)\). With affine \(\rho=1+\alpha x\)
and a cell centered at the origin the representative axial
velocity shift is \(\alpha\beta h_x^2/12\). The archive checks
these identities for affine and quadratic velocities. True
primitive means, decoded proxies and values at the volume
barycenter are all distinct. A point value supplies no cell
variance. In the tube first ring the center-value comparison
reduces the final local energy-rate order to 0.32, whereas the
corresponding true-mean case reaches 1.93. Substituting point
values for volume data is therefore not a remedy.

The derivative weights at a prescribed value are \(O(1/h)\)
and have a nonzero sum with respect to the cell data alone.
A smooth \(O(h^2)\) mean bias can produce an \(O(h)\) wall
derivative defect even when the pointwise wall value is exact.
It can remain \(O(1)\) after normalization in the nearby wall
cell. The split diagnostic confirms this for the annular MMS.
At \(N=64\) the wall energy-rate RMS is \(3.13\times10^{-3}\)
when temperature alone is decoded, \(7.88\times10^{-4}\)
when velocity alone is decoded, and \(3.14\times10^{-3}\)
when both are decoded. Only the velocity-decoded result retains
the \(O(h)\) wall-rate decrease of the true-mean case.
In the tube's first ring, the covariance and variance thermal
terms have RMS \(1.56\times10^{-7}\) and \(3.44\times10^{-7}\),
respectively, for the variable-density case on the finest grid.
Neither term was removed from the conserved energy.
The mixed-input controls isolate errors using analytic means
and are verification data only.
[NS-2 gas and transport contracts](CompressibleThermodynamicsAndTransport.md)
· [NS-3 primitive and gradient contracts](CompressiblePhysicalGradients.md)

## Cost and reproducibility

GCC Release serial measurements used five paired, rotating runs,
25 repeated evaluations per combination and two tube sizes.
The coupled measurement includes an Euler trace. Kernel timings
exclude mesh generation and I/O.

| \(N\) | Method | Wall setup | Wall sample sweep | Viscous assembly | Coupled traced assembly | Wall table bytes |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 16 | One cell | 26.6 μs | 2.34 μs | 194 μs | 518 μs | 29,960 |
| 16 | Moments | 151 μs | 2.85 μs | 196 μs | 519 μs | 29,960 |
| 48 | One cell | 234 μs | 10.6 μs | 1,711 μs | 4,586 μs | 140,040 |
| 48 | Moments | 604 μs | 12.8 μs | 1,717 μs | 4,592 μs | 140,040 |

On the 48 grid, the diagnostic sweep took about 7 μs. The
separate linked allocation/phase probe measured about 20.4
and 23.1 μs for the wall sample plus constitutive and normal-flux
kernel, and 1.74 ms for the NS-4 analytic-value WLS comparison.
It recorded no allocation in 32 repeated assemblies, wall
kernel sweeps or diagnostic sweeps for either wall method.
Preparation allocates its tables and temporaries. The fixed-size
prepared record has room for the larger stencil in both
methods. These local runs address frozen assembly cost.

Configure GCC Release with BUILD_TESTING and BUILD_VERIFICATION.
From the isolated build use the following guarded commands.

~~~bash
ctest --test-dir "$build" --output-on-failure -R '^axisymmetric_viscous_walls$'
timeout -k .3s 16s "$build/cfd_viscous_wall_study" study > frozen.csv
timeout -k .3s 12s "$build/cfd_viscous_wall_study" costs > costs.csv
~~~

The local `navier-stokes-boundaries.*` archive contains raw
data, plots, independent symbolic checks, sanitizer slices,
guarded commands and file provenance. The Release suite has
94 registered and passing tests. The four targeted Clang
ASan/UBSan tests and the small frozen matrix pass. The first
full sanitizer pilot reached its time guard. Leak detection
was disabled in these runs. Pinned formatting, Python and
stand-alone headers pass. The five selected translation units
pass the blocking clang-tidy policy. New Euler comparisons
cover the five fluxes, both steady methods, MeanVariance and two
cross-build restarts. The checks reproduce the archived baseline
results byte for byte. Full GitHub Actions validation is pending.

**Decision C.** The closed physical laws and conservative
frozen assembly support starting temporal integration work
on the qualified regular tensor grids. The evidence supports
the polynomial wall method over the one-cell comparison.
It does not establish uniform local wall consistency with
decoded conservative data, as shown by the annulus plateau.
Qualifying wall accuracy for general evolved solutions requires
either a more accurate primitive representation or a justified
change to the near-wall discretization, accompanied by separate
temporal stability and accuracy tests. The NS-2 reserve for
platforms with narrower `long double` exponent range remains.
