# Axisymmetric viscous flux and frozen spatial assembly

NS-4 adds a spatial contribution for laminar, non-swirling,
axisymmetric flow with constant dynamic viscosity \(\mu\) and thermal
conductivity \(k\). The experiment starts from the local NS-1–3 state
at commit d5420a3. The application still runs Euler. NS-4's operation is
an evaluation of spatial rates on prescribed states.

## Flux, source and orientation

For \(U=(\rho,\rho u_x,\rho u_r,\rho E)\), Stokes stress is
\(\tau=2\mu[D-(\nabla\cdot u)I/3]\) and the Fourier heat flux is
\(q=-k\nabla T\). With the meridional unit normal \(n=(n_x,n_r)\),
\(t=\tau n\) has components

\[
t_x=\tau_{xx}n_x+\tau_{xr}n_r,\qquad
t_r=\tau_{xr}n_x+\tau_{rr}n_r .
\]

The normal projection of the two viscous flux columns is
\(F^v_n=(0,t_x,t_r,u_xt_x+u_rt_r-q\cdot n)\). Hence reversing the normal
reverses traction, mechanical power and outgoing heat. For
\(F^{\rm total}=F^c-F^v\), the actual Euler convention in this repository
is the integrated **rate**, source minus outward flux. The composed rate is

\[
V_K\dot{\bar U}_K
= R^E_K+ \sum_f\int_f F^v_{n_K}\,2\pi r\,ds
 - e_{m_r}\int_K \tau_{\theta\theta}\,2\pi\,dx\,dr.
\]

\(R^E_K\) already includes \(\int_K p\,2\pi\,dx\,dr\).
Only the radial momentum has a geometric viscous source.
Viscous dissipation contributes to the conversion of kinetic into
internal energy. The total energy balance contains the divergence of
stress work and heat. The face traction integrals and hoop source
have dimensions of force, the work and heat integrals have dimensions
of power, and the mass rate is exactly zero. Division by
\(V_K=\int_K 2\pi r\,dx\,dr\) is the caller's responsibility.

The axisymmetric momentum signs can be checked against the
non-swirling form in the NASA report below. The face correction
reuses NS-3, which treats the odd-even decoupling of averaged
gradients in the same context as VULCAN-CFD §3. These references use
their own discretizations.
[NASA/TM–2001-210716, §2.2](https://ntrs.nasa.gov/api/citations/20010067781/downloads/20010067781.pdf#page=31)
· [NASA VULCAN-CFD, §3](https://ntrs.nasa.gov/api/citations/20200002672/downloads/20200002672.pdf?attachment=true#page=9)
· [NS-1 formulation](AxisymmetricCompressibleNavierStokes.md)
· [NS-3 constitutive laws](AxisymmetricViscousConstitutiveLaws.md)

## Data paths and contracts

- The exact-sample path consumes states and derivatives in face and cell
  quadrature order. It isolates the laws, projection, integration and
  scatter. A pure conduction experiment supplies no hoop samples.
- The fitted path passes volume averages of primitives or
  \(\mathcal P(\bar U)\), the primitive state recovered from each conserved
  mean. These inputs differ for variable density and velocity. One WLS
  fit supplies the physical polynomials for each call. At each internal
  Gauss point, NS-3 interpolates the two reconstructed primitive traces
  using the prepared face weight. It corrects the difference of the
  supplied means along the chord in the affine or parity moment basis.
  The physical derivatives follow from differentiating that basis. The flux uses that single sample for both cells.
- Boundary fitting uses an analytical value row at the surface centroid
  in this study. The operator also takes a separate physical trace
  at each boundary Gauss point. It uses the owner's reconstructed
  derivative and the prescribed point velocity for mechanical work.
  Neither the slope-limited Euler traces nor their positivity contractions
  enter this path. Boundary-law-specific derivatives, including a
  prescribed heat flux, need a separate contract in NS-5.
- The two-point face rule stores weights summing to the revolved area.
  It is exact for stress work or heat-flux densities that are polynomial
  of degree at most two in the segment coordinate with linear radius.
  A surface centroid integrates affine flux densities exactly. The
  scientific reference here uses nine points on each segment to expose the
  error when the pointwise density is nonlinear.
- The hoop quadrature uses the existing meridional pressure rule.
  The rectangular tensor rule integrates up to degree three in
  each coordinate. The triangulated rule integrates to degree two
  on each triangle. Neither rule includes \(r\) in the source weight.
  Axis faces have zero revolved area and consume no samples. The
  parity basis provides the finite \(u_r/r\) limit for the cells that touch
  the axis.
- The operator borrows the mesh. Its workspace owns the prepared
  quadrature, WLS tables, residual and ledgers. A successful call exposes
  views valid until the next call. Wrong sample counts, unrepresentable
  rates and invalid physical data raise exceptions. The geometry and
  WLS preparation keep their existing degeneracy and rank checks.
  A failed viscous call invalidates those result views.
- A single integrated interior face flux updates owner and neighbour
  with opposite signs before rounding each updated cell rate. The
  separate ledgers record traction, stress work, outgoing heat and the
  signed hoop integral. Their global closure is floating-point accurate.
  Euler retains its own pressure and convective diagnostics.
- The composition evaluates the established Euler operator and adds
  the viscous rate into distinct caller storage. The existing application
  invokes Euler directly. An absent viscous operator and an operator
  with \(\mu=k=0\) both return the original Euler result by reference.
  The zero-transport object has no workspace, gradient fit, conversions,
  or additional face traversal. Gas, case dictionaries, convergence
  criteria and checkpoint formats retain their existing contracts.

[Assembly interface](../include/cfd/compressible/viscous/AxisymmetricViscousAssembly.hpp)
· [Assembly implementation](../src/compressible/viscous/AxisymmetricViscousAssembly.cpp)
· [NS-3 gradient construction](CompressiblePhysicalGradients.md)

## Independent analytical checks

The checked examples use \(\mu=0.25\) and \(k=0.5\) unless a
transport contribution is isolated. The annulus has radii 0.3 and
1.3, the tube has radii 0 and 1, and both are one unit long.
The QUAD integral checks use \(N=4,8,16\) cells per direction.

| Profile | Analytical reference and check |
| --- | --- |
| Rest and uniform axial translation | All viscous rates vanish for both prescribed samples and fitted primitives. |
| \(u_r=ar,\ u_x=0,\ a=0.7\) | \(\tau_{rr}=\tau_{\theta\theta}=2\mu a/3\), \(\tau_{xx}=-4\mu a/3\). On every cell the integrated radial flux equals \(2\pi A_K\tau_{rr}\), cancelling the hoop source. The energy rate per volume is \(4\mu a^2/3\), from stress work. |
| \(u_x=a+br^2,\ u_r=0\) | \(\tau_{xr}=2\mu br\), the axial rate per volume is \(4\mu b\), and the work rate is \(4\mu b(a+2br^2)\). The latter is compared to its independent volume average. |
| \(T=T_i+\Delta T\log(r/r_i)/\log(r_o/r_i)\) | The outer heat rate on an axial length \(L\) is \(-2\pi L k\Delta T/\log(r_o/r_i)\), with the opposite inner rate. The local energy divergence with exact gradients vanishes to rounding. |
| \(T=T_0+br^2\) | \(q_r=-2kbr\), the energy rate per volume is \(4kb\) in every cell, and the zero radial derivative at the axis is regular. |
| Alternating axial temperature | For the selected interior faces of a regular annulus, the signed quadratic heat contribution equals \(-\sum_f k A_f(\Delta T_f)^2/|\Delta x_f|\) within \(10^{-12}\) relative tolerance. This tests coupling of the pure interior mode. |
| Variable manufactured fields | The global axial rate equals boundary axial traction. The radial rate minus the hoop integral equals boundary radial traction. Total energy equals boundary work minus boundary heat. Tolerance \(10^{-13}\) in fixture units. |

The QUAD rates including the first ring satisfy the stated analytical
identities at a tolerance of \(3\times10^{-11}\) per unit volume.
The independent prescribed-sample balance probe measured a maximum
radial cancellation defect of \(3.33\times10^{-16}\) per unit volume
across both QUAD families. The tube first-ring maximum was
\(8.01\times10^{-18}\). Its manufactured balance separates Euler face
rates and the pressure source from traction, work, heat and hoop.
The integrated momentum and energy budget defects were below
\(7\times10^{-16}\) in the fixture units.
The separately evaluated annular logarithmic heat rate agrees within
\(10^{-13}\) in fixture units. The unit test also checks normal reversal,
pure stress with nonzero work, pure conduction, nonfinite gradient,
nonpositive temperature, wrong sample count and failure invalidation.
The energy check on the expansion and shear fields exercises mechanical
power separately from thermal conduction. The heat-rate reference
follows directly by integrating \((rT_r)'=0\).
[Lienhard and Lienhard, A Heat Transfer Textbook](https://ahtt.mit.edu/)
· [Independent tests](../tests/compressible/AxisymmetricViscousAssemblyTests.cpp)

## Frozen manufactured field

With \(s=r^2\), the profiles are

\[
\begin{aligned}
\rho &= 1 + x/5+s/7,\\
u_x &= 0.4+0.2x^2+0.3s+0.02s^2,\\
u_r &= r(0.1+0.2x+0.05x^2+0.1s+0.01s^2),\\
T &= 3+0.2x^2+0.4s+0.03s^2 .
\end{aligned}
\]

The ideal gas uses \(\gamma=1.5,\ R=1\). These fields have finite
Cartesian limits, positive density and temperature, and nonzero
axial and radial derivative terms. Freezing the profile corresponds
to a continuous manufactured forcing equal to the negative of the
exact spatial rate. No discrete cancellation is used. To construct
the reference, let \(v=(u_x,y\beta,z\beta)\) and \(s=y^2+z^2\), with
\(\beta=u_r/r\). Compute
\(\mu[\Delta v+\nabla(\nabla\cdot v)/3]\) for momentum and
\(v\cdot\nabla\cdot\tau+\tau:\nabla v+k\Delta T\) for total energy.
The archive independently checks the implemented derivatives
symbolically by differentiating the Cartesian tensor and total
energy flux directly. A nine-point tensor rule on the triangulated
reference cells supplies conservative and primitive volume averages,
independent integrated viscous/convective rates and a meridional
hoop integral. The coupled control uses existing transmissive Euler
closures off-axis. Its frozen defects include their boundary error.

The CSV reports volume-weighted L1 and L2 norms, with an unweighted
maximum, for the four volume-normalized cell rates, the hoop term,
and the radial face contribution. Faces use surface-weighted norms of
integrated flux divided by area. With constant \(k\), the face mean
normal temperature gradient error is the Fourier-flux density error
divided by \(k\). Regions separate physical wall cells, cells
touching the axis, corners with two boundary faces, and remaining
interior cells. Corner entries are separate from first-ring entries.

The QUAD families use \(N=8,16,32,64\). The selected energy RMS values
below compare exact samples, exact primitive means, and conservative
means decoded into representative primitives.

| Family and region | Exact, N=64 | Primitive, N=64 | Decoded, N=64 | Decoded order from N=32 to N=64 |
| --- | ---: | ---: | ---: | ---: |
| Annulus, whole mesh | 1.37e-11 | 0.143 | 0.151 | 0.51 |
| Annulus, interior | 1.37e-11 | 6.38e-5 | 9.91e-5 | 1.85 |
| Annulus, walls | 1.45e-11 | 0.566 | 0.599 | approximately 0 |
| Tube, whole mesh | 1.26e-11 | 0.0415 | 0.0461 | 0.52 |
| Tube, interior | 1.25e-11 | 2.80e-5 | 5.64e-5 | 1.96 |
| Tube, first ring away from corners | 1.11e-11 | 2.30e-5 | 4.07e-4 | 0.32 |
| Tube, walls | 1.33e-11 | 0.163 | 0.181 | approximately 0 |

With exact samples, the energy error decreases at order four for
these polynomial profiles. The radial exact-sample RMS decreases
at order four in the annulus and about 3.9 in the tube. It is
dominated by the hoop quadrature. With reconstructed data, the
interior normal heat-flux density approaches order two and the wall
heat flux approaches order one. Dividing the \(O(h)\) wall flux
density defect by the cell width explains the nonvanishing wall
rate error in these cases. Its shrinking support yields about
\(h^{1/2}\) in the whole-mesh weighted L2 norm. The log-conduction
control shows the same distinction between exact assembly and
the reconstructed boundary derivative. The deterioration of the
decoded tube first-ring result compared with true primitive
means is a distinct effect. The global rates alone would hide it.

At \(N=16\), TRI and tilted hybrid controls give decoded global
energy RMS 0.107 and 0.142, respectively. Their exact-sample RMS
is \(2.14\times10^{-6}\) and \(1.75\times10^{-6}\). These are
diagnostics at one resolution. The evidence leaves strongly
stretched, curved cells near the axis and general unstructured
mesh accuracy open. It establishes neither time stability nor
a converged Navier–Stokes solution.
[Verification profiles](../verification/compressible/support/ViscousAssemblyCases.hpp)
· [Frozen study](../verification/compressible/ViscousAssemblyStudy.cpp)

## Cost and workspace

A serial GCC Release comparison on regular QUAD tubes uses the same
field in every mode. Five rotating repeats use 25 evaluations per
mode and mesh. The table shows medians in microseconds per
assembly, using the same timed call for each mode.

| N | Direct Euler | Disabled composition | Stress only | Heat only | Stress and heat | Active workspace estimate |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 549 | 548 | 872 | 748 | 882 | 292,184 bytes |
| 48 | 4,893 | 4,885 | 7,788 | 6,618 | 7,849 | 2,583,384 bytes |

On the 48 grid, full viscous time was 2,943 μs, including about
205 μs for decoding, 84 μs for the fit, 1,866 μs for face sample
correction, constitutive laws, projection and scatter combined, and
785 μs for the source and cell initialization. Setup of the full
operator was 4,172 μs in this pass. Separate link-instrumented probes
measure about 62 ns per interior reconstructed/corrected sample,
33 ns per constitutive sample and 12 ns per projection, with different
probe inputs and loop structures. The standalone probes isolate
those calls but their times do not add to the assembly phase.
In that pass, geometry preparation alone took about 62 μs at
\(N=48\). An allocation count across 15 repeated assemblies
recorded zero requests in every mode, including the disabled path.
The linked interception covers standard and aligned C++ allocation and
the C allocation entry points used by the linked code. Preparation
of the WLS tables and quadrature has substantial one-time allocation
cost. The workspace estimate excludes temporary setup allocations,
allocator overhead, caller storage and the shared mesh.

A separate same-compiler link probe against the archived d5420a3
libraries gave identical direct Euler checksums and similar direct
Euler wall times on both sizes. The rotating current-versus-disabled
comparison showed no measurable overhead beyond its repeat spread.
Absolute timing varied between passes. These local measurements
address frozen assembly cost and allocation behavior.

## Validation and handoff to NS-5

Configure with GCC Release, the pinned tools, BUILD_TESTING and
BUILD_VERIFICATION. Reproduce the smallest paths with external guards.

~~~bash
ctest --test-dir "$build" --output-on-failure -R '^axisymmetric_viscous_assembly$'
timeout -k .3s 18s "$build/cfd_viscous_assembly_study" study > frozen.csv
timeout -k .3s 16s "$build/cfd_viscous_assembly_study" costs > costs.csv
~~~

The local evidence archive contains the full commands, budget
ledgers, figures, CSVs, CTest transcripts, SHA-256 manifests,
and a pre-change snapshot. The case application, frozen study and
tests were built with GCC 15.2.0. All 93 registered Release tests
passed, including the existing SIMPLE coverage.
The targeted Clang 23.1.7 ASan/UBSan tests cover assembly, gradients,
constitutive laws and Euler checkpoints. The frozen matrix also completed
under ASan/UBSan. These runs used the repository toolchain and
disabled LeakSanitizer. Repository-wide formatting, Python syntax,
stand-alone new headers with both compilers and the blocking
clang-tidy rules on four affected translation units passed.
Representative archived d5420a3 comparisons reproduce final
fields and checkpoints byte for byte for five fluxes,
ForwardEulerLocal, ScalarLUSGS and MeanVariance, plus two
cross-build restarts. On the non-restarted paths, residual and balance
histories also match. GitHub Actions has yet to validate NS-4.

**Decision A.** The frozen operator is qualified to start NS-5 on the
two regular tensor QUAD families tested. NS-5 needs explicit
mechanical and thermal wall trace/derivative contracts and should
recheck local consistency at walls and corners, including the first
ring with decoded conservative means. TRI and hybrid checks remain
diagnostic. The earlier limitation for platforms with reduced
long double exponent range still applies. Time integration,
diffusive stability and a production Navier–Stokes configuration
remain open.
