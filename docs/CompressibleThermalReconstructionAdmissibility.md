# Thermal reconstruction admissibility with constant molecular transport

## Decision and scope

**Decision A.** The reproduced failure is an admissibility check on an
unused temperature value in the constant-property conductive and viscous
assembly. The experiment changes the check at internal and insulated
faces. It leaves the temperature fit, face gradient, heat flux,
traction, work, circumferential source and explicit controller unchanged.
The historical `PositiveTrace` check remains the default. NS-8A.2 exposes
`ConstantTransport` as an explicit experimental option in
[`cfd_compressible_case`](CompressibleCaseConfiguration.md). The temperature
polynomial contraction (variant B) remains available in scientific pilots.

This decision addresses the initial thermal exception. The corrected
gradient is an independent source of error and can give a nonmonotone
diffusion matrix. The measurements below delimit where that distinction
was verified.

## Original evidence and implementation audit

In the [F4 monoblock preflight](CompressibleRpaLatestEulerNavierStokesComparison.md),
51 of 239,350 internal quadrature evaluations had nonpositive temperature.
At face 50777, adjacent decoded means were 300 K. The upstream hot
neighbors produced extrapolations of −45.06 and −35.18 K and a shared
temperature of −41.26 K. Both local WLS systems were full rank, with
even reciprocal condition estimates of 0.7071 and 0.9950. The failure
occurred before the first time step. A separate [9,435-cell multiblock
startup](../output/verification/navier-stokes-rpa-2.a5y17AQW/README.md)
had 35,992 admissible initial viscous samples and a reconstructed minimum
of 179.55 K with the unmodified formulation. These were different meshes
and initial configurations. Both archives were authenticated locally.

The [thermodynamic model](CompressibleThermodynamicsAndTransport.md)
requires `rho > 0` and `rhoE − |rho u|²/(2 rho) > 0`. It decodes
temperature as `e/cv`. Decoding the conservative volume averages yields
a primitive proxy. In general it differs from the volume average of the
analytical primitive temperature. The classification and accuracy of
that conversion remain the subject of NS-8B.

| Quantity | Origin and consumer | Admissibility and time dependence |
| --- | --- | --- |
| Cell temperature | EOS evaluated from the accepted or trial mean. The physical WLS fit uses these proxies. | Finite and strictly positive. Independent of convective trace limiting. |
| Interior face temperature | Blend of adjacent physical polynomials evaluated at the same quadrature point. | Finite. In the constant transport experiment its sign has no role in the internal constitutive calculation. |
| Face velocity | Belongs to the same physical sample or the selected boundary condition. The work term uses `u_f · (tau n)`. | Finite. At a stationary no-slip wall it is zero. |
| Velocity gradients and `u_r/r` | Reconstructed by the [physical fit](CompressiblePhysicalGradients.md) with the regular parity limit on axis meshes. They supply Stokes stress and the circumferential source. | Finite. The axis has zero revolved face area. The hoop source uses the velocity derivatives, independent of thermal trace positivity. |
| Corrected thermal gradient | A separate gradient computed from the cell coefficients and the temperature jump in moment coordinates. At a wall it uses the configured [thermal closure](CompressibleViscousBoundaryConditions.md). | Finite. Supplies Fourier heat and can be large despite positive face values. |
| Imposed or incoming temperature | Isothermal wall law or the characteristic Euler boundary state. Projected Dirichlet gradients use the difference from the owner extrapolation. Outflow and adiabatic faces return zero conductive flux. | The imposed or incoming state retains its strict checks. The projected derivative and the finite signed correction remain unchanged. |
| Transport and time-step scales | Constant dynamic viscosity and conductivity. The existing geometric row scale uses projected distances and density and heat capacity factors, with a convective restriction from Euler waves. | No temperature-dependent transport evaluation. The empirical diffusive estimate and transactional stage validation retain their original roles. |

In [AxisymmetricViscousAssembly.cpp](../src/compressible/viscous/AxisymmetricViscousAssembly.cpp)
the flux is assembled as traction and `u_f · (tau n) − q · n` with
`q = −k grad(T)`. Stokes stress uses the derivative tensor and constant
`mu`. Each internal face produces one rate for opposite scatter to its
two cells. The [constitutive laws](AxisymmetricViscousConstitutiveLaws.md)
take a gradient and transport coefficients for Fourier conduction. They
do not take the absolute internal face temperature. The final physical
boundary sample remains strictly checked whenever the closure supplies
a thermally active face. Adiabatic and zero-gradient outflow samples
bypass Fourier conduction. At a projected isothermal or incoming
boundary, the owner extrapolation remains part of the linear Dirichlet
correction. Its finiteness and the prescribed or characteristic state
checks are preserved. In particular this experiment adds no new wall
admissibility guarantee.

A model with `k(T)` or `mu(T)` would need an explicitly defined,
admissible evaluation state, and its own time restriction. This
experiment deals exclusively with `ConstantMolecularTransport`.

## Mathematical separation and independent reproduction

The even parity fit represents a thermal field by a cell proxy plus
slopes in `x` and `s = r²`, centered on the revolved first moment in
`x` and the revolved mean of `s`. A typical sampled value from cell
`P` is `T_P + a_P (x − x̄_P) + b_P (s − s̄_P)`. The signed
WLS functional is linear and reproduces the chosen polynomial space.
Its weights at an off-center sample are not necessarily convex.
Well-conditioned coefficients and positive cell means therefore do not
imply positive extrapolations.

In common moment coordinates the solver blends gradients to `g₀`
and corrects the component along a cell-center chord `d` to recover
the jump `δT`. The parity branch uses
`g = g₀ + d (δT − g₀ ⋅ d) / (d ⋅ d)` before applying the radial
chain rule. The affine branch uses the face normal divided by its
projection on `d`. Both leave an exact affine fit in their respective
coordinates unchanged. On the regular axis the radial derivative of an
even field is zero. The cell jump can remain nonzero where two centered
gradients of an alternating field are small. The viscous gradient is
therefore different from an average of uncorrected point derivatives.

The independent program in the archive builds a 12×4 unit tensor tube
with an axial jump from 3343.5658 to 300 K. The weighted mean of `r²` is
`(r₀² + r₁²)/2` and cell volume is
`π(r₁² − r₀²) Δx`. The script constructs the one-ring stencil
from structured indices, computes weighted coefficients with SVD, then
reproduces the projected interpolation and corrected gradient in the
face-specific coordinates. Its construction is independent of the C++
QR solver, the production mesh storage and the EOS. For the coupled
release test the two temperatures instead come from pressure-matched
conservative states with `p = 1000`.

| Independent comparison across all internal samples | Maximum absolute difference |
| --- | ---: |
| Adjacent temperature proxies | 0 K |
| WLS reciprocal condition estimate | 2.22e−16 |
| Cell extrapolations and shared face temperature | 3.64e−12 K |
| Gradient components and normal heat rate at `k = 1` | 2.18e−11 in corresponding units |

The reduction reproduces 11 nonpositive shared internal traces and
one additional insulated face trace. The minimum is −139.30 K. The
absolute value differs from F4 because the synthetic mesh and stencils
differ. For example, on the cold side the two cells across a radial
face can both have 300 K and both extrapolate −139.30 K. The analytic
and computed normal conductive flux there are zero. Across the actual
hot/cold interfaces, the heat flows from hot to cold. The weighted SVD
coefficients, centers, volumes, condition estimates and all quadrature
samples are saved with the raw results.

![Reduced-case undershoots and scalar diffusion spectrum](../output/verification/thermal-admissibility-ns8a.LJWGWHCz/thermal-qualification.png)

## Strategies and qualification criteria

| Strategy | Definition | Evidence required |
| --- | --- | --- |
| H | Historical requirement of positive temperature at every evaluated viscous face point. | Reference fluxes, failures, balances and timing retained. |
| A | Experimental `ViscousTemperatureContract::ConstantTransport`. The finite but unused internal or insulated temperature does not participate in positive-state validation. For thermally active boundaries the completed boundary state retains the positive-temperature contract. | Bit-identical arithmetic and trajectories when H accepts the same states. Conservative initial/stage validation remains. The reduced fixture must accept with unchanged corrected heat rates and correct heat direction. |
| B | Verification-only scalar contraction of the even temperature polynomial about its cell proxy. If a checked owner extrapolation is nonpositive, the local lower bound is the minimum strictly positive proxy in the cell and its face neighbors. Keep the largest common feasible slope factor for the violating points, with rounding toward zero. Recompute the face gradient from the altered polynomials. | Positive control samples, correct proxy polynomial mean, quantified changes in gradients and heat, smooth and skew comparisons. Upper bounds are outside this experimental rule. |
| C | Diffusive flux correction as a separate problem. A pure two-point formula has a consistency defect on generally nonorthogonal cells. | A new flux would need its own consistency, stability, wall and monotonicity evidence. It is not required to correct the demonstrated initial exception. |

The retained method must conserve internal fluxes, preserve active
boundary conditions, keep positive accepted cell states and avoid
altering smooth reference fluxes. The executable controls check the
signed heat balance to roundoff, check the constant, affine and regular
even reference errors below `2e−8` on the small fixtures, and compare
accepted state bits for all common H/A paths. The local and coupled
budget thresholds are relative to the flux or initial inventory
scales. The scalar matrix check studies energy contraction and
monotonicity separately. We do not use absence of a temperature
exception as a stability criterion.

For B the contraction has the form `pθ = T_P + θ(p − T_P)`.
For each nonpositive owner sample `T_q` the bound is
`θ ≤ (T_P − T_min) / (T_P − T_q)`. The cell uses the minimum
of these bounds. Already positive samples remain positive by convexity
along the segment to `T_P`.
The center is the volume mean of its assumed basis polynomial. Therefore
the contraction preserves the mean of that polynomial, equal to the
supplied proxy or primitive mean. The conservative field is unmodified
during the fit. Changing the fitted gradient changes the diffusive
energy rate. Conservation of the update still relies on using one
shared face rate with opposite signs.

| Temperature case | Minimum H [K] | Minimum B [K] | B cells changed | Maximum cell heat-rate difference |
| --- | ---: | ---: | ---: | ---: |
| Reduced axis-aligned jump | −139.30 | 300 | 4 / 48 | 2.73e−12 |
| Oblique QUAD, 5000 K / 5 K jump | −2893.37 | 5 | 8 / 64 | 1.30e4 |
| Oblique hybrid annulus, 5000 K / 5 K jump | −3875.13 | 5 | 10 | 2.13e4 |
| Alternating annulus hybrid | 0.111 | 0.111 | 0 | 0 |
| Smooth positive near-minimum on oblique QUAD at N=8 | −51.54 | 23.37 | 14 / 64 | 290.4 |
| Same smooth near-minimum at N=32 | 1.28 | 1.74 | 5 / 1024 | 10.94 |

The smooth near-minimum is `5 + 2e4 (x − 0.5)²`. At N=32
the shared face temperatures are already positive while some owner
samples trigger B. The last column therefore reflects a change in the
numerical flux even on input admitted by H. The axis-aligned heat rates
stay unchanged to roundoff because the jump correction recovers the
same normal gradient. B provides admissible sampled temperatures in
these controls. It adds no demonstrated flux robustness on the oblique
meshes where it changes the update. A meets the scope of the initial
contract defect with fewer changes.

## Precision, quadrature and boundaries

The smooth cases use independent high-order meridional quadrature with
measure `2πr dr dx` to form the input thermal means and energy-rate
references. Point metrics are revolved-area-weighted. Integrated face
flux errors are normalized by the corresponding revolved face area
before aggregation in weighted `L1`, `L2` and `L∞`. The residual
error is on the integrated energy rate divided by volume, with
physical volume weights. N=8, 16 and 32 span axis QUAD, skewed and
stretched QUAD, annular QUAD and TRI, and skewed hybrid axis tubes.
The positive affine, even radial polynomial and uniform checks cover
the chosen exactness subspaces.

| Smooth case and face region | Flux-density L2 at N=32 | Observed flux rates N=8→16, N=16→32 |
| --- | ---: | ---: |
| Tensor QUAD tube, internal | 0.01125 | 1.99, 2.01 |
| Deformed oblique QUAD tube, internal | 0.04306 | 1.40, 1.53 |
| Oblique hybrid tube, TRI/QUAD interface | 0.10606 | 0.99, 1.04 |
| Annulus QUAD with logarithmic conduction, internal | 0.000326 | 1.74, 1.87 |
| Annulus TRI with logarithmic conduction, internal | 0.001324 | 1.35, 1.42 |

![Face flux convergence on the tested mesh families](../output/verification/thermal-admissibility-ns8a.LJWGWHCz/thermal-convergence.png)

The complete tables separate trace, full gradient, normal gradient,
face rate, energy rate, corner and first-ring results. On the tensor
tube at N=32, the internal face integrated flux-density error is
0.01125, while evaluating the exact gradient on the same production
quadrature gives only 1.65e−6 of flux-density error. In the oblique
hybrid first ring, the corresponding errors are 0.1804 and 3.21e−5.
The spatial reconstruction dominates those quadrature differences.

The smooth fitted boundary comparison samples the owner polynomial
one-sided. Replacing that boundary flux by the analytical flux isolates
the interior truncation contribution without describing that exact
boundary as a production closure. The tensor tube energy-rate L2 on
boundary cells at N=32 falls from 30.49 with the one-sided polynomial to
0.223 with exact boundary fluxes. On the oblique hybrid the interior
energy-rate L2 changes little, with observed orders close to zero in
this family. A changes neither of these effects. Integrated face
convergence does not imply the same order of the local
volume-normalized truncation error across mixed connectivity.

The actual ProjectedOwner isothermal closure was also compared with
`T = 4 + ln(r / 1 m)` in a unit-length annulus, with adiabatic ends.
Its exact inner/outer integrated heat rates are `+2π` and `−2π` at
unit conductivity. At N=32 both H and A give +6.07408 and −6.33404,
with zero flux at the ends. At N=8/16/32 the inner absolute errors are
0.7442, 0.4016 and 0.2091 and the outer errors 0.2098, 0.1028 and
0.0509. The nonzero total wall heat on these grids is a discretization
error versus the equilibrium solution. The integrated ledger still
closes with the numerical heat. These measurements do not repair the
wall errors or establish near-axis accuracy on severely stretched
curved meshes. [Wall-gradient qualification](CompressibleWallGradientQualification.md)

## Scalar stability and short trajectories

For fixed density and heat capacity equal to one, with adiabatic
boundaries, we formed the temperature-rate matrix `L` by perturbing
one cell at a time around a positive constant. The interior heat
assembly is linear in this control. We verified `L 1 ≈ 0` and
`Vᵀ L ≈ 0`. For energy, the symmetric part of
`M = V^(1/2) L V^(−1/2)` was tested on the mean-free subspace.
The figures use that subspace, without the constant mode. The norms
are the largest singular values of `I + Δt M` and
`I + Δt M + (Δt M)²/2` at the production diffusive estimate for
CFL 0.35. This checks finite matrices and steps in the appropriate
volume-weighted norm, not a geometric coercivity theorem.

| Mesh | Cells | Negative off-diagonal entries | Smallest eigenvalue of `−sym(M)` on mean-free subspace | FE / SSP-RK2 norms at diffusive estimate |
| --- | ---: | ---: | ---: | ---: |
| Axis tensor QUAD | 25 | 0 | 9.55 | 0.98728 / 0.98736 |
| Oblique axis QUAD | 25 | 32 | 6.59 | 0.99400 / 0.99402 |
| Oblique hybrid annulus | 38 | 70 | 6.56 | 0.99837 / 0.99837 |

The alternating perturbation dissipates energy in all three matrices.
Forward Euler update matrices on the oblique families have negative
entries (minima −0.0143 and −0.00530 at the estimates). They lack a
discrete maximum principle even though the measured FE and RK
amplifications are below one on the mean-free subspace. The
temperature check in A cannot change this inherited property. On a
nonorthogonal pair, a two-point normal derivative would include an
unwanted tangential term `grad(T) ⋅ d_t / (d ⋅ n)`. This rules out
a generic substitution by two-point diffusion. The production rate
bound uses the largest momentum/thermal diffusivity scale and local
geometry, rather than the full WLS matrix. Since A leaves the rates
unchanged, the estimate itself needs no new coefficient. [Explicit
time integration](CompressibleNavierStokesExplicitTimeIntegration.md)

In the pressure-matched 48-cell tube, H stops at the initial
assembly. A reaches 0.0005 s in five steps with both Forward Euler
and SSP-RK2, without rejections. Accepted means remain positive,
with minimum density about 0.598, minimum pressure about 996.7 and
minimum temperature about 300 K. The absolute integrated mass and
energy closure errors are below 2e−15 in this closed fixture. The
underlying flux curves change in time as the thermal and convective
states evolve. At the final time the minimum raw interior trace has
become positive. That outcome is measured, not enforced by A.

On the mixed viscosity/conductivity isothermal tube, the logarithmic
annulus initialized with independently integrated equilibrium
conservative averages, and the mapped hybrid open duct, H and A
produce bit-identical final fields at the same times. The tube runs
35 accepted SSP-RK2 steps, the annulus 12 Forward Euler steps and the open duct 11
SSP-RK2 steps, without rejections. The annulus density drifts by
about 0.011 in absolute units, so a shared bit result does not imply
an exact representation of the continuum equilibrium. The maximum
absolute energy closure among these three cases is 6e−15. Pilot B
was retained at the frozen qualification level. It already changes
the heat rate on the oblique jumps and smooth near-minimum, without
evidence of a compensating stability or accuracy benefit.

## Cost and integration boundary

The profile uses seven batches of 24 calls on one mapped hybrid grid,
reuses workspaces and alternates the order of H/A assembly profiles.
Each phase is timed separately. The stages that isolate kernels use
prebuilt inputs, so their times do not add up to the end-to-end assembly.

| Kernel or operation | Median ms | Range ms |
| --- | ---: | ---: |
| Prepare weighted stencils | 0.781 | 0.778–0.786 |
| Evaluate WLS coefficients | 0.0149 | 0.0143–0.0154 |
| Internal point sampling with corrected face gradient | 0.179 | 0.178–0.181 |
| Stokes stress on precomputed samples | 0.0790 | 0.0786–0.0806 |
| Fourier flux projected on the normal | 0.0199 | 0.0198–0.0200 |
| Complete viscous assembly H | 0.557 | 0.555–0.562 |
| Complete viscous assembly A | 0.556 | 0.554–0.558 |

The transport properties are immutable inputs to these operations.
There is no constitutive property evaluation as a function of sample
temperature on this path. No new work arrays, stencil coefficients,
recurrent allocations or alternate flux loops were added to A. The
reported transport workspace is unchanged on each paired trajectory
(72,912 bytes on the reduced tube). The assembly timing ranges overlap.
Coupled per-step samples and all profile timings are archived.
Across seven paired coupled runs, the isothermal tube's per-step
medians were 0.1456 ms for H and 0.1451 ms for A, with ranges
0.1450–0.2012 and 0.1447–0.2025 ms. On the open hybrid example the
medians were 0.1779 and 0.1767 ms. The two ranges also overlap.

The NS-8A.2 integration repeated seven paired measurements. On the
864-cell probe, both policies used 899,536 bytes of transport workspace
and recorded zero allocations in the first assembly and in 24 accepted
SSP-RK2 steps. The viscous-only assembly medians were both 0.532 ms.
The [local integration archive](../output/verification/thermal-policy-ns8a2.EP77PkqP/README.md)
records timing ranges, preparation costs, allocation counts and the
scope of the instrumentation. The comparison measures any policy cost
within assembly and the full step.

A is selected explicitly through `NavierStokesSetup::temperature_contract`
or `temperatureEvaluation ConstantTransport;` in the `viscous` block in
`system/fvSchemes`. The positional constructor and default setup retain
`PositiveTrace`. The option requires positive viscosity, positive
conductivity, or both, with the existing constant molecular transport
law, Rusanov/Constant convection and Forward Euler or SSP-RK2. The
existing geometry and boundary restrictions apply. The test matrix
includes an axis tube, an isothermal annulus and a projected-owner hybrid
open duct. The annulus and curved duct exercises in the library extend
beyond the axis-touching rectangle exposed through the application.

The sign check is relaxed for finite temperature samples on internal
faces and thermally insulated boundaries, including open points
classified as insulated by the existing closure. Isothermal and incoming
thermal states retain the positive-temperature contract. Thermodynamic
decoding, cell and trial-state admissibility, wall and incoming data
validation, finite-sample checks and the diffusive step estimate still
apply. The axis has zero revolved face area. The policy leaves the
temperature, corrected physical gradient and Fourier flux intact and
adds no recurrent workspace.

Removing the demonstrated refusal can change which stages an integrator
accepts. `PositiveTrace` therefore retains NS v1, and
`ConstantTransport` writes NS v2 with an explicit thermal policy.
Exact Restart matches the policy. InitializeFrom can change it and
checks the transferred field with the receiving operator at time zero.
An A field can still be inadmissible under H. See the
[checkpoint contract](CompressibleNavierStokesContinuationCheckpoint.md).

Monotonicity on oblique meshes, positivity of the full Navier–Stokes
method, improved wall accuracy and temperature-dependent transport and
thermophysics remain outside this qualification.

## References and reproduction

White, Baurle and Nishikawa distinguish the cell-average WLS fit from the
viscous face-gradient construction and compare chord, face-normal and
damped augmentations. Their wider gas and turbulence model uses
additional primitive values. This study uses their distinction and
gradient comparisons, with axisymmetric moment coordinates and constant
transport specific to this code.
[NASA VULCAN-CFD technical report](https://ntrs.nasa.gov/citations/20200002672)
· [Viscous face-gradient section](https://ntrs.nasa.gov/api/citations/20200002672/downloads/20200002672.pdf#page=9)

Droniou reviews conservativity, coercivity and minimum–maximum principles
as distinct properties, and describes the geometric applicability of
consistent two-point diffusion. We used these distinctions to select
matrix and face tests. They do not prove any property of the solver's
corrected WLS flux on a general grid.
[Droniou, finite-volume diffusion review](https://arxiv.org/abs/1407.1567)

Lipnikov, Shashkov, Svyatskiy and Vassilevski construct a nonlinear
conservative method for stationary elliptic diffusion that satisfies
its monotonicity conditions on specified grids. Its flux construction
and positivity argument are different from bounding sample values or
contracting the present WLS polynomial.
[Lipnikov et al., monotone finite volumes](https://doi.org/10.1016/j.jcp.2007.08.008)

Build the verification driver with `BUILD_VERIFICATION=ON` and use the
standard pinned Release configuration. The following modes reproduce
the scalar, smooth and coupled comparisons, and the CTest also invokes
the independent executable controls for the new contract.

```bash
source tools/quality-versions.sh
"$cmake_dir/bin/cmake" --build "$build" --target cfd_thermal_reconstruction_study
"$cmake_dir/bin/ctest" --test-dir "$build" --output-on-failure -R '^axisymmetric_thermal_reconstruction$'
for study in jumps smooth matrix walls time profile; do
    "$build/cfd_thermal_reconstruction_study" "$study"
done
```

The local [qualification archive](../output/verification/thermal-admissibility-ns8a.LJWGWHCz/README.md)
contains raw CSVs, the independent weighted SVD and spectral script,
the figures, timing dispersion, validation commands and preservation
proofs. These studies used synthetic local geometry and the existing
reference archives. The F4 and multiblock cases were not rerun.
