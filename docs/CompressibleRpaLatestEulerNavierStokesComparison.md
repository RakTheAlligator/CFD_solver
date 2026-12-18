# RPA startup on the latest validated mesh

**Decision D.** Euler started from the prescribed two-zone physical
state on the 63,903-cell hybrid mesh and produced directly viewable
outputs. Navier–Stokes independently constructed an identical state
and stopped before its first step. Its unlimited physical gradient
reconstruction produced 51 nonpositive temperatures at internal
viscous quadrature points. The existing safeguard rejected the
initial residual, as intended. Euler results and a separate
Navier–Stokes initial-state diagnostic are available. There is no
transient Euler–Navier–Stokes field comparison after $t=0$.

The local excluded archive is
`output/verification/rpa-latest-euler-navier-stokes.92n3sEF0/`.
It contains the case inputs, raw diagnostics, exact commands,
paired Euler results, the rejected face samples and the evidence
manifest. Geometry and physical outputs were kept local.

## Geometry identity and physical startup

The selected mesh is the F4 variant in the archived
`euler-scalar-axisparity.D3AOClis/f4-preflight`. Its validation
covers five mapped QUAD blocks and the TRI transition, the connected
fluid component, positive axisymmetric volumes and three exact
sections. The archived dictionary specifies 0.004 m base size,
36 engine radial layers, eight band layers, wall-vertex preservation
and the enlarged exterior with graded farfield. Its source DXF
matches the authenticated file from the maintained RPA case.
A mesh-only reconstruction produced identical VTK point tokens,
oriented connectivity, offsets and cell types. All 2,609
boundary edges were matched exactly by node pair and owner,
with the original IDs. The archive's mesh fingerprint is
`789c6b07cbe6c9e0d243be82217eead5a772e8f00c2cb1a3faf80bcc101e6b98`.
[Documented F4 generation parameters](AxisymmetricEulerRpaF4.md)

| Artifact | QUAD | TRI | Role in this campaign |
| --- | ---: | ---: | --- |
| Local Simple layout used in NS-RPA-1 | 2,240 | 0 | Earlier reference |
| Maintained preview | 6,114 | 1,536 | Earlier hybrid geometry artifact |
| Local ambient variant archive | 7,608 | 1,827 | Provenance for the 1,000 Pa operating variant |
| Active F4 layout | 50,250 | 13,653 | Latest documented and reproducibly validated mesh |

The F4 validation recorded a minimum shape metric of 0.199,
maximum meridional non-orthogonality of 39.10°, and a maximum
adjacent size ratio of 4.60. The boundary groups are inlet 0
(36 faces), axis 1 (940), inner wall 2 (514), outer wall 3 (777),
nozzle lip 4 (1), and Farfield upstream 5 (60), radial 6 (195)
and downstream 7 (86).

The exact F4 run used $10^{-4}$ Pa externally. At that pressure,
with the equivalent gas and the selected constant viscosity, a
kinetic viscosity-based estimate gives a mean free path of about
470 m, larger than the domain. The campaign proceeded with the
documented 1,000 Pa optimum-expansion variant after the user replied
to continue following that proposed change. This is a new
physical scenario on the **same F4 mesh**. The previously documented
300 K exterior hypothesis and zero exterior velocity give
$\rho=0.008047642$ kg/m³. The same mean-free-path estimate is
$4.70\times10^{-5}$ m. These scales support an exploratory
continuous ambient at 1,000 Pa. They do not qualify the near-wall
flow or the mathematical initial jump between hot and cold states.
[NASA discussion of local gradient-length Knudsen diagnostics](https://ntrs.nasa.gov/api/citations/20020027086/downloads/20020027086.pdf#page=9)

Every run starts with zero time and counters. The established
`RpaRegionLayout` and `initialize_rpa` independently generate
18,504 Engine cells from the uniform hot inlet state and 45,399
external cells at rest. The hot state uses 1.1700 MPa absolute,
3343.5658 K, Mach 0.1508, and an axial direction. The equivalent
calorically perfect gas uses $\gamma=1.177$ and
$R=414.2$ J/(kg·K). Derived characteristic inlet quantities
are 1.18574725 MPa total and 3350.29488 K total. This uses the
startup originally programmed for F4 and the explicitly selected
ambient variant. The independently written conservative startup
files for the selected Euler run, witness and NS are byte-identical.
The archived VTK file is read for geometry identity only; no
developed field or checkpoint supplies an initial conservative value.

The NS attempt uses the prior source-backed RPA inlet viscosity
$\mu=1.0637\times10^{-4}$ Pa·s and frozen conductivity
$k=0.3888$ W/(m·K). These one-station data are extended as
constants throughout the domain. The stationary NoSlip solid walls
use the documented zero-flux thermal wall law from the archived
Optimum Fluent case. The Euler counterpart uses impermeable SlipWall.
In both models the three ambient patches are Farfield. The same
equivalent gas is used in the nozzle and exterior. These choices
define a non-reacting laminar-equations experiment; they do not
establish actual laminarity, transport properties away from the
reference station or wall heat-transfer accuracy.
[Initial data and transport provenance](CompressibleNavierStokesRpaFirstApplication.md) ·
[NASA CEA distinction between frozen and equilibrium transport](https://ntrs.nasa.gov/api/citations/20240009728/downloads/TFAWS_2024_CEA.pdf#page=6)

## Euler selection and trajectories

The screens use SSP-RK2, global physical time, CFL 0.2 and a common
80 ns endpoint. There are three candidates. The established Rusanov
baseline and HLLE are representative robust controls. A third
candidate combines HLLE, AxisParity, Nishikawa R3 with Vertex bounds,
and conservative positivity contraction. Its limiter reference uses
the nozzle length, inlet density and sound speed. Face and WLS
bounds were outside the small screen. The AxisParity candidate
tests reconstruction compatible with cylindrical parity; the
screen leaves ordinary Linear unranked. HLLC, SLAU2 and AUSM+-up have
advantages in contact transport or low Mach cases and documented
sensitivities in strong expansion. The hot-to-ambient startup
favors candidates previously qualified for large jumps. The screen
does not rank those three excluded fluxes on this mesh. BoundaryAware
and Venkatakrishnan remain outside their demonstrated range here.
ForwardEuler would vary the temporal accuracy axis; the screening
keeps the qualified SSP-RK2 method for all candidates.
[Five-flux comparison and applicability](EulerNumericalFluxComparison.md) ·
[Mapped-mesh stability qualification](CompressibleNavierStokesRpaGeometryQualification.md)

The local error proxy uses 15 axis-adjacent cells near the initially
planar Engine–Plume interface. A separate exact one-dimensional
Riemann solution is integrated over the actual volumes of revolution.
The quadrature splits at the polygon vertices and at the analytical
waves. The pressures and velocities at the two ends of the Riemann
problem come from the physical initialization. The measure is the
sum of volume-weighted relative component-scaled $L_1$ errors in
density, axial momentum and energy. The short acoustic distance and
the separation from the wall justify this local reference as a
screening observable. It leaves the entire nozzle and later time
without a reference solution.

| Candidate | Accepted / rejected | Contractions | Combined local indicator | Time advancing to 80 ns |
| --- | ---: | ---: | ---: | ---: |
| Rusanov, Constant | 15 / 0 | 0 | 0.002760 | 1.024 s |
| HLLE, Constant | 15 / 0 | 0 | 0.001772 | 1.215 s |
| HLLE, AxisParity, R3 Vertex, Contraction | 15 / 0 | 0 | 0.001801 | 4.309 s |

The parity row lowers the axial-momentum component relative to
constant HLLE but increases density and energy errors at this
observation. Constant HLLE reduces the summed local indicator by
35.8% relative to constant Rusanov for about 19% more time in
the screen. It is the selected Euler configuration for this run.

The final Euler begins afresh and exports at 0, 0.1, 0.3, 0.6
and 0.9 µs. It reaches 205 steps and 0.90594 µs before hitting
the planned cap of 100 accumulated rejections as the sometimes
increasing SSP-RK2 second-stage wave sum exceeded the step
proposal. The already accepted state and ledger were retained.
The rejected trial at the stop accounts for the difference between
99 in the last accepted row and 100 at exit. At 0.9 µs, the Rusanov
witness and HLLE each have 203 accepted steps and 97 rejected
attempts. They share identical export times; their individual
accepted time grids can differ. The minimum accepted pressure
remained 1,000 Pa, and the minimum accepted density in final HLLE was
approximately 0.00804444 kg/m³. The spectral restriction and EOS
admissibility checks remained active.

At 0.9 µs the final paired Euler fields give the following
volume-weighted RMS / maximum absolute difference. The
differences localize to the first plume columns. They show the
sensitivity to the numerical flux, with a possible smaller
contribution from the different SSP stage times.

| Quantity | RMS | Maximum |
| --- | ---: | ---: |
| Density [kg/m³] | $7.51\times10^{-6}$ | 0.0332 |
| Pressure [Pa] | 11.67 | 55,837 |
| Temperature [K] | 0.0637 | 369.9 |
| Speed [m/s] | 0.114 | 606.2 |
| Mach | $1.17\times10^{-4}$ | 0.603 |

Maximum absolute step ledger defects in main HLLE for mass,
axial momentum, radial momentum and energy were respectively
$6.68\times10^{-15}$ kg, $4.01\times10^{-16}$ kg·m/s,
$2.18\times10^{-18}$ kg·m/s and $7.32\times10^{-9}$ J.
Cumulative energy closure was $1.09\times10^{-9}$ J.
The Euler histories contain the residuals and step limits; these
short trajectories are transient calculations.

## Navier–Stokes preflight and localization

Active `AxisymmetricNavierStokesSolver` only exposes Rusanov.
The attempted viscous configuration keeps Rusanov Constant,
physical axis-parity WLS, projected owner boundary gradients,
SSP-RK2 and the transactional safeguards. Convective orders and
limiting policies do not change the independent WLS temperature
reconstruction. The fitted geometry is full-rank; the smallest
even/odd reciprocal condition over the mesh is 0.3051. The
geometry-only conductance audit and initial Euler waves give
formal convective, diffusive and combined estimates of
5.569, 28.398 and 3.986 ns. Controlling cell IDs are respectively
10223, 63544 and 10223. They are diagnostic scales, since the
coupled initial residual failed.

An independent probe evaluates the same physical polynomials,
correction and closures at all viscous face quadrature points
from the actual seed. It finds 51 distinct interior faces with
one nonpositive sample each, out of 239,350 checked internal
points. All are in PLUME immediately after the Engine exit:
$x\in[0.65243,0.65304]$ m. The 754 open and 2,584 solid
boundary samples satisfy this temperature test. On face 50777,
point 0, cells 24720 and 24721 have means of 300 K. Their
WLS stencils contain hot upstream Engine neighbors 18468 and
18469 respectively. The two polynomial samples are −45.06 K
and −35.18 K; the shared face interpolation is −41.26 K.
The even reciprocal conditions in those two cells are 0.7071
and 0.9950. The issue is consequently an undershoot of the
unlimited fit next to the initial temperature jump, independent
of a smaller time step, boundary reversals and ill-conditioning
at that face. The same mechanism was reproduced under ASan/UBSan
in a small tensor QUAD two-temperature fixture.

The boundary-only probe evaluates the same selected diffusion
laws without claiming an assembled interior operator. The
initial inlet owner and characteristic trace both give
3343.5658 K at Mach −0.1508 in the outward normal convention.
The exterior owners and traces both give 300 K at zero normal
Mach. The signed integrated open thermal flux is about
$-7.6\times10^{-13}$ W (roundoff at the inlet) and exactly
zero on the exterior patches. Initial convective inlet enthalpy
flux is $-3.85$ MW in the outward convention. No 22.75 kW
open thermal transient is seen in this initial configuration.
The previous NS-RPA-1 started from a developed Euler field,
and its open thermal layer examined a different startup.
This run ends before any evolution of its thermal contribution
or accepted NS conservation ledger can be measured.

The next development needed for this initialization is a bounded
physical temperature reconstruction or another demonstrably
admissible viscous face treatment, qualified on independent
hot–cold jumps and the smooth NS-3 to NS-6B controls. It should
retain shared conservative face rates, respect axis parity and
the wall/open contracts, and verify any associated step limit.
This method requires a separate numerical qualification.

## Performance, formats and validation

The main Euler and Rusanov witness spend respectively 19.78 s
and 16.77 s of advancement up to the common 0.9 µs. At that
time the stage ledger implies 504 solver assemblies per model:
one initial, two per accepted SSP-RK2 step, and one second-stage
assembly per rejection. Frozen output observations assemble
separately. For the complete main run the measured Euler assembly
time is 17.49 s out of 20.01 s of advancement and 2.06 s of
observations/export. The witness measures 14.18 s out of 16.77 s
and 1.70 s for observations/export. Peak process RSS is around
117 MiB. In the instrumented witness, 97 wrapped allocation calls
are recorded in 203 steps, at most one call per step. They coincide
with the 97 rejected attempts, and 106 accepted steps without
a rejection recorded zero wrapper hits. There is no meaningful
NS cost per accepted step. Its full-mesh diagnostic completed
within about 0.77 s in GCC Release.

The two Euler PVDs contain density, pressure, temperature, Mach,
velocity, energy and volume-normalized residuals. The
Navier–Stokes PVD contains **the independently initialized field
at $t=0$ only** and marks cells adjacent to failed quadrature
points. A separate VTP gives locations and rejected temperatures
of the 51 points; it is a reconstruction diagnostic, not a
thermodynamic cell field. Raw near-wall profiles, signed Euler
differences on common scales and step, residual and ledger plots
are saved under `figures/`. ParaView opened the two Euler
series, their final VTUs, and the blocked NS initial state and
point locations successfully.

The local archive records all run, test and build statuses.
GCC Release ran the screens, both Euler trajectories and the NS
diagnostic. Both full-mesh ASan/UBSan attempts reached their short
execution guards and are reported as interrupted. The isolated
ASan/UBSan reproduction and the existing targeted time,
viscous-wall and open-boundary suites passed. Pinned blocking
clang-tidy, format and Python syntax passed. No maintained C++
module or numerical default was changed. The previous
verification evidence and historical archives were preserved.
