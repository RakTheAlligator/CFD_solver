# First exploratory laminar Navier–Stokes RPA trajectory

**Decision A.** The 2,240-cell historical mapped QUAD case reached
32 accepted SSP-RK2 steps at $t=5.66367\times10^{-7}$ s. Both the
Navier–Stokes run and the paired Euler control used the same accepted
time grid and recorded zero rejections. Six pairs of VTU snapshots
and both PVD series were opened through ParaView's Python interface.
The result characterizes the immediate transient from an archived
Euler field. Its duration and resolution leave stationarity, physical
model validity and wall-layer accuracy open.

Evidence, figures and the complete case are in the local excluded
archive `output/verification/navier-stokes-rpa-first.mKv9W5iv/`.
The maintained calculation path is the one qualified in NS-6B.
The mesh audit and experimental pilot are archived with the results.
[NS-6B preflight and preparation](CompressibleNavierStokesRpaReadiness.md) ·
[Viscous boundary contracts](CompressibleNavierStokesOpenBoundaries.md)

## Data provenance and decisions

A denotes an original entry in a source calculation or an archived
configuration; B denotes a derived quantity; C denotes an exploratory
model choice; D denotes information still missing for physical
validation. Original RPA, CEA and Fluent records are calculation
artifacts, with their own model assumptions.

| Quantity | Value or selection | Classification |
| --- | --- | --- |
| Hot-gas EOS | $\gamma=1.177$ and $R=414.2$ J/(kg·K) from RPA table 2 at the inlet, extended as one calorically perfect gas throughout the domain | A at the source station; C for the extension |
| Calorific properties | $c_v=2340.113$ and $c_p=2754.313$ J/(kg·K), from the constant-$\gamma$ EOS | B |
| Static inlet | 1.1700 MPa absolute, 3343.5658 K, Mach 0.1508, RPA table 2 | A |
| Characteristic inlet | $p_0=1.18574725$ MPa, $T_0=3350.29488$ K, axial direction. The static consistency value is 0.8448233 kg/m³; it is not prescribed independently. | B and historical direction |
| Exterior state | 1,000 Pa absolute, 300 K, zero prescribed velocity. The archived 2,240-cell run summary and 1,256 matching cells in its initial VTU identify this case. The archived final field has a different exterior distribution and supplies the actual seed. | A for the archived case; C for use of the equivalent hot-gas EOS outside |
| Transport | $\mu=1.0637\times10^{-4}$ Pa·s and $k=0.3888$ W/(m·K). RPA table 2 supplies inlet viscosity in units of $10^{-4}$ kg/(m·s) and frozen conductivity in SI. | A/B at the inlet; C for the domain-wide constants |
| Solid walls | Stationary NoSlip with zero normal heat flux on all three solid groups. The archived ANSYS Optimum report specifies stationary No Slip and Heat Flux in its wall zone; the matching settings and final case contain zero prescribed heat flux. | A for the archived law; C for transferring the physical wall law to the three CFD_solver solid groups |
| Physical quantities still missing | Valid transport over the actual hot/exterior range, actual wall thermal response, and an independent physical reference | D |

The local CEA input requests transport. Its chamber, throat and exit
provide a cross-check, with viscosities of $1.0866$, $1.0541$ and
$0.65166$ in millipoise, or the same values multiplied by $10^{-4}$
in Pa·s. The frozen conductivities are 0.40687, 0.38883 and
0.19760 W/(m·K) after multiplying the printed mW/(cm·K) by 0.1.
CEA equilibrium conductivity includes a reaction contribution and
is much larger at its first two stations. The selected RPA frozen
conductivity pertains to the matching nozzle inlet and fits the
non-reacting exploratory model. RPA's tabulated frozen Prandtl number
is 0.6525 with its frozen $c_p=2385.2$ J/(kg·K). Using its direct
$\mu,k$ and CFD_solver's $c_p$ yields $Pr=0.75354$. Forcing the
RPA Prandtl number with the solver $c_p$ would change the selected
conductivity. Either formula has units
$(\mathrm{kg}/(\mathrm{m\,s}))(\mathrm{J}/(\mathrm{kg\,K})) =
\mathrm{W}/(\mathrm{m\,K})$ for $\mu c_p$.
[NASA CEA reference, RP-1311 Part II](https://ntrs.nasa.gov/citations/19960044559) ·
[Ansys Fluent wall heat flux contract](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/flu_ug/flu_ug_bcs_sec_bound_cond.html)

The archive's `summary.txt` establishes that the specific
2,240-cell Euler seed was calculated at 1,000 Pa. This corrects the
ambient attribution for that artifact in the NS-6B readiness note.
The separately documented $10^{-4}$ Pa near-space case remains useful
as historical context. Using the selected constant viscosity in
$\lambda=\mu\sqrt{\pi R T/2}/p$ gives an ambient estimate of
$4.70\times10^{-5}$ m at 1,000 Pa and about 470 m at $10^{-4}$ Pa.
On the seed, a finite-difference screen computes
$\lambda_i |\phi_j-\phi_i|/(d_{ij}|\phi_i|)$ for density, pressure
and temperature, plus the velocity difference normalized by local
sound speed. The scalar maxima are 0.00365, 0.00304 and 0.00429, and
the normalized velocity maximum is 0.02085. All are below the
screening value 0.05 on the stored grid. This supports a first
continuum calculation at 1,000 Pa with this seed. The screen uses
mesh-resolved differences and an equivalent-gas estimate. It does
not resolve molecular effects or guarantee continuum or laminar
validity inside layers or strong gradients.
[NASA discussion of gradient-length Knudsen screening](https://ntrs.nasa.gov/api/citations/20020027086/downloads/20020027086.pdf#page=9)

## Mesh, boundaries and initialization

The stored coordinates, oriented connectivity, VTK offsets and
cell types are identical token for token between the first and last
Euler snapshots and a mesh-only run of the original DXF and dictionary.
This matches 3,366 points, 2,240 QUAD, 4,675 faces and one connected
fluid component. Transferring the patch IDs uses the exact edge
identity and owner cell. All 390 boundary edges match once. The
calculation uses the authenticated stored geometry and original cell
order. It keeps all validated SI volumes, orientations and revolved
areas. The geometry fingerprint is
`76cc6475e6250d31536a3700d8829d80371bf2bd832702f03b2431cb8b44b906`.
The NS-6B minimum positive projected center-to-center and boundary
distances are 0.814 and 0.356 mm. The independent physical gradient
fits reproduce compatible parity polynomials on these cells.
[NS-6B geometry and stability evidence](CompressibleNavierStokesRpaGeometryQualification.md)

| ID | Boundary | Faces | Area [m²] | Convective, viscous and thermal laws |
| ---: | --- | ---: | ---: | --- |
| 0 | inlet | 8 | 0.0025664 | Axial entrance, Euler TotalConditionsInlet, viscous trace velocity and temperature |
| 1 | axis | 167 | 0 | Regular axis parity, zero revolved face area |
| 2 | inner_wall | 123 | 0.281409 | Inner solid wall, Euler SlipWall, stationary NoSlip and adiabatic |
| 3 | outer_wall | 44 | 0.293475 | Outer solid wall, same closures |
| 4 | nozzle_lip | 1 | 0.0025921 | Solid lip, same closures |
| 5 | farfield_upstream | 11 | 6.41290 | Upstream plane, Euler Farfield, incoming or outgoing NS-6B closure |
| 6 | farfield_radial | 20 | 31.5021 | Outer radial boundary, same Farfield contracts |
| 7 | farfield_downstream | 16 | 6.41600 | Downstream plane, same Farfield contracts |

The seed directly imports $\rho,\rho u_x,\rho u_r,\rho E$ from
`steady_iteration_35383.vtu` with its exact cell IDs. All conservative
means were admissible. Pressure and temperature evaluated from them
agree with the archived values to $4.45\times10^{-16}$ in relative
error. The old run stopped at its wall-time limit; no stationarity
claim is needed to use its field. The initial states of both new
runs are identical. Each starts at time zero with fresh ledgers and
a recomputed residual. A finite wall-layer transient is expected
when replacing Euler SlipWall by viscous NoSlip.

## Frozen preflight and time limits

Rusanov, constant convective reconstruction, no slope limiter,
physical axis-parity gradients, projected viscous wall/open
gradients, SSP-RK2 and global physical time were selected explicitly.
CFL 0.2 is the existing Euler options default and lies below the
value used in the NS-6B short duct controls. The new pilot retained
stage admissibility checks and transactional rejections. It imposed
caps of 12 attempts per step, 12 cumulative rejections, 32 accepted
steps and $10^{-4}$ s of physical time.

The separate frozen Euler and viscous operators give the same
combined cell residuals as the time engine, component by component
and bit for bit. The preflight tests thermodynamic finiteness,
WLS preparation, projected distances, actual characteristic
trace directions, the geometric terms and the full-revolution ledger.
It sums the actual face and source magnitudes to set its rounding
tolerance. The initial closed ledger gives absolute defects of
$2.08\times10^{-16}$ kg/s, $5.84\times10^{-13}$ N,
$1.26\times10^{-11}$ N and $1.95\times10^{-9}$ W. Large radial
pressure fluxes cancel the integrated 86,708 N pressure source;
the hoop source is about −0.810 N. The estimated limits agree
with an independent reconstruction of the cell rate maxima.

| Initial limit | Step [ns] | Controlling cell |
| --- | ---: | ---: |
| Convective | 27.538 | 647 |
| Diffusive | 93.624 | 655 |
| Combined, with controller margin | 18.629 | 655 |

The global minimum density used in the diffusive estimate is at
cell 1290. Cells 647 and 655 are in the throat region. The accepted
SSP-RK2 step starts at 17.698 ns with the existing additional
stage-control margin. The earliest four steps were inspected first.
The snapshots from the four-step control match the corresponding
snapshots of the bounded 32-step run byte for byte.

## Paired results and limits of interpretation

Both time grids terminate at 0.566367 µs without rejection. The
minimum accepted density, pressure and temperature are
0.000967462 kg/m³, 518.865 Pa and 428.254 K. The trace Mach
at the inlet remained near −0.15754 in the outward normal
convention. The upstream Farfield was inward, the radial Farfield
sampled both signs, and the downstream Farfield was outward.
The radial switching is covered by the NS-6B Farfield contract.

The maximum per-step defects in mass, axial momentum, radial
momentum and total energy are $1.24\times10^{-17}$ kg,
$3.19\times10^{-16}$ kg·m/s, $5.32\times10^{-17}$ kg·m/s and
$2.34\times10^{-11}$ J. The corresponding cumulative defects are
$1.33\times10^{-17}$ kg, $3.39\times10^{-16}$ kg·m/s,
$-4.05\times10^{-17}$ kg·m/s and $-1.69\times10^{-11}$ J.
Stationary adiabatic faces give exactly zero wall work and
normal heat flux at the saved times. The initial outward open
heat flux integrates to 22.75 kW, almost all through the
upstream and radial Farfield patches during this time window.
This is the response of the selected trace-based thermal closure
to the archived field and reservoir. It dominates the net
initial energy rate and is a boundary-sensitivity issue for any
longer run. It is not a measured motor heat loss.

| Final NS − Euler cell difference | Volume-weighted RMS | Maximum absolute |
| --- | ---: | ---: |
| Density [kg/m³] | $1.79\times10^{-9}$ | $1.17\times10^{-5}$ |
| Pressure [Pa] | 0.0624 | 85.16 |
| Temperature [K] | 0.0233 | 3.300 |
| Speed [m/s] | 0.0180 | 2.719 |
| Mach | $4.52\times10^{-5}$ | 0.00685 |

These changes combine molecular momentum and heat transport,
the change in wall closure and the opened diffusive boundary
terms. The common integration times, reconstruction, flux and
seed avoid attribution to different time grids. The comparison
still includes the numerical dissipation of both Rusanov runs
and the startup response. No quantitative wall stress or heat
transfer prediction follows from a single coarse grid.

The NS solver construction took about 3.7 ms and the frozen
operator comparison about 6.4 ms. Reported transport workspace
was 3,593,984 bytes, including both open-trace buffers. The median
NS advance took 6.82 ms per accepted step, with 0.219 s for all 32
and 0.103 s for the paired Euler advances. These timers exclude
VTU/PVD writing and plotting. The guarded paired run with its
exports took 0.565 s in the measured run. These figures do not
predict time to stationarity.

## ParaView and reproducibility

Open `paired-32/ns.pvd` and `paired-32/euler.pvd` in the local
archive. Each collection points to states at steps 0, 1, 4, 8, 16
and 32. The exported scalar arrays include density, pressure,
temperature, axial/radial velocity, speed, Mach, specific internal
and total energy, all four volume-normalized residuals, transport
coefficients, and cell-center stress and heat flux diagnostics.
Cell-center stresses are diagnostic reconstructions, distinct from
Gauss-point boundary tractions. Boundary CSVs supply integrated
convective mass, momentum and enthalpy, viscous traction and work,
outward heat and the convective trace normal Mach. The pressure
and hoop arrays store integrated cell source forces. Figures use
common scales for the model pairs, an explicitly signed difference
scale, and cell-mean axial/radial samples without interpolation.
The close-up illustrates a startup response near solid walls;
it does not certify resolution of a wall layer.

The archive README records exact guarded commands, case
provenance, software identity, conservation diagnostics and logs.
The annotated Release and Clang ASan/UBSan four-step controls
passed, and the 32-step run reproduced the earlier four-step
frames. The pinned format, Python and blocking clang-tidy checks
passed. The NS-5/6/6B manifests, CTest evidence and the Euler
bitwise evidence were authenticated and reused. There is no
change to the maintained solver, so the complete historical
CTest suite was not repeated.

For a longer study, test the sensitivity to the open thermal
closure and obtain a physical transport and wall model covering
the intended state range. Independent resolution and physical
validation are prerequisites for quantitative use.
