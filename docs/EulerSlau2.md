# Experimental Euler SLAU2

SLAU2 is a local inviscid interior flux for the existing cell-centered
axisymmetric Euler discretization. The reference baseline is `f7b6f2b`.
SLAU2 is opt-in in the transient scientific pilots. The file-based case
catalogue and existing continuation identities are unchanged.

## Formulation

The mass flow split is the one introduced for SLAU in 2011. The pressure
term uses the 2013 correction in Eq. (3.5) and (A.2). The arithmetic sound
speed in Eq. (2.3h) is the default selected in §3.4 for the remainder of
the 2013 paper. Its manuscript appendix also lists an AUSM+ critical-speed
construction in Eq. (A.3e). This implementation uses only the §3.4
arithmetic choice with the mass split (A.3a–d). The comparison with SU2
v8.3.0 confirmed the arithmetic speed and mass and pressure formulas.
SU2 also supports a separately configured dissipation factor. This
implementation uses the published unscaled formula.
[Shima and Kitamura, 2011](https://doi.org/10.2514/1.J050905) ·
[2011 paper with Appendix A](https://electronicsandbooks.com/edt/manual/Magazine/A/AIAA%20Journal%20US/2011/8/Parameter-Free%20Simple%20Low-Dissipation%20AUSM-Family%20Scheme%20for%20All%20Speeds.pdf#page=13) ·
[Kitamura and Shima, 2013](https://www.sciencedirect.com/science/article/pii/S0021999113001769) ·
[2013 authors’ manuscript](https://researchmap.jp/read0149739/published_papers/4866806/attachment_file.pdf#page=1) ·
[SU2 v8.3.0 comparison](https://github.com/su2code/SU2/blob/v8.3.0/SU2_CFD/src/numerics/flow/convection/ausm_slau.cpp#L649-L723)

For an oriented unit normal `n = (nx, nr)`, let $u_{n,i}=\mathbf u_i\cdot n$
and $H_i=(E_{v,i}+p_i)/\rho_i$. The mass flow per unit area is

$$
a=\tfrac12(a_L+a_R),\quad M_i=u_{n,i}/a,\quad
V=\sqrt{(|\mathbf u_L|^2+|\mathbf u_R|^2)/2},\quad
\chi=(1-\min(1,V/a))^2.
$$

$$
g=\min(1,\max(0,-M_L))\min(1,\max(0,M_R)),\qquad
\bar v=\frac{\rho_L|u_{n,L}|+\rho_R|u_{n,R}|}{\rho_L+\rho_R},\quad
v_i=(1-g)\bar v+g|u_{n,i}|.
$$

$$
\dot m=\tfrac12\left[\rho_L(u_{n,L}+v_L)+\rho_R(u_{n,R}-v_R)
-\frac{\chi}{a}(p_R-p_L)\right].
$$

For $t=\operatorname{clamp}(M,-1,1)$, write
$P^+(M)=(2-t)(1+t)^2/4$ and $P^-(M)=P^+(-M)$.
These are the cubic subsonic branches and the constant supersonic
branches of Eq. (2.3f) for $\alpha=0$. Define
$b_L=P^+(M_L)$ and $b_R=P^-(M_R)$. The numerical pressure is

$$
p_f=\frac{p_L+p_R}{2}+\frac{b_L-b_R}{2}(p_L-p_R)
+V a\frac{\rho_L+\rho_R}{2}(b_L+b_R-1).
$$

The last multiplier of $(b_L+b_R-1)$ replaces
$(1-\chi)(p_L+p_R)/2$ in SLAU. SLAU and SLAU2 share the density-weighted
normal transport, expansion switch and pressure-difference mass flux.
AUSM+ instead transports with an interface Mach split and a
critical-sound-speed construction. AUSM+-up has separate low-Mach
pressure and velocity diffusion terms and reference-Mach scaling.
AUSM+-up2 pairs the 2013 pressure flux with the AUSM+-up mass split.
Later dissipation sensors and shock corrections are separate methods.
[2013 authors’ manuscript, §2–4 and Appendix](https://researchmap.jp/read0149739/published_papers/4866806/attachment_file.pdf#page=1)

With $\boldsymbol\Psi_i=(1,u_{x,i},u_{r,i},H_i)$ the flux is
$\max(\dot m,0)\boldsymbol\Psi_L+\min(\dot m,0)\boldsymbol\Psi_R+
p_f(0,n_x,n_r,0)$. Mass has units kg/(m² s), momentum flux Pa and
energy flux W/m². The same normal and state ordering as the other
interior kernels apply.

### Limits and finite precision

Equal states give physical Euler flux. Swapping the states and reversing
the normal changes the sign of the mass flux and the transported flux,
leaves the numerical pressure invariant and reverses the pressure vector.
The dot products and full velocity norms give rotation covariance.
Both pressure branches and the mass and pressure fluxes are continuous
across the sonic switches. The cubic pressure function has zero derivative
at the endpoints, as does $\chi$ where the RMS Mach number reaches one.
The clipped expansion factors are continuous and can have derivative
changes.

A stationary isobaric contact with zero normal speed has zero mass and
energy flux and pressure-only momentum flux, including a tangential
velocity jump. With both velocities outward and $M_L\le-1$, $M_R\ge1$,
$g=1$ and $\chi=0$, so $\dot m=0$. The signed $p_f$ can be negative.
It represents a pressure contribution to a flux and has no gas-state
interpretation. With both normal Mach numbers supersonic in the same
direction, $p_f$ and the transported state are upstream. The mass rate
still uses the density-weighted speed. The full physical upstream flux
then additionally requires equal normal velocities. A single supersonic
trace is insufficient for this limit.

The kernel evaluates the shared EOS once per trace and uses widened
arithmetic. For coflow it obtains the transport mass directly from the
signed density-weighted mean. For opposite signs, the equivalent
transport term is

$$
\rho_L\max(u_{n,L},0)+\rho_R\min(u_{n,R},0)
 +(1-g)\frac{\rho_L\rho_R}{\rho_L+\rho_R}
 (|u_{n,R}|-|u_{n,L}|).
$$

This retains the small mass near the fully outgoing sonic state as a
product of differences. A regression with $a=1$, $\rho_L=\rho_R=1$,
$u_{n,L}=-1+\delta$, $u_{n,R}=1-2\delta$, $\delta=2^{-32}$,
and equal pressures gives
$\dot m=-\delta^2(3-2\delta)/2$. The direct difference of separate
normal transport terms failed the relative check. The implementation
also factors the difference of the centered pressure cubics to retain
the small pressure correction at low Mach. The pressure interpolation
uses complementary cubic weights to avoid forming a tiny sonic weight
by subtracting two nearly equal numbers.

Valid inputs still require positive thermodynamic density and pressure
as enforced by the EOS. Invalid normals and EOS failures retain their
existing types. Nonrepresentable interfacial Mach arithmetic or
nonrepresentable final flux components and speed raise
`EulerSlau2ModelError`. This includes a nonzero component underflowing
to zero under the existing conversion contract. Optional diagnostics
are written on success. The implementation adds no thermodynamic
floor, pressure clipping or rescue flux.

The step estimate is $\lambda=\max(|u_{n,L}|+a_L,|u_{n,R}|+a_R)$.
It covers the characteristic speeds of the two input states. It is
independent of the acoustic average in SLAU2 and uses the existing
acoustic CFL normalization with revolved face weights. This bound
does not establish fully discrete nonlinear stability, positivity,
or a convective time step at low Mach. The existing stage acceptance
and reduced-step retry remain relevant even with admissible traces.

## Integration and verification contracts

- `EulerSlau2Flux.cpp` uses the common `EulerFlux` result, EOS and
  normal helpers. Optional `EulerSlau2Interface` values provide local
  comparison data. `select_euler_flux()` binds the plain function
  pointer once at setup. The selected kernel performs no allocation
  in successful local evaluations.
- The existing spatial operator integrates the result with opposite
  signs across shared faces, including the same reconstructed point
  sampling and radial pressure source. Axis, wall, transmissive and
  characteristic closures retain their existing implementations.
  The spatial operator adds point or face context to representation
  failures and the transient solver can reject and retry a trial
  assembly. The pre-existing kernels use their established paths.
- The C++ steady entry point rejects SLAU2 for this transient
  qualification. The file continuation adapter rejects an SLAU2
  discretization before publishing or matching a checkpoint. Prior
  v1 and v2 identities keep their numeric values. No new method
  name is accepted by the user dictionary registry.
- `EulerFluxTests.cpp` adds SLAU2 to existing checks for consistency,
  reversal, rotation, immutable inputs, invalid normals and states,
  and the acoustic bound. It also checks contacts, tangential jumps,
  pressure-driven mass flow, sonic expansion, coflow, the signed
  numerical pressure and explicit rejection of arithmetic overflow.
  The spatial tests cover uniform fields and shared flux/source balances
  across QUAD, TRI and hybrid meshes, with and without the axis.
  An imposed source creates an admissible first RK stage whose SLAU2
  energy flux overflows. The trial is rejected transactionally and
  recovers at a smaller step. The checkpoint test verifies that
  refusal preserves the previous file.
- The optional CMake drivers are `cfd_euler_all_mach_flux_probe`
  and `cfd_axisymmetric_euler_all_mach`. The latter runs through the
  same traced spatial operator. The Decimal test and the frozen MMS
  smoke check are also registered under CTest when verification
  targets are enabled. The existing transient pilots accept
  `--flux slau2` independently of the limiter and positivity settings.
  No new library, spatial assembly or boundary implementation is needed.

## Independent comparison and local low-Mach limit

`verify_euler_slau2.py` evaluates the published expressions in
70-digit Decimal arithmetic using the same represented conservative
inputs. Its enthalpy flux is evaluated by the two original split
mass contributions. It compares the interfacial sound speed, the
two normal Mach numbers, the full-velocity RMS, $\chi$, $g$, the pressure
splits, the mass and pressure terms, the returned flux and the CFL
estimate. Per-quantity tolerances scale by the trace densities,
pressures and velocities, and by the corresponding acoustic and
enthalpy scales. The near-sonic C++ regression separately constrains
relative accuracy for the small outgoing mass.

The local four-flux comparison uses $a_0=1$, $\rho_0=1$,
$L_0=1$, $U_0=M$, and $p_0=1/\gamma$. The smooth and compressive
families have $O(M^2)$ density and pressure perturbations.
The entropy family has an $O(1)$ density jump with both velocities
$O(M)$ and $O(M^2)$ pressure differences. The shear family is
isobaric with zero normal velocity. The central flux is
$[F(U_L)+F(U_R)]/2$, using each physical conservative trace.
The comparison reports all four flux differences, and the directly
identified SLAU2 pressure correction against mean pressure.
The other methods have no unique SLAU2-style pressure splitting.

For the well-prepared density families the $\chi\Delta p/a$ mass
term is $O(M^2)$. The two speed-blending contributions are $O(M^3)$
because $\bar v=O(M)$, $\Delta\rho=O(M^2)$ and $g=O(M^2)$.
The SLAU2 pressure correction is $O(M^2)$ because
$Va\bar\rho=O(M)$ and $b_L+b_R-1=O(M)$. The pressure bias proportional
to the pressure difference is $O(M^3)$. Momentum advection varies
by $O(M^2)$ and the energy difference contains a thermal transport
term $H_0\delta\dot m$, with $H_0=1/(\gamma-1)$. After subtracting
it, the energy defect is at most $O(M^3)$ for these families.
An $O(1)$ density jump can give $O(M)$ convective mass diffusion.
These estimates concern pairs of traces at fixed thermodynamic
scales. The difference to the central flux is a flux difference,
without assigning it an entropy production.

## Frozen axisymmetric benchmarks

Both cases use a unit-length, unit-radius tube and constant
nondimensional reference density. Here $s=r^2$ and $M=U_0$.

- **Axial shear.** $u_x=M(1+s)/2$, $u_r=0$ and $p=p_0$. Mass
  divergence is zero, the convective derivative is zero through
  independence from $x$, and the radial pressure-flux divergence
  equals the geometric pressure source. Transmissive axial ends
  exactly extrapolate the analytical $x$-independent field. The
  outer wall is slip and the axis has its regular closure.
- **Manufactured flow.** $\Psi= M A(x) r^2(1-s)^2$ with
  $A=8x^2(1-x)^2$,
  $u_x=2M A(1-s)(1-3s)$,
  $u_r=-M A' r(1-s)^2$ and $p=p_0+M^2 x(1-x)(1+s)$.
  The velocity derives from
  $(r u_x,r u_r)=(\partial_r\Psi,-\partial_x\Psi)$ so the
  axisymmetric divergence vanishes. The explicit polynomials
  remain finite at $r=0$. Radial momentum is odd and the other
  conservative components are even. Normal velocities vanish on
  the two axial ends and outer radius, which use slip walls.
  The density and pressure stay strictly positive.

The stationary source per physical volume is
$(0, \mathbf u\cdot\nabla u_x+\partial_xp,
\mathbf u\cdot\nabla u_r+\partial_rp,
\mathbf u\cdot\nabla(E_v+p))$, using the exact derivatives at
unit density. The last component expands into kinetic transport
and $\gamma/(\gamma-1)\,\mathbf u\cdot\nabla p$.
The solver's geometric source remains separate. Reference
quadrature integrates the conservative means and source in
$2\pi r\,dx\,dr$, the geometric pressure in $2\pi\,dx\,dr$,
and analytical face fluxes in $2\pi r\,ds$. The analytical face
integrals independently check the source via the balance of each
cell. They do not enter the forcing definition. Input states are
volume means, including the mean kinetic energy. Diagnostic
$p(\bar U)-\overline p$ includes the subcell velocity variance
multiplied by $(\gamma-1)/2$. Comparison with that variance
isolates the rounding in the projection and EOS.

The pilot compares Constant and unlimited AxisParity on matched
QUAD grids. It separates errors in interior face contributions,
boundary face contributions and the geometric pressure term.
Only their signed sum equals the local residual up to rounding.
The first radial row is reported separately. Volume-weighted
$L_1$, $L_2$ and $L_\infty$ use scales $\rho_0 U_0/L_0$ for
mass and $\rho_0U_0^2/L_0$ for momentum. Total energy uses
$H_0\rho_0 U_0/L_0$. The dynamic energy residual
$R_E-H_0 R_\rho$ uses $\rho_0 U_0^3/L_0$.
This last quantity reveals the transport of dynamic energy while
keeping the amplified rounding visible. The frozen results by
themselves establish neither global convergence order nor
long-time pressure accuracy.

## Results

### Local flux and the low-Mach limit

All 47 pairs matched the independent reference in all 15 quantities.
The largest scaled error was $1.74\,10^{-16}$ in the acoustic bound.
The 47 pairs include the near-sonic cancellation regression, strong
compression and expansion, low absolute density and pressure,
large ratios, changes in tangential velocity and both signs of the
sonic transition. A separate unit test challenges finite-input
overflow and verifies that the optional output is unchanged on failure.

For the smooth family at $M=10^{-4}$, the normalized normal momentum
difference $(F_n-F_{n,\mathrm{central}})/(\rho_0 U_0^2)$ is 0.343
for SLAU2 and about $2.50\,10^3$ for the other three fluxes. For
the compressive family it is 0.307 for SLAU2 and roughly
$6.00\,10^3$ for the comparators. With $M$ reduced from $10^{-3}$
to $10^{-4}$, the SLAU2 value stays comparable, whereas the three
other values grow about tenfold for these pairs. The SLAU2
pressure-only defect in the smooth family is 0.268 in the same
units. The tangential HLLC and SLAU2 differences stay bounded in
the smooth and compressive families. Rusanov and HLLE show
$1/M$ growth in those tangential metrics. The SLAU2 mass defect
divided by $\rho_0U_0$ decreases from $2.50\,10^{-4}$ to
$2.50\,10^{-5}$ on the smooth family.

With the entropy jump, the SLAU2 and HLLC normalized mass
differences tend to 0.12. The reference enthalpy $H_0$ does not
remove enthalpy transport caused by an $O(1)$ density jump.
Consequently the entropy-family dynamic-energy metric diverges
even for these two fluxes. The shear case has zero SLAU2 and HLLC
tangential diffusion at the selected point pairs. At $M=10^{-4}$
the pressure difference in this case is already at an absolute
rounding scale, amplified by the dynamic normalization. The
raw per-case results include the total-energy flux and its
thermal and dynamic scalings.

### Frozen residual and boundary limitation

Twelve ensembles use $M=0.1,0.01,0.001$ on $8^2$ and $16^2$
QUAD grids, with both spatial modes and all four fluxes in each
ensemble. The independently integrated source and analytical face
fluxes close in every cell to within $1.1\,10^{-19}$ in integrated
units. The measured pressure projection differs from the
analytical variance expression by less than $10^{-16}$ in pressure
units. The smooth reference thus separates conversion rounding
from the actual difference between a pressure of a conservative
mean and a pressure mean.

On the $16^2$ shear grid at $M=0.001$, the axial momentum residual
$L_2$ with Constant is about 168 for Rusanov and HLLE and
$2.12\,10^{-8}$ for HLLC and SLAU2, in dynamic units.
AxisParity reduces the axial velocity jump through its basis,
and the axial residual of Rusanov and HLLE becomes comparable to
roundoff at this setting. For SLAU2 the AxisParity result is
$1.24\,10^{-6}$. The conservative mean and reconstructed energy
can introduce pressure variation even though exact $p$ is constant.
Neither a clean shear contact nor its frozen residual establishes
pressure accuracy for a varying flow.

Normalized whole-domain $L_2$ residuals for manufactured flow at
$M=0.001$, $16^2$:

| Flux | Constant axial | Constant radial | AxisParity axial | AxisParity radial | AxisParity dynamic energy |
|---|---:|---:|---:|---:|---:|
| Rusanov | 418.7 | 466.4 | 73.67 | 75.49 | 29.33 |
| HLLC | 136.6 | 120.5 | 53.38 | 46.00 | 2.658 |
| HLLE | 418.6 | 466.4 | 73.67 | 75.49 | 29.33 |
| SLAU2 | 38.89 | 29.36 | 62.96 | 58.66 | 0.02765 |

For SLAU2 with AxisParity, the interior contributions alone
have axial and radial $L_2$ of 0.01590 and 0.01030.
The two boundary contributions are 62.97 and 58.66, and the
radial geometric-source term is $1.79\,10^{-4}$.
At fixed $16^2$ resolution the total axial norm is
0.626, 6.29 and 62.96 as Mach decreases through the three values.
The slip-wall Riemann pressure expands as
$p_\mathrm{wall}-p=\rho a u_n+O(u_n^2)$ on both branches.
A trace normal-velocity error proportional to $M$ therefore
produces a normalized wall error proportional to $1/M$.
The geometry term and the projection rounding are far smaller
in this diagnostic. On the first axis row the SLAU2 AxisParity
radial norm is 0.00309, while the axial end contributions can
still affect that row. The $8^2$ to $16^2$ sensitivity reduces the
SLAU2 AxisParity total axial norm from 120.2 to 63.0 at the
lowest Mach. These are frozen defects. No spatial convergence
order or uniform all-Mach accuracy at the present boundaries
follows from these comparisons.

### Short transient comparisons

The archived independent Clawpack Riemann solver is verified by
its Git blob ID and reused through the existing reducer. Exact
states are integrated on the revolved cells by splitting at the
wave positions. Velocity and pressure use the primitives of the
exact conservative means. The tables record errors for all four
conservative variables, axial velocity and pressure, as well as
radial velocity, extrema, wave widths and conservative balances.
[Riemann book](https://www.clawpack.org/riemann_book/html/Euler.html) ·
[Projection and diagnostics](EulerDiscontinuityQualification.md)

The four fluxes use the same $40\times2$ QUAD, initial conditions,
boundaries, CFL 0.2, time caps and final times. Mode B is Constant
with SSP-RK2. Mode D is AxisParity with Nishikawa R3, Vertex
bounds, conservative contraction and SSP-RK2. There were 200
steps on the four ordinary cases and 108 steps on the pressure
ratio case for the accepted SLAU2 trajectories. All comparators use the same settings for each mode. Two extra matched $96\times2$ Sod and contact
sentinels resolve wave markers that are too close on the smaller
grid. In all, 54/56 executions completed. The two failures are
strict HLLC in the double rarefaction, with a nonpositive model
star pressure in the initial spatial assembly. All 14 SLAU2
executions completed without a time-step rejection.

Volume-normalized density $L_1$, $40\times2$, mode D:

| Fixture | Rusanov | HLLC | HLLE | SLAU2 |
|---|---:|---:|---:|---:|
| Sod | 0.009351 | 0.010050 | 0.009065 | 0.008436 |
| Moving contact | 0.018560 | 0.010861 | 0.017320 | 0.010851 |
| Double rarefaction | 0.015771 | Rejected | 0.016347 | 0.017931 |
| Lax | 0.037445 | 0.031203 | 0.034031 | 0.029452 |
| Pressure ratio $10^5$ | 0.107998 | 0.102541 | 0.103577 | 0.094495 |

In mode B, SLAU2 and HLLC reproduce the same contact density error
0.01609. SLAU2 reduces the double-rarefaction B density error to
0.05839 versus 0.06866 and 0.06354 for Rusanov and HLLE. In D the
ranking reverses, and SLAU2 needs 416 cell corrections, counting
repeated activations across stages, touching 832 face traces and
zero source traces. Its minimum contraction is 0.596. The lowest
SLAU2 mean density and pressure in that D run are 0.03770 and
0.03465. The D pressure-ratio run uses two corrections with
minimum coefficient 0.9989, and its minimum mean pressure is
0.009999 to the shown precision. On Sod, Lax and contact, no SLAU2
contraction activates on the $40\times2$ grid. The maximum final
balance defect for the five fixture pairs is $2.71\,10^{-13}$
in native integral units. The final radial velocities on the
$40\times2$ SLAU2 Sod runs peak at $3.68\,10^{-17}$, below the
historical $2\,10^{-12}$ criterion. These results concern aligned
tube meshes and the stated time intervals.
[Historical Sod criterion](EulerConservativePositivity.md)

At $96\times2$ in D, the 10–90% Sod pressure shock spans 1.77
cells with SLAU2, versus 1.85, 1.88 and 1.88 cells with Rusanov,
HLLC and HLLE. The SLAU2 normalized undershoot and overshoot
around the sampled shock are 2.54% and 0.81% of the exact jump.
The D isolated contact density transition spans 2.47 cells with
SLAU2 and HLLC, 3.67 for Rusanov and 3.47 for HLLE. The SLAU2
contact overshoot is 0.42% of the exact jump. Mode B does not
resolve both 10–90% Sod shock markers in the isolated sampling
window. Its 25–75% SLAU2 shock core is 2.39 cells. Unavailable
widths stay marked as such in the tables. These measurements do
not establish multidimensional shock stability, long-time low-Mach
accuracy or a positivity guarantee.

### Local and trajectory costs

The existing allocation probe was adapted in the experiment
directory to run seven rotated measurements of 16,000 calls
per sample with the pinned Release recipe. It intercepted zero
ordinary allocations in 672,000 successful SLAU2 calls. Median
nanoseconds per call on logical CPU 4:

| Local fixture | Rusanov | HLLC | HLLE | SLAU2 | Two EOS evaluations |
|---|---:|---:|---:|---:|---:|
| Mach near $10^{-3}$ | 172 | 243 | 236 | 190 | 99 |
| Subsonic pressure jump | 174 | 229 | 227 | 192 | 100 |
| Supersonic coflow | 171 | 155 | 158 | 190 | 98 |
| Compression reference | 173 | 248 | 236 | 192 | 100 |
| Asymmetric expansion | 172 | Rejected | 229 | 193 | 99 |

Kernel timings include EOS evaluations, input checks and output
conversion. The isolated two-EOS column includes the shared
thermodynamic admissibility checks and uses the same states.
Subtracting the medians does not isolate a rigorous arithmetic
cost. The separate end-to-end $40\times2$ SLAU2 D Sod control
recorded 73.7 ms in the solver loop, with 69.1 ms in assembly.
The assembly included 20.5 ms in R3, 4.82 ms in the contraction
checks and 6.82 ms in boundary evaluation. Time update and
acceptance accounted for 4.60 ms. These measurements characterize
local costs and instrumented solve stages on this workstation,
with no general performance ranking.

## Reproduction and limits

Use the repository-pinned tools and a new build directory. Enable
`BUILD_TESTING` and `BUILD_VERIFICATION`. The two new CTest cases
are `euler_slau2_reference` and `axisymmetric_euler_all_mach_frozen`.

```bash
source tools/quality-versions.sh
quality_python_paths
build=output/verification/slau2-reproduction-build
"$cmake_dir/bin/cmake" -S . -B "$build" -G Ninja \
  -DCMAKE_MAKE_PROGRAM="$ninja_dir/ninja" \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=g++ \
  -DPython3_EXECUTABLE="$cad_dir/python" \
  -DBUILD_TESTING=ON -DBUILD_VERIFICATION=ON -DBUILD_RPA_PARAMETRIC_TESTS=OFF
"$cmake_dir/bin/cmake" --build "$build" --parallel 8
"$cmake_dir/bin/ctest" --test-dir "$build" --output-on-failure \
  -R '^(euler_flux|euler_slau2_reference|axisymmetric_euler_all_mach_frozen|axisymmetric_euler_spatial)$'
"$cad_dir/python" -B verification/compressible/verify_euler_slau2.py \
  "$build/cfd_euler_all_mach_flux_probe" --output "$build/local"
"$build/cfd_axisymmetric_euler_all_mach" shear .001 16
"$build/cfd_axisymmetric_euler_all_mach" mms .001 16
"$build/cfd_axisymmetric_euler_discontinuities" sod D 40 2 quad 1 \
  --flux slau2 --snapshots matched
```

The [local evidence report](../output/verification/euler-slau2.5rk1BLU4/README.md)
identifies the raw data, commands, complete comparisons, pinned
build and quality results, monotonic budgets and archive checks.
The evidence directory is local and ignored by Git.


GCC 15.2.0 Release built all targets and passed 74 CTest cases.
The registered `rpa_nozzle_integration` was excluded. Clang 23.1.7
ASan/UBSan passed eight targeted cases and two isolated SLAU2
transients. Clang-tidy 23.1.7 passed all 18 selected C++ units,
and the exhaustive format and Python syntax checks passed.
The full sanitizer suites, the extended RPA integration and hosted
GitHub Actions remain outside this qualification.

| Scope | Wall s | CPU user s | CPU system s |
|---|---:|---:|---:|
| Guarded tests and executable experiments | 51.902 | 47.658 | 3.982 |
| Guarded clang-tidy | 50.269 | 121.100 | 2.204 |
| Build configuration | 3.490 | 2.530 | 0.790 |
| Compilation and link | 73.230 | 458.610 | 33.320 |

Both guarded budgets were 120 seconds. The tests and experiments
ran in series. The executable ledger includes the deliberately
failing near-sonic regression before the cancellation correction.
The protected SHA-256 inventories match for 70,979 entries.
Three paired historical-flux controls match all numerical rows,
while the SIMPLE tests and archived evidence remain applicable
to the unchanged incompressible implementation.
The repository's historical validation and experiment records
are preserved.

The kernel and its arithmetic conventions are qualified for the
exercised local and transient controls. Global all-Mach behavior
with the existing walls remains open. Multidimensional shocks and
long physical-time low-Mach evolutions were outside this first
qualification. So were the steady methods and their performance
with a frozen Rusanov implicit operator. This flux keeps the
acoustic time scale and has no separate low-Mach preconditioner.

**Decision A.** Continue the transient and low-Mach qualification
with particular attention to boundary compatibility and its effect
on pressure precision. The architecture accommodated SLAU2 in the
local-flux family plus the existing option binding, trial error
handling and verification entry points.
