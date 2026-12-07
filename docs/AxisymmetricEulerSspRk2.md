# SSP-RK2 for transient axisymmetric Euler

The transient solver exposes two independent options,
`AxisymmetricEulerOptions::time_integrator` and
`AxisymmetricEulerOptions::spatial_mode`. Their defaults remain
`ForwardEuler` and `Constant`. Select `SspRk2` and
`Linear` for the two-point Gauss reconstructed experiment.
Constant/SSP-RK2 and linear/forward Euler also use the same
solver. The stationary pseudo-time solver retains its existing scheme.

## Step, admissibility and conservation

Let \(R_C(U)\) denote the integrated spatial residual, including
the outward face fluxes with negative sign, the planar radial
pressure source \(2\pi\int_C p\,dA\), and the additional
conservative integrated source. With \(L_C(U)=R_C(U)/V_C\),
the two stages are

\[
U^{(1)}=U^n+\Delta t L(U^n),\qquad
U^{n+1}=\tfrac12 U^n+\tfrac12\bigl(U^{(1)}+\Delta t L(U^{(1)})\bigr).
\]

Both spatial evaluations use the complete operator. Linear-mode
gradients, flux traces, boundary closures and geometric sources
are evaluated from their stage states. The current interfaces
accept fixed boundary data and sources copied once as already
integrated, time-independent rates. Any future time-dependent
interface must evaluate at \(t_n\) and \(t_n+\Delta t\).

The mesh, geometry and reconstruction coefficients are shared.
SSP-RK2 owns one additional conservative field for \(U^{(1)}\).
SSP-RK2 and experimental forward Euler also own a second spatial
output buffer. A trial writes only to that buffer or its
alternate after a successful swap. The last accepted residual
and spectral sums are preserved even when second-stage assembly
fails. Before commit the prospective final state is spatially
validated, including reconstructed traces and source points.
This assembly is cached for the next physical step. With no
rejections an SSP-RK2 trajectory of \(K\) steps therefore
uses \(2K+1\) full spatial evaluations. The legacy path
uses its original two state fields and one spatial output buffer.
It retains its characteristic preflight and its original
forward Euler update.

The trial step is clipped to the target time and uses
\(\mathrm{CFL}\min_C V_C/\sum_f\lambda_{Cf} A_f\).
In a reconstructed mode the sum uses \(\sum_q w_q\lambda_{fq}\)
with the actual face quadrature and boundary speeds. SSP-RK2
requires the same bound at \(U^{(1)}\). A stricter stage bound
rejects the whole trial and halves the step within the configured
attempt limit. These bounds are checks on the computed spectral
scales. They do not prove nonlinear stability or positivity of an
unlimited reconstruction.

Cell updates are checked for finite and representable components,
positive density, and positive pressure via the gas model. The
same checks apply at the flux and pressure-source sample points.
An inadmissible trial cell or reconstruction and a typed boundary
incompatibility in an unaccepted stage can trigger a retry.
A failure on the already accepted state, an invalid configuration
or an unclassified flux/assembly arithmetic failure propagates.
No retry can change the reconstruction of \(U^n\). On a retry
both stage updates and the assembly of the new \(U^{(1)}\) are
recomputed. The autonomous \(L(U^n)\) is reusable because its
state, mesh, boundary data and sources are identical. A rejected
attempt counts toward the rejection limit, while physical time,
accepted-step count, state and accepted-step ledger are held.
The instrumentation counts computation, including work in
rejected spatial trials. Convergence observations and exports
operate outside the integrator, on accepted states.

For SSP-RK2 the reported boundary outflow and radial pressure
source are step-mean rates with weights \((1/2,1/2)\). The
additional constant source has total weight one. Thus the
accepted inventory defect is

\[
 I^{n+1}-I^n
    +\Delta t\bigl(\overline{\Phi}_{\partial\Omega}
                        -\overline{G}-S_{\mathrm{extra}}\bigr).
\]

Interior fluxes cancel at each evaluation. The rates have the
existing units of mass, momentum and energy per time. Multiply
by the accepted \(\Delta t\) before adding them to a ledger.
`evaluate_steady_residual()` and `evaluate_cfl()` describe
the current accepted state. They do not overwrite the accepted
step's mean rates or invoke the statistics of a stage.

Existing checkpoints retain their file format and interpretation.
Creation and resumption are supported for constant/forward Euler
with no external source array. Solver snapshots and checkpoint
I/O reject unsupported scheme selections explicitly, leaving
existing files untouched. Experimental continuation through a
checkpoint requires a future version that stores scheme and
source metadata.

## Independent checks

The one-cell analytical test uses \(x\in[0,1]\), \(r\in[1,2]\),
transmissive faces, nonzero radial velocity and a known integrated
source. The axial fluxes cancel, the radial face area difference
is \(2\pi\), and \(V=3\pi\). For \(u_r=m_r/\rho\) and
\(p=(\gamma-1)[E-(m_x^2+m_r^2)/(2\rho)]\), the net outflow is
\(2\pi(m_r,m_x u_r,m_r u_r+p,(E+p)u_r)\). The radial geometric
source is \(2\pi p\). This independent nonlinear residual
gives both \(U^{(1)}\) and \(U^{n+1}\) and checks the actual
step-mean rates and final-state residual separately.

The tests also cover compatible uniform axial flow and
absent versus explicit zero sources for all four space/time
combinations. A density drain rejects a first stage. Heating
increases the stage wave speed and rejects a second-stage
CFL bound after a previously accepted step. The accepted
wave-sum view, state, time, residual and ledger are checked
after arrest, and a halved retry is compared with a direct
short step. A deceleration drives a supersonic outlet into
an unsupported branch during the second assembly. A linear
density trial with positive means and negative source-point
density retries, while the same issue on an initial condition
fails without spending an attempt. Legacy CFL, retry and
checkpoint continuation regressions remain active.

## Time convergence independently of mesh refinement

Use the [existing smooth entropy wave](AxisymmetricEulerVerification.md)
on the fixed \(32\times8\) tube, with analytic conservative
volume averages and the same Farfield/SlipWall data. All four
step counts \(64,128,256,512\) reach exactly \(t_f=1/8\)
with zero rejected steps, for each tested method. Use
\(\|\rho_{\Delta t}-\rho_{\Delta t/2}\|_2\) and
the ratio of successive differences to measure temporal
order. Errors versus the exact transported profile contain
fixed-mesh spatial error.

| Spatial and time method | Density RMS differences, coarse to fine | Observed time orders |
|---|---|---|
| Constant, forward Euler | \(2.8113\,10^{-5},1.3949\,10^{-5},6.9481\,10^{-6}\) | 1.0111, 1.0055 |
| Constant, SSP-RK2 | \(4.6755\,10^{-7},1.1510\,10^{-7},2.8555\,10^{-8}\) | 2.0223, 2.0111 |
| Linear, SSP-RK2 | \(1.0169\,10^{-6},2.5272\,10^{-7},6.2991\,10^{-8}\) | 2.0086, 2.0043 |

Density is the independent entropy-wave variable. The tests
verify \(m_x=0.5\rho\),
\(E=1/(\gamma-1)+0.125\rho\), and radial momentum at
roundoff scale. The momenta and energy are retained in the
raw output to check those invariants.

## Evolving MMS on the QUAD annulus

Use the existing stationary manufactured solution, its exact
volume means, reference unit scales, independent integrated
sources and existing boundary data. The solver advances to
\(t_f=1/8\) with the unconstrained linear reconstruction and
two-point Gauss face rule. The protocol uses \(N=8,16,32,64\)
and exactly \(2N,4N,8N\) fixed steps. The coarsest series
was checked first on \(N=8,16\), then at \(N=32\) before
proceeding to 64. Each run has an accepted-step cap and
requires every prescribed step to be accepted under the
configured 0.4 CFL check. All twelve runs passed, with
no rejects. The smallest density and pressure seen in the
accepted states were 1.00629 and 1.00861, respectively.
The largest per-step inventory defect was \(1.76\times10^{-15}\)
and the largest independently accumulated defect was
\(5.18\times10^{-16}\), across components and trajectories.

For each region and component the reported errors are
volume-weighted \(L_1\) and \(L_2\), and the maximum \(L_\infty\),
of the fine trajectory versus the reference. Interior cells
exclude a strip of fixed physical width \(1/8\) on each side.
The boundary layer contains cells incident on a physical
boundary. The downstream outer patch has width \(1/8\) in
both directions, and its actual corner cell is also reported.
`regional.csv` contains all norms, slopes and temporal ratios.
The raw files store signed regional maxima and their locations.

| \(N\) | \(\rho\) RMS | \(m_x\) RMS | \(m_r\) RMS | \(E\) RMS |
|---:|---:|---:|---:|---:|
| 8 | \(1.646\,10^{-3}\) | \(1.023\,10^{-3}\) | \(1.480\,10^{-3}\) | \(6.268\,10^{-3}\) |
| 16 | \(5.124\,10^{-4}\) | \(3.233\,10^{-4}\) | \(4.590\,10^{-4}\) | \(1.982\,10^{-3}\) |
| 32 | \(1.102\,10^{-4}\) | \(7.350\,10^{-5}\) | \(1.107\,10^{-4}\) | \(4.303\,10^{-4}\) |
| 64 | \(2.090\,10^{-5}\) | \(1.610\,10^{-5}\) | \(2.298\,10^{-5}\) | \(8.392\,10^{-5}\) |

The global RMS slopes across the four components are 1.66–1.69,
2.05–2.22, and 2.19–2.40 on successive mesh pairs. The
ranges for the finest pair are

| Region | \(L_1\) slope | \(L_2\) slope | \(L_\infty\) slope |
|---|---:|---:|---:|
| Whole annulus | 2.29–2.34 | 2.19–2.40 | 1.76–2.13 |
| Fixed-distance interior | 2.20–2.54 | 2.24–2.35 | 2.11–2.22 |
| Boundary layer | 1.72–2.09 | 1.73–2.08 | 1.76–2.14 |
| Downstream outer patch | 2.11–2.48 | 2.18–2.43 | 1.76–2.14 |
| Downstream outer cell | 1.76–1.97 | 1.76–1.97 | 1.76–1.97 |

On \(N=64\), the linear SSP-RK2 global RMS errors are
46–118 times smaller than the historical constant/forward Euler
errors. The historical RMS slopes of 0.82–0.94 on the finest
pair are also smaller. Three of the four fine-grid maxima lie
on the outer boundary in the downstream patch. The axial
momentum maximum \(1.248\times10^{-4}\) is at the corner
center \((0.9921875,0.9921875)\). Its global maximum order is
1.76 on the finest pair. Radial momentum's peak is instead
at \((0.9140625,0.8515625)\), off the boundary. The near
second-order norms of the evolved solution on this mesh family
coexist with the lower local boundary-layer defect orders
measured in the [frozen study](AxisymmetricEulerExperimentalSpatial.md).
The one-sided interior traces, Rusanov dissipation and boundary
closure may all contribute. The current data do not establish
their separate effects on the evolved solution, or an asymptotic
order exceeding two.

### Time contamination

Retain the raw ratio
\(\|U_{\Delta t}-U_{\Delta t/2}\|/\|U_{\Delta t/2}-U_*\|\).
If \(U_{\Delta t}=U_0+C\Delta t^2+o(\Delta t^2)\) at
the same final time and fixed mesh, the estimated fine temporal
error is \(\|U_{\Delta t}-U_{\Delta t/2}\|/3\).
The entropy test independently verifies the integrator's order.
The MMS checks the local temporal regime again from its three
fixed-step trajectories. The Richardson ratio is reported when
both differences exceed the roundoff floor and their observed
norm slope is within 0.25 of two. This criterion is met for
231 of the 240 region/component/norm comparisons. The other
comparisons retain their raw ratios without applying the divisor.
The largest raw ratio is **0.118%** and the largest qualified
Richardson ratio is **0.0393%**. The largest raw ratio among the
nine unqualified comparisons is 0.0034%. All are well below
the 10% target on the measured step range.

### Cost

The three groups required 1.28 s for \(N=8,16\), 4.46 s for
\(N=32\), and 21.67 s for \(N=64\), including setup and reporting.
The twelve trajectories total 1680 accepted steps. At \(N=64\)
with 512 steps, the advance took 12.31 s, or 24.0 ms per step.
The breakdown was 11.94 s for spatial assembly/CFL, including
0.060 s for gradient formation and 7.61 s for timed boundary
flux evaluations, and 0.366 s for updates, checks and commits
outside assembly. Reconstructed point evaluation is included
in assembly, outside the gradient clock. Preparing the mesh and
reference took about 0.103 s and the fine solver setup about
0.00087 s. The historical fine trajectory used the same
step count and took 4.82 s, about 9.41 ms per step. At \(N=32\)
the corresponding times were 2.50 and 1.04 s with 256 steps.
The wall times indicate about 2.4–2.6 times the cost in
these recorded runs. The new path was instrumented and the old
results are from separate executions. These figures are not a
controlled benchmark or an estimate of cost at matched error.

## Reproduction and follow-up

Build the documented pinned GCC Release configuration with
`BUILD_VERIFICATION=ON` and `BUILD_TESTING=ON`.
From the repository root, write into a fresh output directory.

```bash
source tools/quality-versions.sh
build="$quality_dir/build/gcc-release"
mkdir -p output/verification
out=$(mktemp -d output/verification/euler-ssprk2-recheck.XXXXXXXX)
"$cmake_dir/bin/cmake" --build "$build" --parallel 4 --target \
  cfd_axisymmetric_euler_mms cfd_axisymmetric_euler_time_tests cfd_axisymmetric_euler_verification_tests
timeout --kill-after=.25s 12s "$cmake_dir/bin/ctest" --test-dir "$build" --no-tests=error -V \
  -R '^axisymmetric_euler_(time|verification)$' > "$out/ctest.log"
timeout --kill-after=.25s 6s "$build/cfd_axisymmetric_euler_mms" annulus 16 quad 8 4 ssprk2 > "$out/mms-8-16.csv"
timeout --kill-after=.25s 12s "$build/cfd_axisymmetric_euler_mms" annulus 32 quad 32 4 ssprk2 > "$out/mms-32.csv"
timeout --kill-after=.25s 38s "$build/cfd_axisymmetric_euler_mms" annulus 64 quad 64 4 ssprk2 > "$out/mms-64.csv"
evidence=output/verification/euler-ssprk2.ICy0vlzt
cp "$evidence/reduce.py" "$out/"
timeout --kill-after=.25s 5s python3 -B "$out/reduce.py"
```

The evidence directory holds the raw CSVs, reduced tables,
tests, timed validation logs and a checksum manifest. The
first-order comparison reads the historical MMS document and
the preceding QUAD archive in place. The costly old campaigns
were not repeated.

The final GCC Release validation passed 11 targeted CTest
tests, including the time integrator, entropy study, spatial
assembly, legacy/steady Euler, checkpoint continuation and
the affected gas and flux contracts. Clang 23.1.7 ASan and
UBSan passed four targeted tests including time integration and
checkpoint I/O, with the repository's existing leak-check
setting. The complete C++ format check passed. The pinned
clang-tidy policy passed for all 43 affected translation units
after a single-unit recheck. The static runs used 47.33 s
cumulative wall time, within their separate 120 s allocation.
The guarded numerical and validation commands used 43.50 s
cumulatively, excluding builds and static analysis. Release
compilation attempts took 17.67 s, sanitizer compilation
7.57 s and Debug database regeneration 0.97 s. The full
test, full sanitizer and full static-analysis suites were
outside this validation. There were no evolving MMS on the
tube, TRI or hybrid meshes and no F4 run. The analytic entropy
test on the tube is a fixed-mesh time test.

On the final binary, the \(N=8\) SSP-RK2 sentinel reproduced
all 164 numerical rows after excluding timing rows. The
legacy TRI frozen sentinel also reproduced its archived
numerical rows byte-for-byte. The evidence script
`tidy-targeted.py` reproduces the transitive 43-unit scope
with the pinned GCC Debug compile database and quality policy.

Before extending the evolving MMS to the tube and other
topologies, verify the coupled pressure-flux/source defect and
parity in the first axis row with both TRI orientations,
then verify the one-sided and interface stencils and monitor
regional orders and maxima under evolution. Repeat temporal
separation and stage admissibility checks on each new family.
The unrestricted production use of the linear mode also
requires a separate robustness study involving limiters or
positivity preservation. The present results qualify
SSP-RK2's time order and characterize the smooth QUAD annulus.
