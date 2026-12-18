# Explicit physical time for laminar axisymmetric Navier–Stokes

NS-6 advances the conservative field using the closed stationary wall
operator from NS-5. The experimental C++ entry point is
`AxisymmetricNavierStokesSolver`. Active transport uses Rusanov,
a calorically perfect gas and independent constant molecular
coefficients. The supported boundary pairs are Axis and Euler
impermeability with viscous NoSlip, plus Adiabatic or Isothermal
thermal data. The measured geometries are regular tensor QUAD annuli
and tubes. The user application, its defaults and its checkpoint
formats retain their Euler contracts.
[Solver interface](../include/cfd/compressible/solvers/AxisymmetricNavierStokesSolver.hpp)
· [Physical wall laws](CompressibleViscousBoundaryConditions.md)

## Integrated rates, stage evaluation and rejection

Each spatial evaluation builds
\[
  R_K=-\sum_f \Phi_{Kf}^{c}+\sum_f \Phi_{Kf}^{v}
        +S_K^p+S_K^\theta+B_K,\qquad
  L_K=R_K/V_K .
\]
The two geometric terms are the existing pressure integral and the
signed hoop stress integral. Boundary fluxes use the revolved area,
and the radial source uses the meridional measure \(2\pi\,dx\,dr\).
The optional callback supplies \(B_K(t)\) already integrated over
each volume. The cell update divides by the volume once.

The Euler stage engine constructs the trials. Forward Euler uses
\(U^{n+1}=U^n+\Delta tL(U^n)\). SSP-RK2 uses
\(U_1=U^n+\Delta tL(U^n)\) and
\(U^{n+1}=[U^n+U_1+\Delta tL(U_1)]/2\), with the forcing at
\(t^n\) and \(t^n+\Delta t\). The source callback receives cleared
storage, must be deterministic and can be evaluated more than once
at a trial time. The same convective and viscous operators are
evaluated for every new stage, including the hoop source and
thermal wall flux. The operator adds the viscous rate into the
existing Euler assembly buffer. It reuses one viscous workspace and
keeps scalar rates for each of the accepted and trial buffers.
An accepted final assembly becomes the initial assembly of the next
step. The usual count after \(N\) accepted fixed steps is \(N+1\)
assemblies with Forward Euler and \(2N+1\) with SSP-RK2, once
the initial assembly is counted. The extra final assembly both
validates the candidate and avoids reassembly on the next step.

Active transport checks conservative admissibility at the first
stage, the unaveraged second forward step and the final combination.
The gas law validates density/internal energy/pressure and
thermodynamic range. Euler's trace contraction, when selected,
applies to the convective traces. The viscous wall trace can
separately fail its positive temperature contract. A trial-state
or typed recoverable assembly failure reduces the global step
by one half and recomputes from the accepted conservative field.
Substep spectral restrictions are rechecked at the second RK stage.
Diagnostics distinguish cell-state failures, viscous temperature
failure, recoverable assembly failure and convective, diffusive
or combined step failures. Invalid data in an accepted-state
assembly and nonrepresentable arithmetic propagate rather than
initiating indefinite retries. Rejected trials change the attempted
work counters only. The accepted state, time, weighted fluxes and
sources remain available after exhaustion. No admissibility floor
or post-update clipping is used.

When both transport coefficients vanish, no viscous extension or
workspace is constructed. This control uses the historical autonomous
Euler path exactly. The stage-time callback belongs to the active
transport verification interface. Euler's existing steady source
and restart interfaces retain their scope.
[Shared stage engine](../src/compressible/solvers/AxisymmetricEulerSolver.cpp)
· [Gottlieb, Shu and Tadmor, SSP time discretizations](https://doi.org/10.1137/S003614450036757X)

## Step scales and assumptions

The convective scale is the actual Rusanov wave sum
\(\lambda_K^c=\sum_f\int a_f\,dS/V_K\).
At constant \(\mu,k\), the longitudinal velocity diffusion scale is
\(4\mu/(3\rho)\), the shear scale is \(\mu/\rho\), and the fixed-density
heat part in the internal energy equation is \(k/(\rho c_v)\).
The enthalpy/constant-pressure diffusivity \(k/(\rho c_p)\) is
smaller for this gas, so it does not replace the energy scale.
The working envelope is
\[
D=\frac{\max(4\mu/3,k/c_v)}{\min_K\rho_K}.
\]
It does not account exactly for the nonlinear primitive conversion,
viscous work or cross-component Jacobian blocks.

The precomputed geometry factor is
\[
G_K=\frac{1}{V_K}
\left[\sum_{f}\frac{b_fA_f}{d_f}
    +{\bf1}_{\mu>0}\frac{2\pi A_K^{\rm mer}}{\bar r_K}\right],
\qquad \widehat\lambda_K^d=D G_K .
\]
Here \(A_f\) is the revolved area and \(d_f\) is the projected
centroid separation or wall-to-volume-centroid distance. Zero-area
axis faces supply no conductance. \(b_f=1\) internally and at
one-cell walls. The polynomial wall uses \(b_f=4\), a visible
allowance for its additional stencil coefficients. In scalar
two-point diffusion the uninflated face sum is the diagonal
magnitude and gives \(h^2/(2D)\) on a uniform two-sided grid.
A monotonicity bound in that scalar stencil additionally requires
nonnegative off-diagonal weights. The geometric radial term
enlarges the scale in the first ring without evaluating derivatives
at \(r=0\). The same preparation works with anisotropic tensor
spacing. Its coordinate intervals, diffusive reconstruction and
near-axis behavior still require separate qualification outside
the grids tested. Corner cells include both wall conductances.
The estimate intentionally retains the solid-wall term even where
an individual stress or thermal Neumann flux is absent.

The raw choices \(\min(C/\max\lambda^c,C/\max\widehat\lambda^d)\)
and \(C/\max(\lambda^c+\widehat\lambda^d)\) differ when both
mechanisms have comparable magnitudes. Even on different limiting
cells, the latter accounts for their local sum. The implementation
takes \(0.85C/\max_K(\lambda_K^c+\widehat\lambda_K^d)\) for
active transport. A second factor of 0.95 is applied only to the
initial active RK2 proposal to leave room for small between-stage
changes. The already margin-adjusted combined bound is rechecked
without the 0.95 factor at the second state. The original Euler
bound is preserved. These factors are engineering margins for the
measured configurations, with no nonlinear stability theorem.

## Independent finite-difference and perturbation controls

On closed QUAD grids \(N=3,4,5\), centered conservative perturbations
of \(2\times10^{-6}\) around uniform rest independently construct
\(D_h=\partial L_v/\partial U\) and \(A_h=\partial(L_c+L_v)/\partial U\).
The matrix assembly uses both the viscous residual alone and the
coupled volume-normalized rate. It includes the full wall correction
and hoop source. Cases use heat-only, stress-only and combined
transport, several coefficients, both wall stencils and both
geometries. The tube heat case yields
\(\rho(D_h)=19.11\) at \(N=3\) and \(52.52\) at \(N=5\), consistent with
the \(h^{-2}\) rate scale. On the combined tube case the isolated
diffusive spectral limit is about 0.02656 with moment walls and
0.04249 with the one-cell walls. A single nominal cell length
would miss that change.

The amplification polynomials evaluated on the matrices are
\(P(z)=1+z\) and \(P(z)=1+z+z^2/2\). The ray search excludes
roundoff-scale neutral eigenvalues. In the coarse tube heat test
the raw \(C=1\) sum would give 0.01622. Modal Forward Euler
stability for that full matrix ends around 0.01487. The adopted
margin gives 0.01379. Across the tested cases the measured modal
limits may also be substantially less restrictive than the
estimate. No result interprets this comparison as a spectral bound
for arbitrary grids or states. An initial run with the raw
proposal also showed repeated RK2 rejections as the predicted scale
changed by small amounts. The 0.95 proposal margin eliminates
those avoidable retries in the recorded short trajectories.

The weighted two-norm of the adopted amplification matrix, using
volume weights and scales \((1,a,a,a^2)\), ranges from 1.012
to 1.265 in the \(C=0.3,0.9\) comparisons. Modal stability
therefore coexists with possible transient growth of other directions.
The actual alternating energy / first-ring radial-momentum
perturbations tested here have gain 0.810–0.983. Their one-step
states agree with the corresponding linear polynomial within
\(1.34\times10^{-7}\) of the input perturbation norm. These
are observed perturbation responses, with no general
contractivity or positivity claim.
[NS-1 step-scale analysis](CompressibleNavierStokesArchitecture.md#explicit-time-and-steady-directions)
· [NS-5 wall accuracy evidence](CompressibleWallGradientQualification.md)

## Temporal order and first trajectories

The NS-5 closed manufactured shape uses \(X=x(1-x)\) and a
radial polynomial in \(r^2\). In NS-6 its velocity is multiplied
by \(1+1.7t\) and its temperature departure from 3 by \(1-0.8t\).
The constant isothermal wall value and the axial adiabatic
condition are retained. The source is \(\partial_t U^*-L^*_{\rm cont}\).
Its volume integrals come from nine-point quadrature of
independent continuous derivatives, with a separate symbolic
Cartesian check. The rate is cubic in time, so four precomputed
integrals and their exact polynomial interpolation give the
requested stage source without new quadrature in a trial.

At fixed \(6\times6\) meshes and \(t=0.04\), the 8, 16, 32
and 64 step runs are compared with 1,024 small RK2 steps on
the same operator. The 512/1,024 reference differences are
\(7.62\times10^{-10}\) in the tube and \(1.23\times10^{-9}\)
in the annulus, under 1.2% of the smallest resolved errors.
The last observed orders are 1.007 and 1.008 for Forward Euler,
and 2.013 and 2.016 for SSP-RK2, in the tube and annulus
respectively. The independent continuous volume means retain
a larger spatial error, around \(2.77\times10^{-3}\) and
\(4.37\times10^{-3}\) in the fixture volume RMS norm across
the four conservative components. Thus this test measures
time order, with no claim of second-order near-wall spatial
accuracy.

Representative unforced \(10\times10\) trajectories use RK2
and \(C=0.5\) to \(t=0.1\), with observations at zero and
0.025, 0.05, 0.10. Uniform compatible insulated and isothermal
states also remain at rest in the tests.

| Trajectory | Accepted steps | Rejected trials | Cumulative heat outward | Maximum energy closure defect |
| --- | ---: | ---: | ---: | ---: |
| Adiabatic tube with shear | 84 | 0 | 0 | 0 in the reported precision |
| Tube, warmer outer wall | 51 | 0 | −0.48147 | 3.17e-15 |
| Annulus, hot outer and cold inner walls | 51 | 0 | −0.23423 | 5.22e-15 |
| Same annulus, one-cell wall derivative | 32 | 0 | −0.19373 | 5.31e-15 |

In the adiabatic shear tube the kinetic energy decreases from
about 0.0030 to 0.00122. Internal energy gains the corresponding
amount at constant total energy. The Euler control uses 19
steps and also damps the field numerically, to about 0.00188.
This coupled trajectory is a compressible test, without treating
incompressible shear decay as an exact reference. In the thermal
annulus the final heat rate at the inner wall is outward and
the hotter outer wall supplies heat. Axial ends are insulated.
The velocity and pressure evolve, so the end of the short run
cannot be identified with the logarithmic conduction equilibrium.
The two wall discretizations change the cylindrical near-wall
temperature proxies by up to 0.0256 and local volume-normalized
energy rates by up to 0.456 in fixture units. Their integrated
heat rates and step counts also differ. Both close the
energy ledger. This separates conservative closure from the
NS-5 representation error and the physical accuracy still open.
The radial balance includes pressure and hoop integrals as well
as outward boundary flux. Per-step momentum defects are below
\(3\times10^{-17}\) in the pilot units.

## Output, validation and cost

The pilot reuses the VTU writer for density, static pressure,
temperature, axial/radial velocity, Mach, specific internal
and total energy, volume-normalized energy rate and constant
transport properties. Values are cell primitives decoded from
conservative means. Units are the consistent SI-form fixture
units of the gas and geometry. Wall CSVs contain the actual
integrated pressure and viscous loads on the fluid, tangential
traction, outward heat density and power, and imposed isothermal
temperature. Adiabatic temperature is unspecified in this
column. Cell stress and heat-vector fields are not attached
to these outputs. The pilot figures use cell temperature
proxies and radial differences for visualization rather than
claiming independent measured point gradients.

In the recorded Release shear tube pass, 169 assemblies for
84 steps took about 63 ms of total assembly time. Viscous work
accounted for about 24 ms, including 0.60 ms of WLS fitting
across stages. Step-scale reduction took about 0.18 ms,
diagnostics about 1.5 ms, and the export section about 3.1 ms.
Total wall time with diagnostics and output was 71 ms for the
transport case and 11 ms for the Euler control at the same
physical time. The transport workspace estimate is 132,272
bytes on the tube, excluding shared Euler and state storage.
A link-instrumented allocation probe used 160 fixed
non-rejecting SSP-RK2 steps of 0.0002. It recorded zero allocations
in the current active path, the disabled path and the archived
NS-5 Euler path. Direct Euler in the archived build and disabled
Euler in the current build took 136 and 133 μs per step,
respectively. The active path took 297 μs per step in that
probe. The clock figures are single-workstation observations
and do not predict RPA cost.

The GCC Release suite passes 95/95, including SIMPLE. Five
targeted Clang ASan/UBSan CTests and the trajectory pilot pass.
The pinned format, Python, isolated headers and blocking
clang-tidy checks pass. The five historical convective fluxes,
ForwardEulerLocal, ScalarLUSGS, MeanVariance and two cross-build
Euler restarts reproduce archived fields and checkpoints bit
for bit. Comparable histories preserve the Euler balances,
residuals and step counts. The guard logs distinguish new
checks from the authenticated NS-5 evidence.

Configure GCC Release with BUILD_TESTING and BUILD_VERIFICATION.
From an isolated build run the guarded selectors with a fresh
output directory.

~~~bash
ctest --test-dir "$build" --output-on-failure -R '^axisymmetric_navier_stokes_time$'
timeout -k .3s 12s "$build/cfd_navier_stokes_explicit_study" temporal
timeout -k .3s 12s "$build/cfd_navier_stokes_explicit_study" trajectories "$new_output"
~~~

**Decision C.** The closed explicit solver supports regular
QUAD trajectories with the stated step, geometry and thermal
restrictions. The continuum-wall accuracy of the decoded means
and the stability of more general mesh and boundary families
remain open. The next RPA work is preparation and local
qualification before any trajectory, as detailed in the
[readiness analysis](CompressibleNavierStokesRpaReadiness.md).
