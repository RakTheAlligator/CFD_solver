# Experimental conservative positivity for axisymmetric Euler

The transient solver exposes `EulerPositivity::ConservativeContraction`, independently of spatial reconstruction, Nishikawa R3, its bounds policy and the time integrator. The default remains `EulerPositivity::None` with constant reconstruction and Forward Euler. The option supports the unrestricted linear and polynomial parity reconstructions, including the spatial operator's one-point linear comparison. Constant reconstruction already evaluates the cell mean, and the historical locally regular linear axis comparison is outside this option's scope. Checkpoints retain their existing format and accept the historical discretization.

## Admissibility and contraction

Write \(U=(\rho,m_x,m_r,E)\), where \(E\) denotes total energy per volume. The Euler set is
\[
 {\cal G}=\{U:\rho>0,\quad I(U)=E-(m_x^2+m_r^2)/(2\rho)>0\}.
\]
Kinetic energy density is a convex quadratic perspective on \(\rho>0\). Thus \(I\) is concave, and the intersection of its strict positive superlevel set with \(\rho>0\) is convex. Perfect-gas pressure is \((\gamma-1)I\). The pressure and internal-energy restrictions are equivalent for fixed \(\gamma>1\).

For each cell \(C\), let \(P_C\) be the polynomial after optional slope limiting and let \(A_C\) be an admissible conservative reference polynomial. Use one coefficient for all four components:
\[
 P_{C,\theta}=A_C+\theta(P_C-A_C),\qquad 0\le\theta\le1 .
\]
Both polynomials have the same physical cell mean with weight \(2\pi r\,dA\). The contraction therefore preserves mass, the two momenta and total energy in the mean, up to rounding. In the implementation, the interpolation is between coefficients of the same mean-centered basis. For ordinary linear reconstruction the anchor is the constant cell mean.

The fast path checks the original traces at the actual points and leaves all coefficients untouched if they are admissible. For a cell requiring repair, use the pointwise constraints
\[
 \rho(P_{C,\theta}) > \eta\,\rho(A_C),\qquad
 I(P_{C,\theta}) > \eta\,I(A_C),\qquad
 \eta=\epsilon_{\text{double}}^{1/4}\simeq 1.22\,10^{-4}.
\]
The right sides have the units of density and energy density and scale with the local reference, including near vacuum. They modify the admissible segment in a cell already requiring repair. The solver applies no absolute density or pressure floors. Epsilon here is the C++ relative spacing at one. Small density amplifies velocity rounding, and a small internal energy amplifies errors in kinetic-energy subtraction. The relative margin supplies headroom for both effects. An isolated sensitivity check on Sod reached \(t=.05\) with \(\eta=\epsilon_{\text{double}}^{1/2}\) and produced \(\max|u_r|=2.25\,10^{-7}\). The fourth-root margin reduced it to \(8.83\,10^{-17}\) without appreciably changing the error norms. A 1% margin also passed that check. These observations informed the fixed, scale-free margin. They give no general floating-point error bound for arbitrary states.

In exact arithmetic density has an affine constraint on the segment. After enforcing positive density, the pressure test is equivalent to a quadratic sign test \(2\rho(\theta)[E(\theta)-I_{\min}]-|m(\theta)|^2>0\). The code uses a bracketed search on the rounded polynomial and the shared kinetic-energy expression. This avoids quadratic-root cancellation and selects the largest feasible endpoint to floating-point resolution for each active constraint. The minimum over all constraints gives the cell coefficient. A final evaluation rechecks the actual coefficients at every point. If rounding upsets a previously feasible constraint, the code retreats along the same segment toward the checked reference. Root searches are skipped on admissible cells and on constraints already fulfilled by the current coefficient.

## Parity and reference existence

The parity representation uses \((1,x,r^2)\) for \(\rho,m_x,E\) and \(r(1,x,r^2)\) for \(m_r\), with moments corresponding to the physical average and the reduced \(r^2\,dA\) measure respectively. A radial anchor of \(\overline{m_r}\) would generally give a nonzero trace at the axis. The first reference retains constant even components and uses \(m_{r,A}=b\,r\), with \(b=\overline{m_r}/\langle r\rangle_V\) and \(\langle\cdot\rangle_V\) the physical volume average. Its density is the mean density, and its internal energy falls with \(r^2\). The mean alone can be admissible while this polynomial is inadmissible at sampled radii.

If needed, the second reference holds density and momenta fixed and distributes the total energy:
\[
 E_A(r)=\bar E+\frac{b^2}{2\bar\rho}\left(r^2-\langle r^2\rangle_V\right),
 \qquad
 I_A=\bar E-\frac{\bar m_x^2+b^2\langle r^2\rangle_V}{2\bar\rho}.
\]
The added term belongs to the available even basis and has zero mean. For these fixed density and momentum polynomials, \(I_A>0\) is sufficient for positive internal energy throughout the cell. It is also necessary for any continuous everywhere-admissible energy redistribution with the prescribed mean, by integrating the required inequality. The basic mean admissibility test has \(\bar m_r^2\) in place of \(b^2\langle r^2\rangle_V\). The ratio \(\langle r^2\rangle_V/\langle r\rangle_V^2\) exceeds one on a cell of positive radial extent. Other density or odd momentum polynomials can change this required energy. For example, with \(\rho>0\), the integrated radial kinetic term is minimized without basis restrictions by \(m_r/\rho=\bar m_r/\bar\rho\). For nonzero radial mean that equality generally conflicts with even density and odd radial momentum. Finding an admissible pointwise polynomial with all basis coefficients free is a separate convex feasibility problem.

The implementation tries the two described references only when \(P_C\) requires repair. An admissible \(P_C\) is retained even if the basic reference fails. If both references fail the point checks, the cell raises a typed diagnostic. The diagnosis concerns the implemented references, not existence of every admissible polynomial in the basis. Every successful contraction in parity mode retains the zero radial trace and zero radial derivatives of the even components at the axis.

## Spatial and temporal contracts

The spatial operator applies contraction after R3 and before using any reconstructed conservative state in a flux or in the geometric source. Both sides of an internal face are checked, including all boundary and source points. The measure-zero axis face has no flux point. The operator uses the same final polynomial for flux and source. Existing face quadratures, the matched rectangular pressure rule, Rusanov flux, boundary closures, and shared conservative face assembly remain in use. The contraction itself checks physical density and internal energy. The existing gas evaluations still validate representability of pressure, temperature, velocity and sound speed. A characteristic or prescribed boundary state is evaluated through the existing closure and retains its separate compatibility and gas checks.

The residual is the sum of convective fluxes and integrated sources. With fixed density and energy, a source update \(m_r^+=m_r+\Delta t\,\sigma\) alone must satisfy
\[
 |m_r+\Delta t\,\sigma|<\sqrt{2\rho E-m_x^2}.
\]
Here \(\sigma\) is the integrated radial momentum source divided by physical volume. The full Euler update instead follows \(U+\Delta t R_C/V_C\), with an affine density constraint and a quadratic energy constraint. The face CFL proposal does not enforce these constraints by itself. A future step predictor could compute the first constraint crossing and use a common global step. The present option checks the actual rounded updates and reuses global step halving.

For SSP-RK2, the option checks \(U^{(1)}=U^n+\Delta t L(U^n)\), the second Euler update \(U^*=U^{(1)}+\Delta t L(U^{(1)})\), and the rounded convex combination \(\tfrac12(U^n+U^*)\). Positive Euler endpoints imply a positive combination in exact arithmetic. The same candidate field and alternate spatial assembly buffers are reused. The first-stage and candidate-state computations can trigger a trial step rejection. The state, time, accepted rates, balance and spatial diagnostics are committed only after full acceptance. The rejection counter records failed attempts. Failures on the accepted state propagate directly, including an inadmissible starting trace with unavailable references. Typed candidate reference, admissibility and regime failures can be retried globally. Invalid geometry, caller errors and incompatible prescribed data retain their existing failure paths. This preserves the original scheme without the additional second-Euler check when the option is disabled.

The resulting guarantees are admissibility of reconstructed states at the checked points on successful assembly and admissibility of the accepted Euler stage means and final mean under the opted-in update. A failed trial is detected transactionally. A priori positivity preservation under a given CFL, admissibility between every control point, and positivity on arbitrary boundary data do not follow from these guarantees.

### Scope relative to the literature

- Zhang and Shu (2010) use conservative scaling and convexity together with a positive quadrature representation of the mean and a sufficient forward-Euler CFL bound. Here the transferable result is the convexity and segment construction. Our volume measure has weight \(r\); the current flux and source rules alone are not a demonstrated positive decomposition of the volume mean with the coefficients needed by that proof. [Paper](https://www.math.purdue.edu/~zhan1966/research/paper/euler.pdf)
- Zhang and Shu (2011), Theorem 2.4, split the homogeneous update and a source update and impose two step restrictions. Example 3.3 includes the meridional cylindrical equations in volume-weighted form with a radial pressure source. The discrete decomposition and CFL assumptions still have to be established for our weighted finite-volume stencils, mixed topologies, and boundary fluxes. [Paper](https://www.math.purdue.edu/~zhan1966/research/paper/euler-source.pdf)
- Guermond, Nazarov, Popov and Tomas (2018) use a provably admissible low-order update and conservative pairwise corrections to constrain a high-order update. Our polynomial contraction limits spatial traces, and our update uses transactional acceptance. That work describes the distinct ingredients needed for a fully invariant-domain update. [Paper](https://doi.org/10.1137/17M1149961)

## Verification

The unit tests independently derive the density and pressure roots on a rectangular cell, cover amplitude factors from \(10^{-200}\) to \(10^{200}\), check coefficients near \(10^{-300}\) and one, and verify a cold admissible state. An independent physical-volume integral verifies preservation of all four means. In the first TRI cell touching the axis, an odd cubic has an interior source maximum with negative pressure while all face samples are admissible. The test exercises the energy-redistributed reference, the zero radial axis trace, an admissible polynomial with an inadmissible basic anchor, and explicit failure when both references fail. Tests include QUAD, both TRI orientations and hybrid cells. A momentum-only source rejects the first RK stage. A cooling source makes the second Euler update invalid even though the final algebraic SSP average would be positive. Retrying at half the step recovers with a conservative balance. Uniform Forward Euler and a separate incompatible boundary check exercise the distinction between interior positivity and boundary regime.

### Short Sod tube

All reported runs use \(100\times4\) cells, \(t=0.05\), the historical radial threshold \(2\,10^{-12}\), and a step cap of \(10^{-4}\). All four final configurations take 500 steps and reject none. Error RMS values use the historical cell-center exact comparison. Minima are over the accepted mean states.

| Method | RMS \(\rho,\ u_x,\ p,\ E\) | Min. \(\rho,\ p\) | \(\max|u_r|\) |
|---|---|---|---:|
| Constant, Forward Euler | .02791, .08706, .03690, .08603 | .12500, .10000 | 4.59e-17 |
| Parity, SSP-RK2, contraction | .01803, .03965, .01709, .04262 | .11079, .08313 | 8.83e-17 |
| Parity, SSP-RK2, R3 | .01934, .04027, .01825, .04524 | .12311, .09834 | 8.83e-17 |
| Parity, SSP-RK2, R3 and contraction | .01934, .04027, .01825, .04524 | .12311, .09834 | 8.83e-17 |

Without R3, contraction repaired 236 cell-stage instances and detected 577 invalid face traces and 120 invalid source traces. There were 282 bracketed searches and the smallest coefficient was 0.444390. In the run with R3, contraction was never active. The R3 fields match byte-for-byte both with and without contraction and against the compatible-quadrature archive. The largest per-step balance defect in these runs was \(8.89\,10^{-16}\). The contraction-only final pressure ranges from .08371 to 1.02037, outside the initial [.1, 1] bracket. R3 reduces that deviation to [.09843, 1.00376]. Positivity is compatible with over- and undershoots, and this result does not qualify a discontinuity-capturing scheme by itself.

The instrumented contraction costs were approximately 0.064 s without R3 and 0.062 s with R3, including point checks and any repaired-polynomial work. Counts refer to accepted advancing-stage uses and treat each side of an internal face separately. Timings include spatial preparation of trials. Cells that need no repair use a single point-check traversal, and the disabled mode allocates no new point storage. The existing source and face evaluations retain their gas validation. The contraction uses only the density and internal-energy parts of that calculation.

### Strong symmetric double rarefaction

The independent diagnostic uses \((\rho,p)=(1,.4)\), \(\gamma=1.4\), and \(u_{x,L}=-2.5,\ u_{x,R}=+2.5\) with zero radial velocity. The exact star sound speed is \(a_*=\sqrt{1.4\cdot.4}-(\gamma-1)(2.5)/2>0\). The isentropic relations give \(\rho_*=4.0243\,10^{-3}\) and \(p_*=1.7727\,10^{-4}\). Both fans remain inside the tube at \(t=.05\). The oracle integrates each axial cell in pieces between exact wave edges. It reports volume-weighted errors for density and energy cell averages and for the velocity and pressure diagnostics against their exact primitive averages.

| Method | Accepted steps | Min. \(\rho,\ p\) | Density RMS | \(\max|u_r|\) |
|---|---:|---|---:|---:|
| Constant, Forward Euler | 500 | .02845, .01399 | .06233 | 9.32e-17 |
| Parity, SSP-RK2, contraction | 500 | .01190, .003480 | .03712 | 1.25e-15 |
| Parity, SSP-RK2, R3 and contraction | 500 | .01163, .007718 | .04941 | 3.88e-16 |

The three complete runs had zero rejected steps and maximum step balance errors below \(1.89\,10^{-15}\). In this stronger case, the two reconstructed schemes with contraction repaired 424 and 736 cell-stage instances and the minimum coefficients were 0.29779 and 0.60077. R3 alone exhausted its attempts at \(t\simeq5.20\,10^{-4}\) with a negative internal energy at an internal face. The numerical minima remain above the exact star minima at this resolution. This test demonstrates an effect of contraction even when R3 is active and leaves the behavior near exact vacuum and on multidimensional discontinuities open.

### Smooth sentinels and scope

The annulus QUAD and tube QUAD at \(N=8\) and the TRI inlet-axis corner history at \(N=16\) use the already qualified MMS fixtures. Their numerical records are identical byte-for-byte with contraction enabled and disabled, excluding clock and positivity metadata. The contraction has zero activations in all three. No R3 boundary-limiting study was repeated.

The complete formatting check and Python syntax check pass. Eight targeted CTest suites pass under GCC Release and pinned Clang ASan/UBSan, including the historical spatial, corner, checkpoint and characteristic-boundary regressions. Clang-tidy covers 43 affected translation units with the existing blocking policy, with a final targeted rerun of the two files changed afterwards. The durable local archive has the raw results, analytic diagnostic source, commands, timings and checksums. No full CTest run, F4 calculation, MMS refinement campaign or general benchmark was performed.

## Reproduction

The following commands assume the pinned Release build with optional verification targets enabled. Select the reconstruction and time scheme positionally, the slope limiter and bounds with `--limiter` and `--limiter-bounds`, and positivity with `--positivity none|contraction`.

```bash
b=.quality-tools/build/gcc-release
mkdir -p output/verification
out=$(mktemp -d output/verification/euler-positivity.XXXXXXXX)
timeout --kill-after=.25s 6s "$b/cfd_axisymmetric_euler_sod" \
  "$out/sod" parity ssprk2 short --limiter nishikawa-r3 --limiter-bounds vertex --positivity contraction
timeout --kill-after=.25s 5s "$b/cfd_axisymmetric_euler_mms" \
  axis 16 tri 16 8 corner-history --positivity contraction
```

Local evidence and the optional rarefaction reproduction commands are in `output/verification/euler-positivity.tpV532pN/`. The limits are 120 s of cumulative scientific run time for this task and 120 s of real time for targeted static analysis. The recorded ledger includes preliminary checks, the margin sensitivity and failed runs.
