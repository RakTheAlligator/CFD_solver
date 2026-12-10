# Experimental implicit residual smoothing for steady Euler

The local Euler solver offers `None` and `ImplicitJacobi`. `None` is
the default. Select the experimental filter in the top-level
`residualSmoothing` block in [fvSolution](EulerCaseConfiguration.md).
The coefficient is dimensionless, explicit and finite in `[0, 1]`.
The sweep count is two or four, with four as the default. A selected
zero coefficient follows the same numerical update as `None`.
The physical-time solver has no residual smoothing option.

## Numerical contract

Let \(R_i\) be the integrated spatial residual, \(V_i\) the physical
volume of revolution and \(r_i=R_i/V_i\). The filter uses only
internal faces and the symmetric harmonic-volume weight
\(w_{ij}=2V_iV_j/(V_i+V_j)\). Write \(M=\operatorname{diag}(V_i)\)
and let \(K\) be the graph Laplacian with those weights. The exact
volume-rate filter solves \((M+\epsilon K)s=Mr\). The implemented
approximation starts at \(s^{(0)}=r\) and uses two or four
fixed Jacobi sweeps.

\[
 s_i^{(k+1)} =
 \frac{r_i + \epsilon\sum_j (w_{ij}/V_i) s_j^{(k)}}
      {1+\epsilon\sum_j w_{ij}/V_i}.
\]

The local pseudo-time step \(\Delta\tau_i\) still uses the raw
spatial wave sum. The trial increment is
\(\alpha\Delta\tau_i s_i^{(m)}\) with the existing global
backtracking factor \(\alpha\). The implementation preserves
the prototype's integrated direction \(V_i s_i^{(m)}\) and
update arithmetic. On rejection it reuses this direction
from the same accepted state. The accepted reconstructed
candidate retains its spatial assembly for the next iteration.

Every observation, including the initial residual reference
and all convergence and stagnation decisions, reads the raw
spatial operator on the accepted state. Physical balance
diagnostics use the actual boundary fluxes, geometric pressure
source and supplied sources. The smoothed direction is a
solver quantity. Even when the exact filter preserves the
integrated sum, finite sweeps can change it. For example, on
a three-cell path with volumes (1, 2, 4), coefficient 0.50 and
input rate (1, 0, 0), four sweeps give integrated sum 201/200
from input sum one.

On a valid positive-volume graph the two- and four-sweep maps
fix zero and have no nonzero vector in their kernel in exact
arithmetic. Set \(D=\operatorname{diag}(V_i+\epsilon\sum_j w_{ij})\),
\(J=D^{-1}\epsilon W\), \(B=D^{-1}M\) and
\(H_m=\sum_{k=0}^{m-1}J^k\). Then
\(P_m=J^m+H_mB=H_m(H_m^{-1}J^m+B)\).
\(J\) is self-adjoint in the \(D\) inner product and its eigenvalues
lie in \((-1,1)\). Hence \(H_m\) is positive definite, and
\(H_m^{-1}J^m+B\) is positive definite for even \(m\).
The resulting fixed-point property applies to positive pseudo-steps
and positive accepted backtracking factors. Stability of the
coupled Euler update remains a separate question.

## Ownership and replay

`EulerResidualSmoothingOptions` is part of `EulerLocalSteadyOptions`.
`detail::EulerImplicitResidualSmoothing` prepares packed internal
face neighbors and normalized weights once. It owns contiguous
input-forcing and Jacobi work buffers. The filter reinitializes
the rate and forcing before each application, reuses both sweep
buffers and performs no allocation during the sweeps. The solver
creates this workspace only with a nonzero selected filter.
The unfiltered path forms its candidates from the original
integrated rate using the same update loop.

The solver exposes optional process-local filter time when profiling
an active filter. This is included in the update timing. The
numerical identity in [local v2 checkpoints](EulerContinuationCheckpoint.md)
records the selected method and active settings. Replay rebuilds
the workspace and retains the saved convergence history. To switch
method or settings from a checkpoint, use `InitializeFrom` in a file
case or `--initialize-from` in the stationary MMS pilot.

Both stationary verification drivers use the same filter. For
example, a bounded MMS run and a controlled pause can use these
commands from the repository root.

```bash
build=.quality-tools/build/gcc-release
out=$(mktemp -d output/verification/euler-irs-replay.XXXXXXXX)
common=(steady axis 8 quad parity .5 2e-6 20000 8 exact --positivity contraction
        --residual-smoothing implicit-jacobi --irs-coefficient .50 --irs-sweeps 4)
"$build/cfd_axisymmetric_euler_mms" "${common[@]}" --stop-after 100 --checkpoint "$out/paused.chk"
"$build/cfd_axisymmetric_euler_mms" "${common[@]}" --restart "$out/paused.chk" --checkpoint "$out/final.chk"
```

The [scientific campaign](AxisymmetricEulerSteadyIRSCampaign.md)
and [nominal qualification](AxisymmetricEulerSteadyIRSQualification.md)
preserve the original experiments and their separate experimental
binaries. The demonstrated QUAD N=32 gains were 1.63× nominal
and 1.72× tight with CFL 0.50, coefficient 0.50 and four sweeps.
The tight fields differed by at most 0.0282% of the corresponding
MMS error. On TRI and hybrid N=16 the same coefficient gave
oscillatory instability. Coefficient 0.10 with four sweeps
converged on the tested TRI and hybrid N=16 and 32 tubes at
CFL 0.50, with smaller, mixed performance gains. The geometry
controls and higher-CFL experiments also show that those settings
have a limited scope. Strong discontinuities and other operating
regimes require additional qualification.

## Integration evidence

Four pairs of 100-step sequences reproduced the measured
prototype's numerical records exactly. They covered QUAD N=16 at
coefficient 0.50, TRI and hybrid N=8 at 0.10, and historical
QUAD N=16 with the filter disabled. The checks compare raw
observations, final fields, physical balances, rejection and
admissibility diagnostics, plus per-cell raw and filtered
directions, old and new states, local steps and backtracking
factors at steps 1, 25 and 100. All four cases had exactly
101 complete assemblies and zero candidate rejections. An
independent regression forces filtered candidate rejection
and checks preservation of the accepted field and observation.

The paired QUAD N=32 Release timings use three 500-step
repetitions per executable and setting at CFL 0.50. Both
drivers cap the run at 500 iterations with internal profiling
off. The instruments in the archived pilot collect some
additional observations, so the small median differences
are interpreted against run-to-run dispersion.

| Update | Prototype median loop (s) | Integrated median loop (s) |
| --- | ---: | ---: |
| Historical | 1.1209 | 1.1203 |
| IRS, coefficient 0.50 and four sweeps | 1.1321 | 1.1314 |

These timings show no detectable integration overhead on this
fixture. The 100-step replay and the timing sequences use
the archived coefficient selections and do not extend the
scientific parameter campaign. The integration archive contains
the raw probe records, source signatures, performance pairs,
quality logs, CLI catalogue and example standalone HTML report.

The Release suite passed all 70 tests. The targeted Clang ASan/UBSan
suites cover local Euler, reconstructed steady Euler, checkpoints and
the file case workflow. The sanitized stationary pilot also exercised
IRS. Repository formatting, Python and the blocking clang-tidy
policy on affected units passed. A historical terminal stationary
v2 checkpoint was read and re-exported byte for byte. The original
scientific manifests and local exclusion file matched their hashes.
