# Constant-transport implicit pseudo-time under refinement

This pilot refines the [previous stationary annulus](CompressibleSteadyViscousPilot.md) at fixed geometry, manufactured data, wall closures and constitutive coefficients. The explicit reference and both implicit directions evaluate the same complete nonlinear residual. The solution checks compare discrete roots and signed balances in the fixture's units.

## What the fresh direction costs

The original 16-cell witness reproduces 2,976 explicit steps and ten implicit steps at a maximum volume-normalized residual of at most `1e-10`. The latter evaluates the residual 1,291 times. One evaluation builds the initial residual, ten accept candidates and `10 × 2 × 64` supply the central differences. Each accepted candidate's residual becomes the next accepted residual. There is one dense partial-pivot LU per attempted implicit step. This solver uses direct factorization, so no linear iteration count applies.

In the first 16-cell instrumented run, the residual evaluations for the Jacobian take `0.05474 s` out of `0.05606 s` of iteration. Building the entire linearization takes `0.05486 s`, including those evaluations. The LU solve and checks take `0.00068 s`. The candidate evaluations take `0.00044 s`. Those categories establish that the dominant cost is repeated residual assembly for differentiation, rather than the direct solve in this range.

## Bounded Jacobian reuse

The lagged direction builds a central-difference Jacobian at the current accepted state. It uses that matrix for at most three accepted updates. Each new pseudo-time value gets a new diagonal shift and LU solve. The right-hand side and acceptance always use the full nonlinear residual. A rejected stale direction refreshes the matrix at the accepted state and tries the same step. A rejected fresh direction reduces pseudo-time with the historical factor of four. The mass constraint, convergence norm and acceptance criteria remain common. The benchmark retains the fully refreshed direction.

Cell decoding uses local conservative means. The Euler part uses adjacent owner/neighbor means and local wall and hoop terms. The viscous part combines the physical gradient fits at both cells of an interior face, with their face-neighbor stencils, and adds each cell's fitted hoop contribution. The tensor-wall closure uses wall-normal and tangential cell means at solid faces. The least-squares code can expand a deficient fit by one face-neighbor ring. The dense implementation does not assume a fixed stencil radius or introduce sparse dependencies. It retains two dense matrices and a factorization copy, or at least `3(4N)^2 × 8` bytes for `N` cells. Matrix construction applies `8N` complete residual evaluations per refresh. The update reduces the number of refreshes while keeping those scaling costs.

At a separate admissible state with nonzero normal velocity, three scaled directions and three perturbation amplitudes check the Jacobian against whole-direction central differences. The tests verify the sign of each normal velocity and the selected Rusanov wave-speed branch. The largest relative discrepancy is `3.71e-8`. A moved-state witness reuses a stored Jacobian without any residual assemblies. The lagged directional discrepancy is `1.45e-4`, and refreshing at the moved state recovers `2.68e-10`. The first diagnostic moved farther and crossed a numerical branch. The recorded differentiable witness uses a smaller displacement.

## Results on four sizes

Three Release repetitions per size rotate the run order. All methods start at the same conservative means with the same energy perturbation. Timings are process-local wall times, including fixture and per-method preparation in the table. Raw timings also separate preparation, initial and candidate rates, perturbations, Jacobian construction, solve, state update and rejected attempts. The eight-second explicit and twelve-second implicit per-run guards are wall-clock limits.

| Cells | Explicit median [range] (s) | Fresh median [range] (s) | Lagged median [range] (s) | Lagged updates / Jacobians / full rates | Lagged speedup over fresh |
|---:|---|---|---|---|---:|
| 16 | 0.1623 [0.1619–0.1624] | 0.0690 [0.0686–0.0691] | 0.0292 [0.0291–0.0292] | 10 / 4 / 523 | 2.36× |
| 36 | 0.6161 [0.6152–0.6196] | 0.2951 [0.2943–0.3053] | 0.1173 [0.1124–0.1228] | 11 / 4 / 1,164 | 2.52× |
| 64 | 1.8192 [1.7641–1.9388] | 1.0483 [0.9096–1.1878] | 0.4597 [0.3552–0.4658] | 11 / 4 / 2,060 | 2.28× |
| 144 | 8.0073 [8.0072–8.0074], stopped | 4.9653 [4.9528–4.9723] | 1.8197 [1.8187–1.8311] | 12 / 4 / 4,621 | 2.73× |

Both implicit directions reached `1e-10` in all runs. The two endpoints agree within the predeclared absolute `2e-7` per component. The two completed implicit and explicit histories on 16, 36 and 64 cells agree at both thresholds. At 144 cells two of three explicit runs reach the nominal `1e-9` threshold, and all hit the time guard before `1e-10`. At the tight target the lagged speedups over explicit are 5.56×, 5.25× and 3.96× from 16 to 64 cells. The 144-cell row compares the two implicit methods at the same target. The minimum tracked matrix storage is 96 KiB at 16 cells and 7.59 MiB at 144 cells. These measurements support the reuse policy in this pilot. They leave the dense cost at larger sizes as the next scaling constraint.

## Reproduction

```sh
cmake --build <build> --target cfd_steady_viscous_pilot
<build>/cfd_steady_viscous_pilot compare
<build>/cfd_steady_viscous_pilot directions
for side in 4 6 8 12; do
  <build>/cfd_steady_viscous_pilot scaling "$side"
done
ctest --test-dir <build> -R '^axisymmetric_steady_viscous_(pilot|scaling)$'
```

The [local evidence archive](../output/verification/ns10-steady-scaling.Xccsbvzu/constant/README.md) contains the profile preceding the change, raw comparisons and validation records.
