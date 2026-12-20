# Implicit viscous pseudo-time on an annulus

The verification pilot compares explicit and implicit pseudo-time on the same forced constant-transport Navier–Stokes residual. Both methods reach the same discrete steady solution on a small, independent off-axis witness. This is a feasibility test of the update and its stopping criterion. It adds no implicit path to the user application.

## Witness and signed balance

The regular `4 × 4` QUAD mesh covers `0 <= x <= 1.2` and `0.65 <= r <= 1.45`. The manufactured primitives are

- `rho = 1` and `v = 0`
- `u = 0.9 x(1.2-x)(r-0.65)(1.45-r)`
- `T = 3 + 0.4 log(r/0.65)/log(1.45/0.65)`

The gas uses `gamma = 1.5` and `R = 1`. The constant coefficients are `mu = 0.18` and `k = 0.35` in SI units. The convective walls are slip. The viscous walls are no-slip with radial temperatures of `3 K` and `3.4 K` and axial adiabatic ends. The logarithmic temperature has zero analytical axisymmetric Laplacian and nonzero conductive flux at the two radial walls. The axial shear produces viscous traction and mechanical work in the interior.

The fixed source is minus the tensor-quadrature integral of the analytical Euler and viscous rates with the weight `2πr`. Opposite axial columns have analytically antisymmetric mass forcing. Each pair is made antisymmetric after verifying a roundoff-scale defect below `3e-15`, so the discrete closed problem has a fixed total mass. Both methods start from the analytical conservative volume means with the energy density multiplied by `1.02`. The comparison targets the **discrete** root, including the spatial truncation error. It uses neither the NS-9 thermal error reference nor a first-layer convergence gate.

The complete residual uses the existing constant Rusanov Euler assembly and the tensor viscous operator with their wall and hoop terms. The summed cell residual is compared to minus the integrated convective outflow, plus the Euler radial pressure term, viscous wall traction and work minus heat out, viscous hoop source and fixed forcing. The maximum absolute initial signed closure defect over the four equations is `1.65e-15`. The initially summed residual in conservative order is approximately `(0, -0.338740, 0.706808, -6.690994)` in the respective physical units. The initial maximum absolute volume-normalized rate is `3.30403`, with `2.40163` from the viscous operator alone. The reference run was obtained before implementing the implicit direction. At the tight discrete root the maximum viscous rate is `1.18448` and the summed axial wall traction is `-0.858713 N`.

## Discrete update

The Euler Scalar LU-SGS code linearizes a frozen first-order Rusanov contribution. Its blocks do not contain the viscous or thermal-wall derivatives required here. Residual smoothing changes an update direction without supplying those derivatives either. The prototype therefore reuses the full spatial assemblers and Eigen's dense partial-pivot LU. It keeps both the explicit reference and the implicit update bound to one residual definition.

Let `F(U) = R(U)/V` be the complete signed rate. Explicit pseudo-time starts with the fixed global step `0.8` times the production combined step estimate at CFL `0.3`, approximately `0.00169337 s` on this fixture. The implicit direction solves

```text
(I / Δτ - J(U)) δ = F(U)
J(U) = ∂F/∂U
```

Central differences of the complete residual include the convective, viscous, hoop and wall derivatives. Each perturbation uses `1e-5 max(1, |U_j|)` in the fixture's conservative component units. The manufactured source is in the residual with derivative zero. The first mass row of the direction system enforces `sum(V_K δrho_K) = 0`, rather than prescribing a cell density. Acceptance and stopping still check the complete nonlinear residual, including the corresponding cell mass equation.

The initial implicit step is 20 times the explicit step. It grows by a factor of four after acceptance, capped at five seconds of pseudo-time, and is divided by four after rejection. A candidate must pass the gas and viscous temperature checks and decrease the complete maximum rate. The trial field, signed balance and residual occupy a separate slot until acceptance. A deliberate negative-density proposal verifies preservation of the accepted field, rate and signed balance, then accepts a valid subsequent step. No production pseudo-time policy or checkpoint is involved.

## Convergence and measured cost

The stopping quantity is the maximum absolute conservative rate over cells and components, in the fixed fixture units. Each method crosses `1e-9` and then `1e-10`. Tightening changes the explicit solution by `2.05e-10` in componentwise maximum norm. The implicit run already crosses both thresholds in its tenth step.

| Threshold | Method | Accepted updates | Complete residual assemblies | Final rate | Median elapsed (s) |
|---|---|---:|---:|---:|---:|
| 1e-9 | Explicit | 2667 | 2668 | 9.985e-10 | 0.1220 |
| 1e-9 | Implicit | 10 | 1291 | 5.649e-11 | 0.0565 |
| 1e-10 | Explicit | 2976 | 2977 | 9.965e-11 | 0.1356 |
| 1e-10 | Implicit | 10 | 1291 | 5.649e-11 | 0.0565 |

The explicit and implicit solutions differ by at most `2.18e-10` at the nominal threshold and `1.29e-11` at the tighter one, against the predeclared absolute `2e-7` bound per component. At exit the signed closure defect is below `2e-15` and relative mass drift below `2.1e-16`. Both steady runs have zero incidental rejections. Conditioning and direct-solve checks pass with a minimum reciprocal condition estimate of `2.89e-5` and a maximum scaled linear defect of `1.23e-15`.

Seven GCC Release pairs alternate execution order. Per-pair wall-time speedups have medians of `2.13×` at the nominal threshold and `2.37×` at the tight threshold. At the nominal threshold the observed explicit times span `0.1189–0.1267 s` and implicit times `0.0556–0.0584 s`. The implicit median spent `0.0553 s` building ten Jacobians and `0.00065 s` on the LU and checks. The `1291` assemblies comprise one initial residual, ten accepted candidates and `2 × 64 × 10` perturbations. Timings cover residual evaluations and iteration through the requested threshold, with fixture, solver and buffer construction performed beforehand.

The dense direction uses quadratic matrix storage and cubic factorization in the number of conservative unknowns. Each new column uses two complete residual evaluations. The measured gain is specific to this tiny witness. The coupled NS-9 result supports investigating a variable-coefficient linearization as a separate experiment, with transport-temperature guards on both perturbations and candidates. Neither the variable-transport implicit path nor scalability has been qualified here.

## Reproduction

Use the pinned toolchain and configure with `-DBUILD_TESTING=ON -DBUILD_VERIFICATION=ON -DBUILD_RPA_PARAMETRIC_TESTS=OFF`.

```sh
cmake --build <build> --target cfd_steady_viscous_pilot
<build>/cfd_steady_viscous_pilot reference
<build>/cfd_steady_viscous_pilot compare
ctest --test-dir <build> -R '^axisymmetric_steady_viscous_pilot$'
```

The [local evidence archive](../output/verification/ns9-coupled-ns10.XlvVnS9S/stationary/README.md) contains the explicit-first reference, signed balance, convergence and timing CSVs and validation logs.
