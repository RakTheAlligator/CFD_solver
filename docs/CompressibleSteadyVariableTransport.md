# Implicit viscous pseudo-time with variable molecular transport

The pilot qualifies the stationary discrete solution on a closed, regular off-axis annulus with the admissibility rules of [NS-9](CompressibleVariableTransportQualification.md). The full transport derivative is available and checked independently. Freezing the sampled coefficients in the direction also reaches the same root. The study found no repeatable cost advantage for freezing. The complete finite-difference direction is the reference for further pilot work.

## Fixture and nonlinear residual

The study uses the [stationary shear and logarithmic temperature witness](CompressibleSteadyViscousPilot.md) on 16 and 36 cells. The convective operator uses the same constant-state Rusanov reconstruction as the constant-transport steady witness. Each run starts from the same analytical conservative cell means with the energy density multiplied by `1.02`. The two radial walls prescribe `3 K` and `3.4 K`. The axial walls are adiabatic. The viscous wall velocities are zero.

The transport laws are `mu(T) = 0.25 [1+2s(T/3-1)]` and `k(T) = 0.5 [1+s(T/3-1)]` in SI units, with `s = 0.5` or `1`. Here `T/3` denotes the ratio to `3 K`. Both laws are evaluated only for finite temperatures in `[2,5] K`. The manufactured forcing integrates the independently differentiated Euler and viscous rates, using the product rule for both laws. It is fixed across all three trajectories for a given fixture. Setting the slopes to zero reproduces the constant-coefficient rates bit for bit and preserves the signed ledger over three updates. The frozen and complete directions give bitwise identical products in this reduction.

The nonlinear residual uses `mu(T)` and `k(T)` at their active quadrature sites in every accepted-state and candidate evaluation, including during explicit pseudo-time. At an interior face both coefficients use the common reconstructed temperature. At an isothermal wall they use the prescribed temperature. At an adiabatic wall only viscosity is sampled and the heat flux is zero. At each hoop quadrature point only viscosity is sampled at the reconstructed temperature. The two implicit variants reuse their Jacobians under the same three-update policy from the [constant study](CompressibleSteadyViscousScaling.md). Both use the complete residual for acceptance, backtracking and stopping.

## Independent checks of sensitivity and rejection

The frozen direction captures a positive coefficient at each active site of the accepted-state assembly. Perturbed states recompute the gradients, stress kinematics, wall data and hoop strain. They keep the captured coefficient at the corresponding site. In the complete direction they also recompute each coefficient. The difference contains, for example, the `(d mu/dT) delta(T)` term multiplying strain and the `(d k/dT) delta(T)` term multiplying the thermal gradient. The isothermal coefficients have zero derivative because the boundary temperature is prescribed. Their fluxes still respond to changes in the discrete gradients.

Whole-direction central differences independently check the matrix products in three scaled directions at three amplitudes. Both slopes pass on an admissible state with unchanged Rusanov and slip-wall branch selections. At full slope the maximum normalized matrix-product discrepancy is `6.02e-8`. Omitting the coefficient derivatives changes some products by up to `1.27%`. At a representative direction, separate viscosity and conductivity contributions have maxima of `2.440` and `1.633` in fixture rate units. Their sum recovers the complete coefficient contribution within a scaled `3.64e-12`. The trace covers all 48 internal-face samples, 16 isothermal samples, 16 adiabatic samples and 64 hoop samples on the 16-cell mesh. It checks nonzero internal and wall heat and traction, a nonzero hoop contribution and zero adiabatic heat.

The rejection probe injects a cold conservative candidate with positive density and thermal energy. Its first hoop sample is `1.546912 K`. The law guard rejects there before either transport callback is invoked. The accepted conservative field, complete rate and signed integrals are preserved. A genuine implicit update succeeds with the initial pseudo-time step divided by four and the coefficients reevaluated for the candidate. A failed perturbation also cannot supply a Jacobian column because the complete evaluation must succeed before that column is assigned.

## Matched convergence and cost

The maximum complete conservative rate must pass `1e-9` and then `1e-10`. The signed balance and relative mass drift must each stay below `2e-13`. The three Release repetitions rotate the explicit, complete and frozen methods. The explicit residual supplies a separately advanced discrete reference on every size and slope. All runs reach the tightened threshold with zero incidental rejections. The tight endpoints differ by at most `3.12e-11` per conservative component in the fixture units.

Each Jacobian contains 128 perturbation assemblies at 16 cells and 288 at 36 cells. Both variants require four Jacobians in each experiment. The frozen direction incurs one extra full evaluation per Jacobian to capture its coefficients. It saves callbacks in the perturbations. Measured end-to-end times include preparation and overlap in dispersion between the two variants. The extra capture is visible in the assembly count and the CSV's separate timing column.

| Cells and slope | Explicit updates / full rates | Complete updates / full rates | Frozen updates / full rates | Explicit median (s) | Complete median [range] (s) | Frozen median [range] (s) |
|---|---:|---:|---:|---:|---|---|
| 16, half | 4,357 / 4,358 | 11 / 524 | 10 / 527 | 0.2081 | 0.02570 [0.02528–0.02637] | 0.02538 [0.02532–0.02620] |
| 36, half | 10,007 / 10,008 | 11 / 1,164 | 11 / 1,168 | 1.0091 | 0.12047 [0.12033–0.12168] | 0.11915 [0.11713–0.12055] |
| 16, full | 4,944 / 4,945 | 11 / 524 | 10 / 527 | 0.2353 | 0.02587 [0.02581–0.02594] | 0.02592 [0.02589–0.02596] |
| 36, full | 11,524 / 11,525 | 11 / 1,164 | 11 / 1,168 | 1.1563 | 0.12249 [0.12153–0.12275] | 0.12243 [0.12232–0.12271] |

These results qualify the frozen direction as sufficient for the tested stationary solutions. The measured timings support using the complete direction for the next pilot because it uses the full dependence and avoids maintaining a coefficient snapshot in that path. The frozen variant remains available for comparison. The present evidence covers the closed, smooth regular annulus, two law slopes and two sizes. A larger targeted scaling test of a stencil-based direction or linear solve, including the same balance and rejection checks, is needed before proposing user integration.

## Reproduction

```sh
cmake --build <build> --target cfd_steady_viscous_pilot
<build>/cfd_steady_viscous_pilot variable-controls
for slope in half full; do
  <build>/cfd_steady_viscous_pilot variable-directions "$slope"
  for side in 4 6; do
    <build>/cfd_steady_viscous_pilot variable "$side" "$slope"
  done
done
ctest --test-dir <build> -R '^axisymmetric_steady_viscous_variable$'
```

The [local evidence archive](../output/verification/ns10-steady-scaling.Xccsbvzu/variable/README.md) contains the summary with medians and dispersion, the signed and direction checks and the reproducible command records.
