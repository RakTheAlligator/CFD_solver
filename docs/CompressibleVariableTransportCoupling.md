# Coupled variable transport on a regular annulus

The pilot qualifies a short, forced axisymmetric Navier–Stokes trajectory on a regular off-axis QUAD annulus using the existing linear Euler reconstruction and Rusanov flux. The result extends the spatial transport verification in [CompressibleVariableTransportQualification.md](CompressibleVariableTransportQualification.md). It leaves the production discretization, options and restart formats unchanged.

## Reproduction and attribution

The mesh covers `0 <= x <= 1` and `0.3 <= r <= 1.3`. With `f = x(1-x)` and `g = (r²-0.09)(1.69-r²)`, the original fields are `rho = 1+x/5+r²/7`, `u = 0.4 f g`, `v = 0.25 r f g` and `T = 3+4.8 f² g`. The gas uses `gamma = 1.5` and `R = 1`. All convective walls are slip. Viscous walls are no-slip with `T = 3` on both radial walls and zero heat flux at the axial ends. The reference is stationary, with a prescribed cell-integrated forcing equal to the negative sum of the **analytical** Euler and viscous rates. Initial conditions are volume averages of the analytical conservative fields with measure `2πr dx dr`.

The temperature error compares the temperatures decoded from the computed and the analytical conservative cell averages. The cell RMS differences between the analytical decoded and exact primitive-average temperatures in the first layer are `1.12e-4` and `2.86e-5 K` for `N=8` and `16`. Against the point value at the meridional box midpoint, these differences are `2.24e-3` and `5.70e-4 K`. All regional RMS values use cell volumes as weights. The first layer contains cells incident on any boundary face. The fixed band selects cells whose meridional box midpoint is within `0.125 m` of any wall. The core excludes the first layer.

At `t = 1/1024 s` with SSP-RK2 and `dt = 1/65536 s`, the first-layer temperature RMS for constant Euler reconstruction rises from `3.45025e-4` to `3.70544e-4 K` on the two grids. The fixed-band RMS drops from `3.45025e-4` to `3.02345e-4 K`. The volume-weighted RMS values for the historical regions, quantities and time reproduce the archived baseline exactly.

The frozen residual is recorded by cell and conservative component as signed contributions from internal convection, boundary convection, the Euler radial geometry source, manufactured forcing and viscosity (including its hoop source). An owner-oriented analytical Euler flux integrated with `2πr ds` acts on the owner and neighbor with opposite signs. The Euler hoop term is `2π ∫ p dx dr` in the radial momentum equation. Two-panel nine-point quadrature along the faces and tensor quadrature in the cells are separate from the tested discretization. The sum of analytical face and hoop contributions is checked against the independently differentiated Euler divergence in each cell to `4e-12` after division by volume. The forcing is identical in each substitution and in the comparison.

Each integrated contribution `R` is projected at the initial cell mean to a temperature rate using
`[R_E - u R_mx - v R_mr + ((u²+v²)/2-c_v T) R_rho] / (rho c_v V)`.
The signed contributions are summed before forming the total norm. The individual RMS values measure error magnitude and can include cancellation in the total.

| Term | First-layer projected rate error at N=16 (K/s) | First-layer temperature RMS after replacing this term at N=16 (K) |
|---|---:|---:|
| Internal convective fluxes | 4.34147e-1 | 2.07209e-5 |
| Boundary convective fluxes | 8.1274e-4 | 3.70889e-4 |
| Euler hoop pressure source | 3.4291e-7 | 3.70545e-4 |
| Manufactured forcing | 0 | |
| Viscous terms | 2.21603e-2 | |
| Total, original trajectory | 4.38982e-1 | 3.70544e-4 |

Each trajectory substitution replaces one integrated term at every evaluation. The internal replacement uses the same increment with opposite signs in the two adjacent cells. Boundary and geometry replacements also adjust the signed balance ledger. The interior replacement reduces the fixed-band error to `1.5261e-5 K`. These results identify internal convection as the dominant mechanism on this witness and motivated changing only the Euler reconstruction in the active pilot. Analytical substitutions serve solely for diagnosis.

## Confirmation with linear Euler reconstruction

The confirmation retains Rusanov, the wall closures, the viscous tensor assembly, the thermal guard interval `[2, 5] K`, step bounds and SSP-RK2. The variable laws are `mu(T)=0.25(2T/3-1)` and `k(T)=0.5 T/3` in SI units. The constant laws are their values at `3 K`. The second compatible stationary field scales the two velocities by `0.7` and the temperature increment above `3 K` by `0.65`, and uses `rho = 1+x/6+r²/9`. It changes all conservative components while sharing the original polynomial family, boundaries and geometry.

| Transport and field | First-layer T RMS, N=8 / 16 / 32 (K) | Fixed-band T RMS (K) | Core T RMS (K) | Global energy density RMS (J/m³) |
|---|---|---|---|---|
| Constant, original | 7.019e-5 / 5.267e-5 / 2.706e-5 | 7.019e-5 / 5.173e-5 / 1.767e-5 | 7.277e-5 / 2.614e-5 / 7.383e-6 | 1.510e-4 / 7.754e-5 / 2.761e-5 |
| Variable, original | 6.998e-5 / 5.250e-5 / 2.702e-5 | 6.998e-5 / 5.129e-5 / 1.756e-5 | 7.164e-5 / 2.574e-5 / 7.274e-6 | 1.496e-4 / 7.704e-5 / 2.755e-5 |
| Variable, alternate | 4.518e-5 / 3.389e-5 / 1.738e-5 | 4.518e-5 / 3.303e-5 / 1.126e-5 | 4.564e-5 / 1.653e-5 / 4.644e-6 | 9.379e-5 / 4.819e-5 / 1.731e-5 |

The criteria were fixed before confirmation. Every column decreases under refinement. The largest signed integral balance defect over the four equations and all confirmed runs is `3.31e-15` in the respective fixture units, below the `2e-13` gate. No time steps reject. The maximum final temperature difference with a half step on `N=16` is `2.63e-10 K`, comfortably below 5% of the smallest thermal RMS on that grid. The existing constant-reduction control compares floating-point bits for the viscous and full rates, face fluxes, hoop source and step limits where the arithmetic agrees. It also checks fixed/reduced pilot histories and compares the short production history within `2e-14`.

The observed first-layer orders for the constant run are `0.41` and `0.96`. The experiment demonstrates error decrease on three resolutions and a negligible measured step-size effect, without establishing second-order accuracy near the walls. The qualification covers this regular annulus, these smooth fields and bounded affine laws. It leaves long-time coupling, the axis, mixed or distorted grids, open boundaries and other laws outside its scope.

## Reproduction

Configure with `-DBUILD_TESTING=ON -DBUILD_VERIFICATION=ON -DBUILD_RPA_PARAMETRIC_TESTS=OFF` and use the pinned toolchain described in the repository.

```sh
cmake --build <build> --target cfd_variable_transport_study
<build>/cfd_variable_transport_study controls
<build>/cfd_variable_transport_study coupled-split
<build>/cfd_variable_transport_study coupled-baseline
<build>/cfd_variable_transport_study coupled-linear
<build>/cfd_variable_transport_study coupled-variable
ctest --test-dir <build> -R '^axisymmetric_variable_transport_qualification$'
```

The [local evidence archive](../output/verification/ns9-coupled-ns10.XlvVnS9S/coupled/README.md) contains the raw signed CSVs, the analysis of the confirmation gates and the chronology of the method selection.
