# Colored sparse implicit pseudo-time on a regular annulus

The pilot qualifies the sparse direction on the same closed, regular off-axis annulus and manufactured forcing as the [constant](CompressibleSteadyViscousScaling.md) and [variable-transport](CompressibleSteadyVariableTransport.md) dense references. All paired runs use the same initial conservative means, full nonlinear residual, pseudo-time and damping schedule, and limit of three accepted updates per Jacobian. This report covers constant-state Rusanov convection, fitted affine viscous gradients and tensor-moment solid-wall closures.

## Preparation and reuse

The [Eigen scalar matrix pattern](../src/linear_algebra/EigenSparseMatrixPattern.cpp) and the pilot share a compressed-column initializer that retains structural zeros. Each operator keeps its own coefficient mapping. The CG and BiCGSTAB wrappers use diagonal and face coefficients from the scalar finite-volume system. NS-10 couples four conservative components across a wider stencil, and its matrix is nonsymmetric. The pilot uses Eigen's existing sparse LU with one symbolic analysis per pattern. The solve includes an independent true linear defect check.

The [Euler LU-SGS code](../src/compressible/pseudo_time/EulerLuSgs.cpp) prepares row couplings and reusable sweep buffers. Its [scalar Euler adapter](../src/compressible/pseudo_time/EulerScalarLuSgs.cpp) supplies first-neighbor frozen Rusanov entries. The viscous and variable-transport dependencies make that graph insufficient for the full derivative. A sweep would constitute a different linear solver or preconditioner. This study compares direct solves and tests exact numerical factor reuse after profiling.

The row graph combines these state inputs.

- Cell decoding, the pressure source and the imposed solid-wall Euler flux use the owner mean. Interior convection uses the owner and neighbor means.
- A fitted viscous interior face reads both cells' affine gradient fits. Each fit uses its own cell and the face-neighbor ring. The WLS metrics identify expansion to a second ring, which is included and checked against the number of prepared inputs.
- On a solid boundary, the pilot reads the actual tensor fit cell list from `AxisymmetricViscousWalls::moment_cells` and includes the owner fit. The viscous hoop source uses the owner fit. The manufactured source is fixed.
- The complete variable laws at interior faces, adiabatic walls and hoop points depend on those already included temperature inputs. The radial isothermal coefficients use prescribed wall temperatures. All four conservative inputs are retained wherever the graph permits a dependency, even if a coefficient vanishes at a particular state.

The transpose of the row graph identifies the residual cells changed by each input cell. Greedy coloring admits a group only when these sets are disjoint. The pilot checks that invariant after preparation. Four scalar colors per cell color perturb one conservative component at a time with the dense reference's component-scaled central step. Each Jacobian uses two full residuals per scalar color. The sparse path allocates no dense Jacobian or dense system matrix. The trial values live in a separate buffer until every perturbation succeeds.

## Local factorization with the original mass constraint

Let `A = I/dt - J`. The dense reference replaces the first mass equation by `g^T delta = 0`, with volume fractions on the density components. Materializing that global row in the sparse pattern would add a global coupling. The auxiliary matrix `B` instead replaces the first row by the first coordinate vector. It shares the local pattern of `J`. For `b'` formed from the true rate with entry zero cleared, solve

```text
B y = b'
B z = e_0
delta = y - z (g^T y)/(g^T z)
```

Rows other than zero of `B z` vanish, so the update solves the same remaining equations and satisfies the same mass constraint. The checked defect uses those true rows and the actual volume constraint. One factorization supplies both right-hand sides. The reference sparse method factors at every solve. A measured variant retains the numeric factors when the Jacobian generation and the positive pseudo-time step are both identical. A successful Jacobian refresh or a changed step invalidates reuse. The right-hand sides and acceptance residual are always current.

## Matrix and transaction verification

The 16-cell check compares every coefficient against ungrouped central differences on the initial and on a separate smooth admissible state. It repeats after swapping the numbering of a boundary corner and an interior cell. Both constant and full-slope variable transport have zero observed missing or differing coefficients. The graph contains 2,560 structural slots, of which 1,249 to 1,842 have a nonzero sampled value depending on state, ordering and law. The 14 cell colors reduce each small Jacobian from 128 to 112 residual evaluations. The matched sparse and dense constrained directions differ by at most `2.46e-14` in the scaled comparison.

Independent whole-direction central differences use four directions and three scaled amplitudes. Two directions perturb only energy in a corner or an interior cell, exercising wall and hoop transport. The diagnostic state and its perturbations keep the Rusanov speed selection and velocity-sign branches fixed. The maximum relative difference is `5.78e-8` in these directions. The pilot does not interpret central differences across a flux branch transition as smooth analytic derivatives.

An admissible base close to the transport interval triggers a rejected grouped perturbation at the first hoop point at approximately `1.999968 K`. A separate rejected update reaches `1.546912 K` at the same site. Each fails before any transport callback. The accepted field, rate and signed integrals, the last valid Jacobian, and its numeric factors are verified unchanged. An admissible update from those factors at the reduced step succeeds. Changing the step and successfully refreshing a Jacobian each force refactorization. The pilot reports a thermal failure of matrix construction to its caller. The qualified campaigns needed no reduced or subdivided perturbations.

## Matched timings and scaling

Each row uses three GCC Release repetitions and reports wall time including preparation at the common `1e-10` target. Paired order alternates. The archive separates preparation, nonlinear candidate reconstruction, perturbation assemblies, matrix update plus factorization and the checked solves. Each complete residual rebuilds the fitted physical gradients once. The Euler formulation here uses constant states. Direct solves have no Krylov iteration count.

| Transport | Cells | Dense median [range] (s) | Sparse median [range] (s) | Dense / sparse perturbation evaluations | Total speedup |
|---|---:|---|---|---:|---:|
| Constant | 64 | 0.2041 [0.2037–0.2094] | 0.06036 [0.06026–0.06036] | 2,048 / 544 | 3.38× |
| Constant | 144 | 1.0459 [1.0448–1.0500] | 0.14950 [0.14925–0.14981] | 4,608 / 576 | 7.00× |
| Variable, full slope | 64 | 0.2161 [0.2160–0.2272] | 0.06367 [0.06366–0.06376] | 2,048 / 544 | 3.39× |
| Variable, full slope | 144 | 1.3487 [1.3466–1.3502] | 0.18649 [0.18641–0.18713] | 5,760 / 720 | 7.23× |

Across both thresholds and all matched runs, the largest componentwise differences in the field, complete rate and signed balance totals are `9.77e-15`, `8.82e-13` and `1.32e-13` in fixture units. The methods have the same accepted iteration count in each pair. The tighter target is used for the wall-time ratios.

| Cells | Cell colors | Structural slots | Sparse matrices, trial values and graph (MiB) | Constant sparse median (s) | Full-slope sparse median (s) |
|---:|---:|---:|---:|---:|---:|
| 64 | 17 | 11,776 | 0.37 | 0.060 | 0.064 |
| 144 | 18 | 27,648 | 0.86 | 0.150 | 0.186 |
| 576 | 18 | 115,200 | 3.56 | 0.934 | 0.987 |
| 1,296 | 20 | 262,656 | 8.12 | 2.698 | 2.790 |

The 1,296-cell times use exact numerical factor reuse. All 576- and 1,296-cell runs reach the tightened threshold with zero incidental rejections and the signed balance and mass gates satisfied. These sizes establish convergence and conservation on this fixture. The dense endpoint comparison ends at 144 cells. At that common size the dense matrix storage lower bound is 7.59 MiB. The sparse 0.86 MiB column excludes factors, whose sampled fill at 144 cells is about 95,600 stored entries. At 1,296 cells the factors reach about 2.71 million entries. Peak RSS of the isolated sparse-only processes is about 21 MiB at 576 cells and 52 MiB at 1,296 cells, including the solver, meshes and factors.

At 1,296 cells, fill and factorization overtake colored residual assembly in the reference sparse profile. Retaining equal-shift factors reduces 14 numerical factorizations to 10 and the median total from `3.173` to `2.698 s` at constant transport, and from `3.252` to `2.790 s` at full slope. All paired endpoints coincide exactly. The time ranges are disjoint in both comparisons. Colored residual assembly again takes the largest share after reuse.

## Pressure-port qualification

The [pressure annulus](CompressibleSteadyAnnulusShear.md) adds one
open pair. Open traces for convection and molecular transport come from
the same residual evaluation. This includes every colored perturbation.
The projected owner uses the owner primitive polynomial and the actual
boundary trace. No solid moment list is queried at an open face.
Pressure fixes the absolute pressure level, so the shifted factorization
includes row zero and the right-hand side contains all continuity
components. The mass response solve is specific to the closed case.
The colored stencil, residual norms, candidate comparison and refresh
policy stay common. Incompatible candidates leave all accepted values
in place and the line search can retry. A failed Jacobian sample never
replaces an accepted matrix.

## User integration boundary

The shared stationary core now owns the iteration and residual arithmetic.
The verification driver still supplies the manufactured state and the
prescribed cell-integrated forcing. The 64-cell constant-transport replay
matches all archived non-timing columns and endpoint gaps. A test compares
the application-facing solver with the pilot at the first accepted step
and at convergence, including each accepted cell rate and signed balance.

The [experimental application mode](CompressibleSteadyAnnulus.md)
adds a distinct source-free closed annulus with constant transport.
The following describes the original qualification boundary.

The [case configuration](../src/configuration/EulerCase.cpp) declares the steady regime unsupported for the laminar model. The [laminar runner](../src/app/NavierStokesCase.cpp) consumes transient settings and initializes a physical-time continuation with its checkpoint history. The qualified sparse graph also requires the closed off-axis tensor wall configuration. There is no stationary laminar run contract that can currently enforce these restrictions or define its outputs independently of physical-time continuation. The qualified directions therefore remain in the verification pilot.

## Reproduction

```sh
cmake --build <build> --target cfd_steady_viscous_pilot
<build>/cfd_steady_viscous_pilot sparse-controls
for law in constant full; do
  for side in 8 12; do
    <build>/cfd_steady_viscous_pilot sparse-compare "$side" "$law"
  done
  <build>/cfd_steady_viscous_pilot sparse-only 24 "$law"
  <build>/cfd_steady_viscous_pilot sparse-factors 36 "$law"
done
ctest --test-dir <build> -R '^axisymmetric_steady_viscous_sparse$'
```

The [local evidence archive](../output/verification/ns10-sparse.TWerGwmp/README.md) contains the audited reuse decisions, protocol, raw CSVs, diagnostic traces, commands, timing dispersion and integrity checks.
