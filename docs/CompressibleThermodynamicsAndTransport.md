# Compressible thermodynamics and molecular transport

NS-2 extends the calorically perfect gas used by Euler and adds constant
molecular transport for future laminar Navier–Stokes operators. The
reference is d5420a3949ac96f919a462cb6bcb3c1b0b11884f. The
[NS-1 formulation](AxisymmetricCompressibleNavierStokes.md) and
[architecture](CompressibleNavierStokesArchitecture.md) remain the
contracts for axisymmetric integration, physical gradients and boundaries.

## State, gas parameters and units

The two independent gas parameters remain $\gamma>1$ and the specific
gas constant $R>0$ [J/(kg K)]. A thermally perfect ideal gas satisfies
$p=\rho RT$. The calorically perfect model additionally assumes
constant $c_v$ and $c_p$. The identity $h=e+p/\rho$ gives
$d h/dT=d e/dT+R$, so $c_p-c_v=R$. With $\gamma=c_p/c_v$,

$$
c_v=\frac{R}{\gamma-1},\qquad
c_p=c_v+R=\frac{\gamma R}{\gamma-1}.
$$

The energy datum remains the Euler datum $e=c_vT$. The calorically perfect
gas equations allow an arbitrary datum mathematically. Using a different
one here would change the interpretation of stored energies and
checkpoints. Velocity $u$ is meridional [m/s], pressure is absolute [Pa],
density is in kg/m³, and physical temperature is absolute [K].
[NACA Report 1135, thermodynamics and energy relations](https://www.grc.nasa.gov/WWW/K-12/airplane/Images/naca1135.pdf#page=6)
· [NASA Glenn, specific heats](https://www1.grc.nasa.gov/beginners-guide-to-aeronautics/specific-heat-cp-cv/)

| Quantity | Expression | Units |
| --- | --- | --- |
| Specific internal energy | $e=p/[(\gamma-1)\rho]=c_vT$ | J/kg |
| Specific kinetic energy | $K=(u_x^2+u_r^2)/2$ | J/kg |
| Specific total energy | $E=e+K$ | J/kg |
| Volumetric total energy | $\mathcal E=\rho E$ | J/m³ |
| Specific static enthalpy | $h=e+p/\rho=c_pT$ | J/kg |
| Specific total enthalpy | $H=h+K=E+p/\rho$ | J/kg |
| Sound speed | $a=\sqrt{\gamma p/\rho}$ | m/s |
| Specific heat capacities | $c_v$ and $c_p$ | J/(kg K) |

`ConservativeState` retains $(\rho,\rho u_x,\rho u_r,\mathcal E)$.
`PrimitiveState` retains $(\rho,u_x,u_r,p)$. `evaluate` still recovers
pressure from $(\gamma-1)(\mathcal E-\rho K)$ and returns the same
temperature, internal energy and sound-speed properties. The equation,
intermediate widths, order of operations and admissibility checks of
the original `properties`, `evaluate` and `to_conservative` functions
were retained. There is no new evaluation or member in these paths.
Many nondimensional verification fixtures explicitly pass $R=1$.
That is a declared normalization for those fixtures. Physical
temperature and transport in SI require $R$ in the matching units,
from the physical model of the case. The API has always required $R$;
the application default and any existing programmatic normalization
stay unchanged.
[Gas API](../include/cfd/compressible/state/CaloricallyPerfectGas.hpp)
· [Gas implementation](../src/compressible/state/CaloricallyPerfectGas.cpp)
· [Euler resolver](../src/configuration/EulerCase.cpp#L798-L801)

## New queries and constant transport

- `specific_heat_capacities()` derives and returns both capacities.
  Call it once during operator setup and store the result only where
  needed. Keeping only $\gamma,R$ in the gas preserves the size and
  construction constraints of historical Euler objects. A $\gamma,R$
  combination for which one capacity is unrepresentable can still
  support a historical Euler state evaluation. The new query reports
  the failure when an operator requests the capacities.
- `specific_enthalpies(primitive)` returns $h,H$ from validated
  primitive values. It evaluates $h=\gamma p/[(\gamma-1)\rho]$ with a
  wide product ratio, then adds $K$ from the same velocities.
  Subtracting kinetic energy is unnecessary when the input is
  primitive. If the caller starts with $U$, use the existing
  checked EOS conversion first. `ThermodynamicProperties` already
  supplies $T$. The physical gradient workspace in NS-3 can project
  $T$ at setup of a stage, without adding temperature storage to
  the public primitive or conservative fields.
- `ConstantMolecularTransport` owns $\mu$ [Pa s] and $k$ [W/(m K)] as
  its independent, constant values. Access is allocation-free. The
  model is independent of the EOS and accepts explicit $c_p$ for
  derived operations, so the operator can use the same prepared
  gas capacities at every cell. `kinematic_viscosity` computes
  $\nu=\mu/\rho$ and `thermal_diffusivity` computes the isobaric
  thermal diffusivity $\alpha=k/(\rho c_p)$ [m²/s]. Both change with
  density even under constant molecular coefficients. The coefficient
  for temperature diffusion at fixed density in the energy equation
  involves $k/(\rho c_v)$. Neither thermal coefficient alone bounds
  the coupled discrete spectral scale.
- `prandtl_number` returns $\Pr=\mu c_p/k$ when $k>0$.
  The alternative relation $k=\mu c_p/\Pr$ is valid for prescribed
  finite positive $\Pr$ and positive $\mu,c_p$. For NS-2 the
  $\mu,k$ interface directly controls isolated viscous and thermal
  verification. A separate $\mu,\Pr$ constructor adds no current
  consumer and would complicate the degenerate cases. Wind-US uses
  a specified laminar Prandtl number to determine conductivity with
  its viscosity model. That is a different parameterization of the
  same relation.
  [NASA Wind-US, molecular properties](https://www.grc.nasa.gov/WWW/winddocs/user/physical.html)

| Regime | $\nu$ | $\alpha$ | API value for $\Pr$ |
| --- | --- | --- | --- |
| Positive $\mu,k$ | Positive | Positive | Positive, dimensionless |
| Pure conduction, $\mu=0,k>0$ | Zero | Positive | Zero |
| Viscosity only, $\mu>0,k=0$ | Positive | Zero | No finite value |
| Both coefficients zero | Zero | Zero | Undefined |

Both $k=0$ cases return an empty optional, with coefficient accessors
available to distinguish the two regimes. These zero values enable
verification of separate operators. A nominal laminar fluid model
with stress and conduction uses positive coefficients. The future
Euler dispatch can omit the transport object entirely. The Stokes
bulk-viscosity hypothesis belongs to the stress law and adds no
coefficient to the current transport object. A future temperature-
dependent model can provide the same two local coefficients after
evaluating its own law. This requires neither inheritance nor an
EOS change.
[Transport API](../include/cfd/compressible/transport/ConstantMolecularTransport.hpp)

## Validation and numerical range contracts

Construction checks finite $\gamma>1,R>0$ in the gas and finite
$\mu,k\ge0$ in the transport. Each derived transport query checks the
physical denominators supplied to it, including in the degenerate
coefficient cases. Enthalpy checks finite velocities and finite
positive $\rho,p$ with the same primitive checks as the Euler closure.
The gas capacity and enthalpy queries report a runtime error when
their respective output cannot be represented as a positive finite
double. Derived transport rejects invalid arguments and reports a
range error on overflow or a positive value rounding to zero.
Representable subnormals are allowed. The implementation uses
extended-range intermediates for products and normalizes factors in
the product ratio when `long double` lacks the required exponent
range. No construction check depends on the state of a cell.
Successful evaluations use only scalar arithmetic and no dynamic
storage.

The exact capacity identities are not general floating-point
equalities. In particular $c_p-c_v$ can suffer cancellation near
$\gamma=1$, and the recovery of $e$ from $\mathcal E$ remains
ill-conditioned when kinetic energy dominates. Neither effect is
repaired by a density, pressure, energy or temperature floor.

For a reproducible example, $\gamma=1.5$, $R=250$ J/(kg K) gives
$c_v=500$ and $c_p=750$ J/(kg K). At $\rho=2$ kg/m³,
$T=320$ K and $(u_x,u_r)=(30,-40)$ m/s the pressure is 160,000 Pa,
$\mathcal E=322{,}500$ J/m³ and $(h,H)=(240{,}000,241{,}250)$ J/kg.
With $\mu=2^{-16}$ Pa s and $k=2^{-5}$ W/(m K) and a separate
transport fixture $c_p=1024$ J/(kg K), $\Pr=0.5$. Increasing
$\rho$ from 0.5 to 2 kg/m³ divides both diffusivities by four.
The transport fixture is independent of the preceding gas example.

## NS-3 handoff

The physical-gradient operator should borrow fixed geometry, own
optional per-stage physical work buffers, and own copies of the
validated gas and molecular models. Compute the heat capacities once
when needed. Gather unlimited physical velocity and temperature from
the EOS, independent of convective slope limiting and positivity
contraction. Pass checked molecular coefficients to the future
constitutive law. Measure the effect of replacing these constant
coefficients only when introducing a temperature-dependent model.
The incompressible apparatus continues to use its own constant
density and viscosity/diffusivity contracts. No change to its
operators is needed for this constitutive work.

## Verification and measured cost

GCC 15.2.0 Release built the full standard configuration with
BUILD_TESTING and BUILD_VERIFICATION enabled and parametric RPA
tests disabled. The eight targeted tests and all 90 registered
Release tests passed. The pinned Clang 23.1.7 ASan/UBSan build
passed the two constitutive suites, Euler fluxes, physical time
stepping and checkpoints. Pinned clang-format covered all maintained
C++ files, the Python syntax check covered 27 scripts, and GCC and
Clang compiled each affected header in isolation. The blocking
clang-tidy policy passed on the four changed C++ translation units.
Its advisory warnings were limited to the existing shared field
views, outside this change. The full sanitizer and whole-tree
clang-tidy checks were outside this qualification scope.

The Release comparison authenticated the archived baseline source
tree against d5420a3. On matched short public cases all five fluxes,
ForwardEulerLocal and Scalar LU-SGS reproduced the final VTU and v2
checkpoint bytes and the residual and balance CSVs. HLLC transient
and Scalar LU-SGS steady also produced identical final field and
checkpoint files when resumed in the new build from the historical
build's paused checkpoints. The JSON run counters compared equal
where present. Existing v1/v2 and initialization assertions were
also exercised by the checkpoint and application tests.

A point-operation probe with GCC Release interposed normal and
aligned C++ allocation operators, used varying state data and
reported the accumulated results. It ran nine rotating repeats of
450,000 work items on local P-core CPU 4. The gas, primitive,
conservative and combined evaluated types stayed 16, 32, 32 and
56 bytes, respectively. The transport object and each new value
pair use 16 bytes. The table gives median nanoseconds per work item
and the observed minimum and maximum. Successful model construction
and evaluations allocated zero times in the measured loops.

| Operation | Baseline [ns] | NS-2 [ns] |
| --- | ---: | ---: |
| Gas construction | 2.136 [2.128, 2.158] | 2.130 [2.120, 2.139] |
| Primitive-to-conservative and back | 158.664 [158.195, 161.909] | 149.645 [148.745, 150.123] |
| Molecular transport construction | — | 2.119 [2.115, 2.128] |
| Gas construction and heat capacities | — | 8.170 [8.163, 8.189] |
| Static and total enthalpy | — | 20.473 [20.116, 20.798] |
| Kinematic viscosity and thermal diffusivity | — | 7.086 [6.965, 7.138] |

The historical conversion checksums agreed bit for bit. An independent
exact-rational calculation of the binary64 inputs agreed within one
ulp for the sampled heat capacity, Prandtl number and total enthalpy.
The conversion timings are local to the two linked executables and
do not establish a solver speedup. The scaled product-ratio branch
for platforms with a narrow long double exponent range was not exercised on this workstation. The local proof archive under
output/verification/navier-stokes-transport.xIlUFFT7 contains the
reproduction scripts, ledgers, CTest logs, comparisons and integrity
manifests.
