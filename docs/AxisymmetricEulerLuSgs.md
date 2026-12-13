# Algebraic verification of axisymmetric Euler LU-SGS

Phase 1 uses the finite-volume operator and the steady solver at `f7b7e9d`.
The [experimental components](../verification/compressible/support/EulerLuSgs.hpp)
were first verified in the `euler_lusgs` test using small matrices and
instantaneous spatial assemblies. These phase-one results do not establish a
steady CFL limit. See the [phase-two prototype](AxisymmetricEulerSteadyLuSgs.md)
for experiments with nonlinear stationary iterations.

## Literature and scope

- Yoon and Jameson, *Lower-upper Symmetric-Gauss-Seidel Method for the Euler and
  Navier-Stokes Equations*, AIAA Journal 26(9), 1025–1026, 1988,
  [DOI 10.2514/3.10007](https://doi.org/10.2514/3.10007).
  The [NASA catalogue](https://ntrs.nasa.gov/citations/19890032530) identifies
  the reprint and has no download. The [author-deposited scan](https://www.researchgate.net/publication/4704604_Lowe-Upper_Symmetric-Gauss-Seidel_Method_for_the_Euler_and_Navier-Stokes_Equations)
  and the [earlier LU-SSOR NASA report](https://ntrs.nasa.gov/api/citations/19870007373/downloads/19870007373.pdf)
  give the structured-grid context: splitting the directional flux Jacobian
  using a bound on its spectrum allows a simple diagonal and paired sweeps.
  Below, the positive and negative halves are formed from cell-centred
  Rusanov derivatives on revolved faces.
- Sharov and Nakahashi, *Reordering of Hybrid Unstructured Grids for
  Lower-Upper Symmetric Gauss-Seidel Computations*, AIAA Journal 36(3),
  484–486, 1998, [DOI 10.2514/2.392](https://doi.org/10.2514/2.392).
  The [indexed abstract](https://cir.nii.ac.jp/crid/1362544420301950848) connects
  cell numbering to the hybrid-mesh sweeps. This study tests a reversal of the
  existing numbering and makes no claim about the paper's reordering algorithm.
- Chen and Wang, *Fast, Block Lower-Upper Symmetric Gauss–Seidel Scheme for
  Arbitrary Grids*, AIAA Journal 38(12), 2238–2245, 2000,
  [DOI 10.2514/2.914](https://doi.org/10.2514/2.914), [full text](https://cfd.ku.edu/papers/2000-AIAAJ.pdf).
  Equations (7), (15)–(19) and the block section distinguish a first-order
  implicit operator for a higher-order residual, the closed-surface
  cancellation in the scalar approximation, and retention of local blocks.
  Their block example uses Roe and can iterate over inner sweeps. Here there is
  one paired sweep of the explicitly specified Rusanov-based factorization.
- Huang et al., *Solid rocket booster internal flow analysis by highly accurate
  adaptive computational methods*, NASA CR-184141, 1991,
  [NASA catalogue](https://ntrs.nasa.gov/citations/19910011926).
  The [indexed Appendix A](https://ntrs.nasa.gov/api/citations/19910011926/downloads/19910011926.pdf#page=112)
  identifies extra Jacobians from axisymmetric source terms in an implicit
  formulation. The full report download did not render during this study.
  The rank-one block used below follows independently from the exact
  finite-volume pressure source on this project's revolved cells.

## Integrated equation and signs

Write $U=(\rho,m_x,m_r,E_v)^T$, where $E_v=\rho E$ is total energy per
volume. In the [spatial assembly](../src/compressible/spatial/AxisymmetricEulerSpatialOperator.cpp),
$R_i$ adds the integrated geometric and prescribed sources and subtracts
outward fluxes. For a face oriented out of owner $i$ into neighbor $j$,
$R_i\mathrel{-}=S_f\widehat F_f$ and $R_j\mathrel{+}=S_f\widehat F_f$,
where $S_f$ is the surface area of revolution. The volumetric residual
$R_i/V_i$ is a rate of change of the cell mean.

Backward Euler in local pseudo-time satisfies
$V_i\delta U_i/\Delta\tau_i=R_i(U+\delta U)$. Expanding the right-hand side
at the accepted state gives

```math
(M_\tau-J_R)\delta U=R(U),\qquad
M_{\tau,ii}=(V_i/\Delta\tau_i) I_4,\qquad
J_R=\partial R/\partial U .
```

The four entries of $R_i$ have units kg/s, N, N, and J/s. Multiplication by
$V_i/\Delta\tau_i$ in m³/s maps a conservative-density increment to those
units. A flux Jacobian maps conservative units to flux per m². Its entry
$k,\ell$ has units $[F_k]/[U_\ell]$, and multiplication by $S_f$ produces
the units of $J_R$. Off-diagonal entries mixing mass, momentum, and
energy generally have different units, even though flux-Jacobian eigenvalues
in a consistent basis are speeds. A consistently scaled $J_R/V_i$ would
require both the mass matrix and the right-hand side to be scaled by the
same $V_i$. The experimental linear algebra uses the integrated system.

The existing [steady solver](../src/compressible/solvers/AxisymmetricEulerSteadySolver.cpp)
uses $V_i/\Delta\tau_i=\sum_f S_f\lambda_f/C$ with pseudo-CFL $C$.
Without IRS the direction is $M_\tau^{-1}R$. IRS smooths the integrated
right-hand side before that local multiplication. LU-SGS instead approximates
the inverse of an operator with neighbor blocks. Its direction is
$P^{-1}R$; the proposed candidate is $U+\alpha P^{-1}R$ with one global
factor $\alpha$. For any invertible $P$, the zero direction corresponds to
$R=0$. Changes to the implicit operator need not change the root being
sought, the raw residual, or monitoring. See the existing
[steady residual contract](AxisymmetricEulerSteadyReconstruction.md),
[IRS integration](EulerResidualSmoothing.md) and
[exact-continuation contract](EulerContinuationCheckpoint.md).

## Physical Euler flux Jacobian

For the project's calorically perfect gas, put $g=\gamma-1$,
$u=m_x/\rho$, $v=m_r/\rho$, $w=n_xu+n_rv$, and define

```math
p=g\left(E_v-\frac{m_x^2+m_r^2}{2\rho}\right),\quad
H=\frac{E_v+p}{\rho},\quad a^2=\gamma p/\rho,\quad
F_n=(\rho w,m_x w+p n_x,m_r w+p n_r,(E_v+p)w)^T .
```

The normal is an arbitrary **unit** vector in the meridional plane; the
production contract uses a separate area. A non-unit vector in the analytic
formula scales all eigenvalues for the corresponding unit vector by its
length, including the acoustic offsets. In conservative coordinates,

```math
\begin{aligned}
du &= (dm_x-u\,d\rho)/\rho, & dv&=(dm_r-v\,d\rho)/\rho,\\
dw &=(-w\,d\rho+n_xdm_x+n_rdm_r)/\rho,
&dH&=(dE_v+dp-H\,d\rho)/\rho,\\
p_U&=(d_0,d_x,d_r,g),&
d_0&=g(u^2+v^2)/2,\quad d_x=-gu,\quad d_r=-gv .
\end{aligned}
```

Differentiating the four flux products gives the full matrix $A_n$:

```math
A_n=\begin{pmatrix}
0 & n_x & n_r & 0\\
-u w+n_x d_0 & w+u n_x+n_x d_x & u n_r+n_x d_r & g n_x\\
-v w+n_r d_0 & v n_x+n_r d_x & w+v n_r+n_r d_r & g n_r\\
w(d_0-H) & H n_x+w d_x & H n_r+w d_r & \gamma w
\end{pmatrix}.
```

At an admissible state the change of variables to $(\rho,w,t,p)$, with
$t=-n_r u+n_x v$, is invertible. In these variables the similar
directional quasilinear matrix is

~~~math
w I+\begin{pmatrix}
0&\rho&0&0\\
0&0&0&1/\rho\\
0&0&0&0\\
0&\gamma p&0&0
\end{pmatrix}.
~~~

Its characteristic polynomial is
$(w-\lambda)^2[(w-\lambda)^2-a^2]$, which gives $w-a,w,w,w+a$.
The implementation applies the differential product rules and evaluates gas
properties through `CaloricallyPerfectGas::evaluate`.

## Rusanov and the internal face blocks

Let $q_f=U_R-U_L$ and
$\lambda_f=\max(|w_L|+a_L,|w_R|+a_R)$, using the production Rusanov
definition. Freezing the speed gives

```math
B_L=\tfrac12(A_n(U_L)+\lambda_f I),\qquad
B_R=\tfrac12(A_n(U_R)-\lambda_f I).
```

For the exact derivative, replace $B_k$ by
$B_k-\tfrac12 q_f\otimes(\partial\lambda_f/\partial U_k)$.
On a strictly active side with $w\ne0$,
$d\lambda_f=\mathrm{sign}(w)\,dw+\tfrac{a}{2}(dp/p-d\rho/\rho)$.
The inactive side has zero speed derivative. At a tie or active $w=0$
there need not be a derivative when $q_f\ne0$. At equal states the speed
is locally Lipschitz and the term due to varying the speed multiplies
a perturbed jump. That product is second order in the perturbation, so the
frozen formula gives the true first derivative there even at a speed tie.

For $M_\tau-J_R$, the four face contributions are

```math
\begin{array}{c|cc}
 & i & j\\ \hline
i & +S_f B_L & +S_f B_R\\
j & -S_f B_L & -S_f B_R
\end{array}.
```

Each block column sums to zero, for every perturbation. Using the neighbor's
outward normal and swapping the states reverses the signed flux, then
reproduces the same physical blocks after swapping cell labels. This
conservation statement applies to the shared residual and face derivatives.
An individual local pseudo-time update or an approximate solve need not
conserve the volume-weighted totals along its iteration trajectory.

## Radial pressure source and the axis

For constant reconstruction $S_i=G_i p_i e_r$, where $e_r=(0,0,1,0)^T$
and $G_i=2\pi A_i$ with $A_i$ the meridional cell area. In the implicit
equation the source contributes the local block $-G_i e_r p_U$. A source
specified independently of the solution, such as the usual stationary MMS
forcing, has derivative zero. The source remains in the raw residual for
both explicit and implicit treatments. No source stencil crosses a face in
this constant-state approximation.

Let $r_f$ be the face midpoint radius and $\ell_f$ its meridional length.
The [geometry object](../include/cfd/geometry/AxisymmetricGeometry.hpp)
sets $S_f=2\pi r_f\ell_f$ for straight faces. With the outward normal for
each cell, the divergence theorem applied to $r e_x$ and $r e_r$ gives

```math
\sum_{f\in\partial i} S_f n_f
=2\pi\int_{A_i}\left(\partial_x r,\partial_r r\right)dA=(0,G_i).
```

Since $A_n$ is linear in $n$, the central own-state Jacobian summed over
a complete set of Rusanov faces is $\tfrac12 G_i A_{(0,1)}$. Its Cartesian
counterpart vanishes on a closed cell. The source is not equal to that half
block. For a common perturbation on both sides, the two halves of each
flux derivative add, and dissipation cancels. At a uniform axial state
($v=0$), $A_{(0,1)}\delta U=(\delta m_r,u\delta m_r,\delta p,H\delta m_r)^T$.
For a uniform perturbation with $\delta m_r=0$ compatible with the boundary
data, the pressure change in the radial flux cancels the source exactly.
This result concerns the assembled rows, including neighbors and the
boundary closure. It does not imply cancellation in the own-cell block.
With Farfield data held fixed, a uniform pressure perturbation is generally
not compatible with that exterior. The balance test therefore uses
transmissive ends and a tangent wall.

Axis faces have $S_f=0$ and contribute neither flux nor speed. The
integrated source coefficient and face areas stay regular at the axis.
$G_i/V_i=1/\bar r_i$, with $\bar r_i$ the meridional centroid radius,
can grow for a thin first ring. The thickness can make the source important
relative to the mass and flux blocks. In the test fixtures the maximum is
$4\,\mathrm{m}^{-1}$ and $75\,\mathrm{m}^{-1}$, respectively. The
normalized ratio is a diagnostic only; the assembly needs no explicit
$1/r$ evaluation. Conditioning of the *combined*, locally scaled block
remains relevant: the pressure row also couples to energy and to axial
momentum, even when the radial base velocity vanishes.

## Boundary contributions

The implicit terms below refer to the increment equation only. The physical
closures, their wave bounds in $M_\tau$ and candidate compatibility
checks come from the existing spatial assembly. Analytic branches assume
admissible states and an open neighborhood within the stated regime.

| Closure | Contribution to the first prototype | Exact derivative or possible refinement |
| --- | --- | --- |
| Axis | Skip the zero-area face before any normalization. | Identically zero integrated contribution. |
| SlipWall | Include the tangent derivative on a tangential base. For a non-tangential state, start with an explicitly omitted derivative until an off-tangent approximation is verified. | The exact wall law is $p_w(p,\rho,w,a)$ with separate shock and expansion branches and a vacuum limit. Differentiate that same law if qualification needs it. |
| Farfield | Keep the exact normal Riemann flux and its speed in the raw assembly. Use an explicit boundary in the increment equation ($B_{ii}=0$ for that face). This is the boundary treatment exercised in the spectral tests. | A fixed exterior is already part of the physical closure and does not freeze its numerical flux. Exact differentiation would require the sampled star state, its pressure sensitivity and the active wave regime. A cheap alternative is the owner block of a frozen-speed approximate flux with fixed exterior, or a scalar acoustic diagonal. Both require separate verification and differ from the raw derivative. |
| Transmissive | Include $S_f A_n(U_i)$. Both traces use $U_i$, so the numerical flux equals the physical flux and no independent ghost increment is omitted. | Exact on the constant-state path. |
| TotalConditionsInlet | Explicit in the increment equation. | Fixed $p_0,T_0$ and direction still leave the trace dependent on the outgoing invariant and admissible subsonic branch. |
| MassFlowInlet | Explicit in the increment equation. | Prescribed mass flow divided by the fixed boundary group area, $T_0$, direction and the outgoing invariant determine a trace. A frozen trace drops this sensitivity. Fixed areas do not introduce new cross-cell unknowns. |
| SupersonicInlet | Zero derivative on the compatible branch. | The full imposed primitive state is fixed; compatibility of the interior and prescribed regimes still applies. |
| PressureOutlet | Explicit for the initial prototype. | Subsonic imposed pressure and interior characteristic data give a dependent trace. The branch at $w\ge a$ extrapolates the interior and has the physical Jacobian away from the switch. Incompatible backflow remains a boundary error. |
| SupersonicOutlet | Include $S_f A_n(U_i)$ on the compatible outgoing branch. | Exact for interior extrapolation, away from the sonic regime threshold. |

For a tangent SlipWall state the compression and expansion formulas both
give $dp_w=dp+\rho a\,dw$ at $w=0$. In compression this is the linear
part of $p+\rho w[k w+\sqrt{a^2+(kw)^2}]$ with $k=(\gamma+1)/4$.
In expansion it is the derivative of
$p(1+(\gamma-1)w/(2a))^{2\gamma/(\gamma-1)}$.
The boundary Jacobian is the column $(0,n_x,n_r,0)^T$ times
$p_U+\rho a w_U$. The test compares this derivative to the exact wall
routine using positive and negative perturbations. For Farfield the
[Riemann solver documentation](AxisymmetricEulerFarfield.md) and
[stationary MMS results](AxisymmetricEulerSteadyConvergence.md) explain why
a repeated nonlinear boundary solve in each neighbor product is undesirable.
There are no such solves in the two sweeps here. Exact Farfield evaluations
do appear in the small finite-difference **reference** matrix.

## Scalar and block factorization

Split the chosen implicit operator $A=M_\tau-J_{\mathrm{approx}}=D+L+U^+$,
with strict lower and upper parts $L,U^+$ in the selected cell numbering.
The superscript distinguishes the upper part from the conservative state.
Given right-hand side $b=R$,

```math
\begin{aligned}
P&=(D+L)D^{-1}(D+U^+)=A+LD^{-1}U^+,\\
y_i&=D_i^{-1}\left(b_i-\sum_{j<i}L_{ij}y_j\right),\\
x_i&=y_i-D_i^{-1}\sum_{j>i}U^+_{ij}x_j .
\end{aligned}
```

The forward equation is $(D+L)y=b$; the backward equation is
$(D+U^+)x=D y$. With all $D_i$ invertible, these give $P x=b$.
The $LD^{-1}U^+$ term measures the factorization error independently of
any flux or source approximation used to build $A$. Local partial-pivot LU
factors implement all block solves, with no explicit inverse.
The experimental constructor rejects invalid couplings, nonfinite factors
and zero pivots. A valid input vector uses the original cell ordering and
contains a finite entry per cell. Finite, nonzero pivots alone do not ensure
well-conditioned solves.

The Cartesian scalar simplification follows if the central own-state
Jacobian is the same linear function of the normal on a complete closed
surface, with frozen speeds and compatible boundary contributions. The
remaining diagonal is $(V_i/\Delta\tau_i+\tfrac12\sum_f S_f\lambda_f)I$.
For the axisymmetric probe, the scalar reference instead **models** the
diagonal as $M_{\tau,ii}+\tfrac12\sum_{f\in\mathrm{internal,wall}} S_f\lambda_f I$
and uses the same explicit internal off-diagonal blocks as the block
variants. At the tangent wall, $\lambda_f=a$. Both the central own-state
flux terms and the source derivatives are dropped from this scalar diagonal;
Farfield contributes through $M_\tau$ only.

The block variants retain their local flux blocks and test the source both
explicitly and implicitly. This retains cross-component couplings and
permits a consistent pressure linearization near the axis. The larger
preparation and local solve cost buys a closer approximation of the chosen
first-order operator. Closeness alone does not determine the iteration
spectrum at a given step; the data below show both advantages and drawbacks.

## Independent verification

[Jacobian and sweep tests](../tests/compressible/EulerLuSgsTests.cpp) use four gas
states with $\gamma=1.21,\ 1.4,\ 1.67$, different gas constants, pressures
and densities spanning several scales. The test includes a rest state,
oblique normals, nonzero axial and radial speeds, and subsonic and supersonic
normal Mach numbers. Perturbation scales are
$s=(\rho,\rho a,\rho a,\rho a^2)^T$. The reported flux-Jacobian error is
$\|\operatorname{diag}(a s)^{-1}(A_\mathrm{fd}-A_n)
\operatorname{diag}(s)\|_{\max}$. The acceptance check combines a bound
on this dimensionless absolute error with a bound relative to the largest
dimensionless entry, and requires a reduction as the perturbations shrink.
The numerical flux evaluator also checks a direct multi-component
Jacobian-vector product. Both perturbations go through the gas
admissibility checks.

| Dimensionless centred step | Maximum physical-flux Jacobian error |
| ---: | ---: |
| $2.0\,10^{-3}$ | $1.543\,10^{-3}$ |
| $5.0\,10^{-4}$ | $9.643\,10^{-5}$ |
| $1.25\,10^{-4}$ | $6.027\,10^{-6}$ |
| $1.0\,10^{-6}$ | $5.985\,10^{-8}$ |

The first two reductions are factors of approximately 16 for a factor
of four in step. Cancellation affects the smallest step, especially in
the low-density, high-Mach state with kinetic energy large relative to
the acoustic energy scale. The maximum independent Jacobian-vector
error is $1.330\,10^{-7}$ in the same flux scales. The characteristic
polynomial is also tested away from and at the analytically predicted roots
in an acoustic-scaled basis.

For a nonzero conservative jump in each orientation, the frozen-flux
reference evaluates the production physical fluxes and constructs the
numerical flux with the central-state speed kept fixed. A separate
reference uses the full live Rusanov function and exercises both active
sides of the speed maximum. The corresponding frozen and live matrices
differ appreciably with these test states. Reversal of owner, neighbor and
normal gives identical reordered blocks, and the sums of both signed
internal block columns vanish exactly. At step $10^{-6}$, the maximum
entry errors of the frozen, live and integrated signed-face matrices are
$4.46\,10^{-10},\,3.53\,10^{-10},\,7.41\,10^{-10}$, respectively, with
order-one scales. Errors for the tangent wall and integrated pressure
source are $8.42\,10^{-11}$ and $1.34\,10^{-10}$.

An artificial three-block nonsymmetric system tests lower-only and paired
sweeps independently against dense pivoted solves. Its data include
noncommuting blocks, missing couplings and repeated couplings to the same
neighbor. The same test checks two matrices assembled on Euler meshes.
It forms $P$ independently, verifies $P-A=LD^{-1}U^+$, solves the two
triangular systems as dense systems, and computes the exact solution of
$A x=b$ separately. All norms in this table are Euclidean or Frobenius
in these order-one test coordinates. The two mesh rows use $C=2$, the
source-implicit block pair and natural ordering.

| System | Forward difference | Backward difference | $\|Px-b\|/\|b\|$ | $\|Ax-b\|/\|b\|$ | $\|P-A\|/\|A\|$ | $\|x-A^{-1}b\|$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Artificial | $2.78\,10^{-17}$ | $6.24\,10^{-17}$ | $1.33\,10^{-16}$ | 0.0527 | 0.0388 | 0.0261 |
| QUAD | $1.57\,10^{-16}$ | $1.16\,10^{-16}$ | $2.20\,10^{-16}$ | 0.0271 | 0.0424 | 0.0208 |
| Thin skewed hybrid | $2.37\,10^{-15}$ | $4.09\,10^{-15}$ | $1.66\,10^{-16}$ | 0.0769 | 0.1201 | 0.6321 |

The [mesh test](../tests/compressible/EulerLuSgsSpectrum.cpp) checks the signed geometric
identity and assembles all nonzero internal and boundary faces. With
transmissive ends, a common unit pressure increment gives
$\|J_{\mathrm{approx}}\delta U\|_2=1.76\,10^{-15}$ on QUAD and
$2.97\,10^{-15}$ on hybrid; the independent production finite differences
give $1.89\,10^{-10}$ and $3.56\,10^{-10}$. A common mixed
density, axial momentum and energy perturbation also preserves the
equilibrium. Omitting the source derivative alone gives a pressure
perturbation residual norm of 2.57 and 3.11 in the two fixtures.
The full assembled Jacobians agree with the centred differences of the raw
transmissive operator to relative Frobenius errors of $7.85\,10^{-7}$
and $7.61\,10^{-7}$. Rusanov speed ties at individual faces can leave a
first-order finite-difference remainder at the uniform state even when
the first derivative exists. Two steps check the resolution of the raw
Jacobian used in the mesh tests.

## Local spectrum

For $R(U_*)=0$ the derivative of the formal iteration
$U\mapsto U+\alpha P(U)^{-1}R(U)$, at fixed $\alpha$, is

~~~math
G=I+\alpha P(U_*)^{-1}J_R(U_*).
~~~

The sign follows from the additive increment and the source-minus-flux
convention. Even if $P$ changes with state, its first-order variation
multiplies the zero residual at $U_*$. The raw $J_R$ is obtained by
centred differences of the production constant-state assembly, with
$\gamma=1.4,\rho=1,u=0.35,v=0,p=1$ and fixed matching Farfield data on
the axial ends. The outer wall is tangential and the inner boundary is the
axis. There is no prescribed MMS forcing. The dimensions are 24 and 32:
six rectangular cells and eight hybrid cells on 3-by-2 unit-tube layouts.
The hybrid splits the first axial column into triangles, moves the middle
radial interface from 0.5 to 0.04 and shifts the interior axial grid lines
by $0.1r$.

For each case, the implemented sweeps act on every column of $J_R$. A
dense eigensolver operates on the resulting small $P^{-1}J_R$, and its
eigenvalues $\mu_k$ give $\rho(G)=\max_k|1+\alpha\mu_k|$. Reversal
changes the sweep order and keeps the raw matrix in the same physical cell
basis. The table gives natural / reversed order at $\alpha=1$; the
state and raw residual are identical for the three columns.

| Mesh | $C$ | Scalar | Block, source explicit | Block, source implicit |
| --- | ---: | ---: | ---: | ---: |
| QUAD | 0.5 | 0.985559 / 0.985545 | 0.984952 / 0.984941 | 0.984952 / 0.984941 |
| QUAD | 2 | 0.951720 / 0.951288 | 0.944286 / 0.944164 | 0.944286 / 0.944164 |
| QUAD | 8 | 0.892703 / 0.888778 | 1.365876 / 1.481525 | 1.245398 / 1.452518 |
| Thin skewed hybrid | 0.5 | 0.985747 / 0.985680 | 0.985216 / 0.985148 | 0.985216 / 0.985148 |
| Thin skewed hybrid | 2 | 0.953467 / 0.951886 | 0.947378 / 0.945844 | 0.947378 / 0.945844 |
| Thin skewed hybrid | 8 | 0.902563 / 0.893545 | 2.066410 / 2.179468 | 2.229217 / 2.317511 |

At $C=8,\alpha=1/2$, all the block radii are below 1 on these
fixtures (0.925–0.936). The three approximations behave differently at high
pseudo-CFL and the results are sensitive to the order and geometry. Including
the source Jacobian restores the compatible pressure balance and need not
improve spectral damping: the large-step radius decreases on QUAD and
increases on hybrid. No inference is made here about which modes become
limiting on the stationary MMS. The explicit Farfield contribution in the
preconditioner is common to the compared variants. Its isolated effect is
not identified by this experiment. Spectral radii here give local
asymptotic information for a fixed iteration. They do not measure nonnormal
transient growth, nonlinear admissibility, convergence on a nonuniform
state, or runtime.

## Data layout and cost model

The mesh already owns contiguous face adjacency and meridional geometry;
axisymmetric geometry owns areas of revolution, source coefficients and
volumes. A first-order stencil needs only internal face IDs, the adjacent
cell IDs or the existing face adjacency, and a lower/upper split by
neighbor number. Connectivity and geometry can be prepared once. States,
wave bounds and diagonal factors have to be refreshed at an accepted state.
There is one forward and one reverse pass over the existing numbering.
The forward result and final increment can share an array because the
backward pass only reads already finalized upper neighbors. A pair of
sweeps visits each directed coupling once.

The following figures count double or 64-bit index payloads. Allocator,
container and Eigen alignment overhead are separate. Existing arrays can
be borrowed without duplicating them.

| Data | Estimated payload | Lifetime/use |
| --- | ---: | --- |
| Face metrics $S_f,n_x,n_r$ | 24 B/face | Invariant; derive from existing geometry or cache once. |
| Cell geometry $V_i,G_i$ | 16 B/cell | Invariant; already owned by the geometry. |
| Neighbor face references | 16 B/internal face | Two 64-bit references, plus row offsets and lower/upper split, about 16 B/cell. Storing both face and cell IDs doubles the reference payload. |
| Face speed | 8 B/internal face | Frozen per accepted state, one value shared by both directions. |
| Local thermodynamic data | about 40–48 B/cell | For example $u,v,H,a,p$ plus optional inverse density; some can be read from available caches or derived during preparation. Conservative state is 32 B/cell and already exists. |
| Scalar diagonal | 8 B/cell | One factor per cell; each local solve scales four entries. |
| Factored $4\times4$ diagonal | 128 B/cell plus pivots and bookkeeping | Four 32-bit pivot indices are 16 B; actual object storage depends on Eigen and alignment. No separately stored inverse or need to retain the unfactored block. |
| Explicit off-diagonal blocks | 256 B/internal face plus indices and padding | Both 128-byte directions. The verification path uses explicit blocks to keep inspection simple. |
| In-place forward/final increment | 32 B/cell | Plus fixed-size temporaries per active row. |

Scalar with stored off-diagonal blocks would cost the same off-diagonal
bytes as block LU-SGS; the scalar diagonal alone saves the local
factorization and triangular solves. For either method the option to
evaluate off-diagonal products from cached scalars saves the wide
per-face loads. Use the same signed combination of $A_n z$ and
$\lambda_f z$ as in the dense blocks. The physical product can be evaluated
from $dw$ and $dp$ by the flux differential above, without materializing a
matrix or evaluating an EOS or boundary callback in the sweep. The current
check uses explicit blocks and no dynamic allocations in either sweep.
The storage and arithmetic trade-off is an estimate; no timing claim
or renumbering optimization is made.

## Reproduction and limits

Use the project's [pinned installations and build configurations](QualityTooling.md).
From the repository root, configure the usual GCC Release and Clang
sanitizer build directories and select the LU-SGS target.

~~~bash
source tools/quality-versions.sh
quality_python_paths
configure_lusgs() {
    "$cmake_dir/bin/cmake" -S . -B "$1" -G Ninja \
        -DCMAKE_MAKE_PROGRAM="$ninja_dir/ninja" \
        -DPython3_EXECUTABLE="$cad_dir/python" \
        -DBUILD_TESTING=ON -DBUILD_VERIFICATION=ON \
        -DBUILD_RPA_PARAMETRIC_TESTS=OFF "${@:2}"
}
configure_lusgs "$quality_dir/build/gcc-release" \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER="$(command -v g++)"
configure_lusgs "$quality_dir/build/clang-sanitizers" \
    -DCMAKE_BUILD_TYPE=Debug -DCMAKE_CXX_COMPILER="$llvm_dir/bin/clang++" \
    '-DCMAKE_CXX_FLAGS=-fsanitize=address,undefined -fno-omit-frame-pointer' \
    -DCMAKE_EXE_LINKER_FLAGS=-fsanitize=address,undefined

"$cmake_dir/bin/cmake" --build "$quality_dir/build/gcc-release" \
    --target cfd_euler_lusgs_tests --parallel 3
timeout --kill-after=.5s 10s "$cmake_dir/bin/ctest" \
    --test-dir "$quality_dir/build/gcc-release" -V -R '^euler_lusgs$'

"$cmake_dir/bin/cmake" --build "$quality_dir/build/clang-sanitizers" \
    --target cfd_euler_lusgs_tests --parallel 3
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 \
UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1 \
ASAN_SYMBOLIZER_PATH="$llvm_dir/bin/llvm-symbolizer" \
timeout --kill-after=.5s 10s "$cmake_dir/bin/ctest" \
    --test-dir "$quality_dir/build/clang-sanitizers" -V -R '^euler_lusgs$'

timeout --kill-after=.5s 20s bash tools/check-format.sh
~~~

For targeted clang-tidy, use the same root config, header filter, advisory
list and warnings-as-errors as [the CI helper](../tools/check-quality.py)
on the three new translation units using the Release compilation database:

~~~bash
mapfile -t advisory < <(awk '!/^#/ && NF {print $1}' tools/clang-tidy-advisory.txt)
checks=$(IFS=,; echo "${advisory[*]}")
severity='*'
for check in "${advisory[@]}"; do severity+=",-$check"; done
args=(-p "$quality_dir/build/gcc-release" "--config-file=$PWD/.clang-tidy"
      "--header-filter=^$PWD/(include|src|tests|verification)/"
      "--checks=$checks" "--warnings-as-errors=$severity")
timeout --kill-after=.5s 100s bash -c '
    tidy=$1; shift
    "$tidy" "$@" --verify-config || exit
    for unit in verification/compressible/support/EulerLuSgs.cpp tests/compressible/EulerLuSgsTests.cpp tests/compressible/EulerLuSgsSpectrum.cpp; do
        "$tidy" "$@" "$unit" || exit
    done
' bash "$llvm_dir/bin/clang-tidy" "${args[@]}"
~~~

The Release run uses GCC 15.2.0, Eigen 3.4.0 and CTest 4.5.1. The targeted
ASan/UBSan and quality tools use LLVM 23.1.7. Release and ASan/UBSan each
passed the `euler_lusgs` test. Pinned clang-format passed over `include`,
`src`, `tests` and `verification`. The three new C++ units passed
clang-tidy's blocking policy. The advisory results concern explicit
constructors in existing headers and indexed accesses. The sweep checks
the block input indices at preparation, builds the upper/lower split
from the actual counts, and validates RHS length before indexing. References and floating-point thresholds concern the experimental
algebra; a nonlinear simulation, the historical CTest suite, long MMS,
F4, runtime benchmarks and the exact boundary Jacobians outside the tested
closures were outside this phase. There is no Python code change.

## Recommendation for phase 2

Use **one paired block LU-SGS sweep** for a constant-reconstruction
prototype, with frozen-speed first-order Rusanov couplings and the
radial pressure source differentiated in the diagonal. Retain the scalar
variant as an algebraic comparison. The block choice preserves the actual
linearized pressure coupling and has a small local spectral advantage at
moderate $C$ in these fixtures. The scalar result at $C=8$ is a reason to
keep it as a comparison and to avoid beginning the block prototype with
large $C$. Start at the already used stationary pseudo-CFL $0.5$, with
one global candidate multiplier and the existing transactional rejection.
The fixed-$\alpha$ experiments do not specify a convergence safeguard:
an admissible step can still increase the residual.

1. Prepare lower and upper face lists once and reuse exact revolved metrics.
   At the accepted state, prepare the first-order face speeds and cell
   thermodynamic data, subtract the integrated source Jacobian, and factor
   each diagonal locally. For the first debug comparison, explicit face
   blocks make the dense reference easy to compare with the new path.
   Check the on-demand off-diagonal products against that reference before
   using them as the main path, and assess conditioning in scaled variables.
2. Keep the existing raw residual, wall and Farfield evaluators, accepted
   assembly reuse, and convergence metrics. Use the verified tangential
   wall block where applicable and keep Farfield explicit initially. If
   boundary behavior limits the candidate, compare an isolated approximate
   implicit boundary block against raw derivative probes before changing the
   increment model. The first prototype should exercise a uniform state
   and a small constant-reconstruction stationary MMS with the unchanged
   boundary data and stopping criteria.
3. Reuse the existing global candidate reduction and admissibility
   checks on every attempted state. A factorization or nonfinite direction
   failure occurs before candidate formation, and reducing the same
   candidate factor cannot repair it. Report it without committing a
   candidate, changing convergence thresholds, or silently switching
   methods. A rejected candidate keeps the accepted state, accepted
   assembly and diagnostics intact. Treat residual trajectories, iteration
   counts and runtime as separate measurements.
4. Only after that verification, test the same first-order implicit
   approximation on the existing higher-order **raw** residual. Its root
   stays that of the qualified spatial discretization if the solve
   converges to zero residual. The nonlinear convergence, acceptable
   pseudo-step and time to convergence must be established separately,
   including with the higher-order reconstruction and boundary traces.
