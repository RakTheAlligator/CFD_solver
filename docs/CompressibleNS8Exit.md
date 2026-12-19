# Exit criteria for the NS-8 viscous qualification

## Decision

The historical tube flux has a transferable **integral identity on aligned
columns** for a restricted radial profile. It does not imply exact wall
gradients. The last one-moment isothermal prototype preserves the flux
identity, but fails the coarse point-gradient gate. The production wall
closure is retained. The final prototype exists only in the verification
archive and the coupled compressible test was gated out.

The stretched TRI axis error comes from the hoop term and the incident
face fluxes, with partial cancellation. The hybrid transition is a
leading error source on aligned meshes. Skew shifts the leading defects
into the neighbouring same-type faces and the interior. NS-9 can begin
with a bounded variable-transport pilot on a smooth off-axis tensor
annulus. The limitations of the other local discretizations remain open.

## Recovering the tube wall flux

The starting point is [NS-8C.1](CompressibleViscousWallPlateau.md) and
the [earlier quadratic fit](../output/verification/isothermal-wall-candidate.eAsOYxhl/README.md).
The current witness uses the same states, conductivities, straight
chords, revolved volumes and quadrature as those studies. The signed
convention is
\[
Q_f=-k\sum_j w_j g_{n,j},\qquad
R_{E,f}^{\mathrm{heat}}=-Q_f,qquad
e_{E,f}=(Q_f^\star-Q_f)/V_K .
\]
Here \(w_j\) is the revolution-area weight at chord Gauss point \(j\),
\(K\) is the owner, and \(Q_f^\star\) is the independent analytical
integral. Results include signed heat, the integrated energy contribution,
the volume-normalized contribution and, on the original witnesses, the
entire owner residual.

For the projected-owner closure, with \(P\) the fitted owner
temperature and \(q\) the face point,
\[
g_n(q)=n\cdot\nabla P(q)+(T_w-P(q))/d_f .
\]
The signed distance \(d_f\) comes from the revolved cell barycenter
and the chord midpoint. At a fixed mesh with admissible temperatures,
the WLS fit and the isothermal wall correction are affine. All
geometry-only choices remain frozen. Impulses of \(1/16\) and
\(1/32\) about the compatible constant state recover the same weights.
They reconstruct the normal gradients and integrated heat on the
given H and M fields within \(1.48\times10^{-14}\) in fixture
units. The wall-temperature coefficient is minus the sum of the
cell coefficients when the map is written in terms of individual
temperatures. The archive instead stores coefficients on
\(\bar T_i-T_w\).

On the tube, the even basis uses \((x,r^2)\). For a straight constant
radius \(R\) and aligned radial column,
\[
T=T_w+F(x)(R^2-r^2),\qquad
\bar T_K-T_w=\bar F_K(R^2-\langle r^2\rangle_K),
\quad
\langle r^2\rangle_K=(r_l^2+r_u^2)/2.
\]
The axial average \(\bar F_K\) is the same in adjacent radial
cells of the column. Their moment difference recovers the
coefficient \(-\bar F_K\) on \(r^2\) in the historical fit.
The axial linear correction to the normal derivative integrates
to zero over the wall because the area weight is constant along
this chord and the two points integrate the tangential coordinate
exactly. On the outer wall this gives
\[
Q_f=2kR A_f\bar F_K,qquad A_f=2\pi R\Delta x .
\]
This also follows by integrating the exact normal derivative
\(-2R F(x)\). On an inner cylindrical wall the outward radial
normal reverses the sign. Pointwise the historical gradient can
differ from the exact profile.

For tube face 137 at N=8 the historical point stencil has cells
52, 59, 60 and 61. The integrated coefficients of cells 59 and
61 cancel to less than \(7\times10^{-16}\); cells 52 and 60
retain coefficients 0.14790 and 6.27809. The archived 2D
quadratic fit uses nine cells spanning five axial columns.
Its integrated weights retain nonzero axial-neighbour contributions.
The quadratic fitted space does not reproduce the average
of the product \(F(x)(R^2-r^2)\) and the historical identity is
lost. On the curved inner face 16 the chord is oblique and the
owner fits in an affine \((x,r)\) basis. Even the historical
integrated weights then keep nonzero tangential-neighbour terms.
The tube argument only applies to its stated geometry and basis.

| M, N=8 | Heat \(Q_f^\star\) | Historical heat | Archived quadratic heat | Historical / archived normalized owner energy rate |
| --- | ---: | ---: | ---: | ---: |
| Tube face 137 | 0.0141241 | 0.0141241 | 0.0128670 | −0.042062 / −0.028403 |
| Annulus inner face 16 | 0.00429026 | 0.00381930 | 0.00364135 | 0.021571 / 0.025575 |

For the tube row the exact normalized owner rate is −0.042740.
For the annulus row it is 0.009706. The separate signed heat
contribution is in the archive. The archived fit's previous
normal gradients and heat were recovered from independent
cubic-exact triangle moments and a pseudoinverse within
\(5.04\times10^{-14}\) and \(3.90\times10^{-15}\), respectively.
The largest annular errors can change between N=8 and N=32,
including the earlier gain at N=32. The signed maps preserve
that distinction.

An independent cosine axial profile on the radially stretched
QUAD tube gave historical heat RMS \(6.97\times10^{-16}\)
with the quadratic radial factor. Its exact flux uses the
analytical axial average and the independent revolved radial
moments. Replacing the radial factor by \(1-r^4\), still
compatible with the wall, raised the error to 0.03212.
The original tube's M point-gradient RMS is
\(6.32\times10^{-4}\), while its integrated heat RMS is
\(1.73\times10^{-15}\). The identity is therefore real and
restricted, rather than a high-order pointwise result.

## Last isothermal prototype

The expansion \(T=T_w+b\psi\) uses the single basis
\(\psi=r^2-R_h(x)^2\), where \(R_h(x)\) represents the discrete
radial chord as a function of \(x\). Its rank-one FV equation is
\(b=(\bar T_K-T_w)/\langle\psi\rangle_K\), with the revolved
owner moment evaluated by an independent degree-three triangle
rule. At each original face point it gives
\(g_n=2br(n_r-R_h'n_x)\). This uses the discrete chord and the
constant specified Dirichlet temperature. A vertical chord or a
wrong-sign, near-zero scaled moment is reported as an error;
the tested minimum scaled moment magnitude was 0.959.
The pilot retains all original viscous terms except the
isothermal heat contribution.

The 5% guards for local gradient, heat and layer energy RMS
were fixed before running the prototype. The absolute floor
was \(5\times10^{-12}\) in fixture units for near-zero reference
errors. All three H heat and layer energy guards pass at
N=8. All three point-gradient guards fail.

| N=8, H | Point gradient RMS H → prototype | Integrated heat per area RMS H → prototype | Owner layer energy RMS H → prototype |
| --- | ---: | ---: | ---: |
| Tube outer | 6.34e−4 → 2.97e−3 | 2.76e−5 → 2.87e−5 | 1.00e−3 → 9.96e−4 |
| Annulus inner | 1.93e−3 → 2.69e−3 | 9.28e−4 → 9.04e−4 | 8.11e−3 → 7.87e−3 |
| Annulus outer | 5.72e−3 → 8.09e−3 | 2.74e−3 → 2.51e−3 | 3.00e−2 → 2.68e−2 |

The first tabulated annular failure is the inner gradient
at N=8. The effect persists with exact primitive means. The
tube thermal flux cancellation remains valid in the rank-one
fit, while the point derivative has lost the axial variation.
Thus even a heat-preserving integral constraint is insufficient
for this gate. No refined prototype campaign or coupled
compressible run followed the coarse rejection.

Compatible constant temperature has zero heat from both affine
maps, and the adiabatic faces retain exact zero heat. The
unchanged N=6 curved scalar heat matrix was authenticated
against the revolved volumes and used with the same initial
smooth and impulse data as the prior study. Replacing its
isothermal Euler-linear contribution balances the signed
heat to \(2.23\times10^{-16}\) after undoing the volume and
heat-capacity normalization. The frozen SSP-RK2 step limits
are 0.0243445 and 0.0245796 for historical and prototype,
respectively. At the common step 0.0121722, the impulse
undershoot is 5.2598% in both and the overshoot is zero.
The smooth probe has no new extremum. This scalar comparison
does not qualify the nonlinear coupled system.

## Axis and hybrid interfaces

All replacements add the same signed flux to the owner
and subtract it from the neighbour. Every internal-group
correction closes in the independent global ledger. The
high-order face integral, exact meridional hoop integral
\(-2\pi\int\tau_{\theta\theta}\,dx\,dr\) and independent
volume rate agree. The axis has zero revolved face area,
zero radial trace and zero numerical or analytical integrated
line flux. The even temperature and axial velocity have
zero radial derivative at the axis. The odd radial velocity
has zero trace and its hoop strain at the axis equals its
radial derivative. These properties hold on the tested meshes
and do not explain away errors in the adjacent finite-volume cells.

On the stretched TRI, the M N=32 radial residual RMS in the
first axis ring is 0.2224, with observed orders 0.14 and 0.14.
The width-0.125 band instead gives 0.01418 and orders 1.06
and 1.14. Both regions have maximum error 0.6195. Replacing
the hoop term alone leaves 0.1620 in the ring. Replacing all
its incident faces alone leaves 0.2173. The two error vectors
have a normalized inner product of about −0.34 and partially
cancel. Replacing only the ring-to-bulk fluxes reduces the
RMS to 0.2022 and increases the maximum to 0.6599; the
signed ring-to-ring and end-wall terms have further
cancellations. Replacing the incident faces and hoop term
together closes the ring rate to \(2.8\times10^{-15}\),
but the fixed band still has 0.00488 until its own adjacent
faces and hoop terms are also replaced. The N=16 stretched
TRI already distinguishes the two effects (ring RMS
0.2449, 0.1721 with exact hoop, 0.2181 with exact faces).
The unstretched TRI ring RMS at N=32 is 0.05225. The
diagnostics identify coupled face/source accuracy and
stretch amplification; they do not establish which stencil
changes could recover the order.

| M, N=32 energy-rate RMS | Historical | Exact transition | Exact adjacent same-type faces | Exact all internal |
| --- | ---: | ---: | ---: | ---: |
| Tube hybrid interface layer | 0.01598 | 0.003145 | 0.01398 | 8.61e−7 |
| Curved hybrid interface layer | 0.02000 | 0.01008 | 0.01883 | 0.008920 |
| Skewed curved hybrid interface layer | 0.01974 | 0.01964 | 0.01193 | 0.008821 |
| Skewed curved hybrid core | 0.008626 | 0.008626 | 0.008627 | roundoff |
| Skewed curved all-QUAD core | 0.0005496 | same | same | roundoff |

On the skewed hybrid the transition-only replacement
increases the interface-layer maximum from 0.08982 to
0.10705. The wall substitution alone gives RMS 0.01426,
consistent with a non-negligible wall contribution.
The core has no wall or mixed-face adjacency. Replacing
only the other internal faces there reduces RMS to 0.000475.
The deformed all-QUAD control uses the same vertex map and
has last core order 1.87 versus 0.45 in the skewed hybrid.
Thus deformation of the vertices alone does not reproduce
the large mixed-core error. A regular/skewed curved hybrid
pair at N=16 already shows the change in transition
sensitivity: 0.02372→0.01497 when transition faces are
replaced on the regular hybrid, and 0.02695→0.02892 on its
skewed counterpart. These are signed substitutions before
RMS aggregation, so differences of RMS values are not
component norms.

## Entry into variable transport

| Area | Qualified or observed in NS-8 | NS-9 scope |
| --- | --- | --- |
| Smooth off-axis tensor QUAD | Independent manufactured rates, paired conservative fluxes, admissible historical traces and known wall errors | First bounded frozen-operator witness on a straight cylindrical annulus |
| Internal quadrature | A shared face state and physical gradients at each quadrature point | Validate one finite, strictly positive absolute temperature before each needed \(\mu(T)\) and \(k(T)\) evaluation; retain one shared face flux |
| Isothermal wall | Trace uses the positive prescribed temperature; coarse curved closure remains unqualified | Test straight cylindrical walls using \(T_w\) for both coefficients and the existing gradients |
| Adiabatic wall | Fourier flux is exactly zero; the wall stress still uses the velocity gradients | Preserve exact zero Fourier flux; an active \(\mu(T)\) still needs an admissible wall/owner thermal trace |
| Hoop source | Constant transport assembly currently consumes only velocity gradients there | Supply and validate the temperature at each source point when viscosity is active; keep the meridional source measure |
| Axis, stretched TRI, skewed hybrid and curved isothermal walls | Local rate limits quantified above | Exclude from initial accuracy claims |
| Open boundaries, discontinuities and time coupling | Separate admissibility and stability contracts | Exclude from the first scope; qualify after the frozen spatial contract |

The current source path passes a velocity-gradient-only sample
to constant Stokes stress. The relaxed `ConstantTransport`
trajectory can accept finite interior, outlet or insulated-face
temperatures that would not be admissible law arguments.
Neither interface carries the contract required by variable viscosity.
These are entry requirements on the next implementation, rather
than blockers for a bounded pilot. Start with a constant-law
recovery test, then independently integrate a smooth nonconstant
law in the annular witness. Include the derivatives of the
transport coefficients in the analytical manufactured divergence.
Check invalid temperatures explicitly before any property call.
Keep the existing solver configuration and continue to defer
production integration until these tests pass.

The optional `cfd_viscous_spatial_study` supports
`wall-identity`, `wall-thermal-geometry` and `exit-regions`.
The [evidence archive](../output/verification/ns8-exit.WUrbVjXZ/README.md)
contains exact invocations, all signed rows, regional norms,
the archived prototype, tests and preservation proofs.

![Discriminating regional results](../output/verification/ns8-exit.WUrbVjXZ/regional-exit.png)
