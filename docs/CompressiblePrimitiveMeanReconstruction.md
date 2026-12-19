# Physical primitive means from conservative cell averages

## Decision and scope

**Decision A for smooth fields in the tested scope.** The leading
cell-moment correction reduces the nonlinear decoding bias, restores
decreasing wall-rate error on the tensor annulus, and substantially
improves the historical stretched-TRI near-axis gradient. It is the
preferred candidate for follow-up in the scientific pilots. The
correction also introduces negative off-diagonal entries in the tested
tensor diffusion matrix. On a combined thermal and velocity jump it
can alter already exact cell primitive means substantially. These
findings preclude general admissibility or monotonicity claims.

The comparison uses the `c9f1cf5` production operators. The selected
temperature policies, wall laws, gradient correction, convective
methods, step controller and checkpoint identity retain their
existing production contracts. Experimental methods are accessible
only in the verification targets.

## Quantities and exact identities

Use \(\langle f\rangle_K=V_K^{-1}\int_K f\,dV\) with
\(dV=2\pi r\,dx\,dr\). Write
\(U=(\rho,\rho u_x,\rho u_r,\rho E)\),
\(E=c_vT+|\boldsymbol u|^2/2\), and let \(g\) decode the
physical primitive state.

| Quantity | Definition and role |
| --- | --- |
| Exact conservative mean | \(\bar U=\langle U\rangle_K\), the analytical reference for stored cell data |
| Decoded primitive | \(W_D=g(\bar U)\), the historical input to physical WLS |
| Primitive volume mean | \(\bar W=\langle g(U)\rangle_K\), the mean consistent with that WLS basis |
| Mass-weighted primitive | \(\widetilde W=\langle\rho W\rangle_K/\bar\rho\) |
| Point primitive at the revolved barycenter | \(W(c_K)\), where \(c_K=\langle (x,r)\rangle_K\) |
| Reconstructed point primitive | The fitted polynomial evaluated at a specific point, with the appropriate boundary sampling at physical faces |

For a calorically perfect gas,
\[
\boldsymbol u_D=\widetilde{\boldsymbol u}
=\bar{\boldsymbol u}+\frac{\operatorname{cov}_K(\rho,\boldsymbol u)}{\bar\rho},
\qquad
T_D=\widetilde T+
\frac{\langle\rho|\boldsymbol u|^2\rangle_K/\bar\rho
      -|\widetilde{\boldsymbol u}|^2}{2c_v}.
\]
The thermal Favre bias is
\(\widetilde T-\bar T=\operatorname{cov}_K(\rho,T)/\bar\rho\).
The kinetic term is equivalently
\(\langle\rho|\boldsymbol u-\widetilde{\boldsymbol u}|^2\rangle_K/(2c_v\bar\rho)\).
It is nonnegative, including at constant density. Signed covariances
can either reinforce or cancel other errors. This is a distinction
between a mean kinetic energy and the kinetic energy of a mean.
The gas law and the stored energy are unchanged.

The independent cell integral evaluates the primitive profiles,
density-weighted temperature and kinetic energy directly, then
compares with EOS decoding of independently integrated conservative
data. Examples include an axial affine velocity at constant density
with thermal bias \(u_x'^2h_x^2/(24c_v)\), and affine density and
temperature with bias \(\rho_x T_x' h_x^2/(12\bar\rho)\).
These one-dimensional identities apply on the tensor rectangle
because its revolved measure separates between axial and radial
coordinates.

## Leading error and geometry

Use centered coordinates \(\xi=(x,r)-c_K\) and the covariance matrix
\(S=\langle\xi\xi^T\rangle_K\), including \(S_{xr}\). With smooth
fields, a density and internal-energy margin, bounded derivatives and
consistent shape-regular stencils, expansion about \(\bar U\) gives
\[
\bar W=g(\bar U)+\tfrac12 D^2 g(\bar U):
   \langle(U-\bar U)(U-\bar U)^T\rangle_K+O(h^3)
=g(\bar U)+\tfrac12 D^2g(\bar U):(\nabla U\,S\,\nabla U^T)+O(h^3).
\]
The linear term averages to zero. A first-order accurate estimate of
the slopes preserves the displayed order under the stated assumptions.
The general remainder is cubic. Extra symmetry and accurate slopes
may suppress particular cubic terms, but that cancellation is
geometry- and field-dependent. Accuracy of the fit and its geometry
scaling remain separate requirements, especially on thin, oblique cells.

The experiment uses the equivalent covariance formula
\[
\begin{aligned}
\bar u_i &\simeq u_{D,i}-\frac{\nabla\rho^T S\nabla u_i}{\bar\rho},\\
\bar T &\simeq T_D-\frac{\nabla\rho^T S\nabla T}{\bar\rho}
            -\frac{\nabla u_x^T S\nabla u_x+\nabla u_r^T S\nabla u_r}{2c_v}.
\end{aligned}
\]
Derivatives are evaluated at the volume barycenter through the
chain rule on the fitted conservative field, using \(W_D\) for
the coefficients of the derivative in A. This replaces point-state
coefficients by quantities differing by \(O(h^2)\) in smooth cells.

A point value requires an independent correction involving spatial
curvature, \(W(c_K)=\bar W-\tfrac12 D_x^2 W(c_K):S+O(h^3)\).
The Hessian of the EOS conversion and the spatial Hessian play
different roles. A also leaves a separate gradient problem. Errors
in corrected means can be amplified by derivative weights, and
normalized residuals can amplify an erroneous face flux by another
inverse cell width. An exact imposed wall value does not cancel
a common cell-input offset in a wall-normal moment formula.

The cell covariance is prepared once using the existing independent
Gauss–Duffy rule on the original straight polygons. Its degree range
suffices for the centered second moments and the polynomial tests.
The first-ring tensor radius has \(\langle r\rangle=2h_r/3\) and
\(S_{rr}=h_r^2/18\). The control triangle with vertices
\((0,0),(1,0),(0,1)\) has \(S_{xr}=-1/40\). Its revolved barycenter
is \((1/4,1/2)\). The unit controls check both against separately
derived values. These are geometry effects that survive the change
of variable even with exact integral data. For \(u_r=ar\) the
first-ring mean is nonzero, while the point trace vanishes and
\(u_r/r\to a\). The control also checks the hoop stress directly.

## References and transfer to the project

Mignone derives geometry-dependent average-to-point and interface
reconstruction for structured cylindrical and spherical grids. The
volume weights and moment arguments apply here. The tabulated
one-dimensional reconstruction weights do not specify a stencil on
a TRI/QUAD mesh. [Mignone, 2014](https://arxiv.org/abs/1404.0537)

Colella, Dorr, Hittinger and Martin account for the mapping Jacobian
when forming averaged products. McCorquodale and Colella separately
deconvolve, decode, and re-average nonlinear states on Cartesian
grids. These formulas motivate the separation between conversion,
point values, and physical moments. The present trials use the
actual revolved covariance, rather than a Cartesian Laplacian
formula. [Colella et al., 2011](https://portal.nersc.gov/project/edge_mdl/cogent_files/Papers/Colella_JCP_11.pdf)
· [McCorquodale and Colella, 2011](https://msp.org/camcos/2011/6-1/camcos-v6-n1-p01-s.pdf)

Coralic and Colonius reconstruct conservative variables at Gaussian
volume points before forming primitive averages. This is the
comparison in B, using the existing unlimited parity or affine fit
and the project's weighted cell quadrature. Their WENO and structured
quadrature accuracy results require additional conditions.
[Coralic and Colonius, 2014](https://authors.library.caltech.edu/records/z72vz-waz16)

White, Baurle and Nishikawa distinguish least-squares cell gradients
from the procedures that produce viscous face gradients. Mavriplis
documented the sensitivity of unstructured least squares to curvature,
stretching and weighting. Both motivate holding the downstream
operator fixed and inspecting regional norms when exchanging data.
[White, Baurle and Nishikawa, NASA VULCAN-CFD](https://ntrs.nasa.gov/citations/20200002672)
· [Mavriplis, NASA/CR-2003-212683](https://ntrs.nasa.gov/citations/20040070704)

## Comparison design

| Method | Input to the identical physical operator |
| --- | --- |
| H | Existing EOS decode of the cell state |
| A | One conservative fit, chain-rule slopes and the leading moment correction |
| B | One mean-preserving conservative fit, EOS sampled at volume quadrature points, then revolved averaging |
| C | One conservative fit for density and slopes, followed by primitive offsets chosen to match conservative moments |
| D | Richer polynomials and quadrature remain outside this phase. A through C resolve the conversion comparison without expanding the basis. |

The auxiliary conservative fit uses the existing real-cell WLS
coefficients. In axial geometries it uses even coordinates
\((x,r^2)\) and an odd radial component in \(r\) times an even
basis. Away from the axis the annulus uses affine coordinates.
It is independent of the convective reconstruction. B evaluates
\(\nabla W=Dg(U)\nabla U\) in the point and axis control. In the
comparative assembly the decoded point values are integrated and
then passed to the *same* physical WLS and shared face and wall
corrections as H and A. This tests a different primitive input and
does not qualify a direct viscous face flux from conservative
polynomials.

For C the density polynomial has mean \(\bar\rho\). Fix the primitive
slopes by the chain rule at the volume barycenter, expressed in the
same parity coordinates. Define the slope terms \(f_x,f_r,f_T\)
and set
\[
u_x=c_x+f_x,\quad u_r=c_r b+f_r,\quad T=c_T+f_T,
\qquad
b=\begin{cases}r &\text{axis parity},\\1 &\text{affine annulus}.\end{cases}
\]
The odd term \(f_r\) contains the same factor \(r\) in parity mode.
The axial and radial momentum equations determine \(c_x,c_r\)
with denominators \(\bar\rho\) and \(\langle\rho b\rangle\).
The energy equation determines \(c_T\) with denominator
\(c_v\bar\rho\) after integrating the resulting kinetic energy.
These are three sequential scalar equations. Their solution is
unique for fixed slopes and positive density weights, subject to
a positive resulting thermal profile at the chosen controls.
They match the moments of the local representation without changing
the underlying conservative arrays or requiring a nonlinear
iteration. Near vacuum or when \(\langle\rho r\rangle\) is very
small, these algebraic conditions alone give no uniform numerical
conditioning estimate. The quadrature tests are sampled
admissibility checks.

The matrix of data uses analytical point values at the volume
barycenter (P), analytical volume means (M), analytical Favre means
(F), and the decoded input (C-decoded, identical to H). G prescribes
the exact values and gradients at the production quadrature points.
An independent high-order rule integrates the analytical face and
cell references. Thus G measures the assembly/quadrature error.
M versus G includes physical WLS and wall treatment, with the
remaining geometry of the same mesh. H versus M exposes conversion
and cancellation with the operator errors. F versus H separates
the kinetic variance contribution. Uncorrected face derivatives
are also sampled with equal weights from the adjacent fits as a
diagnostic. These differences are signed field differences in
principle. Differences between aggregate norms are not additive
error components.

The tests cover all ten analytical controls, including regular
radial expansion, compatible polynomials, smooth extrema, and a
thermal/shear jump. The annulus and tube are refined on four and
three levels respectively. The skew QUAD, hybrid interface and
difficult stretched TRI are sampled at three levels with the
existing NS-3 analytical boundary rows. The stretched tube is a
one-level check of the actual projected-owner wall closure.
Diagnostics retain volume- or face-area-weighted L1 and L2 norms
and L-infinity by region. The wall pilot also records gradients,
tangent and normal components, stress, traction, work, heat, hoop
source and integrated and volume-normalized residuals.

## Frozen precision and mechanism separation

| Witness and weighted RMS | M | H | A | B | C |
| --- | ---: | ---: | ---: | ---: | ---: |
| Annulus MMS N=64, wall energy rate per volume | 7.90e−4 | 3.14e−3 | 8.56e−4 | 8.56e−4 | 8.56e−4 |
| Tube MMS N=32, first-ring energy rate per volume | 3.21e−4 | 3.42e−4 | 3.36e−4 | 3.36e−4 | 3.36e−4 |
| Stretched curved TRI N=32, near-axis normal temperature gradient | 5.28e−6 | 4.74e−3 | 5.56e−5 | 6.13e−5 | 5.83e−5 |
| Axis hybrid N=32, TRI/QUAD interface normal temperature gradient | 2.95e−3 | 2.69e−3 | 2.95e−3 | 2.95e−3 | 2.95e−3 |
| Mildly stretched tube N=16, projected-owner wall energy rate per volume | 3.34e−3 | 3.46e−3 | 3.39e−3 | 3.39e−3 | 3.39e−3 |

The tensor annulus wall rate has last orders **0.98 for M, 0.06 for
H and 0.94 for A**. G is about \(1.62\times10^{-9}\) at N=64.
P has wall rate RMS \(9.75\times10^{-3}\), so replacing the
input mean by a centroid point does not restore this wall method.
F gives \(1.69\times10^{-3}\). The NS-5 temperature-only decoding
control gave \(3.13\times10^{-3}\), compared with
\(7.88\times10^{-4}\) with only velocity decoded. The reduced
NS-4-style WLS row control on the annulus remains near 0.075–0.077
for both true and decoded means from N=16 to N=32. Its exact sample
rate falls from \(3.21\times10^{-7}\) to \(2.34\times10^{-8}\).
That wall plateau persists even with clean input. It belongs to
a different component of the operator.

The difficult TRI witness reproduces the NS-3 values to the
archive tolerance. Its scaled reciprocal conditions are 0.0217
(even) and 0.0134 (odd). A improves the target error by a factor
of about 85, while staying about 11 times above the exact-mean
control. At the hybrid interface the correction approaches M
and loses a cancellation present in H. This is an example of a
local gradient that becomes less accurate although the input
means are improved. In the constant-temperature axial shear
A removes the thermal bias at roundoff. For the smooth
polynomial control the maximum thermal mean error decreases
from \(3.47\times10^{-4}\) to \(7.95\times10^{-6}\).

![Wall, mean and near-axis convergence](../output/verification/primitive-mean-ns8b.BBtnnyox/primitive-accuracy.png)

## Stability, admissibility and trajectories

On the frozen insulated scalar controls density is fixed and only
cell temperatures are perturbed. The tangent matrix is measured at
uniform T with nonuniform density. The energy weight is
\(D_{KK}=V_K\rho_K c_v\). The comparison restricts
\(D^{1/2}JD^{-1/2}\) to the mean-free subspace and reports the
spectrum and the induced norms of the Forward Euler and SSP-RK2 step
polynomials. Two perturbation amplitudes, \(10^{-4}\) and
\(5\times10^{-5}\), give relative matrix differences below
\(1.6\times10^{-11}\) on these cases.

| Mesh and method | Largest real part | Spectral radius | Negative off-diagonals | FE norm at historical combined estimate | RK2 norm |
| --- | ---: | ---: | ---: | ---: | ---: |
| Tensor QUAD H | −2.00301 | 39.51 | 0 | 0.995969 | 0.995977 |
| Tensor QUAD A | −2.00358 | 39.60 | 47 | 0.995968 | 0.995976 |
| Curved hybrid H | −1.80989 | 299.05 | 69 | 0.999224 | 0.999224 |
| Curved hybrid A | −1.80984 | 300.49 | 195 | 0.999223 | 0.999223 |

The axial alternating-band perturbation is dissipated for all four
methods. A changes the scalar spectral radius by about 0.24% on
tensor QUAD and 0.48% on the curved hybrid. The stable step-polynomial
norms coexist with loss of the sign property. In the regular A matrix
the entry from column 6 to row 0 is −0.08297. A sufficiently small
positive isolated increment in that column therefore decreases the
temperature rate at an initially minimal row. The observation
examines a local linearization and does not imply stability or
positivity of the nonlinear coupled scheme at the same time step.

![Mean-free diffusion spectrum for the two scalar meshes](../output/verification/primitive-mean-ns8b.BBtnnyox/primitive-stability.png)

The pilot rejects invalid means or point states where its chosen
method requires them. It uses no clipping, production positivity
limiter, adaptive detector or fallback. In the combined thermal
and velocity jump, H gives the exact input means because the jump
lies on a face. A accepts the control but changes the maximum
velocity mean by 0.810 and the maximum thermal mean by 0.0806 in
fixture units. B and C reject a required point state. Variants
must therefore stay experimental outside smooth regimes.

The coupled pilot shares the Euler and viscous assemblies and
retains separate accepted and trial fields. It compares FE and
SSP-RK2 with fixed physical steps, reassembles candidates before
acceptance, and stops on a failed stage. Its external time-step
protocol is distinct from the production retry controller. The
annulus and tube use independent steady manufactured sources.
The curved insulated hybrid is an unforced evolution control.
The jump trajectory is a separate thermal jump with initially
zero velocity. The short cases stop at time 0.001 or report
the actual accepted time on failure.

All smooth trajectories complete with mass, momentum and energy
budget defects at rounding scale. At half step size, the annulus
H/A conservative energy RMS values are 0.001269289 and
0.001269275 relative to the stationary solution. For A the
halved-step field difference is \(1.19\times10^{-9}\) on the
annulus and \(6.28\times10^{-7}\) on the FE tube. The global
solution error here is mostly due to spatial discretization,
including the unchanged Constant convective operator. It does not
resolve a meaningful global trajectory advantage for the new
input. On the jump both H and A with `PositiveTrace` reject in
preparation, and both reach the horizon with `ConstantTransport`.
B and C reject in both policies. This distinction preserves the
NS-8A rule for unused traces while still requiring physical states
where the experimental B/C conversions need them.

## Cost and software scope

GCC Release results use the same 384-cell, 672-face smooth hybrid
fixture. Seven samples rotate the method order and each recurring
sample averages eight assembled evaluations. Values are median
[min–max] in milliseconds.

| Method | Prepare physical operator and input | Apply conservative fit | Decode or correct means | Viscous assembly | Total recurring |
| --- | ---: | ---: | ---: | ---: | ---: |
| H | 0.344 [0.334–0.615] | — | 0.0152 [0.0148–0.0162] | 0.194 [0.192–0.215] | 0.209 [0.208–0.231] |
| A | 1.291 [1.257–1.505] | 0.00756 [0.00736–0.00799] | 0.0217 [0.0213–0.0226] | 0.196 [0.194–0.209] | 0.226 [0.222–0.240] |
| B | 1.280 [1.274–1.324] | 0.00770 [0.00741–0.00790] | 2.979 [2.957–3.084] | 0.202 [0.199–0.208] | 3.187 [3.164–3.300] |
| C | 1.270 [1.255–1.309] | 0.00775 [0.00751–0.00848] | 4.395 [4.362–4.446] | 0.213 [0.206–0.218] | 4.615 [4.578–4.673] |

Standalone setup medians for covariance, conservative WLS and
physical WLS are 0.860, 0.088 and 0.280 ms. Their observed ranges
are 0.771–0.868, 0.083–0.149 and 0.272–0.459 ms. The high-order
moment integration dominates the extra setup in this prototype.
The recurring H/A medians are 0.545/0.587 µs per cell and
0.312/0.336 µs per face of the mesh. The paired ranges overlap.
A recovers most of the precision of B/C while requiring one fit
and one local correction pass. B/C evaluate the same conservative
polynomial at all quadrature points during conversion. Their costs
refer to the implemented quadrature experiments. They do not
establish a lower bound for optimized implementations.

In the 64-cell tube, measured medians [ranges] per accepted FE
step are H 0.0960 [0.0930–0.0974] ms and A 0.0964 [0.0949–0.0995]
ms. The annular RK2 values with 20 accepted steps are H 0.157
[0.156–0.157] and A 0.155 [0.154–0.161] ms. These values include
one-time initialization amortized over short runs. There is no
resolved timing difference for H and A on those trajectories.

The viscous workspace reports 402,224 bytes for all methods.
The extra explicit buffers hold 9,216 bytes of covariances and
24,576 bytes of conservative slopes. The archive-only glibc probe
observes 411,616 bytes of retained heap in H and 556,840 in A/B/C
for the whole measured preparation scope. The 145,224-byte
increment includes the two explicit buffers, the extra
conservative stencil and its geometry. There are 7,595 versus
7,614 allocation calls during construction and zero observed
calls during eight subsequent complete passes. These observations
cover the intercepted allocator calls on this platform.
The repository retains the same buffer ownership and sequential
physical assembly. The historical production path instantiates
none of the verification-only workspaces.

## Reproduction and follow-up

With the standard Release configuration, enable
`BUILD_VERIFICATION` and build `cfd_primitive_mean_study`,
`cfd_viscous_wall_study`, and `cfd_physical_gradient_study`.
Use a fresh output directory and external time limits. The
complete pinned build commands and guarded invocations are
in the [qualification archive](../output/verification/primitive-mean-ns8b.BBtnnyox/README.md).

```bash
timeout 15s "$build/cfd_primitive_mean_study" controls > controls.csv
timeout 15s "$build/cfd_primitive_mean_study" matrix > matrix.csv
timeout 15s "$build/cfd_primitive_mean_study" time > time.csv
timeout 15s "$build/cfd_primitive_mean_study" costs > costs.csv
timeout 30s "$build/cfd_viscous_wall_study" primitive-means > wall.csv
timeout 30s "$build/cfd_physical_gradient_study" primitive-means > mapped.csv
```

The next scientific comparison should preserve the mean
representation and measure spatial and temporal effects
independently, with priority on the first ring, oblique interfaces,
and thermally active walls. The observed sign change in the scalar
operator and the thermal/shear-jump control must remain in the
evidence for any later activation strategy. This phase qualifies
the leading correction for the demonstrated smooth defects and
leaves mesh-wide accuracy, unconditional use at discontinuities,
near-vacuum conditioning, full-system stability and numerical
continuation of an experimental reconstruction open.
