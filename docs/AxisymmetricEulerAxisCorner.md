# Axis/end corner response on TRI and TRI/QUAD Euler tubes

A just-determined reconstruction on triangles touching the axis produced a localized growing semidiscrete mode on the manufactured tube. Adding a second real-cell neighbor ring to these fits removes the observed growth on both diagonal orientations and on the historical hybrid. The correction retains the parity basis, conservative means, Rusanov flux, boundary conditions, quadrature and SSP-RK2. The constant reconstruction with Forward Euler remains the production default.

This study follows the [TRI and hybrid qualification](AxisymmetricEulerTriHybrid.md), [parity formulation](AxisymmetricEulerAxisParity.md), [SSP-RK2 verification](AxisymmetricEulerSspRk2.md), [spatial assembly](AxisymmetricEulerExperimentalSpatial.md), and [MMS definition](AxisymmetricEulerManufactured.md). The archived first investigation supplies the baseline errors and the radial defect breakdown. The mean projection and independent integrated forcing are reused.

## Location and geometry

At \(t=1/8\), the absolute normalized radial momentum error in \(L_\infty\) changes from \(2.5040\times10^{-4}\) at \(N=16\) to \(2.9964\times10^{-3}\) at \(N=32\) on historical TRI. The hybrid result is \(2.5199\times10^{-4}\) to \(2.9963\times10^{-3}\). Both maxima are in cell 0 at the inlet, with planar center \((2h/3,h/3)\). The reversed TRI maximum at \(N=16\) is away from the axis, \(-9.4019\times10^{-5}\) at \((0.791667,0.979167)\). At \(N=32\), it is \(+8.3819\times10^{-4}\) in axis-face cell 62 at the outlet, with center \((1-2h/3,h/3)\). All four conserved components have their historical fine-level maxima in the corresponding corner parent.

Let \(s\) point inwards from the active end and \(r\) radially outwards. The active diagonal is \(s=r\). At either end, \(T_a\) spans \(0\le r\le s\le h\) and has an axis face with zero revolution area. It has no axial boundary face. \(T_b\) spans \(0\le s\le r\le h\) and touches the axis at a vertex. Its nonzero axial face carries farfield flux. A vertex at zero radius is enough to classify a cell as touching the axis for reconstruction. Only an edge whose two nodes are on the axis receives the Axis boundary condition or a zero flux measure.

| Cell | Planar center divided by \(h\) | Volume center divided by \(h\) | \(V/(\pi h^3)\) | Even \(\langle r^2\rangle/h^2\) | Odd centroid \((\langle s\rangle/h,\langle r^2\rangle/h^2)\) |
|---|---|---|---:|---:|---|
| \(T_a\) | \((2/3,1/3)\) | \((3/4,1/2)\) | 1/3 | 3/10 | \((4/5,2/5)\) |
| \(T_b\) | \((1/3,2/3)\) | \((3/8,3/4)\) | 2/3 | 3/5 | \((2/5,2/3)\) |
| QUAD parent | \((1/2,1/2)\) | \((1/2,2/3)\) | 1 | 1/2 | \((1/2,3/5)\) |

The even and odd moments are weighted respectively by \(r\,dA\) and \(r^2\,dA\). At \(N=32\), \(V_a=3.19579\times10^{-5}\) and \(V_b=6.39159\times10^{-5}\). The axis triangle sees the shared diagonal with \(A/V=3\sqrt{2}/h=135.76\) and its axial internal face with \(3/h=96\). On its sibling the diagonal gives 67.88, the upper radial face 96, and the axial boundary face 48. The diagonal outward normal of \(T_a\) is \((-1,1)/\sqrt{2}\) in \((s,r)\), with equal and opposite integrated flux on \(T_b\). The equivalent QUAD axial and upper radial ratios are 32 and 64.

At both levels the active parent has two real face neighbors per triangle. For \(T_a\) they are its sibling and the next parent's vertex-contact triangle along the axis. For \(T_b\) they are its sibling and the lower triangle in the next radial parent. In the historical orientation at \(N=32\), the neighbor IDs relative to cells 0 and 1 are \((1,3)\) and \((0,64)\). Inward reflection maps the corresponding stencils at the reversed outlet. The two samples fit the two slope coefficients exactly. They lie on one side of the physical end. The minimal odd normal matrix reciprocal conditions are 0.190 and 0.918. Their scaled neighbor-coefficient amplitudes \(h\sum_j\lVert c_{ij}\rVert_2\) are 5.16 and 3.41. The corrected stencil adds three distinct neighbors to each fit, with reciprocal conditions 0.623 and 0.688, and amplitudes 2.45 and 2.42. The sibling's reciprocal condition decreases even as the defect in the time response disappears.

On historical TRI the transfer of a unit perturbation in the radial momentum mean of \(T_a\) to the \(T_b\) trace at the upper diagonal Gauss point changes from 1.371 to 0.649. At its upper radial face the largest magnitude from the same input changes from 1.375 to 0.603. Scaling the local normal matrix only describes the slope fit. The full trace response includes division by each neighbor's mean radius, conservative centering, extrapolation in the transformed coordinates and multiplication by the point radius.

## Frozen assembly and axial closure

The probe starts from the same analytic conservative volume means and integrated stationary source as the historical MMS. For each cell it records production face flux integrals with owner orientation, independently integrated analytic fluxes, and analytic and assembled geometric radial pressure sources. Both versions use the manufactured source \(\int 2\pi r Q\,dA\). It cancels out when forming a derivative with respect to the means. The frozen defect is \(D_i=-\sum F^{\mathrm{num}}_{if}+S^{\mathrm{geo,num}}_i+S^{\mathrm{MMS}}_i\). When summed over a parent the numerical and analytic diagonal fluxes each cancel before division by the total volume.

At \(N=32\) on historical TRI, geometric pressure source rates in the two cells are about \(3.08\times10^{-3}\) integrated. The independent integrated radial MMS sources are \(1.86\times10^{-7}\) and \(5.52\times10^{-7}\). The final signed frozen radial defects are \(-1.14\times10^{-9}\) and \(-2.43\times10^{-10}\). In \(D_i/V_i\) they are \(-3.56\times10^{-5}\) and \(-3.80\times10^{-6}\). The archived radial breakdown uses the sum of pressure flux and geometric source errors as one term. The boundary closure is relative to physical flux reconstructed on the interior side, distinct from the total numerical minus analytic boundary flux at the face.

| \(N=32\) cell | Pressure and geometric source | Convective trace | Rusanov | Axial closure | Analytic flux quadrature | Sum per volume |
|---|---:|---:|---:|---:|---:|---:|
| Historical TRI/hybrid \(T_a\) | -3.03e-5 | +1.99e-7 | -6.00e-6 | 0 | +4.78e-7 | -3.56e-5 |
| Historical TRI/hybrid \(T_b\) | -8.69e-6 | -1.50e-6 | -4.92e-7 | +7.14e-6 | -2.53e-7 | -3.80e-6 |
| Reversed TRI \(T_a\) | -4.26e-5 | -2.30e-7 | -6.38e-6 | 0 | -1.33e-6 | -5.05e-5 |
| Reversed TRI \(T_b\) | +4.46e-5 | +2.13e-6 | -1.75e-6 | -5.16e-7 | +6.48e-7 | +4.51e-5 |

The historical TRI parent rate is \(-5.29\times10^{-5}\) at 16 and \(-1.44\times10^{-5}\) at 32. The correction gives \(-2.27\times10^{-5}\) at 32. It increases this frozen parent defect's absolute value while removing growth in evolution. The reversed fine parent rate is \(+1.32\times10^{-5}\) before and \(+1.88\times10^{-5}\) after. QUAD at the same inlet has a frozen radial rate \(+1.06\times10^{-6}\). The previous Gauss-9 checks isolated small flux quadrature effects. The new comparison holds all integration rules fixed.

At the first Gauss points of the tube ends, the farfield samples are subsonic inflow at the left (normal Mach about \(-0.296\)) and subsonic outflow at the right (about \(+0.365\)). The outward characteristic speeds \(u_n-a,u_n,u_n+a\) are approximately \((-1.533,-0.350,0.833)\) and \((-0.764,0.440,1.644)\). Inflow obtains its tangential velocity from the exterior contact state. The prescribed radial variation is evaluated at a single revolution-weighted face center, so the two Gauss points give nearly the same radial boundary momentum on this inflow face. At \(N=32\) the inside radial momenta there are 0.00119 and 0.00443 on historical TRI. Exterior momentum is 0.00375 at both points and the analytic point momentum is nearly the reconstructed value. The production radial fluxes are both about \(-0.00131\). With analytic exterior data at the points they are \(-0.000416\) and \(-0.00155\). Outflow obtains the tangential velocity from the interior state. The finite-difference derivative of the radial flux with respect to the interior radial momentum is about \(-5.3\times10^{-7}\) to \(-2.0\times10^{-6}\) at inflow and \(+0.4400\) at outflow. The full derivatives with respect to all four local conservative inputs are in the boundary rows. These axial faces have positive Gauss radii. The reconstructed parity condition at \(r=0\) and zero-axis-face flux remain exact.

## Semidiscrete perturbations and onset

Write the solution error equation at the stationary MMS field as
\[
\dot e=d+Je+O(\|e\|^2), \qquad J=\operatorname{diag}(1/V_i)\,D R(\bar U_*).
\]
A centered difference of the spatial assembly on the complete mesh computes products with \(hJ\). Unit Euclidean vectors in conservative reference units are scaled by \(10^{-5}\) and both signs are evaluated. The initial probes are compact radial bumps on the two ends, with the cell means proportional to \(\langle r\rangle/h\). All perturbed states pass the operator's admissibility checks. Reducing the perturbation amplitude by eight on the two starting vectors changes the products by around \(2\)–\(6\times10^{-6}\) absolute for norms of order ten. Arnoldi uses two orthogonalization passes, with 36- and 72-dimensional projections. The Ritz residual uses the terminal Hessenberg subdiagonal and the last coordinate of the unit Ritz vector. Each product includes all cells, even when the displayed vector coordinates cover only the two corner patches.

| Mesh and perturbation experiment | Positive complex Ritz pair of \(hJ\) | Ritz residual |
|---|---:|---:|
| Historical TRI, \(N=16\), inlet seed | \(1.9175\pm3.1500i\) | 1.2e-6 |
| Historical TRI, \(N=32\), inlet seed | \(1.9281\pm3.1492i\) | 4.8e-6 |
| Historical hybrid, \(N=32\), inlet seed | \(1.9281\pm3.1492i\) | 1.7e-6 |
| Reversed TRI, \(N=32\), outlet seed | \(1.6217\pm2.8097i\) | 5.2e-5 |
| Historical TRI, analytic exterior data at Gauss points | \(1.9281\pm3.1492i\) | 4.8e-6 |
| Historical TRI, fixed axial flux in the tangent experiment | \(2.2421\pm3.2077i\) | 3.1e-7 |
| Historical TRI, unconstrained linear basis on the tube | \(0.8727\pm3.2504i\) | 1.6e-3 |

On fine historical TRI, 97.4% of the squared vector norm lies in the two observed corner patches and 82.3% in the corner parents. The energy component accounts for 67.3 percentage points in the corner parents and radial momentum for 7.8. The reversed pair is concentrated at the outlet. Candidate real positive modes have larger residuals. The diagnosis rests on the converged complex pairs and finite-time responses. The complex pairs persist with a different boundary sampling rule and when axial flux feedback is removed. A fixed analytic axial flux is only an isolation experiment. Changing the parity basis alone also leaves growth, with different strength. Across both seeds at \(N=16,32\) for all three corrected families, the diagnostic found no positive Ritz values among the six rightmost at dimension 72. The global two-ring stencil and the QUAD control also lack the observed growing corner pair in the probes performed. Unconverged negative Ritz values and finite Krylov spaces cannot certify the whole spectrum.

The historical trajectories use the native solver, starting from the exact MMS means. Their first recorded global radial maxima occur away from the axis. The first sampled peak in the eventual active corner occurs at \(t=0.10547\) on historical TRI at 16, and \(0.06641\) at 32. On reverse TRI at 32 it arrives at \(0.04297\), and on hybrid at 32 at \(0.03906\). Locations can alternate between siblings. The historical TRI corner at 32 grows from a local radial maximum of \(1.92\times10^{-5}\) at \(t=0.03125\) to \(4.67\times10^{-4}\) at \(0.09375\) and \(3.01\times10^{-3}\) at \(1/8\). At the final sample all four components in cell 0 have magnitudes \((2.92,0.491,3.01,7.88)\times10^{-3}\) in conservative order. The corrected history at the same resolution and step finishes with a corner radial peak of \(5.56\times10^{-7}\). With \(a_0+|u_0|\simeq1.53\) at the inlet, \(t_f(a_0+|u_0|)/h\) is about 3.07 at 16 and 6.13 at 32. The near-constant positive \(h\operatorname{Re}\lambda\) explains why small initial defects can dominate at the finer physical-time endpoint. Halving the time step moves the fine TRI final peak from \(3.07\times10^{-3}\) to \(3.01\times10^{-3}\) in these trajectories. The historical finer value is \(3.00\times10^{-3}\). The growth is reproduced without time discretization in the operator probe and remains under step division in nonlinear integration.

## Correction and validation

The automatic policy supplements the two fitted slope directions with redundant real-cell data where a parity triangle touches the axis and its first ring contains at most two neighbors. This trigger is geometric and derives from the size of the local basis. It applies along any axis, including triangles meeting it at a vertex. Minimal remains available for verification of the original method, and TwoRings remains a sensitivity control. The local normal matrix rank test, weights and anchoring moments retain their previous definitions. An exactly representable polynomial gives the same coefficients on any full-rank set of consistent neighbor equations. The correction changes the response to departures from this polynomial space. The even and odd stencils both gain support. The native face flux still uses a single equal-and-opposite pair of contributions. This isolates the defect to the coupled response of the insufficiently supported reconstructions and the finite-volume operator. The experiments do not attribute every unstable matrix entry to one flux or source term.

The regression uses an independent uniform axial flow with equal farfield data, \(N=8\), and a localized radial perturbation of scale \(10^{-7}\) proportional to \(\langle r\rangle/h\). After 96 fixed steps with \(\Delta t=h/32\), the global radial maximum divided by the perturbation scale is 109.39 on historical TRI and 19.75 on reverse TRI using old stencils. With the new policy these ratios are 0.0686 and 0.0245. The same test fails when linked against a reconstruction object that selects the historic reach. Polynomial reproduction, conservative mean preservation, zero-axis flux, the balanced quadratic pressure case, both RK stage checks and uniform solutions pass. Numerical sentinels at \(N=8\) on tube QUAD and annulus QUAD agree byte-for-byte with the archived numerical records, excluding instrumentation timings.

The corrected MMS used three fixed step counts \(4N,8N,16N\) at 16 and 32. The global radial maxima and first-axis-layer maxima use the finest step.

| Tube family | Historical global \(L_\infty\), 16 → 32 | Corrected global \(L_\infty\), 16 → 32 | Corrected first-axis-layer \(L_\infty\), 16 → 32 | Corrected interior radial \(L_2\) order |
|---|---:|---:|---:|---:|
| TRI | 2.50e-4 → 3.00e-3 | 2.23e-4 → 7.25e-5 | 1.17e-5 → 2.28e-6 | 2.09 |
| Reversed TRI | 9.40e-5 → 8.38e-4 | 9.40e-5 → 3.69e-5 | 1.04e-5 → 2.40e-6 | 2.21 |
| Hybrid | 2.52e-4 → 3.00e-3 | 1.58e-4 → 5.25e-5 | 8.33e-6 → 1.98e-6 | 2.04 |

The corrected fine-level global radial maxima are all away from the axis, at \((0.97917,0.89583)\), \((0.02083,0.95833)\) and \((0.01042,0.92708)\) respectively. The greatest corrected global radial \(L_2\) of the three is \(1.34\times10^{-5}\). Global \(L_2\) orders across the four components and all three meshes range from 1.76 to 2.21. Global \(L_\infty\) rates range from 1.27 to 2.23. The results are an experimental smooth-flow reference for the tested families, with the residual boundary and interface convergence rates carried as limitations. They do not prove a uniform asymptotic second order in maximum norm or stability on arbitrary meshes. A complete \(N=64\) three-step-count series would exceed the available budget and would strengthen the asymptotic claim.

All 18 corrected integrations (4,032 accepted steps) reached \(1/8\) exactly and satisfied the two CFL limits with \(\mathrm{CFL}=0.4\), without rejections or nonfinite or inadmissible states at evaluated points. The minimum accepted cell density and pressure were 1.00095 and 1.00127. The maximum absolute step and final balance defects were \(1.79\times10^{-15}\) and \(6.06\times10^{-16}\). The maximum raw temporal difference ratio across 744 component/norm/region/level comparisons is 0.0433%. The maximum qualified Richardson ratio is 0.0145%. Three comparisons have no such estimate, and all raw ratios stay below the 10% target.

## Reproduction and scope

The results are archived in `output/verification/euler-axis-corner.nwt4eE0E/`. The raw probe rows include cell geometry and fit metrics, signed integrated and analytic face fluxes, exact and numerical geometric sources, prescribed and reconstructed traces, boundary Jacobians, the Arnoldi columns and their projected corner components. `ritz.csv` lists the Ritz values and residuals. `comparison.csv` joins the corrected regional norms and time estimates to the historical table. The `*-corner-history-*.csv` trajectories record 33 equally spaced observations of both corner parents and the locations and signed values of the global peaks. The archive has checksums, a timing ledger, numerical sentinels, and local validation logs.

From the configured pinned GCC Release build with the optional verification targets enabled:

```bash
set -e
build=.quality-tools/build/gcc-release
.quality-tools/cmake-4.5.1/bin/cmake --build "$build" --parallel 5 --target cfd_axisymmetric_euler_mms
pilot=$build/cfd_axisymmetric_euler_mms
mkdir -p output/verification
out=$(mktemp -d output/verification/euler-axis-corner-recheck.XXXXXXXX)
for mesh in tri tri-reversed hybrid; do
  for n in 16 32; do
    for mode in corner-parity corner-corrected; do
      /usr/bin/time -p timeout --kill-after=.25s 7s "$pilot" axis "$n" "$mesh" "$n" 8 "$mode" \
        > "$out/$mesh-$n-$mode.csv" 2> "$out/$mesh-$n-$mode.log"
    done
  done
  /usr/bin/time -p timeout --kill-after=.25s 18s "$pilot" axis 32 "$mesh" 16 8 ssprk2-axis \
    > "$out/$mesh-corrected-mms.csv" 2> "$out/$mesh-corrected-mms.log"
  /usr/bin/time -p timeout --kill-after=.25s 7s "$pilot" axis 32 "$mesh" 32 8 corner-history \
    > "$out/$mesh-32-corner-history-corrected-8.csv" 2> "$out/$mesh-32-corner-history-corrected-8.log"
done
for mode in corner-wide corner-linear corner-point corner-fixed; do
  /usr/bin/time -p timeout --kill-after=.25s 7s "$pilot" axis 32 tri 32 8 "$mode" \
    > "$out/tri-32-$mode.csv" 2> "$out/tri-32-$mode.log"
done
for n in 16 32; do
  /usr/bin/time -p timeout --kill-after=.25s 7s "$pilot" axis "$n" quad "$n" 8 corner-parity \
    > "$out/quad-$n-corner-parity.csv" 2> "$out/quad-$n-corner-parity.log"
done
source tools/quality-versions.sh
quality_python_paths
OPENBLAS_NUM_THREADS=1 timeout --kill-after=.25s 5s "$cad_dir/python" -B \
  verification/compressible/analyze_axisymmetric_euler_corner.py "$out" \
  --historical output/verification/euler-tri-hybrid-rk2.3asBYEEG/evolution.csv
```

The corrected history command uses the current default. To reproduce the historical trajectories and the failing regression from the same source, compile a temporary copy of `AxisymmetricEulerReconstruction.cpp` with `axis_support` set to false. Link its object before the unchanged release archives in the existing link commands for the MMS pilot or spatial test. Use `corner-history` with the same mesh and level on that binary and pass factor 4 or 8. This retains the real solver's RK stages, native boundary closure, time guards and ledger. It changes only the reach selected by the automatic policy.

The three corrected MMS jobs at both levels took 11.11, 11.07 and 10.43 s respectively on the local workstation. The cumulative process elapsed budget for the numerical work, reductions and scientific checks is 91.39 s, accounting for independent jobs individually. The extra 120 s analysis budget recorded 42.26 s for 35 affected translation units and 3.24 s to recheck the probe after fixing its initial reference-member diagnostics. The final blocking policy and all existing advisory rules were used. Full pinned clang-format and the repository Python syntax check passed. The four targeted Euler tests passed with GCC Release and Clang 23.1.7 ASan/UBSan, and the final corner pilot also passed ASan/UBSan at \(N=16\). Leak detection follows the repository setting. The previous archives verify against their checksums. No general CTest, mesh-signature campaign, F4, or benchmark was run.
