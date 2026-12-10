# Loss of damping in steady Scalar LU-SGS

This study starts from `f7b7e9d` and the local [steady LU-SGS prototype](AxisymmetricEulerSteadyLuSgs.md). It uses the tight converged TRI and hybrid N=32 fields from the [topology qualification](AxisymmetricEulerSteadyLuSgsTopologies.md). Both tubes use Rusanov, polynomial AxisParity, no slope limiter, conservative positivity contraction and the same analytic MMS forcing. The [first-order implicit analysis](AxisymmetricEulerLuSgs.md) supplies the frozen face blocks, the [axis-corner study](AxisymmetricEulerAxisCorner.md) documents the existing stencil correction, and the [IRS campaign](AxisymmetricEulerSteadyIRSCampaign.md) supplies the stationary verification protocol.

**Decision.** Retain Scalar LU-SGS unchanged and move on to nonsmooth flows. CFL 4 remains the time-to-convergence reference on the qualified smooth configurations. At CFL 6 the SGS factorization contributes to the TRI instability. On hybrid, solving the unfactored approximation exactly exposes a stronger outlet-side mode. Reducing the factorization defect halfway damps the leading detected oscillatory modes on both grids in this local test. That experiment requires a sparse solve, and the available evidence gives no corresponding time-to-convergence improvement.

## Operators and independent checks

Let \(R\) be the integrated residual with the update sign, \(-\sum_f S_f\widehat F_f+S_{\rm geom}+S_{\rm MMS}\). Internal face fluxes have opposite contributions in owner and neighbor cells. \(J_R=\partial R/\partial U\) differentiates the whole reconstructed operator including admissible Farfield closures and the reconstructed geometric pressure source. The prescribed MMS source is held fixed.

For the accepted field let \(W_i\) be the assembler's sum of area-weighted wave speeds, including physical boundary faces of nonzero measure, and \(M_i=(V_i/\Delta\tau_i)I_4\), where \(\Delta\tau_i=C V_i/W_i\). The implicit approximation is \(A_{\rm approx}=M-J_{\rm approx}\). It uses the cell-mean Rusanov flux with frozen wave bounds in its off-diagonal blocks. With the owner normal, the blocks of \(A_{\rm approx}\) for the owner–neighbor and neighbor–owner rows are \(S_f(\mathcal A_R-\lambda_f I)/2\) and \(-S_f(\mathcal A_L+\lambda_f I)/2\), respectively. The scalar diagonal includes \(S_f\lambda_f/2\) for each incident internal or slip-wall face. The axis has zero revolved face area. Farfield contributes through \(R\) and \(M\). The geometric pressure source contributes through \(R\). Neither contributes a derivative block to \(A_{\rm approx}\).

Writing \(A_{\rm approx}=D+L+U\), the actual forward/backward pair solves
\[
 P=(D+L)D^{-1}(D+U)=A_{\rm approx}+LD^{-1}U.
\]
At an exact stationary state in the full-step, differentiable regime, the iteration maps are
\[
 \begin{split}
 G_{\rm exact}&=I+(M-J_R)^{-1}J_R=(M-J_R)^{-1}M,\\
 G_{\rm approx}&=I+A_{\rm approx}^{-1}J_R,\\
 G_{\rm SGS}&=I+P^{-1}J_R.
 \end{split}
\]
The implementation adds the computed direction to the state. State derivatives of the inverse update operator multiply \(R\) and vanish at a root. The archived N=32 fields have maximum componentwise \(\lvert R_i/V_i\rvert\) of \(4.51\,10^{-8}\) on TRI and \(6.51\,10^{-8}\) on hybrid in MMS units. The maps freeze the update operator there. The paired nonlinear trajectories below check the effect of this approximation.

The diagnostic rebuilds the implicit coefficient matrix from geometry, wave speeds and the verified frozen normal flux blocks. On three independent test right-hand sides, direct multiplication by \(P\) recovers the input from the production sweep to at most \(2.48\,10^{-16}\) relative error. The independently populated sweep agrees with the production direction to \(2.01\,10^{-16}\). Direct sparse solves of the selected diagnostic matrices have linear residuals up to \(5.82\,10^{-16}\). Multiplication by \(A_{\rm approx}\) after a production sweep leaves a relative algebraic residual between 4.7% and 8.7% on those same probes. The latter is the expected consequence of applying \(P^{-1}\).

### Dense reference on TRI N=8

The archived field met a \(10^{-8}\) stopping tolerance. The 512-variable centred-difference \(J_R\) is reused after verifying the archive. Its relative Frobenius difference between the two perturbation sizes is \(1.45\,10^{-6}\). Dense direct solves and full eigenspectra give the following local radii.

| CFL | \(\rho(G_{\rm exact})\) | \(\rho(G_{\rm approx})\) | \(\rho(G_{\rm SGS})\) | \(\lVert P-A_{\rm approx}\rVert_F/\lVert A_{\rm approx}\rVert_F\) |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 0.932570 | 0.963700 | 0.967913 | 0.161 |
| 6 | 0.886239 | 0.958449 | 0.972549 | 0.197 |
| 8 | 0.838502 | 0.981158 | 0.991172 | 0.219 |

The two archived production action matrices at CFL 4 and 8 agree with the new independent dense SGS action to within \(3.70\,10^{-16}\) relative Frobenius error. On this grid the exact implicit map gains damping as CFL rises. Approximation of \(J_R\) changes that trend at high CFL, and the sweep adds a further difference. The N=8 comparison supports the algebraic partition and is confined to that small grid.

## Oscillatory modes on TRI and hybrid N=32

The large-grid reference applies \(J_R\) through centred reassembly. Arnoldi with two orthogonalization passes uses 144–224 vectors in the reported full projections, with shorter projections and local, global or mode-seeded starts. A sparse direct solve applies \(A_{\rm approx}^{-1}\), and sweeps apply \(P^{-1}\). The physical residual is identical for all operators. There is no dense global \(J_R\) or exact \(M-J_R\) solve at N=32. The isolation test uses the same \(D,L,U\) and replaces \(P\) by \(A_{1/2}=A_{\rm approx}+\tfrac12 LD^{-1}U\) in a sparse direct solve.

The norm of a conservative perturbation is \(\|z\|_2\), with \(z_{i,k}=\sqrt{V_i}\delta U_{i,k}/q_{{\rm ref},k}\). The MMS has unit scales for \(\rho_{\rm ref}\) and \(u_{\rm ref}\), so \((\rho_{\rm ref},\rho_{\rm ref}u_{\rm ref},\rho_{\rm ref}u_{\rm ref},\rho_{\rm ref}u_{\rm ref}^2)=(1,1,1,1)\). Each real product evaluates at maximum scaled component perturbation \(3\,10^{-6}\), with \(10^{-5}\) for a step-sensitivity check. The complex residuals in the table apply the two real products independently to the unit Ritz vector. Their magnitudes are direct defects \(\|Gv-\lambda v\|_2\). Changing the step in these checks changes the selected actions by at most \(4.31\,10^{-8}\). The two starts recover the CFL 6 SGS unstable pairs to within \(9\,10^{-7}\) in modulus. No FD assembly activates positivity contraction. These checks assess the observed local pairs. They give no error bound on eigenvalues of a non-normal operator.

| Grid | CFL | Map | Representative \(\lambda\), positive imaginary part | \(\lvert\lambda\rvert\) | Direct defect |
| --- | ---: | --- | --- | ---: | ---: |
| TRI | 4 | SGS | \(0.781444+0.584789i\) | 0.976029 | \(5.68\,10^{-9}\) |
| TRI | 6 | SGS | \(0.731057+0.686674i\) | 1.002978 | \(7.08\,10^{-9}\) |
| TRI | 6 | Unfactored | \(0.688411+0.698247i\) | 0.980540 | \(4.52\,10^{-7}\) |
| TRI | 6 | Half factorization defect | \(0.717584+0.681852i\) | 0.989873 | \(1.38\,10^{-8}\) |
| Hybrid | 4 | SGS | \(0.779907+0.583194i\) | 0.973843 | \(6.54\,10^{-9}\) |
| Hybrid | 6 | SGS | \(0.729038+0.684729i\) | 1.000175 | \(1.12\,10^{-8}\) |
| Hybrid | 6 | Unfactored | \(0.575696+0.823541i\) | 1.004811 | \(3.37\,10^{-8}\) |
| Hybrid | 6 | Half factorization defect | \(0.593352+0.795169i\) | 0.992150 | \(2.58\,10^{-8}\) |

At CFL 4 the table selects the largest detected pairs in the band \(\operatorname{Im}\lambda\ge0.4\), which covers the oscillations under study. The larger-modulus, lower-frequency CFL 4 candidates remain insufficiently resolved. For example, the TRI candidate at modulus 0.9942 has defect 0.0214. The table therefore does not report a full N=32 spectral radius or certify absence of other unstable modes. No N=32 CFL 8 run is needed for the CFL 4–6 comparison.

The squared modal norm is summed over cell centers at \(r<h\) for the first radial strip with \(h=1/32\), at \(x<1/8\) or \(x>7/8\) for the ends, and at \(r<1/8\) intersected with the ends for the axis–end patches. The hybrid interface layer consists of cells sharing a TRI/QUAD face. The masks overlap. The peak is the center of the cell with the largest squared modal norm.

| Grid, map and CFL | First strip | Ends | Axis–end patches | Interface layer | Peak \((x,r)\) | \(\rho,\rho u_x,\rho u_r,\rho E\) fractions |
| --- | ---: | ---: | ---: | ---: | --- | --- |
| TRI SGS 4 | 80.5% | 90.1% | 90.1% | — | (0.9792, 0.0208) | 5.0%, 8.4%, 3.3%, 83.3% |
| TRI SGS 6 | 81.9% | 88.1% | 88.1% | — | (0.9792, 0.0208) | 5.1%, 7.7%, 3.7%, 83.5% |
| Hybrid SGS 4 | 32.4% | 0.60% | 0.30% | 23.3% | (0.5156, 0.0156) | 6.2%, 2.4%, 7.1%, 84.2% |
| Hybrid SGS 6 | 32.3% | 2.58% | 1.57% | 18.1% | (0.5156, 0.0156) | 6.4%, 1.6%, 7.5%, 84.5% |
| Hybrid Unfactored 6 | 50.4% | 58.3% | 57.5% | 0.018% | (0.9844, 0.0156) | 6.0%, 1.8%, 8.0%, 84.2% |

Energy dominates these modes, including those near the axis. The TRI SGS mode is primarily an outlet-side axis mode, whereas the hybrid SGS mode peaks near the topology transition. The hybrid unfactored result reveals a distinct, faster-growing outlet-side mode with the same physical fluxes and sources. The data demonstrate different sensitivity to the factorization across the two topologies. They do not identify a defect in the previously corrected corner stencil or isolate Farfield, the pressure-source term, the scalar diagonal, or sweep ordering as independent causes. Those terms and the numbering were held fixed during this isolation. The earlier small-grid derivative and numbering diagnostics remain in the topology report.

## Finite-time amplification and nonlinear checks

A large transient gain can occur in directions different from the dominant eigenvector. The known stable dense N=8 SGS map at CFL 4 provides an example, with \(\rho(G)=0.967913\), \(\|G\|_{2,V}=3.464\) and \(\|G^4\|_{2,V}=3.926\). The norms bound finite-time amplification and answer a different question from the spectrum. [Trefethen, *Pseudospectra of Linear Operators*](https://people.maths.ox.ac.uk/trefethen/publication/PDF/1997_72.pdf)

For N=32, dominant right singular vectors of the projected Hessenberg powers (1, 8 and 24) supply trial inputs. The measured gains come from applying each full matrix-free map and are lower bounds at the tested horizons, subject to the FD accuracy. For the 24-step directions chosen independently at each CFL, gains at that horizon are 1.96 and 4.30 on TRI, and 1.76 and 4.22 on hybrid, at CFL 4 and 6 respectively.

The actual steady solver starts at the same archived field plus the same perturbation for both CFLs. Each comparison subtracts an unperturbed trajectory at that CFL to remove drift of the approximate equilibrium. The maximum initial scaled conservative perturbation is \(10^{-6}\) in each of two directions. One is a real direction from the verified CFL 6 SGS eigenpair. The other is selected by the CFL 6 projection for amplification over 24 iterations. The table gives the actual evolution of the weighted field difference divided by its initial norm.

| Grid | CFL | Modal input, step 24 | Modal input, step 64 | Amplifying input, step 24 | Amplifying input, step 64 |
| --- | ---: | ---: | ---: | ---: | ---: |
| TRI | 4 | 0.615 | 0.255 | 1.982 | 4.881 |
| TRI | 6 | 1.065 | 1.018 | 4.295 | 37.991 |
| Hybrid | 4 | 0.483 | 0.171 | 1.878 | 2.674 |
| Hybrid | 6 | 0.993 | 0.991 | 4.218 | 18.737 |

The maximum normalized difference between measured and linear trajectory vectors over all sampled steps is \(5.52\,10^{-6}\), relative to the predicted vector norm. All runs take 64 accepted unit-scale steps with one initial assembly and one per accepted state, no rejection, no contraction, and minimum accepted density and pressure above 1.0014 and 1.0019. The modal input oscillates even when its complex eigenvalue has modulus above one. The hybrid excess over one is so small that growth of the complex mode envelope over 64 steps is only about 1.1%, with oscillatory variation of the real norm. The much larger directional gains demonstrate why single-mode rates are insufficient to explain the archived analytic-start growth. Those runs also differ in initial residual, norm and distance to the root. The tests do not establish maximum transient gain, a global basin of attraction or a periodic orbit. Positivity contraction is uninvolved in the measured small-perturbation growth. The archived high-amplitude N=16 CFL 8 runs do activate it and lie outside the scope of this differentiable test. Their observed sustained oscillations over the recorded interval do not establish an asymptotic attractor.

## Practical decision

The prior matched CFL 4 N=32 runs reached the nominal stopping criteria in 875 steps and 3.192 s on TRI and in 750 steps and 2.367 s on hybrid. CFL 5 was slower on both grids. CFL 6 showed residual growth from the MMS means, and the present spectra and trajectories expose both weaker modal damping and substantially stronger finite-time growth near the discrete equilibrium. The QUAD annulus at CFL 8 and the axis tube at the same CFL remain different geometry and boundary controls. Neither provides a CFL guarantee for the other. The sparse solves and the half-defect comparison only diagnose the iteration. They were not timed to convergence and no production implementation of them was added. The architecture, accepted-candidate checks, spatial operator and convergence criteria remain as qualified. CFL 4 is an empirical reference limited to the reported smooth tests. The next qualification can study nonsmooth flows without extending the general MMS stability campaign.

## Reproduction and validation

The ignored archive `output/verification/euler-scalar-damping.3N7cp3Jc/` contains the diagnostic sources, launch scripts, raw projected spectra and pair residuals, both families of trajectories, timings and SHA-256 manifest. The probe builds against the validated GCC 15.2 Release libraries. The small dense comparison uses NumPy 2.3.5 in the existing local scientific Python environment. The commands below assume the same repository/build state and the sibling topology archive. Select an available logical CPU in the scripts on other machines.

```bash
ref=output/verification/euler-scalar-damping.3N7cp3Jc
(cd "$ref" && sha256sum -c SHA256SUMS)
probe=$(mktemp -d output/verification/euler-scalar-damping-recheck.XXXXXXXX)
cp "$ref"/{probe*.cpp,build.py,dense.py,run.sh,initial.sh,followup.sh,band.sh} "$probe/"
python3 "$probe/build.py"
bash "$probe/initial.sh"
bash "$probe/followup.sh"
bash "$probe/band.sh"
```

The serial, externally guarded experiments and timed validation commands used 37.37 s cumulative elapsed time, 36.87 s user CPU and 0.31 s system CPU. Diagnostic compilation, integrity reads and report generation are excluded. The archive gives the per-job ledger. Three targeted GCC Release CTest suites and the same three Clang ASan/UBSan suites passed, together with the exhaustive repository C++ formatting check using LLVM 23.1.7 and the syntax check of the archived Python scripts. The production units are unchanged. Existing clang-tidy results are reused and no new clang-tidy run is included. The full regression suite and historical campaigns were not rerun. No F4 was run.
