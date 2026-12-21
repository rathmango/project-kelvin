# P5-A · Strong material preimages

## Decision

**[MEASURED] All 40 preimages clear both stretch targets on the finer rule.** The largest interior error is \(3.022\cdot10^{-6}\) at 6d. The largest complete lower error is \(5.019\cdot10^{-5}\) on the U axis power. The P4-C §4.4 expression is **0.000733** on the raw columns and **0.000762** in their orthonormalized span at the planning value 3.5 for \(\|K\|\). This is a small contribution against 0.15 on this 40-dimensional span.

**[MEASURED] Uniform inverse stability fails the numerical check.** The reduced and coupled projections cost 34.45 and 34.50 restricted to the computed preimage span. The full 375-variable test gives millions. Neither the inferred rank of a continuum correction nor the proposed Newton ceiling follows from these columns.

**[MEASURED]** The cached calculation took about **98 seconds**. After factorization the median single solve took **0.724 ms**. Recovering all 40 coefficient vectors together took 4.34 ms, about **0.108 ms per column**. The timings exclude evaluation of the independent residual rows from the individual solves.

**[CONDITIONAL]** At that batch throughput, 50, 200 and 500 right-hand sides would take respectively **5.42, 21.69 and 54.22 ms** after setup. At most 375 independent trial directions are available in this section. The 500-column projection concerns computational cost only. No defect or capture guarantee for a larger rank follows.

## Which corner powers are forced?

**[PROVED]** Write \(t=\pi/\arccos(-1/3)=1.64426777\ldots\), \(n=2t-1=2.28853554\ldots\). One must distinguish a vertical Dirichlet corner, the coupled normal field and a chosen planar extension. In the tangent cone the first has roots \(kt\). For the second, [the link calculation, §2.2](core_lemma_h52_dtn_audit.md) gives the following positive roots strictly between 1 and \(2t\).

| [PROVED] site | roots | source of the first root |
| --- | --- | --- |
| D = 6d | \(t\) | ND half-sector |
| A = 24k | \(t,n\) | \(-1\) eigenspace, then \(\cos(\alpha z)=-1/3\) |
| U = 16i | \(n\) | \(\cos(\alpha z)=-1/3\) |

**[PROVED]** At a full-sector Dirichlet root, \(-r^t\sin(t\theta)/t\) has outward derivative \(r^{t-1}\) on both rays. On the short even half-sector use its even restriction about the bisector. Applying the mirror and signed triple projections gives exactly the five local forcing patterns of [P4-A §2](p4a_explicit_Q_and_compact_K_spec.md), up to normalization. Write \(b,d,a\) for the columns of \(P\). At A the three patterns are \((1,0,b),(0,1,d),(0,0,-a)\). Each is orthogonal to the resonant vector \((1,-1,d-b)\). At U the two are \(b-a,d\) and there is no coupled root at \(t\). A pure leading flux thus admits a clamped power response even at U. The five fluxes alone do not require a leading logarithm or five independent nonzero \(r^t\) edge coefficients.

**[PROVED]** In the frozen problem the five scalar endpoint inputs set affine slope data at D, A (three directions) and U. Interpolating the raw endpoints in arclength gives a further linear flux term. A linear flux, including a secondary unit flux proportional to \(r\), enters at field order 2. A constant pressure source has the same order, with a quadratic particular solution. Two is not a link root. The volume row sets a global constraint and supplies no local edge forcing. A Gaussian times a cosine in logit coordinates, multiplied by \(\sqrt\rho\) before the Bessel transform, is flat to every algebraic order in the physical distance at either end.

**[CONDITIONAL]** In a corner expansion, a coefficient of relative order \(t-1\) acting on an order-\(z\) mode shifts the field order to \(z+t-1\). Applied to affine data this can reach \(t\), and applied again it reaches \(n\). Further candidates include \(t+1,3t-2,2t\). At a simple root a nonzero resonant projection requires one extra log power by differentiation of the radial Mellin family. This explains the logs retained for endpoint forcing and repeated interactions. At U the locked cone lacks the lower homogeneous \(t\) mode. The coefficient shift is an upper envelope across sites. A curvature term allowed by this counting may cancel. Every data class can excite allowed homogeneous amplitudes through the global solve.

**[OPEN]** An exact expansion with all its nonzero coefficients for each global solution would require existence of that solution and a corner remainder theorem for its gauge. The cone calculation fixes the local exponents and flux compatibility. It cannot establish those nonvanishings. No leading exponent of the planar minimum extension is assumed here.

## Conforming trial fields

**[PROVED]** On a regular unit-side pentagon let \(d_i\) be the inward affine distance to side \(i\), normalized to one at its preceding vertex. Indices are cyclic. Let \(W_i\) be the product of the three nonincident distances divided by the sum of the five such products. On edge \(i\), \(W_i=1-s,W_{i+1}=s\), and \(W_i d_{i-1}=s(1-s)\). This last function vanishes on the other edges. For the planar chart use vertex interpolation plus this edge factor times the physical deviation from the chord divided by \(s(1-s)\), evaluated at
\[
 s=|z-z_i|/(|z-z_i|+|z-z_{i+1}|).
\]
The ratio is smooth away from vertices and requires no interior transition circle. On e12 and the axis the reference side joins both reflected halves. Use the actual P4 branches in this definition.

**[PROVED]** Vertex increments and transverse frames are exactly those of P4-A §1. The global trace corrections multiply the edge factor by alternating cosine/sine modes centered at the midpoint, damped by the exponential of minus frequency times inward distance. The reflected e12 has only cosines. Near each vertex use local polar coordinates, opening \(2\phi=3\pi/5\) in the reference plane. The two ramps \((1\pm\theta/\phi)/2\) carry the same radial edge coefficients on all incident copies. Reverse the assignment when reversing a side and use the cyclic image on F1a. Interior angular functions are \(P_j-P_{j+2}\) in \(\theta/\phi\), with \(P_j\) Legendre polynomials. The global interior basis consists of polynomials times the product of the five distances. Both types vanish on every side. Parity in the two graph frames is respectively \((+,-,+)\) and \((+,-,-)\). Reflection of the full sectors and parity selection in the fixed sector give the stated action through the seam. These identities enforce incidence and symmetry at the function level under the P4 chart hypotheses.

**[PROVED]** The local radial list before numerical orthogonalization is
\[
 (1-2r)_+^k(2r)^z\log^j(2r),
 \quad (z,j)=(t,0:1),(2,0),(n,0:2),(t+1,0),(3t-2,0),(2t,0:1).
\]
It also contains Gaussians on \(\log(2r)\) with the same cutoff. The Gaussian terms are flat at zero. All exponents exceed \(3/2\), so all four squared material integrands of the affine-subtracted terms are bounded radially by integrable multiples of \(r^{2z-4}(1+|\log r|^{2j})dr\). The cutoff has matching jets through order two. The same argument applies after the regular linear part of a chart whose remainder obeys scaled derivative bounds of order \(r^t\) through three derivatives, provided the chart is invertible with bounded inverse derivative. Thus no numerical tip cutoff is needed in defining the trial fields.

## Implementation and measurement protocol

**[MEASURED]** From the repository root run

```sh
/Users/mingyu/project-kelvin/.venv/bin/python -B research_v2/proto_p5a_enriched_preimages.py
```

**[MEASURED]** The [results and QD cache](p5a_preimage_results.json) contain two separate sets of graph jets. The default rebuilds the basis, material lifts, interior elimination, Schur factors, all columns and both residual Grams. For a cold rebuild run the same command with `--edges`, then `--refresh`, then `--weld`, then the default. The first command replaces the results with an edge-only cache. The cold bulk pass alone took 376 seconds with concurrent work.

**[MEASURED]** The cache uses the locked RECT48 coefficients of [P4-C](exact_smooth_center.py), with QD intersection solves and graph derivatives through order three. The curved sides are evaluated from chord differences computed before rounding. Edge parameter logits use 721 samples on \([-36,36]\). A ninth-degree interpolant of the chord remainder divided by \(s(1-s)\) supplies the chart. For e12 the half profile was reflected after removing the full chord, thinning the overly dense samples within .1 in full-edge logit around the regular midpoint. Forming the third derivative on the unthinned near-duplicate knots amplified rounding errors catastrophically. Comparison on the interior P4-A cosine nodes gave a maximum coordinate difference below \(5\cdot10^{-16}\). Speeds use the QD base slope samples at the common feet. The three lengths are .586618088, .415776008, .483374042.

**[MEASURED]** Separate QD height discrepancies at 1001 parameter logits in \([-25,25]\) give a degree-seven spline in each projected coordinate. Its differentiated jets pass through the P4-C `delta` implementation, including the conical masks, corrected axial derivative and vertical cutoff. The largest sampled absolute correction through orders 0, 1, 2 and 3 is approximately \(7.42\cdot10^{-18},3.78\cdot10^{-16},5.21\cdot10^{-14},1.08\cdot10^{-9}\), respectively. The sizes of the corrections give no bound on interpolation error. Intersections and discrepancies have been rounded to binary64 for assembly. In particular the sampling check on positions does not bound the errors of differentiated interpolation. The two areas are .437272992754 and .304525485480 on both rules. The smallest sampled absolute chart determinants exceed .2306 and .1526.

**[MEASURED]** Global degree 49 uses a real block three-term recurrence on the pentagon. Each sector has 20 angular bubbles before parity selection, plus the two boundary ramps. The radial cutoff exponent is 5. Four additional regular radial powers with exponents 7, 14, 25 and 40 resolve the outer part of this cutoff. The Gaussian centers are spaced by .30 from 0 towards −10 in \(\log(2r)\), standard deviation .444. Forty-seven radial directions survive scaled jet orthogonalization. The Fourier lift uses frequencies \(j\pi\), \(0\le j\le11\). There are 375 skeleton and pressure variables. The planar minimization uses a smaller interior test set, degree 9 without additional planar bubbles in polar coordinates, to avoid feeding unresolved products of full-degree planar derivatives and variable coefficients into the vertical solve. The norm of every realized vector includes its entire lift.

**[PROVED]** In each graph frame the material equation is [P4-A §1](p4a_explicit_Q_and_compact_K_spec.md), including pressure only on F1. For a material increment \((w,z)\) its vertical principal part is \(-\operatorname{div}(A_g\nabla z)\), and the planar terms are
\[
 \sum_i p_i A_g:D^2w_i+(p_i b_g+2A_g\nabla p_i)\cdot\nabla w_i
\]
with the summation applied to both terms. Differentiate the entire expression for the order-one residual. On a fixed boundary the angular variation is \(N\cdot\partial_\eta V\). Use the signed triple \((b,2,-a)\), projected by \(P\), and one mirror representative. The volume variation is \(12\int_{F_1}(z-p\cdot w)\). End slopes use inward P4 parameter units. In particular e12 gets the factor two when converting a full reference side to the half-edge parameter.

**[MEASURED]** Endpoint coordinates are the left singular frames of the slope map in the P4 order. The two discarded singular values are below \(6\cdot10^{-13}\). The seven raw endpoints enter affine subtraction before the five independent point rows are appended. The actual open-edge rows are retained in full. For each half pentagon the rule splits the five half-sector Voronoi cells into a radial part through .5 and the remaining region to the cell wall. Angular and outer radial Gauss orders are 18 and independently 23. The inner 22 geometric panels use 8 and 11 Gauss points, beginning at \(e^{-25}/2\). This gives 17,460 versus 30,475 nodes per half face. The second rule rebuilds Cartesian jets and applies the fixed computed coefficients before contraction. It does not redo either minimization. The FFT uses 1536 versus 3072 points on \([-24,24)\), shifting the finer grid by half a fine step to avoid reuse. Both apply the same P4 smoothstep over absolute logits 15 to 20. The target powers use the .001 physical cutoff and factor 128 in P4-A. The 29 additional normalized modes in \(\rho^{-1/2}\) coordinates are \(e^{-(x/1.3)^2/2}\cos(.65jx)\), with \(j=1,\ldots,8\) on e12 and \(1,\ldots,7\) on each remaining row. This uses the 40-column alternative.

**[MEASURED]** The interior squared density is \(|F|^2/d+d|DF|^2\). The material density is exactly the P4-B §4.1 expression with \(d=\min(.14,\operatorname{dist}(y,\mathcal V))\), cap-only affine subtraction for orders zero and one, multiplicities \(1,2,1\) and \(1,3,3,1\) on orders two and three, the jet squares of all vertices, full reflected areas and a single pressure square. Below reference radius \(2\cdot10^{-7}\) the zeroth-order material subtraction uses the leading homogeneous chart remainder from the radial derivative divided by \(t\) and the smooth Taylor remainder from the gradient difference divided by two. This stabilizes cancellation in that norm only.

**[OPEN]** Absolute tail errors, chart invertibility between samples, exact continuum minimum extensions, and roundoff enclosures remain unverified. An order-\(t\) field has only \(t-3/2\simeq .1443\) exponential decay in the norm on the cylinder. The second Gauss rule and doubled FFT check resolution within the sampled window. Neither tests the entire infinite cylinder. All numerical thresholds below are quadrature statements.

## Elimination, prices and interpretation

**[PROVED]** For fixed skeleton coefficients the vertical least-squares problem uses only the zero-boundary bulk basis after the planar lift is chosen. Denote the resulting linear trial map by \(L\). Write \(T\) for the complete sampled lower rows of \(L\), \(D_L\) for its remaining strong interior rows, \(G=L^*L\) in the material metric and \(R^*GR=I\). Then the weighted fit in this graph is
\[
 X=R[(TR)^*(TR)+w^2R^*D_L^*D_LR]^{-1}(TR)^*U.
\]
This is the normal equation of the restricted problem. It need not be optimal if independent bulk directions or a different lift are allowed.

**[MEASURED]** The code reuses the same basis matrices and all lift factors for the whole batch. A scaled Cholesky factor with rectangular residual refinement handles each Dirichlet block. The degree and radial spaces overlap numerically. When the normalized bulk Gram loses definiteness the code adds \(5\cdot10^{-13}I\) before five solves with the same factor, recomputing the rectangular residual each time. A single shared reduced Cholesky factor in `SharedSolve` suffices for all right-hand sides at a given weight. The sweep factors separately for each alternative weight. `full` also produces the three bulk coefficient arrays on each face. The independent rule contracts the trial coefficients with newly evaluated jets. Its residuals have no projection onto the Schur image or the Dirichlet test space.

**[PROVED]** For an inverse diagnostic take orthonormal tests in the Dirichlet image. In these coordinates the tested triangular section has diagonal blocks \(I,TR\), lower left \(C\) from the bulk rotations and volume. With \(TR=U_T\Sigma B^*\), set \(L_T=B\Sigma^{-1}\) and \(Y=-L_T U_T^*C\). The inverse sends \((f,g)\) to \((f,Yf+L_Tg)\). Its squared norm is the top eigenvalue after pulling back the full trial material Gram, including its bulk–skeleton cross block. This justifies the calculation for the projected triangular section, conditional on exact elimination. Numerically small singular directions in the bulk test whitening are discarded. The retained inhomogeneous error \(D_L\) is omitted only in this inverse diagnostic.

**[PROVED]** For normalized but nonorthogonal targets use \(B_U\) with \(B_U^*U^*UB_U=I\). Each residual Gram changes by congruence \(B_U^*G_{\rm res}B_U\). Only this orthonormal version has the immediate [P4-C §4.4](p4c_smooth_center_and_continuum_M.md) interpretation with \(\|V\|\le\|K\|\). The requested raw expression is also useful for comparing columns. Neither expression evaluates the actual operator product \(HV\) on the unseen complement.

## Validation

| [MEASURED] rule at \(w=42.2\) | max interior | max lower | \(\sqrt{\lambda_{\max}G_I}\) | \(\sqrt{\lambda_{\max}G_A}\) | \(3.5(g_A+42.2g_I)\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| assembly | 2.1101e-6 | 5.0187e-5 | 2.5733e-6 | 5.4359e-5 | 0.00057033 |
| independent | 3.0214e-6 | 5.0188e-5 | 3.6726e-6 | 5.4360e-5 | 0.00073270 |
| independent, targets orthonormalized | — | — | 3.7526e-6 | 5.9278e-5 | 0.00076173 |

**[MEASURED]** Here \(g_I,g_A\) denote the two square-root Gram prices. With the actual P4-A finite \(K\) norm 3.4409132 the two independent expressions are 0.00072033 and 0.00074887. No new continuum value of \(\|K\|\) is inferred. Reconstructing the full fields independently raises the peak interior error by 43%. The largest individual ratio is 2.25 and the largest absolute change is \(9.12\cdot10^{-7}\) or less. This is evidence of interior under-resolution, so the assembly rule alone would be overoptimistic. The maximum absolute lower-row norm change is below \(3\cdot10^{-9}\). Every material norm changes by less than 0.016% relatively. The two grids agree on which thresholds pass.

**[MEASURED]** Among the eight assembly weights from .25 through 42.2, 42.2 gave the smallest raw Gram expression. On the independent grid weight 12 gave maxima \((3.4971\cdot10^{-6},4.3979\cdot10^{-5})\) and price 0.000781. The corresponding worst weighted terms at 42.2 are \(1.2751\cdot10^{-4}\) and \(5.0189\cdot10^{-5}\). Both clear .001. Only the second clears .0001. The sweep does not identify a global optimum.

| [MEASURED] tested skeleton | dimension | reduced inverse | coupled inverse |
| --- | ---: | ---: | ---: |
| all | 375 | 7.195e6 | 7.719e6 |
| relative interior tolerance 1e-4 | 261 | 20919 | 23116 |
| relative interior tolerance 1e-5 | 231 | 941.0 | 1022.7 |
| span of 40 fitted responses | 40 | 34.45 | 34.50 |

**[MEASURED]** For the middle two diagnostics retain the eigenspace of \(R^*D_L^*D_LR\) below the squared tolerance. No such restriction enters the preimage solve. Bulk whitening retained 5905 directions by keeping eigenvalues above \(10^{-5}\) in the rectangular Gram after preconditioning with a relative diagonal addition of \(10^{-11}\). The projected Dirichlet inverse is 5.16. These prices are sensitive to the choice of space. The least stable unit-material trial has assembly interior error \(3.49\cdot10^{-6}\), twenty-five times its lower norm. Omitting this error in that projected section is consequential.

**[MEASURED]** Re-evaluating that last singular direction against zero on the independent grids gives material norm 0.99999336, interior norm \(4.2160\cdot10^{-6}\) and lower norm \(1.3899\cdot10^{-7}\). The ratio of material to combined residual norm is about \(2.37\cdot10^5\) even without projecting away the interior error. This warning survives the quadrature change. It pertains to the implemented finite lift. The much smaller 40-column price is a restriction to a selected span.

**[OPEN]** The reduced planar lifting space can charge a large material norm to near-cancellations between the global and local representations of the same edge. The present finite calculation cannot separate this gauge effect, insufficient interior testing and a possible continuum obstruction. A separate test should minimize the planar lift over a richer zero-trace space and track the problematic singular vectors under angular and log-window refinement. The 40 successful columns impose no small-error condition on all the other directions.


## Column ledger

**[MEASURED]** Each row uses the independent rule. The time is the mean of five single-column calls with all bulk coefficients recovered. The [JSON](p5a_preimage_results.json) also gives the training row, pressure, target Gram and all three Grams on each grid.

| column | interior | lower | material | ms |
| --- | ---: | ---: | ---: | ---: |
| A_b | 5.7243e-07 | 4.7076e-05 | 1.89504 | 0.744 |
| A_2 | 4.6390e-07 | 4.5838e-05 | 2.36937 | 0.745 |
| A_a | 4.3758e-07 | 4.6999e-05 | 2.77778 | 0.720 |
| U_return | 4.1009e-07 | 4.7009e-05 | 2.46923 | 0.710 |
| U_axis | 5.1060e-07 | 5.0188e-05 | 3.87708 | 0.719 |
| 6d | 3.0214e-06 | 4.2922e-05 | 28.2438 | 0.758 |
| 24k_1 | 7.4222e-07 | 1.2718e-05 | 11.6295 | 0.728 |
| 24k_2 | 1.2881e-06 | 1.9153e-05 | 16.2092 | 0.720 |
| 24k_3 | 2.7634e-06 | 4.1347e-05 | 28.5404 | 0.729 |
| 16i | 7.3812e-07 | 1.2677e-05 | 14.6084 | 0.718 |
| volume | 1.2630e-07 | 2.0710e-06 | 21.7033 | 0.722 |
| 12-cos1 | 2.2779e-07 | 3.9114e-06 | 2.34754 | 0.726 |
| 12-cos2 | 1.1310e-07 | 2.8109e-06 | 2.10114 | 0.714 |
| 12-cos3 | 1.2271e-07 | 2.9309e-06 | 2.14609 | 0.727 |
| 12-cos4 | 9.6222e-08 | 2.2146e-06 | 2.21911 | 0.718 |
| 12-cos5 | 3.3181e-07 | 7.8544e-06 | 2.29394 | 0.717 |
| 12-cos6 | 4.2884e-07 | 9.6335e-06 | 2.38367 | 0.718 |
| 12-cos7 | 2.3190e-07 | 4.0570e-06 | 2.50138 | 0.718 |
| 12-cos8 | 7.1302e-07 | 1.2612e-05 | 2.62908 | 0.719 |
| 24-cos1 | 4.7939e-07 | 8.1369e-06 | 3.5979 | 0.713 |
| 24-cos2 | 1.3358e-07 | 2.0539e-06 | 3.19949 | 0.711 |
| 24-cos3 | 1.2739e-07 | 3.1117e-06 | 3.32562 | 0.716 |
| 24-cos4 | 1.9696e-07 | 2.3713e-06 | 3.43559 | 0.718 |
| 24-cos5 | 4.4174e-07 | 8.2208e-06 | 3.52283 | 0.718 |
| 24-cos6 | 4.9792e-07 | 9.5813e-06 | 3.60423 | 0.747 |
| 24-cos7 | 3.6809e-07 | 3.0759e-06 | 3.70444 | 0.717 |
| 48_1-cos1 | 3.2916e-07 | 5.2857e-06 | 3.61272 | 0.718 |
| 48_1-cos2 | 1.8412e-07 | 3.4157e-06 | 3.51853 | 0.720 |
| 48_1-cos3 | 1.8943e-07 | 3.5988e-06 | 3.67849 | 0.758 |
| 48_1-cos4 | 1.6555e-07 | 2.7195e-06 | 3.84414 | 0.740 |
| 48_1-cos5 | 4.3446e-07 | 9.5909e-06 | 4.01673 | 0.772 |
| 48_1-cos6 | 5.9717e-07 | 1.1658e-05 | 4.23504 | 0.758 |
| 48_1-cos7 | 4.4657e-07 | 4.6220e-06 | 4.56859 | 0.766 |
| 48_2-cos1 | 9.8424e-08 | 1.6913e-06 | 3.16645 | 0.762 |
| 48_2-cos2 | 2.0660e-07 | 3.5924e-06 | 3.49108 | 0.757 |
| 48_2-cos3 | 2.1332e-07 | 3.1859e-06 | 3.68641 | 0.753 |
| 48_2-cos4 | 1.3747e-07 | 2.7592e-06 | 3.88478 | 0.764 |
| 48_2-cos5 | 4.8320e-07 | 9.1008e-06 | 4.09998 | 0.752 |
| 48_2-cos6 | 7.1416e-07 | 1.0592e-05 | 4.3754 | 0.761 |
| 48_2-cos7 | 4.6807e-07 | 3.3711e-06 | 4.77554 | 0.754 |
