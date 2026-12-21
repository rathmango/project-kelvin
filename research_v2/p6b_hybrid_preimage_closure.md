# P6-B · Moment conditioning and a forced pentagon solve

[Code](proto_p6b_hybrid_P_span.py) · [Measurements](p6b_P_span_results.json) · [P5-B](p5b_continuum_compact_K_proof.md) · [P5-A](p5a_strong_preimage_solver.md)

## Decision

**[MEASURED] No closure.** The forced pentagon solve missed both sufficient tests on all 1,994 columns together. On the independent grid, the material price was **454,452** and the residual price **920.82**, against 60 and .15. Even the best lower-only fit after this fixed bulk elimination cost 1.108 on the assembly grid. The corrected trial therefore gives no inverse estimate below 7,418. The complete run took **257.73 seconds**, about 18 seconds above the four-minute target.

**[MEASURED]** The worst P5-A vector is overwhelmingly tangential. Its physical normal-to-tangential value ratio is \(2.44\cdot10^{-8}\). Polar bubbles remove about 96.5% of its squared planar material norm. This supports the gauge explanation strongly. **[OPEN]** Pure gauge in the continuum and the absence of other geometric near-kernels do not follow.

**[MEASURED]** The Legendre Gram condition numbers are \(1.818\cdot10^{234}\) at \((T,n)=(20,137)\) and \(1.953\cdot10^{239}\) at \((21,142)\). At the latter point the smallest eigenvalue is approximately \(7.896\cdot10^{-238}\). High-precision block orthogonalization makes the sampled basis usable despite the two phases.

## 1. The exact Gram and its numerical extremes

**[PROVED]** A subspace has no intrinsic basis condition number. The following convention fixes the requested one. Set \(p_j(k)=\sqrt{(2j+1)/16}\,P_j(k/8-1)\) with \(P_j(1)=1\), use \(dk\)-orthonormal polynomials, and take the two representers with prefactors \(1,i\) in the question. Thus the moment functional is divided by \(\pi\) in positive-frequency coordinates. Restoring the literal unscaled functional multiplies the edge Gram by \(\pi^2\). Six orthonormal scalars contribute an identity block.

**[PROVED]** Use a seven-dimensional *real* fiber at positive physical frequency in the order real e12, e24, e48 pair, then imaginary e24, e48 pair. Its measure is \(dk/\pi\) after multiplication of the Fourier data by \(\langle k\rangle^{3/2}\). For a unit real link eigenvector \(v_c\), put in each incident row
\[
 (1,i)\,v_{c,e}\,\langle k\rangle^{-3/2}
 e^{ik(T/2+\log L_e)}/\overline{D_c(k)} .
\]
Conjugate the entire pair at a right endpoint. On e12 retain only the real parts, which implements the even projection. Call the resulting real matrix \(B(k)\) of size \(7\times14\). In particular the real and imaginary vectors on e12 do not give two independent physical fibers. With \(W=[B p_0,\ldots,B p_{n-1}]\) the exact Gram is
\[
 G_n=\left(\frac1\pi\int_0^{16}W(k)^t W(k)\,dk\right)\oplus I_6.
\]
The endpoint phases are opposite on each two-ended arc. Orthogonality of the polynomials alone does not diagonalize this rank-seven matrix weight. Positivity of the integrated Gram follows from P5-B §2.1.

**[PROVED]** In exact arithmetic start by orthonormalizing the columns of \(B\). Write \(x=k/8-1\) and apply the symmetric multiplication operator \(x\) to each successive block \(Q_j\). Orthogonalize against the previous and current blocks, then factor the residual as \(Q_{j+1}R_{j+1}\) with triangular \(R_{j+1}\). Self-adjointness and degree show inductively that the residual is orthogonal to every earlier block. This gives a nested isometry and needs only fourteen columns per step. Propagate the same recurrence on the shifted Legendre coefficients using
\[
 xp_j=b_{j+1}p_{j+1}+b_jp_{j-1},\qquad b_j=j/\sqrt{4j^2-1}.
\]
If \(Q=WC\), then \(C^t G_{\rm edge}C=I\), so \(\lambda_{\min}(G_{\rm edge})=\|C\|_2^{-2}\). No subtraction of two nearly equal eigenvalues is required.

**[MEASURED]** The code evaluates the complex weights with mpmath, then uses scaled Python integers for the block recurrence at 504 bits for \(T=20\) and 482 for \(T=21\). Only small local Cholesky steps are used. The initial 384 Gauss nodes and weights and cached lengths are binary64. The same exact binary node is used for \(x\) and for high-precision evaluation of \(8(1+x)\), including the phases. Independently rounding those two arguments spoils the cancellation. The largest singular values of the weighted synthesis matrix and coefficient matrix are computed in binary64 after rescaling. The endpoint evaluation of the coefficient recurrence is checked separately in fixed point. The table gives spectral estimates, without interval certification.

| n | rank | minimum, T=20 | condition, T=20 | minimum, T=21 | condition, T=21 |
|---:|---:|---:|---:|---:|---:|
| 10 | 146 | 5.335e−7 | 1.548e8 | 5.389e−7 | 1.530e8 |
| 25 | 356 | 1.563e−8 | 9.302e9 | 2.077e−8 | 7.004e9 |
| 50 | 706 | 1.982e−19 | 7.672e20 | 1.843e−18 | 8.252e19 |
| 100 | 1406 | 2.905e−122 | 5.291e123 | 4.405e−115 | 3.489e116 |
| 137 | 1924 | 8.482e−233 | 1.818e234 | 2.651e−221 | 5.816e222 |
| 142 | 1994 | 1.033e−249 | 1.493e251 | 7.896e−238 | 1.953e239 |

**[MEASURED]** At \(T=21,n=142\), changing the quadrature from 344 to 388 nodes gave \(7.89554\cdot10^{-238}\) and \(7.89561\cdot10^{-238}\). At \(T=20,n=137\), 352 and 392 nodes gave \(8.48196\cdot10^{-233}\) to the digits shown. A 410-bit, 342-node trial at \(T=21\) gave \(\|Q^tQ-I\|_\infty=2.20\cdot10^{-4}\). The final block recurrence gives below \(2\cdot10^{-14}\) on both sampled grids after conversion to binary64. The large coefficients are used for pricing only. All solves use the orthogonalized samples directly.

**[CONDITIONAL]** The two design Grams lose about 778 and 795 bits respectively under generic perturbations. Even direct synthesis has the square-root condition numbers, about 389 and 397 bits of loss. Direct Gram whitening or generic QR on the original rows at 169 bits or binary64 cannot be relied upon. This does not rule out algorithms exploiting still more analytic structure. **[OPEN]** Exact enclosures of the length-dependent extrema and a validated continuum isometry remain outstanding.

## 2. Gauge probe

**[MEASURED]** Rebuild the P5-A section with its degree-nine planar extension and no planar angular bubbles. For the 375 skeleton and pressure columns whiten by the sampled material Cholesky factor and take the last right singular vector of the weighted lower map. With the smaller accumulation batches the reciprocal singular value is \(7.228\cdot10^6\), within 0.5% of P5-A. Re-evaluating the vector on the second rule gives material 0.99999336, interior \(4.216\cdot10^{-6}\) and lower \(1.384\cdot10^{-7}\).

| [MEASURED] independent two-face comparison | normal | tangential |
|---|---:|---:|
| True velocity in physical area \(L^2\), restoring the affine jets | 8.975e−13 | 3.683e−5 |
| Project each weighted material jet on the local normal or tangent plane | .0067503 | .999971 |

**[PROVED]** The first row uses \(N=(-\nabla h,1)/W\), \(f=N\cdot V\), \(V^\top=V-fN\). The second uses \(N\cdot D^jV\) after the prescribed subtractions, so it omits derivatives of \(N\) that occur in \(D^jf\). A varying normal can give nonzero projected jets even for a purely tangential field.

**[MEASURED]** Hold the trace fixed and project the worst vector's two planar components onto the zero-trace polar bubbles on the independent grid, using all 47 radial functions and the first 12 angular bubbles before parity. The planar norm drops from .999412 to .185699 even with the global coefficients fixed. The vertex term costs only \(3.64\cdot10^{-11}\). This checks excess interior lift cost for the same trace. A complete re-solve with the exact planar minimizer and a bound on the rest of the spectrum are **[OPEN]**.

## 3. Hybrid experiment

**[PROVED]** For \(z=1.5+ik\) let \(v_c=\sin(\alpha z)\widehat Y_c/[z(\cos(\alpha z)-c)]\). The sector extension of its two endpoint traces uses
\[
 \frac{\sin(z(\alpha-\theta))}{\sin(\alpha z)}v_{\rm left}
 +\frac{\sin(z\theta)}{\sin(\alpha z)}v_{\rm right}.
\]
Substitution gives the P5-B low-band harmonic symbol, with the incidence signs on the scalar normal components. Recover the outgoing Fourier data by conjugating right ends and translating by \(e^{-ik\log L}\). All inputs are low-band, so no high-frequency strip term occurs. The six scalar columns have zero seed. There is no input projection away from the moment space.

**[MEASURED]** The realization uses the P5-A chart. In the reference sector use the tip metric to make the opening \(\alpha\), then interpolate the two corrections to log radius linearly in angle, matching \(r=s/(1-s/L)\) on the rays. The opening discrepancies before rescaling were below \(2.1\cdot10^{-12}\) radians. The chart uses spline arclength conversions with the changes frozen deep in the tip to limit cancellation. At each radius recover the three-vector on each arm using the P4-A chord frames and inverse projected normal trace matrix. Extend the vectors with the two sine factors, multiply by \(r^{3/2}\) and apply the falling log quintic from .01 through .03. Differentiate through order three, including the recovery matrices. This implements the prescribed trace and limiting harmonic model in an explicit material lift. The variable vector continuation and the finite planar lift differ from a matched conormal chart with exact minimum planar extension. The fixed P5-B continuum chart tests are still open.

**[MEASURED]** To evaluate the radial integrals in batches, compress the real synthesis rows on \(-29\le u\le-2\) by SVD. Include \(e^{iku}\) and its products with both \(z/\sin(\alpha z)\) and \(z/\tan(\alpha z)\). Translations alone missed a significant part of the conormal derivative because the first Dirichlet pole is close to the integration line. In the final basis the largest relative Frobenius error against direct angular kernels through order three was below \(10^{-10}\) in the code's 100-point check at four angles. The seed extends beyond the measured window analytically. A fixed quadrature sum of frequencies cannot be treated as an integrable extension to infinite log depth.

**[PROVED]** Let \(S\) collect the seed coefficients, \(D_b\) the weighted zero-trace vertical test matrix and \(B_s\) the seed forcing. The particular bulk correction for those inputs is \(-D_b^+B_s S\), with the sampled least-squares pseudoinverse. Incorporate its conormal and volume changes before fitting the skeleton. Write the remaining bulk and lower matrices in two blocks \((I_x,I_s)\) and \((T_x,T_s)\). With \(w=42.2\) the skeleton coefficients solve
\[
 (T_x^tT_x+w^2 I_x^t I_x)X
 =T_x^t(U-T_s S)-w^2 I_x^t I_s S.
\]
This last cross term matters for the nonzero bulk forcing. Even the best unpenalized lower fit has spectral residual \(\|(1-\Pi_{T_x})(U-T_s S)\|\), by orthogonal projection onto the image of \(T_x\). That floor applies to this fixed bulk elimination and seed only.

**[MEASURED]** Both faces reuse one scaled factor per vertical block with five rectangular refinements as in P5-A. The fine audit holds these coefficients fixed. It uses P5-A's two distinct cached bulk rules, 17,460 and 30,475 nodes per half face, and 1536 versus 3072 FFT nodes on \([-24,24)\) with a half-step shift on the latter. Apply the same taper from absolute logits 15 to 20 to the *difference* before applying the Bessel multiplier. All target columns are synthesized from the positive-frequency isometry. The fine calculation uses a row-scaled SVD of the fitted coefficients, retaining singular values above \(10^{-10}\), then expands the response Grams back to the full input order. The first omitted value and retained dimension are in the JSON. The ladder uses prefixes at fixed \(T=21\) with all six scalars. Its 137 row therefore does not use the \(T=20\) tail bound.

**[MEASURED]** At rank 1994 the assembly spectral errors are 16.9871 in the interior and 62.8409 in the complete lower rows. The unpenalized lower floor is **1.10759**. Adjusting the weight alone cannot get this finite elimination below .15, even before the interior term is added. The floor concerns the sampled span and the fixed seed, vertical fit and skeleton. It does not rule out a better continuum harmonic solve.

| [MEASURED] T=21, fine grid | columns | seed bulk | final bulk | final lower | final material | material + 26 bulk | lower + 42.2 bulk |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 118 | 37.133 | 19.512 | 60.134 | 423,923 | 424,430 | 883.55 |
| 20 | 286 | 38.476 | 20.262 | 62.458 | 449,556 | 450,083 | 917.50 |
| 50 | 706 | 38.662 | 20.331 | 62.838 | 453,903 | 454,431 | 920.82 |
| 137 | 1924 | 38.662 | 20.331 | 62.841 | 453,924 | 454,452 | 920.82 |
| 142 | 1994 | 38.662 | 20.331 | 62.841 | 453,924 | 454,452 | 920.82 |

**[MEASURED]** At 142 the seed's interior norm is **38.66122 on .005 through .03**, versus .17656 below .005. The strong residual after fitting is still **15.72758 on that annulus** and 20.33127 over both pentagons. The interior term is 20% larger than on the assembly rule. A log quintic has large differentiated commutator terms in the strong norm. The measured localization makes transition resolution a priority. The lower error grows from 1.58250 to 62.84089 as the fit trades lower accuracy for smaller bulk residual. The largest single column price is 716.93. The enormous material norm is consistent with an unregularized fit in the weakly controlled gauge directions. It does not estimate the norm of an optimal solution.

**[MEASURED]** As a separate approximation to homogeneous correction on the fine grid, apply the least-squares Dirichlet inverse restricted to the 47-by-12 polar bubbles before parity. Use the same correction in the material, angle and volume rows. The interior error drops to 18.26204. The resulting material and lower spectral norms are **453,923.71 and 63.64292**. The large remaining interior residual makes this a poor proxy for the exact \(D^{-1}\). Inserting those two numbers gives \(a=453923.72,q=63.6434\). With the sufficient prices in the table the corresponding values are \(454452.34,920.82068\). In both calculations \(q>1\), so the inverse formula supplies **no finite bound**. The JSON uses null for that case.

**[PROVED]** For given rectangular matrices, the raw spectral price \(\|G_Z\|+42.2\|F_Z\|\) equals the sum of the square roots of the two maximum Gram eigenvalues with the same weights. The maximum of column prices is a different quantity. The direct material and residual prices of P5-B are sufficient upper bounds only when its hypotheses and full continuum norms are available. Neither equals the corresponding homogeneous norm by definition.

**[CONDITIONAL]** With validated finite prices 60 and .15, the rounded P5-B constants \((80.693,.239607)\) yield \(a=100.5553, q=.282687\) rounded up and \(M_{\mathcal L}<5943.39\) using the unrounded intermediate expressions. The separate \(T=20,n=137\) comparison uses \((80.723,.246874)\) and gives below 5996.28. Both are hypothetical.

**[OPEN]** The true homogeneous norms require the continuum Dirichlet response, minimum planar extension and infinite-cylinder Grams. Band limitation gives no hard log cutoff. The sampled material norm omits tails beyond the bulk window and the lower check tapers the tails. The audit is neither an enclosure nor a disproof of invertibility. A useful next test would align radial panels with both mask breaks, include the analytic cutoff commutator in the vertical trial basis, and enlarge the central trace space while monitoring the unpenalized lower floor.

## Reproduction

**[MEASURED]** Assembly took 80.34 s. Both moment ladders and the batched fit were complete after 150.82 s. The remaining 106.91 s covered the independent audit and reporting. Run from the project root. The program reads the existing P5-A and P4-A caches. The two Gram computations run concurrently with the face assembly. The largest quadrature cells are split into batches of at most 2100 nodes.

~~~sh
/Users/mingyu/project-kelvin/.venv/bin/python -B research_v2/proto_p6b_hybrid_P_span.py
~~~
