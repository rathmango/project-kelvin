# P4-A · Material Schur test on the welded pentagons

## Decision

**[OPEN] No validated closure below 7420.** The finite calculation favors a low-dimensional correction. Its full strong residuals are too large for the proposed validation, and the finite test space leaves infinitely many directions unchecked. There is no certified rank or positive certified margin here.

**[MEASURED]** At 90 skeleton unknowns the projected coupled inverse is 31.69 in the discretization of the [P4-B §4.1](p4b_nonlinear_lipschitz_and_guards.md) material norm. The reduced inverse is 29.42. The smallest measured rank at tolerance .25 is **37**, with all cap radii .08 and logit strip mass 1. The coarser discretization gives **46.05, 42.95 and 41**, respectively. The change in the inverse matters much more than its last few digits. The two face solves operate on the welded center. No Steklov energy condition number is converted into a material inverse.

**[CONDITIONAL]** If the fine rank-37 corrected inverse and defect estimates held uniformly, the [P2-B §5](p2b_tier2_1d_schur_analysis.md) budget would give \(M_T\le38.99\) and \(M_{\mathcal L}\le1672\), about **4.44-fold** headroom against 7420. This budget assumes verified homogeneous responses. The strong residual tests below explain why this extrapolation fails as a certificate.

## 1. Fixed coordinates, lift and coupling

**[PROVED]** Write \(A=24k,D=6d,U=16i\), with the orientations of [the center evaluator](proto_conforming_center.py). Use its fixed normalized parameters \(t\in[0,1]\), including the positive half of e12. Vertex motions are \(a=(0,\delta b_k,\delta a_k)\), zero, and \(u=\delta\sigma(1,1,1)/\sqrt3\), respectively. Write the common velocities as
\[
 w_{12}=(0,t a_y,a_z)+e_z q_{12},\quad
 w_{24}=ta+F_{24}q_{24},\quad
 w_{48}=(1-t)a+tu+F_{48}q_{48},\quad w_8=tu .
\]
Here \(F_{24}\) is the normalized cross product of the x-axis with the oriented chord, and \(F_{48}\) is an orthonormal basis of the chord complement (SciPy null space of the unit-direction row up to scaling). These gauges require transversality along each arc. At the two true ends set the added profiles to zero. On e12 reflect the scalar evenly through the regular midpoint. The inward slope jets use \((1-t^2)/2\) on e12 and \(t(1-t)^2,t^2(1-t)\) on each two-ended scalar. The remaining four functions are clamped at true ends. The bare squared norm is the sum of the eleven scalar squares (three translations, seven slopes in this parameter, one pressure) and
\[
 \sum_e\|(1-\partial_x^2)^{5/4}\rho^{-3/2} q_{e,\mathrm{clamped}}\|_2^2,
 \qquad x=\log(s/(L-s)),\quad \rho=s(1-s/L).
\]
Use the same \(w_{48}\) on b and 2, its cyclic image on a, the stated mirrors and the group action on all copies. At a face tip the affine differential is the unique map sending the independent incident planar tangents to the two prescribed velocity derivatives. This enforces common incidence at the level of the linear material chart, including translation of the axis endpoint.

**[PROVED under the core trace hypotheses]** For each planar and vertical component use the minimum-norm extension \(L_0\) with these traces in P4-B §4.1. Equivalently solve \(\langle L_0 q,Z\rangle_{mat}=0\) for every componentwise zero-trace test \(Z\). The norm charges two full pentagons. With \(d=\min(.14,\operatorname{dist}(y,\mathcal V))\), use
\[
 \sum_v(|a_v|^2+|B_v|_F^2)+
 \int d^{-5}|V-\mathrm{aff}|^2+d^{-3}|DV-B|^2+
 d^{-1}|D^2V|_F^2+d|D^3V|_F^2
\]
per vector field, plus one pressure square overall. Only the first two integrands subtract the local Taylor polynomial on the .14 caps. Orthogonal projection onto the closed trace kernel gives uniqueness and linearity and commutes with the symmetries. The lift is smooth as a linear map in the indicated spaces. General Sobolev traces do not permit pointwise smoothness up to every boundary point.

**[PROVED]** In each fixed graph frame write \(L_0 q=(w,z)\), \(p=\nabla h\), \(A_g=I/W-pp^t/W^3\), \(W^2=1+|p|^2\), \(b_g=\operatorname{div} A_g\). The material derivative is
\[
 Bq=Dz+\sum_i\left[p_i A_g:D^2w_i+
 (p_i b_g+2 A_g\nabla p_i)\cdot\nabla w_i\right]
 -{\bf1}_{F_1}\delta p,\qquad D=-\operatorname{div}A_g\nabla .
\]
Indeed \(D(z-p\cdot w)+w\cdot\nabla[-\operatorname{div}(p/W)]\) cancels the undifferentiated transport terms by the product rule. Use the sign \(N\cdot\partial_\eta V=-\dot N\cdot\eta\) with outward conormal \(\eta\). Use one such rotation for each mirror, and project the signed triple \((b,2,-a)\) using
\[
 P=\begin{pmatrix}1/\sqrt2&-1/\sqrt2&0\\1/\sqrt6&1/\sqrt6&-2/\sqrt6\end{pmatrix}.
\]
Subtract linear interpolation of all raw endpoint values in arclength before applying \(J_K=(1-\partial_x^2)^{3/4}\rho^{-1/2}\). Keep orthonormal coordinates of the endpoint tangent image separately with dimensions \((1,3,1)\) at \((D,A,U)\) by [core §2.1](core_lemma_h52_dtn_audit.md). The volume row is \(12\int_{F_1}(z-p\cdot w)\,dy\). These formulas applied to the vertical correction and lift give \(C,E\) respectively.

**[PROVED under Dirichlet invertibility]** Freeze \(L_h=L_0-(0,D^{-1}B)\), preserving pressure. This gives the same \(T=E-CD^{-1}B\), has \(b_h=0\) at the center and costs exactly one in the P4-B §4.5 norm \(\|q\|_h=\|L_hq\|_{mat}\). In the minimum-extension norm \(\|L_0q\|_{mat}\) the original lift costs one and the homogeneous lift costs \(\sqrt{1+b^2}\) by orthogonality. No second factor for the lift belongs in the homogeneous-response inverse estimate.

## 2. One fully specified trace regularizer

**[PROVED definitions]** Use radii \(R_A=R_D=R_U=.08\) measured in physical arclength. Write
\[
 H(y)=126y^5-420y^6+540y^7-315y^8+70y^9,\quad
 h_{a,b}(s)=H(\operatorname{clip}((b-s)/(b-a),0,1)).
\]
Since \(H'=630y^4(1-y)^4\), these masks are \(C^4\). At each end with distance \(r\) take input \(h_{R/2,R}(r)\) and output \(h_{R,2R}(r)\). In the middle take input one minus both end inputs and output \(1-h_{R/4,R/2}(\min(s,L-s))\). Each output equals one on its input support. Mirror e12 over its regular midpoint. Put \(Y=\rho^{-1/2}y\) for the endpoint-subtracted physical angle. In these formulas masks act on \(Y\), before the Bessel multiplier. All six scalar inputs are ignored by \(Q\).

**[PROVED definitions]** In a strip apply the Fourier multiplier \((m^2+\xi^2)^{-1/2}\) in **logit** coordinate between the masks with \(m=1\). This is a dimensionless mass. In each cap use outward-from-tip log coordinate \(u=\log(r/(1-r/L))=\log L\pm x\), reflecting and translating each incident row to the common coordinate. In that coordinate apply
\[
 \frac{\sin(\alpha z)}{z}\left[\cos(\alpha z)I-C_v\right]^{-1},
 \qquad z=3/2+i\xi,\quad \alpha=\arccos(-1/3).
\]
With \(b,d,a\) the columns of \(P\), the matrices in the row orders e24, e48 pair, and (e12,e24,e48 pair) are
\[
 C_D=-1,\quad C_U=-ba^t-ab^t,\qquad
 C_A=\begin{pmatrix}0_{2\times2}&[b,d]^t\\[b,d]&aa^t\end{pmatrix}.
\]
The returning sector at U has opposite signed values. The short even sector at A supplies the \(aa^t\) term. Restore each coordinate, apply the output mask and add the patches. Convert this sum to a displacement by multiplying by \(\rho^{3/2}\) and inverting the actual normal trace matrix in the fixed frame, \(N^tF\) for mirrors or \(P[N_b,N_2,-N_a]^tF_{48}\) for the triple. Return zero affine jets and zero pressure. Thus the construction uses only the skeleton.

**[CONDITIONAL]** Under [P2-B §3](p2b_tier2_1d_schur_analysis.md)'s scaled regularity and transversality assumptions this choice has \(E_s=0\). In a matched collar take inward first derivative equal to the actual inward conormal. In the x chart scale depth by \(\rho\) so the boundary metric is \(\rho^2 I\). The arclength symbol \(|\xi|/\rho\) cancels the extra factor of \(\rho\) between the output and input weights. The same principal symbol holds in cap overlap since \(|du/ds|=1/\rho\). At the tip the substitution for \(\log r\) differs by \(O(r)\) with all scaled derivatives and \(\rho/r\to1\). This preserves the indicial family. The signed common trace has identical conormal extensions on all three sheets, hence disappears after projection. The mask products sum to one. These arguments identify the principal parts only. One can use arbitrarily thin auxiliary depth collars for the proof since changes of a zero-trace bulk extension cancel in the Schur operator by [P3-A §6](p3a_sharp_tier1_and_K_budget.md). No invertibility assertion for a physical two-dimensional collar of width .16 is required by this trace formula.

**[PROVED definitions]** Put \(t_*=\pi/\alpha\) and
\[
 f(r)=r^{t_*-1}h_{0,\log128}(\log(r/.001)).
\]
Use distance from the designated end on each incident arc. The following columns are in physical angle coordinates, then transformed by \(J_K\) and individually normalized. Both e12 ends participate.

| site and sector | e12 | e24 | e48 pair |
|---|---|---|---|
| A, b | f | 0 | bf |
| A, 2 | 0 | f | df |
| A, a | 0 | 0 | −af |
| U, return | 0 | 0 | (b−a)f |
| U, axis | 0 | 0 | df |

**[PROVED definitions]** Add the five unit endpoint directions in D,A,U order and unit volume. Use left singular vectors of the raw endpoint derivative on the seven slope variables in descending order at each site. Their signs are immaterial. Four extra tests in transformed coordinates are the normalized \(\exp(1-1/(1-(x/1.5)^2))\cos(j\pi x/3)\), \(j=1,2,3,4\), one per row in order. Extend by zero outside \(|x|<1.5\) for smooth panel tests. The eleven special directions are tests and subtraction columns. The best rank calculation uses singular vectors and does not assume the eleven columns span the cokernel of the clamped problem.

## 3. What is actually discretized

**[MEASURED]** Run from the repository root with

```sh
/Users/mingyu/project-kelvin/.venv/bin/python -B research_v2/proto_p4a_1d_schur_test.py
```

**[MEASURED]** The [JSON](p4a_schur_spectrum.json) also contains the reusable geometry arrays (zlib-compressed little-endian binary64, shape and base64 string). The default checks the surrogate certificate hash and reassembles all matrices, both meshes, all solves and sweeps in about 35 seconds. The optional `--refresh` rebuilds the geometry from RECT48_Y3REG with the QD kernels. This one-time sampling alone took about 130 seconds. The [script](proto_p4a_1d_schur_test.py) uses the live conforming center class with the P4-B weld interpolation from 161 cosine-spaced points and retains the F2 axis correction. It uses K3 graph jets at 10,000 points on each half face. The 3D lengths from integrating interpolated speed are .58661809, .41577601 and .48337404.

**[MEASURED]** For parameters \(a,b\in[0,1]\) interpolate the planar left and right boundaries linearly in a, then add \(b^3\) times the discrepancy from the target top at \(b=1\). The sides (left,right,top) are (1a,12,reversed 1b) and (24,8,48). All curves use quintic interpolation. Use quintic tensor splines on the JSON knots, symmetric and geometrically graded to .001. The coarse pass omits .0027 and .036 and their reflections. At the regular e12 midpoint use a coarser trace spline removing interior knots below .1399 by nesting. Use five-point Gauss rules per direction on every fine cell for both passes. Cartesian derivatives are obtained by inverting the chain rule through third order and integrated with symmetric multiplicities. Traces use common controls, and all bulk integrals double the half-face values.

**[PROVED for the ideal chart]** At the seam write \(k=u_b/u_a\), \(v_b=v_b(a,0)\). Even fields obey \(V_b=k V_a\). Odd fields have \(V=0, V_b=v_b q, V_{bb}=2k v_b q'+v_{bb}q\). This follows by differentiating \(V(u,v)=v q(a(u,0))+O(v^3)\) for smooth odd fields. With u linear along the seam, k and the two v coefficients linear, the even trace of degree five and the odd slope of degree four fit in a quintic basis with tripled interior knots along a on the affected lines. The implementation imposes these identities by eliminating the corresponding controls. At the seam endpoints it uses the ideal vanishing derivatives of the symmetric sides.

**[MEASURED]** Add five zero-boundary leading powers (three F1 and two F2 sectors) to each component's available interior basis. At a full sector use \(\Im z^{t_*}\) with \(z=\ell_a d_a+e^{i\alpha}\ell_b d_b\), where the distances are from the corner along the two parameter axes and the speeds are intrinsic at the vertex. At the F1 even seam use \(\Re z^{t_*}\), \(z=\ell_a[a+k(0)b(1-a)+i k(0)b\tan(\alpha/2)]\), \(\ell_a=|\Gamma'_{48}(0)|\cos(\alpha/2)/k(0)\). For odd fields the even seam power must be excluded. Each cutoff is \((1-|z|^2/R_0^2)_+^6\) with \(R_0=.12\) at F2 U and .18 elsewhere.

**[MEASURED]** Each face minimizes the material Gram for fixed boundary data, then minimizes the full weighted interior residual for a vertical zero-trace correction. The interior matrix has rows for \(f/\sqrt d,\sqrt d\,\nabla f\) including quadrature weights. Its projected row space is tested against an orthonormal basis of the vertical Dirichlet image. Thus the least-squares elimination is exactly the Schur elimination of this finite test system in exact arithmetic. The remaining interior error is retained separately. The coupled inverse computation whitens the Dirichlet image again, assembles the cross Gram with the homogeneous responses and takes the norm of the inverse of the projected block system including those cross terms.

**[MEASURED]** Set \(H=R^tR\) for the homogeneous material Gram and let \(T_{raw}\) stack the response rows. With \(T_{raw}R^{-1}=U\Sigma V^t\), take the orthonormal columns of U as output test space. Then \(T_h=\Sigma V^t\), and \(Q_h\) applies the explicit masks and symbols to U and projects the result into the clamped trial space in the bare whole-logit order-5/2 norm before multiplying by R. Use \(K_h=I-T_hQ_h\). This output space is chosen from the response image. It is a square compression that can miss obstructions outside that image. For every target the forward test uses the **full sampled** rows including components orthogonal to U. The logit quadrature uses 2048 points on \([-24,24)\) with a taper \(h_{17,23}(|x|)\), whole-line FFT multipliers and \(\sqrt{\Delta x}\) scaling. The cap inverses use translations by Fourier phase. The measured orthogonality error is below \(10^{-14}\) in this discrete J metric. The continuum Gram and the discarded tails have no interval enclosure.

**[OPEN]** The sampled directions at the two tips use graph gradients evaluated at parameters clipped to \([10^{-8},1-10^{-8}]\). The maximum signed normal sum in this interpolant is \(2.75\,10^{-8}\). The discarded singular values of the raw angular derivative are \(1.59\,10^{-5}\) at A and \(1.12\,10^{-9}\) at U. The core rank result fixes which dimensions to drop. These interpolation errors are much larger than P4-B's actual center residual. No claim of exact continuum incidence of the rounded interpolant or of high-precision angle recovery is intended.

## 4. Spectrum and correction

**[PROVED for a finite section in exact arithmetic]** Since the range of the trace regularizer omits eleven coordinates, the adjoint of the defect is the identity on at least eleven independent directions. Hence \(s_{11}\ge1\). For \(K_h=O\operatorname{diag}(s_j)V_K^t\) take
\[
 \mathcal A_h=Q_h+T_h^{-1}O_r\operatorname{diag}(s_1,\ldots,s_r)V_{K,r}^t .
\]
Then \(q=s_{r+1}\), \(a_*=\|\mathcal A_h\|\), and the Neumann estimate is \(a_* /(1-q)\). The number of singular values strictly above the tolerance is optimal among unrestricted finite-section ranks. For a second construction first project onto the eleven special columns in the full sampled J space, then append left singular vectors of the orthogonal remainder. For both constructions the preimages in this formula use the projected system.

**[MEASURED]** The JSON gives every singular value in each of the twelve radius and mass combinations for each mesh. The fine-grid minimum-extension lift has unit cost in its induced norm, with the following additional prices. The bare jet norm is particularly expensive.

| input | minimum lift | vertical response b | homogeneous lift |
|---|---:|---:|---:|
| bare | 78.310 | 91.071 | 113.105 |
| minimum extension | 1 | 5.8410 | 5.9260 |
| homogeneous, with the homogeneous lift itself | — | 0 | 1 |

**[MEASURED]** The ten smallest singular values of the fine Schur section in ascending order are 0.0339864, 0.0438088, 0.0459708, 0.0552958, 0.0697597, 0.0778243, 0.0991095, 0.1490116, 0.1517893, 0.1833669. Its finite kernel is numerically trivial. The finite vertical inverse costs 3.4798 and its full sampled output coupling costs 2.0860. The next table uses mass 1 and the leading-power subtraction.

| common radius | norm of K | s11 | rank .25 | rank .15 | M1 | a* | q | reduced estimate |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.02 | 3.2697 | 1.0763047 | 50 | 60 | 9.330 | 29.410 | 0.24105 | 38.751 |
| 0.03 | 3.0194 | 1.0000088 | 49 | 56 | 7.362 | 29.413 | 0.24575 | 38.996 |
| 0.05 | 3.0311 | 1.0000087 | 43 | 55 | 9.505 | 29.408 | 0.24928 | 39.173 |
| 0.08 | 3.4409 | 1.0000087 | 37 | 51 | 22.397 | 29.405 | 0.24577 | 38.986 |

**[MEASURED]** At .08, the norm of Q is 13.770. Doubling the FFT size to 4096 keeps ranks 37 and 51 and changes the reduced inverse by less than .001. The derivative norm becomes 22.598. Radius .03 is attractive for a derivative-based compressor. The rank criterion selects .08.

**[MEASURED]** For the tail test remove the scalar outputs. Express the defect image as the response to its finite Schur preimage. Read the leading coefficients from the five vertical enrichment coefficients times the outward flux factor −t* times the vertical component of the tip normal. Apply the signed columns of §2. For both the original and the resulting remainder take the operator norm after differentiation in x or restriction to all the listed end intervals in transformed coordinates. The script also records orthogonal projection, which gives different tails. The leading subtraction can increase the norm in the transition region.

| end radius | before | after leading subtraction |
|---:|---:|---:|
| 0.08 | 3.04410 | 3.04468 |
| 0.03 | 3.04236 | 3.04294 |
| 0.01 | 3.04055 | 3.04105 |
| 0.003 | 3.01023 | 3.01046 |
| 0.001 | 2.71282 | 2.71310 |
| 0.0001 | 1.04405 | 1.24806 |
| 1e-05 | 0.79522 | 0.40907 |
| 1e-06 | 0.60505 | 0.12042 |
| 1e-07 | 0.41844 | 0.03571 |

**[MEASURED]** Keeping the eleven columns first costs 44 total directions for tail 0.2440. Its projected defect is 0.2439 and a* is 29.398. The interior residual operator of this correction still has norm 15.91. Inserting the measured M1 and the tail at one millionth into the P2-B dyadic recipe with panel tolerance .20 would allocate 3318 columns. This last count is an extrapolation beyond the dimension of the run. No dyadic-rank certificate follows.

## 5. First strong preimages

**[MEASURED]** Each unit test is first solved by projecting into the Schur image, applying the finite inverse and reconstructing the precomputed homogeneous responses. A separate joint least-squares fit also varies every free vertical coefficient. The table gives the unprojected weighted interior and complete sampled J residuals including scalar rows. Times are milliseconds per column including the norm evaluation after shared setup. The JSON records seconds, pressure and material costs, plus a third fit restricted to the homogeneous responses.

| target | Schur I | Schur A | ms | joint I | joint A | ms |
|---|---:|---:|---:|---:|---:|---:|
| 24k b | 1.288 | 0.07413 | 0.1867 | 0.178 | 0.1175 | 2.445 |
| 24k 2 | 1.364 | 0.1931 | 0.1245 | 0.1977 | 0.2444 | 2.928 |
| 24k a | 3.924 | 0.2371 | 0.1162 | 0.2469 | 0.358 | 2.512 |
| 16i loop | 0.5736 | 0.1532 | 0.1148 | 0.1915 | 0.1886 | 2.877 |
| 16i axis | 0.544 | 0.1316 | 0.114 | 0.2391 | 0.2086 | 2.482 |
| 6d | 3.177 | 0.5392 | 0.1158 | 0.2872 | 0.8332 | 2.767 |
| 24k 1 | 3.011 | 0.1343 | 0.1117 | 0.3345 | 0.8361 | 2.291 |
| 24k 2 endpoint | 3.519 | 0.1785 | 0.1113 | 0.2953 | 0.8727 | 2.276 |
| 24k 3 | 1.126 | 0.6087 | 0.1131 | 0.3562 | 0.7303 | 2.492 |
| 16i | 0.8661 | 0.1296 | 0.111 | 0.388 | 0.3404 | 2.3 |
| volume | 0.3058 | 0.01365 | 0.1215 | 0.1063 | 0.07991 | 2.29 |
| panel12 | 0.2805 | 0.02669 | 0.1215 | 0.1479 | 0.09211 | 2.393 |
| panel24 | 0.323 | 0.08633 | 0.1425 | 0.1984 | 0.1335 | 2.338 |
| panel48 1 | 0.3508 | 0.1303 | 0.1331 | 0.2156 | 0.1601 | 2.601 |
| panel48 2 | 0.3765 | 0.1371 | 0.1345 | 0.2585 | 0.1907 | 2.368 |

## 6. Newton decision and validation gap

**[PROVED implication]** On the exact homogeneous graph, solve the Dirichlet right-hand side first and apply the graph inverse to \(y-CD^{-1}f\). For the Hilbert sum of right-hand sides this gives
\[
 M_{\mathcal L}\le26+\sqrt{1+42.2^2}\,M_T
\]
under the P3-A guards and inverse hypotheses. This uses the triangle inequality in the material space even when the two responses have a cross term. A reduced inverse below 175.16 would suffice against the requested ceiling of 7420. For the rounded planning pair \(L=1629,\eta=5.5772\times10^{-12}\) the literal scalar threshold is **7418.50**, so the last two units require the unrounded constants or a smaller certified inverse.

**[CONDITIONAL]** For a reduced test first correct the face residual along a path in the ball with the P4-B flux bound 42.384. Integrating the resulting change in the boundary and volume rows gives a planning residual at most \(6.8672\,10^{-14}+42.384(5.57678\,10^{-12})\approx2.36435\,10^{-10}\) if those input magnitudes are upper bounds. With \(L_T=69614\) this allows \(M_T<174.29\). The projected Neumann figure of 38.99 has a factor of about 4.47 in this comparison. Its nominal doubled Newton radius is \(1.85\,10^{-8}\), before lifting the corrected graph back into the ball. The face path, residual enclosure and graph containment are assumptions here.

**[MEASURED]** The unrestricted projected inverse of the selected Schur matrix costs 29.42, giving a conditional coupled estimate around 1268 even without low-rank compression. However, the sampled full interior residual composed with that inverse has norm 15.92. Even the volume test has Schur interior residual about .306. Multiplying that alone by the P3-A coupling 42.2 already gives about 12.9 in the column error budget. The projected right inverse does not pass a strong residual validation. The same shortfall remains with all eleven columns retained.

**[OPEN]** The next discriminating calculation is a more accurate bulk solve with independent residual quadrature and certified incident charts, followed by a bound on the omitted part of the J image. This run does not control the complement of the chosen trace section, the geometry interpolation, the quadrature error or the FFT tails. The P4-B document itself distinguishes sampled guard and residual checks from its proved implications. Thus **37 unrestricted or 44 with special columns** are numerical design sizes. Neither yields a proof of \(\ker T=0\) or a validated \(M_{\mathcal L}<7420\) on the continuum center.
