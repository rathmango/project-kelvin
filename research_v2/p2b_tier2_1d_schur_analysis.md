# P2-B · The two-row skeleton regularizer at weight 3/2

16 December 2026 · [core audit §§1–3](core_lemma_h52_dtn_audit.md) · [M2](m2_coupled_vs_schur_exact_budget.py) · [checks](verify_p2b_tier2.py)

## Decision

* **[PROVED]** In the model norms below, the sharp single-sector Dirichlet **forcing-to-flux** costs are \(4.430217\ldots\) (weighted) and \(2.377850\ldots\) (fractional face forcing with integer edge norm). The corresponding half-plane costs are \(\sqrt{3/8}\) and \(\sqrt{4/(3\pi)}\). A separate all-frequency bound gives \(C_{\rm Dir}<6.60577\) in the Cartesian order-three norm.
* **[OBSTRUCTED]** Applying M2's scalar skeleton estimate to the two-row defect misses the interior solve. Localization of that solve alone does not turn a curved principal coefficient into a compact commutator. M2 supplies neither the operator nor the bounds needed to determine a largest admissible \(R_v,\ell\) or a minimum numerical rank.
* **[PROVED under the center hypotheses below]** There is a repair using the same frozen harmonic solves. Match the first jets of the collar coordinates along the entire edge and match the projected normal traces at each point. Then **both noncompact errors vanish separately**. One can take \(E_s=0\) in either realization. This changes the splitting and moves actual costs to the compact estimate. It does not set the norm of the full curved-minus-flat differential expression to zero.
* **[CONDITIONAL]** With scale-adapted strips, a uniform gain in rescaled coordinates gives a logarithmic sufficient rank. The scalar Dirichlet flux requires at most **five** leading power columns after symmetry. For example, derivative budget 10 and a verified tail of .15 at .015 give at most **410** columns in the specified compressor, including endpoint and volume rows. Neither budget has been measured.
* **[OPEN]** A useful global capture of the compact part, preimages, inverse bound and Newton test at a conforming center. I would implement the weighted realization first, using a whole-edge log norm. Keep the unweighted edge test as a low-cost independent comparison.

### 1. [PROVED] The identity and what localization allows

Use the two zero-value face variables after subtracting the prescribed lift. Write \(P\) for signed orthogonal mean removal at triples, with the corresponding divided scalar at a mirror. Use the projected direction-angle rows of the audit, fixed arclength of the center, full reflected faces, and Hilbert direct sums. Split off endpoint data by a bounded linear lifting of the five independent coordinates. Keep the pressure column and the complete volume row. Include all norm conversions if using other coordinates. Throughout, geometric statements assume the conforming, transverse, tetrahedral center of the core audit, with conormal bounds through the orders used. For the one-extra-derivative proof below assume piecewise \(W^{5,\infty}\) on scaled charts with matching through order four, and \(O_c(r^\delta)\) approach of first jets to the linear model, \(\delta=.64\) when numerical exponents are quoted. These are hypotheses on the **reconstructed** center.

For \(R_{\rm loc}(0,g)=(u_0,Qg)\), let \(r_I=Du_0+BQg,\ r_A=Cu_0+EQg-g\). Then
\[
 I-TQ=-r_A+CD^{-1}r_I .
\]
In particular \(u_0\mapsto u_0+Zg\) for any bounded zero-trace \(Z\) adds \(CZ\) to both cancelling terms. Even scaling \(Z\) by an arbitrarily large constant leaves \(Q\) and the right defect unchanged. Individual norms depend on the lift and bulk realization. Adding a compact term to \(E_s\) and subtracting it from \(K\) also changes their separate norms. There is no invariant sharp radius associated to this identity.

Let \(f\) be supported where \(\psi=1\), and \(v\) solve an extended local Dirichlet problem \(D_c v=f\). With cutoffs pulled back to the original charts,
\[
 CD^{-1}f=C(\psi v)-CD^{-1}\big([D,\psi]v+\psi(D-D_c)v\big).
\]
If \(D_c=D\) on the support of \(\psi\), the commutator is first order, compact into the interior forcing space on the regular transition annulus. The final output need not be supported there. Multiplication by \(\psi\) in the trace and its norm still matter. For \(f\) supported through \(2R_v\), put the transition **outside** \(2R_v\), or narrow the input support. There is no separation between the entire annulus starting at \(R_v\) and arbitrary data extending to \(R_v\).

If \(D_c=D_0\) is flat, the last term generally has order zero in forcing units. A localized plane wave in a regular subpatch where the principal symbols differ tests \((D-D_0)D_0^{-1}\) at their nonzero symbol ratio. At an edge the analogous boundary layer tests the flux. For example replace \(D_0\) by \(\lambda D_0\), keep \(C=C_0\), and localize away from transitions. The flux difference is \((\lambda^{-1}-1)C_0D_0^{-1}\) to leading order and has nonzero essential norm. Alternatively invert the extended varying operator by a local Neumann series. If \(\|(D_c-D_0)D_0^{-1}\|\le q_D<1\), then in those units
\[
 \|C_cD_c^{-1}\|\le
 \frac{\|C_0D_0^{-1}\|+\|(C_c-C_0)D_0^{-1}\|}{1-q_D}.
\]
One still owes extension, localization and gluing factors. Compact commutator errors and arbitrary preimage residuals still require a global estimate or individually validated solves.

### 2. [PROVED] Direct local transfer, including the critical fractional face norm

Set \(\alpha=\arccos(-1/3),\ m=3/2,\ t=\pi/\alpha,\ z=m+i\xi,\ X=\xi^2\). In \(x=\log r\) remove \(r^m,r^{m-2},r^{m-1}\) from solution, forcing and flux. Use the cosine basis on \((0,\alpha)\) **for forcing**, with squared weights
\[
 (w+n^2t^2)^s,\quad w=5/4+X,\qquad
 (s,k)=(1,(1+X)^{3/2})\ \text{or}\ (1/2,1/4+X)
\]
where \(k\) is the squared edge weight. The first forcing norm is exactly the unclipped Cartesian weighted order-one norm. The second uses the interpolation of the order-zero and order-one norms by even reflection in angle. It is an equivalent local realization of broken \(H^{1/2}\) by the shell equivalence in the audit. The second edge norm is exactly \(\int |g'(r)|^2dr\) on clamped ends. It controls the ordinary \(H^1\) norm on bounded arcs after accounting for endpoints and Poincaré. Do not transfer the numbers to a different fractional extension norm without comparison. In these homogeneous integer edge units \(\|S^{-1}\|_{g'\to u''}=\tan(m\alpha/2)=7.20976852\ldots\), since the ratio adds \(|z|\) to the scalar inverse symbols in audit (1), and the \(-1\) channel maximizes the resulting ratio at zero. In log Bessel units the audit gives 4.80651235.

**Flux calculation.** For \(u''+z^2u=F,\ u(0)=u(\alpha)=0\), Green's identity pairs \(F\) with the homogeneous solution having the prescribed test values at the ends. Unit even/odd pairs give the kernels
\[
 H_+=\frac{\cos(z(\theta-\alpha/2))}{\sqrt2\cos(z\alpha/2)},\qquad
 H_-=\frac{\sin(z(\theta-\alpha/2))}{\sqrt2\sin(z\alpha/2)}
\]
up to signs and conjugation. They are orthogonal in the dual forcing norm by reflection. Integrating against the normalized Neumann cosines gives squared fiber norms
\[
 B_\pm(X)=\frac{4k|z|^2}{\alpha}
 |\tan(z\alpha/2)|^{\pm2}
 \sum_{n\ {\rm even/odd}}\frac{1-\tfrac12{\bf1}_{n=0}}
 {|z^2-n^2t^2|^2(w+n^2t^2)^s}.
\]
No sine boundary condition on \(F\) has been used.

Here is a continuum maximum check. Write \(y=\cosh(\alpha\sqrt X),\ d=-\cos(m\alpha)\). The even tangent factor is \((y+d)/(y-d)\). For \(0\le|\xi|\le.4\), the magnitude of its negative logarithmic derivative in \(X\) is at least \(d\alpha^2/(\cosh^2(.4\alpha)-d^2)>4+4/9\). This beats the logarithmic derivative of \(k|z|^2\). Each denominator increases. Outside this range bound either squared norm by
\[
 \frac{k}{w^s}\,
 \frac{\sinh(\alpha|\xi|)/(2|\xi|)+\sin(m\alpha)/(2m)}{y-d}
\]
by the angular \(L^2\) estimate. For the odd channel replace \(y-d\) by \(y+d\). Up to 1 the prefactor is at most \(5/6\), so on \([.4,1]\) the displayed bound is below 4.22 by taking the numerator at 1 and denominator at .4. This also handles the odd channel down to zero with denominator at least 1. Above 1 use \(k/w^s\le\sqrt2|\xi|\), \(y-d\ge y-1\), and monotonic decrease of \(\coth(\alpha|\xi|/2)\) and \(|\xi|/(y-1)\). The bound is below 2. Both are smaller than the even value at zero. Long log cutoffs approach that maximum. The script encloses the even sum through 256 and bounds the omitted series by the integral of a multiple of \(n^{-4-2s}\).

| Norm convention | Sharp scalar sector to both ends | Sharp flat half-plane | Allowed \(\|r_I\|\) at .10 boundary cost, sector / half-plane |
|---|---:|---:|---:|
| weighted | (4.430217, 4.430218) | .61237244 | .07900 / .57154 |
| integer edge | (2.377850, 2.377851) | .65147002 | .14719 / .53724 |

The last column assumes unit localization and flat transfer only. Orthogonal projection, parity restriction and dropping fixed rows cannot increase these costs in full-copy units. On the half-plane the Dirichlet Green derivative is the functional with kernel \(e^{-\lambda y}\), \(\lambda=\sqrt{1+\xi^2}\) for the shifted problem. Its cosine transform is \(\sqrt{2/\pi}\lambda/(\lambda^2+\eta^2)\). With forcing weight \((\lambda^2+\eta^2)^s\) and edge weight \(\lambda^{2s+1}\), the squared norm is \((2/\pi)\int_0^\infty(1+v^2)^{-2-s}dv\), giving the table.

**Independent repair of the Dirichlet bulk bound.** In the audit's fiber notation \(U=9/4+X,\ B=1/4+X,\ V=n^2t^2,\ S_V=|z^2-V|^2\), use \(u'''+(3z-2)u'=F'+Bu'\). Split by Cauchy with \(\beta=.023\). The coefficient of \(\|F'\|^2\) is \(1/\beta\). The remaining numerator on a solution sine mode is
\[
 P=1+U+UB(1+B)+(1+2B+3B^2+B^2/(1-\beta))V
 +(1+3B)((V-m)^2+X).
\]
All coefficients of \(6.60577^2 w S_V-P\) in \(X,V-t^2\) are positive (smallest \(>1.86\,10^{-5}\), verified by interval arithmetic). This justifies the bound for arbitrary broken \(H^1\) forcing. It is a sufficient split, not a claim of equality.

### 3. Q1 · What the geometry actually buys

**[OBSTRUCTED] Literal M2 inference.** The earlier [phase 2 script](phase2_sharp_cap_and_lift_bounds.py) scans finite \(X,n,\beta\) grids. Its lift test uses a finite Chebyshev minimum-energy discretization and a frequency sample. A ratio of two discrete minima gives no guaranteed ratio for their continuum limits. M2 samples up to five directions at three corners, takes the gradient at \(10^{-7}\) as origin, and uses a slope-based surrogate for a full chart change. Boundary straightening and the material extension matter. Its \(c_{\rm tr}=2.5\) is an estimate. Its smooth-patch section gives the flat inverse with no measured function of \(\ell\). The .0834 is a sampled intrinsic Dirichlet expression, and the 3,246,162 count uses a guessed constant 10 and uniform modes. Neither is a certified extremum or a complexity lower bound.

I replayed M2 on RECT48_Y3REG. For its F2+ fan at 6d, with \(p,h,j\) the reported maxima of slope change, scaled Hessian, and half the scaled third derivative, its proxies in **log** units become
\[
 b_*=10.556637(2.5)(2.961504)(p+h+j),\quad
 i_*=10.556637[p^2+2ph+1.902274(p+3h+4j)] .
\]
The following stress test takes the flat direct flux cost even before any gluing.

| sampled radius \(r\) | \(b_*\) | \(i_*\) | \(4.430218 i_*\) | sum of boundary and flux |
|---:|---:|---:|---:|---:|
| .0001 | .096 | .054 | .238 | .334 |
| .0005 | .272 | .152 | .673 | .945 |
| .001 | .425 | .238 | 1.054 | 1.479 |
| .002 | .666 | .372 | 1.649 | 2.315 |
| .010 | 1.889 | 1.058 | 4.687 | 6.576 |
| .040 | 4.675 | 2.629 | 11.648 | 16.323 |
| .080 | 7.403 | 4.182 | 18.528 | 25.931 |

**[CONDITIONAL sensitivity only]** Even \(2R_v=.0005\) looks expensive in this split. These numbers are neither upper nor lower operator bounds. Reusing \(b_*,i_*\) in fractional face units is invalid. The apparent loss motivates a different extension.

**[PROVED] Boundary symbol diagnostic.** On an open collar let \(x\) parametrize the edge and \(y\) be inward depth. In actual normal variables let \(G^{ij}\) be the inverse surface metric. For a flat Poisson column \(e^{i\xi x-|\xi|y}/|\xi|\), the leading outward derivative and interior residual coefficients are
\[
 h=\sqrt{G^{yy}}-i\,{\rm sgn}(\xi)G^{xy}/\sqrt{G^{yy}},
 \qquad j=G^{yy}-G^{xx}-2i\,{\rm sgn}(\xi)G^{xy}.
\]
The interior profile includes \(|\xi|e^{-|\xi|y}\). Solving the quadratic for the true decaying exponent gives conormal symbol \(|\xi|/\sqrt{G_{xx}}\). Hence in arclength the principal boundary defect \(h-1\) equals the signed interior flux correction, even when each is nonzero. For input-to-normal trace matrix \(A\) with \(PA=I\), the frozen boundary cost is \(\|P\,{\rm diag}(h-1)A\|_2\). The frozen interior cost is \(\|{\rm diag}(j)A\|_2\) times \(1\) or \(\sqrt{2/\pi}\) in the respective homogeneous forcing norms, by the same cosine integration. These are exact constant-coefficient costs. Global products of upper bounds can lose the cancellation.

For illustration, in planar normal depth with surface arclength along a graph, let \(p,q\) be the planar normal and tangential slopes. Then \(G_{xx}=1,\ G_{xy}=pq/\sqrt{1+q^2},\ G_{yy}=1+p^2\). Inversion gives \(|h-1|\le P_0^2/\sqrt2,\ |j|\le\sqrt2P_0^2\) if \(p^2+q^2\le P_0^2\). The [P1 §2](../paper3/pilot_Lstar/P1_operator_boundary_index_proof.md) reference caps on slopes .108 and .172 give respectively (.00825, .01650) and (.02092, .04184) rounded up before trace mixing. These are pointwise reference diagnostics only. The archive has a third-sheet gap and this depth choice may fail the intrinsic tip-chart condition.

**[PROVED under §1 hypotheses] A choice that removes both principal errors.**

1. Use the audit §2.3 actual normal variables \(f_i=N_i\cdot V_i\) **only on zero jets**. Given projected values \(v\), recover the common displacement \(w=(P N_{\rm tr})^{-1}v\) in its transverse gauge, where \(N_{\rm tr}w=(N_i\cdot w)_i\). Thus \(f|_e=v+{\bf1}a(v)\) in signed coordinates, \(a=O_c(r^\delta)\) as a matrix at a balanced tip. On a mirror solve the single divided scalar relation. Lift back to material variables by the bounded chart inverse. Jet and scalar rows can be left entirely for finite correction.
2. Use arclength on each reference ray. Choose the *first inward derivative* of the chart to be the actual unit inward conormal all along that ray. Then \(G=I\) on the boundary. To construct this on a tip chart, start with an arclength straightening, in its parameter plane correct the inward derivative by \(y b(x)\chi(y/x)\) with \(b=O_c(x^\delta)\) chosen by the inverse differential, and \(\chi=1\) near zero. Use disjoint narrow angular supports and reflect. This changes the derivative by \(O_c(r^\delta)\) and preserves invertibility on small caps. On regular strips prescribe the same jet in ordinary collar coordinates. No global normal tube of constant width is needed.
3. On the projected data use the frozen coupled harmonic cone inverse on each end and the shifted half-plane Poisson inverse on strips. Use nested smooth cutoffs with coincident trace multipliers and an input partition of unity. To realize the missing common scalar \(a(v)\), add the **same** scalar extension in the three signed collars. One construction uses a dyadic partition in \(x\), Poisson extension with mass equal to inverse shell scale, and larger cutoffs in \(x,y\) of that scale. Use identical profiles on all incident sides and support in a narrow collar. Its projected normal derivative cancels exactly. This construction needs only the common arclength and the prescribed first jet. The remaining angle terms involve curvature times trace values, of lower order. Normal-coordinate transport terms in the interior are lower order as in audit §2.3. Recovered bulk variables must subtract the fixed material lift. Only their sum as physical velocities is required to be localized.
4. On a unit shell let \(H\) denote a frozen harmonic field in order \(m_f=3\) or \(5/2\). In the second-order residual the coefficient of \(\partial^2 H\) vanishes on the side. In a side strip it is depth times a bounded multiplier, \(O_c(r^\delta)\) in unit coordinates near a tip. The estimate \(\|y\partial^2H\|_{H^{m_f-1}}\lesssim\|H\|_{H^{m_f}}\) locally with enlargement follows for integer orders from the interior derivative estimate on balls of radius comparable to depth, summed with bounded overlap. Equivalently use \(\Delta(yH)=2H_y+y\Delta H\) with zero trace and local Dirichlet regularity, which also proves the fractional case. Away from sides use ordinary interior estimates. Shifted mass terms and cutoff commutators lose at most one derivative. The common extension has the same gain, with its new commutators decaying through \(a\). Take the tangential material lift bounded in the base norm, so the transport term uses no derivatives of that lift after the normal change. Scaled coefficients of the lower terms tend to zero at the tips.

Consequently on fixed regular compact sets the residuals gain one order, and at the infinite ends their **base** operator norm tails tend to zero before applying \(CD^{-1}\). Rellich and boundedness of \(CD^{-1}\) prove compactness. This proof shows, with the noncompact terms defined by the surviving boundary and end models,
\[
 \|r_A^{\rm prin}\|=\|r_I^{\rm prin}\|=\|E_s\|=0
\]
on both patch types and in both norms. It uses the actual boundary jet, not pointwise freezing in an arbitrary graph gauge. All chart widths admitting the construction pass the .45 *principal* test. Geometric clearance, chart bounds and the norm of the reclassified compact operator determine useful widths. **[OPEN]** No numerical largest cap or strip follows. For a literal unsplit M2 lift even the individual finite-radius norms remain unknown.

### 4. Q2 · [PROVED] Smoothing, the angular count and the tail

For the original differential commutators, \([D,\psi]\) has order one and the angle commutator order zero. With support in regular annuli they map to order \(m_f-1\) in the face and \(m_f-1/2\) on the edge. The gain is one, also for a shifted mass term. A separated input makes the frozen field smooth in the transition, subject to the regularity of subsequent coefficients. Compactness follows already in the original output norms. A nonlocal lift cannot simply be commuted as a differential operator. The construction in §3 avoids that step.

For the **output gain after elimination**, use the scalar Dirichlet estimate in order \(m_f+1\) at the same weight, so that the conormal trace has order \(m_f-1/2\) on unit shells. To see the extra estimate, on the model cylinder apply the base estimate to a tangential difference quotient and use the equation to recover the remaining normal derivatives. On regular strips do the same after flattening with zero Dirichlet trace, localizing in successively larger strips. The coefficient derivative terms are controlled by the previous order. On the end absorb the small scaled coefficient differences at the higher order, keeping the annulus terms at the previous order. Interpolation of the integer estimates gives the half order without an odd-reflected forcing condition. This proves a scaled gain, **not** ordinary \(H^2\) regularity of the output all the way to the tip.

**[PROVED] Exact leading term for commutator forcing.** Suppose \(f=0\) inside a circular cap of radius \(R\) and \(u=D^{-1}f\) in the zero-value variables. Normalize the limiting scalar to the flat Laplacian and write \(h=u(R,\cdot)\). In the flat sector the exact expansion and outward derivatives are
\[
 u=\sum_{j\ge1}h_j(r/R)^{jt}\sin(jt\theta),\qquad
 h_j=\frac2\alpha\int_0^\alpha h\sin(jt\theta)\,d\theta ,
\]
\[
 (\partial_\eta u|_0,\partial_\eta u|_\alpha)=
 \sum_{j\ge1} jt\,h_j R^{-jt}r^{jt-1}(-1,(-1)^j).
\]
Apply the appropriate signs, component conversion and projection to this vector. In particular the first outward derivatives have the **same** sign in the unsigned scalar convention. In a curved cap the coefficient need not equal \(h_1R^{-t}\). For \(\Delta u=F\) with \(F=(\Delta-D)u\) after normalization in the cap and \(F_1\) its first sine coefficient, it is exactly
\[
 A=R^{-t}h_1-\frac1{2t}\int_0^R
 \big(s^{1-t}-R^{-2t}s^{1+t}\big)F_1(s)\,ds .
\]
Indeed \((r^{2t+1}(r^{-t}u_1)')'=r^{t+1}F_1\). The forbidden negative power vanishes by the domain weight. Scaled decay of the perturbation gives convergence since \(m+\delta>t\).

More generally, cutting off and moving the flat cylinder inversion line to \(m'<\min(2t,m+\delta)\), \(m'>t\), leaves exactly that first residue. This follows mode by mode from the two radial exponentials, since the shifted forcing is integrable in the new weighted norm, there is only one crossed pole, and the complementary angular denominators on both lines have a uniform elliptic bound. The same tangential differentiation argument gives the higher order there. Coefficient errors in the flux itself gain \(\delta\). Thus after subtracting a cutoff leading term the trace remainder has weight \(m'-1\), for instance \(1.1\) with \(m'=2.1\). For the revised full compact part the interior source may extend to zero. The same conclusion holds when its scaled gain is \(O(r^\delta)\) in the higher forcing norm as in §3. Apply the displayed coefficient formula with **total** \(F=\Delta u\). If such a gain is unavailable, separate a small end tail first. Neither the coefficient nor its norm follows from a bare \(K^3_{3/2}\) estimate. Coefficient extraction here is on a smoother image, never on arbitrary trial fields.

| site | zero-value Dirichlet arms in the [P1 §7](../paper3/pilot_Lstar/P1_operator_boundary_index_proof.md) quotient | independent first \(t\) slots |
|---|---|---:|
| 24k | \(b,2\) are DD of length \(\alpha\), \(a\) is DN of length \(\alpha/2\) at the even seam | 3 |
| 6d | DD of length \(\alpha/2\) at the odd seam, first \(2t\) | 0 |
| 16i | one DD sector joining the triple to itself, one DD to the fixed axis, both length \(\alpha\) | 2 |

These are five possible scalar columns before any accidental dependence in the output. In signed triple coordinates the 16i first-sector entries are opposite, and the other arm supplies the third entry. At 24k the two long arms are also detected on their separate mirrors. The count differs from the coupled-link multiplicity. The full-edge \(r^{t-1}\) has \(H^1\) derivative tail norm \(R^{t-3/2}(t-1)/\sqrt{2t-3}\) per unit amplitude. Its second derivative is not square integrable. Even at unit initial cost, reducing that tail by a factor 8 takes 21 dyadic halvings without extraction. A scaled remainder at \(m'=2.1\) needs five for the same factor **if its initial bound is one**.

#### [PROVED] A whole-edge compressor with a computable error test

For each full curve of length \(L_e\), set \(x=\log(s/(L_e-s)),\ \rho=ds/dx=s(1-s/L_e)\). On the zero-endpoint part choose the following isometries into \(L^2(dx)\), thereby specifying the norms used for sizing.
\[
 J_H y=\sqrt{\rho}\,\partial_s y,\qquad
 J_K y=(1-\partial_x^2)^{3/4}(\rho^{-1/2}y).
\]
\(J_H\) has image orthogonal to \(\sqrt\rho\). It uses the derivative norm, equivalent to \(H^1\) by endpoint subtraction and Poincaré. In particular a continuous piecewise linear function is admissible there. \(J_K\) uses the full Bessel norm on the complete logit line, equivalent to the weighted trace norm by smooth shell changes. Reflection at the regular e12 midpoint is imposed globally (odd for \(J_H\), even for \(J_K\)). Include half-copy factors isometrically. The two e48 coordinates are separate.

In \(H^{3/2}\), a nonzero jump in the first derivative across an interval boundary contributes a multiple of \(\int_0^\epsilon\int_0^\epsilon (u+v)^{-2}du\,dv=\infty\). Summing disjoint panel norms misses that divergence. \(J_K\) charges the entire interaction **before** compression. The transformed coefficients are nonlocal. \(J_H\) has no cross-panel seminorm, but integration constants, endpoint constraints and symmetry still matter. The unweighted interior face norm remains fractional.

Allow six exact output dimensions for endpoints and volume, plus the five power columns. Denote the remaining operator by \(K_*\) and write \(Z=J K_*\) on the zero-endpoint component. For unit input assume
\[
 \sum_e\|\partial_x Z_e\|_2^2\le M_1^2,\qquad
 \sum_e\|{\bf1}_{s<R\ {\rm or}\ s>L_e-R}Z_e\|_2^2\le B_R^2 .
\]
These are **sums**, not pointwise bounds per panel. From \(R\) double arclength to the midpoint, clipping the last panel, and reflect. For a panel \([a,b]\) use
\[
 d_I=\log\frac{b(L_e-a)}{a(L_e-b)},\qquad
 n_I=\left\lceil\frac{M_1d_I}{\pi\epsilon}\right\rceil .
\]
Project onto the first \(n_I\) orthonormal cosine modes including the constant in the transformed variable. For an \(H^1\) function no derivative condition at panel ends is necessary for the cosine form-domain bound. Parseval gives error \(\le d_I\|Z'\|_{L^2(I)}/(\pi n_I)\). Set the omitted tails to zero, project back to the image of \(J\) and apply its inverse. Orthogonal projection cannot enlarge the error. Hence
\[
 \|K-UV\|\le\sqrt{\epsilon^2+B_R^2},\qquad
 r\le 11+\sum_{\rm independent\ panels} n_I .
\]
One may project onto the full span of these columns instead, then orthonormalize and remove dependencies. If smooth functions are required, mollify in the transformed norm with an explicit additional error budget or use a smooth conforming trial space with a verified projection comparison. A discontinuous cosine truncation belongs in the \(J\)-image construction only. In particular its inverse is not generally smooth enough for a classical pointwise residual procedure. The five power columns have to be treated in the proper strong norm too.

**[PROVED under §1 and scaled cover hypotheses] When logarithmic sizing follows.** Use a cap partition with fixed ratios of inner and outer radii, then regular strips with length and depth comparable to distance to the closer endpoint, capped at a fixed geometric scale. Use bounded overlap and uniformly bounded rescaled cutoffs, shifted half-plane mass inverse to strip size. After dilation every regular patch has the same model estimates and the squared sums are controlled by overlap. On the cap the log cutoff is a translate, so the complete-end estimates are uniform. The §3 error terms on deeper shells gain \(r^\delta\), and annular commutators have bounded norm on their own scale. The global Dirichlet gain estimate is for a **fixed** center. These facts give \(M_1=O(1)\) as \(R_v\) varies downward. For the extracted component one can use cutoffs at \(R_v\) with coefficients normalized to that radius. Indeed rescaling the coefficient formula at a regular cross-section comparable to \(R_v\) bounds \(|A|R_v^{t-m}\) by the base solution norm and the shifted source norm in the rescaled cap. The shifted estimate there similarly bounds the remainder. Consequently its zero-endpoint tail has a uniform bound \(C(R/R_v)^\sigma\), \(0<\sigma<m'-m\) for \(R\ll R_v\), including any gain from the direct boundary row. Without extraction take \(\sigma<t-m\).

For \(J_K\) the latter assertion needs a nonlocal check. In a left-end exponential weight multiply by \(e^{-\sigma(x-x_v)}\), where \(x_v\) corresponds to \(R_v\). The shifted Bessel multiplier has modulus \(|1+(\xi\pm i\sigma)^2|^{3/4}\le(1+\sigma^2)^{3/4}(1+\xi^2)^{3/4}\) for \(\sigma<1\), by squaring inside the absolute value. Contour shift on compactly supported smooth functions followed by density proves the weighted bound. The opposite half is controlled by the unshifted estimate, as the exponential decreases there. Reverse the shift for the right end. This proves the same tail rate in transformed coordinates. A step cutoff on the physical side before \(J_K\) would invalidate the argument.

For fixed tolerance take \(R=cR_v\) with \(c\) sufficiently small, independent of \(R_v\). Then \(d_I\le\log3\), the number of panels is logarithmic, and the displayed sufficient rank is \(O(1+\log(1/R_v))\). A uniform tiny strip size \(\ell\ll R_v\), uncontrolled overlap, or a naive \(M_1\propto1/R_v\) bound need not give this result. Compactness alone gives no such rate.

**[CONDITIONAL sizing]** Use the [archived lengths](../experiments/results/S20v2_gate20a2a_surrogate_certificate.json) as design values. The e12 figure .29330894348 is the half to a **regular** seam. Use twice it for \(L_e\) and only one independent half. Use .41577580698 for e24 and .48337384217 for each e48 coordinate. There are seven independently counted ends. With \(\epsilon=.20,\ B_R\le.15\), the checks give the following sufficient counts for either isometry. \(R\) here is the **tail cutoff**, not automatically \(R_v\).

| \(R\) | panels | \(M_1=1\) | 5 | 10 | 50 |
|---:|---:|---:|---:|---:|---:|
| .00004 | 91 | 191 | 575 | 1122 | 5297 |
| .001 | 57 | 124 | 382 | 737 | 3475 |
| .002 | 50 | 110 | 340 | 653 | 3083 |
| .015 | 33 | 72 | 217 | 410 | 1937 |
| .030 | 26 | 58 | 175 | 326 | 1529 |

**[OPEN]** The exact minimum in a fixed Hilbert norm is \(\#\{j:s_j(K)>.25\}\) by the singular expansion and the kernel of any rank-\(r\) map on the first \(r+1\) singular vectors. There is no computed spectrum or verified \(M_1,B_R\). To see the indeterminacy even among smooth compact operators, add any number of independent orthogonal smooth rank-one terms of size .3 on a regular arc to the zero operator. All have the same qualitative gain and different required ranks. Recheck lengths and chart units after welding.

### 5. Q3 · [PROVED] Preimages and the Newton budget

Take \(U:\mathbb R^r\to Y\) isometric in the actual Gram norm of the captured output space. Use \(V=U^*K\) so \(UV\) is the orthogonal projection of the compact operator. For a **proof of existence of a right inverse**, the functionals in \(V\) need not be computed one at a time. It suffices to bound \(\|V\|\le\|K\|\) and the projection error. Applying that inverse numerically would require the functionals or an alternative solve.

Let the columns \((W_j,Q_j)\) obey all domain restrictions including exact incidence, with pressure included in \(Q_j\). For \(\rho_{I,j}=DW_j+BQ_j,\ \rho_{A,j}=CW_j+EQ_j-U_j\),
\[
 H_j=TQ_j-U_j=\rho_{A,j}-CD^{-1}\rho_{I,j},\quad
 \mathcal A=Q+[Q_j]V,\quad I-T\mathcal A=E_s+K-UV-HV.
\]
This correction uses the **plus** sign. Set \(c=\|CD^{-1}\|,\ e_j=\|\rho_{A,j}\|+c\|\rho_{I,j}\|\). The requested sufficient sum test is \(\sum e_j\|v_j^*\|\le.15\). Take \(e_j\le.15/(r\|v_j^*\|)\) for nonzero rows or a common \(.15/\sum\|v_j^*\|\). With equal cost splitting, allow \(e_j/2\) for the boundary and \(e_j/(2c)\) for the interior. A stronger Hilbert test is
\[
 \|HV\|\le \|V\|\sqrt{\sum_j e_j^2},
\quad\text{or}\quad
 \|HV\|\le\|V\|\big(\sqrt{\lambda_{\max}G_A}
                +c\sqrt{\lambda_{\max}G_I}\big)
\]
using the two residual Grams. A verified joint flux residual Gram can exploit cancellation. Measure \(\|[Q_j]\|\) in the domain Gram too. A large condition number of the unorthogonalized power/panel basis can invalidate a naive per-column target.

**[CONDITIONAL]** For \(\|V\|\le10,\ c\le5\), using the same conservative bound 10 per row, the common combined tolerances are as follows. The last column is the interior-only allowance with half of the Hilbert budget, rounded for display.

| rank | sum test | Hilbert test | interior in split Hilbert test |
|---:|---:|---:|---:|
| 100 | 1.50e-4 | 1.50e-3 | 1.50e-4 |
| 500 | 3.00e-5 | 6.71e-4 | 6.71e-5 |
| 1000 | 1.50e-5 | 4.74e-4 | 4.74e-5 |
| 5000 | 3.00e-6 | 2.12e-4 | 2.12e-5 |

**[PROVED]** Put \(a=\|\mathcal A\|\le\|Q\|+\|[Q_j]\|\|V\|\), \(b=\|D^{-1}B\|,\ d_0=\|D^{-1}\|\). With index zero the right-inverse test gives
\[
 M_T\le a/(1-q),\qquad M_{\mathcal L}\le d_0+\sqrt{1+b^2}\sqrt{1+c^2}M_T .
\]
The stated .45+.25+.15 gives \(q=.85\) and \(6.667a\). With §3's matched version the same last two budgets would give \(q=.40\) and \(1.667a\), **only after repricing \(K,V,a\)**. Use the full volume response including its pressure term throughout.

For a quantitative Lipschitz bound write the bulk row in material charts as \(A(Z):D^2X\) plus linear pressure, and angle row as \(\Phi(Z|_e)\), \(Z=DX\). Suppose a unit trial direction has first jet multiplier norm at most \(u\), second jet forcing norm at most \(v\), and trace first jet norm at most \(w_e\), including affine modes and extension. Let \(H_0\) bound the center-plus-ball second jet in forcing units. Bound the two derivatives of \(A\) by \(a_1,a_2\) in these multiplication norms and the second derivative of the projected angle map by \(p_2\) in the bilinear trace norm. Include chart, shell and product constants in these numbers. For a volume Hessian bound \(v_2\) the product rule gives
\[
 L_{\mathcal L}\le\sqrt{(a_2H_0u^2+2a_1uv)^2+(p_2w_e^2)^2+v_2^2}.
\]
A nonlinear pressure density would add its own Hessian. For an exact Dirichlet solution graph, the reduced second derivative is
\[
 (-CD^{-1},I)\,\mathcal F''\big[(-D^{-1}B,I)^t\,\cdot,\ (-D^{-1}B,I)^t\,\cdot\big],
 \qquad L_T\le\sqrt{1+c^2}(1+b^2)L_{\mathcal L},
\]
where the superscript denotes stacking the two maps, and \(b,c\) must hold on the whole ball. Thus an exact face solve can be attractive, but using the coupled residual as the reduced \(\eta\) is unwarranted. At a non-solution one can test the full system directly. Alternatively validate the face correction and its effect on the reduced residual and derivative first.

**[CONDITIONAL sensitivity]** The following uses \(d_0=10,\ b=2,\ c=5,\ a=20,\ L_{\mathcal L}=1000\) as trial limits, keeping them fixed to show the dependence on \(q\). It gives \(L_T\le25495.1\). Each product uses its own hypothetical residual \(10^{-10}\). At \(10^{-11}\) divide each product by ten.

| \(q\) | \(M_T\) | \(M_{\mathcal L}\) | \(2M_{\mathcal L}^2L_{\mathcal L}\eta\) | \(2M_T^2L_T\eta\) |
|---:|---:|---:|---:|---:|
| .85 | 133.33 | 1530.23 | .4683 | .09065 |
| .40 | 33.33 | 390.06 | .03043 | .00567 |

The same .85 test with \(L_{\mathcal L}=10^4\) fails at \(10^{-10}\) (4.683). More generally at \(L=10^2,10^3,10^4\) the inverse must lie strictly below about 7071, 2236, 707 respectively at \(10^{-10}\), or 22361, 7071, 2236 at \(10^{-11}\). The ball of radius \(2M\eta\) must lie in the verified charts. **[OPEN]** None of \(a,b,c,d_0,L,\eta\) is certified by this scenario. Index zero alone permits a nontrivial global kernel. A small pointwise residual cannot be substituted in these differentiated norms.

### 6. Q4 · [CONDITIONAL recommendation] Which implementation first

| Cost | broken \(H^{5/2}\), integer edge | weighted \(K^3_{3/2}\), log edge |
|---|---|---|
| Interior residual | whole-face \(H^{1/2}\), critical across artificial cuts | local integer order one, full parity |
| Skeleton norm | local derivative after endpoint split | global order \(3/2\), whole-edge \(J_K\) or rigorous cross terms |
| Sharp cone forcing to flux in §2 units | 2.37785 | 4.43022 |
| Sharp cone inverse for clamped traces in §2 units | 7.20977 | 4.80652 rounded up |
| Rank proof | local derivative projection and integration | Bessel transform plus exponential tail estimate |
| Repeated column cost | fractional two-dimensional residuals for every column | integer two-dimensional residuals and fractional one-dimensional traces |

I would choose **weighted order three with the complete log edge norm**. The expensive repeated operations are two-dimensional strong residual and Gram evaluations. Keeping them local makes the principal trade worthwhile. The unweighted alternative wins the edge-locality comparison and has a smaller direct sector transfer in its own units. There is no norm-independent ordering of inverse sizes. For the first 169-bit run, enclose the conforming chart jets, mass-scaled strip and annular estimates, then \(M_1,B_R,\|K\|\) and the global \(d_0,b,c\) before commissioning hundreds of preimages. Test the five corner columns and the six endpoint/volume columns first. If a rigorous compact bound is excessive, change the splitting or improve the residual estimates before increasing rank.

**[PROVED scope of computation]** Run from the worktree root with the following command.

```sh
/Users/mingyu/project-kelvin/.venv/bin/python -B research_v2/verify_p2b_tier2.py
```

The script uses 169-bit mpmath intervals for the model inequalities, polynomial coefficients and panel ceilings, with exact rational panel endpoints. The M2 replay values and Newton scenarios are floating-point diagnostics. It reads only the archived length fields. There is no interval validation of a curved global operator, an admissible maximal radius, the actual finite rank or Goal A here.
