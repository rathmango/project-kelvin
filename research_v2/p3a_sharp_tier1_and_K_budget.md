# P3-A · Weighted global Dirichlet and Schur audit

16 December 2026 · [Checks](verify_p3a_bounds.py) · [center](proto_conforming_center.py) · [P2-A](p2a_dirichlet_bounds.json) · [P2-B](p2b_tier2_1d_schur_analysis.md) · [core](core_lemma_h52_dtn_audit.md)

## Decision

**[OBSTRUCTED] No quantitative GO on the present evidence.** The obstruction is a missing proof of the compact budget and nonlinear bounds. There is no demonstrated need to re-optimize the center yet. In particular an upper estimate for the inverse cannot be read as a lower bound on it.

**[CONDITIONAL]** I obtain the following sufficient upper bounds by a global calculation. They are rounded up, not asserted optimal. The scalar Tier-1 comparisons including the absorptions are checked with 180-bit interval arithmetic. The hypotheses in §2 still need continuum validation on the welded center.

| full planar face | unweighted Hessian | weighted inverse \(d_0\) | \(c\), complete logit | \(c\), physical ray |
|---|---:|---:|---:|---:|
| F1 | 1.190 | 26.0 | 42.2 | 63.8 |
| F2 | 1.166 | 23.4 | 37.1 | 56.2 |

**[PROVED]** The skeleton lift can be chosen so that \(b=0\) at the linearization point, including pressure. With arbitrary admissible lifts there is no finite uniform bound on \(b\). This choice transfers costs to the material coordinate map. For the clamped, pressure-free P2-B regularizer before finite correction, at least **11 singular values of the defect are ≥1** under the index hypotheses. Holding the skeleton trace map fixed, changing only the interior collar jet leaves the entire Schur defect unchanged. No unique numerical \(M_1,B_R,\|K\|,r_{\rm 1D}\) is specified by §3 of P2-B. Section 7 gives an obstruction even within its partition construction.

**[OBSTRUCTED]** The proposed uniform concavity cap .354 fails in the numerical reconstruction. A third derivative of the curve of size 16245 is quite plausible well inside the pure-jet core. There is no evidence of a third-derivative jump at a ring. Unweighted arclength differentiation and conormal differentiation give very different numbers.

## 1. Geometry and reproducibility

Run from the worktree root.

```sh
/Users/mingyu/project-kelvin/.venv/bin/python -B research_v2/verify_p3a_bounds.py
/Users/mingyu/project-kelvin/.venv/bin/python -B research_v2/verify_p3a_bounds.py --geometry
/Users/mingyu/project-kelvin/.venv/bin/python -B research_v2/verify_p3a_bounds.py --geometry --n 30 --step .007
```

**[CONDITIONAL · diagnostics]** The archived quick Grisvard script uses the base surrogate on a truncated parameter interval with endpoint trimming. It misses the singular part. The current P2-A JSON has maxima 160.227752 and 107.761895. The code uses three successive differences on thinned, clustered nodes and excludes distances below a quarter of the tabulated radius, at least .0025. It contains no 16245 entry. I cannot attribute that particular earlier number to an exact code path.

I differentiated the actual projected welded skeleton at nine symmetric nodes using high precision before conversion to doubles. With parameter derivatives \(v,a,j\) and orientation sign \(\sigma\), the derivative with respect to planar arclength is \(\sigma[(v\times j)/|v|^4-3(v\times a)(v\cdot a)/|v|^6]\). On e48a near the F1 tip at \((u_{10},0)\) the results are as follows.

| planar distance | signed curvature or derivative |
|---:|---:|
| about \(9.7\,10^{-10}\) | \(\kappa=-178.920\) |
| .0000600832 | \(\kappa'=20892.37\) |
| .0000721243 | \(\kappa'=16308.83\) |
| .0000751294 | \(\kappa'=15430.63\) |
| .0002003432 | \(\kappa=-2.25026,\ \kappa'=4080.88\) |

On e48a the two step fractions .001 and .004 gave the same maximum sampled \(|\kappa'|\) of 132.62313 outside .0025 at the common grid points. A value of 16245 **outside** .0025 would be suspect. Near zero the expected powers are \(r^{t-2},r^{t-3}\), \(t=\pi/\arccos(-1/3)\). The bounds below use .64 in place of \(t-1\).

**[PROVED for the mathematical ring formula]** In [the kernel](../experiments/scripts/d16_ring_qd_core.c) the ramp is \(S=u^5(126-420u+540u^2-315u^3+70u^4)\), with \(S'=630u^4(1-u)^4\). Extension by its endpoint constants matches through order four. Products with smooth pieces and transitions between analytic ring formulas are \(C^{4,1}\) at positive radius. Under transversality this is preserved by implicit intersection, the exact weld on regular arcs and inversion of the edge parameter. A normal collar constructed with one curve derivative is locally \(C^{3,1}\). This argument concerns exact common knots, not literal machine branching or independent Chebyshev fits to different derivatives. The zero extensions of the weld at tip projections need compatible jets too. The center code assumes high-order vanishing there. A floating-point holdout does not prove it.

**[CONDITIONAL · diagnostics]** Across every radial knot including .0002 on three interior rays per face I evaluated the four independent base third derivatives at \(r_k(1\pm\epsilon)\). The maximum norm of the two-sided difference multiplied by \(r_k^{1.36}\) dropped from \(1.331\,10^{-6}\) to \(1.331\,10^{-8}\) on F1 and \(1.895\,10^{-6}\) to \(1.895\,10^{-8}\) on F2 when \(\epsilon\) decreased from \(10^{-5}\) to \(10^{-7}\).

A fan of triangles from \((-.04,0),(.30,0)\) to the sampled curves gives full areas .437273 and .304525. The F2 quadrilateral Coons ordering runs clockwise, so a negative signed minimum alone does not diagnose a fold. The fan avoids using that determinant. Sampled boundary slopes reach .107477 and .171573, **above** both P2-A padded interior maxima. Estimated \(L^4\) norms of \(\operatorname{div}A\) are .02323 and .04471. These quadratures and extrema are only checks on hypotheses.

## 2. Precise implication and remaining geometry guards

Use the core Dirichlet isomorphism under its hypotheses. Write \(d=\min(.14,\operatorname{dist}(x,\mathcal V)), R=.14\). All derivatives in the bulk are Cartesian with Frobenius multiplicities. Set
\[
 Dv=-\operatorname{div}(A\nabla v)=f,\quad
 A=W^{-1}I-W^{-3}pp^t,\quad p=\nabla h,\quad W^2=1+|p|^2,\quad b_A=\operatorname{div}A .
\]
Use \(F^2=\int (|f|^2/d+d|\nabla f|^2)\,dA\) and \(\|v\|_X^2=\sum_{j=0}^3\int d^{2j-5}|D^jv|^2\). In shell notation the forcing has weight \(3/2-2\). The two powers **in the area integral** must be \(-1,+1\) as in the center code. Equivalently the factors on a log annulus with measure \(dr/r\,d\theta\) are \(r^{1/2},r^{3/2}\). Using those latter factors against planar area would change the problem.

**[CONDITIONAL]** The following inequalities are inputs. Every entry is an upper bound except the Dirichlet eigenvalue and angular frequency.

| quantity | F1 | F2 |
|---|---:|---:|
| area | .45 | .32 |
| \(\lambda_1\) lower bound | 41 | 59 |
| \(S=\sup\lvert x-x_0\rvert/\inf (x-x_0)\cdot n\), exterior normal on boundary | 1.37 | 1.66 |
| \(\mu=\inf\pi/\omega(r)\), each circular section in the five disjoint caps | 1.595 | 1.63 |
| \(\sup \lvert p\rvert\) | .11 | .175 |
| \(k_m=\sup d^{.36}\kappa_-\) | .11 | .045 |
| \(b_0=\sup d\lvert b_A\rvert,\ b_s=\sup d^{.36}\lvert b_A\rvert\) | .011, .024 | .019, .050 |
| \(A_1=\sup d\lvert DA\rvert,\ b_1=\sup d^2\lvert Db_A\rvert\) | .010, .006 | .022, .009 |
| \(k_n=\sup d\kappa_-,\ k_a=\sup d\lvert \kappa\rvert,\ k_p=\sup d^2\lvert \kappa'\rvert\) | .025, .028, .016 | .014, .023, .011 |

For example Faber–Krahn suffices with sharper area guards .44 and .305. Sampled angular frequency minima are 1.5997 and 1.6388, sampled \(d^{.36}\kappa_-\) maxima .10519 and .03800. Only the curvature derivative in this table uses planar arclength. Assume a single angular interval at each radius in each cap, length \(\omega\in[5/3,2]\), and that the angle between the two unoriented normal lines divided by \(\omega\) is at least .55. Physical arclength \(s\) on each incident arm satisfies \(|ds/dr|\le1.05\) there.

Assume disjoint injective planar inward normal strips of depth \(w d_e\), \(w=.70\), \(d_e=d|_e\), with \(.96\le d/d_e\le l=1.30\) inside. The sampled depth ratios are between 1 and 1.229. For the active full arcs assume \(L_e\ge.415\), \(\rho=s(1-s/L_e)\), \(x=\log(s/(L_e-s))\), \(1/2.1\le\rho/d_e\le1.06\). Also use \(\rho/\ell_s\le1.06,\ \ell_s/\rho\le2.1\) with \(\ell_s=\min(s,L_e-s,R)\). With planar arclength \(u\), \(m=du/ds\in[.98,1]\), planar unit tangent \(\tau\), and \(\beta=\sqrt{1+(p\cdot\tau)^2}/W^2\), use
\[
 |m_x|\le .02,\quad |\beta_x|\le .03,\quad |\beta_{xx}|\le .06 .
\]
The sampled active lengths are approximately .58662, .41578 and .48337. In particular e12 crosses a regular seam. Use whole arcs, the clamped projected direction-angle rows, isometric signed copies and the volume convention \(12\int_{F1}v\). A different angular normalization, parity weight or volume scaling needs its own factors.

## 3. [PROVED] Global unweighted estimate under §2

Normalize \(\|f\|_2=1\). Write \(a=(1+\sup |p|^2)^{-3/2}, E=\sqrt{(1-a)^2+(1-a^{1/3})^2}, G=1/(a\sqrt{\lambda_1})\). Then \(\|\nabla v\|_2\le G\) by energy. Put \(H_0=\|D^2 v\|_2, Q_0=\|\Delta v\|_2, g=\partial_n v\). The divergence of \((\operatorname{cof}D^2v)\nabla v\) is \((\Delta v)^2-|D^2v|^2\), and its normal trace is \(\kappa g^2\) since \(v_{\tau\tau}=\kappa g\) in the Cartesian Hessian. This proves the Kadlec–Grisvard identity with the convex sign positive. The two-dimensional Rellich field
\(2((x-x_0)\cdot\nabla v)\nabla v-(x-x_0)|\nabla v|^2\)
gives \(\int g^2\,du\le2SGQ_0\).

Here and below one can first cut the **solution** off at each tip on \([\epsilon,2\epsilon]\). The weighted norms of the difference tend to zero by the local product rule with \(r^j|D^j\chi|\) bounded and the vanishing integral over the shrinking caps. All identities away from vertices follow by order-three Dirichlet approximation in regular boundary charts, for example by flattening and subtracting the lifted trace after smoothing. Apply the inequalities to the cutoff solutions with their own right sides, then pass to the limit. This avoids any presumed point evaluation of a singular Hessian. The unweighted estimate extends to general \(L^2\) forcing by density, energy uniqueness and completeness in \(H^2\).

For any angular vector \(z\), integrate the derivative of \((2\theta/\omega-1)|z|^2\) to get
\[
 |z(0)|^2+|z(\omega)|^2\le1.2\|z\|^2+2\|z\|\|z'\|.
\]
For \(z=\nabla v\) the endpoints lie on the two normal lines, so \(.55\|z\|\le\|z'\|\). Indeed the mixed variational eigenproblem has free derivative perpendicular to the allowed line at each end. In coordinates of the first line the modes are \((A\cos k\theta,B\sin k\theta)\), and the second conditions give \(k\omega=\pm\angle(n_1,n_2)\bmod\pi\). The smallest positive frequency gives the assertion. Thus on \(r<\delta=.02\) the negative contribution is bounded by
\[
 D_* H_0^2,\qquad D_*=1.05 k_m\delta^{.64}(1.2/.55^2+2/.55).
\]
The factor 1.05 accounts for the arclength Jacobian. Elsewhere use \(B_* Q_0\) with \(B_*=2 k_m\delta^{-.36}SG\).

To include the singular drift, put \(M=b_s(|\Omega|R^{-1.44}+10R^{.56}/.56)^{1/4}\), an upper bound on \(\|b_A\|_4\) by angular integration. For the zero extension of \(z=|\nabla v|^2\), total variation is at most \(2GH_0+2SGQ_0\), including the boundary jump. On each coordinate line the absolute value is bounded by half the total variation of the line. Multiplying the two bounds, integrating and using the two-component Cauchy inequality gives \(\|z\|_2\le |Dz|(\mathbb R^2)/(2\sqrt2)\). This proves the required inhomogeneous Ladyzhenskaya estimate without applying a zero-trace inequality to the gradient. Consequently
\[
 (1-D_*)H_0^2\le Q_0^2+B_*Q_0,
 \qquad Q_0\le1+EH_0+M\sqrt{(2GH_0+2SGQ_0)/(2\sqrt2)} .
\]
A strict upper comparison pair works by dividing both variables by the larger ratio to the proposed pair if that ratio exceeds one. The right sides scale at most homogeneously in their respective degrees. The same argument is used below.

The pairs used are \((1.190,1.050)\) and \((1.166,1.105)\). The \(L^4\) envelopes are .046066 and .091809 rounded up.

## 4. [PROVED] A global weighted argument under §2

The calculation avoids all annular cutoff losses and an overlap factor for artificial patches. P2-B's 4.430218 and \(\sqrt{3/8}\) are direct **model** costs. They do not apply to a whole curved face with the logit norm. Here a different direct global calculation replaces that localization step.

Normalize \(F=1\). Write \(U,P,H,V\) for the norms of \(v,\nabla v,D^2v,D^3v\) with factors \(d^{-5/2},d^{-3/2},d^{-1/2},d^{1/2}\). Write \(Q,Q_1\) for the last two norms with the Hessian replaced by \(\Delta v=q\) and the third derivative by \(\nabla q\). Then
\[
 Q\le 1+EH+b_0P,\qquad Q_1\le 1+EV+(A_1+b_0)H+b_1P .
\]

### Lower moments

Put \(z=d^{-3/2}v\). Test the equation by \(d^{-3}v\). By symmetry of \(A\) the mixed terms cancel exactly and
\[
 a\|\nabla z\|^2\le U+\tfrac94 U_c^2,
\]
where \(U_c\) is the square sum in the five disjoint caps, expressed as a norm. This test follows first on the cutoff solutions of §3, with the Lipschitz weight clipped at \(R\). No derivative of a jump in \(d'\) is used. By angular Dirichlet Poincaré the angular part of the left hand side is at least \(a\mu^2 U_c^2\). With \(\nu=a\mu^2-9/4>0\), the exterior contributions satisfy \(U_e\le G/(\sqrt{\lambda_1}R^2)\) and \(P_e\le G/R\), since \(\|f\|_2\le\sqrt R\). Therefore
\[
 U_c^2\le u_*^2=\frac{1+\sqrt{1+4\nu^2 U_e^2}}{2\nu^2},\quad
 U\le U_*=(u_*^2+U_e^2)^{1/2}.
\]
On the caps \(d^{-3/2}\nabla v=\nabla z+3ze_r/(2r)\) and \(\|z_r\|^2\le (U_*-\nu U_c^2)/a\). Young with \(y=3.4\) gives
\[
 P^2\le (G/R)^2+(U_*+4.5u_*^2)/a+
 1.5u_*^2/y+1.5y(U_*-\nu u_*^2)/a .
\]
Indeed the coefficient of \(U_c^2\) after this split is positive in both cases.

### Hessian

Use the same cofactor identity as §3 with weight \(1/d\). Since
\(\operatorname{cof}D^2v=qI/2-(D^2v-qI/2)\), the operator norm is at most \(|q|/2+|D^2v|/\sqrt2\). Put \(j=1-wk_a\). The fundamental theorem with multiplier \(1-y/(w d_e)\) along each inward normal of depth \(y\), followed by Cauchy and the strip Jacobian bound \(j\), gives
\[
 \int g^2/d_e^2\,du\le G_2=(l^3 P^2/w+2l^2 PH)/j.
\]
For example the first integrand after the normal integration is \(|\nabla v|^2/(w d_e^3)\). Each interior point is counted at most once. Thus
\[
 H^2\le Q^2+P(H/\sqrt2+Q/2)+k_n G_2.
\]

### Order three without differentiating a partition

Write \(h=(v_{11}-v_{22},2v_{12})\) in this paragraph only, \(h_0=\sqrt2 H,\ L=\sqrt2 V\). The norms of \(h/\sqrt d,\sqrt d\,Dh\) are at most \(h_0,L\). The same normal integration gives
\[
 \int |h|^2\,du\le H_b=(l h_0^2/w+2 h_0 L)/j .
\]
Use the positive boundary orientation with \(\tau=Jn\), \(J\) a positive quarter turn. Put \(e=(n_1^2-n_2^2,2n_1n_2)\), \(a_h=e\cdot h=q-2\kappa g,\ b_h=Je\cdot h=2g'\). Primes are planar arclength derivatives. Extend \(Je\) along the same normal strips multiplied by \(1-y/(wd_e)\) and by zero beyond them. The result \(B\) has \(|B|\le1\),
\[
 d|DB|\le D_e=l\sqrt{w^{-2}+(1+2k_a)^2/j^2}
\]
because \(|d'_e|\le1\). Extend \(b_h=B\cdot h\).

Pointwise \(\nabla q=(h_{1,1}+h_{2,2},h_{2,1}-h_{1,2})\), so
\(2|D^3v|^2=|\nabla q|^2+|Dh|^2\) and \(|\nabla q|^2=|Dh|^2+2\det Dh\). Stokes applied to \(d(h_1\,dh_2-h_2\,dh_1)\), with the first \(d\) denoting the weight, gives
\[
 V^2\le Q_1^2+\tfrac12 h_0 L-\tfrac12\int_{\partial\Omega}d\det(h,h')\,du .
\]
Rotation of the boundary frame has speed \(2\kappa\). Expanding and integrating once along each side gives exactly
\[
 \int d\det(h,h')=
 2\int\sqrt d\,q\,(\sqrt d\,b_h)'
 +4\int(d\kappa'+d'\kappa/2)g b_h
 +2\int d\kappa (b_h^2+|h|^2).
\]
The first integral without the factor 2 equals the interior integral of the determinant of the gradients of \(\sqrt d\,q,\sqrt d\,b_h\). This is the step that avoids estimating the trace of a third derivative. It yields
\[
 V^2\le Q_1^2+\tfrac12h_0 L+
 (Q_1+Q/2)(L+(D_e+1/2)h_0)+2k_n H_b+
 2(k_p+k_a/2)\sqrt{G_2 H_b}.
\]
All products are integrable by the displayed estimates applied to tip cutoffs. The right hand sides divided by \(H^2\), then \(V^2\), decrease in their respective positive unknowns after the preceding bounds have been substituted. The strict comparisons checked in the script are therefore sufficient.

| face | \(U\) | \(P\) | \(H\) | \(Q\) | \(V\) | \(Q_1\) | \(\sqrt{H_b}\) | \(\sqrt{U^2+P^2+H^2+V^2}\) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| F1 | 4.390 | 9.720 | 9.37 | 1.284 | 21.75 | 1.666 | 34.120 | 25.973 |
| F2 | 3.679 | 8.382 | 7.85 | 1.526 | 19.97 | 2.330 | 29.495 | 23.329 |

## 5. [PROVED] Direct whole-edge traces under §2

Use Hilbert sums. The signed rotation on the zero-Dirichlet variables is \(\pm\beta g\) by differentiating the graph normal. Projection in orthogonal coordinates and restriction to active edges are contractions. Let \(Y=g/\sqrt\rho,\ Z=\beta Y,\ m_*=.98,\ t_*=1.06,\ r_*=2.1\). The norm sought is \(\|Z\|_{H^{3/2}(\mathbb R)}\). On caps \(r<r_c=.04\) use the angular endpoint estimate from §3 for \(\nabla v\), and \(\rho\ge r(1-1.05r_c/.415)\). Elsewhere \(\rho\ge r_c(1-r_c/.415)\) and the Rellich estimate from §3 applies with \(\|f\|_2^2\le R\). Hence
\[
 Y_0^2=\frac{1.05(1.2P^2+2PH)}{(1-1.05r_c/.415)^2}
 +\frac{2SG R Q_0}{m_*[r_c(1-r_c/.415)]^2}\ \ge\ \|Y\|_2^2 .
\]
Since \(Y'=\sqrt\rho\,m v_{n\tau}-\rho_sY/2\) in \(x\), with \(v_{n\tau}=b_h/2\), put
\(Y_1=\sqrt{H_b}/2+Y_0/2,\ Y_{1/2}^2=Y_0\sqrt{Y_0^2+Y_1^2}\). These bound the derivative and the squared half norm respectively.

On \(0<t<\zeta=.65\) pull back from the point of planar inward depth \(t\rho\) above \(s(x)\). This lies in the guarded strip. Extend
\(A_f=\sqrt\rho\,\beta m\, v_{n\tau}\)
using the boundary frame at each foot. The differential divided by \(\rho\) has determinant in modulus at least \(j_*=m_*j\) and operator norm at most
\(C_*=\|\left(\begin{smallmatrix}1+w k_a&\zeta\\0&1\end{smallmatrix}\right)\|_2\).
Symmetry of the third derivative gives
\(|D^3v(n,\tau,\cdot)|\le |D^3v|/\sqrt3\). Thus
\[
 \|A_f\|_2\le A_0=\sqrt{l r_*/j_*}\,H/\sqrt2,\quad
 \|\nabla A_f\|_2\le A_g=C_*\sqrt{t_*/(.96j_*)}\,V/\sqrt3+
 (.56+2k_at_*)A_0 .
\]
In the lower terms \(A_0\) also bounds the pulled-back norm of \(\sqrt\rho|D^2v|/\sqrt2\). Differentiating the rotating frame costs at most \(2|\kappa|\) in these units. Minimizing strip Dirichlet energy at each frequency \(k=|\xi|\) with free upper trace gives \(k\tanh(\zeta k)\). Since \(2\zeta k\ge\operatorname{arsinh}k\), this dominates \(\sqrt{1+k^2}-1\). Therefore the boundary half norm costs at most \(A_h=\sqrt{H_b/4+A_g^2}\).

For a multiplier bounded by \(a_0\) with derivative bounded by \(a_1\) use the half-norm bound \(\sqrt{a_0(a_0+a_1)}\) by interpolation. This gives
\[
 \|Z\|_{1/2}\le Z_0=\sqrt{1.03}Y_{1/2},\quad
 \|Z'+b_x^* Z\|_{1/2}\le Z_d=A_h+\sqrt{.03\cdot.09}Y_{1/2},
 \qquad b_x^*=\rho_s/2=-\tfrac12\tanh(x/2).
\]
In fact \(\|Z'\|_{1/2}\le Z_d\). To check the sign, let \(P\) be the mass-one Poisson extension of \(Z\) to infinite depth and write \(b=b_x^*\). Its \(H^1\) energy realizes the squared half norm by Fourier transformation. The extension \(P_x\) solves the same equation, so one may pair it with \(bP\) in the energy to compute \(\langle Z',bZ\rangle_{1/2}\). Twice the real part after integration by parts is
\[
 \int -b'(3|P_x|^2+|P_y|^2)+(b'''-b')|P|^2\ge0 ,
\]
because \(b'\le0,\ b'''=b'(1-\tfrac32\operatorname{sech}^2(x/2))\). Density removes compact-support requirements.

Consequently the squared log cost is at most \(Z_0^2+Z_d^2\). For the physical center ray norm use \(\ell_s\) from §2. Under logit change the Slobodeckij kernel times both differentials is \(dx\,dx'/(4\sinh^2((x-x')/2))\), dominated by \(dx\,dx'/|x-x'|^2\). Its \(1/(2\pi)\) normalization gives the homogeneous half seminorm by Plancherel. The transformed argument is \(\sqrt{\ell_s/\rho}(Z'+b_x^*Z)\), whose multiplier has logarithmic derivative at most \(1/2\) in modulus, including the two clipping transitions almost everywhere. The squared ray bound is therefore
\[
 t_*^2 Y_0^2+(\sqrt{H_b/m_*}/2+.03Y_0)^2+1.5r_*Z_d^2 .
\]
Finally add \( (12\sqrt{.45}G\sqrt{R/\lambda_1})^2\) to each F1 squared bound for the volume row. This gives the decision table. **[OPEN]** No small FEM claim is needed for these conditional estimates. Determinant bounds alone cannot establish a smaller constant such as 20, since coefficient and trace derivatives enter at order three.

## 6. Lift choice and matched conormals

**[PROVED]** Given any fixed material lifting \(L\), add a zero-boundary vertical correction \(Z\) from the skeleton domain to the full Dirichlet space, preserving parity. Then \(B\mapsto B+DZ,\ E\mapsto E+CZ\). Thus \(T\) is unchanged, while \(D^{-1}B\mapsto D^{-1}B+Z\). The derivative-adapted lift \(Z=-D^{-1}B\) gives exactly zero at the center, including the pressure column if it too is lifted. It can be frozen as a linear change of variables. It needs the original Dirichlet response to implement and its cost reappears in nonlinear chart estimates. Conversely scaling a nonzero rank-one \(Z\) makes \(b\) arbitrarily large. **[OPEN]** No numerical \(b\) in a fixed computational gauge is determined. Under §2 any original lift with verified \(\|B\|\le B_0\) has \(b\le26 B_0\).

**[PROVED under scaled jet assumptions]** Let \(s\) start at the tip and \(y\) be planar depth in the reference sector. On the graph the planar projection of the outward unit conormal is
\[
 u(s)=\frac{n-p_n p_\tau\tau/(1+p_\tau^2)}
 {\sqrt{1+p_n^2/(1+p_\tau^2)}} .
\]
Indeed its lift has length one and is orthogonal to the spatial tangent. Start the side chart with the frozen projected conormal at the apex and correct the trace by the arclength curve minus its linearization, using an angular mask of zero normal derivative. To correct the inward jet add
\[
 W_c=y b(s)(1-4y^2/s^2)_+^5,\qquad b(s)=u(0)-u(s).
\]
The derivative at depth zero is exactly \(b\). The two supports are disjoint at the model opening. This chart has the required boundary metric, with interior invertibility on sufficiently small caps by convergence of the first jet. A unit-depth cutoff with a flat neighborhood is unnecessary for the first jet.

If \(|b^{(j)}|\le B_j s^{.64-j}\), the most singular term in \(\partial_s^3 W_c\) contains \(y b'''\), and a mixed derivative contains \(b''\). Both have size \(O(s^{-1.36})\). There is no unscaled uniform third derivative. **[CONDITIONAL]** As a quantitative check, for \(B=(.22,.13,.08,.09)\) the script uses exact rational Bernstein estimates on 16 equal subintervals of \(z=2y/s\). For each term \(s^a b^{(k)}P(z)\) a depth derivative replaces \(P\) by \(2P'\) and lowers \(a\) by one. A side derivative gives \(s^{a-1} b^{(k)}(aP-zP')+s^a b^{(k+1)}P\). Combining the coefficients by the triangle inequality, then counting symmetric multiplicities, gives
\[
 s^{m-1-.64}|D^m W_c|\le(.021,.228,2.210,29.010)_m,\qquad 0\le m\le3 .
\]
The last constant enters a separate product estimate. At .0002 its contribution to \(s^2|D^3W_c|\) is below .125. These are bounds for the jet correction alone. At step .007 the sampled maxima of \(d^{j-.64}|u^{(j)}(s)|\) for \(j=1,2,3\) were (.10522,.05012,.05223) on e48a and (.08650,.02687,.04034) on e24. This probe uses \(d\) instead of \(s\), and excludes extremely small distances in the differentiated normal data. It does not certify the \(B_j\). Differencing binary64 conormals with a step proportional to distance to a **regular midpoint** spuriously produced third-derivative factors above 1000. The script excludes this near-midpoint grid from that diagnostic. The high-precision curve computation does not have that restriction.

For an explicit residual check let \(Z=DX\) be the resulting spatial differential in model Cartesian coordinates, \(Z_0\) an isometry and \(h_j=\sup r^j|D^j(Z-Z_0)|_F\), \(0\le j\le2\), with \(h_0\le.1\). These symbols are local to this paragraph. Writing \(G=(Z^t Z)^{-1}\), \(P=GZ^t\), the metric Laplacian is \(G:D^2H-(G:P D Z)\cdot DH\), with the first two indices of \(D^2 X\) contracted by \(G\). The singular values of \(Z\) lie in [.9,1.1]. Therefore
\[
 |G-I|_F\le2.60h_0,\quad r|DG|_F\le3.36 h_1,\quad
 \|P\|\le1/.9,\quad r|DP|_F\le4.94h_1.
\]
These follow by differentiating the inverse and the product, using \(2(1.1)/.9^4<3.36\). With \(|G|_F\le1.75\), the drift and its derivative multiplied respectively by \(r,r^2\) cost \(1.95h_1\) and \(12.5h_1^2+1.95h_2\). Hence the two forcing norms of \((\Delta_X-\Delta)H\) are bounded componentwise by
\[
 \begin{pmatrix}
 1.95 h_1&2.60 h_0&0\\
 12.5 h_1^2+1.95 h_2&5.31 h_1&2.60 h_0
 \end{pmatrix}
 \begin{pmatrix}\|r^{-3/2}DH\|\\ \|r^{-1/2}D^2H\|\\ \|r^{1/2}D^3H\|\end{pmatrix}.
\]
This directly controls differentiated second-order and drift terms. A potential \(V\) adds \(\sup r^2|V|\) on the value and first derivative and \(\sup r^3|DV|\) on the differentiated value. For the normal Jacobi potential these are \(O(r^{1.28})\). A coefficient multiplying a tangential velocity satisfies the identical value estimate, with \(O(r^{.64})\) for the scaled derivative of curvature transport. These statements follow by the differentiated graph formulas from the scaled jets. The common scalar \(a(v)\) is the product of a scaled smooth matrix and the prescribed trace. Its matrix vanishes at the balanced tip and has scaled derivatives \(O(r^{.64})\) by matrix inversion. The common extension's three projected derivatives cancel when the profiles and first jets agree. Each extended product still belongs to the bulk space by the scaled product rule and the Poisson lift of the core. Thus **membership** of \(r_I\) in the weighted forcing space survives. An extra derivative requires the corresponding fourth chart and fifth center bounds as in P2-B. **[OPEN]** The displayed matrix does not include cutoffs, pressure, common lifting costs, transport, or global application of \(CD^{-1}\). It is not a compact norm estimate.

## 7. Compact budget on this center

### [PROVED] What can actually be bounded from the given specification

For the §3 version with all affine jets and pressure left to finite correction, the range of \(Q\) lies in \(X_0\) of codimension 11 in the skeleton domain (ten affine coordinates and pressure). The restricted operator \(T|_{X_0}\) has index \(-11\), by composition with the inclusion. Its image is closed with codimension at least 11. Thus \(K^*=I-Q^*T^*\) is identity on the annihilator of this image. In particular
\[
 \|K\|\ge1,\qquad s_{11}(K)\ge1,\qquad
 r_{\min}(.25)\ge11 .
\]
If using the core's alternative five-jet nonlinear slice, recompute the codimension in those coordinates. The 11 above are a **lower** bound in the unsliced formulation. The five possible flux power columns together with six scalar rows need not span the obstructing subspace.

Keep all input and output masks and the projected skeleton trace recovery fixed. Replacing only the bulk depth jet changes the bulk parametrix by a zero-trace map \(Z\). The changes \(CZ,DZ\) in the two errors cancel in \(-r_A+CD^{-1}r_I\). In particular a planar collar and the matched conormal collar with identical skeleton \(Q\) have **exactly the same** \(\|K\|,M_1,B_R\) and rank for identical subtractions. A large constant from separately estimating \(r_I\) can be an artifact of this splitting. If \(I-TQ\) is compact, any splitting \(E_s+K'\) with compact \(K'\) has compact \(E_s\). Counting a noncompact principal error after elimination for that same \(Q\) would lose the cancellation.

As a precise small-\(E_s\) comparison, take \(Q'=.85Q\). Then \(E_s=.15I,\ K'=.85K\), and all three compact norms scale by .85 with the same linear extraction. To approximate the **whole** defect to .25 it suffices to approximate \(K\) to \(.10/.85\). To approximate its compact part alone to .25 the tolerance on \(K\) is \(.25/.85\). The altered tolerances explain why smaller reported compact norms by themselves do not establish a cheaper regularizer.

### [OBSTRUCTED] No finite universal upper budget, even for fixed geometry

P2-B §3 fixes neither an input partition, a cap radius, the strip shifts and masks, the endpoint lifts nor the cutoff functions normalizing the five power columns. These choices matter in operator norm. There is an obstruction considerably stronger than the abstract freedom to add an arbitrary compact term.

Use a regular strip on the mirror e24. Let its input mask be one on a smaller open subarc and let its larger output mask have a transition on an interval \(J\) separated from the input support. Keep the input unchanged. In the separated transition \(J\) replace a part of the output mask by
\[
 \psi_N=\psi+\epsilon\chi_J\cos(Ns),
\]
where \(\psi\) is strictly between 0 and 1 on the support of \(\chi_J\), and \(\epsilon>0\) is small enough to preserve the range. Use the same output mask for all incident variables. It remains one near the input support. There is no change to principal terms. In the projected trace coordinate the difference for a fixed input supported where the original mask is one equals \(\epsilon\chi_J\cos(Ns)H(s)\), where \(H=(m^2-\partial_s^2)^{-1/2}g\) on that strip. This is smooth on \(J\). For any prescribed finite \(n\), choose \(n\) smooth inputs with the restricted \(H\)'s linearly independent there. Indeed the kernel is a constant times \(K_0(m|s-t|)\), as follows by the Gaussian integral for the inverse square root. It is analytic off the diagonal with a logarithmic singularity on it. Translates at distinct source points are independent on the separated interval by analytic continuation along the line up to the closest source, then induction. Smooth narrow sources preserve an invertible evaluation minor.

On this fixed \(n\)-dimensional input space the domain norm of the change in \(Q\) grows at least as a positive constant times \(N^{5/2}\), uniformly on its unit sphere, by Fourier translation and equivalence of the regular arc norms. After division by \(N^{5/2}\) these outputs tend weakly to zero. The global Fredholm estimate \(\|Tz\|\ge c_T\,\mathrm{dist}(z,\ker T)\) for some \(c_T>0\) therefore retains this growth uniformly (finite-dimensional kernel). Subtract the fixed defect by the reverse triangle inequality. Arbitrarily many singular values can exceed .25. This proof uses only the allowed matching and nesting, with no uniform bound on derivatives of the unspecified cutoffs. It would not apply to a fixed, explicitly quantitatively constrained mask family.

For the derivative and tail data there is further ambiguity even **at fixed \(Q\)** if a leading power coefficient is nonzero. Changing the continuation of a power column by a smooth clamped bump away from its tip changes the remainder by the bump times that coefficient functional, with no change to the leading asymptotic or to \(K\). More generally the matched principal requirements alone allow a smoothing finite-rank change to \(Q\). Choose an output in the range of \(T|_{X_0}\) with zero scalar rows and \(J_K\)-image smooth supported in an arbitrary logit tail. Such vectors exist in infinite dimension by finite codimension. The inverse Bessel transform gives smooth data with exponential decay of every rate less than one in logit coordinates by contour shifting. In particular the five leading powers are zero. Lift by \(T|_{X_0}\) on this finite span and add an arbitrary multiple times a smooth input functional to \(Q\), using the homogeneous interior response. This preserves the principal errors and makes both \(M_1\) and \(B_R\) arbitrarily large after the eleven subtractions. This last argument concerns the wider class modulo smoothing corrections.

**[OPEN] Actual upper budgets.** There is no selected numerical operator to which a unique four-tuple belongs. I have not performed a validated global solve for a newly chosen set of masks. Even after such a choice, the base estimate of §4 does not bound the higher-order map or the shifted Mellin remainder. A complete upper test needs the clamped trace \(Q\) and its masks in common arclength, the full \(T\) including the material lift and scalar rows, the five extraction functionals with cutoffs, and upper norm estimates on the complement of any tested trial space. Sampling a matrix alone can give lower tests, not these upper bounds.

**[CONDITIONAL sizing only]** For \(\epsilon=.20\), \(B_R\le.15\), the P2-B projection formula with its archived design lengths gives the following ranks including eleven columns. The code calls its rational-panel, interval-ceiling routine.

| \(R\) | \(M_1=1\) | 5 | 10 | 20 |
|---:|---:|---:|---:|---:|
| .015 | 72 | 217 | 410 | 788 |
| .002 | 110 | 340 | 653 | 1258 |
| .001 | 124 | 382 | 737 | 1419 |

## 8. Newton decision

**[PROVED]** With \(a_*=\|\mathcal A\|\), right defect \(q_*<1\), use \(M_T\le a_* /(1-q_*)\) and \(M_{\mathcal L}\le d_0+\sqrt{1+b^2}\sqrt{1+c^2}M_T\). For \(L_{\mathcal L}=10^3\) the strict coupled inverse ceiling at \(1.06\,10^{-11}\) is 6868.03. At \(10^4\) it is 2171.86. The corresponding numbers in a fully consistent P1 calculation at \(5.16\,10^{-13}\) would be 31128.64 and 9843.74. Scaling the residual without also transforming inverse and Lipschitz bounds would manufacture a gain.

**[CONDITIONAL]** Use the candidate full-face \(d_0=26,\ c=42.2\), the P2-B trial \(a_*=20,\ L_{\mathcal L}=10^3\), and reserve .25 for capture and .15 for preimages. With exact matching \(q_*=.40\) gives \(M_T=33.34\) rounded up. For the reduced test assume a validated interior correction and uniform ball bounds, then use \(\eta_T\le9.034\,10^{-12}+42.2(5.549\,10^{-12})=2.432018\,10^{-10}\) up to rounding, from integrating the flux response along a path removing the interior residual. The tiny volume row must also be included, e.g. by taking the hypotenuse of the first term with \(2.69\,10^{-17}\). Use \(L_T\le\sqrt{1+c^2}(1+b^2)L_{\mathcal L}\) with \(b\) uniform for this use. A center-adapted zero \(b\) alone does not give that uniform bound.

| trial \(b\) | \(q_*\) | \(M_{\mathcal L}\) | coupled product | reduced product | ceiling on coupled \(L_{\mathcal L}\) |
|---:|---:|---:|---:|---:|---:|
| 0 | .40 | 1433.1 | .04354 | .02282 | 22968 |
| 2 | .40 | 3172.3 | .21335 | .11407 | 4687 |
| 5 | .40 | 7200.7 | 1.09921 | .59315 | 909 |
| 2 | .55 | 4221.1 | .37773 | .20279 | 2647 |
| 2 | .85 | 12611.2 | 3.37167 | 1.82507 | 296 |

The last two rows hold \(a_*\) fixed to isolate defect sensitivity. They are not measurements of a second implementation. Multiplying the trial Lipschitz bound by ten multiplies both products by ten. In particular at \(b=2\) the .40 scenario has a factor about 4.69 in the coupled test at \(10^3\) and fails at \(10^4\).

**[OBSTRUCTED]** The supplied residual is a measured physical Slobodeckij quantity with the center's own parity and angular conventions. It has not been enclosed in the complete \(J_K\) norm, and the code's double quadrature uses a diagonal surrogate missing the derivative of the clipped square-root weight. The products are planning tests only. No verified \(a_*,q_*,L_{\mathcal L}\), finite preimage Gram, radius of validity, or same-norm reduced residual has been supplied. Index zero permits a kernel. These facts prevent a quantitative certification and also prevent inferring that a smaller residual is necessary. The first numerical priority is to validate the geometry guards and fix and test the skeleton inverse, including its scalar columns, before committing to a rank or optimizing the nonlinear center.
