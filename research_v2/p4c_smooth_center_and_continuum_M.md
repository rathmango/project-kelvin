# P4-C · A single implicit weld and material costs for the coupled inverse

[Center](exact_smooth_center.py) · [checks](verify_p4c_continuum_bounds.py) · [P4-B](p4b_nonlinear_lipschitz_and_guards.md) · [P3-A](p3a_sharp_tier1_and_K_budget.md) · [P2-B](p2b_tier2_1d_schur_analysis.md) · [core](core_lemma_h52_dtn_audit.md)

## Decision

* **[PROVED]** In real arithmetic on the specified branches the new weld has one height, exact incidence, matching through four at all nonvertex interfaces and unchanged first jets at the tips. The archived locked-ray disk estimates imply the required smaller welded disks. The tips themselves have fractional powers. A holomorphic Taylor series **at zero** or a \(C^4\) closed pentagon would be a different demand.
* **[MEASURED]** Maximum incidence below \(1.26\,10^{-55}\), all guard comparisons passed, direction norm \(6.86718\,10^{-14}\), combined about \(5.57\,10^{-12}\). **[OPEN]** A global interval proof of the branches, guards, residual and volume is still needed.
* **[PROVED]** Literally using \(J_K\) on value traces gives **infinite** lift cost. **[CONDITIONAL]** On the compatible complete-logit value space specified below, the explicit extension has \(K_{\mathcal E}<634,\ \|D_{\rm mat}\mathcal E\|<8603\) in the unrescaled P4-B material norm. At \(q_*=.4\) a **material** numerator \(a_*=100\) suffices, giving \(M_{\mathcal L}<7062\). The general extension estimate alone misses this target badly.
* **[OPEN]** There is no certified practical rank or actual coupled inverse bound here. Section 4 gives a fixed trace regularizer, a transfer test for the missing operator estimates and a quantitative weighted flux bound. It exposes the extra derivative constants and the size of the remaining gap. P4-B reported *sampled* geometry and conditional inequalities.

Run from the worktree root. No argument runs only the scalar and mask checks. The two larger checks can also be run separately.

~~~sh
/Users/mingyu/project-kelvin/.venv/bin/python -B research_v2/verify_p4c_continuum_bounds.py --incidence --geometry
/Users/mingyu/project-kelvin/.venv/bin/python -B research_v2/verify_p4c_continuum_bounds.py --measure --rate 48 --order 32
~~~

## 1. Exact object and numerical realization

### 1.1 Height

**[PROVED construction]** Take the exact locked S20v2 surrogate. Interpret the four-limb data as sums of dyadics, using the exact low algebraic modes of [the certifier](../experiments/scripts/s20v2_gate20a2a_certify_surrogate.py) (routine `build_exact_ltps_iv`), the rotated site images and the RECT48 basis. Use the D16 ring expression on each positive half with common log knots. Specifically take the binary parameters \(\xi_0,\Delta\xi,\delta\) supplied by the ring specification as reals and form all endpoints by exact addition. Use one coordinate \((\log r-a)/(b-a)\) per overlap \([a,b]\), including the outer one for both the other corners and the bulk. Use the saturated polynomial \(S(t)=t^5(126-420t+540t^2-315t^3+70t^4)\). The core is the own corner, the inner ramp adds the first ring, an intermediate overlap blends consecutive rings, and the outer ramp blends the last correction into bulk plus the other corners. \(S'=630t^4(1-t)^4\). This specifies exact matching through four even if adjacent expansions disagree. Use the parity basis at the symmetry corner and bulk and the paired images elsewhere. Extend evenly for F1 and oddly for F2. Neither a floating radius test nor separately rounded ramp ends define this object.

Let \(P_i,H_i\) denote planar and height projection in frame \(i\), \(C(x,y,z)=(z,x,y)\). Use the mirror roots, axis and oriented chord-gauged two-F1 intersection \(X\) of [the prototype](proto_conforming_center.py). In particular \(H_1X=h_1(P_1X)\) and the same equation holds for \(CX\), where \(h_i\) denotes the base. Set
\[
 g=h_2(P_2X)-H_2X,\qquad G=X+gN_{20}/3.
\]
For \((i,Z)=(1,CG),(1,G),(2,G)\) let \(v_e(u)\) be the other coordinate of \(P_iZ\) at prescribed first coordinate \(u\), and
\[
 \phi_e(u)=H_i Z-h_i(u,v_e(u)).
\]
The three open intervals are \((u_{10},u_{11}),(u_{11},u_{12}),(0,u_{21})\) with the endpoint projections of P4-B. In the third case \(\phi_e=-2g/3\). In the first two it is essential to use the shifted foot.

Write \(P(t)=\int_0^{[t]_0^1}2772z^5(1-z)^5\,dz\). Introduce the endpoint factor
\[
 B(x,y)=1-[1-P(10^5|x|-1)]P(((y/x)^2-16)/48),\quad x\ne0.
\]
At each end \((a,b)\) multiply the profile by \(B(u-a,|v|-b)\). Extend the **product** by zero outside the open interval. Denote it by \(\Phi_e\). For the axial term below the entire product is defined as zero at and past \(|v|=v_{22}\). Then
\[
 \begin{split}
 h_1^*&=h_1+\Phi_{1a}+\Phi_{1b},\\
 h_2^*&=h_2-(1-(u/.08)^4)_+^6\,{\bf1}_{|v|<v_{22}}
 B(|v|-v_{22},u)h_2(0,v)\\
 &\qquad+\operatorname{sgn}(v)P((|v|-.05)/.09)\Phi_2 .
 \end{split}
\]
The new factors narrow the support away from each vertex and leave a whole relative strip about the edge unchanged. No positive distance deletes any portion of the weld on the edge. The \(10^{-49}s^{2.9}\) upper term alone does not justify extending a bare \(\phi\) as \(C^4\) across an interior line. At any point of the end line other than a vertex the new product is zero in a neighborhood. At \(b=0\) the ratio uses \(v^2\), and for \(b>0\) the factor is locally constant around \(v=0\). This also protects the axis without relying on exact vanishing of a truncated series there. In the axial multiplier's third derivative the coefficient of \(t^5(1-t^4)^4\) is **4320**, obtained as \(1440+2880\). The prototype's 3168 would not differentiate its height.

**[CONDITIONAL global hypotheses]** Require simple continued roots on the prescribed branches, nonsingular projected inverses, the parity charts without poles, mirror feet \(u\ge u_{12},u\ge u_{21}\) respectively and the .06 chord deviation. The projected e48 chords have absolute \(u\) direction cosine above .53 on 1a and .92 on 1b and F2, and F2 increases in \(v\) from \(v_{22}>.159\). The tangent condition keeps \(|dv/du|<4\) and this monotonicity. Thus all end factors are one on e48, the axial term is absent there, and the vertical mask is constant. The e48 identity is now substitution. The other supports miss both mirror interiors. At \(u=0\) the axis term cancels exactly. At nonvertex knots the implicit function theorem on the joined \(C^4\) graphs gives the same four derivatives from both sides. The limits at vertices follow below. These arguments also apply to the reflected images. Full-interval branch validation is **[OPEN]**.

### 1.2 Locked tips and the arclength disk

**[PROVED implication from the locked-ray certificate]** Use [S20v2](../experiments/results/S20v2_gate20a2a_surrogate_certificate.json), `corner_cap_proof_mpiv/ray_enclosure_cert` and the certifier's true-curve contraction and chart conversion. The parameter and original arclength radii are .74 and .72. The input incidence is for the two-F1 intersection, with the F2 chart factor already charged. The angle bound includes the original F2 foot offset. In particular it is unnecessary to identify the truncated formal curve with the intersection.

Fix \(0<s\le10^{-15}\) and put \(E=s^{3.5}+10^{-48}s^{1.9}\). On \(|w-s|\le .5s\) in original arclength one has \(|g|\le .4sE\), and the signed angle vector has norm \(\le 3E\) (allowing rotation). Indeed the coefficients are bounded by .023, .22, and \(10^{-49}\) in the two subchannels. On the .25 disk, \(|g'|\le1.6E\) by Cauchy. The same bounds hold at every smaller positive center.

Here are details controlling the additional composition.

1. In the tangent-plane series coordinates, \(.49s<|z|<2s\) on the .5 disk by the archived arclength distortion and inverse disk estimate. The checked gradient and Hessian majorants are \(.31|z|^{.64},.28|z|^{-.36}\) there. The true-curve neighborhood has relative spare room \(>9\,10^{-13}\). The contraction derivative bound \((4/\sqrt3)G/(1-(4/\sqrt3)G)\) with \(G=.31(2s)^{.64}\) puts the original unit tangent within \(10^{-8}\) of its limiting ray. The code forms both rotated e48 rays directly from the two dyadic angles and checks the limiting normals by cross products. All three longitudinal components have absolute value \(>.51\). The e12 outgoing \(u\) component at 24k is \(\sin(\omega_{24})/\sqrt5> .04\), and e24 moves to increasing \(u\) at that end. Thus the plateau formulas are the correct one-sided analytic germs. No continuation of a saturated mask across its transition is used.
2. To evaluate F1 at the shifted foot, project \(G+\ell N_{10}\) (rotated as appropriate) to the tangent-plane graph. Its scalar height equation has linear coefficient of absolute value \(>.98\) by the locked slopes and nonlinear derivative \(<10^{-9}\). At \(\ell=0\) its error is at most \((1+10^{-9})|g|/3\). Iteration on \(|\ell|\le |g|\) stays inside the certified neighborhood, since even \(4|g|/|z|<10^{-49}\). Equivalently use a uniform majorant ball at a zero of \(g\). This proves holomorphic composition there. The transverse gradient changes by at most \(E\), by the Hessian bound and the graph conversion \(p=-N_{\parallel}/N_\perp\) with denominator \(>.97\). F2 keeps its original foot.
3. Along \(G\), \(p_v\) is the new-foot base derivative and \(p_u=(G'_H-p_vG'_v)/G'_u\). The welded tangent differs by at most \(.54E\), the denominator exceeds .50 and the base slopes are below .18 at these radii. Subtracting the original identity gives a gradient difference below \(6E\). Normalization on these complex neighborhoods (bilinear dot product, positive real branch) costs less than 3, so \(30E\) per unit normal suffices. This also gives the powers of the height discrepancy and its derivatives, by Cauchy on smaller disks and inversion of \(u\). Hence through scaled order five the correction near a vertex is \(O(r^{4.5}+10^{-48}r^{2.9})\) on its conical support. The same reasoning applies to the e8 trace using its own incidence bound. All first jets are unchanged.
4. The three signed welded normals are unit and perpendicular to the same tangent. For the sum \(S_N\), \(2N_i\cdot N_j+1=S_N\cdot(S_N-2N_k)\). Thus every dot error from \(-1/2\) is at most \(2|S_N|\) in the small disk. The signed inverse-cosine germs have derivative below 2, and the sign is fixed by the limiting orientation. The two mean-free rotation coordinates cost at most \(20|S_N|\) together. The unchanged mirrors use their own inverse-cosine germ. In particular \(20(3+90)<10^4\).
5. Welded arclength satisfies \(\tilde s'(w)=\sqrt{G'(w)\cdot G'(w)}\), with \(|\tilde s'-1|<10^{-40}\) on the .25 disk. Integration from zero on the real axis and then along a segment gives error at most \(1.25\,10^{-40}s\). Rouché on the .25 circle gives a unique simple inverse over \(|\zeta-s|\le .1s\). This proves the requested \(10^4E\) bound there. The P4-B smooth log-tail truncation estimate therefore applies to this exact local model.

At every tip the ray dot products equal \(-1/3\). Their transverse normalized dot product is \((-1/3-1/9)/(1-1/9)=-1/2\). Hence **all seven raw errors equal zero**, as do the five projections. This concerns the locked mathematical coefficients. The QD implementation is an approximation, especially after cancellation at the ends.

### 1.3 Diagnostics

**[MEASURED]** The array implementation uses the prototype's three-equation differentiated root kernel directly. Only Newton starting points are interpolated. Bulk outputs round the correction after the QD calculation. The separate `height_mp` path inverts from endpoint chords by MP Newton with a \(10^{-52}\) residual test. At 49 parameters per branch including \(10^{-15}\), both sides of .00005 and the reflected distances at the other end, maximum height or plane errors were

| e12 | e24 | e8 | e48 b | e48 a | e48 F2 |
|---:|---:|---:|---:|---:|---:|
|8.52e-64|4.99e-64|0|2.76e-57|1.33e-63|1.26e-55|

The original e48 gap at \(t=.0001,.00005,.00001\) was \(-1.9562\,10^{-36},-8.3664\,10^{-39},-2.6460\,10^{-44}\). At \(10^{-15}\) the QD noise floor dominates. These values do not by themselves establish an asymptotic exponent.

The separate geometry check used 641 logits on \([-20,20]\), retaining \(|x|\le19\), and 1262 fan/cap points per face. P4-B's full audit assertions passed. Selected extrema follow.

| quantity | F1 | F2 |
|---|---:|---:|
| area, support | .437273, .327830 | .304525, .250171 |
| minimum angular frequency | 1.59937 | 1.63874 |
| slope | .1074764 | .1715724 |
| \(b_0,b_s\) | .005249, .021169 | .010539, .044889 |
| \(A_1,b_1\) | .007463, .004335 | .018072, .006546 |
| scaled Hessian, third | .138352, .090309 | .217404, .098624 |
| scaled absolute curvature, derivative | .105187, .050614 | .071406, .030435 |

The separate residual run used 2113 logits to 42, the P4-B tangent identity, arclength reconstruction and full-line FFT diagnostic, and direct order-32 QD fan integration. The two bulk norms were \(1.44101\,10^{-12},5.37843\,10^{-12}\), the direction angle norm \(6.86717791\,10^{-14}\), and the combined value \(5.56855\,10^{-12}\) with the **archived** volume proxy \(2.686854\,10^{-17}\). An initial order-40 comparison before correcting the axial third derivative and narrowing the axial support gave \(5.57827\,10^{-12}\). There is no resolved improvement over P4-B. Geometry was rerun separately after fixing a diagnostic local-name collision. **[CONDITIONAL]** The unchanged scalar ceilings are \(26,42.2\) and \(23.4,37.1\) and \(L_{\mathcal L}<1629\). Sampling, spline quadrature of the boundary and finite FFT windows remain uncertified.

## 2. A quantitative lift in the material norm

### 2.1 Domain and formula

**[PROVED obstruction]** \(J_K=(1-\partial_x^2)^{3/4}\rho^{-1/2}\) is the *angle* isometry. On an interior edge interval the order-three material norm controls an ordinary \(H^{5/2}\) value trace by flattening and the trace theorem. A smooth transverse bump times \(n^{-3/2}\cos(ns)\) has bounded \(J_K\) norm and \(H^{5/2}\) norm growing like \(n\). Copy by symmetry and keep every jet zero. No bounded lift exists on that literal domain. No finite polynomial in depth with unsmoothed trace jets fixes this loss.

**[PROVED definition]** The following is one fully specified compatible normalization. It uses no Dirichlet solve. Work in the physical spatial trace gauge of the core, with ten independent compatible tip parameters. Count the induced jets \((a_i,B_i)\) on **every face copy in the two pentagons**, where \(B_i\) is the unique linear map taking both limiting planar velocities to the spatial trace derivatives. Thus the finite metric is the pullback of the P4-B jet sum. Arbitrarily renormalized independent parameters would need the finite conversion Gram. Put
\[
 R=.14,\quad \varphi(z)=(1-z)_+^3(1+3z),\qquad
 J(y)=\sum_i\varphi(|y-y_i|/R)[a_i+B_i(y-y_i)].
\]
For a side \(Y(s)\) in a pentagon let \(w(s)\) denote the prescribed spatial trace in that copy. Set \(x=\log(s/(L-s)),\ \rho=s(1-s/L),\ \Lambda=\langle D_x\rangle,\ h=\rho_s\). Use
\[
 f=\rho^{-3/2}(w-J(Y)),\qquad
 \|w\|_{\rm val}^2=\sum_i(|a_i|^2+|B_i|_F^2)+\sum_{\rm sides}\|\Lambda^{5/2}f\|_2^2.
\]
In terms of the requested logit isometry this last norm is \(\|\Lambda J_K[(w-J(Y))/\rho]\|_2\). The sums count incidences. The subspace shares \(w\), not the separately subtracted remainders. This is the core's order-\(5/2\) value condition since \(Y\) differs from its limiting line by \(O_c(s^{1.64})\), with excess over \(3/2\). No pressure is included in this extension. Append pressure isometrically when needed.

In chord coordinates let \(n_c\) be the fixed inward chord normal. On the collar \(F(x,t)=Y(s(x))+t\rho n_c,\ 0<t<.8\), put
\[
 b=\langle DX_0 n_c,DX_0Y_s\rangle,\quad
 g=b(\partial_x+3h/2)f,\quad
 P(z)=1-\tfrac{10}3 z^2+5z^4-\tfrac83 z^5,
\]
\[
 (\mathcal E w)(F)=J(F)+
 \rho^{3/2}P(t/.8)e^{-t\Lambda}\{(1+t\Lambda)f+t g\}.
\]
Add only \(J\) outside. This is a closed Fourier integral with elementary symbol. \(P(0)=1,P'(0)=0\) and the first three jets of orders \(0,1,2\) vanish at 1. At \(t=0\) the remainder has derivative along \(n_c\) equal to \(b\partial_s(w-J)\). The projected unit surface conormal is proportional to \(n_c-bY_s\), so the remainder has zero matched conormal derivative. This particular lift alone is not a harmonic regularizer.

**[CONDITIONAL geometry]** Assume the P4-B hypotheses on the full pentagons. The collars are graphs over the chord. Their length in depth is at most \(.8(.148)\), so separated sides cannot meet by the .29 and .019 chord tests. From either vertex the angular spread is at most \(.06+\arctan(.8(1.06)/\cos(.06))<.89\). For this bound resolve the foot in chord coordinates, then add the normal vector. The angle change is bounded by depth divided by the parallel component in the arctangent bound for the absolute angle, using \(\arctan(a+b)\le\arctan a+\arctan b\). Thus adjacent collars are disjoint, and lie inside by continuity. The Jacobian is \(a\rho^2,\ a\in[.98\cos(.06),1]\). Throughout,
\[
 .94\le d/\rho\le 2.06 .
\]
Indeed the parallel component bounds distances to endpoints below, and nonincident vertices stay outside the cap (use chord separation .29 less .019 and .1184). For \(s_*=\min(s,L-s)\le R\), \(s_*/\rho\le1/(1-R/.31)<1.83\), and the squared distance ratio to that endpoint is at most \(1.83^2+.8^2+2(.06)(.8)1.83\). Otherwise use \(R/\rho\le1.83\). The straight axis satisfies the same bounds directly.

### 2.2 Reproducible 180-bit majorization

**[PROVED under §2.1 hypotheses]** Here are the details behind `lift` and `profiles`. They bound a particular extension, without a claim of optimality.

* Express derivatives first in planar arclength with weights \(d_e^j\). Let \(p=.175,\ H=.23R^{.64},\ J_3=.11R^{.64},\ k=.028,\ k'=.016\). For \(q=\nabla h_f^*\cdot\tau\), bounds for the first two derivatives are \(q_1=H+pk,\ q_2=J_3+3Hk+p(k'+k^2)\), by differentiating the tangent. For \(m=(1+q^2)^{-1/2}\) take \(m_1=pq_1,\ m_2=q_1^2+pq_2\). \(Y_s=m\tau\) gives \(y_2=\sup\rho|Y_{ss}|\le1.06(m_1+k)\), \(y_3=\sup\rho^2|Y_{sss}|\le1.06^2[m_1(m_1+k)+m_2+2m_1k+k'+k^2]\). For \(b=m(n_c\cdot\tau+(\nabla h_f^*\cdot n_c)q)\), the parenthesis costs \(.06+p^2/2,\ k+Hp+p q_1,\ k'+k^2+(J_3+kH)p+2Hq_1+pq_2\). Product differentiation and \(\partial_x=\rho m\partial_{\rm planar}\) give \((.08,.08,.18)\) for \(b,b_x,b_{xx}\). A multiplier with derivative suprema \(b_j\) has \(H^1,H^2\) costs at most \(b_0+b_1,b_0+2b_1+b_2\) by the binomial derivative norms. Interpolate at \(3/2\) and use \((1,.5,.5)\) for \(h\). Hence \(\|g\|_{3/2}\le\sqrt{.16\cdot.42}(1+1.5\sqrt{1.5\cdot2.5})\|f\|_{5/2}<1.013\|f\|_{5/2}\).
* In frequency \(\lambda=\sqrt{1+\xi^2}\), set \(z=\lambda t,\ \delta=1/(.8\lambda)\). For \(B(z)=1+z,z\) compute
\[
 N_{j,p}(B)=\sup_{0<\delta\le1.25}
 \|(.8\delta z)^p e^{-z}(\partial_z-1)^j[P(\delta z)B(z)]\|_{L^2(0,1/\delta)} .
\]
For each box \([a,b]\) in \(\delta\), enlarge the interval to \([0,1/a]\), bound the prefactor using \(b\) and take the maximum norm of the degree-five Bernstein control polynomials over that box by convexity. Use successive endpoints \(1.25(.875)^k\) through \(k=33\) and finish at zero. The moments are \(I_0=(1-e^{-2T})/2,\ I_n=(nI_{n-1}-T^n e^{-2T})/2\) including \(T=\infty\). This accounts for the whole frequency half-line. Plancherel contributes \(\lambda^{j-1/2}\), with another \(\lambda^{-1}\) on \(g\). Thus for \(i+j\le3\) the norm in \(dx\,dt\) of \(t^p\rho^{-3/2}\partial_x^i\partial_t^j(\mathcal E-J)\) costs at most
\[
 \sum_{k=0}^i {i\choose k}c_k
 [N_{j,p}(1+z)+B_* N_{j,p}(z)],\quad c=(1,1.5,3,7.5),
\]
where \(B_*\) is the unrounded multiplier above. The \(c_k\) bound the relative derivatives of \(\rho^{3/2}\).
* For the Cartesian change, write \(x=x(s(\eta)),\ t=(z_{\rm plane}-Z(\eta))/\rho\), where \(\eta\) is chord coordinate and \(Z\) the foot height in that plane. With \(A=1/(.98\cos(.06))\), the normalized inverse derivatives of \(s\) cost \(A,s_2=y_2A^3,s_3=y_3A^4+3y_2^2A^5\), multiplying order \(j\) by \(\rho^{j-1}\). The corresponding \(Z\) costs are \(\tan(.06),y_2 A^2+.06s_2,y_3A^3+3y_2 A s_2+.06s_3\). The derivatives of \(1/\rho=1/s+1/(L-s)\) in \(s\) cost \(j!\rho^{-j-1}\). The routine `invjet` keeps the constant and \(t\) coefficients separately for each \(\rho^j\partial^j(x,t)\). Sum over set partitions of the derivative indices and the two inverse coordinates for every block. With tensor multiplicities this gives \((1.625,5.226,30.359,325.148)\) as upward bounds in \(dx\,dt\) for \(\rho^{j-3/2}D^j(\mathcal E-J)\). Integrating with the Jacobian leaves factors \((d/\rho)^{2j-5}\) in squares. The resulting cost is below **468**. Density gives the same extension on all traces, with zero remainder jets.
* For \(p_0=\varphi-1\) inside the cap, integrate the squares of \(p_0,p_0', (p_0'',p_0'/z), (p_0''',\sqrt3(p_0'/z)')\) against \(2R^{-3}z^{2j-4}dz\), respectively. These are the radial tensor formulas using opening \(\le2\). Write \(a_j\) for the square roots. The linear part costs at most \(R(a_j+j a_{j-1})\) in row \(j\) by the product rule and \(r\le R\). Include both jet coefficients, then take the Hilbert sum of the two column bounds. The resulting affine bound is below **428**.

Using unrounded bounds gives \(K_{\mathcal E}\le633.662<634\). In the exact P4-B integrands this is the cost of the explicit representative. P4-B also specifies a minimum-norm planar gauge. Projecting its planar part orthogonally off the zero-trace space only decreases this bound. The elementary representative need not equal that minimizer. If the minimum gauge is imposed, use the projection **before** evaluating interior residuals and the Schur operator. A cost estimate is available without computing the projection. An explicit elementary implementation of the minimizer is **[OPEN]**. A fixed explicit gauge instead uses the same material integrands and P4-B differential estimates on its own subspace, and requires consistent preimages there.

For the actual material interior derivative \(D_{\rm mat}\), not just its vertical restriction \(D\), use P4-B §4.3 at radius zero. Put \(H_0=\sqrt{.23^2+.11^2}J_{1.72},\ E=.23^2J_{.44}\) with \(J_t^2=.45R^{-t}+10R^{2-t}/(2-t)\). For a unit direction, \(\|DV\|_\infty\le2\) and the second and third derivative pair costs one. Differentiating \(A:D^2V+DA[DV]:D^2X_0\) once gives
\[
 \|D_{\rm mat}\|\le\sqrt2+2(3.415)H+
 2[3.415H_0+12.829E]<13.577 .
\]
The middle term counts both mixed Hessians. Therefore \(\|D_{\rm mat}\mathcal E\|<8603\) using the unrounded product. For a separate constant unit pressure on F1 add the column norm \(J_1\) in quadrature.

## 3. Coupling without charging solved columns twice

**[PROVED]** Write \(D^{-1}\) for the zero-boundary vertical solution embedded in the material space, \(C\) for its angle and volume rows, \(c=\|CD^{-1}\|\), \(d_0=\|D^{-1}\|\). For a fixed trace and pressure lift \(E\) let \(E_h=E-D^{-1}D_{\rm mat}E\) with the pressure forcing included. Write \(T\) for the full lower row on \(E_h\). If \(A\) is a skeleton trial inverse with \(\|I-TA\|\le q_*<1\), set \(a_*=\|E_h A\|\). Then
\[
 \mathcal L^{-1}(f,g)=D^{-1}f+
 E_h A(TA)^{-1}(g-CD^{-1}f),\qquad
 M_{\mathcal L}\le\sqrt{(d_0+c t)^2+t^2},\quad t=a_* /(1-q_*).
\]
Use the core index-zero hypothesis for injectivity. The estimate follows by optimizing over \(\|f\|^2+\|g\|^2=1\). It is sharp given only the scalar triangle bounds, as scalar aligned outputs attain it in the abstract norm inequality. Without a direct material test use \(a_*\le (K_E+d_0\|D_{\rm mat}E\|)\|A\|\), with the pressure convention above. This fallback can cost over \(224000\) before \(\|A\|\). If the vertical trace lift is the orthogonal minimizer, replace the sum in this fallback by the Euclidean pair norm. For the explicit extension an alternative is to keep the measured mixed Gram.

For \(A=Q+[Q_j]V\) let \(Z_j\) denote the **total** material column, including its trace lift and pressure, and put \(F_j=D_{\rm mat}Z_j,\ G_j=\mathcal L_A Z_j-U_j\). Then
\[
 E_h A=E Q-D^{-1}D_{\rm mat}E Q+([Z_j]-D^{-1}[F_j])V,
 \quad H=[G_j]-CD^{-1}[F_j].
\]
In particular exact homogeneous columns cost only \(\|G_Z^{1/2}V\|\) with \(G_Z=(\langle Z_i,Z_j\rangle_{\rm mat})\). Even for inexact columns use the sharper
\[
 a_*\le\|EQ+[Z_j]V\|+d_0\|D_{\rm mat}EQ+[F_j]V\|.
\]
This permits a separate direct estimate of the high-frequency residual. The low-rank plus high-frequency trial is a right parametrix until the final factor \((TA)^{-1}\) is included. For the sharp joint test set \(B=E_h A(TA)^{-1},\ R_f=D^{-1}-BCD^{-1}\). The exact squared cost is \(\|R_fR_f^*+BB^*\|\). This is a way to use validated correlations instead of the scalar inequality.

**[CONDITIONAL examples]** For \(d_0=26,c=42.2,q_*=.40\) the upward bounds for material \(a_*=20,50,100,105,106\) are respectively \(1433.055,3543.647,7061.301,7413.066,7483.419\). The first four pass the rounded 7416 test. No actual \(a_*\) is supplied by this arithmetic.

## 4. A fixed compact test and its remaining constants

### 4.1 Specify the trace map before bounding it

**[CONDITIONAL]** Use P2-B §§1 and 3 and the core §3.1 signed frame. Require the scaled piecewise \(W^{5,\infty}\) hypotheses there, \(C^4\) matching and the transverse inverse. Here is one choice, independent of any discrete implementation. Ignore all six scalar inputs to \(Q\), return clamped zero jets and zero pressure. Fix \(a=2^{-12}\) in spatial arclength. At each end use the input multiplier \(p(s)=1-P_{11}(s/a-1)\) and output \(q(s)=1-P_{11}(s/a-2)\), where \(P_{11}\) is the saturated step of §1.1. On the remaining straight-line parameter patch use \(1-p(s)-p(L-s)\) and output \(P_{11}(2s/a-1)P_{11}(2(L-s)/a-1)\). Extend localized inputs by zero. Use the same scalar cutoffs on all copies, full e12, and symmetry projection.

* On each cap use the complete link at that vertex. Divide inputs by \(s^{1/2}\), transform in \(\log s\), invert the orthogonal compression of the direct sum of the signed sector matrices
\[
 \frac{z}{\sin(z\alpha)}
 \begin{pmatrix}\cos(z\alpha)&-1\\-1&\cos(z\alpha)\end{pmatrix},
 \quad z=3/2+i\xi,\quad \alpha=\arccos(-1/3),
\]
with the core value relations, reflections and axis condition. Restore \(s^{3/2}\). The uniform model inverse cost is below 4.807 by core (3). The interior profile with end values \(v_0,v_1\) is \((v_0\sin(z(\alpha-\theta))+v_1\sin(z\theta))/\sin(z\alpha)\).
* In the middle use \(\lambda_a^{-1}\) with \(\lambda_a=\sqrt{a^{-2}+\xi^2}\) in physical arclength, and \(e^{-y\lambda_a}\) in inward depth. The boundary input is in the orthogonal mean-free frame, with the corresponding scalar mirror convention.
* Multiply by the output masks and sum the projected traces \(v\). Recover the physical motion \(w=(P N_{\rm tr})^{-1}v\) in the plane perpendicular to the center tangent, with the scalar mirror restriction. Here \(P\) denotes signed mean removal and \(N_{\rm tr}\) the signed unit normal rows. Then \(N_{\rm tr}w=v+{\bf1}\ell(v)\) in signed triple coordinates. This **defines** \(Q\) without an arbitrary free compact correction. The same trace has to be used in every bulk representation.

For the error decomposition, realize these profiles in normal variables as in P2-B. Use tangent-isometry sectors at tips, correcting each side by its actual displacement from the ray and a linear-depth conormal difference, each with angular factor \(1-P_{11}(4y/s-1)\) in the side coordinates. On a regular patch use the surface arclength foot and projected inward conormal line. Cut off in sector radius by \(q\), and in strip depth by \(1-P_{11}(16y/a-1)\). For the common signed scalar use full-edge \((x,t)=(\operatorname{logit},y/\rho)\), \(e^{-t\Lambda}\) on \(\rho^{-3/2}\ell(v)\), restore the power, and cut by \(1-P_{11}(16t-1)\). Use identical profiles for all three signed copies. These auxiliary charts require clearance and invertibility. They can be narrowed with new depth masks if necessary without changing the defined trace map. For quantitative use the chosen masks need actual chart enclosures. Recover material fields by the fixed planar lifting and \(V_{\rm vert}=(f_{\rm normal}-N\cdot V_{\rm plane})/(N\cdot N_0)\), with consistent signed orientations. This is on the clamped space only. The primary variables remain the full physical velocities.

**[PROVED under these hypotheses]** On the boundary the two chart vectors are the unit tangent and unit conormal. \(G=I\) in physical side coordinates. The projected leading flux is exactly the input because \(qp=p\) patch by patch, and the common signed derivative cancels. Metric differences vanish at depth zero. At the limiting end the error of the sector first jet and \(\ell\) are \(O_c(r^{.64})\). Thus the surviving order-zero boundary and end symbol error \(E_s=0\) by P2-B §3. This statement refers to the noncompact part. It says nothing about the numerical size of \(I-TQ\).

### 4.2 Account for errors as operators

**[PROVED identities and conditional bounds]** Write \(r_I\) for the material interior row of the chosen realization and \(r_A\) for the lower rows minus the identity. Then
\[
 K=-r_A+CD^{-1}r_I .
\]
A zero-trace vertical change \(Z\) adds \(CZ\) to both cancelling terms. The following inventory is for the normal-variable realization. The sign of the common Jacobi equation may be reversed consistently.

1. For a cap or strip profile \(H\), output mask \(\psi\), let \(G\) be inverse metric, \(b=-G^{ij}\Gamma_{ij}\), \(V=|\mathrm{II}|^2\), \(P_0=\Delta-\mu^2\), where \(\mu=0,a^{-1}\) respectively. The full interior terms are
\[
 \psi\{(G-I):D^2H+b\cdot DH+(V+\mu^2)H\}
 +2G[D\psi,DH]+(G:D^2\psi+b\cdot D\psi)H.
\]
Include \(P_0H\) when the profile is not a homogeneous solution. In particular the common extension in log coordinates has the corresponding coordinate and mass defects. One can simply apply \(G:D^2+b\cdot D+V\) to that extension, subtracting the flat principal part at depth zero. At depth zero after scalar normalization by \(\rho^2\) its principal coefficient is the identity. The mass-one Poisson equation removes the constant second-order part. The remaining interior term for the **total** velocity is tangential transport \(\nabla_\Sigma H_{\rm center}\cdot V^\top\). This term would be lost by treating the center as exactly CMC.
2. The angle errors are projected conormal mask derivatives times values, the shape-operator term \(\mathrm{II}(V^\top,\eta)\) on each side from the normal derivative formula, and the frame/projection conversions. With the chosen flat-depth masks the normal derivatives of the output cutoffs vanish at depth zero. The shared tangent-frame spin disappears by projection. At the mirrors use the signed scalar rotation. At the axis there is no angle row. In planar flux coordinates the clamped row is \(P\operatorname{diag}(\pm\beta)\partial_n\), \(m=du_{\rm planar}/ds,\ \beta=(mW^2)^{-1}\). Its derivatives carry \(m_x,\beta_x,\beta_{xx}\) and \(n_x=\pm\rho m\kappa\tau\), hence \(\kappa'\) in the second derivative. For example \(Y=\beta z/\sqrt\rho\) gives \(Y'=\beta \sqrt\rho\,m z_u+(\beta_x/\beta-h/2)Y\), \(z=\partial_n u_{\rm field}\), \(u\) here planar arclength. Apply the same product rule to side reconstruction and curvature. These derivatives enter norm estimates. Charging them as extra principal angle errors would double count the coordinate conversion.
3. The endpoint part of \(K\) is the identity on five coordinates. The volume row is the input volume minus the swept response plus the corrected Dirichlet volume. Include pressure in preimages. Reserve three normalized first-power flux columns at 24k and two at 16i, none at 6d, as in P2-B §4. Fix the continuation by multiplying \(s^{\pi/\alpha-1}\) by \(p(s)\), with the limiting signed flux vectors from the two sector arms, and projecting. Both unsigned outward derivatives of that mode have the same sign. These five are possible leading outputs, not independent mandatory singular values of prescribed sizes. One may retain their span without computing amplitude functionals. To subtract actual amplitudes use the integral in P2-B §4 with total normalized \(F=\Delta u\), including variable-coefficient and source terms. A mere \(K^3_{3/2}\) Gram does not bound that extraction. Six scalar and at most five power directions give the eleven reserved dimensions.

Here are explicit continuum rules for pricing this inventory. They also specify which estimates cannot be filled by the 14+4 tests.

* On a scaled unit box define \(A_j(c)=\sup|D^jc|\) in the pointwise contraction norm, \(F_j=\|D^jF\|_2\). Each product \(cD^lF\) costs in derivative row \(i\)
\[
 \sum_{j=0}^i {i\choose j} A_j(c)F_{i+l-j}.
\]
For \(c=G-I\) in the undifferentiated coefficient slot replace \(A_0 F_{i+2}\) by \(\sup|c/y|\|yD^{i+2}F\|_2\) near the side. Sum the two sides on disjoint half strips and use ordinary interior estimates elsewhere. In particular use \(i=0,1\) for the base and \(i=2\) for the differentiated forcing below. For the last depth moment of a harmonic or positive-mass profile take \(v=D^3H\) and test with \((y\chi)^2v\). Integration by parts and Cauchy give \(\|y\chi Dv\|_2\le2\|D(y\chi)v\|_2\) with a larger chart cutoff \(\chi\). In a sector use the distance to the two sides, which is Lipschitz. This proves the required gain without estimating an unweighted fourth derivative up to the side. For \(P_{11}\) on a transition of width \(b\) take \(A_j\le b^{-j}\sum_{n=6}^{11}|p_n|n!/(n-j)!\) for \(j>0\), \(p=(462,-1980,3465,-3080,1386,-252)\), and \(A_0=1\). For angle terms in \(H^{3/2}\) use the multiplier test of §2.2, for \(H^{5/2}\) interpolate the order-two and order-three binomial costs. Differentiate \((P N_{\rm tr})^{-1}\) by \(D S^{-1}=-S^{-1}(DS)S^{-1}\). Sum local squares with Jacobians, powers of the scale and overlap multiplicities. For fractional edge norms apply cutoffs **before** the complete transform or use full-line integer bounds and interpolation.
* In a unit Cartesian cap the P3-A §6 bounds give explicit coefficient inputs \(A_0(G-I)\le2.60h_0,\ A_1(G)\le3.36h_1,\ A_0(b)\le1.95h_1,\ A_1(b)\le12.5h_1^2+1.95h_2\) for its normalized differential jets and \(h_0\le.1\). Evaluate strip coefficients by the same inverse metric formulas. Since the boundary metric is exact, \(A_0((G-I)/y)\le A_1(G)\) on normal segments. For \(V\), use \(D^j|\mathrm{II}|^2\) bounded by the binomial convolution of the \(\mathrm{II}\) jets, with \(\mathrm{II}=N\cdot D^2X\) and inverse metric factors for contraction. Apply the same rule to \(D H_{\rm center}\). At an end all perturbation terms gain at least \(r^{.64}\) in scaled variables before global elimination. For each weighted source row replace \(A_j\) by the corresponding derivative bounds of the product with the weight, or bound \(W,DW\) explicitly as below.
* For a matrix profile symbol \(B(\xi,t)\) from \(H^s\), each row with \(i,j\) tangential and depth derivatives has squared cost bounded by
\[
 \sup_{\xi\in\mathbb R}\langle\xi\rangle^{-2s}|\xi|^{2i}
 \lambda_{\max}\int (\partial_t^j B)^*\partial_t^j B\,dt .
\]
This applies also to the angular variable in the cap cylinder. Include the conjugation shifts \(3/2,\ 1/2\) when differentiating the restored powers. Use the moment rule of §2.2 for the exponential and hyperbolic identities for the sine quotients. It is an all-frequency supremum. For a separated kernel \(L\) in isometric variables an alternative is the squared Hilbert–Schmidt estimate \(\iint |L|_F^2\), and similarly with \(\partial_xL\) or \(1_{\rm tail}L\). Use it only on finite integrals. The order-zero differentiated defect need not be Hilbert–Schmidt.

These rules prove compactness through local gain and vanishing base tails followed by bounded \(CD^{-1}\). They do not supply a numerical higher-order estimate by bootstrapping a lower-order one.

### 4.3 Post-elimination bounds on the complete line

**[PROVED conditional test]** The following avoids a separate order-four Dirichlet inverse norm. Write \(u=D^{-1}f\) with \(f=r_I g\). Write \(A_0^*,A_1^*\) for operator bounds for the normalized direct edge errors in \(H^{3/2}\) and their \(x\)-derivative there, \(I_0=\|r_I\|\) in P3-A forcing units. Work on the clamped non-scalar rows first. Then
\[
 \|K_{\rm edge}\|\le A_0^*+42.2 I_0 .
\]
For the whole norm one may instead use \(\|r_A\|+42.2 I_0\) with all finite rows included in \(r_A\).

Extend \(X=\partial_x\) along each boundary by the planar vector \(\rho Y_s[1-P_{11}(4t-1)]\) in §2's chord collar. Orient consistently per side, or take the direct sum of disjoint collar fields with the signed output orientations. Then \(Xu\) has zero boundary and
\[
 D(Xu)=Xf+[D,X]u,\quad
 \partial_x(\beta\partial_n u/\sqrt\rho)
 =\beta\partial_n(Xu)/\sqrt\rho+
 (\beta_x/\beta-h/2-n\cdot\partial_n X)\,\beta\partial_n u/\sqrt\rho .
\]
Indeed \(\nabla u\) is normal there. For \(D\) up to sign \(A:D^2+b_A\cdot D\), coefficients of the commutator on \(D^2u,Du\) are
\[
 C_2=2\,{\rm sym}(A\,DX^{t})-XA,\qquad
 C_1=A:D^2X+DX\,b_A-Xb_A .
\]
Use \(c_{ij}=\sup d^{2-i+j}|D^jC_i|\). By the product rule the two forcing rows applied to the four material moments are bounded by the matrix
\[
 \begin{pmatrix}0&c_{10}&c_{20}&0\\
 0&c_{11}&c_{10}+c_{21}&c_{20}\end{pmatrix}.
\]
Let its norm be \(C_X\), let \(I_X=\|Xr_I\|\) in the same forcing norm, and let \(P_X\) be the §2.2 multiplier cost of the parenthesized trace coefficient. Projection is applied after differentiating the separate signed rows. P3-A's trace estimate works before the contraction. Thus
\[
 M_1\le A_1^*+42.2[I_X+(26 C_X+P_X) I_0].
\]
The identity extends by localized tangential differentiation and density, using the stated higher scaled regularity. It applies before power subtraction. If subtracting a known power matrix \(U_pV_p\), either include it in the direct term or add \(\|\partial_x J_K U_p\|\|V_p\|\). Merely omitting the power amplitudes from a bound can underestimate it.

**[PROVED quantitative weight transfer under P3-A]** Put \(\sigma=.0005,\ W=\prod_{i=1}^5|y-y_i|^{-\sigma}\) on each planar face. For \(\log W\) the first three scaled Frobenius derivatives cost \(j=5\sigma,\ k=5\sqrt2\sigma,\ l=20\sigma\). Conjugation \(WDW^{-1}-D\) has first-order and value coefficients with respective scaled bounds and first derivatives
\[
 L_0=2j,\quad L_1=2(.022j+k),\quad
 P_0=\sqrt2(j^2+k)+.019j,\quad
 P_1=.022(j^2+k)+\sqrt2(2jk+l)+.009j+.019k .
\]
The Frobenius cost of the two forcing rows is
\[
 e=[P_0^2+L_0^2+P_1^2+(P_0+L_1)^2+L_0^2]^{1/2}<.020756 .
\]
Since \(26e<1\), solve the conjugated equation in the original space and multiply by \(W^{-1}\), a bounded scaled multiplier. Uniqueness identifies \(Wu\), and the weighted flux costs \(42.2/(1-26e)<91.67\) times \(\|Wf\|\). No unproved membership in the stronger weight is used.

On either log end \(e^{\pm\sigma x}/W\le1\) globally on the edge by the nearer factor and face diameter below one. Its log derivatives cost \(\sigma+1.06j,\ 1.06^2 k+1.06(1.05)j\). The multiplier cost is below 1.02. For a trace \(Y\), conjugating \(\Lambda^{3/2}\) by \(e^{\pm\sigma x}\) shifts \(\xi\) by \(\pm i\sigma\), giving norm at most \((1+\sigma^2)^{3/4}\) from \(H^{3/2}\) to \(L^2\). This follows first by contour shift for compact smooth functions in the branch strip, then by weighted approximation. Let \(A_\sigma\) bound both direct errors after multiplying by \(e^{\pm\sigma x}\) before the Bessel transform, and \(I_\sigma=\|Wr_I\|\). With \(X_R=\log((.415-R)/R)\),
\[
 B_R\le\sqrt2(1+\sigma^2)^{3/4}e^{-\sigma X_R}
       [A_\sigma+1.02(91.67) I_\sigma].
\]
The same power-column caution applies. A symmetric interval chosen for the regular middle of the edge is essential since \(J_K\) is nonlocal. Even the prefactor is about **1.412** at .015. This explicit small-weight argument proves decay for finite weighted inputs but is inefficient. Shifting past the first pole with the five subtractions, as in P2-B, needs additional verified higher-weight estimates.

### 4.4 Finite accuracy and verdict

**[PROVED]** In transformed \(L^2(dx)\) retain the first \(n=\lceil M_1 D/(\pi\epsilon)\rceil\) Neumann cosine modes (at least one) on each half interval of length \(D=\log((L-R)/R)\). Keep the parity copy on e12 and both coordinates of e48. By the cosine form identity the squared error is at most \(\epsilon^2+B_R^2\). Add the six scalar and five power directions and orthonormalize their union in the full output metric. One may use the bounds **before** subtraction since enlarging the projected span only reduces error. For the resulting isometry \(U\), take \(V=U^*K\), so \(\|V\|\le\|K\|\). Supplied continuum Grams of the preimage residuals in §3 give
\[
 \|HV\|\le \|G_{\rm lower}^{1/2}V\|+42.2\|G_{\rm int}^{1/2}V\|
 \le\|K\|[\sqrt{\lambda_{\max} G_{\rm lower}}+42.2\sqrt{\lambda_{\max}G_{\rm int}}] .
\]
This uses no pointwise singular-value extrapolation. The resulting \(q_*\) is bounded by \(\sqrt{\epsilon^2+B_R^2}+\|HV\|\). The plus sign of the preimage correction follows by expanding \(I-T(Q+[Q_j]V)\).

**[CONDITIONAL sizing]** With \(\epsilon=.20,B_R\le.15,\|HV\|\le.15\), \(q_*\le.40\). Length upper bounds .592, .511 and .511 follow from P4-B's chord tests with the dyadic e24 and e48 chord upper bound .49. The ranks here use one cosine interval per half and multiplicities 1, 2, 4.

| \(R\) | \(M_1=10\) | 20 | 30 |
|---|---:|---:|---:|
| .015 | 406 | 800 | 1194 |
| .001 | 713 | 1409 | 2104 |

**[OPEN]** These are input targets. The 14+4 tests end at \(D^3h,\kappa'\). For instance \(D(X b_A)\) needs \(D^2 b_A\), the second derivative of the curvature transport coefficient needs higher center jets, and \(P_X\) generally needs \(\beta_{xxx}\). Uniform fourth derivatives do not follow from those guards. On a regular interior patch an added \(\epsilon n^{-3}\chi(y)\sin(n y_1)\) preserves strict guard margins for fixed small \(\epsilon\) while fourth derivatives diverge. This shows the specific missing implication, without asserting that every possible alternative proof must lose a derivative. Actual interval bounds for these jets, matched charts, triple recovery, the profile and source products, the two residual Grams and the material numerator have not been obtained. Neither \(r\lesssim1500\) nor \(M_{\mathcal L}\ll7420\) is certified. The results leave open whether a tighter continuum argument will meet those targets.

