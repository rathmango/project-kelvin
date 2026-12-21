# B1 · Second variation, the material comparison and the missing inertia proof

## 1. Scope and verdict

**[PROVED]** Take [the frozen Goal A theorem](../cert/goal_a_master_cert.json) as input throughout. The material estimate below gives, simultaneously for the welded center and the explicitly defined unwelded coefficient comparison on the same feet,
\[
 |Q_*-Q_0|\le 0.000010624\, E_0 +0.001209\, M_0,\qquad
 |(\mathcal C_*-\mathcal C_0)v|_2\le 0.000008162\,\sqrt{M_0}.
\]
Here \(E\) and \(M\) are squared surface gradient and function norms. For the exact foam one can use \(\alpha_G=.38848,\ C_G=M_Q=180.271\). There is no hypothesis on a pointwise weighted curvature of the unknown solution. In particular the sharper corner bootstrap in Track C is unnecessary here.

**[CONDITIONAL]** The B2 targets in §6 imply \(\lambda_4\ge1.2392\) and \(c_0\ge .0026467\) on the fixed torus. They would also settle full-ball uniqueness in Goal A. These are sufficient targets, adjustable by the scalar calculation. The [standalone checker](b1_bridge_check.py) uses only the Python standard library, integer comparisons and rational arithmetic in its default mode. Run `"$HOME/project-kelvin/.venv/bin/python" -B research_v2/goal_b/b1_bridge_check.py` at repository root. It verifies the hashes of the master and consumed C1 files and scalar inequalities, with downward decimal displays for lower bounds. Add `--incidence` to reproduce the two strictly nonzero residuals in §3.1 with the cached C1 python-flint 0.9.0 backend. The arguments below establish the analytic premises.

**[OPEN]** No v1.0.0 second-variation certificate can be carried over by changing the existence radius. Rebuild the reference pencil, including its incidence, coefficient enclosures and matrix proofs. No number from the former 20A-2C chain is an input to this proof. Lines cited below are in the v1 files in `experiments/scripts` or `paper3/main.tex`. [The frozen specification](../bc_interface_spec.md) fixes the cell, sign and norm conventions, with the mean-curvature convention clarified below.

## 2. Analytic identities at the regularity actually available

**[PROVED]** Write \(n\) for the oriented normal, \(A=-D_\Sigma n\), \(h=\mathrm{tr}\,A=-\Delta p\), \(\Delta p=p_{\rm out\ of}-p_{\rm into}\) in the direction of \(n\). Thus \(\operatorname{div}_\Sigma n=\Delta p\). This fixes the meaning of any occurrence of \(2H\) in §3 independently of the name of the scalar in Goal A. Use cyclic cell normals \(n_i\) on an edge, absorbing the incidence signs in scalar fields \(u_i,v_i\). Outward conormals satisfy
\[
 \eta_i=\sigma(n_{i+1}-n_{i-1})/\sqrt3,\quad
 \kappa_i=A_i(\eta_i,\eta_i),\quad
 q_i=\sigma(\kappa_{i+1}-\kappa_{i-1})/\sqrt3.
\]
Determine \(\sigma\) by the outward side of **one** sheet. Reversing the cycle consistently leaves the scalar boundary coefficients unchanged.

**[PROVED]** The exact zero supplies incidence, pressure equations and Young balance in addition to the norm. By §3 below, the curved material charts are bi-Lipschitz, \(W^{2,4}\subset C^{1,1/2}\), locally \(H^3\) up to open edges off the tips, and \(D^2X\) has \(L^2\) edge trace. The physical planar face is treated in Cartesian coordinates. Its radial identification in §3 need only be Lipschitz. Consequently \(A\in L^4,\ \kappa,q\in L^2(ds)\), and the trace and volume products defining \(Q\) are integrable by Hölder. All open-sheet differentiation below is valid weakly. On compact subarcs \(D^2X\) has \(H^{1/2}\) trace and the common edge is \(H^{5/2}\). Approximate the \(H^3\) charts locally in that norm, preserving rank by \(C^1\) convergence. Products of second derivatives converge in \(L^2\) and traces in \(L^2\) for linear terms. This proves the metric identities, Codazzi, Gauss and the integration by parts formulas by passage to the limit, imposing constant \(h\) **after** passage. No smoothing preserving angle or CMC is required.

**[PROVED]** Here is a common excision estimate for all 46 tips. At scale \(\delta\) the sum of areas of all incident dyadic shells is \(O(\delta^2)\) by the charts or planar projection. Coarea and \(|\nabla_\Sigma |x-p||\le1\) bound the mean of the sum of absolute fluxes through levels in \((\delta/2,\delta)\) by
\[
 2\delta^{-1}\sum\int_{\rm shells}|F|\,|v|
 \le C\|F\|_4\,\|v\|_6\,\delta^{1/6}.
\]
For bounded \(v\) the exponent is \(1/2\), for both factors bounded it is 1. This gives a single suitable sequence of levels for each test, or use Lipschitz radial cutoffs on the integration identities with the same derivative estimate. In the latter proof apply the cutoff to the **already differentiated** integrand. There is no cutoff of the deformation. The true-edge integrals converge by absolute integrability. This replaces the pointwise estimates of lines 407–480, including for moving vertices.

**[PROVED]** For `prop:lipschitz_stationarity` the small linear perturbation of the identity has a Lipschitz inverse by the contraction estimate on its periodic lift. Differentiate the area and volume Jacobians by domination, using the tangential differential of the **restriction** of the Lipschitz field. Its ambient null set of nondifferentiability need not be surface-null. Chamber Gauss–Green gives the pressure term \(-\Delta p\,\psi\cdot n\). Writing \(\psi=\phi n+\xi\), surface divergence leaves \(\operatorname{div}_\Sigma\xi\), whose boundary sum vanishes by \(\sum\eta_i=0\) and the bounded collar estimate. This uses no symmetry of \(\psi\).

**[PROVED]** For `thm:uncut_second_var` use \(\psi\in C^2\). Then \(\nabla\phi=(D\psi)^T n|_{T\Sigma}-A\xi\in L^4\), and the cyclic traces sum to zero. In orthonormal tangent coordinates put \(B=\nabla\xi-\phi A\), \(b=\nabla\phi+A\xi\). Expansion of the Gram determinant gives \(J''=(\mathrm{tr}B)^2-\mathrm{tr}(B^2)+|b|^2\). The normal flux of \((\operatorname{div}\psi)\psi-D\psi\,\psi\) is \(\phi\mathrm{tr}B-b\cdot\xi\), whose ambient divergence gives the second derivative of volume. Subtract \(\Delta p\) times that flux. With
\[
 W=(\operatorname{div}\xi)\xi-\nabla_\xi\xi-h\phi\xi+2\phi A\xi
\]
subtracting \(\operatorname{div}_\Sigma W\) now leaves
\[
 |\nabla\phi|^2-|A|^2\phi^2+
 \langle(A^2-hA+\det(A)I)\xi,\xi\rangle.
\]
Indeed the first two terms of \(W\) yield \((\operatorname{div}\xi)^2-\mathrm{tr}((\nabla\xi)^2)-\mathrm{Ric}(\xi,\xi)\), and \(\mathrm{div}A=\nabla h=0\). The last matrix vanishes in dimension two. The collar flux of \(W\) vanishes since \(|W|\lesssim_\psi1+|A|\).

**[PROVED]** At an edge put \(\xi_i=\alpha\tau+\beta_i\eta_i,\ k=D_\tau\tau,\ \omega=D_\tau n_i\cdot\eta_i=-A_i(\tau,\eta_i)\). The common rotation of the balanced transverse frame makes \(\omega\) independent of \(i\). Direct resolution in this frame gives
\[
 W_i\cdot\eta_i=\beta_i\alpha'-\alpha\beta_i'-
 \alpha^2 k\cdot\eta_i-\beta_i k\cdot(\psi-\alpha\tau)
 +\phi_i\beta_i\kappa_i-2\alpha\phi_i\omega .
\]
Only \(\sum\phi_i\beta_i\kappa_i\) survives, since \(\sum\beta_i=\sum\phi_i=\sum\eta_i=0\). Substitute \(\beta_i=\sigma(\phi_{i+1}-\phi_{i-1})/\sqrt3\) and \(\phi_i(\phi_{i+1}-\phi_{i-1})=\phi_{i-1}^2-\phi_{i+1}^2\). This gives **plus** \(\sum q_i\phi_i^2\). In the inward-conormal, subtracted-weight notation of [Hutchings, Morgan, Ritoré and Ros, Prop. 3.3 and (3.5)](https://arxiv.org/pdf/math/0406017#page=8), after matching the cyclic orientation \(q_i=-q_i^{\rm HMRR}\). Diagonal translation tests alone cannot decide the sign because the trace over the three axes is zero.

**[PROVED]** For `prop:ward_identity` chamber flux of a constant \(a\) is zero. On each face \((\Delta+|A|^2)(a\cdot n)=0\) by Codazzi. At an edge \(u_i=a\cdot n_i\) has \(\partial_{\eta_i}u_i=-\kappa_i\beta_i+\omega(a\cdot\tau)\). For any cyclic zero-sum \(u,v\),
\[
 (u_{i+1}-u_{i-1})v_i
 =u_{i-1}v_{i-1}-u_{i+1}v_{i+1}+u_2v_1-u_1v_2.
\]
The last scalar disappears since \(\sum\kappa_i=\sum(h_i-k\cdot n_i)=0\) by the pressure cycle. Thus \(\sum(\partial_\eta u_i+q_i u_i)v_i=0\), including the sign. Apply the \(L^4,L^6\) collar estimate with \(F=\nabla u\) to prove \(Q_*(u,v)=0\) on the entire coupled space. The six flat faces include all three coordinate normal directions, proving dimension three. These arguments use the weak zero and the material norm, with no pointwise \(\beta\) or open-edge elliptic bootstrap.

## 3. Exact material comparison

### 3.1. Which reference is admissible

**[PROVED]** Use the real joined, common-knot locked heights of [P4-C §1](../p4c_smooth_center_and_continuum_M.md) and the physical branches of [C1.1](../cert/c1_curves_report.md). The figures below use [C1.2](../cert/c1_charts_report.md) and the **replacement** [C1.3](../cert/c1_bulk_report.md). On the two full pentagons take \(X_{0i}=O_i+E_i y+N_{i0}\tilde h_i(y)\), \(X_{*i}=X_{0i}+V_i(y)\), where \(V\) includes the entire incident trace lift and the affine jets of the Goal A correction. The domains \(\Omega_i\) are fixed **planar projections of the welded center**. The true planar projections generally move. Identify functions by material composition, without any normal or density multiplier.

**[PROVED]** For clarity the e48 equations of the base solve the two F1 conditions at \(X,CX\), \(C(x,y,z)=(z,x,y)\). They do not impose \(g=h_2(P_2X)-H_2X=0\). Use \(G=X+gN_{20}/3\) with feet \(P_1CG,P_1G,P_2G\). Only the last projection is unchanged by the F2-normal shift. The three corrections on these feet are the height discrepancies (on F2, \(-2g/3\)). Subtract the axial F2 discrepancy on e8 as well. The mirror e12 and e24 roots are unchanged since the weld supports miss their interiors. C1 supplies continuation and the endpoint identities. Incidence of the final deformed charts follows from the common trace lift.

**[PROVED]** Two 224-bit Arb counterexamples resolve the incidence question. With zero-based indices, take the exact dyadic midpoint of rows 953 and 954 in the C1.1 table for 48. Replay the joint branch contraction on that panel at order 32, with a single regime tuple and contraction factor below .001. The original output \(Q\) of the candidate routine is the two-F1 root **before** shifting. At normalized parameter zero, evaluate \(h_2(P_2 Q)-H_2 Q\) with its enclosed original F2 regime. The result lies in \((8.4095,8.4096)\,10^{-18}\). For e8 use the midpoint of rows 100 and 101 in the axis table and evaluate the order-24 original height \(h_2(0,v_{22}t)\). It lies in \((-3.550,-3.549)\,10^{-21}\). Both intervals exclude zero. Thus the locked base fails both the e48 intersection identity and the exact e8 axis identity. The mirror incidences use exact plane roots. The tiny gaps are sufficient to invalidate treating the raw charts as a physically joined cluster. This also prevents justifying exact coupled traces through rounded midpoint matching.

**[PROVED]** Define \(Q_0\) by the formula of §2 on this **material complex**, evaluating each cyclic \(\kappa\) using its own reference chart, its own metric unit conormal and its own second form. Use the common welded line element, the combinatorial cycle and the outward sign of the nearby exact foam. This is a comparison form even though the center need not solve CMC or Young balance. Alternatively define \(\bar Q\) by using the locked raw S20v2 heights on the **same welded feet** and the same welded line element. Bulk, conormal and curvature now come from the raw graphs. This specifies a precise unwelded coefficient comparison even at a gap. It does not identify the old v1 matrices with either comparison. The welded version is preferable for B2. Both spaces have exactly the same cyclic trace kernel as the pullback of \(\mathcal H_*\) since each change of edge parameter is common and bi-Lipschitz. There is no assertion of equality of volume kernels.

**[PROVED]** Put \(r=4.502612\,10^{-8},\ R=.14,\ z=1.02,\ d=\min(R,\operatorname{dist}(y,\mathcal V))\). [P4-B §4](../p4b_nonlinear_lipschitz_and_guards.md) and [its scalar verifier](../verify_p4b_guards_and_L.py) give \(\|V\|_\infty\le2.8r,\ \|DV\|_\infty\le2r\). Use \((w_0,w_1,w_2)=(0,0,0)\) for the center, \((2\,10^{-17},7\,10^{-15},3\,10^{-12})\) for raw. C1.2 regular partial bounds through order 2 are \(1.49\,10^{-17},4.573\,10^{-15},1.389\,10^{-12}\) before tensor factors \(1,\sqrt2,2\). The endpoint argument in [weld_bound](../cert/c1_charts_complete.py) extends these ceilings to zero at orders 0–2. Indeed its scaled coefficients \(100\,20^k(|x|^{4.5-k}+10^{-48}|x|^{2.9-k})\) times the endpoint mask series \(B\) and outer mask \(W\) have only positive powers through order 2. Bound at \(1.2\,10^{-10}\), as in that routine, with the same product factorials and factor 2. This does **not** extrapolate the regular-box third derivative \(2.744\,10^{-7}\) pointwise to zero. Only derivatives up to order 2 are used. Both references have planar slope below .175 (the C1.3 slope bounds leave room), \(J_0\le z\) and \(|D^2 X_0|\le .23d^{-.36}\) by C1.3's .225 guard plus the weld allowance.

### 3.2. The flat face moves

**[PROVED]** Work in \(x=0,\ (y,w)=(y,1-z_{\rm spatial})\) about \((0,0,1)\). The e12 and e24 quarter branches are respectively
\[
 (v_1,1-\sqrt5 u_1),\quad (1.5-\sqrt2 u_2-\sqrt3 v_2,1-\sqrt2 u_2),
 \qquad v_1=b_k t,\quad v_2=v_{21} t.
\]
Reflect to get the full hexagon boundary \(Y(s)\) in welded spatial arclength. Its perturbation \(U(s)\) is the in-plane restriction \((V_y,-V_z)\) of the incident curved face, transported by the same site symmetries. In particular \(|U|\le2.8r,\ |U'|\le2r\) because projected speed is at most one. The support \(Y\cdot n_{\rm out}\) exceeds .18 by C1.3. A radius .66 suffices. On e24, \(b_k\le y\le .5,\ 0\le w\le .416\) by monotonicity and arclength. On e12, \(y\le b_k<.30,\ |dw/dy|<.131\), hence \(w<.456\). These are P4-B §5's mirror formulas with the C1.1 length bounds.

**[PROVED]** Use the exact radial material map
\[
 X_{*3}(\rho Y(s))=\rho(Y(s)+U(s)),\quad 0\le\rho\le1
\]
in these centered coordinates, with the identity at the center. The differential of its displacement a.e. is \([U,U'][Y,Y']^{-1}\), of norm at most \(D=(2.8+2(.66))r/.18\). This includes both changing angle and changing arclength. The kernel disk of radius .18 and radius bound .66 give paths of length at most \((.66+.18)/.18\) times chord length by joining two contracting homothetic disks at first contact. Thus the displacement has global Lipschitz constant less than one. The boundary and positive orientation give precisely the filled true hexagon. There is no crease contribution in the form, which uses only the a.e. first differential for transport. The physical second form is zero. On either mirror edge the two curved cyclic curvatures are opposite by reflection and the third vanishes. Hence \(q_3=-2q_{\rm curved}\) and \(ds_*=|Y'+U'|\,ds_0\). The curved **neighbor** and this line Jacobian must both be varied. On the axis the three cyclic curvatures agree by rotation, giving \(q=0\).

### 3.3. Metric and volume

**[PROVED]** Set \(e=2r+w_1,\ q=(1-e)^{-1}\) in the estimates below (this scalar \(q\) is unrelated to the Robin coefficient). Minimum reference singular value is at least one in planar coordinates. The relative length factors are between \(1-d_f\) and \(1+d_f\), with \(d_f=e\) on curved sheets and \(D\) on flat sheets. Thus \(|\Delta X|\le2.8r+w_0,\ |\Delta n|\le qe\) on curved sheets and the flat normal is unchanged. For \(G=Jg^{-1}\),
\[
 |J_*/J_0-1|\le j=2D+D^2,\quad
 \|g_*^{-1}-g_0^{-1}\|\le(1-D)^{-2}-1,\quad
 -g_d G_0\preceq G_*-G_0\preceq g_dG_0,\quad g_d=2D/(1-D).
\]
The last estimate uses the ratio of singular values in two dimensions. Hence \((1-D)^2 M_0\le M_*\le(1+D)^2M_0\) and \((1-g_d)E_0\le E_*\le(1+g_d)E_0\). The absolute Jacobian loss in planar coordinates is at most \(zj\). Numerically, for either reference,
\[
 |\Delta X|<1.261\,10^{-7},\quad |\Delta n|<9.006\,10^{-8},\quad
 D<1.031\,10^{-6},\quad j<2.062\,10^{-6},\quad
 |\Delta J|<2.103\,10^{-6},\quad \|\Delta g^{-1}\|,\ g_d<2.062\,10^{-6}.
\]
**[PROVED]** Each cell sees at most 14 sheets of area below .56. By Cauchy–Schwarz on each flux and counting both endpoints of each face, \(\|\Delta\mathcal C\,v\|_2\le j\sqrt{2\cdot14\cdot .56}\sqrt{M_0}\). All seven volume directions are independent by interior bumps and connectivity of the cell graph.

### 3.4. Explicit endpoint and test estimates

**[PROVED]** On each curved domain put \(W=D^2V,\ H_1=\|d^{-1/2}W\|_2,\ H_2=\|d^{1/2}DW\|_2\). The full tensor multiplicities give \(H_1^2+H_2^2\le r^2\). Then \(f=|W|^2\in W^{1,1}\), \(\int f\le R H_1^2\) and \(\|\nabla f\|_1\le2H_1H_2\le r^2\), first locally and then by integrability. The distributional assertion needs no derivative of a vertex cutoff inside the open domain. Average the fundamental theorem on each disjoint P4-B strip of depth \(.70d_e\), Jacobian at least .98 and \(d\le1.30d_e\). It gives
\[
 \int_{\partial\Omega} f\le (.98)^{-1}\{(1.30/.70)H_1^2+2H_1H_2\}
 \le T_2 r^2,\qquad T_2=(1.30/.70+1)/.98.
\]
The local trace agrees with \(|\operatorname{Tr}W|^2\) except possibly at the finitely many endpoints.

**[PROVED]** For a zero extension of a scalar \(F\), the two coordinate line estimates in opposite directions yield \(4\|F\|_2^2\le |D_1F|(\mathbb R^2)|D_2F|(\mathbb R^2)\le |DF|(\mathbb R^2)^2/2\). Prove for compact smooth functions by integrating the product of the two line bounds, then mollify. The extension adds exactly the absolute trace to total variation. Thus
\[
 C_{\rm tr}=\sqrt{T_2}<1.708,\quad C_4=\sqrt{.354(1+T_2)}<1.178,\qquad
 \|W\|_{L^2(\partial\Omega)}\le C_{\rm tr} r,\quad \|W\|_4\le C_4 r.
\]

**[PROVED]** Let \(a=2/.18,\ b=.66/.18,\ P_t=\int_\Omega(|\nabla u|^2+t^2 u^2)\). The divergence of the centered position times \(|u|^p\) gives
\[
 T_p(u):=\int_{\partial\Omega}|u|^p\le a\int |u|^p+pb\int |u|^{p-1}|\nabla u|.
\]
Apply the preceding BV bound to \(u^2,|u|^3\), then use \(T_4\). Cauchy–Schwarz gives
\[
 B_4=.354(a/t^2+(1+b)/t),\quad B_6=.354 B_4(a/t+3(1+b)),\quad
 B_\partial=\sqrt{a B_4^2+4b B_6},
\]
\[
 \|u\|_4^2\le B_4 P_t,\quad \|u\|_6^3\le B_6 P_t^{3/2},\quad
 \|\operatorname{Tr}u\|_4^2\le B_\partial P_t .
\]
Use density or truncate first. At \(t=1\) the norm constants for \(L^4\) and trace \(L^4\) are below 2.364 and 5.726. At \(t=12\) the mass cost is higher and the gradient cost much smaller.

### 3.5. Curvature and the complete form

**[PROVED]** Over a full projected pentagon the \(L^4\) and boundary \(L^2\) norms of \(|D^2X_0|\) are bounded by
\[
 H=.23(.45R^{-1.44}+10R^{.56}/.56)^{1/4},\qquad
 T=.23(3R^{-.72}+10(1.05)R^{.28}/.28)^{1/2}.
\]
Use five disjoint tip disks of opening at most 2 and ten arms with \(ds/dr\le1.05\) by C1.1, area below .45 and perimeter below 3. This double charges the clipped background safely.

**[PROVED]** Interpolate the two immersions linearly. Write \(P=DX,\ g=P^TP\) along the segment. Then \(\|g^{-1/2}\|\le q,\ \|g^{-1/2}\dot g g^{-1/2}\|\le 2qe,\ |\dot n|\le qe\). Transport an orthonormal frame of material columns \(B\) by \(\dot B=-g^{-1}\dot gB/2\). It stays orthonormal and \(\|\dot B\|\le q^2 e\). The unit material conormal \(b=g^{-1}n_{\rm planar}/\sqrt{n_{\rm planar}^Tg^{-1}n_{\rm planar}}\) satisfies \(\dot b=-(I-bb^Tg/2)g^{-1}\dot g b\), so \(|\dot b|\le2q^2e\). Compare \(n\cdot D^2X[B,B]\) and \(n\cdot D^2X[b,b]\), putting the Hessian difference in the final frame and varying the frame against the **fixed reference Hessian**. Consequently
\[
 d_A=q^2(C_4r+w_2)+3q^3eH,\qquad
 d_\kappa=q^2(C_{\rm tr}r+2w_2)+5q^3eT
\]
bound respectively the \(L^4\) tensor difference and the \(L^2\) boundary curvature difference in planar measure. The factor 2 covers \(\sqrt3\) from the perimeter. The bulk coefficient loss in \(L^2(dy)\) is at most
\[
 L_b=z[(1+e)^2d_A(2H+d_A)+(2e+e^2)H^2].
\]

**[PROVED]** On each receiving planar boundary write \(S_i=ds_0/d\ell_i\in[1,z]\). For either reference \(|ds_*/ds_0-1|\le2r\le e\) by the common curved lift, including flat recipients. Passing a neighbor's squared coefficient from \(d\ell_j\) to \(S_i^2d\ell_i\) costs at most \(z^2\), since \(S_i^2d\ell_i=S_iS_jd\ell_j\). The difference of two cyclic curvatures costs \(2/\sqrt3\) per edge. Sum the squared estimates over at most six edges on a recipient. Thus in \(L^2(d\ell_i)\) the coefficient loss including the measure is at most
\[
 L_e=z\sqrt8[(1+e)d_\kappa+eT].
\]
There is no multiplicity 54 on summing, since the remaining factors are the **receiving** energies. Using \(P_t\le zE_0+t^2M_0\) gives
\[
 L=L_b B_4+L_eB_\partial,\qquad
 \varepsilon_{\rm grad}=g_d+zL,\qquad \varepsilon_{\rm mass}=t^2L .
\]
At \(t=12\), in the larger raw comparison \(d_A<1.723\,10^{-7},\ d_\kappa<6.806\,10^{-7},\ L_b<1.910\,10^{-7},\ L_e<2.312\,10^{-6}\). These prove the bounds in §1.

## 4. Dual Hardy estimate audited and repaired

### 4.1. Geometry independent of any cap sign

**[PROVED]** Use planar distance \(s\) to a tip of the **receiving** chart throughout. On each curved side the tangent deviates by less than .05 radians from its chord. Radial direction is an average of tangents, so the initial bound on planar arc per radial distance is \(\sec(.10)<1.01\). Through .14 the total tangent turn is at most
\[
 1.01(.108)(.14)^{.64}/.64 < .049.
\]
Hence \(|s\theta_\pm'(s)|<.05\) on the two boundary arms (take the tangent of the turn estimate). C1.1 gives openings greater than 1.85 with maximum/minimum ratio below 1.032 on each tip. Straighten from an angular interval of the minimum opening by linear interpolation between the endpoint angles. The polar orthonormal derivative is triangular with diagonal \(1,b(s)\), \(1\le b\le1.032\), and shear a convex combination of the two \(s\theta_\pm'\). Thus the combined cost of the bulk weight Jacobian, energy transfer and inverse area transfer is bounded by \(1.032(1.032+.05)^2<1.25\). For the edge terms use **separate** strips of fixed angular width .84 measured inward from each moving endpoint. These have unit Jacobian and shear below .05. In particular no factor for a changing width is hidden in the edge estimate.

**[PROVED]** On F3 the two linear mirror projection inverses in §3.2 have smallest singular value 1 and largest at most \(\sqrt6\) (the two squared spectra are \(1,5\) and \(1,6\)). The angular derivative of a direction under such a map is bounded by its condition number. Up to physical radius .14, projected radius is at most .14, so total turn is at most \(2.45(1.01)(.073)(.14)^{.64}/.64<.085\). Thus \(|s\theta_\pm'|<.086\), the opening exceeds \(1.91-2(.085)>1.68\) by the locked tip rays, and the fixed-strip cost is at most \((1+.086)^2<1.25\). No bulk term occurs here. On all sheets the common edge speed per receiving radius is below \(1.03\) by \(z\sec(.10)<1.03\) or \(\sec(.085)<1.03\).

**[PROVED]** The curved tips have neighboring chord lengths above .31 and nonincident clearance above .25 by C1.1 and the chord argument in P4-B §1. In the flat hexagon the A sites have \(|y|=b_k>.292,\ |w|>.32\) and the D sites have \(|y|=.5,w=0\). The e12 arms stay at \(|y|<.30\), \(|w|>.32\). The e24 arms lie in their own quadrants with \(|y|>.292\) except for the harmless endpoint equality at \(b_k\). These separate all nonincident arcs from a tip by more than .14 and distinct tips by more than .28. Each incident arc crosses the radial levels once by the tangent bounds (on F3 the global chord-angle deviation is at most \(2.45(.05)\)). Thus disks of radius at most .14 and their internal annuli are disjoint within each full face. Coincident physical tips on different sheets are charged in different summands. At reflection cuts use the full disk sector split by the symmetry ray, or the half-sector directly. The two half sectors at a tip have equal opening and contain the required strip. This uses the domain symmetry alone, with arbitrary independent test functions on the two halves.

**[PROVED]** Write \(s_{\min}\) for the smaller welded spatial arclength to either end of a physical side. At the corresponding point of a curved neighbor, \(d_j\ge\min(.14,.98\cos(.10)s_{\min})\), by integrating projected tangents for each end and using the preceding clearance. In a tip disk of radius \(\le .14\) the nearer end in arclength is the incident tip, since \(1.03(.14)<.318/2\). Outside all receiving disks of radius \(a\le .14\), \(s_{\min}\ge a\). Hence
\[
 |q_i|\le (2/\sqrt3)(.23)(.97s)^{-.36}<.27 s^{-.36}
\]
inside and the bound with \(a\) replaces it outside. This includes flat recipients. It requires no asymptotic coefficients, extrapolated sign, or identification of adjacent planar distances.

### 4.2. Constants and Gårding inequality

**[PROVED]** Fix inner and outer radii \(0<a<b\le .14\), \(\delta>0,\ c_g=1+1/\delta,\ c_m=2(1+\delta)\). For a radial weight \(W\) on \((0,a)\) bound \(u(s)^2\) by \((1+\delta)u(R')^2+c_g\log(R'/s)\int_0^b |u'|^2r'\,dr'\). Average in \(R'\in(a,b)\) against \(2R'/(b^2-a^2)\). Each moment \(I_p=a^p/p\) of \(s^{p-1}\) has logarithmic partner
\[
 L_p=I_p[\log(b/a)+1/p-c_{\rm avg}],\quad
 c_{\rm avg}=\tfrac12-a^2\log(b/a)/(b^2-a^2)\ge0.
\]
The mass multiplier is \(c_m I_p/(b^2-a^2)\) on the annulus and the radial gradient multiplier is \(c_gL_p\) on the entire disk. For \(w=.27s^{-.36}\) integrate \((1-\theta/l)u^2\) by parts on the strip \(l=.84\) and use Young's inequality with \(\eta>0\). The trace costs
\[
 (w/l+s w^2/\eta)\int_0^l u^2\,d\theta
 +(\eta/s)\int_0^l u_\theta^2\,d\theta .
\]
Thus with \(F(I)=.27 I_{.64}/l+.27^2 I_{1.28}/\eta\), the two edge costs before angular and metric transfer are
\[
 g_e=1.03\max(c_g F(L),\eta),\qquad m_e=1.03 c_m F(I)/(b^2-a^2).
\]
The maximum is correct because radial and angular energies are orthogonal **in strip coordinates**, and the strip interiors are disjoint. For an additional constant \(w_0\) one must add \(w_0 I_1/l+(2(.27)w_0 I_{1.64}+w_0^2 I_2)/\eta\), likewise for \(L\). These powers, the factor 2 and the positive-root optimization of \(\eta\) in the old inverse helper lines 967–1045 are correct. A rounded positive choice is permissible when both costs are recomputed.

**[PROVED]** The full cap cost for \(|A|^2\) and **absolute** Robin traces is at most \(\eta_c E_0(B_b)+V_c M_0(B_b\setminus B_a)\), with
\[
 \eta_c=1.25z^2(g_e+.23^2z c_g L_{1.28}),\qquad
 V_c=1.25(m_e+.23^2z c_m I_{1.28}/(b^2-a^2)).
\]
The bulk terms may be deleted on F3 and \(z\) replaced by 1 there. The powers follow from \(s\,s^{-.72}=s^{.28}\). These inequalities extend by density using the trace estimates of §3. For global Gårding take \(a=.004,\ b=.12,\ \delta=1,\ \eta=.18\), discard \(c_{\rm avg}\) and round \(\log30\) up to 3.402. The checker gives \(\eta_c<.241504,\ V_c<5.359\). This global choice is independent of the mesh radii.

**[PROVED]** Set \(Q_m=.27a^{-.36},\ V_m=.23^2a^{-.72}+V_c,\ \sigma=.37\). The star trace controls the full receiving edge integral by \((2z/.18)M_0+2(z^{3/2}.66/.18)\sqrt{E_0M_0}\). Thus
\[
 |Q_0-E_0|\le(1-\alpha)E_0+C M_0,\quad
 \alpha=1-\eta_c-\sigma,\quad C=V_m+2z Q_m/.18+(z^{3/2}.66 Q_m/.18)^2/\sigma .
\]
Here \(\alpha>.388496,\ C<180.269\). With \(e_g=\varepsilon_{\rm grad},e_m=\varepsilon_{\rm mass}\), use
\[
 \alpha_G=(\alpha-e_g)/(1+g_d),\quad C_G=(C+e_m)/(1-j),\qquad
 M_Q=\max((2-\alpha+e_g)/(1-g_d),C_G).
\]
This bounds the absolute diagonal, hence the symmetric bilinear norm by polarization on normalized inputs. The coupled trace kernel and exact volume kernel are closed. The shifted form is coercive and has compact injection into \(L^2\) by the finite charts, so min–max applies.

### 4.3. What survives of the legacy cap proof

**[MEASURED]** The archived 20B JSON lists inner radii no larger than .01302 and outer radii from about .01367 to .12027. The following entries count active strips in the old positive HMRR bound and the old absolute bound, read from the Python corner tuples. A half denotes a symmetry cut through the tip.

| [MEASURED] patch | c0 | c1 | c2 |
|---|---|---|---|
| F1+ | 24k half, 1/1 | 16i, 2/2 | 24k, 0/2 |
| F2+ | 6d half, 0/1 | 24k, 0/2 | 16i, 1/1 |
| F3 quarter | 6d half, 1/1 | 24k, 2/2 | — |

**[PROVED]** The signed bookkeeping is consistent with negative \(q\) being destabilizing, positive curved mirror weights giving negative flat weights, and zero e8. Section 4.1 covers every listed radial size on the welded domain. It is safe to charge one .84 strip on every available non-axis side, ignoring all cap signs. The old rectangular allocations are disjoint by indices (4 by 4 for curved and 6 by 6 for planar at \(N=16\)). For any new mesh the actual containment needed is **corner cell inside inner disk, outer disk inside allocated block** in the patch. Check the first by a supremum, the second by lower bounds on the entire interior-facing fence of the block, using injectivity and radial connectedness. Charge the gradient loss everywhere in the block and annular mass everywhere in it except the corner cell. Bound the regular bulk and signed boundary terms on all remaining cells, even the extra parts inside the disk. This is conservative because only negative terms are duplicated. On any side interval charged positively by Jensen the Hardy part must have bounded only its negative part or its absolute cost, so the positive contribution remains available once.

**[OPEN]** The v1 estimates in lines 312–500 and 621–634 do not provide this proof on the actual material pullback. The leading-mode sign argument depends on the defunct perturbation inputs. The global sign tests there cover 1a and the mirrors, and do not by themselves test 1b and F2 everywhere. Local interval sign branching can handle sign changes. Angular *opening* alone does not control radial shear, and a graph Hessian alone does not directly bound projected intersection turning. The F3 shortcut near lines 836–875 uses an exact balanced-junction relation and also needs a conversion of the adjacent radius. It cannot be applied to an unbalanced reference. Coons ranges without the full displacement on F3, and tests of the old star centers on unperturbed projections, do not prove true-foam allocations. The independent global comparison removes all these requirements.

## 5. The CR estimate on an abstract coupled material surface

**[PROVED]** A patch is a curvilinear quadrilateral with a bi-Lipschitz Coons parametrization, split in the parameter square into straight triangles \(K\). Assume the same boundary subdivisions and common parameter up to affine reversal on each segment. With coupling imposed on cyclic edge means and ordinary equality on seams, the three parameter-side averages of \(u\) give \(v=\Pi u\) in the discrete space. This uses no physical arclength weighting. For \(e_K=u-v\) the edge means vanish, hence \(\int_K\nabla e_K=0\) by divergence. Orthogonality is for **constant** tensors. In particular first minorize \(G\) by \(\ell G_c=\ell LL^T>0\) before splitting the energy. Put \({\cal D}_K=\ell\int_K \nabla e_K^T G_c\nabla e_K\).

**[PROVED]** Use the triangle inequality for mean-zero-on-each-side functions, \(\|e\|_2\le C_{\rm CR}\operatorname{diam}(T)\|\nabla e\|_2\), \(C_{\rm CR}=.1893\), in [Xie, Xie and Liu, equation (17)](https://mathweb.sc.niigata-u.ac.jp/~xfliu/pdf/2017_XieMantingXieHehu_LIU.pdf#page=9). This is the CR interpolation error inequality on an arbitrary straight triangle, since the CR interpolant of such \(e\) vanishes. It is distinct from the zero **area** mean inequality. [Shape optimization of the CR interpolation constant](https://www.sciencedirect.com/science/article/pii/S0022039623006009) also addresses the extremal triangle. The transfer here is proved directly, independently of bibliographic numbering in v1.

**[PROVED]** One can also verify the constant separately on the finite set of metric shapes. On diameter \(h\), integration of \(\operatorname{div}((x-\bar x)e)\) gives \(|\int e|\le h\sqrt{|T|}\|\nabla e\|_2/2\), since normal position is constant on each side. Together with the ordinary convex-domain mean Poincaré bound \(h/\pi\), this gives the coarse constant 1. Subdivide by parallel lines into \(n^2\) similar triangles and impose the three **whole** side zero means on the small CR space. If its least stiffness/mass eigenvalue is at least \(\Lambda/h^2\), energy splitting and Cauchy–Schwarz give \(\|e\|_2^2\le h^2(\Lambda^{-1}+n^{-2})\|\nabla e\|_2^2\). For each frozen metric shape one can certify a local constant by finite rational inertia with these constraints eliminated, enlarging .1893 as needed. This alternative has no lower-bound recursion using the sharp constant.

**[PROVED]** Transform \(K\) by \(L^{-1}\) and put \(h=\operatorname{diam}(L^{-1}K)\). The gradient in transformed coordinates is \(L^T\nabla\). The constant determinant cancels in the norm ratio. On the transformed triangle use \(\operatorname{div}((x-x_{\rm opp})e^2)\). The altitude equals twice area divided by side length. The derivative of \(e^2\) contributes the second factor in
\[
 J_{\max}\int_K e^2\le c_K{\cal D}_K,\quad
 \operatorname{avg}_{E}e^2\le t_K{\cal D}_K,\qquad
 c_K=J_{\max} C_{\rm CR}^2 h^2/\ell,\quad
 t_K=C_{\rm CR}(1+C_{\rm CR})h^2/(|K|\ell).
\]
Affine edge averages are invariant. In particular there is no additional side-length or factor 2 in \(t_K\).

**[PROVED]** Index by the three edge midpoints. Write \(w_K=1-\eta_c\) in the allocated block and 1 elsewhere. Let \(V_K\) be the upper potential from §4, zero in a corner cell. On each remaining boundary interval of parameter length \(\Delta\) set \(R_-=\Delta\sup(-q_i)_+\sup|\gamma'|\), \(R_+=\Delta\inf(q_i)_+\inf|\gamma'|\). At a cap interval both are zero. Use \(m_K(v)=|K|J_{\max}\sum v_i^2/3\), and
\[
\begin{split}
 k_K(v)={}&w_K\ell |K|\nabla v^TG_c\nabla v
 -(1+\epsilon_v)V_K m_K(v)\\
 &+\sum_i[R_{+,i}v_i^2-(1+\epsilon_r)R_{-,i}
 (v_i^2+(v_j-v_k)^2/3)],\\
 a_K={}&w_K-(1+\epsilon_v^{-1})V_K c_K
 -(1+\epsilon_r^{-1})t_K\sum_iR_{-,i}.
\end{split}
\]
Here the affine basis \(1-2\lambda_{\rm opp}\) gives the diagonal mass by barycentric integration. Edge endpoint values are \(v_i\pm(v_j-v_k)\), giving the exact averaged square. Jensen applies to the positive part using the **actual** mean of \(u\). Young's inequality supplies both negative terms and their remainder drains. Any finite positive split is allowed. The old choices \(\max(.02,V_Kc_K/(.20w_K))\) and \(\max(.08,t_K\sum R_-/(.35w_K))\) require checking \(a_K>0\) separately.

**[PROVED]** With \(K_h=\sum k_K,\ M_h=\sum m_K,\ {\cal R}=\sum a_K{\cal D}_K,\ k=\max c_K/a_K\), one obtains
\[
 Q_0(u)\ge K_h(v)+{\cal R},\qquad
 \sum J_{\max}\int_K e_K^2\le k{\cal R},\qquad
 \sqrt{M_0(u)}\le\sqrt{M_h(v)}+\sqrt{k{\cal R}} .
\]
This audits the mathematical content of `thm:cr_lower_bound` through its error estimate. A continuum field with \(\Pi u=0\) is covered by the same inequalities.

## 6. Transfer with the **exact** volume constraints

**[PROVED]** In one continuum symmetry sector choose the corresponding independent zero-sum cell vectors \(p\) in §7. On a triangle let \(w=p_{\rm out\ of}-p_{\rm into}\), and let \(J_-,J_+\) bound the total reference area density in parameter coordinates. Put \(J_m=(J_++J_-)/2,\ d_J=(J_+-J_-)/2\). Define
\[
 A_p=\sum |K|w^2 J_->0,\quad
 c_p(v)=A_p^{-1/2}\sum w J_m\int_K v,\qquad
 (\Gamma,D_v)=\sum_p A_p^{-1}\sum |K|w^2(J_m^2,d_J^2)/J_- .
\]
For inactive blocks set the sums to zero. The normalization is the reference one and does not have to be updated at the zero.

**[PROVED]** Restrict **only** to \(u\in\ker\mathcal C_*\) pulled back to the reference. In \(c_p\) subtract the exact zero \(\sum w\int J_*u\), obtaining \(J_m(v-u)+(J_m-J_0)u+(J_0-J_*)u\) under the integral. By \(|J_*-J_0|\le jJ_0\) the last two terms together have coefficient bounded by \((1+j)d_J+jJ_m\). Cauchy–Schwarz with \(J_-\), then the triangle inequality in the direct sum of cells and modes, give
\[
 \|(c_p(v))_p\|\le\sqrt{\Gamma k{\cal R}}+
 B\sqrt{M_0(u)},\qquad B=(1+j)\sqrt{D_v}+j\sqrt{\Gamma}.
\]
For penalty \(P>0\) and split \(\tau>0\) put
\[
 f=P(1+\tau)k\Gamma<1,\quad d=P(1+1/\tau)B^2,\quad
 Q_0+dM_0\ge K_h+P\sum c_p^2+(1-f){\cal R}.
\]
This avoids any comparison between unknown constrained subspaces and includes every moved boundary through \(j\). The Frobenius sum over modes is sufficient even for nonorthogonal rows.

**[PROVED]** Suppose \(K_h+P\sum c_p^2-\lambda M_h\) has negative index at most \(b\), \(\lambda>0\). Impose on \(\Pi u\) membership in its nonnegative subspace. This costs at most \(b\) linear constraints regardless of the rank of \(\Pi\). By weighted Cauchy–Schwarz in the last inequality of §5, on that subspace
\[
 Q_0\ge m M_0,\qquad m=\lambda/(1+\lambda k/(1-f))-d .
\]
Use \(E_0\le(Q_0+C M_0)/\alpha\) to obtain for positive numerator
\[
 Q_*\ge\mu M_*,\qquad
 \mu=\frac{(1-e_g/\alpha)m-e_m-e_g C/\alpha}{1+j}.
\]
Take the minimum over sectors. Only the exact foam's volume equations and exact \(L^2\) norm enter the conclusion. Equivalently a global penalty in the exact volume rows vanishes on this subspace. The projected proof has already handled its discretization error.

**[PROVED]** By the group decomposition the total codimension is at most \(\sum_B m_B b_B\). If this is at most three, Courant–Fischer gives \(\lambda_4(\mathcal V_0^*)\ge\mu\), counting strictly smaller eigenvalues. The three exact translations spanning \(T_{1u}(\Sigma^*)\) are null against the full space by §2, hence already occupy all slots below \(\mu>0\). No extra negative directions or null directions remain. In particular this argument needs neither exact nor approximate translation eigenvectors in the **reference** pencil. On the exact mass-orthogonal complement combine \(Q_*\ge\mu M_*\) with \(Q_*\ge\alpha_G E_*-C_GM_*\) to get \(c_0=\alpha_G\mu/(\mu+C_G+\alpha_G)\).

**[CONDITIONAL]** For \(P=24,\tau=.90,\lambda=1.5,\ k\le.0005,\Gamma\le2.3,D_v\le.005\) and the budgets in §7, \(f\le.05244,\ d<.253357,\ \mu>1.23928,\ c_0>.00264677\). The printed script thresholds are inputs to a sufficient test. Failure of an envelope would call for recomputing this formula blockwise.

## 7. Exact representations, cell constraints and the legacy matrix audit

**[PROVED]** The space group on the torus is the 48 signed coordinate permutations with translation \((1,1,1)\) for odd permutations. The three mirrors commute. The translated transposition \(\tau_{42}\) swaps their first two characters and preserves the third. They generate \(D_{4h}\) of order 16. The cyclic permutation \(C_3\) conjugates the mirror characters. This is **not** a commuting direct product \(D_{4h}\times C_3\). Each mirror parity sector is unitarily identified with its cyclic mates in physical \(L^2\) and \(H^1\). Choose the representative \(s_x=s_y\) and split there by the two signs of \(\tau_{42}\). Off-axis mirror sectors are recovered as the two images of the **whole split pair**. One need not diagonalize a common transposition in the other sectors.

**[PROVED]** Use [C1.3's formal incidence](../cert/c1_bulk_residual_and_area.py) and the ordered corner lists in `characters()`. The four independent nonconstant coordinate labels represent \(a_k,b_k,\sigma_{\rm site},z_{\rm e12\,mid}\). Their integer encodings have distinct four-element orbits under reflection and unit translation mod 2, checked before use. Half and integer coordinates have their actual two-element orbits. This is symbolic incidence, not a geometric tolerance. In patch order \(00,10,01,11\) there are 120 ordered quadrilaterals, 72 seam sides and 112 triple sides (two mirror/axial orbits split at midpoints). The 54 full faces are distinguished by their translated faces, **not** unique unordered cell pairs. For example the two opposite flat interfaces of the x-site pair give the same pair on the torus. A patch has \(3N^2-2N\) interior DOFs. A seam has \(N\), a triple side \(2N\). Total \(360N^2+56N\).

**[PROVED]** On a fixed patch or seam the trace sign is the orientation of the cell pair. No group element fixing a side interchanges its ends in the enumerated action. On a fixed triple the cyclic trace plane carries the sign of the cell permutation times the ordinary permutation on the sum-zero plane, hence trace \(\operatorname{sgn}(\pi)(\#\operatorname{Fix}(\pi)-1)\). On volume data subtract one from the fixed-cell count. Averaging against the eight characters gives the following exact table. The last column is the **required upper bound** on the negative index, not an inertia result.

| [PROVED] \(s_xs_ys_z,s_\tau\) | N16 | N20 | copies | volume rows | [CONDITIONAL] budget |
|---|---:|---:|---:|---:|---:|
| +++,+ |4704|7320|1|2|0|
| +++,- |4720|7340|1|2|0|
| ++-,+ |5472|8520|3|0|1|
| ++-,- |5456|8500|3|1|0|
| --+,+ |6176|9640|3|0|0|
| --+,- |6192|9660|3|0|0|
| ---,+ |6880|10760|1|0|0|
| ---,- |6864|10740|1|0|0|

**[PROVED]** The old rows in lines 1931–35 are correct. In cell order \(0,1,x^+,x^-,y^+,y^-,z^+,z^-\) use
\[
 (3,3,-1,-1,-1,-1,-1,-1),\ (0,0,1,1,1,1,-2,-2)
\]
in the first block, \((1,-1,0,0,0,0,0,0),(0,0,1,1,-1,-1,0,0)\) in the second and \((0,0,0,0,0,0,1,-1)\) in the fourth. The translated swap exchanges 0 with 1, the x and y pairs reversing their ± labels, and the two z labels. Thus the ranks are \(2+2+0+3\cdot1=7\). The z translation is even under the swap, unlike the z volume difference.

**[PROVED]** If using the legacy \(d_+,d_-\) basis, its cyclic entries are \((d_+,-d_+/2+d_-,-d_+/2-d_-)\). The mirror and e48 distinguished faces are unique by type. On e8 use the distinguished z-family by cell labels, equivalently the F2 reference normal with largest absolute z component. Under \(D_{4h}\) the induced signed action in lines 1660–1829 is correct if the incidence lookup is exact. \(C_3\) can change the distinguished face, giving an invertible basis change. It need not be orthogonal for Euclidean \(d_\pm\) coefficients. Congruence of both forms suffices. Exact integer projection of redundant cyclic components, followed by elimination of dependencies, avoids that choice entirely.

**[OPEN]** In lines 1560–1640 and 1876–1920, rounded mod-2 centroids and midpoints, checks of valence, involutions, approximate matrix equivariance and approximate volume leaks establish neither exact patch incidence nor invariance of all cross-block entries. Small off-block errors cannot just be dropped in an inertia proof. The stamped face-center key is more appropriate than the code comment about unique pairs. Exact formal stamping with identical local tensors for every image makes symmetry an identity. Alternatively restrict the comparison to each **continuum** sector, verifying directly that its interpolants are in the tested discrete sector.

## 8. Code and certificate findings

### 8.1. Reference coefficients and geometry

**[MEASURED]** The v1 JSON reports 61,440 triangles, 93,056 DOFs, \(a_{\min}\ge .39727,\ k\le .000406949\), three negative pivots with multiplicity and minimum transformed Gershgorin margin about .999999986. These are historical outputs. The last number measures conditioning after normalization by the proposed eigendecomposition. It is not a continuum spectral gap.

**[OPEN]** `s21_gate20b_certify_stability.py` lines 160–180, 312–500, 1398ff and 2140ff consume the former true-surface estimates or require their PASS. Those estimates do not follow by substituting \(r_{\rm exist}\). The old one-sided caps cannot all be reused on a new center without proving their sign hypotheses on that center. Sections 3–6 replace this entire inference.

**[PROVED]** The intended side ordering in lines 212–230 is e12 on the right of F1, e48a on the left, e48b reversed on top, e24 on the right of F2, e8 on its left and F2's e48 reversed on top. F3 uses e12 on top and e24 on the right. Coons edge identities are exact when adjacent values are joined and each boundary curve is used in a common parameter. The curved-side helper reverses coefficient parity and derivative parity correctly. An intersection of two valid enclosures of the *same* coefficient can tighten it.

**[OPEN]** The old half-knot construction at line 2165 stores binary64 \(x\) and rounded \(1-x\). For instance the exact binary64 values at .012 and .988 do not sum to 1. Segment-by-segment reversal of local coordinates is possible if its physical parameter, derivative scale and corners are used consistently. It does not prove exact global reversal. The K4 tightening loop at lines 232–308 needs ordered subinterval coverage, the same branch and quantity as K2, and a nonempty intersection assertion. In particular a K2 curve enclosure over a crossing is not a joint-root continuation proof. In `s21_gate20a2b_certify_inverse.py` lines 368–666, the unit-cell Taylor rescaling and zero-endpoint FTC estimate are algebraically valid. The terminal derivative padding, matching every branch and all knot transitions require independent justification. For the tip FTC step at lines 682–890 integrate only on paths where the Hessian bound holds. A straight tip segment of a curved sector need not stay inside it. One safe replacement follows a straightened polar ray of §4, speed at most \(1+.05\), to bound slope drift by \(1.05(.23)s^{.64}/.64\).

**[OPEN]** Distances from coordinate boxes and lower speeds in the Python file use ordinary `mp.mpf` endpoint arithmetic in several places, including lines 430, 615, 854, 1097 and 1206. Rounding a lower difference to nearest then wrapping it as a singleton interval is not outward arithmetic in general. Endpoint differences that happen to be exact require an exactness proof. Handle all endpoint extraction with directed bounds, especially minima over boxes, and check the distance to **all** tips or prove reflection reduction. The old interior \(A^2\) clamping uses additional archived bounds. For C1's clipped \(d\) one must explicitly use \(\min(.14,d_{\rm lower})\), not an unclipped distance.

**[PROVED]** In `s20v2_coons_fem_iv.c` lines 38–458 the intended formula with \(B=D\Phi_{\rm planar}\) is \(g=B^T(I+\nabla h\nabla h^T)B,\ J=|\det B|\sqrt{1+|\nabla h|^2},\ G=\operatorname{adj}g/J\). The metric minorant tests the lower eigenvalue of \(L^{-1}GL^{-T}\) with a fixed pilot \(G_c=LL^T\). The corresponding Python helper lines 892–965 uses the inverse Cholesky, not its transpose on points. These formulas, the triangle gradients, and the factors of two in the dormant \(K=2\) calculation \((\mathrm{tr}A)^2-2\det A\) check out. In 20B the active bulk mask 2 uses \(K=1\), so curvature needs its separate bound. Positive local determinant must be supplemented by simple degree-one boundary and consistent patch coverage to justify a global inverse.

**[OPEN]** The C adaptive split at lines 394–395 drops midpoint radii separately for local \((\xi,\eta)\) and global \((s,t)\) coordinates. With thirds as initial subdivisions the two chosen dyadics need not be an exact affine pair. Within either coordinate chart alone a shared split point is fine. The proof obligation is simultaneous coverage of the **linked** coordinates by the same Taylor variable. Carry an exact dyadic local split and regenerate the global ball from that variable. The fixed 512-entry stack checks child pushes, without a generic initial \(n_{\rm sub}^2\) guard (the caller's 3 is safe). Allocation, pthread creation, stack-size and join failures must fail closed. An unstarted lane could otherwise leave sentinel extrema or unwritten outputs. This is an audit of the proof path, with no evidence that a particular historical thread failed.

**[PROVED]** In the K2 code lines 522–1122, projected conormal contraction of the graph Hessian divides by \(\sqrt{1+|\nabla h|^2}\). The divided Taylor coefficients require factors \(2,1,2\) in \(h_{uu},h_{uv},h_{vv}\) before the two mixed contractions. The mirror sign test uses \(\eta\cdot(-R_xN)\) with \(R_x\) reflection and the corresponding \(-\sigma\kappa/\sqrt3\). The e48 order is \(A=1b,\ B=2,\ C=-1a\), with the last normal and curvature negated, and sign from \(\eta_A\cdot N_B\). Thus K2 output pairs at offsets 0,2,4 correspond to 1b,2,1a. The additional Python sign reversal is for the subtracted HMRR convention. The F3 factor 2 in lines 1248–1261 is required. No algebraic sign reversal is indicated.

**[OPEN]** A normal crossed with the unshifted intersection tangent is not automatically the graph conormal of the F2 foot at an e48 gap. Compute each conormal from its own lifted boundary path as in §3. Conditional on branch inclusion, derivative nondegeneracy, correct Taylor remainders and local segment matching, the mirror implicit solves and the two-equation e48 solve have the expected dimensions. No validation of the entire inherited double-double library follows from these formulas. Reusing welded C1 continuations is simpler.

**[PROVED]** The mass, signed Simpson, positive Jensen, two Young drains and \(J_m^2/J_-,d_J^2/J_-\) accumulation at lines 1125–1374 agree with §§5–6. Dropping an available positive edge costs only sharpness. The old rank update uses an extra outward radius per nonzero sum, including the second update. Its correctness still requires the intended finite round-to-nearest arithmetic and outward conversions. The threshold transform at lines 1980–2002 correctly inverts \(\lambda/(1+k_{\rm eff}\lambda)\) for a positive denominator. The actual volume shift must now include \(j\).

### 8.2. Inertia

**[PROVED]** The exercised routine in `interval_ldlt.c` lines 1–247 is a congruence proof. With a finite symmetric midpoint and nonnegative symmetric radii, take any finite square dyadic proposal \(R\). Under exact directed IEEE operations the lower product \(-\operatorname{up}((-x)y)\) and lower sum by sign reversal are valid. First bound \(A_mR\) and add both signs of \(A_r|R|\), then multiply the interval by \(R^T\) with sign-dependent endpoints. If every diagonal interval lies farther from zero than its upward row sum of off-diagonal absolute maxima, scaling all off-diagonals from 1 to 0 keeps every symmetric member nonsingular. In particular \(R\) is invertible automatically. Sylvester's law gives exactly the count of negative diagonal intervals. Neither the floating eigenvectors nor their normalization needs an accuracy theorem.

**[OPEN]** The compiler barriers and addition smoke test do not establish every directed operation, gradual underflow, absence of reassociation, or safe intermediate range. The off-diagonal ternary maximum can suppress a NaN in its second operand. Explicitly reject all nonfinite or unordered intermediates and bad exception flags. Check return codes, thread-local environments, binary provenance beyond mtime, no fast math, no contraction, strict rounding and subnormal behavior including multiplication. Python validation must not disappear under optimization. These are conditions on a hardware proof. The exact sparse route in §10 removes this numerical trust boundary.

### 8.3. Alternative cutoff

**[PROVED]** [attack5](../attack5_regular_comparison_form_bound.py) lines 54–124 has the correct flat-sector radial divergence and angular sign. Its edge argument controls the **inner half** radius using a factor 2, then needs a separate bounded treatment of the outer half. The comparison \(r^{t-2}\le R^{2-t}r^{2t-4}\) is valid for \(t<2\). On curved sectors radial flux on a moving boundary does not vanish without straightening. Two stages of Young estimates place a large mass cost on the entire disk. The annular estimate localizes that cost away from the corner cell and keeps signed non-cap edges. Neither estimate uniformly dominates for all radii and test functions. The latter fits this pencil directly.

## 9. Goal A kernel and full-ball uniqueness

**[PROVED]** The angle row must be unprojected before using Green's formula. The endpoint preprocessing of [the core lemma §2.1](../core_lemma_h52_dtn_audit.md) is used in split coordinates. The continuous rows subtract linear interpolation in arclength of all raw endpoint values and the five projected endpoint coordinates are kept separately. For the locked tetrahedron the seven raw equivariant angle components have five-dimensional differential image. For outgoing rays \(r_i\) this follows by differentiating
\[
 \cos\angle_i(j,k)=
 \frac{g_{jk}-g_{ij}g_{ik}}{\sqrt{(1-g_{ij}^2)(1-g_{ik}^2)}},\qquad g_{ij}=r_i\cdot r_j .
\]
At \(g_{ij}=-1/3\) the three relevant rows in each triangle are, up to order and scale, diagonal 1 and off-diagonal \(1/2\), an invertible system. Zero angle derivative implies zero Gram derivative, hence a common infinitesimal rotation since the rays span and the derivative respects their sole linear relation. Equivariantly this leaves ranks \(3,1,1\) at A, U, D. The five axes in [the C2 tip construction](../cert/c2_unified_design_and_tails.py) lines 1517–1610 are Gram–Schmidt on proposals projected into the actual image columns, with nonsingularity verified. No conclusion of exact vanishing is drawn simply from a small Gram defect.

**[PROVED]** The actual labeled regular star differs by a rotation commuting with its site stabilizer, since the stabilizer induces the same permutation on spanning rays. The scalar angle coordinates (differences of rotations or equivalent oriented dihedral angles) are invariant under this common rotation. The admissible transverse directions at the ends are still all the equivariant ones, by the fixed gauges and strict transversality. Therefore the differential image at the zero is the same endpoint subspace. A zero projected output makes its endpoint component zero there, and then the full subtracted linear interpolant vanishes. On e8 the angle law is automatic by the threefold symmetry. This proves the linearized physical angle equation on every open arc.

**[CONDITIONAL] The kernel theorem assuming coercivity in the invariant volume sector.**

1. **[PROVED]** Let \(D\mathcal F(u^*)V=0\) and write \(W\) for its material velocity, \(\phi=W\cdot n\). On a flat face the velocity is planar so \(\phi=0\).
2. **[PROVED]** Incidence gives cyclic compatibility. The one symmetric volume row kills both volume orbits by conservation of total volume. Also \(\nabla\phi=(DW)^T n|_{T\Sigma}-A W^\top\in L^4\).
3. **[PROVED]** Differentiating \(h=-\Delta p\) gives \((-\Delta-|A|^2)\phi=\delta\Delta p\) since the tangential transport of \(h\) vanishes.
4. **[PROVED]** Linearized balance means the three normal rotation rates \(\dot n_i\cdot\eta_i=-\partial_{\eta_i}\phi_i-\kappa_i\beta_i+\omega\alpha\) agree. Indeed differentiating the three fixed pairwise angles cancels exactly the three pairwise differences of these rates.
5. **[PROVED]** The zero-sum calculation in §2 gives \(\sum_i(\partial_{\eta_i}\phi_i+q_i\phi_i)\phi_i=0\).
6. **[PROVED]** Green's identity on the excisions gives \(Q_*(\phi)=\sum_b\delta p_b\,\mathcal C_{*,b}\phi=0\). The 46 collar sums tend to zero by §2 with \(F=\nabla\phi\) and bounded test \(\phi\).
7. **[PROVED]** Inversion fixes this equivariant field and sends the translation field of \(a\) to that of \(-a\), with the correct normal orientation action on both. Unitarity implies exact mass orthogonality. A trivial intersection alone would not imply this.
8. **[CONDITIONAL]** Coercivity gives \(\phi=0\). In fact the first block alone, with budget zero, would suffice for this conclusion.
9. **[PROVED]** A common tangential velocity at each junction is parallel to its edge and vanishes at a vertex with distinct incident rays. Thus the vertex motions vanish, followed by all remaining gauged edge motions and the minimum-norm planar lift, as detailed below.
10. **[PROVED]** The remaining vertical fields are zero by \(n\cdot N_{i0}\ne0\), and the F1 scalar equation forces the sole pressure difference to vanish. This proves injectivity under step 8.

**[PROVED]** For step 9, [the material coordinates](../p4a_explicit_Q_and_compact_K_spec.md) give \(w_{12}=(0,t a_y,a_z)+e_z q_{12}\), \(w_{24}=ta+F_{24}q_{24}\), \(w_{48}=(1-t)a+tu+F_{48}q_{48}\), \(w_8=tu\). With \(a=u=0\), the first free vector is vertical while the e12 tangent has nonzero y component. The others are perpendicular to their fixed chords in the mirror or ambient space. The chord tangential component stays positive. For e24 and e48 the projected chord length is at least \(.98\cos(.10)\) times length by tangent integration. Its dot with the projected unit-spatial-speed tangent in spatial chord units exceeds \(.98^2\cos^2(.10)\). The missing normal-coordinate product costs at most \(.175^2/.97\) by arclength comparison. The \(2r\) drift cannot change the sign. Thus no free edge coordinate survives. Since the planar extension is the unique linear minimum-norm lift, zero trace and jets imply zero planar motion. This last assertion would fail with arbitrary free reparametrizations.

**[PROVED]** Put \(L=D\mathcal F(\tilde u),\ S=D\mathcal F(u^*),\ E=S-L\). The certified right inverse \(LR=I\) satisfies \(\|R\|\le5947\). Then \(\rho=\|ER\|\le1629\cdot5947\,r\le .436197876758\), so \(R_*=R(I+ER)^{-1}\) is a right inverse of \(S\), \(\|R_*\|<10549\). This surjectivity holds before step 8.

**[CONDITIONAL]** Once \(S\) is injective, \(R_*=S^{-1}\). The reverse bound is \(\|E S^{-1}\|\le\rho/(1-\rho)<.774\), **not** just \(\rho\). Therefore \(L=(I-E S^{-1})S\) is invertible and \(L^{-1}=R\) recovers the sharper 5947. Equivalently a vector \(x\in\ker L\) would give \(x-R_*Sx\in\ker S\) with \(R_*Sx\in\operatorname{ran}R\), forcing \(x=0\). For two zeros in the closed radius \(10^{-7}\) ball about \(\tilde u\), integrate \(D\mathcal F-L\) along the segment and apply this inverse. Their distance is bounded by \(5947\cdot1629\cdot10^{-7}=.9687663\) times itself, hence is zero. This uses the derivative Lipschitz guard on that whole convex ball.

## 10. Certification blueprint for B2

**[CONDITIONAL]** The following procedure would turn the remaining finite conditions into a proof. A floating-point pilot may suggest refinements, pivots and change-of-basis matrices. The verifier should accept only inequalities on independently reconstructed quantities.

1. **[OPEN] Inputs.** Check the master and transitive hashes and rebuild the common-knot P4-C height and C1.1 continuations with python-flint Arb at 224 bits or higher. Pin real inputs by limb sums and exact knot formulas. Record versions, the actual precision of each worker and the hash of every enclosure producer. Reject NaNs, nonfinite balls, unproved comparisons and inconsistent subdivisions. Use explicit exceptions or reject optimized execution.
2. **[OPEN] Charts.** Take the welded option in §3.1. Use exact rational mesh knots \(t_i\), \(t_{N-i}=1-t_i\). Use the patch corner order in §7 and grading in §11, straight seam coordinates and joined C1 side curves. On a unit square use \(\Phi=(1-t)B(s)+tT(s)+(1-s)L(t)+sR(t)-\sum_{i,j}l_i(s)l_j(t)P_{ij}\) with \(l_0=1-x,l_1=x\). On F3 use §3.2's planar curves for this reference mesh. Prove the prescribed simple boundary once. Enclose determinant with fixed nonzero sign on the closed square, also at terminal edges using the C1 one-sided tangent enclosures. Then degree one up to orientation and local invertibility give a bijection. Compact derivative bounds in both directions give bi-Lipschitz transport on the star patches or by finite local charts.
3. **[OPEN] Cell bounds.** Use an exact subdivision tree in local reference coordinates and affine images of its endpoints. Hull all ramp regimes on crossing subboxes or split with overlaps. Carry C1 Taylor remainders for the curve value, derivative and first graph jets, discontinuity-free at the shared roots. Near tips use the polar slope drift in §8 and exact angular limits, without evaluating a singular Hessian at zero. Compute \(G,J\) as in §8.1. Choose a dyadic SPD pilot \(G_c\) at the center, use a dyadic lower \(\ell\) and verify positive principal minors of \(G-\ell G_c\) on all children. Obtain the transformed diameter squared directly as \(\max_{\rm edges}d^TG_c^{-1}d\). Record bounds on \(J\), the lower determinant and all lower tip distances. Enclose by subboxes then take the min or max over the parent **before** applying §5. Refine boxes where the mass variation dominates.
4. **[OPEN] Potentials.** Use the rational knots, disk-cell allocation, \(b=.085\) and \(\delta=.35\) of §11. Choose a dyadic upper \(a\) by the corner-cell test of §4 with \(0<a<b\). Charge §4 with this split and positive dyadic \(\eta\) near the positive root of \(\eta^2-c_g(.27)L_{.64}\eta/.84-c_g(.27)^2L_{1.28}=0\). For tighter estimates \(z\) in the metric and area factors can be replaced by \(\sqrt{1+.175^2}\) on curved sheets. Use \(.23^2\min(.14,d_{\rm lower})^{-.72}\) off corner cells, or a tighter rigorous upper bound by direct evaluation. For regular Robin terms subdivide the whole physical parameter interval at C1 knots, enclose all shifted feet, conormals and Hessians including the weld and the common speed. Determine the cycle sign by a strict interval dot product with margin greater than the normal and conormal drift (the latter follows from §3.5 and \(\eta=Pb\)). Apply Jensen only when a positive infimum is proved. If the sign straddles zero the negative part still has a valid upper bound. Include all F3 edges. Refine Taylor boxes before changing the mesh.
5. **[OPEN] Discretization.** Freeze admissible bounds as exact outward dyadics or rationals, then build §5's rational local matrices, \(A_p,\Gamma,D_v\), exactly. Use \(J_m\) defined from those very endpoints. Cap and ordinary signs, triangle ordering, diagonal choices and the local stiffness tensor must be transported identically to all images. Require \(J_->0,\ a_K>0\), correct edge-mean maps under parameter reversal and positive definite mass on independent coordinates. Record maximal \(k\), every sector parameter and all budgets.
6. **[OPEN] Topology.** Instantiate the formal side indices of `characters()`, merging corresponding seam entries and retaining the signed zero-sum plane per triple. Give every interior side a local triangle pair and every boundary side an exact oriented integer segment index. Verify two or three occurrences with the expected labels. Use the action on oriented face slots with the incidence equations imposed. Form raw integer columns by character summation over 16 group elements, skipping zero projections. Check independence on each orbit by exact elimination and completeness against §7. With \(d_\pm\) one column per contributing signed orbit suffices. Normalization is unnecessary. Verify volume vectors by exact permutation. Inactive volumes require no penalty.
7. **[OPEN] Matrix proof.** In block coordinates let \(W\) have columns \(\sqrt{A_p}\,c_p\), formed directly from unnormalized integrals. For the chosen rational \(\lambda\), certify
\[
 {\cal A}=\begin{pmatrix}
 K_h-\lambda M_h&W\\ W^T&-\operatorname{diag}(A_p/P)
 \end{pmatrix},\qquad n_-({\cal A})\le b_B+r_{\rm vol}.
\]
8. **[OPEN] Replay.** Serialize exact integer labels, rational interval endpoints, local bounds, sparse matrix hashes, permutations, factorizations, minimum residual margins and the scalar result of §6. Reconstruct from source in a clean process, recompute the scalar inequalities using the actual per-block data, and print a conclusive status only if all eight tests pass. Keep a separate invariant-sector status for §9.

**[PROVED]** The Schur complement of the lower diagonal block in step 7 is exactly \(K_h-\lambda M_h+P\sum c_pc_p^T\). Thus the augmented count includes precisely \(r_{\rm vol}\) extra negative eigenvalues. This avoids dense rank updates and square roots.

**[PROVED]** An efficient sufficient certificate is a sparse one-sided factorization. Propose a symmetric permutation \(S\), a small positive rational shift \(s\) and an approximate sparse \(LDL^T\) of \(S{\cal A}S^T-sI\). Freeze \(L,D\) as dyadics, \(D\) symmetric with blocks of size 1 or 2. Recompute
\[
 H=S{\cal A}S^T-LDL^T,\qquad
 H_{ii}-\sum_{j\ne i}|H_{ij}|>0
\]
by exact integer products at common scales or outward Arb. Include all fill entries by enumerating Cartesian products of the supports of each pivot block, **including positions absent from the original matrix**. Verify block signs by exact traces and determinants. Positive row margins imply \(H\succ0\), whence \(n_-({\cal A})\le n_-(LDL^T)\le n_-(D)\). Even a singular proposal cannot invalidate this one-sided test. No lower bound on a conditioning number is required. Failure can be handled by more precise factors, a different shift or a direct verified block elimination. A dense 224-bit replay of the congruence in §8.2 is a mathematically valid fallback.

## 11. Numerical pilot and recommended B2 parameters

**[MEASURED]** I built a fresh numerical comparison on 96,000 triangles and 145,120 coupled DOFs. I used the v1 reference side and Coons routines as numerical evaluators in disposable scratch, rebuilt their library there, removed all true-surface perturbations, sign extrapolation and old coefficient clamps, and did not load the former 20A-2C certificate. The pilot used the old **preweld** geometry, including old surrogate-only tip FTC constants and midpoint matching. This anticipates the scale of the rebuilt coefficients. It does not enclose the welded pencil. The shipped checker recomputes the exact scalar bridge, group dimensions and projections from rounded pilot summaries. It does not reconstruct those trial matrices.

**[MEASURED]** The first graded trial with first knot .00075 and a later step .09 failed. A broad K2 enclosure initially obscured the problem. With sampled regular coefficients the F1 left boundary triangle at (0,6) still spent 1.1277 of a unit gradient budget on the Robin term alone. The issue was the ratio of transformed diameter squared to parameter area. The successful half-knot list was
\[
 (0,.006,.018,.038,.066,.11,.166,.23,.312,.405,.5).
\]
Reflect in .5. Use diagonals 00–11 except at the two grid squares \((0,N-1),(N-1,0)\), where the diagonal is 10–01. The pilot used the legacy degree 6, three subdivisions per direction on curved bulk cells, 2 by 2 tip FTC regions and eight subdivisions per direction on F3. For regular boundary ranges I sampled 33 equally spaced parameter nodes per noncorner interval using K2 on radii \(10^{-10}\), padding the hull of the signed curved coefficients by .003 in the base case and .023 in the stress case. The mirror formula doubles those pads on F3. The unsampled gaps are **not certified**. I used \(.23^2d^{-.72}\) on curved noncorner cells with clipped distances, the §5 splits and all-sign \(.27s^{-.36}\) on every tip. No estimate for the perturbation of a singular leading coefficient was supplied to this calculation.

**[MEASURED]** A first rectangular allocation of 6 by 6 curved and 8 by 8 flat cells with fence radii and \(\delta=.65\) gave a minimum next crossing near .683. Rectangular overcharging was substantial, especially at F2 c2 with outer radius .02314 and annular coefficient about 100. The recommended pilot instead uses **physical disks in the planar charts**, \(b=.085,\ \delta=.35\), with \(\eta\) chosen as in §10. The pilot values below are rounded for reporting, not directed enclosures.

| [MEASURED] tip | \(a\) | \(\eta_c\) | \(V_c\) |
|---|---:|---:|---:|
| F1 c0 | .00651 | .3795 | 9.9 |
| F1 c1 | .00355 | .2990 | 6.7 |
| F1 c2 | .00297 | .2775 | 5.9 |
| F2 c0 | .00598 | .3675 | 9.3 |
| F2 c1 | .00333 | .2910 | 6.4 |
| F2 c2 | .00294 | .2764 | 5.9 |
| F3 c0 | .00487 | .3286 | 8.2 |
| F3 c1 | .00384 | .2988 | 7.0 |

**[PROVED]** For this preferred variant of §10 step 4, charge each outer-disk cost on every closed cell whose certified lower distance to the relevant tip is \(\le b\). Test **all** tips with symmetry images or prove the symmetry reduction. No enclosing rectangle or fence is needed for this variant. For a box meeting several disk tests take the maximum of the corresponding gradient costs and the maximum of the annular mass costs, since the actual disks are disjoint pointwise. On the designated corner cell omit the annular mass only after verifying containment in its own inner disk, and disjointness from all other outer disks. Include the gradient cost on that cell. This rule applies unchanged to half sectors at symmetry cuts.

**[MEASURED]** The disk run gave \(a_{\min}\simeq .3260\) (.3230 under stress) and \(k\simeq .0002548614\). In the first two blocks \(\Gamma\simeq2.1366224,\ D_v\simeq .0025599631\), in the fourth \(\Gamma\simeq1.069615,\ D_v\simeq .001336998\), and both vanish elsewhere. I assembled each normalized projected sparse pencil, augmented by normalized volume rows with diagonal \(-I/24\), using symmetric minimum-degree ordering and no equilibration or numerical pivot threshold. The row and column permutations agreed. I checked finite entries and factors and bisected over \([-5,12]\) for 14 steps by signs of the upper triangular pivots. The following are rounded lower endpoints of the next-crossing search intervals. The inertia counts at 1.5 are after eliminating the auxiliary rows.

| [MEASURED] block | base | stress | count at 1.5 in both | \(L\) entries under stress |
|---|---:|---:|---:|---:|
| +++,+ |7.607|7.489|0|120687|
| +++,- |5.978|5.838|0|120106|
| ++-,+ |1.818|1.619|1|139314|
| ++-,- |1.820|1.688|0|147603|
| --+,+ |2.371|2.201|0|163492|
| --+,- |2.160|2.002|0|163552|
| ---,+ |8.062|7.931|0|193034|
| ---,- |8.062|7.931|0|192974|

**[MEASURED]** A second pass on the **stress** matrices tested the sparse proof mechanism itself. I symmetrized the pilot matrices, quantized to multiples of \(2^{-80}\), took a pilot factorization with shift \(2^{-22}\), rounded the unit lower factor and diagonal to the same grid and recomputed every lower-triangular residual entry in integers at scale \(2^{240}\). The smallest diagonal-minus-radius exceeded \(2^{-23}\) in all eight blocks (observed minimum about \(2.38418\,10^{-7}\)). The factor negative counts were \(2,2,1,1,0,0,0,0\). This checks the proposed arithmetic on dyadic **pilot matrices only**. The exact check used the same normalized columns and normalized auxiliary rows as the numerical run. In §10 the unnormalized rational version is congruent before any rounding. Rounding an unverified coefficient to a dyadic cannot establish a continuum lower bound. In B2 rational local bounds and exact assembly must precede factor verification.

**[MEASURED]** Applying §6 separately to the rounded pilot summaries predicts a transferred gap around 1.745 and \(c_0\) around .003717 in the base calculation, about 1.612 and .003436 in the stress calculation. Even the stress next crossing leaves about .12 above the proposed 1.5 threshold. The uniform envelope deliberately uses the worst mass penalty even on blocks with no volume modes. The scalar bridge is small relative to these margins.

**[OPEN]** The outstanding numerical theorem is precisely the 224-bit welded chart and signed regular-edge enclosure, rational local bounds, formal assembly and eight negative-index upper bounds in §10. The invariant first block can be completed independently for the uniqueness implication. The other seven and their cyclic copies are needed for unrestricted stability. Until that replay, neither the projected gap nor Goal A full-ball uniqueness is certified.
