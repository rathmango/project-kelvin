# P8-B · A certifier for the welded center and the 797 preimages

[Executable pilot](verify_p8b_interval_pilot.py) · [results including hashes and timings](p8b_pilot_results.json) · [P4-B](p4b_nonlinear_lipschitz_and_guards.md) · [P4-C](p4c_smooth_center_and_continuum_M.md) · [P6-A](p6a_actual_charts_audit.md) · [P7-A](p7a_decoupled_slepian_theorem.md) · [P7-B](p7b_full_span_preimage_closure.md)

## Decision and scope

**[PROVED]** For the locked P4-C definition the new 224-bit test covers the **entire e24**. Its spatial length lies in \([.4154769,.4169540]\) and its planar tangent deviation from the projected chord is below .044890 radians. The quadratic chart test covers \(x\le-40,\ 0\le y\le.1\) at D, including the boundary. There \(|E|_F/y^2<.000190,\ |b|/y<.000776\). The full D sector at \(u\le-25\) admits a continuous low-band trial with a curved strong residual below .000829 and a smoothly localized angle residual below .000347. Sections 2, 4 and 7 give the proofs and exact qualifications.

**[MEASURED]** The recorded run took about 7.6 s. A continuous synthesis test uses the degree-zero normalized real 24 fiber of the ambient polynomial space. It checks the bulk and boundary cancellations independently. The sector estimates apply uniformly to unit 24 inputs, including active combinations. No fitted P8-A data were used.

**[CONDITIONAL]** Start with **quadratic, width .90**. For the exact P7-A projection and its specified guard vector this gives rank \(7(113)+6=797,\ \beta<.170458,\ b_{\rm har}<85.686\). At \(z_*=60,h_*=.15\) it gives \(M<5739\), allowing \(\eta<9.3191\,10^{-12}\) at \(L_{\mathcal L}=1629\). The cubic fallback gives .113251, 85.679 and 5464 respectively. Quadratic reduces the data needed to *define* a strip. It still needs higher derivatives to *certify* that strip.

**[OPEN]** The remaining faces, chart guards, center residual, exact active projector match and finite Grams have no end-to-end enclosure in this work. There is no measured sub-hour certificate. Even the archived narrower 106-bit job took 4,703.51 s. The specifications below make the failure conditions explicit. They do not assert that every proposed guard passes. The P5-B index, trace-space and abstract incidence hypotheses remain independent mathematical obligations.

## 1. Arithmetic and replay

~~~sh
/Users/mingyu/project-kelvin/.venv/bin/python -B research_v2/verify_p8b_interval_pilot.py
~~~

**[MEASURED]** Apple M5 Pro, 18 CPUs, 48 GiB, Apple clang 21.0.0. The requested Python 3.10.21 had mpmath 1.3.0, NumPy 2.2.6 with Accelerate, and no importable flint. The driver calls the existing exact algebra in that interpreter. It passes integer mantissas and exponents through a pipe to a cached uv CPython 3.13.15 with python-flint 0.9.0 if necessary. It installs nothing. A native python-flint installation in the requested interpreter also works as the backend. Both precisions are 224 bits. For 10,000 evaluations of \(\exp(x)\sin(x)/(1+x^2)\) at \(x=.43\), the recorded times were .225 and .00541 s respectively, about 42×. This ratio depends on the expression. The JSON uses exterior binary64 endpoints for readability, with strict interval comparisons before conversion. Working precision and enclosure width are separate.

| Existing code | What carries forward | Limit |
|---|---|---|
| [dd_iv_core.h](../experiments/scripts/dd_iv_core.h) | TwoSum, guarded FMA, explicit radius budgets, runtime rounding tests | 106-bit midpoint, unsuitable by itself for a ≥169-bit arithmetic requirement |
| [s20v2_t2d_tm.h](../experiments/scripts/s20v2_t2d_tm.h) | one/two-dimensional Taylor models, separate nilpotent spatial jets through 4, exact polynomial moments | port scalar and remainder operations to Arb or verified longer expansions |
| [S20v2 driver](../experiments/scripts/s20v2_gate20a2a_certify_surrogate.py) and [C evaluator](../experiments/scripts/s20v2_gate20a2a_iv_core.c) | exact low modes, interval linear inclusion, site symmetry, locked rays, rotated scalar graph solves, shifted Chebyshev, common knot logic | mixed precision and an earlier geometry. Replay hypotheses before transfer |
| [d16_ring_qd_core.c](../experiments/scripts/d16_ring_qd_core.c) | RECT48 and ring packing, coordinates, point predictors | QD point arithmetic, rounded comparisons and independently formed knots supply no interval proof |

**[PROVED] Arithmetic contract.** Bind the two SHA-256 inputs and the archived certificate as in the executable. Read the dyadic limbs without decimal or binary64 summation. Reconstruct the low algebraic coefficients with `build_exact_ltps_iv` and use the exact site images of the independent sectors. The pilot reruns this at 224 bits. Use outward Arb/Acb at 192–256 bits or higher for the real/complex layer. Raise precision when radius diagnostics show loss after cancellation. The named binary ring parameters must also enter a portable manifest as hex, including the rotations. For the current run the pilot uses the host ring spec and checks its F2 constants.

For production record each face/side, coordinate patch, dyadic address, incident formula IDs, inclusions, derivative and integral witnesses, actual arithmetic precision, input hashes and upper/lower totals. Split the largest normalized side, ties by coordinate then left child first. A nonfinite value, missed overlap, zero-straddling denominator, exhausted budget or non-strict comparison is a rejection. A replay must verify the tree partitions its parent including boundary slivers. Archive dependence on earlier theorems separately from the box data. No sampling or convergence heuristic is an acceptance condition.

## 2. C1.1 · Branches, knots, arclength and tips

### Live mirror proof

**[PROVED]** Use the F2 frame of S20v2. Put \(D=(0,1/2,1), A=(0,b_k,a_k)\), with planar coordinates \((u_D,0),(u_A,v_A)\). On the mirror solve
\[
 f=h_2(u,v)+\sqrt3\,u+\sqrt2\,v-\sqrt6/2=0,\qquad 0\le v\le v_A .
\]
This sign follows from the negative x component of \(N_{20}\). Both tips satisfy it by their exact coordinates. Along the proved decreasing branch \(u\ge u_A>.45\). The axial support \(|u|<.08\) and the open e48 correction \(0<u<u_A\) are absent, so the branch belongs to the exact weld.

Every base corner uses the tangent graph \(W=\sum c r^n(\log r)^p\theta^q\{\cos,\sin\}(m\theta)\) with \(n,m\in\mathbb Z+\nu_2\mathbb Z,\ \nu_2=\pi/\alpha,\ \alpha=\arccos(-1/3)\). With \(P\) projecting the two tangent axes, \(M=P^{-1},\ \gamma=M n_{\rm P}\), solve \(w=W(M\Delta-\gamma w)\). Then \(h=h_0-(n_{\rm P}\cdot\Delta)/(n\cdot N_0)+w/(n\cdot N_0)\). `Frame.chart` tests a uniform fixed-point inclusion using the midpoint defect, the argument ranges and the interval derivative \(-DW\gamma\). It also tests contraction on the hull to zero. The midpoint correction is enclosed by the scalar mean value denominator \(1+DW\gamma\). The two first derivatives follow by the same denominator. The evaluator separates radial and angular factors, translates **all** RECT48 and ring monomials before evaluating them and handles saturation by monotone endpoint values and a derivative hull including zero.

For a closed parameter box \(V\), center \(v_c\), trial tube \(U\) about \(u_c\), and point \(B=1/\operatorname{mid}f_u\), test
\[
 u_c-B[f_c+f_v(U,V)(V-v_c)]+(1-Bf_u(U,V))(U-u_c)\Subset U,\quad
 |1-Bf_u|<1 .
\]
This gives existence and uniqueness at every parameter. The endpoint enclosure from the mean value equation is intersected with the integrated slope range. The preceding root must lie in the next uniqueness tube. At the shared point each continuing auxiliary root enclosure must fit one of the two chart uniqueness domains, and each auxiliary chart has contiguous activation. These tests are stronger than pairwise overlap of candidate boxes. The terminal A solution is identified inside the last tube.

For both ends let \(t=|\Delta v|\le2^{-25}\) and \(\Delta u/\Delta v\in[-1.1,-.5]\). The rotated first coordinate is positive, and \(|M\Delta-\gamma w|<4t<2\,10^{-7}\) for \(|w|\le .01t\). On the entire disk sector bound \(|W|/r\) and each gradient component by summing
\[
 |c|R^{n-1}|\log R|^p\pi^q(n+p+|m|+q),\quad R=2\,10^{-7}.
\]
The monotonicity test is \((n-1)|\log R|>p\). The two sums are below .00002071 and .00001445. This gives contraction and strict invariance of the normal tube. The induced slope range \(-f_v/f_u\) lies strictly inside the proposed sector with \(f_u>0\). Integrating along each extremal ray gives opposite signs and therefore a unique mirror solution up to the limiting vertex. The planar terminal radius is below \(10^{-7}\).

Write \(a=-f_v/f_u,\ a_0=(u_A-u_D)/v_A\). The tested angle is \(|\arctan((a-a_0)/(1+aa_0))|\) with positive denominator. For spatial velocity \(V=(a,1,-\sqrt2-\sqrt3a)\) and oriented spatial chord unit \(c\), integrate the nonnegative excess \(|V\times c|^2/(|V|+V\cdot c)\) by interval range times parameter width. Add the exact chord length once. This avoids loss from integrating the varying longitudinal component. The chord alone exceeds .41538831. The recorded proof used 355 regular boxes, 309 bisections, 1,339 auxiliary joins and two terminal cones. It took 2.40 s. The resulting length interval is sufficient for the pilot guards. Production phase and cancellation work needs much tighter length tables.

### Extension to all branches

**[CONDITIONAL] Algorithm.** For e12 solve \(h_1(u,v)-2u=0,\ |v|\le b_k\), with the F1 half reflected. Check \(u\ge u_{12}\) on the two mirror interiors using monotonicity near the ends and strict offsets elsewhere. For e8 take \(u=0,\ |v|\le v_{22}\) on F2. The axial subtraction cancels the base exactly and the open profile vanishes, hence \(L_8=2v_{22}\). It supplies cap arms, no active angle row. For e48 solve the two F1 graph equations at \(X,CX,\ C(x,y,z)=(z,x,y)\), plus \((X-A)\cdot(U-A)=t|U-A|^2\) with \(U=(s_i,s_i,s_i)\). Use P4-C's
\[
 g=h_2(P_2 X)-H_2 X,\quad G=X+g N_{20}/3 .
\]
Use the same parameter on all copies. Invert projected first coordinates of \(CG,G,G\) on 1a, 1b, 2, respectively. Check the projected derivatives stay away from zero with the appropriate signs, \(|dv/du|<4\), \(v_2\ge v_{22}>.159\) and the plateau/mirror exclusions. Use the discrepancy of the **shifted** foot on F1 and \(-2g/3\) on F2. Use the exact P4-C cone, axial and vertical masks. At each open end line off its vertex the cone factor kills the profile in a neighborhood. Reflection at zero uses parity. These facts give one height and exact incidence.

Use vector Krawczyk on \(x=P(t)+\xi\) with the full range or Taylor enclosure of \(F(P(t),t)\), inverse predictor \(B\), tested \(\|I-BF_x\|<1\) and strict residual inclusion in the correction box. Prove joins by endpoint inclusion in a common uniqueness tube. Solve \(F_x x^{(j)}=-[d^j F/dt^j]_{x^{(j)}=0}\) to order four, and higher only inside single analytic pieces. Apply this also to the projected inversions. Certify all ring preimages for shifted and original feet, the other incident faces, and all switch points of the masks. Isolate simple crossings with interval Newton. At tangencies retain every possible case, subdivide, and charge the entire unresolved thin slab by a range bound.

Generate log endpoints by exact dyadic addition from \(\xi_0,\Delta,\delta\). Use one shared variable on each overlap, including the outer one. The two weights are \(S\) and \(1-S\) with \(S'=630t^4(1-t)^4\). Value and four derivative jets match at each end. Products, the regular implicit inverse and the \(P'=2772t^5(1-t)^5\) weld retain these joins. The next derivative need not match. Never differentiate a Taylor remainder. Propagate spatial divided-power slots separately, as in the existing Taylor kernel.

Integrate speed on each smooth panel by monomial moments plus width times the remainder. Build independent prefix and suffix trees, including the terminal primitive, with a local primitive inside each panel. Invert \(s\) or \(L-s\) by interval Newton with positive speed, choosing the near endpoint. Form \(\rho=s(L-s)/L\) from both primitives. Enclose \(s/r\) by the integrated speed in radius coordinates, or by integrating the scaled expansion termwise. Never form a quotient of two intervals containing zero. Split at clipping and nearest-vertex switches. Accuracy for analytic phases is set by propagating the actual \(L,s\) intervals through \(k\log L\) and the residual rows.

**[CONDITIONAL] Terminal algorithm.** The same series majorant extends to higher derivatives by differentiating before evaluation in polar or Wirtinger coordinates. Subtract the affine ray and pay each \(r^\gamma|\log r|^p\) on the closed terminal range by its endpoint and the stationary value at \(e^{-p/\gamma}\) when present. At each nonzero dyadic shell certify scaled inclusions, with a terminal majorant for the entire remaining interval. Use \(\nu_2-1>.64\). The order \(j\) height slot is scaled by \(r^{j-1-.64}\) for \(j\ge2\). In the curvature residual **collect all canceled modes first** using the locked algebra, including the pressure. Apply the derivative test to the collected numerator. For welded corrections use the P4-C §1.2 disk only at \(s\le10^{-15}\), with its narrower inverse disk .1 and the measured quantities replaced by the proved \(10^4(s^{3.5}+10^{-48}s^{1.9})\) angle majorant. On conical supports the discrepancy and its derivatives have degrees \(4.5-j,2.9-j\), the second with its tiny coefficient. The same terms control the axial correction. This permits explicit radial primitives by differentiation of \(R^\gamma/\gamma\). Cover the intervening \(10^{-15}\) to \(10^{-7}\) by regular interval shells or new bounds. The disk transfer alone does not cover that gap.


## 3. C1.2 · A finite list of acceptance tests

**[CONDITIONAL] Algorithm.** Check the following global tests in the definitions of [P3-A §2](p3a_sharp_tier1_and_K_budget.md). Use Frobenius norms with mixed multiplicities unless an operator norm is specified. A pair denotes F1 and F2 limits.

| Quantity | Test |
|---|---|
| planar area, Faber–Krahn | use \((.44,.305)\) and \(\pi(2.4048)^2/|\Omega|\ge(41,59)\) |
| support, radius about \((-.04,0),(.30,0)\) | at least .24, at most .45 |
| ratio of largest radius to smallest support | \((1.37,1.66)\) |
| openings and frequencies | \(5/3\le\omega\le2,\ \pi/\omega\ge(1.595,1.63)\) |
| angle of unoriented normals, spatial radial speed | at least \(.55\omega\), at most 1.05 |
| \(|p|,\ d^{.36}\kappa_-\) | \((.11,.175),(.11,.045)\) |
| \(d|b_A|,\ d^{.36}|b_A|\) | \((.011,.019),(.024,.050)\) |
| \(d|DA|,\ d^2|Db_A|\) | \((.010,.022),(.006,.009)\) |
| \(d\kappa_-,d|\kappa|,d^2|\kappa'|\) | \((.025,.014),(.028,.023),(.016,.011)\) |
| chord tangent deviation | \(\le.06\) |
| \(d^{.36}|D^2h|,\ d^{1.36}|D^3h|\) | .23, .11 |
| \(d^{.36}|\kappa|,\ d^{1.36}|\kappa'|\) | .13, .10 |
| \(d^{2.36}|D^4h|,d^2|DH|,d^3|D^2H|\) | .25, \(10^{-7},10^{-7}\) |
| graph factor \(W\) | \(\le1.02\) |

Here \(p=Dh,\ A=I/W-pp^t/W^3,\ b_A=\operatorname{div}A,\ d=\min(.14,\operatorname{dist}(y,\mathcal V))\). Compute \(H=A:D^2h\) before bounding derivatives. With planar velocity \(v\), acceleration \(a\) and jerk \(j\), use signed \(\kappa=\sigma\det(v,a)/|v|^3\) and \(\kappa'=\sigma[\det(v,j)/|v|^4-3\det(v,a)(v\cdot a)/|v|^6]\). Enclose both arms at the **same** radius by monotone interval inverses. Compute the opening by oriented atan2 and the line angle by \(\arccos|n_1\cdot n_2|\). Enclose support with the outward unit planar normal.

Replay P4-B's `chord_proof` with the dyadic vertices. Its separation, angular and tangent reductions imply the .70 planar normal strips, \(.96\le d/d_e\le1.30\), and the radial speed bound. With the extra guards they also imply the active length bounds, \(.98\le m\le1,\ 1/2.1\le\rho/d_e,\rho/\ell_s\le1.06\) and \((|m_x|,|\beta_x|,|\beta_{xx}|)\le(.02,.03,.06)\). This does **not** prove the .90 conformal-chart strips. Check the abstract chamber pairing, orientations and supports used in P4-B §5 separately before invoking degree one.

### Chart acceptance

**[CONDITIONAL] Algorithm.** Use the P6-A signs and both reflections. Test the intersection of every earlier guard and the exact decimal vector `p6a_chart_results.json → budget.guards["2/0.9"].assumed`. The following is a transcription in increasing jet order to make the intended P7-A comparison unambiguous.

| P6-A normalized list | Ceilings |
|---|---|
| strip \(E,DE,b,Db,V,DV\), first four divided by \(y^2,y,y,1\) | .007254, .01955, .010903, .03309, .002744, .002228 |
| seven pullback blocks | 1.576, 1.245, 1.661, 1.192, 4.709, 4.995, 1.450 |
| forcing pair | 2.594, 1.428 |
| whole cap pullback, force, \(d/r\) | 3.242, 1.194, 1.161 |
| whole cap scaled metric list | 6.706, 12.98, 6.206, 18.44, .005234, .003190 |
| deep cap pullback, force | 1.203, 1.169 |
| deep scaled metric list | .3832, .9726, .6415, 1.203, \(3.764\,10^{-7},2.678\,10^{-7}\) |
| \(B,\ B_\infty\) | (1.199, .007001, .003273, .004962), 1.199 |
| scaled \(B-B_\infty\) | .01197, .007711, .004968, .003201 |
| repeated \(\ell\) | \(2.952\,10^{-16},2.298\,10^{-15},3.280\,10^{-14},4.738\,10^{-13}\) |
| scaled repeated \(\ell\) | \(1.160\,10^{-20}\) each |
| \(S\), scaled \(S(r/\rho)^{3/2}\) | (.01967, .006381, .007513), (.08598, .05539, .03569) |

The stored bulk list is \((.1991,.2522,.11441,.2427,2.202\,10^{-12},5.885\,10^{-10},1.177)\) with area .5073. In particular **.25 and \(10^{-7}\) alone do not reproduce the padded theorem**. Test the sharper entries or reprice all dependent comparisons. Likewise do not extrapolate the deep list past \(r=e^{-18}\) or the trace differences past \(e^{-17}\). If invoking an earlier split \(X\), require the corresponding additional `p7a_slepian_budget.json → cap_guards[X]` on the enlarged regions.

Use \(M=P_2[\sigma_i\nu_i^tD_iR_c]\) on e48, \(\sigma=(1,1,-1)\) in b,2,a order, and the one-column mirror gauges. Verify nonsingularity by residual inverse inclusion. Form the signed **sum** before division for the common row, retaining \(1/\sqrt3\) for repeated copies. Differentiate \(M^{-1}\) through three, the shape operator through two, including the power factor at the ends. Contract all terms of the tiny common row in one Taylor model. Near zero use the locked normal imbalance and disk derivatives before dividing by \(r^{.64}\). The triple sum cannot be set to zero simply because incidence is exact.

For caps implement the P6-A §3 Hermite formula with \(s=r/(1+r/L)\), \(\rho=r/(1+r/L)^2\), subtracting the limiting affine isometry in the radial jets before summation. Check both side jets symbolically. Test \(\|P^{-1}DF-I\|<1\) with the limiting projection or another fixed invertible reference. Test all cap-pair clearances by bounding each full image in a vertex-centered ball and excluding unrelated sides by projections. For strips check strict chord component of \(F_x/\rho\), consistent signed \(\det DF/\rho^2>0\), endpoint limits and inward orientation. At fixed chord coordinate the signed transverse derivative has constant strict sign, giving injectivity. For adjacent strips enclose the complete angular ranges from the shared vertex after factoring the endpoint scale. For disjoint sides and opposite feet verify one separating direction with strict support intervals on the complete images, or cover pairs by separated subpatches. Include axis 8 and reflections. Check that each strip avoids the rest of the boundary and starts inside it. Low and high bands may overlap. Finite positive Euclidean separation at a shared tip is impossible.

With scale frozen as in P6-A §4 compute \(Z=X(F),\ g=DZ^tDZ,\ G=g^{-1},\ w_2=2/\operatorname{tr}G\) on strips and 1 on caps. Use \(DG=-G(Dg)G,\ E=w_2G-I,\ b=-G DZ^t[(I+E):D^2Z]\) and the scaled squared second fundamental form for \(V\). Compute the seven blocks or the full cap 10 by 10 pullback by implicit differentiation of \(F^{-1}\) through three, symmetric tensor normalization and row weights \(\sqrt{|\det A|}(d/l)^{j-5/2}\). Test each operator bound \(c\) by a verified positive factorization of \(c^2I-B^tB\). Use the two forcing blocks in P6-A §4, including \(Dw_2\). These tests include all angular and radial endpoints by continuity or one-sided enclosures.

## 4. Removing the strip singularity

**[PROVED]** The logistic map is holomorphic before the real/imaginary split. Work with \(a\pm iv=L/(1+\exp(-x\mp iy))\) and \(u=\log(a/(L-a)),R=a(1-a/L)\). Factor \(\sin y=y\,\operatorname{sinc}y\) analytically. Use the exact chart
\[
 F=Y(a)+v N_{\rm P}(a)+\frac{v^2}{2R}M_y A(u)
 +{\bf1}_{j=3}\frac{v^3}{6R^2}M_y C(u).
\]
Here \(A,C\) and the probability kernel \(K\propto(1-t^2)^4,\ |t|\le1\) are exactly those of P6-A. For \(k=a_1+b_1\) derivatives in \((u,y)\), with \(b_1\) depth derivatives, use the integral of \(K(t)(t/4)^{b_1} f^{(k)}(u+ty/4)\) through available order \(l\). Above that order the exact expression is
\[
 (-4/y)^{k-l}\int_{-1}^1 [K(t)(t/4)^{b_1}]^{(k-l)}
 f^{(l)}(u+ty/4)\,dt,\qquad l_A=2,\quad l_C=1 .
\]
The boundary terms vanish. Integrate by exact kernel moments on split t intervals, with a polynomial enclosure of the edge data and an outward integral of the absolute kernel times its remainder. Split at knot preimages or charge all branches on the root bracket.

Use formal powers of depth **before interval substitution**. For the convolution subtract the Taylor polynomial in \(ty/4\) of degree \(l-1\), integrate its known moments exactly and write the residual using \(f^{(l)}\) in integral remainder form. For \(k>l\) the integration by parts already removes the low polynomial. The whole restored order-\(d\) term, \(d=2,3\), thus has remainder \(y^{d+l-k}\) through \(k=3\), even when some derivatives hit the prefactor. For \(vN\) and \(Y\) use Taylor at the foot for \(N\) through bounded third and \(Y\) through bounded fourth derivatives. Keep powers of \(a-a(x,0)=O(y^2)\) and \(u-x=O(y^2)\) explicit. Propagate analogous jets for \(h(F)\) through bounded fourth order. This gives the order-three boundary jet with \(O(y^{4-k})\) enclosures for every partial of order \(k\le3\). It works across joined knots. No analytic continuation through a saturated mask is involved.

In dimension two
\[
 E=\frac{1}{g_{11}+g_{22}}
 \begin{pmatrix}g_{22}-g_{11}&-2g_{12}\\-2g_{12}&g_{11}-g_{22}\end{pmatrix}.
\]
P6-A §2's conformality identities cancel the numerator coefficients of degrees \(<j\) identically. Differentiate the **identities** to cancel coefficients of degrees \(<j-k\) in the first and second partials. Algebraically drop the zero coefficients, shift indices, and evaluate the remaining Taylor models over the closed y interval. Equivalently use
\(b^i=(\det(I+E))^{1/2}\partial_j[(\det(I+E))^{-1/2}(I+E)^{ji}]\)
from the two-dimensional divergence formula. Thus \(DE/y^{j-1}\) and \(D^2E/y^{j-2}\) control \(b/y^{j-1}\) and \(Db/y^{j-2}\) by products with regular factors. This also prevents spurious \(1/y\) losses on cubic joined knots. At a boundary coefficient with only bounded one-sided remainders use the closed hull of possible limits.

**[CONDITIONAL] Choice.** Quadratic discards the \(C\) convolution, its second integration by parts and the cubic-order cancellation check. For equal partitions of \(N\) strip boxes and \(m\) smoothing panels it requires \(Nm\) edge-profile panels versus \(2Nm\) evaluated integrands, potentially sharing geometry for cubic. At third chart order both designs still use \(N'''\), \(A''\) and fourth curve/graph data. No factor-two claim for adaptive box count follows. The 5,958 versus 9,268 P6-A sites were samples. Use cubic only if the quadratic guard or Newton slack actually fails.

### Live analytic strip enclosure

**[PROVED]** The D end permits a particularly short independent check. In its tangent plane let \(T_0\) be the outgoing e24 ray and \(N_0\) its inward unit conormal. The local graph is the pure 6d sector, odd across its bisector. Every term has \(p=q=0\) and sine parity, checked in the executable. In coordinates \(t,n\) along this pair the mirror is \(n=bW,\ |b|<1\). The planar projection has inverse norm below 1.02 and \(|\gamma|<.18\).

Fix real \(x_0\le-40\), use \(r=L e^{x_0}\) as the unit of length, take \(|x-x_0|\le.15, |y|\le.30\) complex. The geometric expansion of the logistic factors gives \(|a/r-1|<.22,\ |v/r|<.36,\ |R/r|>.75\). The shifted convolution foot \(s=a e^{ty/4}/(1+(a/L)(e^{ty/4}-1))\) has \(|s/r-1|<.33\). The program checks the bounds with geometric remainders \(4e^{-40},10e^{-40}\). For the graph in these units use the two complex linear variables \(z_\pm=X\pm iY\) in bisector coordinates. The flat strip foot and shifted edge feet, after undoing fixed rotations, have \(z_\pm\) within .58 of 1, leaving at least .01 for corrections. In \(.2<|z_\pm|<2\) the mode \(z_+^{(n+m)/2}z_-^{(n-m)/2}\) has modulus at most \(2^n e^{1.4|m|}\) since \(\log(10)/2<1.4\). For its \(j\)-th derivative multiply by
\[
 .2^{-j}\sum_{\ell=0}^j {j\choose\ell}
 |((n+m)/2)_{\underline\ell}((n-m)/2)_{\underline{j-\ell}}|.
\]
The swapped term has the same bound. Include \(r^{n-1}|c|\) and \(2^j\) for complex tensor components. The maximum through two is \(\epsilon<1.578\,10^{-9}\), uniformly at smaller radii.

Solving the mirror by contraction costs \(1/(1-\epsilon)\). Thus \(|W_t|\le2\epsilon,\ |W_{tt}|\le2\epsilon\) along the mirror. Its speed is \(\sqrt{1+(1+b^2)W_t^2}\), within \(10\epsilon^2\) of one. Integration along each radial segment uses the same estimates at every smaller scale, with the same small angular deviation. On the circle \(|t-s|=40\epsilon^2 r\) the arclength error is smaller than its radius. Rouché gives the holomorphic inverse. In scaled units the edge position error is below \(6\epsilon\), the tangent, normal and conormal errors below \(6,4,14\) times \(\epsilon\) by normalization and cross product. The scaled \(T_s,H\) cost at most \(14,6\) times \(\epsilon\) by the differentiated speed and graph trace. Hence \(|A|<50\epsilon\). The probability integral preserves this bound. The planar error is below \(20\epsilon\), and the rotated implicit graph equation with \(|\gamma|<.18\) gives spatial error below \(24\epsilon\). These estimates close the .01 continuation margin. On the real strip its conormal derivative is inward and the derivative perturbation is smaller than the strictly positive flat transverse derivative on this short interval, so it stays on the interior side of the mirror. The other arm lies outside this angular range.

On \(|y|\le.20,\ x=x_0\) use Cauchy radii .08 for both variables. The first two error tensors cost \(2(24\epsilon)/.08,\ 4(24\epsilon)/.08^2\). The flat frame has Frobenius first and second bounds 2 and 4 and is harmonic. Its metric is a scalar matrix within \(40e^{-40}\) of identity by the logistic derivative product. Compute the trace quotient and contract the drift against the Laplacian of the error plus \(E:D^2Z\). Schwarz's lemma twice for \(E\) and once for \(b\) gives the stated bounds on the **closed** interval. The measured P6-A whole-strip maxima were .006253 and .009399. The pilot is on a much smaller physical region, so the difference is not a global improvement factor.


## 5. C1.3 · Complete center norm, area and volume

**[CONDITIONAL] Algorithm.** Use the physical full arcs, e12 even, and the two orthonormal mean-free rotations of the signed triple, with the same endpoint and pressure conventions as P4-B. Compute \(\Gamma'\) by differentiating the exact gap. Compute \(p_v\) at the shifted foot and \(p_u=(\Gamma'_H-p_v\Gamma'_v)/\Gamma'_u\) on the e48 plateau. Contract signed normals, dot and cross products before taking the small angle using a continuous oriented atan2 branch. At both mirrors use the inverse-cosine difference with its exact orientation. Subtract linear endpoint interpolation in **spatial arclength**. The seven locked raw errors are exactly zero by the tetrahedral dot products. Rounded tip values must never be subtracted as exact constants.

1. Set \(Y=\rho^{-1/2}g,\ \partial_x=\rho\partial_s\). Use the P4-C disk and P4-B cubic taper on \(37<|x|<38\). The two-end four-row \(H^{3/2}\) error is at most \(10^{10}(e^{-111}+10^{-48}e^{-51.8})<10^{-38}\). The disk applies since \(.6 e^{-37}<10^{-15}\). Retain the full taper derivatives.
2. On a common split mesh approximate the tapered field by a continuous piecewise polynomial \(P\) with continuous first derivative. For instance use dyadic approximations to the endpoint values/slopes shared by neighbors in a cubic Hermite formula and zero outer jets. Add higher bubble polynomials if needed. Bound \(R=Y_{\rm tapered}-P\) and its first two derivatives by differentiating the exact expressions in local Taylor models, including endpoint rounding. Integrate \(R^2+2R'^2+R''^2\) with remainders. Its square root bounds the \(H^{3/2}\) norm by Plancherel.
3. With \(\widehat P(\xi)=\int e^{-ix\xi}P(x)\,dx\), integrate \(\pi^{-1}(1+\xi^2)^{3/2}\widehat P^*\widehat P\) on \([0,K]\), taking the real part for real input columns. For a local monomial use the moment \(\int_{-1}^1 t^j e^{-iht\xi}dt\). At zero or for small arguments use its Taylor sum with the remainder \(2e^{|h\xi|}|h\xi|^{n+1}/(n+1)!\). Elsewhere use integration by parts with interval error checks. Integrate in frequency by Taylor moments or validated Gauss as in §6. Form the reflected factor by analytic reflection on complex boxes. Keep disks clear of \(\pm i\). The omitted **squared** norm is at most \((1+K^2)^{-1/2}\|P\|_{H^2}^2\). Add taper and approximation errors in norm after taking the square root. An inexpensive sufficient alternative is the whole physical \(H^2\) upper bound. No FFT periodic continuation enters either proof.
4. If reporting P4-B's separate clipped physical norm, split at every clip. For the lag kernel use the interval mean of \(a'\) on the joining segment times \((x-y)/(2\sinh((x-y)/2))\), evaluated at zero by its series. Hull both one-sided derivatives across clips and integrate both triangles. Bound the omitted tails by the P4-B half-order multiplier inequality applied to the tapered difference. Keep that norm separate from the Newton comparison.

For the bulk integrate the whole planar domain once. A usable partition is the star fan \(y=c+t(B(s)-c)\), Jacobian \(t|\det(B-c,B')|\), with polar boxes replacing the terminal pieces. Isolate fan/circle intersections, or integrate the fan up to outward brackets and debit thin seams in full. A second valid decomposition uses the original polar and Coons construction with newly enclosed boundary maps and a checked partition. Check orientation and nonoverlap by exact shared boundary conditions, positive Jacobian and degree one. On crossing boxes split by mask walls, nearest corner, ring radii and branch when helpful. On unresolved interfaces bound the integral on the **parent** by the hull of all applicable analytic extensions times its measure. Never count overlapping pieces as independent signed integrals.

Let \(p=Dh,\ W^2=1+|p|^2,\ P_f\) the prescribed signed pressure. In spatial jets over two-variable Taylor models contract
\[
 Q=(1+h_v^2)h_{uu}-2h_u h_v h_{uv}+(1+h_u^2)h_{vv}-P_f W^3,\quad
 f=Q/W^3,\quad Df=DQ/W^3-3Q(DW)/W^4.
\]
Propagate the second residual derivative for the guard list. The small quantity to square is the **combined polynomial** in normalized box variables with an outward remainder. If the sum of absolute remainders is too large, raise order, shrink the cell or use a larger analytic extension and Cauchy tail. This is where pointwise interval hulls of separate curvatures fail. A concrete multiplication rule for \(P\pm r,Q\pm s\) is to add the absolute discarded coefficients to \(r\|Q\|_1+s\|P\|_1+rs\). For inverses and implicit series compute a predictor polynomial and verify its residual in the same algebra. Integrate \(|f|^2/d+d|Df|^2\) with the positive planar Jacobian by even moments and an absolute remainder. For a terminal term \(C r^\gamma|\log r|^j\) in \(f\) the radial square scales as \(r^{2\gamma}dr\). Require \(2\gamma>-1\) after cancellations and apply the corresponding derivative test. Reflect the two half faces exactly.

Compute \(A_i=\int W_i\,dA\). The outward divergence formula at site zero gives
\[
 v_{12}=4\int_{F1}(h-y\cdot p)\,dA,\qquad
 S_{\rm cell}=6(A_1+A_2+A_{3,\rm quarter}).
\]
Use the actual origin term if a translated frame is used. Include the mirror quarter by the oriented Green integral \(\tfrac12\oint (y\,dz-z\,dy)\) on its two physical arms and the symmetry cuts. Check \(|v_{12}-1|\) by both endpoints of its signed enclosure and require \(5.30627602005238312389915-S_{\rm cell}>.0179\). Recompute the **welded** quantities. The earlier archive is only a cross-check. Combine the bulk, complete edge, endpoint and Euclidean volume rows by the Hilbert sum. For example a sufficient budget at \(M=5739\) is \((8,2,0,1)\,10^{-12}\) for those four groups. Require \(2M^2L_{\mathcal L}\eta<1\), \(2M\eta\) within the ball, and all global orientation checks. Using 7418 with rounded \(5.58\,10^{-12},1629\) would fail the first test.

## 6. C2 · Fixing the exact operator and its tails

### Identify the input and trace map before accumulating a Gram

**[PROVED]** A real dyadic trial map only needs forward evaluation once its input and trace constraints are fixed. In particular the fitted normal equations need no interval solve. The Gram of the **target coordinates**, the geometric implicit solves and bounds for the **complement** still need verification.

**[CONDITIONAL] Algorithm.** Use the P7-A convention \(a=3/2,\ z=a+ik,\ L_k=(1+k^2)^{1/2}\),
\[
 F_c=e^{-\alpha k}(\cos(\alpha z)-c),\quad
 D=z\prod_{c=-1,1,-1/3}F_c,\quad
 \phi_i=L_k^{-3/2}q_i/|D|,\quad
 \widehat Y_i=\sqrt\pi L_k^{-3}q_i/|D|.
\]
P7-A uses 198 real orthogonal polynomials **per fiber**, then 113 retained, with one real 12 and real and imaginary 24 and two 48 coordinates. Append the five orthonormal scalar rows at D,A,U and volume. Freeze summation/scaling conventions, trial dyadics, cutoffs, coefficient ordering, all changes of basis and the sign of the reflected arms. Reconstruct endpoint frames and dependent traces algebraically. Do not freeze independently rounded copies of a shared trace or an almost-zero endpoint constraint.

Replay the Stieltjes certificate, or evaluate the exact Chebyshev mass matrix by the P7-A ellipse remainder and verified orthogonalization. On the resulting continuous span enclose the real concentration \(C(18,10^7)\) of P7-A §4. The output-side 230-node covariance proves a rank bound. Its eigenvectors are **not** the active columns. Two sufficient routes follow.

* For the named exact active space, verify a separating eigenvalue between slots 113 and 114 by interval inertia and residual subspace inclusion. For example enclose the spectral projector by \((2\pi i)^{-1}\oint(\zeta I-C)^{-1}\,d\zeta\) with checked resolvent inclusions on all contour boxes, or use the equivalent orthogonal block residual divided by a certified separating gap. Project the proposed columns into this space and verify their input Gram lower bound. Cluster rotations inside the active space are harmless if targets and preimages transform together. If a tie crosses the cutoff, the P7-A tie convention or an independently verified alternative is necessary.
* For a proposed full-rank frame in the same 198-dimensional ambient space, test the actual orthogonal complement directly. Complete it by a verified independent 85-frame and prove \(V^t C V\preceq1.05\,\epsilon V^t V\) for P7-A's **outward** \(\epsilon\) including its additive errors. This yields the same disk/jet allowances by P7-A §4 without eigenvector identification. Record this explicitly as an alternative projector. If the test needs a larger \(\epsilon\), reprice the comparison. Either way certify the 113-frame Gram and its block rotations, using generalized inequalities against the resulting \(G_{\rm in}\). The internal middle/deep split is free when the full cross-Grams are priced. The P7-A analytic split estimates require their own subspace tests.

### Globally admissible fields

**[PROVED]** After affine subtraction a smooth polynomial field has a quadratic remainder. For a corner power \(r^\lambda(\log r)^p\) the material rows have squared radial integral proportional to \(\int_{-\infty}^b e^{2(\Re\lambda-a)u}(1+|u|^{2p})du\). Require \(\Re\lambda>a\). Gaussians times \(r^a\) also pass. Require all artificial rims to match through order two for \(K^3\) and to have bounded piecewise third derivatives.

**[CONDITIONAL] Implementation.** For the direct block define the P5-A reference map by its analytic Wachspress weights and **exact** edge correction. Prove the denominator positive, the Jacobian has fixed sign, and each edge restriction equals the corresponding physical curve at a common parameter. The boundary homeomorphism and degree then prove the map is one-to-one. Factor corner remainders before inverse differentiation. Recompute affine data from the exact two limiting derivatives. At the symmetry seam use the full parity extension. Retain independent polynomial, polar, pressure and packet coefficients as dyadics. Replace numerical orthogonalization by explicit linear combinations and impose all shared-copy and zero-trace identities structurally.

The P7-B extra **middle** packets include a Fourier integral. Their boundary Gaussians have a closed formula, their harmonic interiors use
\[
 \Re\int_0^\infty e^{zv-ikv_j}\frac{\sin((\alpha-d)z)}{\sin(\alpha z)}
 \sigma\sqrt{2/\pi}\,e^{-\sigma^2k^2/2}\,dk .
\]
Use the exact reference linear metric with the outgoing constant speed divided out on each ray. Verify the same rim and physical parameter on both copies. For \(k>K\) bound the sine ratio by \(2/(1-e^{-2\alpha K})\) and each derivative by the corresponding polynomial in \(a+k\). Integrate Gaussian moments recursively. For \(v\to-\infty\) one can translate the **two-sided** frequency line to \(\Im k=-\sigma_0,\ 0<\sigma_0<\pi/\alpha-a\). There are no crossed poles. This gives \(e^{\sigma_0(v-v_j)+\sigma^2\sigma_0^2/2}\) times the same type of moment with the shifted denominator bounded away from zero. Alternatively use the exact full-line Plancherel Gram minus a finite positive subinterval as below. A finite quadrature packet without a tail prescription has the same defect as a discrete deep seed.

**[PROVED] Choice A.** Use the *continuous* inverse Mellin field. For every arm take the outgoing phase \(e^{ik(u-\log L)}\), conjugating the input at a right end **before** link projection. Use P5-B's complete link projections with channel multipliers
\[
 v_c=\frac{\sin(\alpha z)}{z(\cos(\alpha z)-c)},\qquad
 H_c=\frac{\sin((\alpha-\theta)z)I+\sin(\theta z)J}{z(\cos(\alpha z)-c)} .
\]
Apply them to the corresponding \(\widehat Y\), take the real inverse with \(dk/\pi\) on \([0,14]\) and restore \(r^a\). On this compact interval all denominators stay nonzero. Each normalized derivative through three is a bounded smooth multiplier times an \(L^2\) spectrum. Plancherel and angular integration give \(K^3_a\) on the whole cylinder. A nonzero finite sum of distinct real frequencies has positive mean square (the cross terms average to zero), so fails the zeroth normalized row already.

Use the exact P6-A matched caps and actual recovery \(B,\ell\), P5-B angular extension and log quintic falling from .01 to .03. This specifies a new exact realization if a fit used a frozen warp, splines or approximate cap metric. Re-evaluate the fit on this definition. A zero-trace correction may be the actual fitted Gaussian bubbles with shared masks and certified support, or P7-A §7.2's separate flat Dirichlet correction under its hypotheses. The latter is **not** an arbitrary fitted correction. Neither vanishes down the infinite end solely because its outer radius is small. Enclose each Gaussian tail by incomplete Gaussian moments with the actual coefficient matrix. For the analytic correction use its \(w_*,w_\delta,w_t,t_f\) bounds on the required split, or put its full norm in a separate triangle allowance. An additional smooth inner cutoff on fitted bubbles is legitimate if its entire commutator is included.

**[PROVED] Comparison B.** Compact windows or Gaussian packets in log radius give admissible material fields. Their conormal output vanishes or decays at the far end, leaving the original bandlimited **target** there. Charge that residual exactly. A safe hybrid uses a smooth blend of approximate packets and the exact continuous cone over a finite annulus, including every product-rule derivative and matching the recovered physical trace. The continuous cone everywhere avoids this extra transition. Repeated or periodic frequency synthesis is never the mathematical definition.

### Finite integration and the three different tails

**[PROVED] Quadrature rule.** For a real frequency panel of half-width \(h\), enclose a holomorphic continuation on a concentric complex disk of radius \(R>h\) by \(M\). The \(n\)-point positive Gauss–Legendre rule integrates through degree \(2n-1\), so the error is at most \(4hM(h/R)^{2n}/(1-h/R)\) by the Taylor tail. Enclose nodes and weights using Arb roots and the Legendre weight formula. For \(|D|\) continue \(\sqrt{D(k)\overline{D(\bar k)}}\), verifying the positive germ on the real segment and a cut-free disk. Use the same test for Bessel powers. Subdivide near the pole at distance \(\pi/\alpha-1.5\). The integrator must reject a failed analyticity check. A second implementation is Acb integration with analytic flags forwarded, as used in the pilot.

On \(-U\le u\le\log .03\) synthesize transforms, derivatives and both incident lifts **once per scalar basis**, by certified frequency rules. For acceleration expand on real \((u,\theta)\) rectangles. A phase change \(\Delta\) costs Taylor error \(e^{14|\Delta|}(14|\Delta|)^{n+1}/(n+1)!\), with corresponding \(a+14\) for angular exponentials. Include translations, link matrices, masks and derivatives. Use exact zeros of the flat equation before bounding curvature defects. Sharing basis transforms and interval matrix products is essential. Six independent Acb integrals at every spatial point per column would be impractical.

1. **Curved residual.** On \(u\le-U,\ U\ge18\), put \(q=e^{-.64U}\). For arbitrary unit low-band input \(H_*=21.113274,\ v_*=9.614\). Without any extra concentration assumption use the global normal bound and the P6-A row contraction \(q c_F H_*\|(E,b,V,E,b+DE,Db+V,DV)\|\). Add the common lift \(c_*=100q(4.657)v_*\max\ell_{\rm deep}\) with cost \(4c_X c_*\). The direct angle allowance is \(2000e^{-U}+40qv_*\max S_{\rm deep}+1000qv_*\max\ell_{\rm deep}\) with a smooth split extending to \(1-U\). Use the requisite guard list there. Charge transport globally. The sharper P7-A §7.1 \(S_X\) is only available when its concentration hypothesis is proved for that channel.
2. **Material.** Generally \(H(u)\) has a \(1/u\) endpoint term from the hard band. No \(q\) multiplies the whole material tail. A safe bound is the full uncut Plancherel cost, including the angular lift, recovery and chart pullback. For a tighter positive-semidefinite upper form compute the full-line spectral Gram of normalized Cartesian jet multipliers at each angle, then **subtract a certified lower Gram on any finite interval disjoint from the tail**. For a real synthesis use both conjugate frequencies and Parseval \(dk/(2\pi)\). At fixed \(\theta\) each normalized Cartesian derivative is a fixed combination of \(z\), angular derivatives and trigonometric factors, so these are one-frequency integrals. Convert by the upper pullback and constant limiting recovery, and bound variable remainders by the deep \(B-B_\infty,\ell\) allowances. Use the same method for undamped middle harmonics. Cross terms between different tails are bounded by the triangle inequality on operator norms, or \(2A^tB\) in quadratic form by \(\lambda A^tA+\lambda^{-1}B^tB\). For disjoint physical regions add squared bounds. A pure-power or Gaussian remainder can instead be integrated analytically. Include deep volume by Cauchy with the \(d^{5/2}\) factor.
3. **Whole-edge target.** A middle trial may decay much faster than its target. A common taper on trial and target, even on both grids, conceals this error. With a \(C^1\) partition \(\chi+(1-\chi)=1\), keep the finite part and bound the remaining product in \(H^2\) by the integer product rule and full-line spectral Gram minus a lower Gram on the inner interval for orders 0,1,2. Include both ends. Apply this to the *uncanceled* middle target. On deep ends first cancel the exact main flux against the target, leaving the power-factor, shape and common corrections above. Match across the midpoint and use the triangle inequality for the fractional norm. Never square-add spatial pieces of \(H^{3/2}\) as orthogonal. If the middle tail is large, enlarge \(U\), move those directions to continuous cone response, or re-fit. For full-line material and lower targets this issue is independent of quadrature precision.


## 7. Live D-sector proof and its limits

**[PROVED]** Use the actual F2 Hermite cap at D. The following calculation bounds the complete angular sector \(0\le\theta\le\alpha\) down to the infinite end. It also supplies an explicit, deliberately conservative whole-sector trial. No P6-A **sampled** cap constants enter this calculation. The uncut cone and trace norms \(H_*=2(10.556637)\) and \(v_*=2(4.807)\) are the analytic P5-B bounds in sector coordinates.

**Continuous integral.** For the nonzero test input take \(g=\phi_0\) on the real 24 fiber, \(q_0=(\int_0^{14}L_k^{-3}|D|^{-2}dk)^{-1/2}\). The program integrates the mass and the physical target and symbols separately by Acb. On D, \(c=J=-1\). At \(u-\log L=-25,\ \theta=\alpha/4\), the normalized field is .03666510955, the two flat operator terms are approximately \(+.10680486064,-.10680486064\), and the outgoing side derivative and target are both approximately \(-.00531800042\). The absolute bounds on the differences were \(3.52\,10^{-54},6.14\,10^{-54}\). The actual \(u=-25+\log L\) lies inside the certified end. The identities hold on the whole sector by the sine equation and the exact derivative \((\cos(\alpha z)+1)/(\cos(\alpha z)+1)=1\). The point checks exercise the numerical integrator. They are not a substitute for the following interval majorant.

**Geometry majorant.** Work at any \(r\le e^{-25}\), in coordinates scaled by \(r\), with \(e=r^{.64}\le e^{-16}\). The program uses the top radius for all positive powers. For \(.9\le|(X,Y)|\le1.1\) use the falling-factorial formula in §4 with .9 replacing .2, \(1.1^n\) replacing the complex growth factor and no \(2^j\) for real directional derivatives. Indeed \(|dX\pm i dY|=1\) on real unit directions. All exponents \(n\ge1.64\). The scaled graph's real multilinear operator bounds through four, divided by \(e\), are below
\[
 (.14,.26,.18,.072,.108).
\]
At a smaller scale use its own \(r\). For example the first derivative remains bounded by \(.26e\) throughout the inner part by scaling back. Both arms stay in the pure graph, including the reflection. All perturbations below move the evaluation radius by less than .01. This can be read as a bootstrap on the .9–1.1 shell, or by strict tube inclusion for the graph, since \(|\gamma|<.18\).

The routines `arm_bounds` and `D_sector` check the following constants. With \(w=W(t,bw)\), implicit derivatives through four cost \((.27,.19,.08,.12)e\) from order one. Divide successively by \(1-.26e\) and compose with derivative bounds \(1+.27e,.19e,.08e\) for the argument. For example the fourth numerator uses \(W_4 q_1^4+6 W_3 q_1^2 q_2+W_2(3q_2^2+4q_1q_3)\), where \(W_j\) are the graph bounds and \(q_j\) the argument bounds. Reparameterization uses \(dt/ds=(1+(1+b^2)w_t^2)^{-1/2}\). The deviation from 1 and three derivatives are bounded by \(10e^2\) on the scaled shell by the product rule. Integration from zero bounds the position error. Relative to the linear arm, the scaled position and derivatives through four cost \((.22,.40,.28,.12,.18)e\). The unit graph normal differs from its limiting normal through three by at most \((.27,.19,.08,.12)e\) by composing \((-DW,1)/\sqrt{1+|DW|^2}\). Cross with \(T\) to get conormal difference bounds \((.68,.48,.21,.31)e\).

In the local radius variable \(R=r'/r\) use \(s/r=R/(1+Rr/L),\ \rho/r=R/(1+Rr/L)^2\). At 1, \(r/L<.0003e\). Differentiate these two rational functions explicitly. The two projected Hermite data \(D_i/r,G_i/r\) have radial derivative bounds through three of \((.23,.41,.29,.13)e,\ (.69,1.17,1.20,.96)e\). For the latter the highest derivative uses \(.31+3(.21)\) plus the small rational changes. The two value basis functions have summed absolute angular derivatives bounded by \(1,3/\alpha,12/\alpha^2,24/\alpha^3\). The two slope functions including \(\alpha\) have \( \alpha/4,2,8/\alpha,12/\alpha^2\). For the sum of mixed bounds of order \(j\) with binomial multiplicities call the result \(t_j\). Conversion to Cartesian derivatives costs \(t_1,t_2+t_1,t_3+3t_2+3t_1\) since the radius and angle have first, second and third directional tensor bounds 1,1,3 on the unit circle. Compose with the inverse projection of norm below 1.02. This gives scaled perturbations below \((1,3,14,73)e\).

Solve \(q+\gamma W(q)=P^{-1}(F-Y_*)\) for the tangent-plane coordinate. The code bounds the perturbation of the spatial isometry \(Z=(q,W(q))\) in operator norms for orders 1–3 by \(4e,15e,74e\), with the implicit gain \(1/(1-.18(.26)e)\). In particular the planar map is injective by its closeness to \(P\) on a convex sector. The two boundary arms and inward conormal jets are exact. The singular values of its planar derivative lie in \((.97,1.01)\), \(d/r\) in the same interval, so 1.1 suffices for the forcing change including Jacobian.

For clarity, \(G=(DZ^tDZ)^{-1}\) has operator norm below 1.00001. Thus \(\|G-I\|_F/e\le\sqrt2(8+16e)1.00001<12\). Each unit directional derivative of the metric costs \(2(1+4e)15e\) in operator norm. Both input and matrix Frobenius conversions together cost at most 2, giving \(DE\) below \(65e\). For \(b=-G DZ^t(G:D^2Z)\), the trace costs at most \(2(1.00001)15e\). Differentiating, the leading term is bounded by \(\sqrt2(1.00001)^2(1+4e)2(74)e\), all other terms together below \(10^5e^2\). These yield \(32e,250e\). For the potential the tangent graph has \(|D^2W|_F\le\sqrt2(.18)e\) and one more scaled derivative below \(2(.072)e\). Differentiating its squared shape operator gives both potential rows below \(e\). These derivatives use a frozen scale.

**Physical residual.** For this explicit local test take normal component \(f=r^a H\) and let the total spatial velocity be
\[
 f\{\nu+(I-\nu\nu^t)[(1-\theta/\alpha)B_0+(\theta/\alpha)B_1]\},
 \qquad B_i=F_i/(\nu_i\cdot F_i).
\]
Use the two appropriately reflected chord gauges with the signed normal values from the D link. This gives exactly the shared mirror velocities at the sides and respects reflection. The trial is clamped in the weighted sense. The inverse denominator exceeds .84 by the checked limiting dot product \(>.85\) and normal perturbation. All scaled derivatives through order three of the multiplier are bounded by the preceding estimates. Hence this field belongs to the material space by the product rule. This particular planar competitor is explicit. The minimum-gauge conversion for full C2 is in §8.

The two weighted Jacobi rows after flat cancellation cost at most
\[
 1.1\,e\,H_*\,\|(12,32,1,12,32+65,250+1,1)\|_2 < .000710 .
\]
For transport write the tangent coordinate velocity as \(f\) times a coefficient. In the tangent graph that coefficient is the orthogonal projection above followed by horizontal projection, with norm below 1.2 and scaled first derivative below 4. This follows from \(|B_i|<1.2\), the linear angular interpolation, the normal estimates and \(\|Dq^{-1}\|<1.01\). Differentiating the graph mean curvature in tangent coordinates gives first and second scaled derivative costs below \(2e,2e\) by the graph jet list (the leading traces cost \(2(.072)e,2(.108)e\)). Product and forcing conversion therefore fit \(50e H_*<.000119\). This proves the strong estimate including transport.

On a side use the unit conormal jet. The main term minus target is \(((1+r/L)^3-1)Y\). The shape coefficient multiplying \(v\) equals, up to sign, \((1+r/L)\) times \(r\,II(N,(I-\nu\nu^t)B_i)\). Its derivatives in \(u\) through two are bounded by \(8e\). For instance in the frozen tangent graph the bilinear form is \(D^2W/\sqrt{1+|DW|^2}\) on horizontal projections. Its radial derivatives along the arm through two cost \((.19,.08,.12)e\) using the graph jets. The factors \(N,B_i\) have sizes at most 1 and 1.2 and their first two scaled derivative errors are below \(4e\) each. Applying \(R\partial_R\) twice to \(R\) times the product preserves the stated allowance. Localize with a log quintic equal to one below −26 and zero above −25. The mask and first two derivatives are bounded by \(1,2,6\). The product with the shape therefore costs at most \(8e(1,3,11)\) in those slots. The integer \(H^2\) product bound is below \(40(8e)\). Similarly the power-excess derivatives are each below \(10r\) and \(\|Y\|_{H^2}\le197^{1/4}\). Thus \(2000r+40(8e)v_*<.000347\) bounds the localized whole-line angle norm. No discontinuous spatial restriction is used.

**[PROVED] Deliberately loose whole-sector check.** As a separate globally defined sample, multiply this trial by that same quintic and extend by zero. The direct angle additionally contains \(-(1-\chi)Y\), of norm below 12 by the integer product bound on \(H^1,H^2\) and interpolation. For the strong row the Cartesian scaled cutoff derivatives cost at most \(1,2,12,95\) through three. The lower triangular binomial product on the Cartesian jets costs less than 200. The flat commutator \(2D\chi\cdot Df+f\Delta\chi\) and its first derivative cost below \(160 H_*\) using \(\Delta\chi=r^{-2}\chi''\), \(r^3|D\Delta\chi|\le60+12\). This yields the archived upper bounds 3716.11 and 12.001 for the full cutoff trial. These loose numbers demonstrate the cost of an arbitrary truncation. The small end estimates above concern the **uncut** field and localized residual. Neither calculation establishes small whole-sector prices for an actual fitted preimage.

## 8. C2 Grams and a deterministic matrix backend

**[PROVED] Minimum-lift correction.** A fitted planar field \(w\) need not be the P4-B minimum lift. Let \(w_0\) be its orthogonal minimum representative, \(d=w-w_0\) in the zero-trace space. Replace vertical component \(z\) by \(z-p\cdot d\). This preserves \(f=(z-p\cdot w)/W\), the edge rotation (the tangential change has zero trace), volume and affine jets. It changes the interior derivative by the center transport of \(d\), including its gradient. P5-B §4 bounds it by a verified \(c_{\rm tr}\|d\|\) using the actual C1 derivative ceilings. The same product estimate for \(p\) gives \(c_p\) on zero-trace fields. Orthogonality gives
\[
 \|w_0\|^2+(\|z\|+c_p\|d\|)^2
 \le (1+c_p^2)(\|w\|^2+\|z\|^2).
\]
Thus an inexpensive conservative transfer from competitor norms uses \(\sqrt{1+c_p^2}\) on material and adds \(c_{\rm tr}\|Z\|\) on strong forcing. Alternatively bound the normal and planar rows separately using P5-B. This avoids an unwarranted claim that a fitted finite planar minimizer is the exact one.

**[CONDITIONAL] Assembly.** For each physical integration patch form rows acting on **all** columns in common coordinates.

* Material \(Z\) includes every physical component, \(d^{j-5/2}\sqrt{\binom ji}\,D^{j-i,i}\) for \(j=0,\ldots,3\), the prescribed local affine subtraction for orders 0 and 1 inside .14, the affine jets on each copy, and pressure. Compute the remainder directly at small radii. Use reflected multiplicities and exact measure.
* Strong \(F\) includes the linearized graph equation and its two derivatives with weights \(d^{-1/2},d^{1/2},d^{1/2}\). For a graph variation \((w,z)\) form \(D(z-p\cdot w)+w\cdot\nabla(-H)-{\bf1}_{F1}\delta p,\ D=-\operatorname{div}(A\nabla)\). Expand the product and cancel undifferentiated \(w\) terms before evaluating. For cone fields use the normal Jacobi identity and transport instead.
* Lower \(G\) includes the four full angle rows from \(N\cdot\partial_\eta V\) minus interpolated endpoints and the physical input, plus the five orthonormal tip residuals and \(12\int_{F1}(z-p\cdot w)dA\) minus the scalar volume input. Form the **integrated** volume row before its outer product. Use §5 for finite fractional Grams. For speed, the pointwise inequality \((1+\xi^2)^{3/2}\le[\lambda(1+\xi^2)+\lambda^{-1}(1+\xi^2)^2]/2\) gives an upper Gram from physical \(H^1,H^2\) rows at any positive \(\lambda\). Enclose lower and upper frequency contributions separately if this is too loose.

Integrate polynomials on rectangles by exact tensor moments or change to an orthonormal tensor Legendre basis and sum coefficient Grams. Take positive square-root weights only on proved positive Jacobians. A rigorous alternative for a row \(B=P+\Delta\) with certified \(L^2\) operator error \(\epsilon\) is to inflate the final norm by \(\epsilon\), using \(\epsilon^2\le\sum_{\rm boxes}|Q|\sum_{ij}\sup_Q|\Delta_{ij}|^2\). Use blockwise spectral bounds if this Frobenius estimate is excessive. For positive quadrature exact on \(P^tP\), both the sampled and continuous errors must be charged if the evaluated nodes use \(B\) instead of \(P\). This is a continuum quadrature proof. Merely making the products interval-valued leaves the sampling gap unchanged.

For each \(B\), accumulate \(\int B^tB\) including the middle/deep cross block, all finite corrections and the tail costs from §6. A cheaper upper bound can price two restrictions separately and combine their **norms** by Cauchy–Schwarz on orthogonal input blocks. Dropping the cross block while taking the larger diagonal norm is invalid. Test \(s_B^2G_{\rm in}-G_B\succ0\) by verified Cholesky or a congruence with an approximate inverse factor and positive Gershgorin lower bound, with all coefficient and tail errors included. Then apply the minimum-lift transfer. Use \(z_*=\|Z\|+26\|F\|,\ h_*=\|G\|+42.2\|F\|\) for the corrected enclosures. The exact homogeneous responses differ by a zero-trace Dirichlet correction controlled by P3-A. No interval least-squares training is required. Finally set \(q=\sqrt{\beta^2+h_*^2}<1,\ t=\sqrt{b_{\rm har}^2+z_*^2}/(1-q)\) and \(M=\operatorname{hypot}(26+42.2t,t)\), then test the actual C1 Newton inequalities.

### Exact digit products

**[PROVED] Algorithm.** For each 2,048-row tile bound column scales by powers of two and form a signed balanced expansion
\[
 X_{ij}/s_j=\sum_{a=0}^{8}2^{-20(a+1)}D_{a,ij}+R_{ij},
 \quad |D_a|\le2^{19},\quad |R|\le2^{-181}
\]
for centered entries with scaled magnitude below .49, rounding to nearest and carrying from the low end. Keep original interval radii separately. Every 2,048-term digit dot product has absolute partial sums at most \(2^{49}\), hence is exact in signed 64-bit arithmetic or an audited binary64 product/sum kernel with no transforms changing the bound. Accumulate in checked wide integers. There are 25 pairs with \(a\le b,\ a+b\le8\), using transpose for unequal digits. Charge the remaining products entrywise in scaled units by
\[
 2048\left(\frac14\sum_{\substack{0\le a,b\le8\\a+b\ge9}}2^{-20(a+b)}
 +2(2^{-181})+(2^{-181})^2\right).
\]
Restore scales in Arb. Charge input radii by \(|X|^tR+R^t|X|+R^tR\) with \(R\) now the absolute radius matrix, or use column \(L^2\) norms. Use extra limbs and further diagonals when the restored error is too large. The guard concerns the final enclosure. Exact integer arithmetic permits a longer accumulation than the floating mantissa. For an unconditional replay use a fixed integer kernel (e.g. widened 32-bit products summed in 64 bits with checked block limits) or FLINT exact products, and compare each accelerated tile or replace it. Spot checks and random Freivalds tests cannot certify every entry.


**[PROVED] Preferred path.** Scale by outward powers of two and round each Arb midpoint to a **single signed 192-bit integer** per entry by exact dyadic arithmetic. Require \(|X_{ij}/s_j|<.49\). Quantization adds at most \(2^{-193}s_j\) to the initial absolute radius, with the unit of the integer \(2^{-192}s_j\). Compute \(M^t M\) by `flint.fmpz_mat` exactly, then rescale by \(2^{-384}s_i s_j\) in Arb. This bypasses every assumption about numerical BLAS. Keep the radius charges and discretization proof above. Additional bits may be necessary for ill-conditioned row synthesis. Apply the same technique to rectangular basis-to-column products with both inputs scaled and inner scalings coordinated.

**[CONDITIONAL] Analytic reserve.** At \(U=25\) `all_channels` evaluates the §6 pure-cone price on the **entire** unit low band under the P6-A deep hypotheses. With \(v_*4.657\) for the angular lift, plane charge \(c_X(B_\infty+100q\max B_{\rm diff})v_*4.657\) and normal charge \(c_X(H_*+c_*)\), the competitor material cost is below **83.341**. Strong before global transport is below \(6.059\,10^{-6}\), localized angle below \(3.749\,10^{-6}\), volume below \(2.311\,10^{-25}\). The global transport coefficient is below \(5.889\,10^{-10}\) under the sharper bulk guards. This is independent of the number of columns. It excludes the finite region, middle and fitted correction tails. As a planning example, if the rest of the competitor had price 35.3 on a **disjoint** domain with no other tails, the material bound including the minimum conversion would be \(<97.43\). That illustrates why a full-line Plancherel allowance can be viable. At \(z_*=98,h_*=.15\) the conditional quadratic price is below 7136. Achieving the stronger \(z_*=60\) may require subtraction of the finite lower Gram. This reserve never licenses a claim of exponentially small material energy.

## 9. Cost model, implementation order and stopping rule

**[MEASURED]** The pilot ran in 7.56 s, including setup and the synthetic matrix tests. The continuous mass and five independent complex integrals took 3.15 s. The strip and real-sector majorant calculations took less than .0021 s each, excluding shared initialization. The basis-free majorants avoid repeating that integration per point per column. Scaling the scalar Acb test directly to 797 columns would already cost about 42 minutes for just one set of test coordinates.

**[PROVED] Counts for a specified proxy.** For \(n=797\) there are 635,209 dense or 318,003 triangular entries. Let \(N\) count independent real spatial integration nodes or integrated polynomial coefficient rows **before** multiplying by the 30 material and 3 strong components. Let \(E\) count lower real rows including derivative/frequency realification, \(J\) the scalar and finite-jet rows. For \(R=33N+E+J\) the unstructured products require \(318003 R\) triangular multiply-accumulates or \(635209 R\) dense ones. These are equivalent direct counts, independent of any faster internal FLINT algorithm. Three dense binary64 arrays cost 15,245,016 bytes and packed triangles 7,632,072 bytes. With local basis width \(p_b\), forward synthesis additionally costs \(\sum_b R_b p_b n\) direct multiply-accumulates before any separation or sparsity savings.

Using **only** P7-B's fine-grid dimensions for a reproducible workload, take \(N=2(30475), E=4(3072), J=6\). This simplified proxy omits jet rows and additional quadrature/radius rows. It gives \(R=2,023,644\), 643,524,862,932 triangular or 1,285,436,881,596 dense multiply-accumulates. The complete binary64 sample array would consume 12,902,754,144 bytes before interval or expansion overhead. Use streaming. The single concatenated proxy pads to 989 tiles of 2,048 rows, 1,286,598,043,648 dense multiply-accumulates. Production separates the three Grams, padding each independently. For the digit method this proxy uses 24,725 GEMMs, 117,522,432 bytes of inputs and 45,735,048 bytes of integer output diagonals per tile, excluding temporary products.

**[MEASURED] Synthetic kernels.** A single-thread Arb 256 by 192 Gram achieved about \(2.68\,10^8\) equivalent dense multiply-accumulates/s, or 80.0 minutes at the proxy size. The digit GEMM experiment achieved about 440 GFLOP/s including diagonal assembly, .148 s per tile, about 146 s for 989 tiles. NumPy/Accelerate emitted divide-by-zero, invalid and overflow flags. All computed values passed range and finiteness tests, one random off-diagonal passed all nine digit checks, and a separate known-answer test checked all 635,209 entries. This still does not verify arbitrary products. No geometric or sector proof uses this path. The preferred **exact** 12-thread FLINT test multiplied an actual 2,048 by 797 random signed 192-bit matrix by its transpose in Gram order in .380 s. The measured backend high-water memory was 640,745,472 bytes on macOS. Synthetic Python input generation and conversion took .298 s more, indicating why native packing and buffer reuse matter.

**[CONDITIONAL] Projections.** Assume the last exact kernel throughput holds and reserve four minutes for obtaining fixed fitted coefficients. No allowance for row construction, packing, verification or I/O is included in the product column.

| Multiple of proxy rows | Tiles | Integer Gram minutes | Remaining minutes out of 60 after fit and products |
|---:|---:|---:|---:|
| 1 | 989 | 6.26 | 49.74 |
| 2 | 1,977 | 12.52 | 43.48 |
| 4 | 3,953 | 25.03 | 30.97 |
| 8 | 7,905 | 50.06 | 5.94 |

**[OPEN] Wall time.** No exact total operation count exists before adaptive refinement and row ranks are known. The legacy [archive](../experiments/results/S20v2_gate20a2a_surrogate_certificate.json) reports 78.39 minutes for its narrower job. P6-A added about 164 s of sampled chart work and P7-B about 228 s of sampled fitting and checks on a different rank. A straight high-precision port should be budgeted in hours. A sub-hour run is an optimization target. For example, a two-proxy run would need the entire C1 pass in 20 minutes, shared transform/field synthesis and packing in 18, and all eigenvalue, tail and replay checks in 5, plus the 4 and 12.52 above. That requires roughly a fourfold speedup over the legacy geometry time even before accounting for new guards. A 30-minute result is unsupported. No measured throughput here constrains the number of C1 cells or certifies that speedup.

**[CONDITIONAL] Engineering estimate.** Allow approximately 4–7 engineer-weeks for a first audited implementation assuming reuse of the existing exact algebra. A planning breakdown is 5–8 days for the Arb Taylor and branch engine, 5–9 for the welded residual and charts, 7–12 for the exact projector, packet synthesis and Gram assembly, and 3–6 for replay tests and profiling. Performance tuning or failed mathematics can extend this. Start by measuring one full F2 D sector **including the outer ramp**, the e48 recovery row and one shared 797-column tile with certified spatial remainder. Record accepted cells per geometry patch, accepted coefficient rows and packing/synthesis time. Reduce cost by reusing common local Taylor coefficients across guards, integrating separable radial/angular products, sharing the 113 scalar transforms across fibers and using exact fixed-point products on tiles. Stop extrapolating if the measured cell or row counts break the budget.

**[OPEN] Promotion gate.** A final positive claim requires every branch and support check, all C1 comparisons including the Kelvin/reference and volume tests, an identified 797-space with the correct complement theorem, actual trial admissibility, whole continuum Grams with all tails and gauge transfer, the global index and incidence premises and the final strict Newton comparison. These three deliverables establish targeted mechanisms and a replay specification. They do not certify Goal A.

