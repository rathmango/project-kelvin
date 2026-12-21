# P10-A · C1.3 on the exact welded center

[PROVED] The [224-bit computation](c1_bulk_residual_and_area.py) gives
\(5.3078\,10^{-12}<\eta_{J_K}<5.921\,10^{-12}\),
\(|v_{12}-1|<6.735\,10^{-14}\) and \(S_K-S_{\rm cell}>.0179370269\).
The center and the admissible P4-B material ball of radius \(10^{-6}\) are embedded. **Two P6-A assumptions are false.** The [certificate](c1_bulk_cert.json) rejects that vector and supplies valid replacements below the P5-B limits.

## [PROVED] Interior counterexample and uniform estimates

[PROVED] At \(y=(.5692,.18224)\) on F2, \(d=.14\) and
\[
  3.18210618729844356\,10^{-12}<d^2|DH|<3.18210618729844357\,10^{-12},\qquad
  8.1395439017443108\,10^{-10}<d^3|D^2H|<8.1395439017443109\,10^{-10}.
\]
Both lower endpoints strictly exceed the respective \(2.202\,10^{-12},5.885\,10^{-10}\) assumptions. Here \(d=\min(.14,\operatorname{dist}(y,\mathcal V))\), \(p=Dh\), \(W=\sqrt{1+p\cdot p}\), \(A=I/W-pp^t/W^3\), \(b_A=\operatorname{div}A\), \(H=A:D^2h\). A symmetric tensor of order \(j\) uses squared component multiplicities \(\binom ji\) for \(i\) indices equal to 2.

[PROVED] On P9-A panel 931, e24 has \(u\in(.56926475110947508,.56926475110947509)\) at this \(v\). This is the unique right crossing. The other upper arms lie at \(u\le u_{21}<.453\). The point is inside by the oriented graph property. Both welds vanish nearby, and all tips are farther than .14. The separate routine `witness` differentiates the uncut outer formula along \((1,0),(0,1),(1,1)\) by P9-A series at step \(10^{-4}\), recovering \(2H_{uv}\) by subtracting the pure second derivatives. It intersects these two norm intervals with a second evaluation via the independent order-26 bivariate jet on a disk of radius .0002. Both Hessian norm calculations use the mixed entry twice and retain both interval endpoints.

[PROVED] The following are strict upper bounds over both parity halves. The last column gives the effective ceilings in F1, F2 order, with the two replacements in the final rows.

| Quantity | F1 | F2 | Ceiling |
|---|---:|---:|---:|
| \(\lvert p\rvert\) | .107570 | .171707 | .11, .175 |
| \(W\) | 1.005769 | 1.014635 | 1.02 |
| \(d^{.36}\lvert D^2h\rvert\) | .148052 | .224109 | .23 |
| \(d^{1.36}\lvert D^3h\rvert\) | .109766 | .10999862 | .11 |
| \(d^{2.36}\lvert D^4h\rvert\) | .241945 | .242575 | .2427 |
| \(d\lvert b_A\rvert\) | .006197 | .010968 | .011, .019 |
| \(d^{.36}\lvert b_A\rvert\) | .023197 | .047212 | .024, .050 |
| \(d\lvert DA\rvert\) | .008400 | .018792 | .010, .022 |
| \(d^2\lvert Db_A\rvert\) | .005942 | .008633 | .006, .009 |
| \(d^2\lvert DH\rvert\) | 1.040e−10 | 1.455e−10 | 2e−10 |
| \(d^3\lvert D^2H\rvert\) | 6.168e−9 | 6.892e−9 | 8e−9 |

[CONDITIONAL] `reprice` runs the pinned `verify_p7a_slepian_budget.verify` with the stored measurements, replacing just these two interval inputs in memory. The 180-bit checks still pass at active rank 797. For quadratic width .90 the upper endpoints of \((\beta,b_{\rm har},M(.15,60))\) change from approximately \((.170457793354,85.685150011,5738.613001)\) to \((.170472218137,85.685166589,5738.693780)\). The largest local raw upper bound moves from below \(6.663\,10^{-8}\) to below \(7.300\,10^{-7}\). In particular the old rounded \(\beta<.170458\) budget must be updated in this calculation. \(M<5739\) still suffices. With this bound and \(L_{\mathcal L}\le1629\) in the same norm, the [P8-B §5](../p8b_169bit_cert_blueprint.md) comparisons give \(2M^2L_{\mathcal L}\eta_{J_K}<.63536\) and \(2M\eta_{J_K}<6.797\,10^{-8}\).

[OPEN] The other chart and operator hypotheses of this budget, a bound for the actual coupled inverse, and existence of an equal-volume CMC solution are separate obligations. The volume interval includes 1 and does not establish exact equality.

## [PROVED] Domain and exact weld

[PROVED] The inputs are the four-limb dyadics, locked algebraic modes, binary ring parameters and common real log knots of [P4-C §§1.1–1.2](../p4c_smooth_center_and_continuum_M.md). The driver rebuilds the locked algebra at 224 bits and transfers integer endpoints to Arb. It uses the locked-ray identities and disk transfer of P4-C and the [P9-A closed branches](c1_curves_report.md). All bulk integration and derivative estimates are new. No old S20v2 bulk bound enters them.

[PROVED] In the upper half the positive boundary follows e12, b, reversed a on F1 and e24, 2, reversed e8 on F2, closing along \(v=0\). P9-A gives simple arms, positive supports and radial monotonicity. Distinct vertex disks of radius .125 are disjoint and meet only incident arms. `cut` brackets the unique intersection of each such arm with every section circle by strict opposite signs on its analytic panel. Position radii are below \(2\,10^{-18}\). The exact cut, shared on both sides of a seam, is the root in that bracket. Interval overlap of the stored endpoints is an additional check.

[PROVED] Each half has three terminal sectors \(0\le r\le10^{-5}\). The annuli from there to .125 split at all eight exponentiated knots and have log width below .1. Inside each annulus, fixed rays subdivide the angular interval between the two actual arms. Endpoint gaps exceed .04 at both radii. Chord deviation below .06 puts the tangent within .12 of the radius, hence \(|d\theta/d\log r|\le\tan(.12)\) and drift below .013 throughout a shell. The polar Jacobian is \(r>0\) off the tip. Each circular seam is the same full angular section on its two sides, allowing different subdivisions.

[PROVED] The remaining fan has center \((-.04,0)\) or \((.30,0)\) on the symmetry cut. Each remaining arm and each reversed outer circular arc \(B\) passes \(\det(B-c,B')>0\) on full intervals. The simple truncated boundary stays in the upper half and its two endpoints lie on opposite sides of \(c\). Its polar angle therefore traverses \([0,\pi]\) once. Homotheties have Jacobian \(t\det(B-c,B')\) for \(0<t\le1\). Grouped subarcs use common homothety parameters. The same radial segment is used on each shared side. This proves coverage and disjoint interiors up to null seams. Even F1 and odd F2 extension double the scalar integrals. In the upper half reflected tips cannot be nearer. The annular distance is the own radius and the fan uses the Lipschitz enclosure of the minimum distance, clipped at .14.

[PROVED] Regular cells number 6,762 and 6,087 before reflection. Including terminals, the full counts are 13,530 and 12,180. Independent Green moments of 1 give enclosures
\([.4372729927534126,.4372729927537357]\) and
\([.3045254854794074,.3045254854797305]\).
Each contains the corresponding P9-A boundary integral, respectively near .43727299275357405 and .30452548547957126. The JSON gives zone, order, guard subdivision and profile counts.

[PROVED] The 3,686 fresh panel solves reuse the dyadic P9-A decomposition wherever the partition needs the curves and on the entire regular profile domain. The common e48 solve encloses all analytic knot choices and checks adjacent continuations, including the two terminal joins, within .2 of the uniqueness radius. At \(G=X+gN_{20}/3\), form each discrepancy \(H_iG-h_i(P_iG)\) in its own frame, including the rotated image and the shifted F1 feet. The axial discrepancy is \(-h_2(0,v)\). Iterate \((du/dz)^{-1}\partial_z\) on the same scalar discrepancy through order four, using \(v\) on e8. On the physical half disk an analytic error \(e\) costs \(2^j j!e\). Every profile interval intersecting a tile's coordinate projection contributes to its bound. F1 open supports are disjoint and both F2 contributions are charged.

[PROVED] For an endpoint longitudinal distance \(x\), a coordinate perturbation of size \(x t\) changes the active ratio by a series majorized by \(D=9t/(1-t)\). The angular argument costs \((16D+D^2)/48\), the radial one \(2t\). Integrate the coefficient majorant \(2772(1/4+t+t^2)^5\) of the step derivative and use Leibniz. Saturated pieces are constant. For \(x<10^{-5}\) nonzero terms require \(d\le9x\). This permits weighted storage of derivatives three and four. The two additional one-variable multipliers are bounded by translated polynomial sums on 256 closed subintervals. The conversion from a component bound to the sum of absolute entries costs at most \(2^j\) in order \(j\). The joined polynomial jets and zero extensions are those of P4-C.


## [PROVED] Two-dimensional enclosure and cancellation

[PROVED] On each cell `disk_radius` bounds the distance to its center on every boundary path by the absolute coefficients of the squared distance plus the path error. The maximum over the closed cell occurs on its boundary. Denote the enlarged bound by \(h_0\), and use the complex disk of radius \(B=1.17h_0\) in the norm \(\max(|x+iy|,|x-iy|)\). It restricts to Euclidean norm on the real plane. In these variables the induced norm of a real linear map is its real spectral norm, evaluated by `op2`.

[PROVED] For the scalar chart \(w=T(M\Delta-\gamma w)\), enclose the central root by four times the last Newton step plus \(10^{-60}\). The residual costs at most 1.5 steps and the contraction factor on the hull to zero is below .49. The log-radius and angle jet is a radial matrix times the mode coefficient matrix times an angular matrix. At normalized point \((1,0)\) the Cartesian Taylor coefficients follow by Euler and rotation,
\[
 (i+1)T_{i+1,j}=(\partial_{\log r}-i-j)T_{ij},\qquad
 (j+1)T_{0,j+1}=\partial_\theta T_{0j}+T_{1,j-1},
\]
with negative indices zero. Removing the affine jet and dividing by the implicit linear coefficient gives \(E=F(C\delta-gE)\) with \(F=O(2)\). Rotate \(g\) to \((b,0)\). Lagrange inversion gives \(\sum_{k\ge1}(-b\partial_x)^{k-1}F^k/k!\) at the rotated \(C\delta\), starting at degree \(k+1\).

[PROVED] For relative drift \(\rho<1\), changes of both logarithms and hence of log radius and angle cost \(-\log(1-\rho)\). At \(\rho=.75\) this gives a mode sum \(M_0\) bounding the input before affine subtraction, divided by the linear coefficient in modulus. Use Cauchy on complex lines for degrees above \(n\). With \(a=\|C\|B\) and \(P\) the absolute homogeneous sums of \(F\) through \(n\), verify a strict supersolution
\[
 z>a+b\left(P(z)+M_0 (z/\rho)^{n+1}/(1-z/\rho)\right).
\]
If \(y\) is the degree-\(n\) series reversion of \(t-bP(t)\) evaluated at \(a\), coefficient positivity bounds the omitted correction by \((z-y)/b\) before the normal conversion. Contraction on the real hull joining the resulting chart tube to zero selects the same branch throughout. RECT48 uses the full translated polynomial. The ring terms use analogous log bounds at relative drift .36 or .64, translated angular polynomials, exact saturated regimes and absolute discarded products. A disk error \(e\) costs \(j!e(2/(B-h_0))^j\) per physical partial by Cauchy.

[PROVED] `tensor_guards` contracts the Cartesian components, using for \(E=D^2h\)
\[
 b_A=-W^{-3}(2Ep+p\,{\rm tr}E)+3W^{-5}(p^tEp)p
\]
and its derivative. If a disk bound is insufficient, dyadic subboxes retain degrees through nine and pay all higher derivatives by absolute sums. Boxes disjoint from the unit disk may be skipped. The computation includes the weld and every intermediate height along the segment from the base to the weld.

[PROVED] For the base graph put \(T=W^2\), \(U=(1+p_v^2)h_{uu}-2p_up_vh_{uv}+(1+p_u^2)h_{vv}\), and let \(\Delta p>0\) be limb group 5. F2 uses \(f=H=U/W^3\). For F1 rationalize the contracted residual before taking bounds,
\[
 f=H+\Delta p=-Q/D,\qquad Q=U^2-(\Delta p)^2T^3,\qquad
 D=W^3(\Delta p W^3-U)>0.
\]
[PROVED] The denominator test is direct or uses \(|Q|<(\Delta p)^2\) on the disk and the negative central sign of \(U\). `Gram` multiplies bivariate jets through total degree \(m=n-2\), with separate Kronecker slots. Discarded product mass costs \((2m/h_0)^j\) for a partial of order \(j\). Input errors use the full product rule. Some tiles also use the convex hull of Bernstein coefficients of the retained polynomial in a rotated enclosing rectangle. For numerator bounds \(q_0,q_1,q_2\), and bounds \(a,b\) for \(D\log D,D^2\log D\) where the first \(D\) denotes differentiation, the derivative costs before dividing by the denominator lower bound are \(q_1+a q_0\) and \(q_2+2a q_1+(b+a^2)q_0\). `denominator` uses \(|D\log W|\le |p|\,|E|\), \(|D^2\log W|\le |E|^2+|p|\,|D^3h|+2|p|^2|E|^2\) and the product rule for \(D=W^6(\Delta p-H)\) on F1.

[PROVED] Writing \(s=|p|\le.175\), the first three derivatives of \(A\) in unit vector directions have Frobenius bounds \(1,6,32\). Indeed differentiation gives the respective upper bounds
\[
 (\sqrt2+2)s+3s^3,\quad
 \sqrt2+2+(3\sqrt2+15)s^2+15s^4,\quad
 (9\sqrt2+36)s+(15\sqrt2+135)s^3+105s^5.
\]
[PROVED] With weld absolute entry sums \(a,b,c,e\) in orders one through four and intermediate derivative norms \(x,y,z\) in orders two through four, differentiate along the height segment. The extra bounds for \(f,Df,D^2f\) used by `charge` are
\[
 b+ax,\quad c+ay+6ax^2+2xb,\quad
 1.415e+az+3(6axy+by+cx)+32ax^3+18x^2b .
\]
The first two leading contractions use the entrywise bound 1 on \(A\). These estimates leave the small contracted base numerator intact.

## [PROVED] Closed sectors

[PROVED] For \(r\le r_0=10^{-5}\) the angular drift of an arm from its limiting ray is bounded by \(\epsilon=.13(1.05)r_0^{.64}/.64\), by integrating the P9-A curvature and speed estimates. The section opening stays within \(4\epsilon\) of its outer value. The tangent chart lies in \(|\theta|<1.2\) by the two transformed outer directions, convexity of the intervening cone and the verified relative normal displacement below .0002. The disk \(t\le R=1.02\,10^{-5}\) in tangent radius is invariant. The scalar contraction factor is below .0001. Here \(t/r\) is between .999 and 1.02 by the tangent linear map and the displacement bound.

[PROVED] In `terminal_coeff` use Acb coefficients of \(t^\alpha\log^p t\,\theta^q e^{im\theta}\) indexed by integer pairs for \(\alpha,m\) in \(1,\nu\), \(\nu=\pi/\arccos(-1/3)\). Cartesian differentiation sums \(e^{i\sigma\theta}(\partial_{\log t}+i\sigma\partial_\theta)/(2t)\) over signs, with factor \(-i\sigma\) for the second coordinate. For tangent height \(T\), contract
\[
 t\{\Delta T+T_y^2T_{xx}-2T_xT_yT_{xy}+T_x^2T_{yy}
       +{\bf1}_{F1}\Delta p(1+g)^{3/2}\},\qquad g=|DT|^2 .
\]
The only powers at most one cancel by the harmonic identity and the locked quadratic trace. The code also checks their enclosed coefficients against \(10^{-54}\). It uses the exact identities for removal.

[PROVED] Combine like modes below exponent 3.7 and charge the rest with the submultiplicative weight
\[
 R^\alpha|\log R|^p 1.2^q(2+|\alpha|+|m|+p+q)^2 .
\]
After division by \(t\), this weight divided by \(R\) controls the value and two log or angle derivatives. Retained terms check \(-(\alpha-1)\log R>p\). For a discarded term the exponent is at least 3.7 and the finite input log degrees are at most two per factor, with at most six height factors before a binomial tail. Thus the same monotonicity holds. Since the weighted norm of \(g\) is below .01, the binomial tail from degree three costs at most twice the weighted mass of \(t\Delta p\,g^3\).

[PROVED] Denote the resulting bound by \(C\). Before the weld the bounds for \(|f|,r|Df|,r^2|D^2 f|\) are \(2C,6C,40C\). In detail, log and angular derivatives bounded by \(C\) give \(t|\nabla|\le\sqrt2 C\) and \(t^2|\nabla^2|\le4C\) by the polar Hessian formula. Division by \((1+g)^{3/2}\) costs less than \(1.02\) in weighted norm by the binomial majorant. The tangent-to-graph argument has first derivative at most 1.02 and scaled second derivative below .001 by implicit differentiation. These factors fit the displayed allowances.

[PROVED] For the separate height bounds use \(t^{1.64-j}\) times the differentiated mode sums, retaining the exact leading harmonic Frobenius factor \(2^{(j-1)/2}|(\nu)_{\underline j}|\) for \(j\ge1\) and the smaller Hessian operator factor \(|(\nu)_{\underline2}|\). `tips_eval` applies the implicit chain rule, with multiplicities 3 at order three and 6, 4, 3 at order four. For the scaled divergence use \(b_A=-2(I-pp^t/W^2)Ep/W^3-pH/W^2\). The positive excess \(\nu-1.64\) controls the limiting weighted jets.

[PROVED] At a tip each contributing longitudinal distance satisfies \(x\le r\), with \(r\le9x\) on the small active support. For the final P9-A parameter interval of length \(2^{-52}\), the P4-C disk transfer gives the unmasked \(j\)-th profile derivative bound
\(10^5j!20^j(x^{4.5-j}+10^{-48}x^{2.9-j})\).
Indeed the longitudinal component exceeds .50 in modulus, \(s\le3x\), and the inverse disk of radius \(x/20\) fits the transferred germ. Applying the masks to this estimate and the regular interval rows bounds \(h,p,D^2h,rD^3h,r^{2.36}D^4h\) of each profile component by \(10^{-20}x,10^{-20}x,10^{-20},10^{-17},10^{-10}\), before the remaining univariate multipliers. `tip_perturbation` adds two profiles, tensor multiplicities and those multipliers. Each term in `charge` is nondecreasing after weighting by \(1,r,r^3\), respectively. The costs are below \(10^{-16},10^{-15},10^{-11}\). With \(q_0=2C+10^{-16}, q_1=6C+10^{-15}\) the sector energy lies in \([0,2r_0(q_0^2+q_1^2)]\), including the entire radial limit.


## [PROVED] Integrals and benchmark

[PROVED] In normalized coordinates \(X,Y\) about a cell center the degree \(k=i+j\) moment is
\[
 \int X^iY^j\,dA=\frac{h_0^2}{k+2}\oint X^iY^j(X\,dY-Y\,dX).
\]
The polynomial path and the true path lie in the unit disk by construction. Position and derivative errors \(e,d_1\) cost \(2((k+1)e\,{\rm speed}+d_1)\) before the prefactor, by telescoping the product. Gauss–Legendre on straight segments is exact. On each other polynomial path, enclose nodes and weights in Arb and charge \(4ML^k(2.2)^{-2N}/(1-1/2.2)\). Here \(M,L\) bound the determinant and coordinate magnitudes on the parameter disk of radius 2.2 by absolute coefficient sums. This follows by truncating at degree \(2N-1\), positivity of weights and their sum 2.

[PROVED] Square the contracted jets for \(Q,\partial_iQ\) before integrating. Bound their norm errors by pointwise errors times the square root of area. Use the denominator interval and the triangle inequality in both directions for the log-derivative term and weld. For cells with upper radius at most .012 use zero lower and the supremum upper bound instead. Multiply by the corresponding extrema of the positive weights. With P9-A's four direction-angle rows, the seven locked zero errors of P4-C and the volume row this gives
\[
 \eta_{\rm int}^2=\sum_f\int_{\Omega_f}
 (|f_f|^2/d+d|Df_f|^2)\,dA,\quad
 \eta_{J_K}^2=\eta_{\rm int}^2+\eta_{\rm ang,J_K}^2+|v_{12}-1|^2 .
\]

[PROVED] For surface area expand \(\sqrt{1+|p|^2}\) to second order in the change of \(|p|^2\), paying the cubic remainder divided by 16, the truncated gradient products, and \(|\Delta p_{\rm weld}|\) by the Lipschitz bound. F1 has origin at the Z12 site, so the origin contribution is zero and outward flux gives \(v_{12}=4\int_{\Omega_1}(h-y\cdot p)\,dA\). Here \(|y|<.49\). Integrate this polynomial directly with its errors and intersect with the enclosure obtained by subtracting .55 from the integrand and restoring .55 times the P9-A planar area before multiplying by four. In a sector the affine jet contributes exactly the constant \(h_i-y_i\cdot p_i\) and the gradient deviation costs at most \((|y_i|+2r_0)\sup|p-p_i|\). The common subtraction reduces sensitivity to sector area uncertainty.

[PROVED] These are outward summaries of the full-face and cell enclosures.

| Output | Lower | Upper |
|---|---:|---:|
| \(\eta_{\rm int}\) | 5.30742e−12 | 5.91921e−12 |
| \(\eta_{\rm ang,J_K}\) | 6.56965e−14 | 7.14811e−14 |
| \(\eta_{J_K}\) | 5.30782e−12 | 5.92003e−12 |
| \(v_{12}\) direct | .9999999999996190 | 1.0000000000004229 |
| \(v_{12}\) intersected | .9999999999999741 | 1.0000000000000674 |
| \(A_1\) | .43801317402927 | .43801317403525 |
| \(A_2\) | .30522875295197 | .30522875296525 |
| \(A_{3,\rm quarter}\) | .1381479051899790 | .1381479051899791 |
| \(S_{\rm cell}=6(A_1+A_2+A_{3,\rm quarter})\) | 5.28833899302735 | 5.28833899314279 |
| \(S_K-S_{\rm cell}\) | .01793702690959 | .01793702702946 |

[PROVED] The [paper3 curved BCC benchmark](../../paper3/supplement/REPRODUCIBILITY.md) is the pinned [S19a](../../experiments/results/S19a_kelvin_weierstrass_cert.json) gate 19A.1 enclosure \([5.30627602005238312389915,5.30627602005680429263751]\), imported outward at 224 bits. A flat regular truncated octahedron of edge \(a\) has area \(6(1+2\sqrt3)a^2\) and volume \(8\sqrt2\,a^3\). Its unit-volume area is \(3(1+2\sqrt3)/4^{2/3}\). The proposed \(3\,2^{-1/3}(1+2\sqrt3)\) is twice the flat area.

## [PROVED] Chamber orientation and global degree

[PROVED] `incidence` works in doubled coordinates with formal vertex parameters, modulo period 4. It applies signed coordinate permutations, adding \((2,2,2)\) for odd permutations. F1 and F2 planar counterclockwise orders are reversed for the positive normal since \(U\times V=-N\). The second F2 half is the image under \((x,y,z)\mapsto(1-z,1-y,1-x)\). The F3 loop in the \(yz\)-plane faces positive \(x\). Orientation-reversing images reverse the boundary order. Both lifts of each face are stored with their sites, with opposite induced boundary orientations. P9-A incidence identifies the actual shared arcs by the mirror, cyclic e48 and axial symmetries. Face stabilizers act by the same parity and mirror rules.

[PROVED] There are 24, 24, 6 faces, 92 triple edges and 46 vertices. Each chamber has a connected oriented boundary with opposite ordered edges, trivalent vertices and Euler characteristic two, hence a sphere. There are two Z12 and six Z14 chambers. The four edge germs and six distinct pairs at each vertex give the tetrahedral link with four incident chambers. Coning the chamber spheres gives the closed oriented abstract complex with compatible lifts needed in [P4-B §5](../p4b_nonlinear_lipschitz_and_guards.md).

[PROVED] For sites \(0,B=(.5,0,1)\) on F1 the common foot is zero and normal coordinates are \(0,\sqrt5/2\). For \(B,(0,1,.5)\) on F2 the foot is \((1/\sqrt8,0)\) and normal coordinates are \(\mp\sqrt{3/8}\). Bound height by integrating the certified slope via the fan center from a known vertex on F1 and from zero height on F2. Subtract slope times planar distance to the foot on both sides. Unit supports exceed \((.404062,.425600)\) and \((.456687,.456687)\). F3 has sites \((\pm.5,0,1)\) and support .5. For the planar F3 boundary about \((0,0,1)\), the mirror equations give \(|dz/dy|\le\sqrt5|p|/(2-|p|)\) on e12 and \(-du/dv\in(\sqrt2\pm|p|)/(\sqrt3\pm|p|)\) in interval notation on e24. Both e24 coordinates decrease and planar supports exceed .283 and .184 respectively. The reflected quarters wind once.

[PROVED] For admissible shared, equivariant material displacements in \(B(10^{-6})\), P4-B bounds position and derivative changes by \(2.8\,10^{-6}\) and \(2\,10^{-6}\). The projected Jacobian exceeds .999996 and the star-domain path bound gives positive lower Lipschitz factor \(1-5.75\,10^{-6}\). The area vector changes by less than \(3\,10^{-6}\). The mirror remains a planar star disk, and all spatial unit supports stay above .37. Coning from either site now has positive Jacobian away from the apex. Pairing the opposite cones gives
\[
 0<\deg\le\{24[(\sqrt5/2)\bar A_1+2\sqrt{3/8}\,\bar A_2]+6\bar A_3\}/24
 <1.122 ,
\]
where the first two areas include the area-vector drift and the whole mirror uses the isoperimetric bound from perimeter \(4(.30+.60)(1+2\,10^{-6})\). The factor 24 is three times torus volume. The degree is one.

[PROVED] Positive support gives locally one-to-one radial projection even at a boundary point by local \(C^1\) extension. Compactness, bounded lifts and the single cone apex give finite fibers. At an isolated preimage, nearby interior images contain regular values avoiding lower strata, so the local degree is positive. Degree one forces a single preimage everywhere. The P4-B area drift \(30.30\,10^{-6}\) also leaves a margin above .017906 on this ball.


## [MEASURED] Replay

[MEASURED] Run at the worktree root. The default worker count is 6 and the supported range is 1 through 18.

~~~sh
"$HOME/project-kelvin/.venv/bin/python" -B research_v2/cert/c1_bulk_residual_and_area.py --workers 12
"$HOME/project-kelvin/.venv/bin/python" -B research_v2/cert/c1_bulk_residual_and_area.py --workers 12 --verify
~~~

[PROVED] Both invocations deliberately return **exit 2** after a completed computation because the original P6-A vector fails. A matching replay prints `REPLAY MATCH all deterministic fields`. A missing input, hash mismatch, unverified cell, failed replacement inequality or replay difference aborts before that message. Optimized execution is refused. The build replaces the certificate by a pending marker while computing. Verification reads the archived result without writing.

[PROVED] The driver checks SHA-256 pins for the frozen inputs, P9-A archive, S19a, theory documents and supporting code. The source and ordered binary interval tuples of each face reduction are hashed in the JSON. The cached python-flint 0.9.0 backend uses 224-bit Arb/Acb. Subdivision choices may use floating estimates. Strict interval comparisons precede outward display conversions. Replay recomputes the panels, cell reductions, counterexample, incidence and conditional P7-A calculation, comparing every field except the measurements block.


[MEASURED] A separate diagnostic compared the bivariate height coefficients through order four with P9-A directional series. For each of six corners and nine radial regions it used the geometric middle radius and a ray toward the fan center (adding .15 in the second direction at the symmetry corner). The directions were \((1,0),(0,1),(1,1),(1,-1),(1,2)\). All 1,350 pairs of intervals overlapped. This diagnostic supplies no bounds for the partition.


[MEASURED] With 12 workers the build took **341.222 s** with peak single-process RSS **319,832,064 bytes**. The full replay took **310.608 s** with peak single-process RSS **337,231,872 bytes**. It printed `REPLAY MATCH all deterministic fields`. Both processes exited 2 as specified. Times run from driver entry through proof reduction, excluding final output. RSS is the maximum reported for the driver, backend or a child on macOS, excluding any sum of shared pages across workers.

