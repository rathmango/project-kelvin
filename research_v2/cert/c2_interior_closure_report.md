# P10-C2 · Finite interior audit

[OPEN] **Goal A remains open.** The upper bound for \(q\) exceeds one. The exact matrix calculation resolves two central reference squares of combined planar area below \(4.133\,10^{-7}\), the affine jets, pressure and the imported terminal form. The remaining finite region has only a coarse bound. The JSON leaves the unconditional inverse and Newton fields null. This result gives no lower bound against existence.

[PROVED] **The full finite F1 signed volume residual has norm below .144920.** This replaces one premise of the inverse test by a proved, looser bound. The tighter requested .00061 is still unverified. With input correction, the P10-C1v3 edge and five tips, and its terminal volume allowance, \(G<.145329\).

[CONDITIONAL] With this volume estimate, \(Z_{\rm fin}\le38\) and \(F_{\rm fin}\le.003\) suffice. In particular no further volume improvement is needed for the two requested material and strong budgets.

## [PROVED] Geometry and coverage

[PROVED] The [checker](c2_interior_grams_and_closure.py) checks 61 dependency hashes and exports its own hash in the [record](c2_interior_closure_cert.json). It uses P10-A's revised two curvature guards, the resulting rank-797 P7-A comparison, all 32 P10-B guards and the P10-C1v3 dyadics. The older projector report supplies elementary bounds on individual functions only. Its rejected field extension is unused.

[PROVED] Take the [P10-A](c1_bulk_report.md) cells exactly, including their implicit common seams, with 6,765 and 6,090 cells before reflection. Restrict each of the three terminal sectors on each half-face by removing its closed matched subcap at \(r_0=e^{-32}\). The cap sides coincide with the two actual arms, the axis copy being halved at the mirror. By [P10-B](c1_charts_report.md), in the deep part \(\|P^{-1}DF-I\|<.001\), \(\|P\|\le1\) and \(|\det DF|>.97\). Integration along rays gives outer radius below \(1.001r_0<10^{-5}\) and above \(.97(.999)r_0/(1.001)^2>10^{-14}\). By injectivity and P10-A's connected circular sections the subcap contains the whole incident section below this lower radius. Every remaining point has \(d\ge10^{-14}\). Boundary circles can be assigned either way for area and energy.

[PROVED] Multiplicities after reflection are \(1,2,2\). Each whole subcap has area between \(.97\) and \(1.001^2\) times \(\alpha r_0^2/2\). The P9-A Green enclosures, both before and after subtracting this interval, lie inside the corresponding P10-A enclosures. The exact set subtraction establishes disjointness. The independent area checks alone would be insufficient. All recorded area endpoints are outward multiples of \(2^{-180}\).

## [PROVED] Signed F1 estimate

[PROVED] Use the [uncut design](c2_unified_tails_report.md) on the whole reference pentagon \(D\). Write \(Y\) for the exact welded map, \(J=|\det DY|\), \(J_0=|\Omega_1|/|D|\). Split the smooth vertex, trig and polynomial part \((w_s,z_s)\) from polar, packet, bubble and cone terms. The vector saved as **smooth_row** times \(2^{-188}\) approximates
\[
 12 J_0\int_D z_s\,dx-e_{355}.
\]
Both reflected halves enter before subtraction and the norm. Its norm is below .016855, including the \(4.62\,10^{-18}\) rounding and moment error. The cost of removing the smooth subcaps is below \(10^{-24}\). Indeed the P10-C1v3 terminal disk has reference radius below \(4.3\,10^{-14}\), vertex displacement below .48, trig factors with a vanishing distance, and polynomial product with two vanishing distances and divided polynomial below 154. Thus displacement is below 2, and \(12(1.006)2\) times the removed area suffices. Each other term is bounded on a superset of its finite support in absolute norm. The signed remainder has no duplicated terms.

[PROVED] For the determinant estimate set \(Q=(Y_{\rm arc}-{\rm secant})/[t(1-t)]\), \(L=t(1-t)Q'\) and replace Q in the nominal map by its midpoint value. Use 95 P9-A Taylor solves for the two fractions, reflecting the signed half of 12. At interior centers \(c=j/64\) with step \(h=1/128\), let \(a=\min(c,1-c)-h\). Since \(L=Y'_{\rm arc}-{\rm chord}-(1-2t)Q\), bound \(\sup |L|\) by
\[
 (|L(c)|+.072ha^{-.36}+2h|Q(c)|)/(1-h/[a(1-a)]).
\]
Integrate \(Q'\) to get its variation. At the ends use outward distance \(l\le3/128\). The velocity oscillation from \(1/64\) is at most \(.072(1/64)^{.64}/.64+10^{-7}\). Divide its average by \(1-l\) for Q. The difference of the actual and averaged velocities costs at most \(.072l^{.64}/1.64+10^{-7}\) by integrating \(u|Y''(u)|/l\). Add \(l|Q|\) for L. Here the regular curvature guard is from the 4,706-panel projector check. The exceptional terminal fractions below \(2^{-51}\) cost less than \(10^{-7}\) using the stated terminal constant 100.

[PROVED] On 8,099 boxes enclose the nominal rational determinant after polynomial cancellation of \(J_0\). The derivative error from \(h_i Q_i\) costs at most \(|Dh_i|\,|\Delta Q_i|+h_i |L_i|/(r_i r_{i+1})\). Cancel the two incident distances as in P10-C1. A Frobenius perturbation \(b\) of A costs at most \(b(\|A\|_F+b/2)\) in determinant. Charging whole boxes at the boundary gives \(J<.313674,\ \|J-J_0\|_2<.040277\).

[PROVED] Polynomial moments use the exact dyadic recurrence in monomial coordinates. Integrate a homogeneous term of degree k by the boundary determinant divided by \(k+2\). Degree through 102, including both distance products, is exact with 52 Gauss nodes per side. Trig moments use a rotated five-triangle fan and one \(96^2\) Gauss product, with one coordinate complex at a time on log ellipse .9. The norm of the position is bounded by \(1+a\), \(a=(e^{.9}-1)/2\), and the sum of real overshoot and imaginary change is at most a. The cubic weight denominator is rotation invariant, hence constant plus a multiple of \(x^2+y^2\). Substitution gives constant above 1.894 and quadratic coefficient of magnitude below .383. Thus the modulus exceeds .7. Each factor costs below \(200e^{24\pi a}\). Summing the geometric Chebyshev tail from degree 192, including the Gauss and integral norms, fan Jacobian and both axes, costs at most
\[
 40(200e^{24\pi a})^2e^{-192(.9)}/(1-e^{-.9}).
\]
The checker adds factor radii and signed 192-bit rounding before cyclic summation.

[PROVED] Use the resulting trace moments to bound \(12\|J-J_0\|_2\|z_s-\bar z_s\|_2<.052369\), centering each group separately. For the planar term use \(\int_{\Omega_1}|p|^2\le(1+\sup W)(A_1-|\Omega_1|)\). Its cost \(12\sqrt{\sup J}\|p\|_{L^2(\Omega_1)}\|w_s\|_{L^2(D)}\) is below .051935.

[PROVED] Polar terms cost below .023339. In \(v=\log(2t)\) integrate the 76 raw radial products with \(e^{2v}/4\) using 128 equal panels on \([-32,0]\), order 74. On log ellipse .95 the real overshoot and imaginary width are below .061 and .14. The powers through 40, two log powers, Gaussian and fifth-power rim in the archived list give modulus below \(10^5\) for each raw function. The geometric Gauss allowance per entry is \(128\,10^{10}e^{-148(.95)}/(1-e^{-.95})\). Below -32 all raw functions are below \(10^{-16}\) by their decreasing exponential envelopes, adding less than \(10^{-58}\). Apply the exact radial change, integrate by Legendre orthogonality after subtracting adjacent coefficients two degrees apart, and add the two linear traces in norm. The five sectors have disjoint interiors. Cauchy costs \(12\sqrt{|\Omega_1|\sup J}\). For the vertical bubbles use \(|P_j-P_{j+2}|\le2\), Gaussian at most one and radial integral \(.015^2/30\), giving \(1.30\,10^{-7}\).

[PROVED] The packet cost is below .000373. The P8-B harmonic integral is the positive Poisson extension on the strip of \(e^{1.5v}e^{-(v-v_j)^2/(2\sigma^2)}\) on its generating side. Translate the Fourier contour to zero real exponent, crossing no poles since \(1.5<\pi/\alpha\). Its moment with \(e^{mv}\), \(m=1.4<\pi/\alpha\), integrated also in angle, is
\[
 \sqrt{2\pi}\sigma e^{(m+1.5)v_j+(m+1.5)^2\sigma^2/2}\tan(m\alpha/2)/m .
\]
This follows by translating to exponent \(-m\) and integrating the sine ratio. On the rim support, outgoing speeds in \((.48,.60)\) give \(e^v\le .5(1.25)/\cos(3\pi/10)\) by resolving the reference ray coordinates. Bound the remaining power \(e^{(2-m)v}\) there. The change of area costs at most \(1.25\sin(2\pi/5)/\sin\alpha\) after extracting \(e^{2v}\). Multiply by the actual packet row norms, \(12(1.006)\sup J\), and the incidence counts.

[PROVED] For the cone only the normal row survives in \(z-p\cdot w\). In the A link the \(-1\) unit eigenvector is \((1/2,-1/2,-1/\sqrt2,0)\). The two incident rows have opposite projections there, each of norm at most \(1/2\). The U link has no such channel. The sine difference divided by \(1+\cos(\alpha\xi)\) reduces to \(\sin((\alpha/2-\theta)\xi)/\cos(\alpha\xi/2)\), \(\xi=1.5+ik\). On the orthogonal complement bound the numerator by \(2\cosh(\alpha k)\) and use the least remaining denominator. Length phases and real and imaginary pairing preserve the row estimate. Add the common correction with \(|\ell|<10^{-12}\) in norm. Integrating the squared kernel on 896 interval boxes including the input Gram correction gives amplitude below 1.10. For each mask bound \(\int q(u)e^{3.5u}du\) by 4,096 monotone upper steps and the exact left tail. Combine the two disjoint input groups in squares. The five sectors, determinant bound \(1.287^2\) and factor \(12(1.006)\) give cost below .000050248.

## [PROVED] Central Grams and scalar rows

[PROVED] On each face restrict the exact map to \(|x|,|y|\le b=1/2048\) in reference coordinates. All tip radii in the reference exceed .5. The physical distances exceed .14 by the center tests and image radii, hence only vertex, trig and polynomial terms occur. Use the P9-A implicit arc series, P10-A order-28 outer height with its analytic remainder, and on F1 the b weld. Its longitudinal series has linear coefficient above .014 in modulus and derivative perturbation below .0001 on the half disk. The disk of radius .006 about \(-.03887\) lies inside the image by the boundary estimate. Revert the exact profile through third order. Both endpoint switches equal one there. On F2 the two switches vanish. The reflected material integrals double, including the odd F2 component in the strong row.

[PROVED] Apply the inverse of the divided Taylor substitution through order three. With \(A=I/W-pp^T/W^3\) and \(b_A=\operatorname{div}A\), the scalar strong row is
\[
 -A:D^2z-b_A\cdot Dz+
 \sum_i[p_i(A:D^2w_i+b_A\cdot Dw_i)+2 Dp_i^TA Dw_i]
 -{\bf1}_{F1}\delta P.
\]
This already cancels undifferentiated \(w\). Differentiate it in two dual slots. Apply \(d^{-1/2},d^{1/2},d^{1/2}\) and the 30 material weights of P8-B §8, including symmetric multiplicities.

[PROVED] The degree-20 trial Taylor expansion has component operator bound \(10^7\) for the untruncated function on the reference bidisk of radius \(B=.05\). Propagate absolute recurrence coefficients and use the certified row sums, \(|d_i|<1\), \(|W_i|,|h_i|<3\) and nonpositive trig growth there. For a derivative of order j the discarded shells cost at most
\[
 10^7(22)21^j(b/B)^{21}b^{-j}/(1-2b/B).
\]
The full bilinear forms extend to bidisks of radius \(R=1/256,1/128\) respectively. To transport derivatives bound the inverse Jacobian column sums by I, and the component sums of the second and third map derivatives by H and T. From reference bounds \(a_j\) use \(p_1=Ia_1,\ p_2=I^2(a_2+Hp_1),\ p_3=I^3(a_3+3Hp_2+Tp_1)\). The verified graph entries satisfy \(|p_i|\le.251\) and derivative bounds 101 through order three of the height. Thus \(|W^{-1}|<1.1\), entries of \(A,DA,b_A,Db_A\) cost below \(2,10^3,2\,10^3,10^7\) by the product rule. Each strong component is bounded by \(10^{10}\max(a_0,p_1,p_2,p_3)\) including pressure. The analogous material bound uses 300.

[PROVED] For the positive 36 by 36 rule on each upper half, the Cauchy bound for a form with supremum M on unit arguments is \(4(4b^2)M(b/R)^{72}/(1-b/R)^2\). Sum the two geometric tails where either variable has degree at least 72. The factor includes both integral and Gauss norms. The determinant modulus is below one. At the nodes use 231 shared monomials and exact signed 192-bit factors with 160 and 184 fractional bits. FLINT forms the rectangular products and congruences exactly. An operator error \(\delta\) before squaring costs \((2\sqrt{\operatorname{tr}K}+\delta)\delta\) for computed Gram K. Combined central spectral errors are below \(3\,10^{-19}\) and \(5.7\,10^{-24}\). Gram hashes use lower triangles in row order with 96 signed little-endian bytes per integer and exponent \(-688\).

[PROVED] The 91 separate rows are one pressure and nine affine entries per copy for ten copies. The two limiting slopes determine the physical derivative by solving the incident planar tangent system, reversing the F2 A order. Congruence with orthogonal reflection preserves each copy's Gram. Packing uses 188 fractional bits with Gram error below \(10^{-48}\). For every generalized comparison subtract all scalar Gram errors from \(s^2(1-3.211\,10^{-14})I-K\). A floating Cholesky inverse only proposes a change of coordinates. Its 224-bit Arb congruence has row-sum distance below \(10^{-8}\) from identity, proving nonsingularity and positivity. Very large targets are divided by a positive scalar first.

[PROVED] The central material and strong prices are below .020 and \(2.1\,10^{-8}\). Adding the affine and pressure matrix gives material below 6.625. Adding the P10-C1v3 joint terminal matrix directly gives below 50.5, with the disjoint check below 50.788. These intermediate bounds exclude every other finite point.

## [PROVED] Conservative complement and failed test

[PROVED] The unsummed part is exactly the restricted P10-A region minus the central squares. For a global estimate use the elementary function bounds at the end of the [projector report](c2_projector_tails_report.md). They apply to the new coefficients because each field entry is below .321, trace row norms below 3, the absolute polynomial step bound is 10, and the radial and index arrays are identical. The same log-Gaussian derivative bound applies to bubbles. In fact their reference centers in log radius range from \(\log(.015)-9.95\) to \(\log(.015)-.2\). Extracting \(t^{1.64}\) costs below \(10^5\) by completing the square. Three log derivatives and the fourth-power rim cost below \(10^8\) more, and the angular degree is at most 15. Even after the polar coordinate change and summing all bubble rows this fits \(10^{50}t^{1.64-j}\).

[PROVED] For reference tip distance t, the chord weight derivative bound 100 and the two quotient bounds below .06 give \(\|DY\|<10^5\) by the same distance cancellations. Hence \(t\ge10^{-20}\). With \(t_0=10^{-20}\), use \(D_j=10^{27}t_0^{1.64-j}\) for map derivatives of orders 2 and 3. The smooth \(10^{69}t^{2-j}\) and polar \(10^{50}t^{1.64-j}\) estimates in the projector report allow \(m_j=10^{73}\max(1,t_0^{1.64-j})\) on a unit input, including affine terms and all tensor components. Apply the same chain bounds as above with inverse norm 100 and \(D_2,D_3\). The local affine removal in orders 0 and 1 costs below 100 in each by the affine row check. Use the actual powers of d and total planar area below one. For the strong operator, the order-two and order-one coefficient tensors and their gradients cost respectively \(2,5H,3H,5T+22H^2\) with \(H=.23d^{-.36}, T=.11d^{-1.36}\), by P4-A product differentiation.

[PROVED] The cone has zero affine jet. Use P5-B's sector prices 21.113274 and \(4.657(9.614)\), and multiplier bound 25 times the largest radial log derivative through order three. Each of the two masks has width above one. Use its absolute polynomial derivative sums, both recovery lists bounded by 2, and the P10-B pullback 3.242. The factor \(10^4\) covers ten sectors, input normalization and forming the vertical row by multiplication with \(W,p\). The latter product has scaled derivatives below 10 through order three by the P10-A weighted guards, hence binomial product cost below 100 per multiplier. The weighted strong cost on a zero-jet field is below 100 times material by the same coefficient estimates. Add all pieces in norm before squaring.

[PROVED] This gives scalar Loewner debits \(\gamma_Z^2I,\gamma_F^2I\) on the remaining finite region. The bounds \(\gamma_Z<7.536\,10^{153},\ \gamma_F<1.508\,10^{154}\) are far too large for the inverse. The checker verifies the generalized comparisons with these debits, including the direct terminal sum, and separately adds the disjoint squares. These estimates give \(q<6.361\,10^{155}\), which cannot establish \(q<1\).

[OPEN] The missing calculation is a sharp continuum Gram on the rest of both faces. It must retain the cancellations between the continuous Mellin field, packets, bubbles, direct field, pressure and the local affine subtraction, with valid treatment at every chart, mask, rim, distance and height knot. The scalar debit does not supply these individual cross products. Neither nominal fine-grid value enters the test.

## [CONDITIONAL] Coupled inverse and Newton comparison

[PROVED] P10-A gives \(\eta_{J_K}<5.92003\,10^{-12}\), degree one on \(B(10^{-6})\) and curved margin above .017906 there after the P4-B area drift. The P4-B guard implication gives \(L\le1629\) on the smaller ball. The imported input defect is charged by the factor \(g=(1-3.211\,10^{-14})^{-1/2}\).

[CONDITIONAL] Combine disjoint strong and material integrals in squares, volume uncertainties in norm, then the volume row with the independent edge output in squares. Use the pinned upper endpoints in \(F'=F+c_{\rm tr}Z,\ Z'=\sqrt{1+c_p^2}Z\). Put \(z_*=Z'+26F'\), \(h_*=G+42.2F'\), \(q=\sqrt{\beta^2+h_*^2}\), \(t=\sqrt{b_{\rm har}^2+z_*^2}/(1-q)\) and \(M=\sqrt{(26+42.2t)^2+t^2}\). With \(Z_{\rm fin}\le38\) and the proved volume charge the following are outward ceilings.

| Status | Assumed finite strong bound | q | M | \(2M^2L\eta\) | \(2M\eta\) |
|---|---:|---:|---:|---:|---:|
| [CONDITIONAL] | .00065 | .252410 | 6201 | .741431 | 7.341e-8 |
| [CONDITIONAL] | .0015 | .274762 | 6392 | .787801 | 7.568e-8 |
| [CONDITIONAL] | .003 | .323978 | 6856 | .906565 | 8.118e-8 |

[CONDITIONAL] Only under the missing hypotheses do both strict Newton comparisons follow, putting the solution in the embeddedness and Kelvin-margin ball. The separate **brief** case records the tighter requested volume premise and gives \(M<5643\).

## [MEASURED] Replay

[MEASURED] Run from this directory with the project interpreter. Both runs exited 2 after completing the audit. The second reported a byte-identical JSON match. An assertion failure or a byte mismatch raises separately.

~~~sh
"$HOME/project-kelvin/.venv/bin/python" -B c2_interior_grams_and_closure.py --workers 12
"$HOME/project-kelvin/.venv/bin/python" -B c2_interior_grams_and_closure.py --verify --workers 16
~~~

[MEASURED] Wall times were 65.87 s and 64.21 s. Parent peak RSS was 2,095.89 and 2,092.16 MiB respectively. These figures exclude concurrent child totals. The JSON SHA-256 was 4f54b8c1c74e09dec2da1b0885aec90d441d6e8515a70a4932295f6d5f036a04. Timings are excluded from replay.
