# P6-A · Matched charts on the welded center

[Verifier](verify_p6a_charts_and_budget.py) · [samples and interval comparisons](p6a_chart_results.json) · [P5-B](p5b_continuum_compact_K_proof.md) · [exact center](exact_smooth_center.py) · [P4-C](p4c_smooth_center_and_continuum_M.md)

## Decision

**[MEASURED] Both orders pass the sampled P5-B tests at \(w=.81\) and .90, including the actual deep-cap region.** The largest cubic coefficient ratios at .81 are .2231 of the potential allowance and .0490 of the differentiated drift allowance. The tight geometry is the deep pullback (1.03694 vs 1.08), slope (.171573 vs .175) and \(W\) (1.01462 vs 1.02). Applying the deep Jacobi test to all of \(r\le.03\) fails for \(DE,Db\). That stronger comparison is unnecessary for the P5-B proof.

**[CONDITIONAL]** With at least 16% upward padding on the numerical guard inputs, the new cubic design has **rank 1,602, \(\beta<.133906,\ b_{\rm har}<85.679,\ M_{\mathcal L}<5553\)** at \(z_*=60,h_*=.15\). The same rank at width .81 gives \(\beta<.207989\). Holding the original 1,994-row profile fixed gives \(\beta<.081715\). These are 180-bit scalar implications of new guard assumptions and the standing global hypotheses of P5-B.

**[OPEN] Bridge 6-A is BLOCKED as a continuum certificate.** No universal chart enclosure follows from finitely many probes with padding. No finite preimage Gram for these moments was assumed verified. The computations identify explicit charts and testable constants for a certification run.

## 1. Common geometry and orientations

**[PROVED formulas, conditional on the regular center branches of P4-C]** Work on the two full planar domains. Use the implicit center in real arithmetic, including its endpoint, axial and vertical weld masks. Let \(X(U)=(U,h(U))\) in a face frame, \(p=Dh,\ W=\sqrt{1+|p|^2},\ \nu=(-p,1)/W,\ H=\mathrm{div}(p/W)\). Take \(s\) to be **spatial** arclength on the common curve, \(Y(s)\) its planar projection, \(T=(X\circ Y)_s\), \(N\) the inward unit conormal in the same graph frame. A subscript P denotes planar components. With \(x=\log(s/(L-s)),\ \rho=s(1-s/L)\), let \(N=\epsilon\,\nu\times T\) using the component cross product in that frame.

| face | side | direction | \(\epsilon\) |
|---|---|---|---:|
| F1 | 1a | rotated A to U | −1 |
| F1 | 1b | A to U | +1 |
| F1 | 12 | negative A to positive A, through regular midpoint | +1 |
| F2 | 24 | D to A | +1 |
| F2 | 48 | A to U | +1 |
| F2 | 8 | negative U to positive U | −1 |

Here \(A=24k,\ U=16i,\ D=6d\). Other sides are reflected in \(v\), with height parity even on F1 and odd on F2. Use the same \(s\) before cyclic projection on 1a. The axis 8 has no high strip or angle row but supplies the second cap arm at U. For all comparisons use Euclidean tensor norms with all mixed multiplicities and spectral norms between symmetric jet spaces. These control the contractions by Cauchy.

## 2. A finite-jet strip with smoothing in depth

**[PROVED construction]** First make an analytic change to the arclength half-plane,
\[
 a+iv=\frac{L}{1+e^{-x-iy}},\quad u=\log(a/(L-a)),\quad R=a(1-a/L).
\]
For \(0\le y\le .90<\pi/2\), \(0<a<L\), \(v\ge0\). All edge coefficients below are functions of \(u\) evaluated at arclength \(a\). Define
\[
 A=R(-T_s+H\nu)_{\rm P},\qquad
 C=R^2[-N_{ss}+2\langle T,N_s\rangle H\nu
       +(\partial_{N_{\rm P}}H)\nu+H\partial_{N_{\rm P}}\nu]_{\rm P}.
\]
Use a fixed symmetric integral \(M_y f(u)=\int_{-1}^1(1-t^2)^4 f(u+ty/4)\,dt/\int_{-1}^1(1-t^2)^4\,dt\). The two explicit planar charts are
\[
 F_j(x,y)=Y(a)+v N_{\rm P}(a)
        +\frac{v^2}{2R} M_y A(u)
        +{\bf1}_{j=3}\frac{v^3}{6R^2} M_y C(u).
\]
The sign of \(N\) gives the interior direction. The logistic factors obey \(a(-x,y)=L-a(x,y)\) and \(v(-x,y)=v(x,y)\). The even kernel preserves reversal, hence parity, including e12. At zero the spatial derivatives are \(\rho T,\rho N\).

To see the order, temporarily prescribe \(Z=X(F)\) in the \((a,v)\) plane. In conformal coordinates \(Z_{vv}=-Z_{aa}+\omega^2H\nu\) and \((\omega^2)_v=2T\cdot N_s\) on the side. The displayed \(A,C\) are exactly the two planar Taylor numerators from this equation and its \(v\) derivative. No conformal extension theorem is needed. At \(v=0\) the normal part of \(Z_{aa}+Z_{vv}\) is \(H\nu\) by taking the second fundamental form on the orthonormal pair. Thus the planar prescription forces the full vector identity since \(\nu\) has nonzero vertical component. Differentiating the metric gives \(g_{aa,v}=g_{vv,v}=2T\cdot N_s,\ g_{av,v}=0\). Consequently the first derivative of the normal part agrees with the derivative of \(\omega^2H\nu\) in the normal direction, and the planar cubic prescription forces the full differentiated identity. For the two conformality errors \(U=|Z_a|^2-|Z_v|^2,\ V_0=2Z_a\cdot Z_v\),
\[
 U_a+(V_0)_v=2 Z_a\cdot\Delta Z,\qquad (V_0)_a-U_v=2Z_v\cdot\Delta Z .
\]
They therefore vanish through order \(j-1\). Analytic precomposition preserves this order.

**[PROVED regularity on open sides]** On compact regular pieces including the joined knots, \(Y\) is \(C^4\), \(N\) is \(C^3\), \(A\) is \(C^2\), and \(C\) is \(C^1\). Only \(A\) uses second derivatives in the quadratic prescription. The cubic needs third derivatives. Symmetry gives \(M_y A-A=O(y^2)\), while \(M_y C-C=O(y)\). For an order-\(k\) derivative in \((u,y)\) of either convolution use the integral of \(f^{(k)}(u+ty/4)(t/4)^b\) against the kernel for \(b\) depth derivatives. For \(k>l\), \(l=2,1\) respectively, integrate \(k-l\) times by parts in \(t\), moving those derivatives to the polynomial weight at a cost \((4/y)^{k-l}\). This also defines the derivative for nonsmooth data by approximation. There are no endpoint terms. Taylor remainders at a fixed foot are then bounded through order three with orders \(O(y^{4-k})\) after restoring the quadratic or cubic prefactors and subtracting the degree-three jet (on a fixed regular patch). This argument for the unsmoothed \(vN\) uses the bounded third derivative of \(N\). In particular the chart is \(C^3\) across the knots for positive depth. The indicated metric errors and their first two derivatives have orders \(y^{j-k}\) for \(k=0,1,2\). The normalized drift loses one power by the divergence formula in dimension two. This proves the local orders, without a uniform numerical constant at the ends. It needs no fifth derivatives or complex continuation of a welded curve.

## 3. Caps

**[PROVED construction]** On the Cartesian sector \(z=r(\cos\theta,\sin\theta)\), \(0\le\theta\le\alpha=\arccos(-1/3)\), use the following pairs of outgoing arms in order. A superscript minus denotes the reflected side.

| face | first vertex | second vertex | third vertex |
|---|---|---|---|
| F1 | rotated A, \(1a^-,1a\) | U, \(1a,1b\) | A, \(1b,12\) |
| F2 | D, \(24^-,24\) | A, \(24,48\) | U, \(48,8\) |

Let \(P\) map the two sector unit rays to the projections of the outgoing spatial unit tangents. The locked rays have the stated angle, so this is a projected isometry, and \(P\partial_\theta z\) on the rays equals the signed limiting projected inward conormal times \(r\). At each arm use its own \(s=r/(1+r/L)\) measured away from this endpoint, \(\rho=r/(1+r/L)^2\), and form
\[
 D_i=Y_i(s)-Y_* -P z_i,\qquad
 G_i=(-1)^i\rho (N_i)_{\rm P}(s)-P\partial_\theta z_i,\quad i=0,1.
\]
For \(t=\theta/\alpha\), use
\[
 F=Y_*+Pz+(1-3t^2+2t^3)D_0+\alpha(t-2t^2+t^3)G_0
       +(3t^2-2t^3)D_1+\alpha(t^3-t^2)G_1 .
\]
This is symmetric under swapping the arms and reflecting the angle. It prescribes both side jets exactly in \((\log r,\theta)\). The limiting linear part is essential for derivative estimates at zero. In floating point we average the two endpoint frames pulled back to the sector and retain \(F-Y_*\) separately for the distance. A sufficient global injectivity test on this convex sector is \(\sup\|P_0^{-1}DF-I\|<1\) for any fixed invertible \(P_0\), by integrating along straight segments. We sample with the first derivative matrix at the first probe as \(P_0\).

**[PROVED obstruction to a stronger test]** On either arm \(g^{-1}=(1+r/L)^4 I\) in Cartesian coordinates. Thus \(r^{1-.64}|DE|\ge4\sqrt2\,r^{.36}(1+r/L)^3/L\) in the Frobenius norm. At \(r=.03,\ L\le.319\) this already exceeds 6. The e8 length is \(2v_{22}\), sampled as .318544. Imposing the deep derivative test on the entire cap in this normalization would conflict with the prescribed side jet. P5-B §2.3 explicitly uses it only below \(e^{-T}\). The outside estimate uses the material pullback and the planar Jacobi bound instead.

## 4. Evaluation and chain rules

**[PROVED identities]** For the signed triple let \(P_2\) have rows \((1,-1,0)/\sqrt2,(1,1,-2)/\sqrt6\). Let \(R_c\) consist of the two orthonormal chord-complement columns of P4-A, \(D_i\) the three frame maps acting on a spatial velocity (including the cyclic image on a), and \(\sigma=(1,1,-1)\) in order b, 2, a. In this paragraph set
\[
 M=P_2[\sigma_i\nu_i^t D_i R_c]_i,\quad W_i=D_iR_cM^{-1},\quad
 B=[(W_i)_{\rm P}]_i,\quad \ell_{\rm scalar}=\tfrac13\sum_i\sigma_i\nu_i^tW_i.
\]
The signed actual values are \(P_2^t v+\mathbf1\ell_{\rm scalar}v\). We charge \(\sqrt3\|\ell_{\rm scalar}\|\), the repeated-copy operator norm. For the shape term use
\[
 S=P_2[-\sigma_i\rho\, (N_i)_{\rm P}^t D^2h_i
          ((I-\nu_i\nu_i^t)W_i)_{\rm P}/W_{\text{graph},i}]_i
\]
with outward conormal \(-N_i\). Reversing the global angle sign leaves the norms unchanged. Mirrors have \(P_2=1,\sigma=1,\ell=0\), and a single column \(e_z\) on 12 or the unit cross product of the x-axis with the chord on 24. The axis has no free trace. The end derivative tests use outgoing log radius and the multiplier \((r/\rho)^m=(1+r/L)^3\). A signed normal sum was computed in multiprecision before conversion to double, differentiating the original intersection tangent and then the weld as in P4-B. Exact incidence only forces a common tangent.

For a chart use frozen length \(l=\rho(x)\) on strips, \(l=r\) on caps. Normalize output by \(l\) and input by 1 or \(r\), respectively, at the test point. Let \(A\) be the normalized planar derivative, \(Z\) the similarly normalized spatial graph, \(G=(DZ^tDZ)^{-1}\). Put \(w_2=2/\mathrm{tr}(G)\) for strips and 1 for caps. In these units
\[
 E=w_2G-I,\quad b=-G\,DZ^t(w_2G:D^2Z),\quad
 V=l^2w_2\,\mathrm{tr}[(g_{\rm graph}^{-1}D^2h/W)^2].
\]
Differentiate these formulas with the scale frozen, using \(DG=-G(Dg)G\). On caps these are exactly the coefficients carrying the powers of \(r\) in the question.

Put \(k=d/l,\ J=|\det A|\). Invert the planar jet by differentiating \(F\circ F^{-1}=I\) through three. Multiply each row of the resulting composition matrix by \(\sqrt J\,k^{j-5/2}\). A symmetric unit basis of order \(j\) assigns \(1/\sqrt{\binom ji}\) to all entries with \(i\) second indices. Take the spectral norm of the full 10 by 10 matrix on caps, and each of the seven nonzero blocks separately on strips. The strip forcing blocks in order value, derivative have norms
\[
 \frac{\sqrt{J/k+Jk|Dw_2\, A^{-1}/w_2|^2}}{w_2},
 \qquad\frac{\sqrt{Jk}\|A^{-1}\|}{w_2}.
\]
On the cap take their maximum since the two blocks then have orthogonal outputs.

## 5. Measurements

**[MEASURED]** The quadrature and sampling diagnostics below use the mathematical center of P4-C with numerical approximations to its coefficients. The program instantiates its SmoothCenter with the locked QD ring data and omits the unused polynomial predecessor. The 721-point P5-A QD edge tables store position remainders and base slopes. Arclength uses two cumulative Simpson integrals, one from each tip, on 12,401 logit nodes. A spline of the normalized displacement avoids subtracting an endpoint to form a deep cap. On 12 we first reconstruct the signed full parameter. The common lengths measured on 12, 24, 48, 8 are .586618088, .415776008, .483374042 and .318543504. All three triple copies agree through 14 decimals. The largest sampled unit-speed discrepancy is \(2.26\,10^{-11}\). Surface tangents use the normal intersection or mirror plane. The common sum uses 398 fresh MP/QD intersection solves.

The computation evaluates the QD base jets through three at the strip and cap sites, through four on the bulk probes. It uses P5-A's sampled 1,001-point discrepancies with the exact center's product masks and a spline for the axial discrepancy. Across 63 fresh implicit inversions per profile, the largest discrepancy in derivatives 0–3 was below \((6\,10^{-24},10^{-20},1.6\,10^{-17},9.2\,10^{-14})\). On 76 separate direct welded K3 comparisons the four maxima were \(0,0,2.8\,10^{-17},2.8\,10^{-14}\) after binary64 rounding. The small weld contribution to K4 uses centered differences of its K3 terms at step \(.0001d\). The curvature derivatives use the graph formula with these jets. All other differentiated chart formulas use divided-power jets and tensor contractions. The smoothing integrals use 12-node Gauss quadrature on the numerical splines. One can differentiate those splines directly, whereas the continuum definition uses the integration-by-parts formula in §2.

There are 9,268 cubic and 5,958 quadratic chart sites through width .90, 4,680 cap sites including \(10^{-11},10^{-8},e^{-18}\), and 1,793 bulk K4 sites. The strip grid includes roots for each of the eight ring radii at both ends and offsets \(\pm.0003\) in logit. The reflected e12 half is supplied by symmetry. Bulk rays include relative offsets \(10^{-5}\) at the ring joins, and cap probes straddle the \(10^{-5},2\,10^{-5}\) endpoint scales. The smallest positive depth sampled is .01. The exact boundary and a separate small-depth subset are archived. These grids cannot rule out thin extrema at weld or ring interfaces, in the unsampled depth gap or on the infinite log ends.

### 5.1 Geometry

**[MEASURED]** For strips, positivity of the chord component of \(F_x\) and consistent signed determinant give a sufficient injectivity test if they hold globally. Each fixed-depth curve spans the same chord projection interval by the endpoint limits. At fixed chord projection the transverse component is then strictly monotone in depth. On both orders up to .90 the minimum normalized parallel component exceeds .58084 and the minimum signed determinant divided by \(\rho^2\) exceeds .98556. The raw absolute minimum on the sampled grid is \(1.79\,10^{-21}\), with continuum infimum **zero** at the tips. At depth zero \(\|g/\rho^2-I\|_F\) is below \(8.1\,10^{-15}\), and the cubic \((|b|,|Db|)\) are below \((10^{-14},5.6\,10^{-13})\). The cap side Gram error is below \(2.64\,10^{-14}\).

At shared vertices the Euclidean gap tends to zero. The first column of clearances below uses the difference of angular ranges about that vertex. For nonadjacent strips and opposite feet use the separating projection along the closest sampled pair, then compare the extrema of both entire point clouds. Both reflections and the e8 axis are included. The auxiliary clearance grid uses 293 logits and up to 12 depths per side.

| cubic width | face | adjacent radians | nonadjacent strips | opposite feet |
|---|---|---:|---:|---:|
| .81 | F1 | .28897 | .38481 | .45132 |
| .81 | F2 | .28646 | .24770 | .30080 |
| .90 | F1 | .10998 | .35931 | .44179 |
| .90 | F2 | .10900 | .22597 | .29433 |

On F2 at .90 the e48–8 angular margin exceeds 1.01058 radians and the e24–8 projection gap exceeds .45540. The e24 reflected pair at D gives the smallest angle. Both quadratic cases have gaps above the same minima rounded down to three decimal places.

| cap | \(\min\lvert \det DF\rvert\) | \(\max\|P_0^{-1}DF-I\|\) | full pullback | deep pullback |
|---|---:|---:|---:|---:|
| F1 rotated A | .78497 | .15613 | 1.98612 | 1.00305 |
| F1 U | .78407 | .14967 | 1.85880 | 1.00586 |
| F1 A | .78225 | .13601 | 1.87138 | 1.01446 |
| F2 D | .74796 | .16724 | 2.01574 | 1.03694 |
| F2 A | .75275 | .15911 | 2.08929 | 1.01393 |
| F2 U | .69760 | .18921 | 2.79418 | 1.00027 |

The center distances less twice the largest sampled cap radius give cap-pair gaps above .42568 and .26205. Vertex-to-unrelated-edge samples less .03 give .45258 and .28854. Low caps and high strips may overlap one another across bands, as allowed by the output triangle inequalities.

### 5.2 Coefficients and chain rules

**[MEASURED]** Each table entry below is a sampled maximum. Safety ratio means limit divided by sample. The verifier prints the componentwise ratios and records them for all six order/width choices. The full-cap column compares against the deep test only for diagnosis.

| scaled term | limit on deep part | \(r\le e^{-18}\) | ratio | \(r\le.03\) |
|---|---:|---:|---:|---:|
| \(E/r^{.64}\) | 6 | .33029 | 18.17 | 5.78094 |
| \(rDE/r^{.64}\) | 6 | .83843 | 7.16 | **11.18465** |
| \(rb/r^{.64}\) | 6 | .55295 | 10.85 | 5.34935 |
| \(r^2Db/r^{.64}\) | 6 | 1.03645 | 5.79 | **15.89309** |
| \(r^2V/r^{.64}\) | 6 | 3.245e−7 | 1.85e7 | .004512 |
| \(r^3DV/r^{.64}\) | 6 | 2.309e−7 | 2.60e7 | .002749 |
| forcing | 1.1 | 1.00728 | 1.092 | 1.02853 |

The maximum of \(d/r\) was 1.000001 against 2. The full and deep pullback safety ratios were 1.789 and 1.042.

| strip guard | P5-B | cubic .81 | ratio | quadratic .81 | cubic .90 | quadratic .90 |
|---|---:|---:|---:|---:|---:|---:|
| \(E/y^j\) | .06 | .002122 | 28.28 | .006031 | .002415 | .006253 |
| \(DE/y^{j-1}\) | .20 | .009069 | 22.05 | .015039 | .011335 | .016848 |
| \(b/y^{j-1}\) | .12 | .005969 | 20.10 | .008407 | .007415 | .009399 |
| \(Db/y^{j-2}\) | .50 | .024471 | 20.43 | .021669 | .035341 | .028518 |
| \(V\) | .01 | .002230 | 4.48 | .002229 | .002367 | .002365 |
| \(DV\) | .1 | .001582 | 63.23 | .001578 | .001926 | .001921 |

| cubic .81 row, in increasing input order | limits | samples | ratios |
|---|---|---|---|
| value | 3 | 1.30700 | 2.30 |
| gradient | 2 | 1.07310 | 1.86 |
| second | 4, 1.8 | 1.43168, 1.02693 | 2.79, 1.75 |
| third | 25, 10, 1.8 | 4.05849, 4.30532, 1.25012 | 6.16, 2.32, 1.44 |
| forcing | 4.95, 1.65 | 2.23607, 1.23102 | 2.21, 1.34 |

| trace guard | limits | jets in increasing order | minimum ratio |
|---|---|---|---:|
| \(B\) | 1.5, 1, 2, 5 | 1.033385, .006035, .002821, .004277 | 1.452 |
| \(B_\infty\) | 1.25 | 1.033385 | 1.210 |
| \(D^k(B-B_\infty)/r^{.64}\) | 2 | .010317, .006647, .004282, .002759 | 193.85 |
| repeated \(\ell\) | 1e−7 | 2.544e−16, 1.980e−15, 2.827e−14, 4.084e−13 | 2.45e5 |
| \(D^k\ell/r^{.64}\) | 1e−7 | 1.35e−31, 1.76e−30, 1.49e−29, 1.80e−28 | 5.57e20 |
| \(S\) | .16, .30, .70 | .016954, .005501, .006476 | 9.44 |
| \(D^k[S(r/\rho)^m]/r^{.64}\) | 1 | .074113, .047749, .030763 | 13.49 |

The end tests run through \(r=e^{-17}\) and down to about \(6\,10^{-12}\). Smallest sampled singular values of the three recovery matrices were .86163, .86223 and 1.22265. The actual common **scalar** value on 48 peaks near \(1.47\,10^{-16}\) after dividing the repeated norm by \(\sqrt3\). No exact zero along the arc was used. The very small deep \(\ell\) numbers are sensitive to spline continuation. A change in MP sampling moved the last deep entry from about \(10^{-31}\) to \(10^{-28}\). The budget floors such inputs at \(10^{-20}\) before padding. For \(B\) we differentiate degree-nine splines on a .125 logit mesh extended to 26 and evaluate through 25. A .02 mesh terminating at 25 gave a spurious .467 on the last scaled entry from differencing the order-one offset. The revised derivatives follow the fractional decay, but still require independent enclosures. Tip limits use an extrapolation on 25, 26 and 27 with constant, leading fractional and linear powers.

| bulk guard | P5-B | F1 | F2 | minimum ratio |
|---|---:|---:|---:|---:|
| slope | .175 | .107477 | .171573 | 1.020 |
| \(d^{.36}\lvert D^2h\rvert\) | .23 | .138112 | .216889 | 1.060 |
| \(d^{1.36}\lvert D^3h\rvert\) | .11 | .086930 | .098624 | 1.115 |
| \(d^{2.36}\lvert D^4h\rvert\) | .25 | .151298 | .208797 | 1.197 |
| \(d^2\lvert DH\rvert\) | 1e−7 | 3.62e−13 | 1.90e−12 | 5.27e4 |
| \(d^3\lvert D^2H\rvert\) | 1e−7 | 5.91e−11 | 5.01e−10 | 199.55 |
| \(W\) | 1.02 | 1.00576 | 1.01461 | 1.005 |
| planar area | .45 | .437273 | .304525 | 1.029 |

## 6. Repriced continuum comparison

**[CONDITIONAL]** Keep the standing P5-B hypotheses, including branch continuation, the P4-B requirements, the 26 and 42.2 estimates, the P4-C 634 extension, the index assumptions and the original global trace normalization. Additionally assume the sampled positivity and separation tests hold everywhere with strict margins, and the coefficient ceilings stored under budget.guards for the chosen design hold on the complete domains. The program rounds each sampled maximum upward to four significant digits after multiplying by 1.16, including pullback, recovery, forcing and bulk costs. It retains earlier larger bulk observations from P4-C and P5-B before multiplying. Padding is a design choice. In particular multiplying the observed deep pullback by 1.16 gives **1.203** and the forcing cost becomes **1.169**. We reprice those terms. This does not relax any separate standing hypotheses required for the previously derived Dirichlet constants.

**[PROVED scalar implications under those tests]** The script uses P5-B's moment estimate, angular lift and residual identity unchanged. For \(a_0=e^{-.64T}\) and padded deep defect vector \(e=(E,DE,b,Db,V,DV)\), replace the coefficient 25 in \(I_L\) by
\[
 c_F\|(E,b,V,E,b+DE,Db+V,DV)\|_2,
\]
directly from the two residual rows. Its value is below 2.550. Use \(c_X\) times \(H_*+c_*\) and \((B_\infty+100a_0\max B_{\rm diff})E_*\) for the deep normal and planar costs, respectively, with \(c_*=100a_0 E_*\max\ell_{\rm deep}\). The common field costs \(4c_X c_*\) on the equation. The 40 and 1000 terms in the angle comparison now multiply the padded deep shape and common bounds. The \(10^6\sqrt{T}S_{\rm moment}\) outside reserve remains valid by direct domination of the full cap pullback, recovery, common and shape lists used in P5-B §2.3. The deep defect and forcing tests do not enter that annulus estimate.

In the high strip use the exact six padded coefficients in the two curved rows from P5-B §3.2 and price each forcing pair as \(\sqrt2(c_0 f+c_1 g)\). Use the full product rule for the common term. Apply the seven padded block costs to the two material jet lists. The \(H^{5/2}\) recovery cost for the small end correction is checked by integer product bounds and interpolation. The cubic .90 metric inputs are
\[
 (.002802,.01315,.008602,.04100,.002746,.002234),
\]
and the two forcing inputs are \((2.594,1.428)\). The checker reproduces P5-B's original cut, curvature, normal, planar and angle comparisons to within \(10^{-40}\) using the old inputs for both orders. It then uses the new inputs. For the main case the mask, metric and common interior charges are below .000924, .000180 and \(1.11\,10^{-14}\).

For the material conversion apply 21 positive-vector comparisons on the binomial jet matrices of P5-B §4. The resulting costs for \(p,W\) are below .398428 and 1.061009. With \(u,v\) the padded scaled curvature derivatives and \(A=\sup d\lvert D^2h\rvert\) estimated by the padded Hessian bound times \(.14^{.64}\), transport costs at most \(\|(u,2Au+v,u)\|_2\) times the material norm. The planar Jacobi cost is below 2.001. We price volume with the padded area and the sharper of the padded \(W\) and \(\sqrt{1+p_*^2}\), with \(p_*\) the padded slope. Both bands retain a \(10^{-8}\) comparison reserve. The exact moment projection is used throughout.

| option | \(j,w,b_0,N,T,n,\tau\) | rank | \(\beta\) upper | \(b_{\rm har}\) upper | \(M(60,.15)\) upper |
|---|---|---:|---:|---:|---:|
| P5-B parameters repriced | 3, .81, .28, 16, 21, 142, 1.12 | 1994 | .081715 | 85.103 | 5327 |
| narrow cubic | 3, .72, .20, 16, 18, 125, 1.11918 | 1756 | .194884 | 85.006 | 5851 |
| original width cubic | 3, .81, .22, 14, 18, 114, 1.16706 | 1602 | .207989 | 85.427 | 5953 |
| original width quadratic | 2, .81, .22, 14, 18, 115, 1.17793 | 1616 | .242648 | 85.402 | 6191 |
| wider quadratic | 2, .90, .22, 14, 18, 114, 1.16706 | 1602 | .184827 | 85.685 | 5821 |
| **main cubic** | **3, .90, .22, 14, 18, 114, 1.16706** | **1602** | **.133906** | **85.679** | **5553** |
| three more moments | 3, .90, .22, 14, 18, 117, 1.19925 | 1644 | .101527 | 85.638 | 5417 |
| smaller material cost | 3, .72, .18, 29, 21, 225, .92399 | 3156 | .014649 | 84.347 | 5171 |

The ramp starts at \(a=w-b_0=.68\) for the main case. The search varies three widths, eleven ramp widths, ten frequencies and three split lengths, with a local moment refinement. The criterion is smallest rank sampled with \(\beta<.25\), then smallest \(\beta\). No global optimum is claimed. The price of the 16% padding is most visible in the low material norm. Even the smaller material option exceeds the earlier 80.693 figure under P5-B's different inputs.

In the main case \((\beta_l,\beta_h)<(.090775,.098441)\), \((b_l,b_h)<(83.394,19.656)\). The Hilbert sums on the input yield the displayed \(\beta\) and \(b_{\rm har}\). Set \(q=\sqrt{\beta^2+h_*^2}\), \(t=\sqrt{b_{\rm har}^2+z_*^2}/(1-q)\). For the sufficient ceiling solve \((26+42.2t_c)^2+t_c^2=7418^2\) for \(t_c>0\) and require \(z_*<\sqrt{(1-q)^2t_c^2-b_{\rm har}^2}\).

| assumed \(h_*\) | sufficient \(z_*\) below | \(M(35,h_*)\) | \(M(45,h_*)\) | \(M(60,h_*)\) |
|---:|---:|---:|---:|---:|
| .05 | 123.228 | 4585 | 4793 | 5178 |
| .10 | 118.032 | 4717 | 4931 | 5328 |
| .15 | 110.602 | 4917 | 5140 | 5553 |

These ceilings address the direct 7418 test. A separately imposed \(a_*\le105\) would require \(z_*\le\sqrt{105^2-b_{\rm har}^2}\), a different quantity. The rank count is \(14n+6\), including all scalars. The residual estimate concerns the post-projection error. The raw spatial tail of \(K_0\) need not vanish.

**[OPEN]** A proof on the actual center still requires interval control of the implicit roots and arclength inversion, the convolution integrals and cancellations as \(y\downarrow0\), joined-knot boxes, infinite tip estimates, and global positivity and separation. Any assertion about a coupled inverse also needs the finite homogeneous preimage Grams in the moment space chosen here. P5-A's test columns do not supply them. There is no unconditional numerical continuum budget for this center from the samples alone.

## Reproduction

Run from the repository root. The first command replays the 180-bit arithmetic on the archived measurements. The second recomputes the measurements and writes the same JSON path. The geometry pass took about 164 seconds on this machine, with another 4–5 seconds for the arithmetic. The paired decimal endpoints in the budget enclose scalar expressions. A lower endpoint need not bound an operator norm from below.

~~~sh
/Users/mingyu/project-kelvin/.venv/bin/python -B research_v2/verify_p6a_charts_and_budget.py
/Users/mingyu/project-kelvin/.venv/bin/python -B research_v2/verify_p6a_charts_and_budget.py --measure --write
~~~
