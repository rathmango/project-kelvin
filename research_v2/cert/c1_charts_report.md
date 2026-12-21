# C1.2 · Complete matched caps and quadratic strips

**[PROVED]** All six caps on \(0<r\le .03\) and all five order-two strips on \(\mathbb R\times[0,.90]\) pass the original [P6-A](../p6a_actual_charts_audit.md) guards on the [P4-C center](../exact_smooth_center.py). The [certificate](c1_charts_cert.json) gives the componentwise comparison with `budget.guards["2/0.9"].assumed`, all local maxima of the bounds by chart and region, orientation signs, lower bounds and input hashes. No repricing is required. This result covers C1.2 only.

## Bounds and coverage

**[PROVED]** Each row gives outward upper bounds in P6-A order. The metric entries are \(E,DE,b,Db,V,DV\) with the prescribed scaling. The pullback bound 3.2419991 reports a tested upper bracket, without claiming that the true norm approaches that value.

| [PROVED] guard | Upper bounds |
|---|---|
| deep cap material, force | 1.045004, 1.014764 |
| deep cap metric | .368777, .876757, .578356, 1.090732, 3.24648e−7, 2.33731e−7 |
| cap material, force, distance/radius | 3.2419991, 1.166862, 1.024400 |
| cap metric | 6.009982, 12.092253, 5.784392, 18.434171, .00473691, .00318203 |
| strip metric | .00700190, .01953874, .01090179, .03308907, .00247393, .00210949 |
| strip material | 1.443475, 1.132827, 1.500147, 1.060384, 4.321531, 4.573335, 1.282766 |
| strip force | 2.330309, 1.257386 |

| [PROVED] cap | Deep boxes | Outer boxes | Sign | Lower bound on absolute Jacobian |
|---|---:|---:|---:|---:|
| F1 rotated A | 1,024 | 5,473 | + | .50638 |
| F1 U | 128 | 4,434 | + | .50330 |
| F1 A | 128 | 3,465 | + | .55519 |
| F2 D | 128 | 6,492 | − | .52287 |
| F2 A | 128 | 5,631 | − | .54089 |
| F2 U | 128 | 4,937 | − | .56067 |

| [PROVED] strip | Finite boxes | Both ends | Chord derivative / ρ lower | Signed Jacobian / ρ² lower |
|---|---:|---:|---:|---:|
| e12 | 13,219 | 96 | .65357 | .98052 |
| e24 | 31,206 | 96 | .60603 | .97545 |
| e48_1a | 44,247 | 96 | .54389 | .98190 |
| e48_1b | 53,039 | 96 | .62659 | .97863 |
| e48_F2 | 75,867 | 96 | .58246 | .98232 |

## Enclosing the welded center

**[PROVED]** The [executable](c1_charts_complete.py) checks the three frozen S20v2 hashes, reconstructs the locked orbit by the interval algebra of S20v2 and transfers dyadic endpoints exactly. New ball arithmetic uses python-flint 0.9.0 at 224 bits. The pinned [P9-A](c1_curves_report.md) arclength and [P9-B](c1_caps_strips_report.md) analytic estimates are prior lemmas with their original witness precisions. Floating decisions select subdivisions and centers. All accepted enclosures and comparisons use interval arithmetic, including a second comparison after outward binary64 conversion.

**[PROVED]** For edges 12, 24, 48 and 8 the regular tables use 633, 1,200, 1,269 and 415 panels respectively. The three 48 projections share a single welded curve. Each P9-A Taylor/Krawczyk solve runs again with all admissible formulas on a crossing slab, including the original and shifted feet. All 112 knot brackets are covered. If \(z=(t-c)/h\) for parameter width \(h\), the holomorphic model error \(\epsilon\) on the unit disk costs \(j!2^j\epsilon\) for derivative \(j\) on \(|z|\le1/2\). After differentiating, retain degrees through eight and add the absolute omitted sum there. On a single branch integrate the speed model on the disk rescaled by \(3/4\), charging its uniform error times path length. Intersect the inverse image with an interval Newton step from the certified prefix or suffix. On a joint slab integrate the hull of all candidate speeds from the same endpoint. Subtract the limiting affine position before bounding the variation. Differentiating the incidence identity with the known transverse partials recovers the welded gradient and Hessian along the edge. The fifth curve derivative used below is one-sided on each analytic piece.

**[PROVED]** For a graph corner solve \(w=W(M\delta-\gamma w)\) by a Newton predictor, real interval inclusion and contraction on the hull to zero. Form mixed jets of \(W\) from separated derivatives in log radius and angle. In radial and transverse displacements \((a,b)\) the operators are \((1+a)\partial_a+b\partial_b\) and \(-b\partial_a+(1+a)\partial_b\). Remove the affine solution and divide by the implicit derivative. For the resulting equation \(U=H(X-\sigma U)\), \(H=O(|X|^2)\), scalar Lagrange inversion gives
\[
 U=\sum_{j\ge1}\frac{(-\sigma\cdot\nabla)^{j-1}H^j}{j!}.
\]
**[PROVED]** Only \(j<n\) contributes through degree \(n\). The polynomial stride \(2n+1\) separates total degree and transverse order. The far terms and translated rectangular polynomial use degree ten with the full eleventh coefficients enclosed on the containing square. Every derivative through three uses the corresponding differentiated Taylor polynomial and Taylor remainder.

**[PROVED]** The local corner term uses degree six on radius \(.17d\) about a center at distance \(d<.084\). The inverse tangent projection has singular values \(1\) and \(|\mathrm{ic}|<1.02\). Its first coordinate at the center exceeds \(.24d\). The verified implicit shift is below \(.04d\), so the argument stays in \([.75d,1.27d]\) with positive first coordinate. In `small_bounds`, differentiate the two complex powers with exponents \((n\pm k)/2\) by falling factorials. Positive-order log and angle derivatives in these units cost \((j-1)!/.75^j\). Bound angles by 1.6 and maximize \(e^{-(n-1.64)l}(l+1)^p\) on \(l\ge-\log(.084)\) for log degree \(p\). These bounds also verify the shift and contraction below .1. With derivative majorants \(W_j\), solve coefficientwise
\[
 P=1.02t+|\gamma|(.084)^{.64}\sum_{j=1}^7 W_j P^j/j!.
\]
**[PROVED]** This bounds the order-seven directional derivative by \(B d^{-5.36}\) after applying the height factor. For order \(j\le3\) charge \(B d^{-5.36}|\Delta|^{7-j}/(7-j)!\). Ring terms use the exact polynomial and exponential in log radius, their angular substitution and the analytic derivatives of the complex logarithm. The ramp derivative is \(630t^4(1-t)^4\). Hull all active regimes including the final bulk blend. Reflection uses even F1 and odd F2 height parity.

**[PROVED]** For the real weld, form the whole difference between the shifted height and base value before bounding derivatives. Revert the projected coordinate through degree three, also treating the axial height on 8. In units of the longitudinal offset \(|x|\) the cone ratio has absolute coefficient bounds \((8,9,9,9)\) wherever the angular switch varies. Square, divide by 48 and compose the switch using \(2772t^5(1-t)^5\) for its derivative. The radial switch has first coefficient at most 2. Only one endpoint mask can vary. The remaining vertical switch uses scale .09 and the axial factor is majorized by \((1+t/.08)^{24}\). Each regular panel checks a factor-three bound on the varying offset. The unprocessed end offsets are below \(1.2\cdot10^{-10}\) by arclength. For a nonzero term there \(|x|\ge d_{\rm vertex}/9>10^{-11}\) on the finite chart boxes. Apply the transferred disk estimate in P9-B §3,
\[
 100j!20^j\left(|x|^{4.5-j}+10^{-48}|x|^{2.9-j}\right).
\]
**[PROVED]** The factor two in `weld_bound` covers simultaneous 48 and axial terms. The physical partial bounds through orders 1–3 are below \((4.573\cdot10^{-15},1.389\cdot10^{-12},2.744\cdot10^{-7})\). The finite chart evaluation charges \((10^{-12},10^{-10},10^{-5})\). No complex extension of a switching mask is used.

## Matched caps

**[PROVED]** The run reproduces every mathematical field of the P9-B deep caps (1,664 boxes) and whole-cap first-order proof (12,288 boxes). The latter supplies force, distance, determinant and \(\|P^{-1}DF-I\|<.28649\). Integrating on segments of the convex sector proves injectivity, including the continuous extension at the origin. Keep the P6-A arm order and absolute Jacobian weights. The determinant has the sign of \(P\) everywhere. Equivalently on F2, \(\theta\mapsto\alpha-\theta\) exchanges the Hermite basis pairs and composes the chart with an orthogonal reflection of the source. This preserves the image, makes the determinant positive and acts isometrically on every symmetric tensor power. Trace, Laplacian, contraction and pullback norms are invariant.

**[PROVED]** On the outer boxes set \(q=r/(L+r),\ s=r(1-q),\ \rho=r(1-q)^2\) separately on each arm. With \(t=\theta/\alpha\) or \(1-\theta/\alpha\), add the following term to the limiting affine map for each outgoing arm
\[
 (1+2t)(1-t)^2(Y-Y_*-rT_{0,P})+
 \alpha t(1-t)^2(\rho N_P-rN_{0,P})
\]
**[PROVED]** The arm value is \(Y\), and the two derivatives in log radius and angle are \(\rho T_P,\ \pm\rho N_P\) in outgoing coordinates. This formula is identical on both closed covers at \(e^{-18}\). Differentiate through three after removing the affine part and rotate to orthonormal Cartesian derivatives in frozen radius units. The leading spatial Gram is exactly the identity. Compute the residual Gram by products with the error columns. For \(G=(DZ^t DZ)^{-1}\), the tested coefficients are
\[
 G-I,\qquad -G DZ^t(G:D^2Z),\qquad r^2(H^2-2K).
\]
**[PROVED]** Here \(H\) is the curvature trace and \(K\) the Gaussian curvature. Differentiate once with the scale frozen, then divide all six norms by \(r^{.64}\).

**[PROVED]** Differentiate the planar inverse identity through three. Write \(U,B,C\) for the norms of its derivative, second and third derivative as maps from gradients to symmetric tensors, with binomial multiplicities. Symmetrization is an orthogonal projection. Taking the norms of the four input blocks thus bounds the full 10-dimensional operator by
\[
 \operatorname{diag}\big(\sqrt{|\det DF|}(d/r)^{j-5/2}\big)_{j=0}^3
 \left(1\oplus\begin{pmatrix}U&0&0\\B&U^2&0\\ C&3UB&U^3\end{pmatrix}\right).
\]
**[PROVED]** Check the scalar separately. For the weighted three-by-three block use an entrywise upper bound on its nonnegative Gram. Positive Schur pivots of \(c^2I\) minus this upper matrix suffice by taking absolute values of the test vector. Each accepted box passes at \(c=3.242-10^{-6}\) and retains the valid upper endpoint after eight bisections. Failed tests subdivide the domain.

## Quadratic strips and the zero-depth limit

**[PROVED]** Write \(z=a+iv=L/(1+e^{-x-iy})\), \(p=a/L,\ q=1-p,\ h=pq,\ D=q-p,\ R=Lh,\ u=\log(p/q)\). Then
\[
 t=v/R=\frac{2\tan y}{1+\sqrt{1+4h\tan^2 y}},\quad
 \zeta=z'/R=1+ht^2+iDt,\quad c=z''/z'=D-2iht,
\quad \lambda=\frac{|z'|}{\rho(x)}
 =(p\sqrt{1+q^2t^2}+q\sqrt{1+p^2t^2})^2.
\]
**[PROVED]** The positive real part of \(\zeta\) gives a bijection in the longitudinal coordinate at fixed depth. The logistic identity gives \(|u|\ge |x|\). Use the finite cover \(|u|\le21\) and both closed ends \(|u|\ge21\), covering in particular every \(|x|\ge21\). The e12 reversal acts by reflection since the kernel is even.

**[PROVED]** For \(A=R(-T_s+H\nu)_P\) use \(K(\xi)=315(1-\xi^2)^4/256\). In derivative order \(k\le3\) with \(b\) depth derivatives, the smoothed term integrates \(K(\xi)(\xi/4)^b A^{(k)}(u+\xi y/4)\). At order three its product with \(y\) equals
\[
 -4\int_{-1}^1 [K(\xi)(\xi/4)^b]' A''(u+\xi y/4)\,d\xi .
\]
**[PROVED]** Endpoint weights vanish and internal terms telescope since \(A''\) is continuous. On finite panels use the equivalent piecewise third derivative. For \(r=3-k>0\) expand at the foot through order \(r-1\), using the second moment \(1/176\) of \(\xi/4\). Interchanging remainder integrals gives \(y^r\) times the integral against \(A'''\) with positive-half weight
\[
 \frac{\int_\xi^1 K(w)w^b(w-\xi)^{r-1}\,dw}{4^{r+b}(r-1)!}.
\]
**[PROVED]** The negative half has parity \((-1)^{r+b}\). For \(r=0\) use the original weight. Integrate these polynomials by antiderivatives on each split kernel interval. Its entire shifted logit image is covered by bins intersected with the certified arclength panels. Where a moving knot crosses a kernel interval, charge its whole mass against the hull of every possible regime, including the full knot slab. This also bounds arbitrary subdivisions at the moving preimages because the weight has fixed sign on each half. No quadrature error or differentiability across a fifth-order jump is assumed.

**[PROVED]** In \((a,v)\) coordinates scaled by the frozen \(R\), form the three-jet of \(Y+vN_P+v^2M_y A/(2R)\) using \(y=\Im\log(z/(L-z))\). Let \(g\) be its spatial Gram and represent a traceless symmetric matrix by its action \(\eta\mapsto e\bar\eta\). Then
\[
 e=(g_{22}-g_{11}-2i g_{12})/\operatorname{tr}g,\quad
 w=\tfrac12\operatorname{tr}g(1-|e|^2),\quad
 b=e_a-i e_v+(I+E)\frac{\nabla |e|^2}{2(1-|e|^2)} .
\]
**[PROVED]** The last identity follows by expanding the metric divergence. At \(v=0\) the columns are \(T,N\), and the planar quadratic prescription gives the full spatial identity \(Z_{vv}=-Z_{aa}+H\nu\). The normal component follows from the trace on the orthonormal pair. Thus \(g=I,\ g_a=0,\ g_v=2(T\cdot N_s)I\). The constant and linear terms of \(e\), and the constants of \(\nabla e,b\), vanish identically before interval evaluation.

**[PROVED]** Shift the series algebraically by writing \(e=t^2 F,\ \nabla e=tQ\). Use the integral Taylor remainders of \(e_{vv},(e_{av},e_{vv})\) at fixed \(a\). From \(t_0\) to \(t\) with \(\ell=t_0/t\) they are enclosed by
\[
 Q=\ell Q_0+(1-\ell)(e_{av},e_{vv}),\qquad
 F=\ell^2 F_0+\ell(1-\ell)Q_{0,v}+(1-\ell)^2e_{vv}/2 .
\]
**[PROVED]** Subscript \(v\) on \(Q_0\) denotes its second component. The first cell takes \(\ell=0\). Accumulate the endpoint enclosures on the depth partition. The factor \(t/y\) uses monotonicity of \(\tan y/y\) with value one at zero. Set \(\widehat e=\bar\zeta e/\zeta,\ \widehat b=\bar\zeta b-2c\widehat e\) by the analytic pullback rule. The substitutions above give explicit factors \(y^2,y,y\) in \(\widehat e,D\widehat e,\widehat b\). Differentiate the unfactored expressions for \(D\widehat b\) and \(V=|\zeta|^2 w R^2 |II|^2\) with frozen spatial scale. All estimates extend to the closed depth interval.

**[PROVED]** Put \(m=|\zeta|,\ k=d/(mR)\) and let \(U,B,C\) now denote the inverse jet bounds in frozen \(R\) units before the logistic change. The analytic inverse logit has normalized second and third derivative blocks of norms \(\sqrt2|c|\) and \(4|c^2+h\zeta|\) on gradients, by complex multiplication with the symmetric multiplicities. Define
\[
 B_*=\sqrt2|c|U^2+mB,\qquad
 C_*=4|c^2+h\zeta|U^3+3\sqrt2|c|mBU+m^2 C.
\]
**[PROVED]** With \(J=|\det F_{(a,v)}|\) use the common factor \(S=\sqrt J\lambda^{-3/2}\). The seven bounds are \(1,U,B_*,U^2,C_*,3UB_*,U^3\), multiplied in output order \(j\) by \(S k^{j-5/2}\). The two force bounds are
\[
 \frac{S}{w}\bigg(\sqrt{k^{-1}+kU^2|D\log w_2|^2},\ \sqrt{k}U\bigg),
 \qquad w_2=\lambda^2w .
\]
**[PROVED]** The derivative here freezes the normalization at the test point. In complex direction \(j=1,i\) the logarithmic derivative is \(2\Re(jc)+D\log w[j\zeta]\).

## Both infinite ends of every strip

**[PROVED]** Throughout the kernel the near arclength satisfies \(s\le s_*=.60e^{-21+.225}\). Set \(\epsilon=s_*^{.64}<1.4\cdot10^{-6}\). Apply P9-B §3 at each actual radius, using its transferred P4-C disk for the locked 48 discrepancies and its real cone bound for the interior. The run rechecks these majorants in `deep_arm` and `check_weld`. Here \(3s_*<e^{-18}\). The arclength-scaled deviations from the straight ray of the position divided by \(s\), and of \(T\) through three derivatives, are at most \(\epsilon\) by that bootstrap. The conormal deviations through three are at most \(2\epsilon\) by the cross product, since the normal deviations cost at most \(.24\epsilon\) per order.

**[PROVED]** In the limiting tangent coordinates the bounds on normal height derivatives of orders one through four in units \(s^{1.64-j}\) are \(.22,.15,.055,.08\). The shifted unit ray is within \(\epsilon\) of the limiting ray. Differentiating the curvature trace along the edge gives
\[
 s^{1+j}|H^{(j)}|\le (.31,.12,.17)_j\,\epsilon,\quad j=0,1,2 .
\]
**[PROVED]** Indeed the leading trace costs twice the order \(2+j\) bound, the path acceleration adds at most \(2(.055)\epsilon^2\), and the graph inverse and normalizing factors have deviations through two below \(10\epsilon^2\) by differentiating \(I-pp^t/(1+|p|^2)\) and \((1+|p|^2)^{-1/2}\). Weld errors on the ray through four cost less than \(10^{-8}\epsilon\) in these units. Thus \(s^{j+1}|D_s^j(-T_s+H\nu)|\le2\epsilon\). Since \(R\le s,\ R_u=DR,\ D_u=-2h\), the bounds on \(A,A',A''\) are \((2,4,10)\epsilon\).

**[PROVED]** For \(f=(R_0/R)M_yA\) before composing depth, the bounds on \(f,f_a,f_y,f_{aa},f_{ay},f_{yy}\) in frozen units are \((2,6,1,26.001,3.5,.625)\epsilon\). For \(yD^3f\) use
\[
 \epsilon\left(10\,\frac{8K(0)+4b}{4^b}+y(116.01,9.501,.625,0)_b\right).
\]
**[PROVED]** The first term follows from the integration-by-parts formula and \(\int|K'|=2K(0)\). The rest follows from the inverse arclength and reciprocal product rules. For example the three \(a\) derivatives give lower-order coefficients \(-6D,11D^2+8h,-6D^3-12Dh\) on \(M_{uu},M_u,M\). The quadratic prefactor absorbs the single lost depth power since \(t/y<1.401\). The code propagates these bounds through the same metric and inverse calculations on 48 closed depth cells at each end.

**[PROVED]** For the point displacement from the near tip in \(R\) units the error against \(T_0+tN_0\) projected to the face is at most \((1+2t+t^2)\epsilon+3e^{-21}\), by integrating the tangent, with \(T_0\) outgoing. The least projection factor exceeds .985. This proves the distance and angular error allowances \(12\epsilon\) used in `ends`. In the tangent plane the radius lies between \((1-10\epsilon)R\) and \(1.62R\), including the implicit shift bounded by \(.18(.14)(1.62R)^{1.64}\). Apply the same normal-height bounds at that radius. The inverse planar projection costs at most 1.016, the implicit derivative denominator exceeds .99999 and the real weld costs below \(10^{-8}\) in radius-scaled units through three. The gradient difference, \(R D^2h\) and \(R^2D^3h\) are consequently bounded componentwise by \(2\epsilon\), as charged in the spatial lift. Also \(1\le\lambda\le1+10^{-8}\) by the displayed logistic formula and \(h\le e^{-21}\).

## Global geometry

**[PROVED]** The positive chord derivative spans the same open chord interval at each depth by the two limiting endpoints. At fixed chord projection, transverse velocity is the Jacobian divided by that derivative. The P6-A orientation multiplier is −1 for e48_1a and +1 for the other four. Strict transverse monotonicity proves injectivity and the boundary conormal fixes the inward side. At either tip pull the displacement back through the limiting projection and check its angle from the outgoing ray. Each magnitude is below half the sector angle. For the straight e8 use zero. On nonincident sides test separating projections of both endpoint segments. P9-A's tangent deviation \(\delta\) puts each foot in the chord tube of width \(L\delta/2\) by integration from the nearer end. Subtract these widths and the enclosed planar excursions. This covers every side of each full cycle including reflections. The boundary at depth zero and separation from the other sides imply that the positive-depth image is interior.

**[PROVED]** For caps subtract radius \(.03(1.161)\) per cap in the same projections. No extension of either incident arm past its prescribed endpoint enters the cap. Indeed in the limiting frame every chord from the sector's outer ray endpoint into the sector has nonpositive outgoing component. The derivative perturbation changes this chord by less than .287 times its length. Beyond the endpoint, the actual arm has strictly positive outgoing component exceeding .9 times its displacement norm, by the two P9-A tangent deviations below .051 and inverse projection cost below 1.016. The prescribed arm portions already have unique preimages. The side jets point inward, proving containment by connectedness.

| [PROVED] strict lower bounds | Cap pair | Cap to opposite edge | Adjacent radians | Nonincident strips | Opposite feet |
|---|---:|---:|---:|---:|---:|
| F1 | .41292 | .43449 | .04659 | .19737 | .31584 |
| F2 | .24888 | .27984 | .04403 | .07428 | .19255 |

## Reproduction

**[MEASURED]** From the worktree root the generation and read-only replay commands are

~~~sh
"$HOME/project-kelvin/.venv/bin/python" -B research_v2/cert/c1_charts_complete.py --workers 6
"$HOME/project-kelvin/.venv/bin/python" -B research_v2/cert/c1_charts_complete.py --verify --workers 6
~~~

**[PROVED]** Assertions are required. The default is six workers, with supported counts 1–18. Generation first invalidates the old status. Replay rebuilds from the pinned inputs and compares all fields except the measured timing record, including the executable hash. The 30,432 outer cap boxes and 217,578 finite strip boxes count accepted subdivisions. The 480 terminal strip boxes each cover an unbounded longitudinal interval.

**[MEASURED]** Both six-worker runs exited 0 with `[PROVED]`. The replay matched every certified field. Wall times include the 224-bit backend initialization, edge reconstruction, chart checks and summary. Peak RSS is the largest recorded individual process value on macOS.

| [MEASURED] CPython 3.13.15 | Wall seconds | Edge phase seconds | Peak process RSS in bytes |
|---|---:|---:|---:|
| Generation | 410.746 | 202.997 | 941,539,328 |
| Replay | 434.940 | 240.810 | 979,337,216 |
