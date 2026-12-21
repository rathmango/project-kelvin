# P9-A · Closed welded edges at 224 bits

[Executable](c1_curves_and_traces.py) · [certificate and arclength tables](c1_curves_cert.json)

**[PROVED]** All six boundary branches, their endpoint joins, the six cap openings, the P6-A boundary recovery guards for quadratic width .90, and both P9-A edge outputs pass. All original ceilings are retained.

\[
 6.56965\,10^{-14}<\eta_{\mathrm{ang},J_K}<7.14811\,10^{-14},\qquad
 0.1381479051899790087635710699 < A_{3,\mathrm{quarter}} <
 0.1381479051899790087635710709 .
\]

**[MEASURED]** The full run used 18 workers and took **98.182 s**, including exact reconstruction, 83.821 s for the active panels, axis validation, reductions and spectral integration. A second full run with `--verify` took 97.415 s and reproduced every deterministic field. The driver used Python 3.10 and the cached Python 3.13.15 backend with python-flint 0.9.0. [PROVED] The 4,498 initial active intervals required 136 knot refinements. The common 48 computation serves all three feet.

## Branches and joins

[PROVED] Counts distinguish the number evaluated from the count after reflection. Regular and terminal columns refer to the explicitly computed domain.

| Branch | Regular | Terminal | Whole edge | Spatial length interval |
|---|---:|---:|---:|---|
| e12 | 961 | 1 | 1,924 | [0.5866180877731951007903731552, 0.5866180877731951007903731556] |
| e24 | 1,842 | 2 | 1,844 | [0.4157760079696320626721365886, 0.4157760079696320626721365941] |
| e8 | 672 | 1 | 1,346 | [0.3185435043559638431292659869, 0.3185435043559638431292659870] |
| e48_1a | 1,903 | 2 | 1,905 | [0.4833740422245432513111025221, 0.4833740422245432513111025248] |
| e48_1b | 1,903 | 2 | 1,905 | same 48 arclength |
| e48_F2 | 1,903 | 2 | 1,905 | same 48 arclength |

The largest endpoint discrepancy divided by the receiving uniqueness radius is below \(3.871\,10^{-5}\). The active lengths are in \((.415,.592)\). The straight inactive axis has \(L_8=2v_{22}\). The full length width on e24 is below \(5.42\,10^{-27}\). There are 8, 16, 8 and 80 distinct knot brackets respectively on 12, 24, 8 and the five original/shifted 48 projections before reflection. The F2 shift is purely normal. All brackets have radius below \(10^{-15}\).

In the JSON, 12, 24 and 8 use \(t=v/b_k,v/v_{21},v/v_{22}\) respectively. The stored half branches on 12 and 8 reflect through zero. The shared 48 parameter is the prescribed chord fraction on the original intersection. Each table gives exact dyadic node addresses, integer lower endpoints and widths for both primitives in units of \(10^{-40}\), and regime identifiers. Each regular active row also gives a contraction bound and a spatial speed enclosure per unit \(t\). The three 48 guard keys are a, b and 2.

## Boundary geometry

[PROVED] With \(d=\min(.14,\mathrm{dist}(y,\mathcal V))\), the six curvature columns bound \(d^{.36}\kappa_-,d\kappa_-,d|\kappa|,d^2|\kappa'|,d^{.36}|\kappa|,d^{1.36}|\kappa'|\) in this order. All tabulated bounds are rounded outward.

| Arm | Chord deviation | km | kn | ka | kp | k36 | kp136 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 12 | .045189 | 0 | 0 | .018587 | .004450 | .065488 | .019370 |
| 24 | .038610 | 0 | 0 | .020503 | .005943 | .072157 | .025818 |
| 8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 48a | .049558 | .107506 | .023222 | .023222 | .014773 | .107506 | .052238 |
| 48b | .048418 | 1.36e−7 | 8.17e−18 | .025928 | .005151 | .091342 | .018561 |
| 48 F2 | .015992 | .038561 | .010919 | .010919 | .008996 | .055688 | .031823 |

[PROVED] At the specified fan centers the bounds for support, radius and ratio are \((>.327829,<.438409,<1.337308)\) on F1 and \((>.249666,<.407107,<1.630601)\) on F2. The slope bounds are .107477 and .171573. The projected areas lie in \([.437272992753574053464620476,.437272992753574053464620481]\) and \([.304525485479571264257125127,.304525485479571264257125137]\), respectively. These give the Faber–Krahn tests 41 and 59.

| Tip | Overlap pairs | Opening interval | Frequency lower | Normal line / opening lower |
|---|---:|---|---:|---:|
| F1 rotated A | 2,761 | [1.907739, 1.965159] | 1.598646 | .583147 |
| F1 U | 1,835 | [1.905381, 1.915038] | 1.640486 | .641628 |
| F1 A | 1,831 | [1.870416, 1.908392] | 1.646199 | .647852 |
| F2 D | 2,689 | [1.859740, 1.900139] | 1.653349 | .655041 |
| F2 A | 2,018 | [1.888882, 1.911687] | 1.643361 | .644084 |
| F2 U | 918 | [1.910000, 1.917273] | 1.638574 | .635460 |

[PROVED] The 224-bit chord checks give lengths in \((.31,.60)\), adjacent openings above 1.80 and disjoint chord separation above .29. Together with the boundary derivatives of \(p\) tested at .23 and \(.11+.23(.028)\) in scaled planar arclength, P4-B §1 gives the .70 normal strips, \(.96<d/d_e<1.30,\ ds/dr<1.05,\ .98<m\le1\), both active ratios in \([1/2.1,1.06]\), and \((|m_x|,|\beta_x|,|\beta_{xx}|)<(.02,.03,.06)\). The .90 strip map is a separate chart question.

## Recovery and edge residual

[PROVED] The table gives maxima over active edges, in increasing derivative order. Deep tests use \(r\le e^{-17}\) including the limiting end. Individual edge results are in the JSON.

| Quantity | Upper bounds | Prescribed ceilings |
|---|---|---|
| B | 1.033385, .006147, .002955, .004442 | 1.199, .007001, .003273, .004962 |
| limiting B | 1.033385 | 1.199 |
| scaled B difference | .010483, .006820, .004485, .00319942 | .01197, .007711, .004968, .003201 |
| repeated common row | 2.585e−16, 2.088e−15, 3.047e−14, 4.516e−13 | 2.952e−16, 2.298e−15, 3.280e−14, 4.738e−13 |
| scaled repeated common row | 3.012e−31, 2.048e−29, 2.806e−27, 7.015e−25 | 1.160e−20 each |
| S | .017196, .005741, .006972 | .01967, .006381, .007513 |
| scaled deep S | .076037, .050005, .0356762 | .08598, .05539, .03569 |

The 48 inverse residual in maximum row sum is below \(3.570\,10^{-11}\), with inverse operator norm below 1.155689. The smallest relative margins occur in the third scaled B derivative and the second scaled deep shape derivative. Both pass with the prescribed constants.

[PROVED] For the four real angle rows the cubic Hermite \(H^2\) error is below \(1.41104\,10^{-14}\), giving \(H^{3/2}\) error below \(2.77713\,10^{-15}\). The taper cost is below \(6.214\,10^{-39}\). The low-band squared norm of \(P\) lies in \([4.6886402648,4.6886402656]\,10^{-27}\) and the omitted squared norm is below \(3.1582\,10^{-29}\). The independent whole-line interpolation upper bound is \(8.55687\,10^{-14}\). For the flat quarter, \(I_{12}\in[-.0962027749291503181889515513,-.0962027749291503181889515511]\) and \(I_{24}\in[.0156493198808706730474773779,.0156493198808706730474773788]\).

## Replay and exact object

Run from the worktree root.

~~~sh
"$HOME/project-kelvin/.venv/bin/python" -B research_v2/cert/c1_curves_and_traces.py
"$HOME/project-kelvin/.venv/bin/python" -B research_v2/cert/c1_curves_and_traces.py --verify
~~~

The first command rebuilds the JSON and leaves an [OPEN] marker during computation. The second recomputes the proof and compares every field except timing. The driver checks the frozen SHA-256 values and the archived PASS, reconstructs the algebraic orbit with `build_exact_ltps_iv`, and passes integer mantissas and binary exponents. The backend uses 224-bit Arb/Acb. Both binary ring specifications and the P6-A guard file are pinned. Floating proposals choose dyadic translations, offsets or subdivisions only. Ordered comparisons on intervals, denominator tests and exact dyadic partition checks decide acceptance. Every output interval is outward. Timing is excluded from proof comparisons.

[PROVED] The object is the implicit height of [P4-C §§1.1–1.2](../p4c_smooth_center_and_continuum_M.md), with common log knots and the exact six sectors used in S20v2. We use its locked ray identities and transferred arclength disk, the chord reductions from [P4-B §1](../p4b_nonlinear_lipschitz_and_guards.md), and the trace conventions from [P6-A](../p6a_actual_charts_audit.md). The JSON is a replay summary. The executable recomputes the inclusion witnesses from the original data.

### Inclusion and calculus on a regular panel

Write \(t=c+h z,\ |z|\le1/2\), with \(h\) the entire panel width. The stored polynomial has 32 slots on the active curves and 20 on the axis. Its error is the uniform norm of a holomorphic remainder on \(|z|\le1\) for one analytic regime. Products charge every discarded coefficient in absolute value, plus both input errors and their product. For an inverse use the residual divided by the modulus lower bound. For a square root use the squared residual and the positive real part of the sum of roots. Log, atan and exp use polynomial differential residuals integrated radially, with the initial value enclosed. The exp factor uses \(|p(z)-p(tz)|\le\sum_{k>0}|p_k|\) for \(0\le t\le1\). Bounds for differentiated errors use Cauchy. In particular on the contracted disk of radius \(3/4\) the first and second derivatives cost \(4,32\), and on the physical half disk a \(j\)-th derivative costs \(2^j j!\). After rescaling the contracted disk, physical points have modulus at most \(2/3\).

For the polar polynomial inputs use the two complex variables \(x\pm i y\). The sum of the norms of the nonconstant real coefficient pairs times \(L^j\), enlarged by four spatial reserves, is less than .81 times the central radius. With relative drift \(a\), both complex logarithms differ from the center by at most \(-\log(1-a)\). This bounds polar log and angle changes and the angular exponential in the mode sum. For the translated RECT48 and ring bases use absolute monomial sums. Each evaluation reserves a polydisk of twice the spatial reserve in both arguments. The Cauchy tail on the unit disk is at most \(M L^{-N}/(1-1/L)\). Spatial partials consume a reserve by Cauchy. For input perturbations restrict to a complex line through the two errors and sum the geometric remainder. At order zero the linear terms use the actual enclosed partials. The additional scalar chart tube uses half reserves. These estimates are independent of whether the Newton predictor converges quickly.

For a corner, verify the scalar map \(w\mapsto W(M\Delta-\gamma w)\) about the predicted polynomial with radius twice the residual plus \(10^{-61}\), and derivative norm below .49. The center height and spatial partials through two follow by implicit differentiation. On real inputs also check contraction on the hull to zero. Any two such intervals at a common point have connected union through zero, hence the selected scalar roots agree. This applies at fresh outer-ramp activations as well.

Solve \(h_1-2u=0\) on 12, \(h_2+\sqrt3u+\sqrt2v-\sqrt6/2=0\) on 24, and the two F1 equations with the third chord equation on 48. In each panel the predictor \(P\) and inverse \(B\) satisfy
\[
 \|BF(P,t)\|_\infty\le e,\quad
 \|I-BF_X\|_\infty<1/2,\quad
 e+\|I-BF_X\|_\infty r<r,\qquad r=4e+10^{-60}.
\]
The derivative test uses the larger tube of radius \(b=\max(10^{-31},10^{-12}h)\) rounded to its exact Arb midpoint. The analytic root radius is less than \(b/20\). All applicable formulas on the real half tube are enumerated. Their predictors differ from the reference by less than \(b/20\) and use the same inverse. Consequently the joined map is contractive there and maps the half tube strictly into itself by the triangle inequality. At switches the original graphs have matching four-jets by the common \(S'=630t^4(1-t)^4\) ramp. A true root therefore agrees with one of the enclosed analytic roots and all required one-sided jets occur in the hull. Neighboring endpoint enclosures differ by less than .2 of the receiving broad radius. This proves continuation without inferring equality from overlapping solution boxes alone.

After solving for \(X\), form \(g=h_2(P_2X)-H_2X\), \(G=X+gN_{20}/3\). Re-evaluate F1 on both shifted feet. The F2 foot is unchanged and the profile there is \(-2g/3\). On 48 all three first-coordinate derivatives have fixed nonzero sign and \(|dv/du|<4\). Integration from each end places both cone factors on their plateau. F2 decreases in \(v\) to \(v_{22}>.159\), excluding the axial and vertical transitions. The mirror feet are beyond their open profile intervals by direct offset or monotonicity to the terminal endpoint. On 8 the axial subtraction cancels exactly, and its transverse derivative is zero in the axial multiplier. The remaining base \(u\)-derivative on the axis is enclosed separately. Thus the coordinate inverses, incidence, symmetry extensions and mask exclusions follow on full closed branches with the P4-C limiting jets.

Radial derivatives near the supports have the prescribed strict sign. This gives one preimage per incident knot, contiguous activation of all auxiliary charts and separation from other rings. Interval Newton encloses the preimages on the original and shifted feet. All choices on each crossing slab are charged over the entire slab. The axis preimages are explicit. Integration uses the even polynomial moments of the speed and the Green integrands with the whole error times width. Two independent sums give prefix and suffix lengths, and the speed range bounds local increments. At each physical radius up to .14, all pairs of arms with overlapping radial intervals are tested. To avoid angular dependency, accumulate parallel and perpendicular components from the tip in chord axes. On a subinterval of a panel their ratio is bounded by the hull of the initial ratio and the range of full-step ratios, since for fixed average velocities it is fractional linear in the step. Intersect this bound with the direct position angle. Tangent angles give the unoriented normal-line angles. The chord separation tests exclude nonincident arms.

### Closed tips

[PROVED] Dyadic shells end at parameter distance \(\delta=2^{-52}\). For any \(0<d\le\delta\) use the local variable \(d(1+z)\), \(\lambda=d^{\nu-1}\), \(\nu=\pi/\arccos(-1/3)\), and
\[
 X=X_*+d[T(1+z)+\lambda Y(z)],\qquad
 w=d^\nu\widehat w(z).
\]
Solve the linear tangent equations once, expressing \(Y\) as a linear function of the scaled corner heights. Evaluate \(W(dx,dy)/d^\nu\) by splitting every log power. Retain the leading fractional mode exactly. For each other coefficient verify \((n-\nu)|\log\delta|>p\) before taking its hull to zero. Five ordinary power-series slots on the box of radius 3 are strictly invariant. The zeroth map contracts by the tested bound \(5(2\cdot2\cdot10\cdot2+1)\lambda<.001\). The finite jet map has a fixed point by box invariance, and each successive coefficient has the same invertible diagonal equation. Intersecting subsequent images preserves it. The F2 tangent identity cancels the constant gap before scaling, and the new F1 feet use the shifted scaled variables. The terminal enclosure at \(d=\delta\) must fit the regular continuation tube. The scaled velocity integrates to both the limiting position and the terminal length. This also checks that the original arclength is within the P4-C disk.

With \(r=L e^{-|x|},\ x=\log(s/(L-s))\), use \(\lambda/r^{.64}\le\delta^{\nu-1.64}/(r/d)^{.64}\). Divide normal differences by \(\lambda\) by rationalizing the normalization, and use \(B-B_\infty=-B_\infty(M-M_\infty)M^{-1}\). For the terminal signed sum the P4-C disk gives \(93(s^{3.5}+10^{-48}s^{1.9})\) in the near-end arclength. Cauchy and \(\partial_x=\pm\rho\partial_s\) give factors \(1,10,210,6620\) through order three, including derivatives of \(\rho\). The limiting values at zero follow continuously. No floating constants are subtracted at the tips.

### Trace and Fourier reductions

[PROVED] In b,2,a order use the signs \(+,+,-\) and the orthonormal mean-free pair of P6-A. On the mirrors use the prescribed single column. The inverse is evaluated by the explicit determinant with a residual test on every disk. The common row is the signed sum in the same Taylor variable contracted with the chord gauge and inverse, divided by \(\sqrt3\). The signed sum is formed before bounding it. Recover \(p_u\) by differentiating the same \(G\), retain the base \(p_v,h_{vv}\), and differentiate along the edge to obtain both remaining Hessian entries. For mirrors interchange the two graph coordinates. With local inward conormal \(N\) and graph normal \(n\) the shape row before recovery is \(-\sigma\rho N_P^t D^2h (I-n n^t)_P R_c\, n_3\). The inverse and products are differentiated as power series, converted by \(\partial_x=(\rho/|G_t|)\partial_t\), and tested in the spectral norm. Subintervals use the enclosed primitive. All cells that can meet \(r\le e^{-17}\) pay the deep bounds, including the differentiated \((1+r/L)^3\) factor.

The four direction coordinates use inverse-cosine differences. The two rotations from b have opposite fixed orientations, so their mean-free coordinates, up to a common sign, are \(a/\sqrt2,(a+2b)/\sqrt6\) for the two unsigned angle differences. The endpoint interpolant is zero by the locked tetrahedral identities. For \(Y=\rho^{-1/2}g\), apply \(1-3t^2+2t^3\) on \(t=|x|-37\in[0,1]\). The transferred disk gives the P4-B taper error and bounds all three retained jets by \(10^{-37}\) on any terminal piece starting beyond 35. All regular panel endpoints lie inside the untapered region. For 12, 24 and 48 respectively the two primitive columns in the first and last regular rows give maximum absolute logit below 36.734, 36.066 and 36.044. Equivalently, at each terminal join the far length is strictly between \(e^{35}\) and \(e^{37}\) times the near length. This last inequality can be checked directly with the integer node bounds. The cubic on each remaining terminal piece interpolates the actual value and slope at its inner boundary and the zero outer jets at 38 in absolute logit.

Use the actual shared endpoint values and first derivatives of tapered \(Y\) for the cubic Hermite interpolant \(P\). The second derivative is the \(L^2\) projection of \(Y''\) onto linears by two integrations by parts. On width \(h\) the squared second-derivative error is bounded by \(h\,\mathrm{rad}(Y'')^2\), or more sharply \(h^3\mathrm{rad}(Y''')^2/12\) by subtracting the linear function with central value and midpoint derivative. Each lower derivative costs one further factor \(h\) in norm. Sum squares, including both ends, and interpolate the error between \(H^1,H^2\).

For the radius-24 spectral band, bin exact cubic moments about half-integer centers \(c\) and use 40 Taylor slots of \(e^{-i(x-c)\xi}\). Charge \(\|P\|_1(24\max|x-c|)^{40}/40!\) per piece. Bins beyond 14 are charged directly by their \(L^1\) bounds. On frequency intervals of radius \(1/8\), translate the local polynomials and use 40 slots for \(e^{-ic\xi}\) with the corresponding real exponential remainder. Integrate real and imaginary squares times the enclosed weight by polynomial moments, dividing by \(\pi\). The square-root residual is bounded on each interval. Repeat with integer weight \((1+\xi^2)^2\). The frequency tail costs at most
\[
 \frac{\|P\|_{H^2}^2-\pi^{-1}\int_0^{24}(1+\xi^2)^2|\widehat P|^2\,d\xi}{\sqrt{577}} .
\]
Sum the four rows in squares before adding the approximation and taper errors in norm. This gives two-sided bounds with no FFT or periodic extension.

[PROVED] The quarter boundary runs from the midpoint of 12 to A, then reverses 24 to D. The straight cut from D to \((y,z)=(0,1)\) contributes \(1/4\), and the remaining cut contributes zero. Thus \(A_{3,\mathrm{quarter}}=1/4+I_{12}-I_{24}\). The planar areas use oriented projections of the same welded arms.

[OPEN] This certificate covers P9-A only. The full surface-area comparison requires the two bulk surface integrals. Bulk residuals, volume, the remaining chart and operator proofs, and the final Newton and global incidence checks are separate obligations.

