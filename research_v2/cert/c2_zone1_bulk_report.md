# [PROVED] P11-Z1v2 · Continuum upper forms on the outer bulk

[PROVED] For the frozen trial on \(\{y\in\Omega_1\cup\Omega_2:\operatorname{dist}(y,\mathcal V)\ge .0310\}\), the [checker](c2_zone1_bulk_grams.py) and [certificate](c2_zone1_bulk_cert.json) establish
\[
 \boxed{\|Z_{\mathrm{zone1}}\|_{G_{\rm in}}\le 22.11,\qquad
        \|F_{\mathrm{zone1}}\|_{G_{\rm in}}\le .00034.}
\]
Both upper forms use all 797 columns in the frozen order. They add zero of the separate 91 affine and pressure rows. They include the local affine subtractions and the signed F1 pressure term in the volume operator.

| Form | Polynomial integral bound | Continuum bound in \(G_{\rm in}\) | Required limit |
|---|---:|---:|---:|
| `G_Z_zone1` | 22.1 | **22.11** | 26 |
| `G_F_zone1` | .00015 | **.00034** | .0008 |

[PROVED] The calculation uses 40 patches, 427,310 graph nodes, 488,424 numerator nodes and 34,486 tensor Gauss nodes. The first comparison includes quadrature, node arithmetic and storage. The last comparison also includes interpolation, operator approximation and transfer to the exact welded center. The diagonal additions are already in the exported matrices.

| Charge, rounded up | Material | Strong |
|---|---:|---:|
| Polynomial quadrature, Gram norm | \(8\,10^{-10}\) | \(8\,10^{-10}\) |
| Factor arithmetic, Gram norm | \(1.022\,10^{-6}\) | \(4.913\,10^{-12}\) |
| Storage, Gram norm | \(5.201\,10^{-52}\) | \(5.201\,10^{-52}\) |
| Interpolation and operator, row norm | \(1.945\,10^{-7}\) | \(6.412\,10^{-8}\) |
| Exact-center transfer allowance, row norm | .00004 | .000165 |
| **Total added to each diagonal** | **.001777621** | **\(7.75704\,10^{-8}\)** |

[MEASURED] A floating symmetric eigensolve after unpacking and subtracting the recorded diagonal gives finite-rule norms 21.72965894 and .00012296238. The earlier restricted fine grid gave 21.72501233 and .00012084717. Neither numerical calculation is used for acceptance.

## [PROVED] Domain and branch choices

Write \(Y\) for the shifted-arc Wachspress map, \(\delta\) for physical planar distance to the vertex set, \(d=\min(\delta,.14)\), and \(t\) for distance to the nearest reference vertex. The inherited [P10-C1v3 certificate](c2_unified_tails_report.md) gives a bijection on each face with Jacobian signs \(-,+\). The six matched-cap bounds give \(\delta\le1.0244(.030)<.03074\) wherever either cone cutoff is active. On \(0<t\le .047\), divide the polynomial displacement from the vertex by \(t\) before enclosing it. If the speed error from the secant is \(b\), integrating from the nearer endpoint bounds the arc correction divided by \(q(1-q)\) by \(b/\max(q,1-q)\). On incident edges \(\min(q,1-q)\le t\). Six radial and 256 angular intervals in each star give \(\delta/t<.65\). Thus \(\delta\ge .031\) implies \(t>.047>.015\). The trial is precisely the global field.

At vertex \(i\) of the regular unit-side reference pentagon use the inward ray of argument \(2\pi i/5+\pi+h\), with \(\phi=3\pi/10\), \(h=\pm\phi(1+\beta)/2\). The Voronoi boundary is \(R(h)=1/[2\cos(\phi-|h|)]\). Take the negative half at vertex zero and both halves at vertices one and two on each face. Reflection acts on the three components by \((1,-1,(-1)^f)\) for zero-based face \(f\). It preserves the summed squares and supplies the area factor two.

Each half-sector uses four squares in \((\xi,\beta)\). The variable \(t\) is affine in \(\xi\) between the following endpoints. The degree-21 polynomials \(c_r(\beta)\) are proposals obtained by fitting radial roots for the continued map. The proof tests them on whole sides.

| Piece | Lower endpoint | Upper endpoint | Branch used |
|---|---:|---:|---|
| 0 | \(c_{.03096}\) | \(.17\) | Inner material and full packet |
| 1 | \(.17\) | \(c_{.14}+10^{-7}\) | Inner material and packet ramp |
| 2 | \(c_{.14}-10^{-7}\) | \(.50\) | Outer material and packet ramp |
| 3 | \(.34\) | \(R(h)\) | Outer material, zero packet, integrate only \(t\ge .50\) |

The last square extends the smooth outer branch past the collapsing fan. In the quadrature set
\[
 c=\cos(\phi(1-\beta)/2),\quad \lambda=(1-c)/(1-.68c),\quad
 \xi=1-(1-\sigma)\lambda,\qquad -1\le\sigma\le1 .
\]
Its additional area factor is \(\lambda\). All square derivatives are taken before this substitution.

The 380 reference boxes of `geometry_job` place every other physical vertex farther than .14 and place the complete fan \(t\ge .5\) beyond .14. On pieces 0–2, `verify_cover` encloses the scalar product of the continued displacement with its \(\xi\) derivative strictly above \(10^{-5}\). It checks squared distances on both ends by summing the nonconstant Chebyshev coefficients in absolute value. The lower edge of piece 0 lies between .0309 and .031, its upper edge inside .14. The upper edge of piece 1 exceeds .14 and the lower edge of piece 2 falls short of .14. The tests require at least \(10^{-9}\) clearance from the respective switches. The map errors below preserve the inequalities and monotonicity. In the omitted star distance from its own physical vertex has no interior maximum away from the vertex by local invertibility. On the two boundary arms it increases outwards by the chord and velocity bounds below. Hence the omitted star lies below the cut.

Restrict each true integral to its matching branch. Extending that branch's positive form to the indicated endpoints can only increase it, even at the discontinuity in affine subtraction. The packet rim joins have two continuous derivatives, so the piecewise third derivatives are valid weak derivatives. Circle boundaries and reflection seams have area zero.

## [PROVED] Arc and height corrections across switches

The checker compares a single continuation on each square with **all** active germs on its true part. This gives a uniform derivative correction across ring and mask switches, without requiring a bound on the area of unresolved strips.

For neighboring reference vertex distances \(r,s\), put \(q=r/(r+s)\). Both fractions exceed \(.047/(1+2(.047))>.0428\). For each curved projection fit \(Q=(\Gamma-\mathrm{secant})/[q(1-q)]\) by a polynomial of degree at most 47 in \(\log(q/(1-q))/3.22\). Use the even first coordinate and zero second correction on 12, and oriented and reflected copies on the remaining edges. The axial side is straight. On a P9-A panel write \(q=m+hz\), \(|z|\le1/2\), after halving the slope on 12. For \(a=\min(m,1-m)\), the circle \(|z|=.46a/h\) permits an increment of at most \(-2\log(.54)\) in the logit. `arc_check` expands the reconstructed curve through order 45, bounds the geometric remainder on the unit disk, and subtracts each P9-A polynomial. The derivative cost of a disk error \(E\) is \(E\,j!(2/h)^j\). Differentiating the quotient identity three times gives `fit_quotient_error`.

The companion bound on the actual \(Q\) uses bins of width \(1/128\). With \(p_j=|Q^{(j)}(q_0)|\), maximum step \(w\) and minimum endpoint distance \(a\), differentiating the same identity and integrating twice gives
\[
 |Q'''|\le \frac{.022a^{-1.36}+3p_2+6(p_1+wp_2)}
 {a(1-a)-3w-3w^2}.
\]
The unit chord gives \(|Dq|=(r+s)^{-2}\). Differentiate \((r+s)q=r\) twice more using the distance Hessian and third derivative norms \(1/r,\sqrt3/r^2\). Multiply the resulting jets by the Wachspress factors. Order-five invariance reduces the cubic denominator \(D\) to a constant plus a multiple of \(x^2+y^2\). The two conformal parts of the chord differential and the curved perturbation bound its singular values. The inverse differential, differential, Hessian and third derivative of \(Y\) are bounded by \(5.1,.76,.82,50\), respectively. The map change from the arc fit through order three is bounded in reference coordinates by
\[
 (2.4\,10^{-17},\,5.6\,10^{-15},\,6.4\,10^{-12},\,7.8\,10^{-9}).
\]

Only the last ring transition reaches the domain. Its inner knot is below .0248 and its outer knot is .065. Subtract the continued outer graph from the actual transition **before** taking norms. The incident corner cancels exactly. The remainder is \(D_7+(W_7-1)A\), where \(D_7\) is the last annular term and \(A\) is the rectangular polynomial plus all nonincident corners. Each arm stays within .065 radians of its chord, since its velocity differs from the chord by less than .05 times the chord length. The [P10-A domain and disk estimates](c1_bulk_report.md) apply on these enlarged sectors. On 1,728 boxes (12 log radii by 24 angles at each representative corner), \(H\) is the maximum cosine-law distance from the box center. Use radius \(B=1.25H\), degree 24 for the ring and rectangle and degree 12 for nonincident corners. Use the P10-A guarded product, differentiating its omitted error at cost \(j!(10/B)^j\) by the remaining disk margin in the two complex coordinates \(x\pm iy\). The component bounds through order three are
\[
 (10^{-16},10^{-13},1.1\,10^{-10},1.2\,10^{-7}).
\]

For the weld, `edge_job` takes the actual profile discrepancies for all regular P9-A choices, with 16 subintervals per panel. It uses the longitudinal inverse derivative \((du/ds)^{-1}\partial_s\) on 48 and the corresponding axial derivative on 8. The endpoint speed is below one. For longitudinal distance \(x<10^{-5}\) the active support requires \(\delta\le9x\), excluding those ends. The remaining possible cone transitions use the P10-A differentiated mask majorant, including both sides of each switch. Bound each extra univariate multiplier on 256 intervals. Take the maximum on the disjoint F1 supports and the sum on F2. The component bounds through order three are
\[
 (1.2\,10^{-17},10^{-15},1.3\,10^{-13},2.5\,10^{-11}).
\]

## [PROVED] Polynomial geometry and implicit charts

`Grid.solve` interpolates the auxiliary variables at tensor Chebyshev roots, using 224-bit balls. At a chart the floating proposal only initializes two scalar Newton corrections. The final Arb evaluation requires a residual below \(10^{-42}\) at every node. For the proof take the exact interpolants of the enclosed nodal data, including the final dyadic Newton values. Every coefficient interval is carried into the real operator calculation. In particular there is no need to assume convergence of interpolation to an unknown continued solution.

Write \(E_a\) for the filled Bernstein ellipse with parameter \(e^a\), and \(s=.035\). Check entire **equations** for the finite interpolants on \(E_s^2\).

1. Use the defining equations for \(t,x,y\), clearing the fan cosine. On the first three pieces \(t\) is already polynomial.
2. For each reference tip impose \(e^{2L_i}=(x-x_i)^2+(y-y_i)^2\).
3. Multiply the fitted map by \(D\), using \((L_i-L_{i+1})/3.22\) with the appropriate signs as the fit variable.
4. In each tangent frame impose \(X_0-\gamma w=e^\ell(\cos\theta,\sin\theta)\) and \(w=W(\ell,\theta)\), using the locked polar series.
5. Compare the rectangular polynomial interpolant with the finite rectangular polynomial evaluated at the polynomial position.

For coefficients \(a_{ij}\) the bound on \(E_A\times E_B\) is \(\sum|a_{ij}|\cosh(iA)\cosh(jB)\). For each residual use this inequality inside its elementary formula. At radial order \(n\), use \(A>s,B=2s\). With bound \(M\), the radial tail including aliasing costs at most
\[
 \frac{8M e^{-(A-s)n}}{(1-e^{-(A-s)})(1-e^{-s})}.
\]
Indeed each product coefficient costs at most \(4M e^{-iA-jB}\) by Laurent integration, and the aliased mode on a roots grid has no larger degree. Interchange axes for the other tail. The interpolated nodal residual costs \(4nk e^{s(n+k)}\epsilon\), with \(k\) the angular order. Use \(\epsilon=10^{-42}\) in group 4. The other identities hold exactly at the defining nodal values and include \(10^{-53}\) slack. The five resulting bounds are below
\[
 (5\,10^{-42},5\,10^{-42},4\,10^{-38},2.1\,10^{-34},2\,10^{-36}).
\]

`range_on_square` uses the 65 by 65 cosine grid, absolute discarded coefficients, and the linear interpolation error \((\pi/64)^2(i^2+j^2)/8\) on retained modes. The elevation to \(E_s^2\) costs \(\sum|a_{ij}|\sinh((i+j)s)\), by the product-to-sum formula. There \(|x|,|y|<.95\), \(\Re L_i>-3.5\), \(|L_i-L_{i+1}|<3.5\). The cleared fan cosine has modulus above .57, and \(|D|>1.2\). The first two equation groups therefore correct the coordinates by less than \(10^{-40}\) and the logs by less than \(2\,10^{-36}\) via the principal log of a perturbation of one. The fitted polynomials have derivative below 3000 on the disk of radius 1.1. Substitution into group 3 bounds the position error against the analytic fit by \(10^{-28}\). For example each linear distance has modulus below 3, each logit changes by less than \(2\,10^{-36}\), and the numerator has only five terms with at most four distance factors each.

For the height comparison keep the **polynomial position** fixed. In coordinates \(X_\pm=x\pm iy\) use the maximum norm. The log and angle differentials are the half-sum and scaled half-difference of \(dX_\pm/X_\pm\). Thus each costs at most \(e^{-\Re\ell}\cosh(\Im\theta)\) in this norm. The helical norm of a real vector equals its Euclidean length.

The maximum of the 40 recorded `chart_contraction` majorants is below .37625. To pass from these polar majorants to **complex Cartesian** contraction, include the hyperbolic cosine above. Write \(s_0=\sup_{\rm real}\ell+\Delta\) using the enclosed real upper endpoint, where \(\Delta,\Delta_\theta\) bound the complex excursions including an extra .0001 tube. The tests give \(\Re\ell>-5\), \(|\theta|<1.55\). For \(\Re\ell=x\le0\), use \(|\ell|\le -x+\Delta\). `polar_lipschitz` maximizes \(e^{(a-1)x}(-x+\Delta)^p\) at the upper endpoint or the stationary point, differentiates powers and includes the oscillatory majorant \(e^{|k|\Delta_\theta}\). Hence the Cartesian slope is at most \(.37625\cosh(1.55)<.95\).

For completeness the following finite inequalities, evaluated in 224-bit Arb on the same six locked mode lists, also cover possible excursions to \(x>0\). For mode data \((a,p,j,b,k)\) in `m.W.major`, set
\[
 L(s,t)=|\gamma|\sum_{p=j=0}b(a+k)e^{(a-1)s+kt}.
\]
This is a lower bound for the recorded majorant at \(s=s_0,t=\Delta_\theta\). In face and representative vertex order the six \(L(.4,0)\) exceed \(3.50,1.67,10.43,1.11,9.55,.46\), and \(L(0,.32)\) exceed \(2.94,1.45,13.49,1.11,12.32,.396\). Furthermore \(L(0,0)>.93\) at F1 vertex 2 and F2 vertex 1. Thus \(s_0>0\) excludes these two charts and implies \(s_0<.4,\Delta_\theta<.32\). At \(x>0\), \(|\ell|\le\Delta<4.4\) by the real lower radius. On the remaining four lists the sum
\[
 |\gamma|\sum_{p>0} b\,e^{.4(a-1)+.32k}
 4.4^p\,1.55^j(a+k+p/4.4+j/1.55)
\]
is bounded respectively by \(.334,.095,0,.0074\) (with equality for the empty sum). Adding even the full allowance again gives \((.37625+.334)\cosh(.32)<.95\). These checks only involve the pinned coefficients and the recorded maximum.

The slope bound also holds on the real segment to the zero initial value. On the latter segment the unshifted endpoint is in the P10-A positive half-plane, and the radius is bounded by the sum of the shifted radius and \(|\gamma w|\) plus .0001. Uniqueness on the union of the two segments to zero identifies the same real branch as P10-A.

Since \(|\gamma|>.014\), the derivative before multiplication is below 68. The group 4 defects give a self-map in the scalar disk of radius \(20(1+2\cdot68)2.1\,10^{-34}<6\,10^{-31}\) about the polynomial value. The changes in both log variables lie well inside the reserved tube, using \(|X_\pm|>e^{-5-1.55}\). Uniform contraction gives a holomorphic solution. Combining all five charts, their multipliers of modulus below 1.02 and group 5 gives a height error below \(5\,10^{-30}\).

The real section has a Cauchy disk of radius .00061 in each variable because \(\cosh s-1>.00061\). Thus ordinary partials of order \(j\le3\) cost at most \(j!/.00061^j\) times each analytic error. To detail the conversion back to Cartesian reference coordinates, the inverse square derivatives are bounded by \(230, 5\,10^6, 10^{11}\). Indeed \(|D^j\beta|\le (2/\phi)(j-1)!/t^j\). Invert \(t=a(\beta)+(\xi+1)(b(\beta)-a(\beta))/2\) by differentiation. The lower bounds for \(t_\xi\) are \(.032,.03,.02,.08\), the bounds for \(|t_\beta|\) are \(.04,.125,.125,.56\), and those for \(|t_{\beta\beta}|,|t_{\beta\beta\beta}|\) are 56 and 25000 by Markov applied to the first derivative or direct secant differentiation. The mixed derivatives with one \(\xi\) cost at most half the corresponding bounds. Use the individual minimum radii \(.05,.17,.23,.34\). Composing also with the inverse polynomial map gives bounds \(1300,2\,10^8,3\,10^{13}\) in physical coordinates, using the map bounds and the small fit error. The chain rule hence permits \(10^{-18},10^{-16},10^{-13},4\,10^{-10}\) extra map error in reference coordinates and \(10^{-12},10^{-11},2\,10^{-8}\) for the first three physical height derivatives. The quotient of the true and interpolated common denominators differs from one by less than \(10^{-19}\) through three physical derivatives, by the same estimate starting with the coordinate error.

For the tiny real shift from the polynomial position to the actual one, `chart_bounds` bounds the outer graph through four derivatives. The shifted tangent radii are inside \((.0201,.929)\). Enlarge to \([.02,.93]\) and use radial intervals of width .003. For a mode \(r^a\log^p r\,\theta^q\) of angular frequency \(k\), multiply its absolute majorant (each power base at least one for log and angle) by
\(\prod_{l=0}^{j-1}(a+|k|+p+q+l)/r^j\).
This follows by differentiating the powers of \(x\pm iy\), each differentiation increasing the sum of absolute exponents by at most one. The implicit derivative divisor is bounded below by .30. For the rectangular polynomial use the full normalized box. In each coordinate the physical extrema occur on the boundary. Each arc coordinate is monotone if the chord component dominates the velocity error, and otherwise its excess is at most half that error. This checks the box with \(10^{-12}\) clearance. `rectangle_guard` converts all monomials to Chebyshev coefficients by multiplication by the coordinate and sums the absolute differentiated coefficients. Adding the corner estimates, including reflected copies and the affine slopes, gives bounds \(500,80000,2\,10^7,5\,10^9\) through order four. The radius and angle clearances persist over the shift by the first derivative estimate.

## [PROVED] Material and strong operators

Work with the 797-column numerator \(V=D u_{\rm global}\). The common denominator cancels the rational shape functions in the sampling step. The operator applies the reciprocal of the polynomial denominator and the physical inverse Jacobian, using ordinary jets with binomial multiplicities. `pullback` applies each successive physical derivative to the coefficient and to its argument by the product rule. The same construction differentiates the height in physical coordinates.

For \(p=\nabla h\), \(B=\nabla^2 h\), \(w=(1+|p|^2)^{-1/2}\), put
\[
 A=wI-w^3pp^t,\qquad b=(3w^5p^tBp-w^3\operatorname{tr}B)p-2w^3Bp.
\]
Writing the field as \((v_1,v_2,z)\), the first strong slot is
\[
 -A:D^2z-b\cdot Dz+
 \sum_{i=1}^2\{p_i(A:D^2v_i+b\cdot Dv_i)+2(Dp_i)^t A Dv_i\}
 -{\bf1}_{F1}\delta P .
\]
`strong_models` differentiates both coefficients and field for the other two slots. Use \(d^{-1/2}\) on this expression and \(d^{1/2}\) on its derivatives. The pressure occurs once on F1. For each material component take the ten ordinary Cartesian partials through three with weights \(\sqrt{\binom ja}\,d^{j-5/2}\), where \(a\) counts the second coordinate. Subtract the physical affine jet in the inner branch for orders zero and one. The jets use both physical tangent equations and the pinned trace orientation, including the reversed F2 ray pair. In all 33 rows also include \(\sqrt{2|\det DY_{\rm square}|}\) at the polynomial position with the certified orientation. The fan factor is separate.

`Model` stores a polynomial and a uniform absolute error. Differentiate the full geometry polynomials first and only then truncate each jet. Every discarded coefficient and ball radius enters the error. For multiplication, split each positive Chebyshev index equally between opposite Laurent frequencies. Integer convolution with angular stride \(4k-3\) separates all sums for an \(n\) by \(k\) rectangle. Work with 101 fractional bits and allow \(4nk\,2^{-101}\) per rounded input and retained output. Include discarded high modes by their absolute sum, propagating the input errors by the product rule for differences. For candidate \(C\) for \(1/A\) or \(1/\sqrt A\), the actual residual \(\kappa=\|1-AC^j\|_\infty<.01\) gives error \(\|C\|_\infty\kappa/(1-\kappa)\). In the second case verify \(C>0\) at one point and use the residual to exclude zeros. Enclosing each operator coefficient separately avoids ever differentiating a uniform remainder.

## [PROVED] Numerator synthesis and interpolation

Reconstruct the full dyadic degree \(10,10,46\) recurrences, trig extensions, vertex motions, 76 by 75 radial transform, two linear angular traces, Legendre differences and both harmonic packets when present. All field terms are evaluated on the tensor roots before the two discrete cosine transforms. The polynomial portion times \(D\prod d_j\) has radial degree at most 53, below the chosen orders. The trig numerator uses \(D H_j\) times the real or imaginary part of \(e^{k\pi(-c\pm i(a-1/2))}\) in local side coordinates.

The packet uses the physical tangent speeds at the two ends of the sector and angle \(\alpha=\arccos(-1/3)\). Shift the Fourier line to \(z=ik\) across no pole. For each \(v_j=-3.2-.155j\), the frequency factor before real pairing is
\[
 e^{ikv+(1.5-ik)v_j+.23^2(ik-1.5)^2/2}
 \frac{\sinh(k(\alpha-\theta))}{\sinh(k\alpha)}.
\]
Here \(v\) is the log radius in tangent coordinates normalized by the speed on the chosen ray. The zero quotient is \(1-\theta/\alpha\). Use the conjugate pair with normalization \(.23\sqrt{2/\pi}\), step \(1/16\), half weight at zero and cutoff 72. On the two lines at distance 1.2 the denominator has squared modulus \(\sin^2(1.2\alpha)+\sinh^2(\alpha\Re k)\). With \(|v|<5\), \(v_j<0\), both integrands are bounded by \(10^4e^{-.026(\Re k)^2}\). Summing shifted Poisson modes costs less than \(3\,10^5/(e^{2\pi\,16(1.2)}-1)\). Beyond 72 the Gaussian logarithmic derivative is below \(-3\). Together these give less than \(10^{-43}\) at each real sample. The complex interpolation bounds below apply to the continuous integral.

`estimate_order` selects ellipse parameters \(\eta\ge .65\) separately in each variable with the other variable real. Here are details of the majorants used for a component as a row on the unit input sphere.

* If \([l,r]\) bounds the real radial range, the radial excursion is \(d_0=(r-l)\sinh(\eta)/2\). The maximal argument of a point on the translated radial ellipse follows by the tangent from zero. On an angular ellipse put \(v_0=\phi\sinh(\eta)/2\). The cut excursion \(e=\sum|c_j|\sinh(j\eta)\) gives \(d_0=r(e^{v_0}-1)+e e^{v_0}\) in either complex coordinate \(x\pm iy\). At the fan end the varying coordinate is half a tangent along a fixed bisector. The tangent difference costs at most \(\sinh(v_0)/(2\cos(\phi(1+\cosh\eta)/2)\cos\phi)\). Take the larger of the two endpoint bounds.
* For \(C=1+d_0\), the side-distance factors have modulus at most \(2C\), and \(|x|,|y|\le C\). The trig terms cost at most \(10^5(2C)^4e^{25\pi d_0}\). The angular polynomial bound \(10^{23}(2C)^7 C^{46}\) uses at most 576 monomials and checked individual coefficients below \(10^{19}\).
* Write \(R\) for the complex upper radius and \(\psi\) for the argument bound. The radial factors before the fifth power rim cost at most \(\max(e^{(\psi/.242)^2/2},10\max(1,2R)^{40})\). The Gaussian bound follows by taking the real part of its quadratic exponent. For the logarithmic powers use the decay at zero and the bound on the argument. The Legendre integral formula bounds degree 21 by \(e^{21\eta}\) in the angular case. Multiply by \((1+2R)^5\) for the rim and \(10^{17}(1+R)^2\) for the denominator, finite counts and row coefficients. The checked raw radial coefficients are below \(2.4\,10^7\) and angular row sums below 10.
* In the two tangent coordinates the real linear map takes the form \(c t e^{\pm ih}(1+b e^{\mp2ih})\) up to phase and orientation, with \(|b|<.22\) by the two conformal parts. In the radial case the log excursion in the Fourier modulus costs \(\psi\). In the angular case the bound is
\[
 U=\psi+\phi(\cosh\eta-1)/2+\arcsin(.22)+\arcsin(.22e^{2v_0}).
\]
Indeed the two exponential terms in the sine quotient combine the log radius and angle into the two complex logs. The angular excess beyond the real sector and the imaginary log-radius enter as their signed sums. For \(|k|\ge1\) use the two exponentials separately and the geometric denominator. For \(|k|\le1\) use the removable quotient, bounded by \(100 e^{U|k|}\) from the same log bounds. Completing the Gaussian square gives \(e^{(U/.23)^2/2}\). The 119 coefficients per ray have row sums below one. The denominator and the quintic rim together with both rays and the integral constants fit \(10^{11}(1+R)^7\).

`estimate_order` checks \(M e^{-n\eta}<2\,10^{-33}\) on each axis. Hence an omitted coefficient has Euclidean row norm at most \(8\,10^{-33}\) times
\(\exp[-.325((i-n)_++(j-k)_+)]\).
For a double tail take the geometric mean of the two estimates, and for a single tail use its own estimate. The worst derivative through order three of a mode and its alias costs at most \(2\max(1,i,j)^6\). Summing the single and double tails with \(n,k\le200\) costs less than \(3\,10^{-15}\). One way to check this is to sum \((200+m)^6(401+m)e^{-.325m}\), bounding the successive ratio by .76, then multiply by \(16\,10^{-33}\).

### [PROVED] Arithmetic of the samples

A conversion at \(b\) fractional bits checks the input radius below \(2^{-b}\) and costs at most \(2^{1-b}\) per scalar. An integer right shift to \(b\) fractional bits costs at most \(2^{-b}\). Use 29 to convert uniform entry error to the Euclidean norm of a row. All dot products between conversions are exact.

* The monomial table has 185 fractional bits and the contracted coefficients 125. At most 576 entries have real monomial factors bounded by \(2(1.62)^5<23\) and scalar coefficients below \(10^{19}\). Their row error is below \(3\,10^{-32}\). The at most 130 trace factors and coefficients have 133 bits, with factor bounds 23 and coefficient row sums below 2.
* There are 76 raw radial entries of modulus at most two after multiplication by \(D\), at 150 bits. The 135-bit transform entries are below \(2.4\,10^7\). Each 127-bit output has error below \(3\,10^{-36}\). For the magnitude of the transformed functions use the translated order-47 series on 16 intervals of \([-2.4,0]\). On the radius-four disk the raw modulus is below \(10^8\), giving a tail below \(2\cdot76\cdot 2.4\,10^7\,10^8\,4^{-48}<10^{-8}\) before \(D\). The retained mass is below .01. The angular table of at most 22 entries uses 135 bits, coefficient rows use 131, and the angular output uses 127. Legendre differences are at most two and angular coefficient row sums below ten. The product of the 75 paired entries thus costs below \(1.1\,10^{-31}\) per row.
* For the shifted integral, split the hyperbolic quotient at \(e^{\alpha k}\) to avoid growing intermediate factors. The two real tables use 128 and 155 bits, with at most 2,306 paired frequencies, magnitudes bounded by 2 and 1, respectively. Shift the result to 127 bits before multiplication by the 119 coefficient rows at 130 bits. Including both rays, the error is below \(10^{-32}\).
* Each of at most five final shifts costs \(29\cdot 2^{-117}\). Thus the sample error is below \(2\,10^{-31}\) per component row. Each exact cosine transform has absolute row sum at most two. After the first transform the signed bit check gives modulus below 512 on each scalar. To bound the earlier samples, let \(m\) be the maximum absolute column sum along the first axis. Orthogonality of cosine inversion gives \(m\le n\sqrt n\,(512+2^{-117}+2^{-121}m)\). Hence \(m<513n\sqrt n\). The first transform rounding costs at most \(29\cdot513n\sqrt n\,2^{-121}<6.7\,10^{-30}\) per coefficient row before its shift. The second costs at most \(29\cdot512 k\,2^{-121}<1.1\,10^{-30}\). Propagating sample errors and both shifts to 117 bits gives less than \(2\,10^{-29}\) per final coefficient row.

The absolute derivative factor is \(D_j(i)=\prod_{l<j}(i^2-l^2)/(2l+1)\), evaluated at the endpoint. For the actual orders \(n\le112,\ k\le195\), the maximum over \(u+v\le3\) of \(\sum_{i<n,j<k} D_u(i)D_v(j)\) is below \(2\,10^{16}\). Together with the omitted tail this fits \(10^{-12}\) for **each** numerator partial in Euclidean row norm. The checker retains smaller rectangles for integration. It computes the actual 797-entry squared norm of every dyadic coefficient by integer sums of squares. The discarded rectangle is paid separately with these endpoint factors.

## [PROVED] From polynomial rows to continuum forms

For each input partial let \(M\) bound its full interpolated row and \(E\) the discarded tail plus \(10^{-12}\). For each model coefficient \(A\) with absolute error \(e_A\), `precision_bounds` allows \(M e_A+(\|A\|_1+e_A)E\), summed over its terms. Affine and pressure rows have norm below 4, with no interpolation charge. Add squared errors of different rows and multiply the norm by two for the square area. The fan only restricts the square. Combine patches by the square root of the sum of squares.

For polynomial integration, `margins` differentiates the nonnegative table of actual coefficient row norms with the positive Chebyshev derivative matrices. Sum over the inactive coordinate. Convolve each resulting univariate majorant with its operator coefficient majorant, **sum the terms of a row**, square by convolution and add over rows. This majorizes the tail for every unit input. Products of Chebyshev modes split into nonnegative weights at the sum and difference degrees, so assigning all mass to the sum degree is conservative for tails. The positive Gauss rule is exact through degree \(2m-1\). In the tensor difference, replace one axis at a time. Integral plus rule has mass four on one axis and the remaining axis has mass two. Accordingly charge eight times the majorant mass from degree \(2m\) onward. The checker chooses \(m\) so this is below \(10^{-11}\) for each axis, summed even over the two forms.

On the fan the radial substitution is affine with factor at most one. For the angular remainder, `fan_bank` covers the upper half of each candidate ellipse with 256 complex interval arcs and uses conjugation. On and inside it \(\Re c<1.4\) by the maximum principle. Hence \(\lambda\) is analytic and \(|\lambda|<4\). For every real \(\sigma\), the substituted \(\xi\) lies in the ellipse with semimajor axis at most \(\max(|\lambda|+|1-\lambda|)\) by convexity. Sum the two-variable coefficient bounds there for the actual row factors and call the sum of their squares \(S\). The holomorphic continuation uses ordinary squares of real rows. The angular Gauss error including radial integration is bounded by
\[
 64 S e^{-2m\eta}/(1-e^{-\eta}).
\]
Indeed the univariate Chebyshev tail includes a factor two, the integral and rule mass four, the radial mass two and the Jacobian bound four. This too is below \(10^{-11}\). Thus every patch costs less than \(2\,10^{-11}\) and the combined polynomial quadrature allowance is \(8\,10^{-10}\).

`gl_grams` evaluates the retained jets at the actual tensor nodes. For a retained radial order \(a\), let \(d_u=\sum_{i<a}D_u(i)\), \(e=29\,2^{-99}\), and \(M_{uv}\) be the derivative mass above. The checked angular and radial matrix conversions at 121 and 116 fractional bits and the shifts to 99 bits cost at most
\[
 (1+d_u)(e+2^{-120}M_{00})+2^{-115}(M_{0v}+1)
\]
for partial \((u,v)\). Multiply by absolute operator masses and sum within each row. The positive rule has mass at most four and the resulting norm is checked below \(10^{-9}\) per patch. Weighted operator entries use 130 bits and the final factors 163 fractional bits, with at most 191 magnitude bits plus sign. For the remaining products fewer than 32 terms per row, jet magnitudes below \(10^{17}\), and fewer than 200,000 nodes give less than \(10^{-15}\) additional norm error. The whole calculation uses \(10^{-8}\) for this node arithmetic in each form.

Each signed factor is assembled before taking a Gram product. FLINT integer matrix products sum the 30 material or three strong rows, with all 797 columns and all cross terms. Let \(T\) be the exact rule Frobenius norm enclosed by the checker. The factor contribution to the Gram error is \(10^{-8}(2T+10^{-8})\). Shifting the exact Gram from 326 to 180 fractional bits costs \(797\,2^{-180}\) in spectral norm. Add both charges and the quadrature charge before the first congruence.

## [PROVED] Transport to the exact center

All estimates below apply to a Euclidean unit input before the final metric comparison. Let \(\widetilde Y\) be the polynomial position, \(\Psi=(\widetilde Y-Y)\circ Y^{-1}\). Combining the arc and polynomial errors and differentiating the inverse map gives
\[
 \|\Psi\|,\|D\Psi\|,\|D^2\Psi\|,\|D^3\Psi\|
 \le 3\,10^{-17},\,4\,10^{-14},\,2.1\,10^{-10},\,1.4\,10^{-6}.
\]
For example, for \(r=5.1\) the second and third inverse derivatives cost \(s=.82r^3\) and \(r(50r^3+3(.82)rs)\). `transport_guard` performs the composition. Comparing the polynomial height jet with the continued outer jet at \(\widetilde Y\), shifting to \(Y\) and restoring the ring and weld gives differences in \(p,B,D^3h\) below \(2\,10^{-11},10^{-9},2\,10^{-6}\). The component-to-Frobenius factors are at most \(2,2,3\) through order three.

Before transport, the polynomial material norm is at most 22.1 by the first congruence. Adding the interpolation and operator error leaves the weighted material norm below 23, also on the restricted domain in the original measure. In fact the relative change of the square root Jacobian is below \(10^{-12}\) by the differential bound and the relative change of any power of \(d\) used here is below \(10^{-14}\) by the displacement and \(d\ge.031\). On the selected branch there is no indicator change. Denote by \(M_j\) the raw \(j\)-th derivative norm weighted by \(d^{j-5/2}\). We may use \(M_3,M_2\le23\), \(M_1<550\) since the added affine gradient has norm at most \(2.4\) and the two planar areas sum to less than one. Similarly \(M_0<6000\) using the translation bound .48. Multiplication by the denominator ratio or its reciprocal through order three contributes less than \(10^{-12}\) per derivative norm by the product rule.

Write \(e_j=\|D^j\Psi\|\) and \(h_*=.14\). The changes of the raw first three weighted derivative rows cost at most
\[
 E_1=e_1M_1,\quad
 E_2=(2+e_1)e_1M_2+h_*e_2M_1,\quad
 E_3=((1+e_1)^3-1)M_3+3h_*(1+e_1)e_2M_2+h_*^2 e_3M_1,
\]
with \(10^{-12}\) added to each for the denominator. The physical affine gradient is constant and the change of its value term costs at most \(2.4(.031)^{-5/2}\|\Psi\|\). Including the value, weight and measure changes within \(10^{-9}\) leaves the material change below .00001512.

Let \(C_2=(p,-1)\otimes A\), \(C_1=(p,-1)\otimes b+2(BA,0)\), with the last zero denoting the third row. The P10-A weighted bounds give \(|p|<.181, |B|<.83, |D^3 h|<13\) at both jets and on the segment. Differentiating \(A\) in its vector argument gives multilinear operator bounds \(1,6,32\) in orders one to three, with Frobenius output. For example the first bound uses \((\sqrt2+2)|p|+3|p|^3\). The divergence costs a further \(\sqrt2\) on the differentiated tensor. The product estimates in `transport_guard` give
\[
 (\Delta C_2,\Delta C_1,\Delta DC_2,\Delta DC_1)
 \le (4.87\,10^{-11},3.63\,10^{-9},2.57\,10^{-9},6.90\,10^{-6}).
\]
Here \(\Delta\) denotes a norm of a difference. Using symbols for their norm bounds on the right, the strong and differentiated strong changes cost at most
\[
 \Delta C_2 M_2+C_2 E_2+h_*(\Delta C_1 M_1+C_1 E_1),
\]
\[
 \Delta C_2 M_3+C_2 E_3+
 h_*[(\Delta DC_2+\Delta C_1)M_2+(DC_2+C_1)E_2]+
 h_*^2[\Delta DC_1 M_1+DC_1 E_1].
\]
Pressure is unchanged. The measure and weight changes act on the already contracted rows and fit \(10^{-9}\). The sum is below .00009638. The diagonal calculation uses the larger transfer allowances .00004 and .000165. This comparison uses weighted derivative control from the verified material Gram and preserves the signed PDE cancellation in the main term.

## [PROVED] Packing and generalized comparison

For the stored finite-rule Gram \(G_0\) let \(s\) include quadrature, factor arithmetic and storage. The first 224-bit Arb congruence proves \(G_0+s I\preceq p_0^2 I\) with \(p_0=22.1\) or .00015. For the combined interpolation and transfer row cost \(e\), the final diagonal addition is \(s+(2p_0+e)e\), rounded **up** to a multiple of \(2^{-180}\). Indeed for each unit input, restricting the modeled integral only decreases it, and the norm of the remaining modeled rows is bounded by \(p_0\). The triangle inequality then gives the claimed Loewner upper form, including every cross term.

Both matrices are stored under `matrix` in signed little-endian lower triangle order, row by row including the diagonal, with shared exponent \(-180\), zlib compression and base64 encoding. Entry widths are 24 and 20 bytes respectively. The checker unpacks and compares the exact integers. No additional spectral error is needed. The final comparison uses the pinned lower bound \(G_{\rm in}\succeq (1-3.211\,10^{-14})I\). For each price \(p\) it forms the difference \(p^2(1-3.211\,10^{-14})I-G\). A floating inverse Cholesky factor proposes a dyadic congruence. The actual congruence in 224-bit balls has maximum absolute row sum distance from the identity below \(10^{-8}\), proving strict positivity and full rank. The two comparisons concern Zone 1 alone.

## Reproduction

Run from this directory with Python, python-flint 0.9.0, FLINT 3.6.0 and the pinned project inputs. The local backend uses the macOS wheel and compiles the small FLINT kernels with clang++ in an automatically removed temporary directory. `--workers` accepts 1 through 18 and defaults to 8. Each worker uses one FLINT thread. Optimized Python execution is rejected.

~~~sh
python3 -B c2_zone1_bulk_grams.py --workers 8
python3 -B c2_zone1_bulk_grams.py --verify --workers 8
~~~

The verification command recomputes the two complete packed forms, all guard records and the 64 relative input hashes. It compares the canonical JSON byte for byte. A failed comparison, failed enclosure or missing target prevents successful exit.

[MEASURED] An independent `--verify --workers 8` run completed all 40 patches in 1,437.23 seconds and returned exit code 0. It reproduced the complete certificate byte for byte with SHA-256 `5d2319f241f81a0dedde4f0a49d3520a66d09909d7ccbaad43fb99c3f9694549`. The two generalized comparisons and target status were `[PROVED]`. The auxiliary six-list inequalities in the chart argument were also checked separately at 224 bits.
