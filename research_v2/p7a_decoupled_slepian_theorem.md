# P7-A · Real common-denominator cone concentration

[Verifier](verify_p7a_slepian_budget.py) · [180-bit comparisons](p7a_slepian_budget.json) · [P6-A guards](p6a_actual_charts_audit.md) · [P5-B operator and norms](p5b_continuum_compact_K_proof.md)

## Decision

**[PROVED]** The literal complex moments in the brief have real rank **2,778** at \(m=198\). The repair in this note uses the single **real modulus** \(|D|\). It preserves the proposed scalar weight, works on the even fiber, and gives an exact isometry of rank **1,392**. A concentration matrix for the cone jets gives a sufficient rank **797**, including all six scalars. Both orthonormal input bases have Gram condition number exactly one.

**[CONDITIONAL]** At the cubic width .90, the respective bounds on \((\beta,b_{\rm har},M(60,.15))\) are \((.101104,85.636,5415)\) and \((.113251,85.679,5464)\). For rank 797 the sufficient preimage ceiling at \(h_*=.15\) is \(z_*<113.494\). The first tested split with \(h_{\rm deep}<.08\) leaves **762** middle columns for the cone alone, or **706** with one local sector correction. The latter covers 91 columns analytically with \(z_{\rm deep}<83.390\). In either case \(z_{\rm mid}\le76.98,\ h_{\rm mid}\le.130\) would suffice by Hilbert sums of the two blocks. These are sufficient dimensions and prices. No optimality is claimed.

**[MEASURED]** P6-A's strip, bulk, cap and trace inputs are sampled. Additional probes here apply its cap and trace routines to larger split radii. The same rounding and 16% padding rule is used.

**[OPEN]** The full geometric envelopes, the standing P5-B hypotheses including index, the middle preimages and the nonlinear bridge require independent validation. Any preimage run using different projections requires a comparison of spaces before its results can be combined with this note. Neither an unweighted Fourier concentration test nor an eigenvalue plotted in double precision supplies that comparison.

## 1. Real moments and the seven fibers

**[PROVED]** Use the P6-B physical fiber order
\[
 (12,\Re24,\Re48_1,\Re48_2,\Im24,\Im48_1,\Im48_2).
\]
Write \(a=3/2,\ \alpha=\arccos(-1/3),\ z=a+ik,\ L_k=\sqrt{1+k^2},\
 t=e^{-\alpha k},\ F_c=t(\cos(\alpha z)-c),\ D_c=zF_c,\ D=z\prod_cF_c\)
for \(c=-1,1,-1/3\). The positive-frequency Fourier convention is inverse measure \(dk/(2\pi)\) on the entire line. In each real fiber the unitary variable is \(g=L_k^{3/2}\widehat Y_f/\sqrt\pi\) on \([0,14]\) with Lebesgue measure. The low band is orthogonal to the high band. Unspecified negative frequencies are conjugates.

A complex constraint on a real fiber imposes both real and imaginary parts. Independence follows by multiplying a real relation by \(|D|^2\). This gives \(\Re(P(k)\overline D)=0\) for a complex polynomial of degree below \(m\). Expand in powers of \(t\). The polynomial coefficients vanish individually by continuation to \(k>0\), taking the slowest remaining exponential at \(+\infty\) successively. The constant and linear coefficients of \(\prod F_c\) are \(b^3,b^2/3\) with \(b=e^{-ia\alpha}/2\). Their ratio is nonreal, forcing \(P=0\). This proves rank \(14m+6\). Multiplication by a complex phase on each real fiber also violates the real-valued positive-frequency representation of even e12. Taking just the real part does not give the proposed Gram.

Instead use
\[
 w=L_k^{-3}|D|^{-2},\qquad \phi_j=\sqrt w\,q_j,\qquad
 \widehat Y_{f,j}=\sqrt\pi\,L_k^{-3} q_j/|D| .
\]
The \(q_j\) are the **exact** positive-leading orthonormal polynomials for \(w\,dk\), in increasing degree, shared by all seven fibers. Thus the orthogonal complement annihilates
\(\int k^j\widehat Y_f/|D|\,dk\) for \(0\le j<m\).
The scalar block consists of the five orthonormal endpoint rows in D,A,U order and volume as in P4-A. Each scalar is kept in both active and middle subspaces.

For either orientation of an arc the positive outgoing frequency takes the real and imaginary components with factors \(1,\pm i\), and phase \(e^{ik(u-\log L)}\). Right ends conjugate the data first. The even arc has zero imaginary part. At the triple take the signed orthonormal pair \(P\) of [P4-A §1](p4a_explicit_Q_and_compact_K_spec.md), then its complete link decomposition in §2. Its spectral projections are orthogonal contractions. The \(A,U,D\) channel lists are \((-1,-1/3,1,1),(-1/3,1),(-1)\). They also follow by substitution of the orthogonal columns in the P6-B function eigen. The incidence reversal \(J\) has norm one. The copy factor is at most 2 counting the two ends and repeated copies as in P5-B. The real/imaginary combination costs at most \(\sqrt2\), and the real inverse transform contributes \(1/\sqrt\pi\). For \(.415<L<.592,\ -X\le u\le0,\ 6\le X\le18\),
\[
 y=u-\log L\in I_X=[-X+.5,.88].
\]
This tighter asymmetric interval is important for both the phase and the pole estimate. All estimates below are uniform in \(L\). No commutation of the link projections with unequal length phases is needed.

## 2. Scalar bounds and orthogonalization

**[PROVED]** Put \(d=-\cos(a\alpha),\ s=\sin(a\alpha),\ A_0=(1+t^2)/2,\ B_0=(1-t^2)/2\). The factor moduli are
\[
 A_0-dt,\quad A_0+dt,\quad \sqrt{(dA_0-t/3)^2+s^2B_0^2}.
\]
Use \((1-t)^2/2+(1-d)t\) for the first. Dyadic interval subdivision in weights gives
\[
 .05904<\min|D|<.059046,\quad
 .00011675<w<285.11,\quad 2441760<\max w/\min w<2442056 .
\]
The reverse witnesses use \(k=.0644,.063,14\). The \(dk\)-orthonormal shifted Legendre Gram therefore has both eigenvalues in this weight interval. Two certified Rayleigh quotients sharpen the other sides to
\[
 .00011675<\lambda_{\min}<.000116775,\qquad
 284.1810<\lambda_{\max}<285.11,\qquad
 2433589<\kappa_2(G)<2442056 .
\]
The synthesis condition is below 1562.708. The finite Gram and the weight ratio have different meanings.

**[PROVED]** Here is the independent recurrence check. Work in \(x=k/7-1\). Starting at \(q_{-1}=0,\ q_0=1/\sqrt{\int w}\), set \(a_j=\langle xq_j,q_j\rangle_w\), \(p=xq_j-a_jq_j-b_jq_{j-1}\), \(b_{j+1}=\|p\|_w,\ q_{j+1}=p/b_{j+1}\) with initial \(b_0=0\). Self-adjoint multiplication and degree give orthogonality to all earlier columns, and the leading coefficient never vanishes. This proves exact condition one for every \(m\).

For a numerical certificate, use 1,536 Chebyshev roots on the \(x\) interval. In the ellipse of log radius .10 the holomorphic weight is \((1+k^2)^{-3/2}/[D(k)\overline{D(\bar k)}]\). All possible zeros of the denominator lie on the imaginary axis. The axis intercept is below \(\eta=\pi/\alpha-a\), the nearest one. A 2,048-box circle test gives \(\sup |w|<10^{12}\). The interpolation error is bounded by twice the Chebyshev tail, below \(8.25\,10^{-54}\). For \(T_j\) the usual Chebyshev polynomials, integrate \(T_iT_j\) with \(dk=7\,dx\) by the sum and difference identity. The integral equals \(r_{i+j}+r_{|i-j|}\) with \(r_j=7/(1-j^2)\) for even \(j\) and zero otherwise. The verifier bounds each discrete cosine coefficient error by \(5\,10^{-47}\), then each Gram entry error by \(1.08\,10^{-42}\). All intermediate large dot products use exact integers with scale \(2^{180}\).

The rounded three-term construction is checked a posteriori. For its Chebyshev coefficient rows \(U_i\), the maximum \(\ell^1\) norm is below 490. Add the Gram entry error times the squared maximum to the largest absolute entry of \(UGU^t-I\), then multiply by 198. Thus **all** eigenvalues of the rounded synthesis Gram are in \(1\pm5.10\,10^{-35}\). The JSON exports the integer diagonals and normalizers in the recurrence convention of stieltjes, including the constant normalizer in slot zero. The exact recurrence defines the theorem. Binary64 only proposes two trial polynomials for the Legendre witnesses. Their numerator and denominator are both re-evaluated with the enclosed moments.

## 3. Bernstein proof, including the modulus phase

**[PROVED]** For the literal complex moments the coefficients of \(M_c=\prod_{c'\ne c}F_{c'}\) have the following absolute values in increasing powers of \(t\).

| \(c\) | 0 | 1 | 2 | 3 | 4 | sum |
|---|---:|---:|---:|---:|---:|---:|
| \(-1\) | 1/4 | 1/3 | 1/6 | 1/3 | 1/4 | 4/3 |
| \(1\) | 1/4 | 2/3 | 5/6 | 2/3 | 1/4 | 8/3 |
| \(-1/3\) | 1/4 | 0 | 1/2 | 0 | 1/4 | 1 |

These sums bound \(|M_c|\). In the cone kernel \(t\sin(z\ell)\), \(0\le\ell\le\alpha\), the decays are \(\alpha\pm\ell\) with coefficient moduli \(1/2\). The angular lift adds \(\theta\in[0,\alpha]\). Thus the correct maximum rates are \(6\alpha\) for \(H,Y\), and **\(7\alpha\)** for \(E_\theta v\). The \(5\alpha\) shortcut misses terms. The \(Y\) product has coefficient sum at most \(16/3\) apart from \(z\). Normalized orders two for \(Y\) and three for \(H,E_\theta v\) produce polynomials of degree at most three. The derivative of the lift's linear factor costs at most \(3/\alpha\) times one lower power.

On the ellipse of log radius \(\tau=1.04\) the exponent for \(e^{(iy-b)k}\) is bounded by
\[
 7\big(\sqrt{17.5^2\sinh^2\tau+b^2\cosh^2\tau}-b\big)
 \le 7(17.5)\sinh\tau
\]
since \(7\alpha\sinh\tau<35\). Truncation at degree \(m-4\) gives a scalar exponential error below \(1.872\,10^{-22}\). Multiplying by \(2\sqrt{2/\pi}\sqrt{\int w}\sqrt3\,2(5.334)(18.5)^3\) bounds the normalized jets by \(3.24\,10^{-16}\) on the literal complement. This smaller error uses twice the real rank.

**[PROVED]** For the real modulus use \(R=D(k)\overline{D(\bar k)}\). The germs to approximate, before exponentials and jet factors, are
\[
 f_0=\sqrt R,\qquad f_c=\sqrt R/D_c.
\]
The square root is positive on the real axis. At the closest pair \(\pm i\eta\), the cosine plus one has double zeros on its respective sheet. The square root has simple zeros at both. Within \(|\Im k|<.5\) on the imaginary axis the only pole of these germs is that of \(f_{-1}\) at \(-i\eta\). The next possible branch points are at \(\pm .5 i\) from the \(-1/3\) factor.

For positive Chebyshev coefficients deform the unit circle via \(k=7(1-\cos(\phi-i\tau))\), with \(\tau=\min(1.05,\max(.25,|\phi|-.02))\) for \(-\pi\le\phi\le\pi\). When \(|\phi|\ge .27\) and \(\cos\phi>0\), \(\cos\phi\cosh\tau<1\) since \(\cos\phi\cosh\phi\) decreases there. Thus the swept imaginary axis has intercept \(7\sinh^2(.25)/\cosh(.25)\) between \(\eta\) and .5. The square root continues across the two even zeros of \(R\) by factoring them out. The deformed contour contributes through its logarithmic length density at most \(\sqrt2\).

The pole has absolute residue
\[
 R_*=\sqrt{(a-\eta)/(a+\eta)}\,\frac{4ds}{\alpha}
       \sqrt{\tfrac23(2d^2-1-\tfrac13)}<.292713.
\]
Indeed the two real modulus factors continue as \(t^2(\cosh^2(\alpha k)-d^2)\), whose derivative at the zero has modulus \(2\alpha ds\). The vanishing denominator factor has quadratic coefficient of modulus \(\alpha^2/2\). At the pole \(|e^{(iy-b)k}|\le e^{.88\eta}\). Write \(\sigma=\operatorname{arcosh}((\sqrt{4+(\eta/7)^2}+\eta/7)/2)\). The residue contribution to the Chebyshev tail from index \(m\) is bounded by
\[
 \frac{2R_*\,\max((a+\eta)^3,1+3/\alpha)e^{.88\eta-m\sigma}}
 {7\sqrt{(\eta/7)\sqrt{4+(\eta/7)^2}}\,(1-e^{-\sigma})}
 <6.684\,10^{-12}.
\]
The square root in the denominator comes from the Joukowski derivative. Negative coefficients equal positive coefficients by inversion symmetry.

For the rest of the contour, put \(K=|k|\) and
\[
 B=\sqrt{|R|}\max\left(1,K^2,
 \max_c\frac{\max((a+K)^3,\max(1,K)^3(1+3/\alpha))}{|D_c|}\right).
\]
Bound both half-circles using both reflected factors. The interval sum on 2,048 equal subarcs of \([0,\pi]\) bounds the average of
\(2\sqrt2\, B \exp(17.5|\Im k|+3\alpha\max(0,-\Re k)-m\tau)/(1-e^{-\tau})\)
by \(3.71\,10^{-18}\). Here the extra \(t\) in the normalized sine is already counted in the \(3\alpha\). Cauchy–Schwarz with \(\int w<85.689\), the copy and Fourier factors, two arms, and the three-channel square sum on the contour only give
\[
 S_{\rm poly}<1.97456\,10^{-10}.
\]
All retained Chebyshev terms integrate to zero on the real complement. This bound covers every partial through the indicated orders uniformly, with the Euclidean copy sum at each \(u,\theta\). The pole explains why simply reusing the entire-function estimate at rank 1,392 would fail.

## 4. Exact concentration and split recipe

**[PROVED]** This section specifies the basis uniquely, including ties. Work on a single real isometric fiber. All integrations in \(k\) run from 0 to 14. Define
\[
 \Gamma_0=L_k^{-3/2},\qquad \Gamma_c=L_k^{-3/2}/D_c,\qquad
 U_{cj}(s;g)=\int k^j\Gamma_c(k)e^{sk}g(k)\,dk .
\]
Here 0 is the separate identity row, and \(j=0,1,2\) there or \(0,1,2,3\) on each of the other three channels. For \(p=.10\), put
\[
 \Omega_X=[-3\alpha-p,p]+i[-X+.5-p,.88+p],\qquad
 G_X[g]=\frac1{\pi p^2}\int_{\Omega_X}\sum_{cj}|U_{cj}|^2\,dA.
\]
Use real polarization throughout. Holomorphic disk averaging gives \(\sum_{cj}|U_{cj}(s)|^2\le G_X[g]\) at every point of the unpadded rectangle. This controls the angular continuations as well as oscillations at real physical coordinates.

Include the following **actual** derivative energies. At \(y\in I_X,\ 0\le\theta\le\alpha\) form the transforms by integrating \(g(k)e^{iyk}\) times
\[
 \Gamma_0,\qquad
 \Gamma_c\,t\sin(z(\alpha-\theta)),\qquad
 \Gamma_c\,t\sin(z\alpha)(1-\theta/\alpha)e^{-k\theta}.
\]
Take all partials \(\partial_y^i\partial_\theta^j\) of total order at most three in the latter two, and the three orders through two in the first. Let \(A_X[g]\) be the sum of their 63 squared moduli **averaged** over the rectangle \(I_X\times[0,\alpha]\). Reversing \(\theta\) supplies the other arm. Both real quadratures are included. Thus restrictions to actual translated windows, both arms and the full \(H^3\) jet list are controlled. The chart, masks and restoring power are charged in §6.

Expand the sines. Each term uses points in the unpadded rectangle. For \(z^j\) the coefficient norm is at most \(B_3=\|(1,3a,3a^2,a^3)\|_2\), and for lift derivatives the cost is at most \(1+3/\alpha\). Hence \(A_X\le 63 B_3^2G_X<5000G_X\). Use
\[
 C(X,F)=G_X+10^{-5}A_X+F(G_6+10^{-5}A_6),\qquad
 B(X,F)=G_X+F G_6 .
\]
Consequently \(B\le C\le1.05B\). Disk averaging commutes with the Euclidean channel sum, and orthogonal link projections can be applied after the channel-specific transforms. More explicitly, for fixed \(c\) use that projection on the vector of incoming scalar transforms, then square-sum in \(c\). Dropping each projection bounds this by the sum over rows and \(c\) before projection. The two sine exponentials each have coefficient modulus \(1/2\). Combining opposite arms by the triangle inequality costs 2. The remaining factor is at most \(2\sqrt{2/\pi}\) as in §1. Thus \(4\sqrt{2/\pi}B_3\sqrt{1.05}<29\) accounts for all conversions. A bound \(\lambda_{r+1}(B)\le\epsilon\) on the entire real fiber gives normalized jet bounds on the discarded subspace of the compressed **\(C\)** of
\[
 S_X=29\sqrt\epsilon,\qquad S_6=29\sqrt{\epsilon/F}.
\]
These are operator bounds for every unit combination, including across the seven independent fibers.

For reproducibility, the exact matrix on an orthonormal list \(\psi_i\) has entries
\([C(\psi_i+\psi_j)-C(\psi_i-\psi_j)]/4\) with \(X,F\) fixed. Equivalently multiply each complex transform against the conjugate of the other and take the real part. The \(y\) integral on \([l,r]\) uses
\((e^{ir(k-k')}-e^{il(k-k')})/(i(k-k'))\), with diagonal \(r-l\). The decay integral in \(G\) is given in §5. Apply the following operations in order.

1. On the 198 real functions \(\phi_j\), take the top 113 orthonormal eigenvectors of \(C(18,10^7)\) in descending order. Repeat the same map on each fiber. Append the six scalar axes. This is \(P_{\rm active}\) of rank 797.
2. On the resulting 113 **functions**, compress \(C(X,10^{12})\), diagonalize again in descending order and retain the first \((\dim P_{\rm mid}-6)/7\) per fiber from §7. Those columns plus the six scalars form \(P_{\rm mid}\). Each remaining column belongs to \(P_{\rm deep}\).
3. Within each eigenspace project the coordinate axes in order onto it, orthogonalize successively, discard exact zeros and normalize with a positive divisor. This fixes signs and any multiplicity, including a tie at the cutoff. Concatenate by fiber then by eigenvector index within each block. The two changes of basis are real orthogonal. The condition number of every exact retained or discarded frame is one. No eigenvector gap hypothesis enters the proof.

The matrix below is a **certificate for the dimensions**. Its eigenvectors live on auxiliary nodes. For preimages use the preceding continuous matrix entries.

## 5. Enclosing the discarded spectrum

**[PROVED]** Treat \(B\) as \(T^*T\) for the real operator collecting all \(U\) rows on the two rectangles, weighted by \(1,\sqrt F\) with measure \(dA/(\pi p^2)\). Bound the positive eigenvalues on the output side \(TT^*\). Factor out \(\sqrt{\nu}=L_k^{-3/2}/R\), where \(R=|D|^2\) on the real axis. The remaining column vector \(v(k)\) consists of the real and imaginary parts of
\[
 k^j e^{sk}R,\qquad k^j e^{sk}R/D_c .
\]
Both symbols are entire after cancellation. In particular \(R/D_c=\bar z\overline{F_c}\prod_{h\ne c}F_h\overline{F_h}\), where the bars mean reflected analytic factors. This use of the squared denominator in a positive covariance leaves the input space unchanged.

The subdivision of §2 verifies
\[
 \nu=w/|D|^2 < V(k)=400000e^{-10k}+6000e^{-3k}+12e^{-k}+.012e^{-.38k}.
\]
Use \(k=7(1-\cos\phi)\). Since \(dk\le7d\phi\), positive operator order bounds \(TT^*\) by \(7\int_0^\pi V(k)v(k)v(k)^t d\phi\). This step costs no sign or phase assumption about the input. The calculation applies to the entire low band and hence by min–max to either nested compression.

Apply Gauss–Chebyshev quadrature with \(J_0=230\) angles \((i+1/2)\pi/J_0,\ i=0,\dots,J_0-1\). For one rectangle the real node Gram has entries
\[
 \frac{7\sqrt{V(k_i)V(k_j)}}{J_0 p^2}
 \frac{e^{p h}-e^{-(3\alpha+p)h}}{h}
 \Re\left[
  \left(\sum_{\ell,c} f_{\ell c}(k_i)\overline{f_{\ell c}(k_j)}\right)
  \int_{-X+.5-p}^{.88+p} e^{iy(k_i-k_j)}dy
 \right],\quad h=k_i+k_j ,
\]
where \(f_{\ell c}=k^\ell R\) or \(k^\ell R/D_c\) with the degrees above. Add \(F\) times the corresponding matrix at 6. The realification is essential. The nonzero eigenvalues agree with those of the finite output covariance.

For clarity, the quadrature error is in operator norm. On the ellipse of log radius 1 let \(K=7(1+\cosh1)\). Each of the three identity amplitudes has polynomial coefficient bound \((a+K)^2(16/3)^2 K^2\), and each of the twelve others has bound \((a+K)(16/3)4K^3\). These count all absolute coefficients, leaving only the exponential decay factors. Real and imaginary parts extend using reflected coefficients. In a product the phase magnitude is at most \(35.2\), and the total decay lies in \([-.2,22\alpha+.2+10]\). The convex exponent
\[
 7\big(\sqrt{35.2^2\sinh^2 1+b^2\cosh^2 1}-b\big)
\]
is largest at the left endpoint by interval comparison. Sum squared amplitude bounds over components, allow both real parts, multiply by \(|\Omega_{18}|/(\pi p^2)\) and the coefficient sum of \(V\). This bounds the bilinear kernel by Cauchy–Schwarz, also for complex ellipse arguments. Exactness through degree 459 and positivity cost at most \(14\pi\) times the Chebyshev tail from degree 460. The resulting error per rectangle is below \(1.54\,10^{-48}\).

**[PROVED]** The verifier separates the two phase endpoints by the sine and cosine addition formulas. The real and imaginary coefficients after the decay integral and off-diagonal division have magnitude below \(10^8\) and interval width below \(2\,10^{-42}\). The phase sine and cosine widths are below \(10^{-50}\). Conversion to fixed point adds at most \(2^{-180}\) each. Four products in the angle addition and an endpoint magnitude below 18 on the diagonal give an absolute error below \(10^{-40}\) per endpoint entry. Both endpoint and quadrature charges are multiplied by \(1+F\).

For candidate \(\lambda\), subtract its downward dyadic rounding from the fixed-point matrix. Eliminate the largest remaining absolute diagonal by a signed square-root column. Integer square roots and integer divisions merely choose a column. Update the full remaining lower triangle, charging one dyadic unit per entry and the maximum residual in the removed pivot row at each step. If the resulting sum times \(J_0\) is \(\eta_0\), the exact shifted matrix is within \(\eta_0\) in operator norm of the signed column sum. On the orthogonal complement of its \(r\) positive columns the sum is nonpositive. Thus
\[
 \lambda_{r+1}(B)\le\lambda+\eta_0+
 (1+F)(2J_0\,10^{-40}+\epsilon_{\rm quad}).
\]
This proves a sufficient rank even in a cluster. It does not require signs of tiny eigenvalues to be stable.

| window | \(F\) | trial \(\lambda\) | additive error below | retained per fiber |
|---|---:|---:|---:|---:|
| 18 | \(10^7\) | \(3\,10^{-14}\) | \(4.61\,10^{-31}\) | 113 |
| each middle window | \(10^{12}\) | \(10^{-15}\) | \(4.61\,10^{-26}\) | 72 to 108 |

The second row uses a new compression for each \(X\). The uniform pairs \((S_X,S_6)\) are below \((5.023\,10^{-6},1.589\,10^{-9})\) and \((9.171\,10^{-7},9.171\,10^{-13})\), respectively.

## 6. Outer charges and repriced continuum theorem

**[CONDITIONAL]** Assume [P6-A §6](p6a_actual_charts_audit.md) on its stated domains, including all P5-B standing hypotheses, \(26,42.2,634\), the minimum planar lift, and the padded coefficients in the selected guard set. The code reconstructs each set from the saved samples and checks exact equality. Fix \(N=14,T=18\), strip ramp width .22 and the original cap quintic between .01 and .03. Neither projection changes the trial away from its input space.

**[PROVED]** Under these hypotheses, given normalized bounds \(S_X=s,S_6=c\), set \(D_0=\sqrt{X-6}\,s,\ D_1=\sqrt6\,c\). Use the following separate outside allowances for normal, planar, interior before transport, and direct angle rows.
\[
 O=(520D_0+3100D_1,\ 1300D_0+7300D_1,\
       110s+6300D_1,\ 500(D_0+D_1)).
\]
For \(X=6\) the first term of the interior allowance may be omitted. The code retains it with the smaller \(s=c\) when pricing only the cutoff region.

Here are details of the bounds. In the product rule for restored polar jets convolve the log mask list, the coefficient jet list, and \((2.5^j)_{j=0}^3\) by binomial convolution. For entries \(x,y,z,t\) the Cartesian price is
\[
 \|(x,\sqrt2 y,2(z+y),\sqrt8(t+3z+2y))\|_2 .
\]
This follows by differentiating log radius and angle, as in P5-B §2.3. Take the mask \((1,2,6,60)\) on the outer six log units and identity farther down. Multiply by \(\sqrt\alpha\) for angular integration and the cap pullback for material. Use identity for the single \(H\), and twice the indicated \(\ell\) or \(B\) list for the lifts. The normalized \(H\) bound already includes both arms. The physical Jacobi cost is below 2.01. On \([-X,-6]\) the main field is flat harmonic. The full cap metric row norm including force is below 34.54. Its coefficient \(e^{.64u}\) has \(L^2\) norm at most \(e^{-6(.64)}/\sqrt{1.28}\) here. Thus the interior term is below \(110s\), including the small common lift. This saving is useful for rank.

For angles take the inner log quintic of P5-B falling on \([-X,1-X]\). On its support derivatives through two of \((1+r/L)^3-1\) cost at most \(10r\) even for \(X=6\). Outside, the three power-factor bounds are \((2,1,1)\) on the cap, and use the shape and common lists in checks. Apply the \(H^2\) integer product bound to the normalized outer differences, allowing both masks and the central input. The central input is counted through each midpoint with compatible jets. This gives 500 including the copy combination. The inner and outer estimates add before taking the global fractional norm. No sharp spatial restriction acts on an \(H^{3/2}\) field.

For \(P_{\rm poly}^{\perp}\) take both \(s,c=S_{\rm poly}\). For the discarded finite columns alone the four entries of \(O_{\rm discard}\) are below
\[
 (.009061,\ .022649,\ .00057704,\ .008702).
\]
On the active complement combine each pair of allowances in quadrature by orthogonality of the two input blocks. Use the deep P6-A estimate once on the whole low band. The combined entries are below \((.009061,.022649,.00057705,.008702)\). P6-A's volume price uses just the outside normal allowance in place of its old scalar reserve. Its high band, transport, material, Hilbert sums, \(10^{-8}\) reserves and positive root at 7418 are unchanged.

| order, width | \(m\) | rank | \(\beta\) upper | \(b_{\rm har}\) upper | sufficient \(z_*\) below at .15 | \(M(60,.15)\) upper |
|---|---:|---:|---:|---:|---:|---:|
| 3, .90 | 198 | 1392 | .101104 | 85.636 | 115.071 | 5415 |
| 3, .81 | 198 | 1392 | .188549 | 85.385 | 101.875 | 5830 |
| 2, .90 | 198 | 1392 | .162642 | 85.643 | 106.126 | 5695 |
| 2, .81 | 198 | 1392 | .239768 | 85.389 | 92.095 | 6169 |
| **3, .90** | 198 | **797** | **.113251** | **85.679** | **113.494** | **5464** |
| 3, .81 | 198 | 797 | .195332 | 85.428 | 100.614 | 5873 |
| 2, .90 | 198 | 797 | .170458 | 85.686 | 104.780 | 5739 |
| 2, .81 | 198 | 797 | .245138 | 85.432 | 90.961 | 6210 |

The main active ceilings at .05 and .10 are 127.288 and 121.486. For \(q=\sqrt{\beta^2+h_*^2}<1\) and \(t=\sqrt{b_{\rm har}^2+z_*^2}/(1-q)\), the conditional price is \(\sqrt{(26+42.2t)^2+t^2}\). Substitution of \(z_*=60,h_*=.15\) is a design calculation. The deep prices in §7 alone do not imply these preimage hypotheses.

## 7. Middle and deep budgets

**[MEASURED]** The original tight P6-A cap comparison applies up to \(e^{-18}\) only. The verifier's measure routine reuses P6-A's QD center, edge tables, signed common sum, trace calculation and cap tensors. It sweeps a 71-point geometric radius mesh enlarged by the listed radii and knot neighborhoods, with 13 angles on each of the six representative sectors. The additional measurements are saved separately. At each \(X\) the new guard set uses cap tensors up to \(e^{-X}\) and trace differences through \(e^{1-X}\). Its \(X=18\) padded entries reproduce P6-A exactly. At 6 the padded cap metric row norm including forcing is about 9.5523, compared with 2.5499 at 18. Substituting the latter on the entire interval would be unjustified.

**[CONDITIONAL]** Assume these additional ceilings globally on their respective domains. The following numbers are upper bounds for all unit vectors in the indicated deep space. The radius column is rounded to nearest. A dash means the support separation used in the correction proof is unavailable.

| \(X\) | \(e^{-X}\) | mid | deep | raw cutoff upper | \(h_0\) | \(z_0\) | \(h_1\) | \(z_1\) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | .00247875 | 510 | 287 | \(6.67\,10^{-8}\) | 147.036 | 176.164 | — | — |
| 8 | .000335463 | 538 | 259 | \(6.36\,10^{-8}\) | 21.113 | 96.351 | — | — |
| 10 | \(4.5400\,10^{-5}\) | 587 | 210 | \(6.34\,10^{-8}\) | 3.8325 | 85.791 | 32.840 | 103.765 |
| 11 | \(1.6702\,10^{-5}\) | 615 | 182 | \(6.34\,10^{-8}\) | 1.8084 | 84.543 | 1.2490 | 84.202 |
| 12 | \(6.1442\,10^{-6}\) | 643 | 154 | \(6.33\,10^{-8}\) | .88238 | 83.896 | .27761 | 83.525 |
| 13 | \(2.2603\,10^{-6}\) | 671 | 126 | \(6.33\,10^{-8}\) | .44223 | 83.620 | .13142 | 83.429 |
| **14** | \(8.3153\,10^{-7}\) | **706** | **91** | \(6.33\,10^{-8}\) | .22678 | 83.484 | **.074629** | **83.390** |
| 15 | \(3.0590\,10^{-7}\) | 734 | 63 | \(6.33\,10^{-8}\) | .11899 | 83.415 | .048755 | 83.372 |
| **16** | \(1.1254\,10^{-7}\) | **762** | **35** | \(6.33\,10^{-8}\) | **.064247** | **83.381** | .036317 | 83.364 |

Here \(h,z\) bound the homogeneous residual and material price as in P5-B §6. Both columns use the same skeleton trace. A zero-trace correction can improve the *sufficient estimate* without changing the exact homogeneous response. These rows do not demonstrate a need for a specific number of 2D solves. At 14 one may reserve the 706 middle columns, including scalars, for separate treatment. The table does not validate the conjectured 250–286 middle columns.

**[PROVED] Cutoff under the stated tests.** The annulus \([.01,.03]\) lies wholly in \([-6,0]\) in log radius. Its raw comparison combines the weighted interior value and derivative rows with the local integer \(H^2\) angle rows. Use the \(6\)-window part of §6 with \(S_6<9.171\,10^{-13}\). Add the transport coefficient times the **entire** cone material price to the interior row, accounting for possible nonlocality of the planar minimum extension. The resulting raw norm is below \(6.67\,10^{-8}<10^{-6}\) for all rows. The outer six-unit allowance alone, passed through P6-A finish with volume, its own material charge, \(42.2\) and the \(10^{-8}\) reserve, costs \(<6.085\,10^{-7}\). The full transport term is charged globally in \(h\). This accounting does not define a spatial restriction of a nonlocal Schur inverse.

### 7.1 Pure analytic cone

**[PROVED]** Under the stated tests, use exactly P5-B §2's uncut Mellin solution on each incident sector, its boundary recovery, \(E_\theta\) lift of the common term, and its quintic cutoff. Use the fixed minimum planar convention of that work. No new bulk preimage solve enters the zero-correction price. The following estimate gains over multiplying the entire interior defect by its worst pointwise coefficient at the split.

Let \(W=r^aH,\ g_j=r^{j-a}D^jW\) in Cartesian sector coordinates with measure \(du\,d\theta\) including copies. The global sum of the four squared norms is at most \(H_*^2\), \(H_*=2(10.556637)\). For \(j=1,2\), contraction of the trace-free symmetric tensor \(D^{j+1}W\) against any unit vector has squared Frobenius norm half its squared norm. Indeed in an orthonormal frame the two adjacent independent components alternate with their negatives. Thus
\[
 \|g_j'\|^2+(a-j)^2\|g_j\|^2=\tfrac12\|g_{j+1}\|^2 .
\]
This uses the full-line integral of the cross derivative, zero by \(H^1\) density. At \(u=-X\) the uncut polar estimate of §6 costs at most \(113\sqrt\alpha S_X\) for the complete jet vector. With \(\delta=.64,\ q=e^{-\delta X}\), integrate \(g_j(-X-y)\) from the boundary and apply Cauchy–Schwarz and \(\int_0^\infty y e^{-2\delta y}dy=(2\delta)^{-2}\). On \(u<-X\),
\[
 \|e^{\delta u}g_j\|\le q\left(L+b\|g_{j+1}\|\right),\qquad
 L=113\sqrt{\alpha/(2\delta)}S_X,\quad b=(2\sqrt2\,\delta)^{-1}.
\]
For the padded raw metric list \((E,E',d,d',V,V')\) this gives the flat-coordinate source bound
\[
 g=q\left[
 H_*\big\|(V,db,Eb,V',(d'+V)b,E+(d+E')b)\big\|_2
 +L\big\|(d+E,d'+V+d+E')\big\|_2\right].
\]
The first and second forcing rows use \(g_0,g_2,g_3\) after the substitution. The repeated \(g_3\) in the second row is combined before taking its norm. This is weighted_source in the code.

Put \(v_*=2(4.807),\ U_*=v_*\,\mathrm{angle\_lift},\ c_*=100qU_*\max\ell_{\rm deep}\), using the P5-B angular constant below 4.657. With \(c_X,c_F\) the padded pullback and forcing, the four prices before adding §6's \(O\) are
\[
 \left(c_X(H_*+c_*),\
 c_X(B_\infty+100q\max B_{\rm diff})U_*,\
 c_F g+4c_Xc_*,\
 2000 e^{-X}+40qv_*\max S_{\rm deep}+1000qv_*\max\ell_{\rm deep}\right).
\]
Use P6-A finish for material conversion, transport, volume, and \(h=A+42.2\,i+10^{-8},\ z=\mathrm{mat}+26i+10^{-8}\).

### 7.2 One local sector correction

**[PROVED]** Under the stated tests, for \(X\ge10\), take the metric perturbation of \(W\) alone and multiply by the log quintic falling from \(-X\) to \(1-X\). Solve for the negative of this source by the flat zero-Dirichlet inverse on each complete sector. Equivalently use the angular sine transform and the radial multiplier \(((j\pi/\alpha)^2-(a+i\xi)^2)^{-1}\) for the negative Laplacian with the appropriate cancellation sign. Multiply the answer \(w_1\) by the quintic \(\chi\) falling on \([-7,-6]\), then add it to the normal realization. Its trace is zero. Its physical support lies in \(r\le e^{-6}\). It uses no global pentagon equation.

In raw forcing units the source costs \(g_1=g+330S_X\). The transition lies in the unmasked region, so §6's \(110S_X\) multiplied by \(1+2\) covers the transition and its derivative. Let \(w_*=7g_1\). To check this Dirichlet constant use [core §3.2](core_lemma_h52_dtn_audit.md) with \(x=\xi^2,\ B=x+1/4,\ U=x+9/4,\ V=(j\pi/\alpha)^2\). Write the highest angular term as \(F'+Bu'\), then use Young with prices 49 and \(49/48\) on the squares. All coefficients of
\[
 49(1+B)[(V-9/4)^2+2(V+9/4)x+x^2]-
 \left(1+U+UB(1+B)+(1+2B+3B^2)V+
 (1+3B)[(3/2-V)^2+x]+\tfrac{49}{48}B^2V\right)
\]
are nonnegative in \(x,V-2.70\), verified by exact rational expansion. This bounds the other terms by 49 times the value part of the forcing. The \(F'\) term uses the broken norm directly, with no false sine boundary condition.

For the two rays the squared flux cost is bounded by P5-B §1.2's adjoint estimate
\[
 \sqrt{1+k^2}\,\frac{\sinh(\alpha k)/(2k)+1/(2a)}{\cosh(\alpha k)-d}.
\]
The checker uses 512 boxes through 8 and decreasing \(\coth(\alpha k/2)\) and \(k/(\cosh(\alpha k)-1)\) above 8. The norm bound \(M\) is below 5.84336.

Write \(t_*=\pi/\alpha,\ \lambda=a+t_*,\ l=X-8,\ e=e^{-\lambda l}\). Beyond \(u_0=1-X\), the solution is a sum of outgoing \(r^{-\mu}\sin(\mu\theta)\) with \(\mu=jt_*\). The growing powers are excluded by the weighted norm. In each material row the squared angular integral is diagonal in these modes. For rows 1–3 this also follows from the analytic power derivative and orthogonality of cosines of the difference frequencies after contracting both Cartesian directions. Each normalized mode decays as \(e^{-(a+\mu)(u-u_0)}\). Hence
\[
 \|w_1\|_{K^3(u\ge-7)}\le e w_*,
 \qquad \|e^{\delta u}(g_j(w_1))_{j=0}^3\|
 \le\sqrt{\lambda/(\lambda-\delta)}e^{\delta(1-X)}w_*=:w_\delta .
\]
The second inequality integrates each outgoing square and uses the maximal weight on the inner part. The scaled Cartesian cutoff derivatives are bounded by \((1,2,12,95)\), so \(\|(\chi-1)w_1\|_{K^3}\le150e w_*=:w_t\).

On the two rays an outgoing mode contributes at most
\[
 \frac{2\mu(1+(a+\mu)^2)}{\sqrt\alpha\sqrt8\,\mu(\mu+1)(\mu+2)}<3
\]
times its exterior \(K^3\) price to the normalized flux \(H^2\) norm, before decay. This follows by retaining just the third Cartesian tensor and using the normalized sine. Sum by Cauchy–Schwarz after the gap to obtain \(t_f=3e w_*/\sqrt{1-e^{-2t_*l}}\). The multiplier \(\chi-1\) costs 11 in \(H^2\) and vanishes with the required jets at \(-7\). For the excess \(\chi((1+r/L)^3-1)\) the \(H^{3/2}\) cost is bounded by \(M_e=\mathrm{mult}(b,3b,11b)\) with \(b=3v+12v^2+9v^3,\ v=e^{-6}/.415\). The additional angle allowance is \(\sqrt2((1+M_e)M g_1+11t_f)\) after combining ends.

Finally write the corrected Jacobi term as the cancelling flat Laplacian, the metric perturbation on \(w_1\), and the full Jacobi operator on \((\chi-1)w_1\) inside the support cap. With \(J_6\) the padded force-weighted row norm, add \(J_6 w_\delta+4c_{X,6}w_t\) to the outside, transition and common charges \(O_i+330c_{F,6}S_X+4c_Xc_*\). Add \(c_{X,6}(w_*+w_t)\) to the normal material bound and use \(e^{-6}\) as the inner volume radius. This proves the one-step column of §7. The large cost at 10 is the conservative exterior cutoff bound.

## Reproduction

Run the following from the repository root.

~~~sh
/Users/mingyu/project-kelvin/.venv/bin/python -B research_v2/verify_p7a_slepian_budget.py --write
~~~

The default recomputes the interval and integer certificates using the archived additional measurements and prints JSON. Add `--measure` to rerun the QD probes. The only output path with `--write` is [p7a_slepian_budget.json](p7a_slepian_budget.json). Pairs of decimal strings enclose comparison expressions. The sampled values, exact counts, dyadic recurrence integers and input thresholds are recorded separately. Working precision is 180 bits. The proof uses explicit enclosures of arithmetic and discretization errors, with no claim of 180 correct decimal or binary digits in a sampled chart.
