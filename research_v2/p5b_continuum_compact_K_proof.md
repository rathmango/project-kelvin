# P5-B · Finite input compression of the continuum Schur defect

[180-bit checks](verify_p5b_continuum_K.py) · [budget](p5b_continuum_K_budget.json) · [P4-C](p4c_smooth_center_and_continuum_M.md) · [P4-B](p4b_nonlinear_lipschitz_and_guards.md) · [P4-A](p4a_explicit_Q_and_compact_K_spec.md) · [core](core_lemma_h52_dtn_audit.md)

## Decision

**[CONDITIONAL theorem]** For the new \(Q_0\) below, under the pointwise chart and coefficient tests in §§2–4, one can take an **orthogonal projection on the input** as \(UV\). In the main case
\[
 \operatorname{rank}UV=1994,\qquad \|I-TQ_0-UV\|<.239607.
\]
A tighter allocation gives **1924** at .246874. The ranks include all six scalars. A second Schur application gives **1658** rows at .246544 and needs the Dirichlet response. A weaker second-order collar test gives **3408** rows in one pass. These are different constructions. No certification of P4-A's 37 or 44 directions follows.

**[OPEN on the actual center]** The new chart tests have not been verified. They include almost conformal coordinates over a specified depth, coefficient jets and a transport bound. The original 14+4 guards alone do not give these comparisons. The finite matrices of preimages for this input space are missing too. No certified \(a_*\), coupled inverse or Newton theorem on the welded center follows.

| Main comparison in P4-B material units | Bound under the tests |
|---|---:|
| \(\|r_I\|,\|r_A\|\) including ignored inputs | .002902, 1.007264 |
| \(\|K_0\|\), \(K_0=I-TQ_0\) | 1.028305 |
| approximate harmonic realization, exact homogeneous realization | 80.64433, 80.69281 |
| \(\|K_\infty\|,\ M_1(K_\infty)\) after summing the complementary solve | 1.030004, 16.48007 |
| \(\|K_\infty-UV_\infty\|\) and all its tails | 0 |
| **If** the finite homogeneous preimage cost is 60 and its Schur error .15, \(a_*,q_*,M_{\mathcal L}\) using \(Q_0\) | 100.556, .282686, 5943.37 |
| Same hypothetical preimages with \(q_*\) rounded up to .40 | 7100.36 versus 7418 |

The rank comparison for \(K_0\) uses neither a derivative bound nor spatial truncation. On the whole defect the tail **lower** bound at .001 exceeds .93 even after ten subtractions, as explained in §5. The norm of a projected error and a spatial tail have different meanings.

Run from the root. The first command checks the inequalities and prints the budget, retaining archived diagnostics. The second recomputes the separate measurements and writes only the new JSON.

~~~sh
/Users/mingyu/project-kelvin/.venv/bin/python -B research_v2/verify_p5b_continuum_K.py
/Users/mingyu/project-kelvin/.venv/bin/python -B research_v2/verify_p5b_continuum_K.py --measure --write
~~~

All design comparisons use 180-bit interval arithmetic. Pairs of decimal strings enclose **comparison expressions**, so a left endpoint is not generally a lower bound on an operator norm. Floats under diagnostics are samples only.

## 1. Local cap shift

### 1.1 Two obstructions

Set \(m=3/2,\delta=.64,\alpha=\arccos(-1/3),t_*=\pi/\alpha\). The only positive Dirichlet exponent crossed up to 2.5 is \(t_*\). The exponent 2 is a threshold for a *specified constant* source. A general weighted order-one forcing has no tip value. For example, on a flat sector take a cutoff of
\[
 u=r^{m+\delta}\sin(t_*\theta)/(1+|\log r|),\qquad f=\Delta u.
\]
This gives a source at shift \(\delta\), but no stronger shift. No subtraction of the two powers \(t_*,2\) puts its flux on the 2.45 line. Translating a unit bump down the log end rules out any positive uniform shift for arbitrary base forcing. The center's regularity does not constrain the incident angle datum to be smooth.

Also, an \(r^\delta\) coefficient error acting on \(r^{t_*}\) can produce a particular solution at \(t_*+\delta<2.45\). A curved singular function or more terms can be needed even for smooth forcing. For a specified constant in normalized coordinates the quadratic term solves \(g_2''+4g_2=\mathrm{const}\) with zero end values, without resonance. The five leading channels follow P2-B, with equal unsigned outward fluxes on the two arms and the antisymmetric sector at 6d omitted.

### 1.2 Quantitative local implication and nonlocal edge norm

Here is a separate unit-source experiment for the Dirichlet part. Use an intrinsic sector chart with \(r=s/(1-s/L)\) on each arm, \(R_1=.14,\ t=\log(r/R_1)\), so the physical cap is slightly smaller than \(s=.14\). The two coordinate derivatives on each arm are orthogonal with lengths \(\rho=s(1-s/L)\) in log coordinates. Put \(\widehat u=r^{-m}u,\ D_t=\partial_t+m,\ G=r^{2-m}\Delta_0u\) in that chart. Use full-copy sums. The following are **extra local hypotheses**, all on \(t<0\).

* \(\|\widehat u\|_{H^3}\le U=100\cdot26\) for unit P3-A forcing. The uncut physical flux has complete edge cost at most 42.2.
* For \(\sigma=\mu'-m\le\delta\) require the pulled-back source term in \(e^{-\sigma t}G\) to cost at most 100 in \(H^1\). This needs a weighted source estimate. For the remaining differential terms require the two rows (value, gradient) on the derivative tuple of \(\widehat u\) to have pointwise matrix norm at most \(100r^\delta\) after factoring out the exponential, including its logarithmic derivative. These are tests on the flattened equation and its first coefficient derivatives. Thus \(\|e^{-\sigma t}G\|_{H^1}\le G_*=100+100R_1^\delta U\) from the base solution alone.
* At \(\sigma=.95\) impose this last total source bound independently on the improved problem, with the same solution and flux budgets after explicit lifting. The preceding argument cannot give it.
* The multiplier from flat normalized flux to physical vertical flux, including \(W^{-1}(r/\rho)^m\), has \(H^{3/2}\) cost \(\le50\) on a smooth continuation of the inner half. For bounds \(a,b,c\) through order two use \(M(a,b,c)=\sqrt{(a+b)(a+2b+c)}\) by integer product estimates and interpolation.

Use the falling quintic \(p(v)=1-10v^3+15v^4-6v^5\), saturated outside \([0,1]\). Let \(\chi\) fall between \(R_1/2,R_1\) linearly in \(t\) through this polynomial. Its three derivative bounds are \(d=1.875/\log2,\ e=6/\log^22,\ f_3=60/\log^32\). The commutator is \(2\chi'D_t\widehat u+\chi''\widehat u\). Including its gradient gives the shifted source budget
\[
 J=(1+d)G_*+2^\sigma U[(1+\sigma)(2d(1+m)+e)+2e(1+m)+f_3].
\]
On the complete cylinder solve the flat problem at \(\mu'\). The difference from the base solution is exactly the first homogeneous power, by projection on each angular sine and testing both exponential ends of the homogeneous ODE. Existence follows by sine division for \(L^2\) and one tangential derivative, then the ODE for the third angular derivative. This uses no sine condition on the differentiated source.

For both normalized fluxes the even and odd adjoint solutions in P2-B §2 bound the squared \(H^1\)-to-\(H^{3/2}\) norm by
\[
 \sqrt{1+k^2}\frac{\sinh(\alpha k)/(2k)+1/(2\mu')}{\cosh(\alpha k)-|\cos(\alpha\mu')|},\qquad k=|\xi|.
\]
Up to 1 maximize the numerator at 1 and minimize the denominator at 0. Above 1 use \(\sqrt{1+k^2}\le\sqrt2 k\), replace the cosine modulus by one, and use decreasing \(\coth(\alpha k/2)\) and \(k/(\cosh(\alpha k)-1)\). Call the resulting norm \(C\).

Continue the physical power with the exact conversion multiplier and a second log quintic \(\psi\) falling between \(R_1/4,R_1/2\). The remainder is the sum of the inner shifted solutions times their \(\psi\)'s and the central original flux times \(1-\psi_l-\psi_r\). To weight towards one end the opposite term acquires a ratio of exponentials with derivatives bounded by \(1,2\sigma,4\sigma^2\) on its support. Apply the product test to the ratio times the cutoff together. The binomial convolution of the two jet lists costs at most the product of their \(M\)'s. Hence, with \(R\) in physical arclength,
\[
 B_R^D\le C_B\left(\frac{R}{.14(1-R/.415)}\right)^\sigma,
\quad
 C_B=\sqrt2(1+\sigma^2)^{3/4}
 \left[(1+M(1,2\sigma,4\sigma^2))50 M(1,d,e)CJ+
 4^\sigma M(1,d+\sigma,e+2d\sigma+\sigma^2)42.2\right].
\]
Indeed, conjugating \(\Lambda^{3/2}\) shifts the symbol by \(i\sigma\), bounded from \(H^{3/2}\) to \(L^2\) by \((1+\sigma^2)^{3/4}\) for \(\sigma<1\). Shift first on compact smooth data and use weighted density. Add the end estimates in squares. This includes the nonlocal effect of the middle.

| \(\mu'\) | \(C\) | \(J\) | \(C_B\) | comparison at .001 | sufficient radius for .15, rounded down |
|---|---:|---:|---:|---:|---:|
| 1.95 | 4.035 | 1269721 | \(1.260\,10^{10}\) | \(1.365\,10^9\) | \(7.41\,10^{-26}\) |
| 2.10 | 2.742 | 1394190 | \(1.215\,10^{10}\) | \(6.270\,10^8\) | \(9.24\,10^{-20}\) |
| 2.45, extra premise | 1.647 | 1747460 | \(1.638\,10^{10}\) | \(1.501\,10^8\) | \(3.36\,10^{-13}\) |

The largest passing radius of **this inequality** is \(R_1 b/(1+R_1 b/.415)\), \(b=(.15/C_B)^{1/\sigma}\). The cost comes principally from the annulus (over 995640 in the first commutator) and reweighting the full trace. For the complete defect one would still need the direct term and the actual weighted forcing size. The auxiliary high-frequency realization below can have a nondecaying interior defect at a tip. Assigning it this shifted source budget would be incorrect.


## 2. A different compression problem

Use the P4-B §4.1 fixed planar minimum extension, P4-A chord gauges, zero trial jets and pressure, and the P4-C §3 Schur formula. Assume their global continuum, incidence, symmetry, transversality and index hypotheses throughout. Work on full arcs, e12 even, and the orthonormal direction pair on e48. Write \(Y=\rho^{-1/2}y\) after scalar endpoint removal, \(x=\log(s/(L-s))\), \(\Lambda=\langle D_x\rangle\). Input norm is \(\|\Lambda^{3/2}Y\|_2\) plus the Euclidean scalar block in Hilbert sum. In material estimates allow \(\sqrt2\) for repeated copies of e24 and e48, and another \(\sqrt2\) when sending the whole line to both end models. At A the two e12 ends are reflected copies.

Split at \(N\) by orthogonal full-line Fourier projection. Use \(u=\log r=\log L\pm x\) pointing away from each end. In formulas for moment counts \(T\) is a positive log length, distinguished from the Schur operator by context. On the low band send the entire line to the complete link at each end. Use P4-A §2 signed matrices \(C_v\) and their orthogonal eigenspaces with eigenvalues among \(1,-1,-1/3\). In an eigenchannel \(c\), for \(z=m+ik\), the value and scalar field symbols are
\[
 v=\frac{\sin(\alpha z)}{z(\cos(\alpha z)-c)}\widehat Y,\qquad
 H=\frac{\sin(z(\alpha-\theta))I+\sin(z\theta)J}
             {z(\cos(\alpha z)-c)}\widehat Y .
\]
Here \(J\) reverses arms with the incidence sign, before compression. Real inverse transforms are understood. Use \(r^mH\) multiplied by \(q=p(\log(r/.01)/\log3)\). Recover actual transverse motion from the projected trace \(qr^mv\) as in P4-A. The cap radius is .03 in \(r\). The small \(e^{-T}\) below is a proof split with **no differentiated physical mask at that scale**.

### 2.1 The finite input test

For each independent real link channel impose both parts of the \(n\) complex moments
\[
 \int_0^N k^j e^{-ikT/2}\frac{\widehat Y_c(k)}{D_c(k)}\,dk=0,\quad
 D_c=z(\cos(\alpha z)-c)e^{-\alpha k},\quad 0\le j<n .
\]
Any polynomial basis of this span works. Include all six scalar coordinates. Let \(P\) be orthogonal projection onto these Riesz representers in the **isometric** input metric. Thus the Fourier representers include \(\langle k\rangle^{-3/2}\). Take \(Q_0\) equal to the trial on \(P^\perp\) and zero on \(P\). Only seven independent channels need moments, four at A, two at U and one at D.

In fact the real rank is \(14n+6\). Convert any real relation back from eigenchannels. On positive physical frequencies each arc gives the two phases \(e^{\pm ik(T/2+\log L)}\), conjugating and reversing frequency at the opposite end. For the even arc take the real part, which supplies the conjugate phase. Apart from common Sobolev factors the coefficients are real analytic on \(k>0\), so a relation on \((0,N)\) continues there. As \(k\to+\infty\), \(D_c/z=e^{-im\alpha}/2+O(e^{-\alpha k})\) uniformly in \(c\). Divide by the largest polynomial power and multiply by \(k\). The two leading coefficients vanish since the phases have distinct frequencies and their sum tends to zero (average its squared modulus). The limiting change of eigenbasis is invertible at each vertex. Descend in degree. This says nothing about numerical conditioning of the moment Gram.

### 2.2 Why finitely many tests suffice

**[PROVED]** Define a lift from either side by \(E_\theta v=(1-\theta/\alpha)e^{-|k|\theta}v\) and its reflection. For \(-T\le u\le0\), all the following normalized partials are bounded in the copy sums by
\[
 S=200\sqrt N(m+N+3)^3
 \frac{2\exp[NT\sinh(\tau)/4-(n-3)\tau]}{1-e^{-\tau}} .
\]
Take \(Y\) through order two and \(H,E_\theta v\) through total order three before restoring \(r^m\), for unit low input annihilating the moments.

Indeed \(|D_c|\ge.05\). For \(c=-1\) use \(|\cos(\alpha z)+1|=\cosh(\alpha k)-d_0\) with \(d_0=-\cos(m\alpha)\), and minimize after multiplying by \(e^{-\alpha k}\). For the other channels use the real part. After factoring the moment density, each integrand is a sum of polynomial factors of degree at most three times \(e^{ik(u+T/2)-bk}\), \(0\le b\le3\alpha\). For \(Y\) this uses the extra linear factor \(z\). On the Bernstein ellipse \(k=N(1+\cos(v+i\tau))/2\) the exponential costs at most
\[
 \exp\{N[\sqrt{(T/2)^2\sinh^2\tau+b^2\cosh^2\tau}-b]/2\}
 \le \exp(NT\sinh\tau/4),
\]
using \(3\alpha\le T/2\). Truncate its Chebyshev expansion at degree \(n-4\) by the circle integral for its coefficients. The retained product integrates to zero. The constant 200 covers \(1/.05\), both signs, copies, Fourier normalization, the two arms and the sums of absolute exponential coefficients. Derivatives of the linear angular factor give at most \(3/\alpha\) times a lower power. Matrix projections in the eigenbasis are contractions. No frequency sampling or analytic continuation of the input is used.

### 2.3 Low cap guards and prices

**[CONDITIONAL geometry]** Use disjoint cap charts up to .03, with the side coordinates and first conormal jet of §1. Only this smaller cap is used from here on. No extension to .14 is required for the rank estimate. An explicit chart to test starts from the intrinsic tangent sector projected onto the fixed planar graph. On both sides prescribe the difference of the actual planar foot from the linear ray and the angular derivative difference using the projected conormal times \(\rho\). Interpolate the four differences by cubic Hermite polynomials in \(\theta/\alpha\) and add to the linear chart. Require injectivity, clearance, symmetries and the following tests on this or another fixed matched chart.

* Pullback to physical planar material coordinates from the polar Cartesian \(X=K_m^3\) norm has pointwise jet matrix cost \(\le5\), improved to \(1.08\) for \(r\le e^{-T}\), where \(d\le2r\). Here \(d=\min(.14,\mathrm{dist}(\cdot,\mathcal V))\) as in P3-A. Specifically, map \((r^{j-5/2}D^j w)_{0:3}\) by the inverse chain rule to \((d^{j-5/2}D^j_{\rm plane} w)_{0:3}\) times the square root of the absolute planar Jacobian. Test the operator norm on symmetric jets. This is a finite pointwise test.
* In the deep cap write the scalar normal Jacobi operator up to sign as \(\Delta_0+E:D^2+b\cdot D+V\). Require \(|E|,r|DE|,r|b|,r^2|Db|,r^2|V|,r^3|DV|\le6r^\delta\) in Cartesian sector coordinates. The change of the two forcing rows \((r^{-1/2}f,r^{1/2}Df)\) to the physical \(d\)-rows including Jacobian must cost at most 1.1.
* For projected data \(v\) let \(B\) give the planar parts of the recovered velocity in the incident copies. The actual signed normal values are \(v+\ell v\), where the extra vector has identical signed components at a triple and is zero at a mirror. On copies use the corresponding block operator norms. Require the jets \(0:3\) in \(x\) of \(B\) bounded by \((1.5,1,2,5)\), \(\ell\) by \(10^{-7}\) each, \(|B(-\infty)|\le1.25\) in outgoing coordinates. Through \(u=-T+1\) require derivatives \(0:3\) of \(B-B(-\infty),\ell\) bounded respectively by \(2r^\delta,10^{-7}r^\delta\).
* In the angle variation write the zeroth order term on \(\rho^m v\), divided by \(\sqrt\rho\), as \(Sv\) in this paragraph only. It is the projected shape operator paired with tangential velocity, with the consistent rotation sign. Require coefficient jets \(0:2\) bounded by \((.16,.30,.70)\) on whole arcs and the jets of \(S(r/\rho)^m\) bounded by \(r^\delta\) through \(u=-T+1\). The angle frame spin cancels by signed projection.

For a planar competitor use \(qr^m B(u)E_\theta v\) from each end of the angular interval and add them, with each incident block evaluated on its own edge. For the normal field add \(qr^m\ell(u) E_\theta v\) in the same manner to \(qr^m H\). At each side the opposite value is zero, so this gives the required trace. Only the planar competitor's norm will be used.

**[PROVED under the tests]** Core §3 gives \(H_*=2(10.556637)\) for the uncut \(r^m H\) and \(v_*=2(4.807)\) for \(v\) in \(H^{5/2}\). For the angular lift from one end with an extra \(\sqrt2\) for combining two ends, the cost is \(<4.657\) by the following continuum calculation. In core §3.2 use \(U=|z|^2,\ B_1=|z-1|^2,\ h=(1-\theta/\alpha)e^{-k\theta}\), \(k\ge0\). Bound
\[
 \frac2{(1+k^2)^{5/2}}\left[
 (1+U+UB_1(1+B_1))\|h\|^2+(1+2B_1+3B_1^2)\|h'\|^2+
 (1+3B_1)\|h''+zh\|^2+\|h'''+(3z-2)h'\|^2\right].
\]
In 512 boxes through 8 evaluate the exponential moments at the lower endpoint and the increasing numerator coefficients at the upper endpoint after resolving real and imaginary parts. The moments of \((1-\theta/\alpha)^j e^{-2k\theta}\) obey \(y_0=(1-e^{-2k\alpha})/(2k),\ y_j=(1-j y_{j-1}/\alpha)/(2k)\), using \(\alpha/(1+j)\) at zero. Above 8 replace the linear factor by one in the nonnegative sums and extend the exponential integral to infinity. Divide out the top power and bound \(1/k\le1/8\). This is the routine angle_lift. Put \(E_*=v_*\) times this cost.

Write \(r_0=e^{-T},\ a=r_0^\delta,\ O=10^6\sqrt T\,S\), now using \(S\) of §2.2. The normal, planar, interior (before transport) and direct angle budgets are
\[
 \begin{split}
 c_*&=100\cdot10^{-7}E_*a,\\
 F_L&=1.08(H_*+c_*)+O,\qquad P_L=1.08(1.25+200a)E_*+O,\\
 I_L&=25H_*a+20c_*+O,\\
 A_L&=2000r_0+40a v_*+10^{-7}1000 v_*a+O .
 \end{split}
\]

Here are details of the margins.

1. Multiplication by a radial matrix with all log derivatives up to three bounded by \(b\) has scaled Cartesian derivative bounds \(b(1,1,1+\sqrt2,1+3\sqrt2+4)\) by differentiating \(\log r\). The binomial product cost is below \(25b\). This covers the deep planar and common terms including angular pairings. For the main harmonic field the two defect rows on material moments have nonzero entries bounded by \((6,6,6)\) and \((6,12,12,6)\) times \(a\). Their Frobenius norm times 1.1 is below 25. The common field uses the whole Jacobi bound of §4.
2. For the edge split insert a log quintic falling from \(-T\) to \(-T+1\). The main flux divided by \(\sqrt\rho\) is \((1+r/L)^3 Y\) by the exact conormal jet. The first three entries of the jet of the excess factor are bounded by \(10r\) here. After the cutoff its multiplier cost is below \(1000 r_0\). For the shape term the bound is \(e^\delta M(1,3,11)a<40a\). For the common scalar, side angular differentiation of the lift costs at most \(1+2/\alpha\) from \(H^{5/2}\) to \(H^{3/2}\), counting the opposite derivative \(e^{-k\alpha}/\alpha\). The extra power factor and its first two derivatives have sum below 2 there. This gives the stated allowance.
3. On \([-T,0]\) apply §2.2 directly. The masks \(q\) and the log split have jets bounded by \((1,2,6,60)\). For example let \(C_j\) be the binomial convolution of this list, \((1.5,1,2,5)\), and \(((1+m)^j)_{0:3}\). Polar Cartesian derivative costs on one restored term in units of \(S\) are bounded by \(C_0,\sqrt2 C_1,2(C_2+C_1),\sqrt8(C_3+3C_2+2C_1)\), by differentiating log radius and angle (the third tensor components of either coordinate are bounded by \(2/r^3\)). The script multiplies the tuple norm by \(2\sqrt{2\alpha}\cdot5\cdot4\), covering two incoming sides, charts and the scalar Jacobi row. For the direct edge term use the integer \(H^2\) product bound with the same masks, \((1+r/L)^3\) and the shape and common coefficients. Even \(100(1+30+180+60)\sqrt{2T}S\) fits. The missing central input is controlled up to each midpoint since \(\log L<0\), without cutting the function at that midpoint. Thus \(O\) covers each outside cost. No Sobolev derivative of a characteristic function is used.


## 3. High-frequency analytic strip and end correction

### 3.1 Definition and conditional strip tests

Use the whole logit line and inward coordinate \(0<y<.81\). For \(k=|\xi|\ge N\), \(s=\mathrm{sgn}\,\xi\) in this formula, put \(\zeta=x+isy,\ h=(\log\rho)'=-\tanh(x/2)\). Use inverse Fourier synthesis in the projected frame with kernel
\[
 H_\xi(x,y)=e^{i\xi x-ky}\rho(\zeta)^m
                 \frac{k+ism h(\zeta)}{k^2+m^2}.
\]
Take the analytic branch positive on the real axis. The kernel is harmonic. Multiply by \(p((y-.53)/.28)\). Use the constant signed embedding of the projected components plus \(\ell(x)\) on the normal field, and \(B(x)\) on the planar competitor. The signed common derivative disappears. The normalized projected conormal symbol at \(y=0\) is
\[
 \frac{k^2+m^2 h^2+m h'}{k^2+m^2}
       =1-\frac{3\,\mathrm{sech}^2(x/2)}{k^2+m^2}.
\]
Using the complex continuation of the density avoids a first-order interior commutator.

The trace alone still lacks a noncompact reflection term at each end. In outgoing \(u\) coordinates on both high bands, add the trace
\[
 \rho^m q\left[
 \frac{\sin(\alpha z)}{z(\cos(\alpha z)-c)}
     -\frac{1}{|k|-i\,\mathrm{sgn}(k)m}\right]\widehat Y_c
\]
where \(k\) is now signed and the multipliers act before \(q\). Recover velocity as for all other projected traces. Use the P4-C §2 clamped lift on the resulting planar and actual scalar normal traces separately. Its matched scalar conormal derivative is zero. In particular the trace recipe itself uses no interior solve.

**[CONDITIONAL geometry]** Require disjoint regular full-edge strips in each face with orthogonal coordinate derivatives of length \(\rho\) on the boundary, inward \(y\) direction, parity and consistent arclength. Put \(g\) for the surface metric in these coordinates and \(\omega^2=2/\mathrm{tr}(g^{-1})\). Form
\[
 \omega^2(\Delta_g+|\mathrm{II}|^2)=\Delta+E:D^2+b\cdot D+V.
\]
For the main case require the pointwise contraction bounds, with \(j=3\),
\[
 |E|\le.06y^j,\quad |DE|\le.20 y^{j-1},\quad
 |b|\le.12y^{j-1},\quad |Db|\le.50y^{j-2},\qquad
 |V|\le.01,\quad |DV|\le.1 .
\]
The second-order variant takes \(j=2\). The doubled test doubles only the first four coefficients. These assumptions are substantial. Boundary matching alone gives one power of depth. One candidate construction starts with \(F(x,0)=Y(s(x))\) in the plane. Set \(F_y=J_g(F)F_x\) at zero with the inward metric quarter turn in the graph plane. Differentiate that prescription to assign the next transverse jets through order \(j\) and continue them into the strip. This prescribes vanishing of the lower conformality jets. **[OPEN]** A sufficiently regular continuation with these bounds, widths and injectivity on the actual center has not been exhibited. A raw Taylor polynomial may lose tangential differentiability. No existence assertion about these charts is used as evidence for a guard.

Require also the following pointwise chain-rule comparisons. For a strip profile \(w\) let \(H_i=\|\rho^{-m}D^i w\|_{L^2(dx\,dy)}\). The four physical \(X\) rows must cost at most
\[
 3H_0,\quad 2H_1,\quad 1.8H_2+4H_1,\quad
 1.8H_3+10H_2+25H_1.
\]
For a residual \(f/\omega^2\) require the physical two-row forcing cost at most \(1.65(\|\rho^{-m}Df\|+3\|\rho^{-m}f\|)\). In both tests take the norm of each finite block separately, with the square root of the planar Jacobian and the \(d\)-powers, before integration. For example for a planar chart \(F\) with \(J=|\det DF|\) the differentiated forcing block costs \(\sqrt{dJ}\rho^m\|DF^{-1}\|/\omega^2\). The undifferentiated block combines the value coefficient and the derivative of \(\omega^{-2}\). These are geometry tests independent of the trial data.

### 3.2 Uniform bounds, including \(k\to\infty\)

Let \(w=.81,\ a=.53,\ b_0=.28,\ c=\sec(w/2)\). On the strip \(|\rho(\zeta)/\rho(x)|\le c^2\) and \(|h(\zeta)|\le1\), since \(w<\pi/2\). Bound the \(h\)-jets by \(h_*=(1,c^2/2,c^2/2,c^2/2+c^4/4)\). Write \(*\) for binomial convolution. Set \(A_0=c^3,\ A_{i+1}=m(h_* * A)_i,\ B_i=A_i+m(h_* * A)_i/N\).

For \(F(i,p,l)\) bound the norm of \(y^p D^i H\) times the \(l\)th depth-cutoff derivative, divided by \(\rho^m\), on unit \(H^{3/2}\) data. Before any cutoff loss it costs
\[
 \frac{C_i}{\sqrt2} N^{i-3}
 \left(\sum_{j=0}^i {i\choose j} B_j N^{-j}\right)
 \frac{\sqrt{(2p)!}}{(2N)^p},
 \qquad C_0=\sqrt2,\quad C_i=2^{i/2}\ (i>0).
\]
Here \(i\) denotes derivative order. Factor out the analytic amplitude coefficients before Plancherel separately for each sign. For positive derivative order the complex tensors \((1,\pm i)^{\otimes i}\), with \(i\) in the pair denoting the imaginary unit, are orthogonal in the Hermitian tensor product. At order zero use Cauchy. The output powers are nonincreasing in \(k\), including the top order, by integrating the depth square exactly.

For \(l>0\) replace the last fraction by
\[
 w^p e^{-Na} b_0^{-l}
 \left[\sum_{r,s} p_r p_s (r+s)!/(2Nb_0)^{r+s}\right]^{1/2},
\]
where \(p_r\) are polynomial coefficients of the \(l\)th quintic derivative. This extends the **squared** polynomial integral after the lower edge of the ramp to infinity. The remaining powers of \(k\) are decreasing since \(i\le2\). Denote the cut bounds by \(B(i,p)=\sum_l {i\choose l} F(i-l,p,l)\), \(H_i=B(i,0)\). This moment calculation avoids taking a supremum of a third mask derivative independently of depth.

The value and derivative rows for the flat cutoff defect are
\[
 2F(1,0,1)+F(0,0,2),\qquad
 2F(2,0,1)+3F(1,0,2)+F(0,0,3).
\]
The curved rows are
\[
 .06 B(2,j)+.12 B(1,j-1)+.01H_0,\quad
 .06 B(3,j)+.32 B(2,j-1)+.50 B(1,j-2)+.01H_1+.1H_0.
\]
The common scalar adds at most \(10^{-7}(2H_2+H_1+H_0,\ 3H_3+10H_2+12H_1+5H_0)\) by the product rule on the full operator, using its stated coefficients (also sufficient for the doubled cubic test). Multiply by the forcing chain rule and \(\sqrt2\) for copies. To get the normal and planar material rows use the chain rule on \(\sqrt2(t*H)_i\), with \(t=(1+\epsilon,\epsilon,\epsilon,\epsilon)\) and \((1.5,1,2,5)\) respectively, \(\epsilon=10^{-7}\).

The high end correction from \(H^{3/2}\) to \(H^{5/2}\) costs at most \(2e(1+e)/(1-e)^2\), \(e=e^{-\alpha N}\), by writing the sine quotient in decaying exponentials and using \(|1-2c w+w^2|\ge(1-|w|)^2\) for \(|c|\le1\). The factor \(\langle k\rangle/|z|\le1\). Count 2 for ends and \(\sqrt2\) for copies. The cutoff costs at most 25 by interpolation of the degree-two and degree-three product bounds on a log width \(\log3\). Recovery of the planar or actual normal trace costs at most 10 in the same test. Call the resulting bound \(b_f\). Charge \(634 b_f\) on each material realization and \(20\cdot634 b_f\) on the interior row by §4. The scalar lift has zero conormal derivative and the shape term is well within \(100\cdot634b_f\). The main high angle bound is
\[
 \frac{M(3,3,4.5)}{N^2}
 +\frac{M(.16,.30,.70)}{N}\sqrt2\left(1+\frac{m M(1,.5,.5)}N\right).
\]
The first term uses the exact boundary identity. The second uses the actual shape row, and the projected value multiplier with one derivative spared.

For \(N=16\) the four \(H_i\) are below \((.000344,.006037,.150285,3.753682)\). The two main forcing costs are .001070 from the cutoff and .001643 from the metric and potential. The common term costs below .00000322 and \(b_f<7.49\,10^{-11}\). The loss \(42.2 I_0\) is small here because most of the input that would produce large transition errors is in the reserved finite space.

### 3.3 Compactness check

**[PROVED under the stated hypotheses]** The trace differs compactly from a matched P2-B regularizer with the same asymptotic charts. Indeed on each end the low symbol and the high symbol with the reflection correction give the *entire* limiting Mellin inverse. On a bounded interval the high principal term is \(1/|k|\). To see the compact comparison with P4-A, commute its input masks through the full smooth cap inverses and the full middle symbol. The commutators gain one additional derivative on bounded intervals, by the Fourier difference of order \(-1\) symbols times rapidly decreasing transforms of mask derivatives. Their distant pieces tend to zero by repeated integration by parts in frequency off the diagonal. Thus they are compact from \(H^{3/2}\) to \(H^{5/2}\). After moving the masks, subtract the common full symbols. On either end the remaining high coefficients are proportional to \(h\mp1\) times order \(-2\) symbols, and the low discrepancy has a factor \((r/\rho)^m-1\). Their coefficient jets decay. The middle differences gain at least one derivative. Bounded-band terms with decaying output multipliers are compact by local Rellich and small tails. This reasoning never commutes a sharp frequency projection through a step between different asymptotic constants. Subtracting the finite input part preserves compactness. Hence \(E_s=0\) for the Schur defect. The separated trial interior defect need not be compact in this particular bulk realization.


## 4. Actual material pricing

Let \(p_h=\nabla h,\ W^2=1+|p_h|^2,\ N_\Sigma\) the unit normal and \(f=N_\Sigma\cdot V\) in the physical graph orientation. For the **fixed minimum planar lift** \(\psi\) of the recovered motion, the physical vertical component is
\[
 z_{\rm vert}=W f+p_h\cdot\psi .
\]
Only \(\|\psi\|_X\) is bounded by the planar competitors. Replacing \(\psi\) in the equation by a competitor would in general change the transport. In particular the Schur cancellation under changes of lift holds for zero-trace **vertical** changes. With the chosen minimum lift the trial is admissible in P4-B. The linearized interior is the normal Jacobi expression up to orientation plus transport of the actual center curvature by the tangential velocity. The angle is its conormal derivative plus the shape row used above. The volume is \(12\int W f\) on F1.

**[CONDITIONAL additional bulk guards]** In addition to P4-B require
\[
 d^{2.36}|D^4h|\le.25,\quad d^2|DH_c|,\ d^3|D^2 H_c|\le10^{-7}
\]
in fixed planar coordinates, where \(H_c=\mathrm{div}(\nabla h/W)\) is the full trace of curvature. Assume sufficient scaled piecewise regularity with the interface matching of the core. Put \(a=.23(.14)^\delta,\ b=.11(.14)^\delta,\ c=.25(.14)^\delta,\ p=.175\). The scaled multiplier lists for \(p_h,W\) are
\[
 (p,a,b,c),\qquad (\sqrt{1+p^2},pa,pb+a^2,pc+3ab+3pa^3).
\]
For either list \(t\), apply the lower triangular matrix \(L_{ij}={i\choose j}t_{i-j}\) to the four material rows. For each positive vector \(u\), \(\max_i(L^tLu)_i/u_i\) bounds the squared norm. The script uses twenty such tests and obtains costs below .361768 and 1.049580. Thus for the normal and planar bounds \(F,P_b\), with unrounded multiplier costs \(w_*,p_*\), the material price is
\[
 A_{\rm mat}=\sqrt{P_b^2+(w_*F+p_*P_b)^2}.
\]
The extension of \(f\) need not minimize any norm. The formulas concern the clamped subspace only, where multiplication by the normal and the first-jet subtraction pose no competing affine terms.

For clarity the scalar Jacobi row is bounded on any such \(X\) by 4. In the plane the principal matrix is \(g^{-1}=I-p_hp_h^t/W^2\), with derivative cost \(2pa\) after scaling (differentiate the inverse). The drift is \(-\mathrm{tr}(g^{-1}D^2 h)p_h/W^2\), bounded by \(\sqrt2pa\). Its derivative costs \(\sqrt2(a^2+pb+4p^2a^2)\). The potential costs \(a^2\), its derivative \(2ab+6pa^3\). The two-row Frobenius calculation is in arithmetic. For transport the planar coordinate velocity is \((DX)^+V\), with operator norm at most one, scaled derivative at most \(2a\) by differentiating the left inverse. The two product rows therefore add at most \(3\cdot10^{-7} A_{\rm mat}\). This bound retains the center error after projecting the planar velocity to the minimum extension. For volume apply Cauchy with area .45, \(W\le1.02\), and factor \(\sup d^{5/2}\) times the normal value row, taking \(d\le2e^{-T}\) on the deep caps.

**[MEASURED, no interval enclosure]** Direct probes on exact_smooth_center.py use 117 parameters on each nonlinear branch. Planar curvature uses nine-point MP differences with step \(.003\min(t,1-t)\). For \(v,a,j,l\) the first four derivatives, \(w=|v|\), the second arclength derivative up to orientation is
\[
 \frac{v\times l+a\times j}{w^5}
 -\frac{7(v\times j)(v\cdot a)+3(v\times a)(|a|^2+v\cdot j)}{w^7}
 +18\frac{(v\times a)(v\cdot a)^2}{w^9}.
\]
Fourth height derivatives differentiate the directly welded K3 array on 468 inward fan points per face with centered steps \(.001d,.0005d\). For \(DH_c\) differentiate the graph divergence, contracting the third tensor with \(g^{-1}/W\) and adding \(D^2 h\,\mathrm{div}(g^{-1}/W)\). In particular \(\partial_u h_{vv}=h_{uvv}\). Using this identity directly avoids a mixed derivative typo in the older prototype's separate diagnostic. Neither the PDE nor any previous file was changed.

| observed maximum over both steps, rounded up | F1 | F2 |
|---|---:|---:|
| \(d^{2.36}|D^4 h|\) | .150551 | .209151 |
| \(d^{2.36}|\kappa''|\) | .052293 | .035272 |
| \(d^{1.36}|DH_c|\) | \(2.05\,10^{-12}\) | \(6.15\,10^{-12}\) |
| \(d^{2.36}|D^2 H_c|\) | \(3.26\,10^{-10}\) | \(1.78\,10^{-9}\) |

The fourth jet does not appear numerically large on these samples. This test misses possible thin transitions. The material conversion itself uses \(D^4h\) in \(D^3(p_h\psi)\). A fractional gain on the edge cannot simply delete this factor, nor does a third-derivative supremum control a fractional modulus of the third derivative. A localized \(\epsilon k^{-3}\sin(ku)\) on a regular chart preserves strict order-three margins while such moduli diverge. The present construction avoids a global differentiated Dirichlet inverse. It does not prove an order-three-only theorem.

## 5. Finite rank, second pass and tails

For the two bands use \(i_l,i_h\) for interior costs including transport, \(a_l,a_h\) for direct angle and volume combined, and
\[
 \beta_j=a_j+42.2i_j,\qquad b_j=A_{{\rm mat},j}+26i_j,\qquad
 \beta=\sqrt{\beta_l^2+\beta_h^2}.
\]
Hilbert addition is on the **inputs**, with the triangle inequality on overlapping outputs. Use the P4-C identity \(I-TQ_0=-r_A+CD^{-1}r_I\). Let \(P=UU^*\) from §2.1. Define \(F=K_0(I-P)\). Then
\[
 K_0=P+F,\quad FP=0,\quad \|F\|\le\beta,\quad
 \|K_0\|\le\sqrt{1+\beta^2},\quad \|r_A\|\le\sqrt{1+a_l^2+a_h^2}.
\]
In particular \(V=U^*\) suffices directly. There is no need to sample \(U^*K_0\). Since \(K_0\) is identity on \(\operatorname{ran}P\), no operator of smaller rank can approximate **this** \(K_0\) within any error below one when \(\beta<1\). This is a feature of the chosen suppression of finite inputs. It is not a minimum for all regularizers.

| collar order | \(N,T,n,\tau\) | rank | one pass \(\beta\) | uncorrected homogeneous cost |
|---|---|---:|---:|---:|
| 3 | 16,21,142,1.12 | 1994 | .239607 | 80.693 |
| 3 | 16,20,137,1.1048 | 1924 | .246874 | 80.723 |
| 3 | 15,21,140,1.12 | 1966 | .312097 | 81.099 |
| 3 | 14,19,118,1.1443 | 1658 | .496532 | 81.761 |
| 3 | 20,22,181,1.1 | 2540 | .127060 | 79.623 |
| 2 | 29,22,243,.98 | 3408 | .228589 | 78.641 |
| 2 | 21,22,194,1.1 | 2722 | .435685 | 79.508 |
| 3, doubled first four coefficients | 18,22,165,1.12 | 2316 | .201387 | 80.067 |

For the first row \(S<4.494\,10^{-11},O<.000206\). The individual \((i_j,a_j,\beta_j)\) are bounded by \((.000998,.000768,.042843)\) and \((.002726,.120747,.235745)\). The order-two test increases the rank materially, without reaching \(10^4\). The example \(N=20\) gives a uniform **post-projection** tail below .128 at *every* radius. In the main case the same uniform statement holds with .239607.

For another pass use \(Q_2=Q_0(I+F)\). Then \(I-TQ_2=P(I+F)+F^2\). This gives .057412 on the main row and .246544 at rank 1658. It involves \(CD^{-1}\), and does not give a tenfold improvement of either separated residual. A zero-boundary change alone leaves the Schur error invariant. One may sum the series,
\[
 Q_\infty=Q_0(I-F)^{-1},\qquad K_\infty=P(I-F)^{-1}.
\]
This is a genuine finite-rank defect. In the splitting \(P\oplus P^\perp\), write \(F\) as the column \((B,D)^t\) on the second block. Then \(K_\infty=[I,B(I-D)^{-1}]\). Since \(\|Bx\|^2+\|Dx\|^2\le\beta^2\|x\|^2\), maximizing \((\beta^2-s^2)/(1-s)^2\) gives \(\|K_\infty\|\le(1-\beta^2)^{-1/2}\). Its edge range is bandlimited, so \(M_1\le N(1-\beta^2)^{-1/2}\). With the exact homogeneous bulk realization \(r_I=0,\ r_A=-K_\infty\). The material bound for the summed realization is the positive root \(A\) of
\[
 \|(\beta_l+b_l/A,\beta_h+b_h/A)\|_2=1.
\]
Indeed for \(x\in P^\perp\) the two band magnitudes contract against this vector and \(\|(I-D)x\|\ge\|x\|-\|Dx\|\). The main bound is 94.074. The 1658-row variant gives 142.650 already at this stage. Thus a cheaper capture can make the material test much harder.

### 5.1 What happens to a spatial tail

For either defect \(K_0,K_\infty\) its restriction to the \(14n\) edge coordinates of \(P\) is identity. Even after subtracting any ten outputs, a subspace of dimension at least \(14n-10\) remains unchanged. Restriction of a bandlimited isometric output to four central intervals has squared Hilbert–Schmidt cost at most \(8DN/\pi\) by the diagonal of the frequency projector, where \(D=\log((.592-R)/R)\). Hence
\[
 B_R\ \ge\ \left(1-\frac{8DN}{\pi(14n-10)}\right)_+^{1/2}.
\]
For the main test this exceeds .93195 at .001 and .95723 at .01. A necessary radius for .15 is below \(1.455\,10^{-21}\). These facts concern the new operator. Hard frequency endpoints can give algebraic log tails. No finite list of conic powers repairs such tails. This is why the rank proof projects the finite space globally.

For a fully explicit **upper** tail with no unknown moment conditioning one can optionally change the finite space as follows. In isometric coordinates project each Riesz representer onto the Dirichlet sine span of frequencies at most \(N+1\) on \([-D_*,D_*]\), zero extended, with \(D_*=10^{80}\). Preserve scalar coordinates and parity. Use this projector on the representers only. Call the resulting finite span \(P'\), of dimension at most \(14n+6\). Redefine the trial to ignore \(P'\) in place of \(P\). This is a conservative mathematical variant with an impractical spatial interval. The ordinary version only needs the original Fourier moments.

To check the optional variant, denote the large sine projection by \(J\). For \(y\perp P'\), \(Jy\) annihilates the original moments. Apply §2.2 to \(Jy\) and bound each remaining **actual local evaluation kernel** \(f\) of §2.2 by \(\|(I-J)f\|_2\). Its Fourier amplitude on each of \([-N,0],[0,N]\) has supremum plus total variation below \(10^{14}\) for the displayed cases. For example write it using the same attenuated numerator and \(D_c\). On \(N\le29,T\le24\), the numerator is a sum with absolute coefficients at most 4 times \((m+N+3)^3\), differentiation costs at most another factor \(T+3\alpha+8\), and the reciprocal denominator costs 20. Its derivative costs at most \(20^2(2+4\alpha(m+N))\) by differentiation of attenuated exponentials. The Sobolev factor and translations use \(|\log L|<1\). The positive and negative halves are treated separately. The bound covers copies by direct-sum Cauchy.

Outside the interval integrate by parts once in frequency to get \(O(10^{15}/|x|)\), with constant at most one. Inside it, the coefficient against a normalized sine of frequency \(\nu>N+1\) is a sum of endpoint oscillatory integrals with factor \(\nu/[\sqrt{D_*}(\nu^2-k^2)]\), by integrating the exponential against the sine. Integrating once in \(k\) gives a bound \(10^{16}D_*^{-3/2}/(\nu-N)\) since the rational factor without the square root is monotone on each half and bounded by \(1/(\nu-N)\). Summing the squares at spacing \(\pi/(2D_*)\), including the exterior, gives \(\|(I-J)f\|_2\le10^{18}/\sqrt{D_*}\). Even multiplying by \(10^6\sqrt T\) and 1000 for all subsequent rows fits the \(10^{-8}\) rounding reserve charged to each band. Thus the same upper comparisons survive. The summed variant has \(M_1\le(N+1)/\sqrt{1-\beta^2}<17.511\) in the main case and **\(B_R=0\)** when \(R\le .415/(1+\exp D_*)\), with the norm bound elsewhere. The projected error of the summed operator vanishes at every radius in both versions. This optional estimate illustrates how little a raw spatial radius means for a finite nonlocal range.


## 6. Preimages, the Newton ceiling and the remaining decision

**[PROVED identity]** For any total material trial \(Z\), including pressure and the minimum planar lift, with the correct skeleton restriction, the homogeneous response is \(Z-D^{-1}D_{\rm mat}Z\) in the vertical embedding. This is exactly the P4-C formula with the harmonic collar and cap trial substituted. The bulk lift cost is \(\|Z\|_{\rm mat}\), with no factor from the generic P4-C extension except on the tiny reflection correction. In particular for \(Q_0\) the exact homogeneous price is at most \(\sqrt{b_l^2+b_h^2}\). The harmonic trial is not itself the exact homogeneous solution.

For an isometry \(U\) onto the finite input space let \(Z\) now collect its preimage columns, \(F_Z=D_{\rm mat} Z,\ G_Z=\mathcal L_A Z-U\). Define
\[
 z_*=\|Z-D^{-1}F_Z\|,\qquad h_*=\|G_Z-CD^{-1}F_Z\|.
\]
One can use the sufficient bounds \(\|Z\|+26\|F_Z\|\) and \(\|G_Z\|+42.2\|F_Z\|\) from the square roots of the maximum eigenvalues of their respective full continuum Grams. For the trial \(Q_0+[\mathrm{trace}(Z)]U^*\), with pressure included, the column blocks have **orthogonal inputs**. Hence
\[
 a_*\le\sqrt{b_l^2+b_h^2+z_*^2},\qquad
 q_*\le\sqrt{\beta^2+h_*^2},\qquad
 M_{\mathcal L}\le\sqrt{(26+42.2t)^2+t^2},\quad t=a_* /(1-q_*).
\]
The last inequality uses index zero and \(q_*<1\). It does not require orthogonal output fields. The direct finite block for this trial is \(U^*\). A second pass would require its changed right factor, so the same finite-column price cannot be used silently for that version.

**[CONDITIONAL sizing]** At rank 1994 it suffices to prove \(z_*\le67.18\) for the 105 test. At \(z_*=60,\ h_*=.15\), the figures are \(a_*<100.556,\ q_*<.282686,\ M_{\mathcal L}<5943.37\). At 1924 the corresponding bounds are \(100.579,.288872,5996.24\). These leave room compared with 7418 under the residual and Lipschitz assumptions of P4-B. No such preimage bounds were inputs to the continuum rank proof. The 29.42 measurement on a different finite section cannot supply them. For example a single homogeneous error column with no lower residual would need an interior bound at most \(.15/42.2\) to pass this particular sufficient estimate. The full test needs a spectral bound on **all** columns together.

**[OPEN]** A certification would have to enclose the welded charts, including the extra strip tests, and validate the preimages in this specific span with stable orthogonalization. The precise rank comparison is an analytic dimension result. The high degree and the two phases can make a naive monomial Gram unusable at 169 bits. The P4-B residual, branching and volume checks still require continuum enclosures. Neither the arithmetic nor the fourth-order probes establish that Goal A is ready for a closing interval run.

