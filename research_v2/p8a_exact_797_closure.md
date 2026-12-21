# P8-A · Preimages on the P7-A 797-dimensional space

[Program](proto_p8a_exact_797_solver.py) · [Run data](p8a_797_results.json) · [P7-A](p7a_decoupled_slepian_theorem.md) · [P7-B](p7b_full_span_preimage_closure.md)

## Decision

**[MEASURED]** All **797 columns** pass the independent finite-grid tests. With 468 middle and 329 deep columns, the full cross-Grams give **z = 35.25082260** and **h = 0.007207810**. The fine/fit interior ratio is **1.0470777** and the deep material ratio is **1.000000005**. The strong annulus norm is 6.9733e-09. **[CONDITIONAL]** P7-A substitution gives **M = 4437.412** against 7,418.

**[OPEN]** The taper suppresses some unit inputs almost entirely. The deep tail can be made small by moving those directions to the direct fit, but that move leaves their untapered lower residual untested. The second split and half-line calculation below show the scale of the issue.

| [MEASURED] grid | map | columns | material | strong F | lower G | z | h | [CONDITIONAL] M |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Fit | mid | 468 | 35.2458175 | 0.00011886543 | 0.00195420905 | 35.248908 | 0.00697033019 | — |
| Fit | deep | 329 | 4.01161175 | 3.27752993e-05 | 0.00110737807 | 4.0124639 | 0.0024904957 | — |
| Fit | combined | 797 | 35.2459278 | 0.000118895568 | 0.00195420906 | 35.2490191 | 0.00697160203 | 4437.3063 |
| Fine | mid | 468 | 35.2474755 | 0.000124480611 | 0.00195420916 | 35.250712 | 0.00720729097 | — |
| Fine | deep | 329 | 4.01161177 | 3.27727156e-05 | 0.00110737808 | 4.01246386 | 0.00249038668 | — |
| Fine | combined | 797 | 35.2475858 | 0.000124492899 | 0.00195420918 | 35.2508226 | 0.00720780951 | 4437.4125 |
| Extended | mid | 468 | 35.2765609 | 0.000132821247 | 0.00195420916 | 35.2800143 | 0.00755926577 | — |
| Extended | deep | 329 | 4.0116195 | 3.27727156e-05 | 0.00110737808 | 4.01247159 | 0.00249038668 | — |
| Extended | combined | 797 | 35.2766716 | 0.000132822169 | 0.00195420918 | 35.2801249 | 0.0075593047 | 4438.0573 |

**[MEASURED]** The independent middle and deep F ratios are 1.0472398 and 0.9999212. On the fine rule the off-diagonal Gram blocks for material, strong and lower have norms 10.63988, 3.820928e-10 and 7.242936e-09. The final split has Gram defect 7.912e-15 and projector difference 4.4467e-15. The full run used 226.21 seconds after imports and 1.572 GB peak RSS on macOS.

## Which projector was solved?

**[PROVED]** Define the target projector by P7-A §§1, 4, including its tie convention. On one real fiber use \(\phi_j=L_k^{-3/2}q_j/|D|\) with the exact Stieltjes polynomials of degrees 0 through 197. Take the leading **113** eigenvectors of \(C=G_{18}+10^7G_6+10^{-5}(A_{18}+10^7A_6)\) in this basis. Repeat identically on \(12,\Re24,\Re48_1,\Re48_2,\Im24,\Im48_1,\Im48_2\), then append the D, A, U endpoint axes and volume. For any orthogonal \(113\times113\) change of coordinates \(W\), partitioning the columns of \(UW\) gives a direct sum with exactly the same projector \(UWW^tU^t=UU^t\). This identity holds fiberwise and leaves the six middle scalars fixed. The P7-A §7 analytic split prices are not used here.

**[MEASURED]** The solver approximates the specified continuous projector. Its Gram and projector comparisons test numerical consistency, without proving equality to the exact projector. The program reads all 198 diagonal and normalization integers and their scale \(2^{180}\) from [the P7-A certificate](p7a_slepian_budget.json). In \(x=k/7-1\), \(q_0=1/b_0\) uses slot zero as the constant normalizer. For \(j\ge1\) form \(((x-a_{j-1})q_{j-1}-b_{j-1}q_{j-2})/b_j\), omitting the second term at \(j=1\). P7-A encloses the Gram of its rounded synthesis. The quadrature and eigensolver here have no interval enclosure.

**[PROVED]** For \(h=k+k'\), \(\delta=k-k'\), the rectangle integral in \(G_X\) multiplies the conjugate channel products by
\[
\frac{e^{ph}-e^{-(3\alpha+p)h}}{h\pi p^2}
\int_{-X+.5-p}^{.88+p}e^{iy\delta}\,dy,\qquad p=.1.
\]
Use degrees 0–2 for the identity and 0–3 for each \(\Gamma_c\). For the actual jets, replace the phase integral by the unpadded average. In the angular average the sine-sine and cosine-cosine factors including both \(t\)'s are
\[
\frac12\left(\frac{1-e^{-2\alpha h}}{2\alpha h}
\mp e^{-\alpha h}\operatorname{sinc}(\alpha(3+i\delta))\right),
\qquad \operatorname{sinc}(x)=\sin(x)/x .
\]
At angular order \(j\) multiply by \((z\bar z')^j\sum_{i=0}^{3-j}(kk')^i\). For the lift with \(x=\theta/\alpha\), use the factors \(t\sin(\alpha z)[k^j(1-x)+jk^{j-1}/\alpha]\) and their conjugate partners with the same sum of radial powers. The integral uses moments of degrees 0, 1, 2 against \(e^{-\alpha hx}\) on \([0,1]\). This accounts for all 63 jets. Take the real part after multiplying by the phase. The two-sided quadrature contraction is \(B^tKB\), \(B_{\ell j}=w_\ell\phi_j(k_\ell)\) with ordinary \(dk\) Gauss weights.

**[MEASURED]** Computing this Gram directly in binary64 would lose the cutoff. The implementation refines Legendre roots, contracts fixed-point kernels and performs diagonally pivoted square-root elimination at scale \(2^{180}\). A one-sided Jacobi SVD of the graded factor gives the eigenvectors, oriented by the first coefficient. The 312 and 360 point rules give a projector difference \(5.11\,10^{-16}\) in spectral norm. The largest eigenvalue is \(3.30865721\,10^{11}\).

| [MEASURED] descending index | 111 | 112 | 113 | 114 |
|---|---:|---:|---:|---:|
| Eigenvalue | 6.08207520e−13 | 1.23241943e−13 | 2.46263008e−14 | 4.82933756e−15 |

**[PROVED]** The threshold \(3\,10^{-14}\) in P7-A §5 is a trial shift for an upper comparison on the discarded spectrum. It does not require 113 eigenvalues of the actual compressed matrix above the shift. **[MEASURED]** There are 112 above it. Truncating by this threshold would drop seven prescribed columns. We retain index 113 on every fiber. A separate direct quadrature of the defining energies on eigenvectors 1, 51, 100 and 113 used 384 frequency nodes, 100 phase nodes, 42 decay nodes and 32 angular nodes. Relative discrepancies were 2.7e−15, 4.7e−14, 2.4e−10 and 4.6e−6 respectively. The last illustrates the difficulty of evaluating the small energy in binary64.

**[MEASURED]** On the 384-node \(dk\)-isometric synthesis the Stieltjes Gram defect is \(1.81\,10^{-15}\). Restriction to 5.5 as in P7-B selects 37 middle directions per fiber. Its cone response test at \(5\,10^{-8}\) moves another 13, with adjacent singular values \(6.399\,10^{-8}\) and \(2.321\,10^{-8}\). The resulting 50 middle and 63 deep directions per fiber give **356 + 441 = 797** including the six scalars. The repeated full Gram defect is \(7.96\,10^{-15}\) and the split projector differs by \(4.30\,10^{-15}\) or less. By block diagonality the maximum one-fiber defect equals the full one. A further within-deep rotation, specified below by its half-line energy, moves 16 directions per fiber into the middle. The final split has 66 middle and 47 deep directions per fiber. The JSON records cosine and sine energies for the middle and annular restrictions of the final deep subspace.

## Radial diagnosis and audit

**[MEASURED]** Re-fitting P7-B on its original 699 columns localized the D spike to the panel \(-10<\log(2r_{\rm ref})<-8\). On the lower half the strong norm went from \(5.21119\,10^{-6}\) to \(5.32013\,10^{-4}\), with worst fine-grid index 77, in real e24. On the upper half it went from \(4.02539\,10^{-6}\) to \(1.11216\,10^{-4}\). Its lower-half squared norm is over 95% of the squared norm of the entire fine D block. These are operator norms of restricted rows. The worst column is a localization diagnostic. The old eight-point Gauss rule integrated in radius, with maximum log spacing of .422 on this panel and 1.139 on the panel from −19 to −15. A band-edge oscillation at 14 has period .449 and its square can have period .224. The Gaussian packets have width .23. This explains why the old radial rule could fit an e24 response and miss its size between samples.

**[MEASURED]** With \(s=\log(2r_{\rm ref})\), integrate using \(r^2\,ds\,d\theta\) and the usual reflection factor. On \([-25,-12]\) use five equal panels of orders 21/24 and 16/19 angular nodes per half-sector. On \([-12,-8]\) use two panels of orders 18/22 and 18/22 angular nodes. The outer region keeps P5-A's original two rules. This gives 24,780 and 39,125 points per half face. Only cached center jets are interpolated on the replacement panels, by cubic splines in log radius and angle after scaling order \(j\) by \(e^{(j-\nu)_+s}\) with \(\nu=\pi/\alpha\). Use each rule's own cache, clamping at the innermost sampled radius before undoing the scaling. Recompute the chart, weld correction, all trial jets and operators. The global polynomial degree is 46 instead of 52. Edge FFTs on \([-24,24)\) use 1,536 points and 3,072 shifted by half a fine step, with the P7-B taper over 15–20.

**[MEASURED]** On D the full formerly underresolved \([-10,-8]\) panel now gives 1.46045e-05 and 1.96567e-05. The JSON lists sector norms in face-major order, with radial breaks at −20, −16, −12, −10, −8, −1. A preliminary log rule using ten angular points per deep half-sector and degree 52 gave deep material ratio 0.99999997 but combined F ratio 2.483. The final refinement changes both resolution and degree, so the separate effect of each change is unmeasured. Some local ratios remain larger than the global one. For example, face 0 vertex 2 above −1 rises from 3.24e−5 to 9.87e−5.

**[MEASURED]** Moving the 16 additional directions per fiber changes only the trial assignment. To check both assignments at once, the code builds 468 middle and 441 deep responses including both realizations of the 112 moved directions. Each Gram report selects exactly one per input. The nested `annulus_only` measurements use all 441 original deep columns and the first 50 middle modes per fiber plus scalars. On the independent rule this original split gives z = 35.25068473, h = 0.007026078 and M = 4437.3532 conditionally. Its fine/fit F and deep material ratios are 1.1229265 and 0.999999999.

**[MEASURED]** The middle fit uses the P7-B trace packets, 75 radial modes and 20 angular bubbles before parity. We keep the weight 42.2 and material penalty \(10^{-6}\). Smaller penalties at this weight lost positive definiteness. For each deep sector the fitted vertical correction is the P7-B zero-trace local solve. All coefficients, including the planar minimizers, endpoint frames and cap corrections, are held fixed on the independent grid. We sum the material and strong Grams across sectors and form the lower Gram from all four edge functions and six scalars. Each includes both cross blocks. The prices are \(z=\|Z\|+26\|F\|\), \(h=\|G\|+42.2\|F\|\) using separate largest singular values.

## The continuous seed and finite windows

**[PROVED]** Define the seed by the continuous inverse integral. For the P7-A real input \(g=\sum v_j\phi_j\), each incident arm contributes a linear combination of
\[
 e^{3u/2}\Re\int_0^{14}e^{iku}
 \frac{e^{-ik\log L}L_k^{-3/2}\sin((\alpha-d)z)}
 {\sqrt{\pi}\,z(\cos(\alpha z)-c)}\,g(k)\,dk .
\]
Use the P6-B link projections, right-end conjugations and the imaginary-fiber factors inside the real part, followed by the chart recovery and cutoff. All denominators are nonzero on this compact band. For each restored polar jet through order three write \(a(k,d)\) for the resulting row of amplitudes including its derivative factors. It and its first frequency derivative are continuous, uniformly in the angle. Integration by parts gives, for all unit combinations,
\[
 \left\|\int_0^{14}e^{iku}a(k,d)\,dk\right\|
 \le \frac{\|a(0,d)\|+\|a(14,d)\|+\int_0^{14}\|\partial_k a(k,d)\|\,dk}{|u|}.
\]
The end terms generally survive the sharp band cut. If \(C_j\) bounds the numerator of each normalized jet uniformly in angle, its squared tail on \(u<-R\) is at most \(\alpha C_j^2/R\). Thus the cone has finite \(K^3_{3/2}\) norm on the cylinder. The Gaussian zero-trace corrections decay faster there. A fixed finite exponential sum continued to infinite depth would generally have positive mean square.

**[CONDITIONAL]** This integrability transfers through the physical chart under the uniform scaled jet bounds of P7-A. The program matches the recovery to a constant over \([-22,-21]\) with a degree-seven step flat through order three and likewise flattens the far end of the radial warp. The exact integral defines the trial at every depth. The frequency nodes and the compressed kernel rows are evaluation devices on a bounded window.

**[MEASURED]** On all 113 directions before the link projections, a separate 480-node evaluation against 384 nodes at 137 phase locations in \([-33,1]\), four angles and all three channels through order three gives maximum complex row difference 8.794e-14. The sampled relative kernel compression check gives 1.613e-14.

**[MEASURED]** The extension adds two order-20 Gauss panels with 11 angular nodes per half-sector on \(-30<s<-25\), reaching past physical cone coordinate \(u=-30\). This is the P5-A reference cutoff convention. Geometry at the additional depths uses frozen scaled center jets as described above. The longer FFT on \([-32,32)\) uses 4,096 points at the same half step. Invert the fine Bessel weight, zero-pad the already tapered residual and reapply the multiplier. The added shell alone has deep material norm 0.06983982 and strong norm 2.759596e-08. The deep z change is +0.000193% and the absolute deep h change is below 1.2e−13. A small change in the largest singular value does not bound the whole shell.

### Direct half-line check in the affine tip model

**[PROVED]** In the tangent model freeze the inverse Jacobian, radial offset and recovery, and use the linearized distance. After taking the normalized Cartesian jets the remaining dependence on \(s\) is \(\Re\int f(k)e^{iks}\,dk\). Absorb \(e^{iks_0}\) into \(f\). On \(s\le s_0\), multiplying the square by \(e^{\epsilon(s-s_0)}\) and taking \(\epsilon\downarrow0\) gives energy
\[
 \frac12\left[
 \pi\int |f|^2\,dk
 +\iint\frac{\Im(f(k)\overline{f(l)})}{k-l}\,dk\,dl
 +\iint\frac{\Im(f(k)f(l))}{k+l}\,dk\,dl\right].
\]
Indeed \((\epsilon+ix)^{-1}\) has real part converging to the mass \(\pi\delta_0\), and imaginary part converging to \(-\mathrm{pv}(1/x)\). The difference quotient has removable diagonal \(\Im(f'\bar f)\), and \(1/(k+l)\) is integrable at the corner. Polarize and sum over all angular, Cartesian and material rows to obtain the tail Gram. This avoids extending a discrete Fourier sum past its evaluation window.

**[MEASURED]** The program uses Gauss orders (448, 20) and (608, 26) in frequency and half-sector angle, with barycentric differentiation on the diagonal. Take the sum of the seven diagonal 63-by-63 fiber blocks of the finer tail Gram at −25 and move its top 16 eigenvectors in each fiber to the middle. This numerical choice retains every input direction. The table adds only the frozen material Gram to the sampled deep material Gram, then charges the sampled strong norm as before. The tail model does not price curvature, the Gaussian correction beyond the window or the lower residual.

| [MEASURED] split | cutoff | sampled deep z | sampled deep h | tail material, coarse | tail material, fine | deep z with fine frozen tail |
|---|---:|---:|---:|---:|---:|---:|
| 356 + 441 | -25 | 4.21111543 | 0.002669764 | 53.035801 | 53.053719 | 53.0577353 |
| 356 + 441 | -30 | 4.85138074 | 0.002669764 | 53.034259 | 53.052175 | 53.0577354 |
| 468 + 329 | -25 | 4.01246386 | 0.002490387 | 0.099836617 | 0.099844744 | 4.0124796 |
| 468 + 329 | -30 | 4.01247159 | 0.002490387 | 0.073151646 | 0.073152632 | 4.0124796 |

**[MEASURED]** Subtracting the two tail Grams on the original deep space gives shell norm 3.9442221, against 3.9443037 from direct shell quadrature. For the final split the corresponding values are 0.0698379 and 0.0698398. The first split misses substantial material even at −30. Its frozen-tail deep z alone exceeds 45.

**[OPEN]** The alternative assignment makes the remaining deep block stable but transfers a real difficulty to the middle. Among the 16 moved directions per fiber the least singular values of the tapered target are 2.5227e-06 (cosine) and 2.4879e-06 (sine) even though the full input norm is one. The finite-window test barely sees some of these targets. A material tail check on the deep block cannot establish the untapered middle equations. The sampled pass is insufficient for a continuum closure.

## Scope and reproduction

**[CONDITIONAL]** Under the P7-A geometry, transport, Dirichlet and index hypotheses and with actual continuum prices, put \(q=\operatorname{hypot}(.113251,h_*)\), \(t=\operatorname{hypot}(85.679,z_*)/(1-q)\). For \(q<1\) the bound is \(M_{\mathcal L}\le\operatorname{hypot}(26+42.2t,t)\). The numerical substitutions above are planning values.

**[OPEN]** A 169-bit certificate still requires enclosures for the spectral projector, chart and jet interpolation, solves, Gram quadratures, infinite tails and the untapered lower residual. Refining the FFT period at fixed taper cannot test the omitted edge values. Integrability gives existence of a tail limit without an interval price for its remainder.

**[MEASURED]** Run from the repository root with the existing P4-A and P5-A caches. The default writes only the linked JSON. An optional read-only localization run uses the original P7-B space.

~~~sh
/Users/mingyu/project-kelvin/.venv/bin/python -B research_v2/proto_p8a_exact_797_solver.py
/Users/mingyu/project-kelvin/.venv/bin/python -B research_v2/proto_p8a_exact_797_solver.py --diagnose-p7b
~~~
