# P7-B · Full active-space preimage audit

[Program](proto_p7b_slepian_preimages.py) · [Numerical record](p7b_full_span_results.json) · [Chart budget](p6a_actual_charts_audit.md) · [Earlier experiment](p6b_hybrid_preimage_closure.md)

## Decision

**[MEASURED] Yes on the independent grid, with a refined orthogonal split.** All 699 active columns together give **z = 35.266573358 and h = 0.024857269**, inside the targets 60 and .15. The unpenalized middle floor was 3.60113e-06. The fitted middle material norm was 35.2518591, compared with the earlier hybrid's 454,452 on a different space. The material penalty controls the fitted response. This does not establish a uniform inverse on arbitrary trial directions.

**[CONDITIONAL]** The padded P6-A substitution gives **M ≈ 4553.716323 < 7,418** with a = 92.654161247 and q = 0.136187715. **[OPEN]** A continuum closure and exact infinite-dimensional homogeneous norms still require estimates beyond this experiment.

**[MEASURED]** The plain isometric split at 5.5 failed the cone transition test. Its fine-grid annulus strong norm was 0.638357287. Moving 84 orthogonal directions to the direct solver reduced it to 4.672302e-08 before the cap correction. The correction then reduced the deep price from 0.1224855 to 0.0039924. The final deep space has maximum sampled middle energy below 3.90e−16 and maximum annulus energy below 8.0e−17, checking both real cosine and sine rows over both signs. The JSON gives the measurements by edge, including before Bessel weighting, with the annulus in absolute logit from log(L/.03) to log(L/.01). The final active Gram spectral error is 3.30149e-14.

| [MEASURED] Grid and map | columns | material | strong F | lower G | z | h |
|---|---:|---:|---:|---:|---:|---:|
| Fit mid | 349 | 35.21507343 | 8.141019087e-05 | 0.001788618472 | 35.2171901 | 0.005224128527 |
| Fit seed | 350 | 6.330099442 | 0.002876033713 | 0.001119195214 | 6.404876318 | 0.1224878179 |
| Fit deep | 350 | 6.330100791 | 3.049106134e-05 | 0.001281730624 | 6.330893558 | 0.002568453412 |
| Fit combined | 699 | 35.21527001 | 8.143700385e-05 | 0.00178861849 | 35.21738737 | 0.005225260053 |
| Fine mid | 349 | 35.25185912 | 0.0005466497093 | 0.001788617886 | 35.26607201 | 0.02485723562 |
| Fine seed | 350 | 5.460505542 | 0.00287597795 | 0.001119195217 | 5.535280968 | 0.1224854647 |
| Fine deep | 350 | 5.460506916 | 6.423470599e-05 | 0.001281730637 | 5.462177018 | 0.00399243523 |
| Fine combined | 699 | 35.25236045 | 0.0005466504942 | 0.001788617903 | 35.26657336 | 0.02485726876 |

**[MEASURED]** The seed row is the deep block with zero correction. On the fine rule the Euclidean combinations of the two final block prices are z = 35.686569082 and h = 0.025175816. The off-diagonal Gram blocks have spectral norms 18.407605 for material, 1.4298133e-09 for strong and 8.4205786e-09 for lower. The combined row includes their full action.

| [MEASURED] Fine / fit | material | F | G | z | h |
|---|---:|---:|---:|---:|---:|
| mid | 1.001045 | 6.714758 | 0.9999997 | 1.001388 | 4.758159 |
| deep | 0.8626256 | 2.106673 | 1 | 0.8627814 | 1.554412 |
| combined | 1.001053 | 6.712557 | 0.9999997 | 1.001397 | 4.757135 |

| [MEASURED] Fine worst individual index and norm | material | F | G | z | h |
|---|---:|---:|---:|---:|---:|
| mid | 346 (28.05267) | 77 (0.0001741074) | 343 (0.0009998475) | 346 (28.0547) | 77 (0.007658547) |
| seed | 282 (4.41768) | 200 (0.001847911) | 300 (0.0007088064) | 282 (4.421132) | 200 (0.07853718) |
| deep | 282 (4.417692) | 191 (2.173429e-05) | 200 (0.0009276936) | 282 (4.417879) | 200 (0.001393703) |
| combined | 346 (28.05267) | 77 (0.0001741074) | 343 (0.0009998475) | 346 (28.0547) | 77 (0.007658547) |

**[MEASURED]** The fine interior error increased by a factor of 6.713. The largest middle sector contribution came from face index 1, vertex index 0, at 0.0005454727. The deep material norm changed by -13.74%. These grid differences matter even with substantial margin. The final timed computation took 227.52 s, including 62.85 s through the middle fits. Peak resident memory was 1.634 GB on macOS. The timer begins after Python imports. An earlier assembly prototype reached 2.66 GB. The final implementation disables the macOS large allocation cache for this process, releases unused memory between sectors and computes only the directional jets needed at the edges.

| [MEASURED] Fine projected Dirichlet calculation | material Z′ | lower G′ | remaining F′ | 26 F′ | 42.2 F′ |
|---|---:|---:|---:|---:|---:|
| mid | 35.25185878 | 0.001788855421 | 0.0001420200321 | 0.003692520833 | 0.005993245353 |
| deep | 5.460506887 | 0.00128172973 | 5.637596769e-05 | 0.00146577516 | 0.002379065837 |
| combined | 35.2523601 | 0.001788856024 | 0.0001420218336 | 0.003692567675 | 0.00599332138 |

## Where the split matters

**[PROVED]** For positive frequencies take seven real isometric components in the order real 12, 24, 48a, 48b and imaginary 24, 48a, 48b. The negative half is fixed by conjugation. With Gauss weights \(w_j\) including \(1/\pi\), put
\[
 z=3/2+ik,\quad c=\cos(\alpha z),\quad D=z(c^2-1)(c+1/3)e^{-3\alpha k}.
\]
Start Stieltjes with the normalized vector \(\sqrt{w_j}\langle k_j\rangle^{-3/2}/|D(k_j)|\) and use multiplication by \(k/7-1\). The recurrence produces the polynomial space in the specified scalar weight by self-adjointness and degree. A column \(v\) in these sampled coordinates synthesizes the physical target before applying the lower Bessel norm as
\[
 \Re\sum_j e^{ik_jx}\sqrt{w_j}\langle k_j\rangle^{-3/2}v_j
\]
with an additional factor \(i\) inside the real part for an imaginary component.

**[MEASURED]** The run uses 384 Gauss nodes on \([0,14]\), 198 polynomials and a common concentration matrix for every fiber. Stack the real and imaginary parts of \(\sqrt{h_l w_j}\exp(ix_l k_j)\) at 224 Gauss nodes on \([0,X]\) with weights \(h_l\). This gives the two-sided positive-band isometric concentration convention. A single physical cosine or sine component has its own concentration, twice the corresponding half of this stack. The sampled Stieltjes maximum entry error is \(2.44\cdot10^{-15}\) or smaller. At 18.9, squared singular values 99 and 100 are \(5.52058\cdot10^{-11}\) and \(7.52251\cdot10^{-12}\). The active cutoff is \(10^{-11}\), hence 99 per fiber and six scalar columns.

| [MEASURED] Second restriction | count above \(10^{-12}\) per fiber | largest omitted energy |
|---:|---:|---:|
| 5.5 | 37 | 9.42429e−13 |
| 6.5 | 42 | 7.17117e−13 |
| 8.0 | 50 | 1.09627e−13 |

**[PROVED]** A small concentration eigenvalue bounds the restricted input in the chosen norm. It does not bound an arbitrary multiplier followed by restriction. The cone field uses both the inverse Bessel multiplier and the Mellin link inverse. In particular the pole at \(z=\pi/\alpha\) lies close to the integration line. Conversely, retaining every eigenvalue above \(10^{-12}\) allows middle vectors with almost all their energy outside the selected interval.

**[MEASURED]** The actual partition starts at 5.5. The original 62-dimensional deep block per fiber passes the isometric test but leaks through the cutoff after the cone solve. On that block take a second SVD of the response rows
\[
 e^{ikx}\frac{\sin((\alpha-d)z)}{z(\cos(\alpha z)-c)}
 \sqrt w\langle k\rangle^{-3/2}\{1,z^2\},
\]
stacking real and imaginary parts for \(c=-1,-1/3,1\), \(d=0,\alpha/2\), and 66 equally spaced \(x\) from −4.3 to 4.3. The cutoff \(5\cdot10^{-8}\) moves 12 directions per fiber into the direct solve. This extra test is an empirical choice. The final split has **349 middle and 350 deep columns**. The sampled spectral Gram defect is about \(3.3\cdot10^{-14}\).

**[PROVED]** The second SVD rotates only the first deep block. Moving its leading directions to the middle preserves the orthogonal direct sum and all 699 columns. In particular, pricing the original deep block for the annulus test is possible by adjoining the 84 moved columns in their rotated coordinates. The middle columns never receive a prescribed cone field in the final solve.

## Pentagon and cap fields

**[MEASURED]** The direct solve uses the [P5-A](p5a_strong_preimage_solver.md) pentagon jets, pressure, five endpoint rows, volume, symmetries and material subtraction. Global frequencies extend through \(24\pi\), interior polynomial degree to 52, planar degree to 10. Polar ramps and 20 angular bubbles use 75 radial functions after orthogonalization at Gaussian spacing .164. Another 119 free trace coefficients per incident real ray extend the trial space down the cylinder. There are 1,450 skeleton and pressure variables, with 4,479 and 4,452 vertical variables before elimination.

**[PROVED]** The added trace packets are Gaussian in log reference radius, centered from −3.2 in steps of −.155, of width .23, times reference radius to the power 3/2. In the tip metric use log radius \(v\) corrected by the constant speed of the chosen reference ray, and angle \(d\) measured from that ray. The scalar harmonic extension before the rim mask has Fourier factors
\[
 e^{zv-ikv_j}\frac{\sin((\alpha-d)z)}{\sin(\alpha z)}
 \sigma\sqrt{2/\pi}\,e^{-\sigma^2 k^2/2}
\]
integrated in real part over positive frequencies. At the opposite arm it vanishes and on its own arm Fourier inversion gives the stated packet. The common reference rim mask falls by a quintic on [.17,.5], matching through two derivatives. The vector coefficient is shared in the original chord frame. These are trial lifts, with coefficients determined entirely by the pentagon fit. No forcing-dependent term or [.01,.03] transition enters this block.

**[MEASURED]** A composite 16-point Gauss rule evaluates the packet integrals. The planar coefficients minimize the sampled material cost within the selected polynomial space. The vertical fit uses the scaled interior Gram with a relative diagonal shift of \(3\cdot10^{-13}\). Write \(I,G\) for interior and material Grams after these substitutions and \(T\) for the lower rows. The scaled reduced equations are
\[
 (T^t T+w^2 I+\lambda G)X=T^t U .
\]
The chosen pair is \((42.2,10^{-6})\). At this weight the trials with \(\lambda=0,10^{-10},10^{-8}\) lost positive definiteness in floating point. The JSON records successful solves and failed positive-definiteness checks separately. The reported floor is the top singular value of \((1-QQ^t)U\) for an economic QR of the column-scaled \(T\). Near-dependence makes this an optimistic diagnostic. All final residuals use the fitted fields.

**[MEASURED]** For the deep input, use the [P6-B](p6b_hybrid_preimage_closure.md) link eigensystems, ray orientations, translation by \(-\log L\), trace recovery, sine extension and log quintic [.01,.03]. The radial warp and recovery splines are resampled at .20 and .15 log spacing, freezing the warp below −16 to reduce third-derivative noise. At each of the six representative sectors independently, solve a zero-trace vertical least-squares problem against the curved strong residual. Use 14 angular bubbles before parity and 51 Gaussians of width .26 at spacing .195 in \(\log(r_{\rm ref}/.015)\), with fourth-order rim factor. The code checks that the support lies inside physical radius .01 at every sampled node. With \(L\) the local strong image, the correction is the scaled normal solve against \(-L^tF^{(0)}\) with relative shift \(10^{-10}\). Apply the same coefficients to material, volume and conormal rows on both grids.

## Norms, inverse interpretation and reproducibility

**[PROVED]** For any one of the sampled maps \(B=Z,F,G\), its squared operator norm is the largest eigenvalue of
\[
 \begin{pmatrix}
 B_m^tB_m&B_m^tB_d\\ B_d^tB_m&B_d^tB_d
 \end{pmatrix}.
\]
Input orthogonality alone does not force either cross term to vanish. Here \(G\) denotes the lower residual, distinct from the reduced material Gram above. Set \(z=\|Z\|+26\|F\|\), \(h=\|G\|+42.2\|F\|\). Taking the Euclidean norm of the two block prices is a separate diagnostic. Every decision below uses the individual full cross-Grams first and then the two sums. The column maxima need not occur on the same inputs as the singular values.

**[MEASURED]** The two cached P5-A rules have 17,460 and 30,475 nodes per half face, with angular and panel orders (18,8) and (23,11). They start at reference radius \(e^{-25}/2\). On \([-24,24)\) use 1,536 FFT nodes and 3,072 shifted by half a fine step. The same taper from absolute logits 15 to 20 acts before the Bessel multiplier on both sides of the difference. The audit re-evaluates the fitted fields, retaining the training coefficients. It accumulates the material and strong cross products by sector, including the reflected weights, affine subtractions, pressure and vertex terms. The lower cross products include all four open-edge rows and six scalars. The JSON records zero-based worst indices within each block and within the concatenated order. The middle order has 49 columns per real fiber, then the five endpoint columns and volume. The deep order has 50 per fiber.

**[MEASURED]** For a separate finite Dirichlet calculation on the fine grid, use 75 polar radial functions and the first 14 angular bubbles before parity on each sector. Let \(D_p\) denote their strong image, \(J_p\) their material lift and \(C_p\) their full lower image. With \(R\) the diagonal of \(D_p^tD_p\), use
\[
 U=-(D_p^tD_p+10^{-12}R)^{-1}D_p^tF .
\]
The three rows reported for this calculation are the spectral norms of \(Z'=Z+J_pU\), \(G'=G+C_pU\), \(F'=F+D_pU\). They are computed by Gram congruence with the cross terms, including volume and conormal changes. This projection is diagnostic only. It never changes the fixed preimages used for the fine-grid pass.

**[PROVED]** If \(D\) is invertible and the lifted correction belongs to its domain, the exact homogeneous responses remain unchanged after such a correction. In compatible coordinates they are \(Z'-D^{-1}F'\) and \(G'-CD^{-1}F'\). Under the two Dirichlet bounds their norms differ from \(\|Z'\|,\|G'\|\) by at most \(26\|F'\|,42.2\|F'\|\), respectively. In particular, a nonzero remaining strong residual prevents identification of the projected norms with the exact inverse responses.

**[CONDITIONAL]** With the P6-A constants fixed as requested and full continuum prices in hand, put
\[
 a=\operatorname{hypot}(85.68,z),\qquad q=\operatorname{hypot}(.1339,h),\qquad
 t=a/(1-q),\qquad M_{\mathcal L}\le\operatorname{hypot}(26+42.2t,t)
\]
for \(q<1\). The numerical substitution in this report is a planning value. In particular it presumes that the complement estimate applies to this specific active projector.

**[OPEN]** The sampled data do not give exact continuum homogeneous norms. The remaining issues include control of the discarded Slepian complement, continuum identification of the scalar-weight isometry, geometric interpolation and chart errors, the exact Dirichlet response and the infinite cylinder. The finite frequency quadrature is only an evaluation rule on the sampled window. Extending a discrete frequency sum periodically or almost periodically to infinite depth would not give an integrable trial. The material tail and the open-edge taper require separate estimates. Neither convergence nor rounding has an interval enclosure here.

**[MEASURED]** Reproduce from the repository root with the two existing cache files in place.

~~~sh
/Users/mingyu/project-kelvin/.venv/bin/python -B research_v2/proto_p7b_slepian_preimages.py
~~~
