# P4-B · Welded geometry, complete edge norms and material Newton bounds

16 December 2026 · [script](verify_p4b_guards_and_L.py) · [results](p4b_results.json) · [P3-A](p3a_sharp_tier1_and_K_budget.md) · [P2-B](p2b_tier2_1d_schur_analysis.md) · [core](core_lemma_h52_dtn_audit.md)

## Decision

**[CONDITIONAL]** All P3-A geometry thresholds pass the dense tests. On the stated hypotheses the 180-bit comparisons give the unchanged triples \((d_0,c_{\log},c_{\rm ray})=(26,42.2,63.8),(23.4,37.1,56.2)\). There is a short reduction of the global strip test to a tangent bound of .06 radians and a finite chord calculation.

**[CONDITIONAL]** In the four requested full-edge rows I measure \(\eta_{\rm ang,J}=7.25539\,10^{-14}\), corrected physical norm \(8.48086\,10^{-14}\), and combined \(\eta_J\simeq5.57725\,10^{-12}\). Retaining the archived interior number gives \(5.54944\,10^{-12}\). With the orthogonal direction angles appropriate to P3-A the new combined estimate is \(5.57720\,10^{-12}\). Numerical resolution of the interior, not the FFT, limits the useful digits. Use about \(5.58\,10^{-12}\) for planning.

**[PROVED implication]** For the precise material norm of §4, P3-A geometry plus four additional scaled derivative bounds and the stated elementary support bounds imply \(L_{\mathcal L}<1629\) on both balls. The corresponding planning ceiling is about 7420. This calculation includes endpoint subtraction, the full-line trace, all incidence lifts in the material norm, and the scalar volume row. It does not establish optimality.

**[OPEN]** No unconditional bound for the actual center or Newton certificate follows. The QD kernel supplies point evaluations. There are no interval remainder enclosures for the full welded domain, weld jets, bulk quadrature or FFT inputs in this run. The upper estimates in §4 are proved inequalities with explicit hypotheses. A parameter-space inverse must be priced in the same norm. **[OBSTRUCTED]** A gauge-independent numerical Lipschitz constant in unspecified skeleton coordinates cannot be deduced from the clamped P3-A constants.

Run from the worktree root with

~~~sh
/Users/mingyu/project-kelvin/.venv/bin/python -B research_v2/verify_p4b_guards_and_L.py
~~~

The full solver takes several minutes. It imports the existing QD kernel and scalar checks. The reported run was performed in stages, reusing the solved QD samples. All values printed as floats are diagnostics or displays of interval midpoints. Strict budget checks use interval inequalities.

## 1. Geometry audit

**[CONDITIONAL · measurements]** The center here means the mathematical, continuously welded graphs in the header of [the center code](proto_conforming_center.py). The literal table evaluator has separate columns for derivatives, suppresses the correction within \(5\,10^{-5}\) of projected endpoints and takes artificial cuts at .78 times the radii. For instance the intersection gap at parameter .0001 is about \(-1.96\,10^{-36}\) even in the pure core. A zero cutoff at a positive radius is not an exact weld theorem. Independent piecewise fits to jets need not be the derivatives of a single function. I used the geometric definition for the normals and one degree-seven interpolant of each height discrepancy for numerical bulk differentiation, formed after QD/65-digit subtraction. The far ends of these latter interpolants are set to zero outside parameter logits \([-15,15]\) for bulk quadrature only. This is a numerical approximation. The axial correction uses the center's pure-axis zero convention.

Use \(d=\min(.14,\operatorname{dist}(y,\mathcal V))\), planar Frobenius derivatives and the exact definitions in P3-A §2. The six branches encode five sides per face by reflection. e12 and e8 each join through a regular midpoint. Each branch has 7105 parameter nodes with logit spacing \(1/256\) up to 12 and \(1/16\) thereafter up to 42. Geometry uses the portion through 19, reaching planar distances below \(10^{-8}\). Each face has 25286 more fan and cap nodes, reflecting by exact parity. The radial grid contains all eight ramp breaks and their \(1\pm10^{-7}\) neighbors on 15 interior directions per representative tip. The edge log grids straddle each positive break. Radial arms are interpolated to common distances for the angular test. The reported areas below use polygon sums. The order-88 fan integration gives .437272993 and .304525485.

| Guard | F1 measured | F1 limit | F2 measured | F2 limit |
|---|---:|---:|---:|---:|
| planar area | .437273 | .45 | .304525 | .32 |
| Faber–Krahn lower estimate for \(\lambda_1\) | 41.548 | ≥41 | 59.660 | ≥59 |
| support minimum | .327830 | ≥.24 | .250171 | ≥.24 |
| radius maximum | .438409 | ≤.45 | .407107 | ≤.45 |
| \(S\) | 1.33731 | 1.37 | 1.62732 | 1.66 |
| \(\omega\) range | 1.87102–1.96427 | 5/3–2 | 1.86054–1.91708 | 5/3–2 |
| \(\inf\pi/\omega\) | 1.59937 | ≥1.595 | 1.63874 | ≥1.63 |
| line angle divided by opening | .58375 | ≥.55 | .63563 | ≥.55 |
| max \(ds/dr\) | 1.00408 | 1.05 | 1.00968 | 1.05 |
| slope | .1074764 | .11 | .1715724 | .175 |
| \(k_m\) | .1051874 | .11 | .0380036 | .045 |
| \(b_0\) | .005281 | .011 | .010619 | .019 |
| \(b_s\) | .021169 | .024 | .044898 | .050 |
| \(A_1\) | .007523 | .010 | .018205 | .022 |
| \(b_1\) | .004388 | .006 | .006581 | .009 |
| \(k_n\) | .022938 | .025 | .010792 | .014 |
| \(k_a\) | .025830 | .028 | .020320 | .023 |
| \(k_p\) | .014538 | .016 | .008747 | .011 |
| tangent deviation from chord | .049558 | .06 | .038610 | .06 |
| depth ratio at 33 levels through .70 | .999927–1.228537 | .96–1.30 | .999976–1.223533 | .96–1.30 |
| \(d^{.36}\lvert D^2 h\rvert \) | .138353 | .23 | .217642 | .23 |
| \(d^{1.36}\lvert D^3 h\rvert \) | .091347 | .11 | .098626 | .11 |
| \(d^{.36}\lvert \kappa\rvert \) | .105188 | .13 | .071541 | .13 |
| \(d^{1.36}\lvert \kappa'\rvert \) | .051195 | .10 | .030801 | .10 |

The last four rows are added for the nonlinear argument. Stars use \((-.04,0),(.30,0)\). The eigenvalue entries use \(\pi(2.4048)^2/|\Omega|\), with the first Bessel zero rounded down. Area .45 or .32 alone would not suffice. Use .44 and .305 for this implication.

| branch | physical full length | \(\rho/d_e\) | \(\rho/\ell_s\) | min \(m\) | max \(\lvert m_x\rvert \) | max \(\lvert \beta_x\rvert \) | max \(\lvert \beta_{xx}\rvert \) |
|---|---:|---:|---:|---:|---:|---:|---:|
| F1 e12 | .58661809 | .76239–1.04754 | .76146–1.04754 | .99594 | .001166 | .001093 | .001139 |
| F1 e48a | .48337404 | .71075–1.00053 | .71055–1 | .99947 | .000210 | .000710 | .000398 |
| F1 e48b | .48337404 | .71119–1.00358 | .71055–1 | .99643 | .000624 | .000971 | .000474 |
| F2 e24 | .41577601 | .66364–1.00968 | .66354–1 | .99042 | .002304 | .002072 | .000985 |
| F2 e48 | .48337404 | .71074–1.00545 | .71055–1 | .99458 | .001283 | .001355 | .000673 |
| F2 e8 | .31854350 | .56051–1 | .56051–1 | 1 | 0 | .000100 | .000150 |

Limits on active arcs are \(L\ge.415,\ 1/2.1\le\rho/d_e,\rho/\ell_s\le1.06,\ .98\le m\le1\) and \((.02,.03,.06)\). e8 is inactive. Imposing the length threshold there would fail. e24 has only .000776 spare. The F1 cap frequency and F2 area for the sharpened Faber–Krahn test are also close.

The raw e48 curve derivatives use nine-point MP stencils before conversion. At mirror seams differentiating three times in a shrinking logit parameter can create an apparent \(k_p=.294\). This is a cancellation artifact. For \(u(v)\) solve \(F=h+(E_U^x u+E_V^x v+O^x)/N_0^x=0\) and use \(r=(u',1)\), \(u''=-F''[r,r]/F_u,\ u'''=-(F'''[r,r,r]+3F''[r,e_u]u'')/F_u\). This gives e12 \(k_p=.004349\). For all arms apply the Cartesian chain rule to \(m,\beta\), using \(\tau_u=-\kappa n,\ \tau_{uu}=-\kappa'n-\kappa^2\tau\) and \(\partial_x=\rho m\partial_u\). The coefficient derivatives are the tensor contractions in P3-A's coefficient routine.

### Strip and cap reduction

**[PROVED]** The interval routine 'chord_proof' encloses the corner coordinates from the frozen dyadics. Each chord has length in (.31,.60), neighboring chord opening above 1.80 and nonneighboring segments separated by more than .29 by projection. Assume the oriented tangent stays within .06 of the chord. Then the arc is a graph, deviates by at most \(.30\tan(.06)<.019\), and both endpoint distances increase strictly when traveling away from that endpoint. Nonincident sides stay farther than \(.29-2(.019)>.196\) from one another, and a nonincident vertex is also farther than .25 from an arc. Thus each cap cuts only the two neighboring sides once, and \(ds/dr\le1/(.98\cos(.12))<1.05\).

For depth \(t\le.70d_e\), the squared distance to either endpoint is between \(r^2+t^2\pm2rt\sin(.12)\). Hence after clipping the ratio lies between \(\cos(.12)\) and \(\sqrt{1.49+1.4\sin(.12)}\). Nonincident vertices remain farther than .14. Nonneighboring strips are disjoint. From a common tip each neighboring strip stays within \(.06+\arctan(.7)<.68\) of its own chord (resolve into chord coordinates, or take the extreme angles of the vector sum), so these too are disjoint. For two feet on the same side, project their supposed intersection identity onto the tangent at the foot with larger \(d_e\). The projected chord is at least \(\cos(.12)\Delta u\). The smaller depth times the normal difference is at most \(.70k_a\Delta u\), since the minimum of \(d_e\) between the feet occurs at an end. This contradicts equality. The strip Jacobian exceeds .98, and the strips stay inside by continuity. This removes a four-variable global collision search.

**[PROVED further reductions]** With the same tangent bound and the §1 slopes, \(m\ge1/\sqrt{1+.175^2}>.98\). All three spatial endpoint chords exceed .415 by the dyadic vertex calculation. e24 and e48 have spatial chord lengths below .50, hence \(L\le.50/(.98\cos(.06))\). The e12 mirror derivative of §5 gives \(L\le 2 b_k\sqrt{1+.131^2}\). Both bounds are below .592. For \(s_*=\min(s,L-s)\), \(\rho\in[s_*/2,s_*]\) and \(s_*\ge d_e\). When \(d_e<R\), \(s_*\le1.05 d_e\). Otherwise use \(\rho\le.592/4\). This proves both ratio tests, since \(d_e\le\ell_s\le s_*\).

Even the three multiplier derivatives follow from the additional bulk guards. Put \(p_*=.175,\ k=.028,\ k'_* =.016,\ H=.23R^{.64},\ D=.11R^{.64}+kH\). Then the scaled first and second planar arclength derivatives of \(p\) cost \(H,D\). Write \(q=p\cdot\tau,\ M=p_*(H+p_*k),\ B=2p_* H+p_*^2k\). Differentiation gives \(d_e|m_u|\le M,\ d_e|(\log\beta)_u|\le B\) since \(\|m^2\tau\tau^t-2W^{-2}I\|\le2\). For the second log derivative, the squared-derivative terms are \((1-q^2)m^4 q_u^2-2W^{-2}|p_u|^2+4W^{-4}(p\cdot p_u)^2\). The scaled absolute value is bounded by \(2H^2\) since \((H+p_*k)^2+4p_*^2H^2<2H^2\). Hence
\[
 d_e^2|\beta_{uu}|\le B_2=2H^2+2p_*D+p_*[2Hk+p_*(k'_*+k^2)]+B^2 .
\]
The three logit bounds are \(1.06M<.01304,\ 1.06B<.02516,\ 1.06B(1+1.06M)+1.06^2 B_2<.05003\). These implications and the Bessel-zero lower test by alternating series are checked at 180 bits.

**[PROVED scalar checks]** The unmodified P3-A interval comparisons produce 25.9729358, 42.1035455, 63.7148586 and 23.3283502, 37.0305462, 56.0891974 to displayed precision. Their original upward budgets remain valid conditionally. No guard adjustment was triggered.

## 2. The complete edge residual

**[CONDITIONAL · measurements]** Let \(X\) denote the original F1 intersection and \(g=h_2(\pi_2X)-(X-O_2)\cdot N_{20}\). For an intersection tangent \(v\) from the cross of the two original normals, use
\[
 \dot\Gamma=v-\tfrac13 N_{20}(N_{20}-E_2\nabla h_2)\cdot v .
\]
The vertical cutoff is one and the axial correction zero on the open e48. At each shifted foot the welded \(p_v\) is the base \(p_v\), and \(p_u=(\dot\Gamma\cdot N_0-p_v\dot\Gamma\cdot E_V)/(\dot\Gamma\cdot E_U)\) in its own frame. This evaluates the derivative of the defining weld without differentiating a rounded incidence error. Normals, divided mirror differences, the signed sum \(N_b+N_2-N_a\) and projections onto \(N_b,N_b\times T\) are formed before rounding. The alternative direction rows are the two orthonormal mean-free coordinates of the rotations of \(N_b,N_2,-N_a\) from their balanced directions, with the mirror angle differences evaluated by inverse cosine. The latter convention has the P3-A principal action.

| row, unscaled full arc | complete \(J_K\) | clipped physical |
|---|---:|---:|
| e12 divided | 1.8405283e-14 | 1.9995782e-14 |
| e24 divided | 5.7276000e-14 | 6.8305608e-14 |
| e48 transverse 1 | 3.1295881e-14 | 3.5671652e-14 |
| e48 transverse 2 | 2.5794310e-14 | 2.9232606e-14 |
| full sum | 7.2553933e-14 | 8.4808605e-14 |
| P1 with e12 squared weight 1/2 | 7.1377139e-14 | 8.3621670e-14 |
| P3-A full direction sum | 6.8671782e-14 | 8.0520155e-14 |

Arclength is integrated from both ends by quintic spline antiderivatives of the speed in parameter logit. e12 is reflected before Fourier transformation. For \(Y=g/\sqrt\rho\), grid size \(N\), step \(h\), unnormalized FFT, use \(h\sum (1+\xi^2)^{3/2}|\widehat Y|^2/N\). The numerical window is \([-48,48)\), zero padded outside \(|x|<38\). At rates 128, 256, 512 and 1024 per unit, including input thinning in the first run, all four full sums agree to eight significant digits. The high-frequency fraction beyond 300 is below \(4\,10^{-10}\) on these grids. Refining output alone cannot bound input interpolation or aliasing.

**[PROVED identities]** Set \(q=Y_x+\rho_s Y/2=\sqrt\rho\,g_s,\ a=\sqrt{\ell_s/\rho}\,q\). The lower orders give \(\int[(\rho/\ell_s)^2Y^2+q^2]dx\). The exact fractional term is
\[
 \frac1{2\pi}\iint\frac{|a(x)-a(y)|^2}{4\sinh^2((x-y)/2)}\,dx\,dy .
\]
The diagonal is \(a_x^2\), with \(a_x=\sqrt{\ell_s/\rho}[q_x+(\rho\ell_s'/\ell_s-\rho_s)q/2]\) almost everywhere. The clipped derivative is \(1,0,-1\) on its three pieces. The direct lag sum uses zero-padded linear autocorrelation plus this diagonal. Independently the Fourier multiplier is \(\xi\coth(\pi\xi)-1/\pi\), obtained by expanding the kernel as \(\sum_{n\ge1}n e^{-n|x-y|}\) and integrating the differences. The two full physical values at rate 1024 differ by less than \(3\,10^{-22}\). The old \(9.03\,10^{-12}\) is not reproduced. The old code rounded unit normals before subtraction and differentiated that noise. Merely replacing the diagonal would not repair those inputs.

**[PROVED for locked tips]** Every pairwise ray product there is \(-1/3\) by rigid rotation of the tetrahedral frame. Projection perpendicular to a ray gives cosine \((-1/3-1/9)/(1-1/9)=-1/2\). Thus all seven raw endpoint errors and their five projected coordinates (1,3,1) are exactly zero, provided the weld preserves these first jets. The largest sampled \(|g|/\sqrt\rho\) for \(|x|>40\) is below \(4\,10^{-50}\) in the QD evaluation. Keeping small rounded nonzero constants in the log transform would make its norm infinite.

### Analytic tail check and its scope

The [S20v2 certificate](../experiments/results/S20v2_gate20a2a_surrogate_certificate.json) under 'corner_cap_proof_mpiv/ray_enclosure_cert' gives six pure-series branches. The script checks the archived complex-disk majorants \( .023s^{4.5}+10^{-49}s^{2.9}\) for incidence and \(.22s^{3.5}+10^{-49}s^{1.9}\) for angle in modulus powers, on the original charts. Those bounds use a .72 relative disk, see the [certifier](../experiments/scripts/s20v2_gate20a2a_certify_surrogate.py). In particular incidence divided by distance tends to zero with its differentiated counterpart by Cauchy. On the e48 projections, nonzero limiting longitudinal speeds give the same vanishing of the weld derivative. The axial pure trace is zero by symmetry. The angle changes from differentiating the incidence are one power lower, still above the threshold \(1/2\). Thus the exact tails are integrable for the locked model. 

**[CONDITIONAL quantitative tail]** Here is a sufficient explicit transfer test. On \(|z-s|\le .1s\), require the welded angle in physical arclength to be holomorphic with \(|g(z)|\le10^4(s^{3.5}+10^{-48}s^{1.9})\) for \(s\le10^{-15}\) from either end. Cauchy gives factors 10 and 200 for \(s g_s,s^2g_{ss}\). For \(|x|\ge37\), \(s\le.6e^{-|x|}\), \(\rho\ge.99s\). Differentiating \(Y\) twice costs at most \(3\,10^6(e^{-3|x|}+10^{-48}e^{-1.4|x|})\) for each order. A cubic smoothstep removing the tails from 37 to 38 has first and second derivative bounds 1.5 and 6. Summing the resulting \(H^2\) bounds over two ends and four rows costs below \(10^{10}(e^{-111}+10^{-48}e^{-51.8})<10^{-38}\) in \(H^{3/2}\). This is a smooth truncation estimate. A literal jump to zero in a continuous function at 38 is inadmissible. **[OPEN]** The archival constants apply before the weld. To close the disk test, enclose the shifted feet, nonvanishing projected speeds, normal square roots and inverse welded arclength on nested disks, then apply the displayed tangent formula. No rigorous finite-window FFT error is claimed.

## 3. Interior check and combined norm

The independent integration uses a star fan to each of the three representative half-sides, reflected with factor two. On \(y=c+v(B(t)-c)\) the absolute Jacobian is \(v|\det(B-c,B')|\), \(v=1-(1-u)^2\). I add the weld in QD before the PDE kernel, using derivatives through three for the value and gradient. The frozen pressure convention and the planar density \(|f|^2/d+d|Df|^2\) are unchanged.

| Gauss order per direction | F1 | F2 | interior total | combined full transverse |
|---|---:|---:|---:|---:|
| 40 | 1.44012e-12 | 5.38873e-12 | 5.57785e-12 | 5.57832e-12 |
| 64 | 1.43956e-12 | 5.38758e-12 | 5.57659e-12 | 5.57707e-12 |
| 88 | 1.43943e-12 | 5.38781e-12 | 5.57678e-12 | 5.57725e-12 |

**[OPEN]** This is a quadrature comparison, including spline and tip resolution errors. The old bulk quadrature used a different weld table and estimated domains. I retain the [archived](conforming_center_audit.json) \(2.686854\,10^{-17}\) volume magnitude only for the combined diagnostic. The older S20v2 interval volume for the unwelded base differs from one by up to \(1.847\,10^{-14}\). The archived 48-point volume value should not be used as a certified enclosure. Even \(2\,10^{-14}\) in that row changes the planning total by under \(4\,10^{-17}\). The whole-edge norm definitions are exact, the numerical estimates are not certified equalities.

## 4. A quantitative material Lipschitz theorem

### 4.1 Coordinates and hypotheses

**[PROVED under the following numerical hypotheses]** Assume the P3-A continuum guards, the extra support, radius, tangent and last four derivative limits in §1, and the exact typed incidence and locked jets of the core. Work on the two fixed curved planar pentagons of the center. Use affine material charts \(X=X_0+V,\ X_0=O+Ey+N_0 h(y)\), fixed transverse edge gauge and linear endpoint interpolation for the residuals. Use the two mean-free **direction** angles and the single mirror rotation, with fixed signs. The axis has no equation. Keep pressure linear. All copies are counted by restriction from the full two pentagons, with contractions in the direct-sum norm. For example e48 uses the three separate feet on F1a, F1b and F2. The mirror scalar takes one representative. Use Euclidean projected endpoint and volume norms.

A precise choice for the affine-augmented norm, necessary since P2-B specifies no numeric jet lifting, is as follows. On each cap subtract the affine Taylor polynomial \(a_i+B_i(y-y_i)\) in the zeroth and first integrands, and subtract nothing outside. Add \(\sum_i(|a_i|^2+|B_i|_F^2)\) to
\[
 \int\big(d^{-5}|V-\mathrm{aff}|^2+d^{-3}|DV-B|^2+
                  d^{-1}|D^2V|^2+d|D^3V|^2\big).
\]
No derivative of the indicator is taken. This is equivalent to using smooth jet cutoffs since the differences are away from the tips. On zero-Dirichlet vertical fields both affine traces vanish along independent arms, giving exactly P3-A's norm. Sum the two spatial-vector norms in squares and add \(|\delta p|^2\). Fix planar extensions by minimum norm with the given boundary values. Vertical fields can be kept directly, or split by the orthogonal minimum-norm lift. This is a Hilbert quotient construction, since the trace kernel is closed. Incidence imposes linear subspace constraints in these charts.

In this convention trial increments include **all** their bulk lift costs. For any other linear lift or coefficient metric with operator bound \(K\) into this material space, multiply the coupled Hessian estimate by \(K^2\) and check \(Kr\) against the ball radius. There is no universal \(K\). Adding a multiple of a smooth interior bump times a skeleton functional to a lift leaves incidence unchanged and makes this coordinate norm arbitrarily large. Even the chart radius can then collapse by choosing a planar bump with a prescribed gradient. In particular one cannot simply combine this number with a skeleton Gram matrix computed only in a bare one-dimensional norm.

### 4.2 Explicit product estimates

On a unit square the fundamental theorem along each axis gives \(\|f\|_\infty\le(4/3)\|f\|_{H^2}\) by two applications of the evaluation bound \(\sqrt{1+1/3}\) (average plus the integral of the derivative against the evaluation kernel). Also
\(\|f\|_4^2\le \|f\|_2^2+2\|f\|_2\|Df\|_2\le2\|f\|_{H^1}^2\)
by multiplying the two line estimates for \(|f|^2\) and integrating. Thus the Cartesian \(H^2\) algebra constant is at most \(2(4/3)+4=20/3\) by the product rule and Cauchy. These give unit-shell rectangle constants. Here are direct estimates on the actual faces avoiding any loss from shell coordinates.

The disk of radius .24 at the chosen fan center is in the star kernel by the positive boundary support and the winding number of the simple boundary. At any foot of distance \(d\) in the weight convention there is an interior cone of half-angle \(\delta=.55\), length \(ad,\ a=.8\), aimed at that center. Indeed \(.45\sin\delta<.24\), and the far intersection of each ray with the disk is at least .24 away (minimize the concave far-root formula at the ends of the distance interval). Average the first-order Taylor representation of \(DV\) at the cone apex from points of the sector. The average of the affine gradients costs at most the jet coefficient norm, including where the cone crosses a cap rim. The weight at radius \(t\) is between \(d-t\) and \(d+t\). The mean of the remainder of \(DV\) uses the sector area \(\delta a^2d^2\), and the linear term uses the mean squared radius \(a^2d^2/2\). The Taylor integral of \(D^3 V\) costs at most the angular average of \(\int_0^{ad} t|D^3V|dt\). Cauchy gives the squared factor \(\int_0^{ad}t/(d-t)\,dt/(2\delta)\). Consequently, for each unit direction,
\[
 \|DV\|_\infty^2\le
 1+\frac{R}{\delta}\left[\frac{(1+a)^3}{a^2}+
 \frac{1+a}{2}+\frac{-a-\log(1-a)}2\right]<4 .
\]
Use \(u=2,\ v=1\) for first-jet sup and second-jet forcing norms. The same argument inside a shrinking cap after subtracting \(B_i\) shows continuity of the first jet. Paths through the fan center have length at most .9, hence \(\|V\|_\infty\le1+.9u=2.8\).

For \(W=D^2V\) write \(H=\|W/\sqrt d\|_2,\ D=\|\sqrt d\,DW\|_2\). Averaging from depth 0 to \(w d_e,\ w=.7\), then integrating the derivative of the square gives
\[
 \int_{\partial\Omega}|W|^2du_{\rm arc}\le (l H^2/w+2HD)/j,\qquad
 l=1.30,\quad j=.98 .
\]
For the zero extension of \(|W|^2\) add this jump to \(2HD\) and apply the two-axis BV inequality of P3-A §3. Since \(H^2+D^2\le1\), we obtain the weighted product bound
\[
 \|\sqrt d\,|D^2V||D^2U|\|_2\le
 \Lambda=\sqrt R[1+(l/w+1)/j]/(2\sqrt2)<.518
\]
for any two unit increments. This is the precise Ladyzhenskaya cost needed below. For instance the first-jet product has sup at most 4, first weighted derivative at most 4, second weighted derivative at most \(4+2\Lambda\). These estimates hold for tensors by the Euclidean product rule. One may first truncate at tips and pass to the limit by the weighted approximation of the core.

### 4.3 Material coefficient derivatives and bulk row

Let \(Z=DX,\ G=(Z^tZ)^{-1},\ P=GZ^t,\ N\) the oriented unit normal. Put \(q=1.00001,\ z=1.02\). Both balls satisfy \(\|P\|\le(1-2r)^{-1}<q,\ \|Z\|\le\sqrt{1+.175^2}+2r<z\). The nondivergence expression in core §1.4 equals \(A:D^2X\), \(A=G\otimes N\), up to the chosen sign. Indeed \(G=Q(I-pp^t/W^2)Q^t\) and \(N\cdot X_{ab}=C_{ab}/W\) in that section's notation. Thus
\[
 \dot H=DA[DV]:D^2X+A:D^2V,\quad
 \ddot H=D^2A[DU,DV]:D^2X+DA[DU]:D^2V+DA[DV]:D^2U .
\]
In particular spatial differentiation produces products of two second jets, never two third jets.

For sequences of bounds let \((a*b)_k=\sum_{j=0}^k {k\choose j}a_j b_{k-j}\). Through order three use
\[
 P_*=(q,q^2,6q^3,34q^4),\quad G_*=(\sqrt2q^2,2q^3,6q^4,32q^5),
 \quad N_*=(1,q,2q^2,10q^3).
\]
Here \(P_0\) uses the operator norm, \(G\) the Frobenius norm for final contraction and the spectral bound \(q^2\) at order zero inside products. To verify,
\[
 P'[U]=-PUP+GU^tNN^t,\quad G'[U]=-PUG-GU^tP^t,\quad N'[U]=-P^tU^tN.
\]
The two \(P'\) terms have orthogonal right supports and use complementary components of \(U\), giving \(q^2|U|_F\). Differentiate these three identities twice. The \(P'''\) coefficients are \(2(6)+2+6+8+6=34\), those of \(G'''\) are \(2(6+4+6)=32\). Let \(A_1,A_2,A_3\) here denote entries 1–3 of \(G_* * N_*\), bounded by 3.415, 12.829, 76.146.

For a field with center bounds \(h d^{-.36},g d^{-1.36}\) on its first two derivatives plus ball perturbation \(rDV\), define
\[
 J_t=\sqrt{.45 R^{-t}+10R^{2-t}/(2-t)},\qquad
 H=hJ_{1.72}+r,\quad D=gJ_{1.72}+r,\quad
 E=h^2J_{.44}+2rhR^{.64}+r^2\Lambda,\quad F=hR^{.64}+r\Lambda .
\]
These dominate the two weighted derivative norms, the \(\sqrt d\)-weighted square of the first derivative, and the \(\sqrt d\)-weighted product of that derivative with one unit second jet. This follows from five caps of width at most 2 and the previous product inequality. Use \(h=.23,g=.11\) for \(Z\). The per-face bounds combine in the Hilbert sum by multiplying the norms of each pair of restricted trial directions before summing squares. In particular \(H_0\) may be a maximum over faces in this estimate. With \(H_0=\sqrt{H^2+D^2}\),
\[
 a_1=A_1+A_2F+A_1\Lambda/u,\qquad
 a_2=A_2+(A_3E+2A_2 F/u)/H_0 .
\]
Indeed differentiating each mixed term adds \(A_2Fu+A_1\Lambda\) beyond \(A_1uv\). The first term adds \(A_3Eu^2+2A_2Fu\) beyond \(A_2H_0u^2\). Thus \(H_0<1.483,\ a_1<5.137,\ a_2<16.571\) and the unrounded bulk bound is below 118.843.

### 4.4 Whole-line projected angle Hessian

For the fixed planar unit tangent \(\tau\) of the edge let \(T=Z\tau/|Z\tau|\). A signed sheet rotation differential has coefficient \(B=N\otimes P(N\times T)\) on \(DV\), up to fixed sign. This follows by pairing \(N'\) with the transverse unit direction. The moving frame spin is common and killed by orthogonal projection at every configuration. The plane normal at a mirror is fixed. Therefore the projected Hessian is the projection of the separate traces
\[
 f=D_Z B[DU]:DV .
\]
Extend \(\tau\) constantly down each center normal strip. Use \(|\delta Z|_F+|\delta\tau|\) on the joint variable. For normalization of a vector of length at least \(1/q\), the derivatives have bounds \(q,3q^2,15q^3\), by differentiating \((I-TT^t)/|Z\tau|\) twice. The first two derivatives of \(Z\tau\) cost \(z,1\) in that sum norm. Hence
\[
 T_*=(1,zq,3z^2q^2+q,15z^3q^3+9zq^2),\qquad
 b_k=(N_* * N_* * P_* * T_*)_k,
\]
giving \(b_1<4.021,\ b_2<26.242,\ b_3<231.158\).

In normal coordinates with Jacobian \(J=1-t\kappa\), \(D\tau\) costs \(\lvert \kappa\rvert /J\). Its second derivative has tangential curvature derivative \(\kappa'/J^3\) and three frame terms of size \(\kappa^2/J^2\), so costs at most \(\lvert \kappa'\rvert /j^3+2\kappa^2/j^2\). Recompute \(H,D,E,F\) of §4.3 on the strip union for the joint field with
\[
 h=.23+.13 l^{.36}/j,\qquad
 g=.11+(.10+2(.13)^2R^{.64})l^{1.36}/j^3 .
\]
The disjointness proved above avoids a factor for the number of edges. Applying the product rule to \(f\) gives
\[
 H_f=b_2Hu^2+2b_1u,\qquad
 D_f=(b_3 E+b_2 D)u^2+4b_2Fu+2b_1(u+\Lambda)
\]
for \(\|Df/\sqrt d\|_2,\|\sqrt d D^2f\|_2\). These are below 245.529 and 364.097.

Here is the trace step with **nonzero endpoint values**. Write \(If\) for the linear interpolant of the raw endpoint values in physical center arclength. Project only the finite endpoint vector, retaining the full remainder \(Y=(f-If)/\sqrt\rho\). This is the endpoint convention of core §2.1. For inputs \(H,D\) bounding the two derivative norms, put
\[
 Q^2=(lH^2/w+2HD)/j,\quad j_0=.98j,\quad
 A_0=\sqrt{2.1l/j_0}\ H,\quad
 A_g=1.42\sqrt{1.06/(.96j_0)}D+(.53+.028\cdot1.06)A_0 .
\]
Then \(\|\sqrt\rho f_s\|_{L^2_x}\le Q\) since \(m\le1\). Extend \(\sqrt\rho\,m\,Df\cdot\tau\) to depth \(t\rho,\ 0<t<.65\) with boundary frame and foot factors fixed. Its \(L^2\) and gradient norms are bounded by \(A_0,A_g\) by the P3-A §5 strip differential, using \(\lvert m_x\rvert \le.02\) and \(|\tau_x|\le1.06 k_a\). The scaled matrix has norm below 1.42. Subtract the constant-in-depth extension of \(\sqrt\rho(If)_s\). This is orthogonal mean subtraction in \(L^2(ds)\) on the boundary derivatives. Its extension gradient costs at most \(\sqrt{.65}\,Q/2\) because \(|(\sqrt\rho)_x|\le\sqrt\rho/2\).

For \(b=\rho_s/2\), \(\|Y'+bY\|_2^2=\|Y'\|_2^2+\|Y\|_2^2/4\) by \(b^2-b'=1/4\). This identity may first be applied to smooth endpoint-subtracted functions and then by \(H^1_0(ds)\) approximation. The strip trace energy and positive half-order cross term of P3-A §5 give
\[
 \|Y\|_{H^{3/2}}^2\le {\cal T}(H,D)^2
 =2\sqrt5 Q^2+ Q^2+(A_g+\sqrt{.65}Q/2)^2 .
\]
Indeed \(\|Y\|_{H^{1/2}}^2\le\|Y\|_2\|Y\|_{H^1}\le2\sqrt5Q^2\), and \(\|Y'\|_{H^{1/2}}\le\|Y'+bY\|_{H^{1/2}}\). At a vertex the same jet can occur twice, so the scalar endpoint projection costs at most \(\sqrt2 b_1\) after summation. Thus the complete angle bound is
\[
 L_A=\sqrt{{\cal T}(H_f,D_f)^2+2b_1^2}<1623.204 .
\]
For a numerical factorization in P2-B §5 use the trace norm equal to \(w_e=\sqrt{{\cal T}(1,1)^2+2}<5.849\) times the minimum material norm realizing the first trace. This dominates the explicit endpoint-plus-log trace and a unit trial costs at most \(w_e\). Hence \(p_2=L_A/w_e^2<47.457\) in that quotient norm. Only the product \(p_2w_e^2=L_A\) is used. No assertion that the same \(p_2\) holds for an independently normalized bare trace is necessary.

### 4.5 Volume and Newton budgets

For the closed dodecahedron the swept-volume identity is \(v_{12}'[V]=12\int V\cdot(X_1\times X_2)\) in outward orientation. Edge boundary terms cancel by incidence, including moving tips. Differentiate the cross product once, giving \(v_2=12(.45)(2.8)\sqrt2 z u<43.622\). There is no second derivative of the linear pressure. P2-B's formula now yields
\[
 L_{\mathcal L}\le \sqrt{(a_2 H_0u^2+2a_1uv)^2+L_A^2+v_2^2}<1629 .
\]

For the reduced coordinates take the **center homogeneous-response norm** of a skeleton direction and pressure. This is the material norm of its lift satisfying the linearized interior equation at the center, including pressure. It is a fixed norm conditional on the Dirichlet solve. At radius \(r\), put \(t=26rL_{\mathcal L}\). Neumann perturbation gives \(\|CD^{-1}\|\le(42.2+t)/(1-t)\), and the graph derivative in this norm costs at most \(1/(1-t)\) by correcting the homogeneous lift. Thus wherever the corrected Dirichlet graph lies in the ball,
\[
 L_T\le\sqrt{1+[(42.2+t)/(1-t)]^2}\ L_{\mathcal L}/(1-t)^2 .
\]
This argument accounts for variation of the lifting. It makes no claim of a uniform zero \(b\) in the original coordinates.

| radius | coupled bound before rounding | \(t\) upper | flux upper | \(L_T\) upper | illustrative \(M_{\max}\) |
|---|---:|---:|---:|---:|---:|
| \(10^{-6}\) | 1628.133 | .04234 | 44.110 | 78326 | 7420.48 |
| \(10^{-7}\) | 1628.132 | .004234 | 42.384 | 69614 | 7420.48 |

The script uses the unrounded interval expressions and the order-88 direction estimate for \(1/\sqrt{2L\eta}\). At this ceiling \(2M\eta\) is about \(8.28\,10^{-8}\), within either ball. For rounded assumptions \(L\le1629,\ \eta\le5.58\,10^{-12}\), requiring \(M\le7416\) suffices. **[OPEN]** These are admissibility tests. Neither the exact same-norm inverse nor a proved residual upper bound is available here.

## 5. Ball geometry and area

**[PROVED under §4 and the A15 cell incidence]** The planar chart is the identity plus the planar part of \(V\), so \(\det D\Psi\ge(1-2r)^2\), at least .999996 on the larger ball. For any two points \(x,y\) in a star domain, let \(b=|x-y|/(.48+|x-y|)\). The two homothetic copies of the kernel disk, of radius \(.24b\) about \((1-b)x+bc,(1-b)y+bc\), touch. Going via that point costs at most \(2b(.45+.24)\le2.875|x-y|\). Consequently the planar lower Lipschitz factor is at least \(1-5.75r\). Each face is a graph with slope at most \((p_{\max}+2r)/(1-2r)\), below .110003 and .175003. Its boundary support about the transported fan center is positive by the .24 initial bound, the \(2.8r\) position bound and the \(2r\) derivative bound.

The unit outgoing directions at 24k, 16i and 6d each move by at most \(4r\) by normalization. Pairwise inner products differ from \(-1/3\) by at most \(8r\). In the first \(10^{-4}\) of planar arclength the center edge tangent drifts by at most \(.13(.98)^{-.36}(10^{-4})^{.64}/.64<.00057\) using the .06 tangent condition. Along a face radius the slope changes at most \(.23(10^{-4})^{.64}/.64<.001\) wherever the segment lies inside. More generally go to a boundary arm on the same circular section and then to the tip, at cost in slope below \(.23(2+1.05/.64)(10^{-4})^{.64}<.0024\). Spatial edge directions therefore stay within .007 of their ideal rays after normalization, including the ball perturbation. Their mutual dot products remain below \(-.319\), and the sheet normals stay within .005 of the cone normals. This is a uniform local nondegeneracy estimate.

Here is a global argument that also treats the remote translates. Use the ordinary A15 abstract closed oriented complex on the side-two torus, with each chamber a ball, paired faces, compatible lifts and the standard two sites incident to each sheet. These are topological incidence hypotheses, independent of the embedding we wish to prove.

* On F1 the sites are \(0\) and \((.5,0,1)\) at normal coordinates 0 and \(\sqrt5/2\), both with zero planar projection. The vertex height \((a_k+2b_k)/\sqrt5\) is between .547 and .550. Paths through the fan center and the slope bound put the height in [.448,.649]. Since the planar norm is at most .49, both outward unnormalized supports exceed .39.
* On F2 the sites are \((.5,0,1),(0,1,.5)\) with common planar foot \((1/\sqrt8,0)\) and normal coordinates \(\pm\sqrt{3/8}\) from \(O_2\). The height vanishes at the fan center by odd symmetry, so \(|h|\le.45(.175)\). Distance to the common projected site is below .505 and the unnormalized supports exceed .44.
* On F3 the two sites lie .5 off the mirror. For the planar filling use the center \((0,0,1)\) of the hexagon. The e12 quarter runs in \(y\in[0,b_k]\), with \(|dz/dy|\le\sqrt5(.11)/(2-.11)<.131\) by the mirror equation. Hence \(z<.68\) and the planar support exceeds .27. On e24, \(v\) increases from 6d to 24k. The implicit slope satisfies \(-1.03<du/dv<-.64\) from the F2 frame and .175. Both \(y,z\) decrease, \(-z'>.91,\ |(y',z')|<1.47\). Using \(y\ge b_k>.292,\ z\le1\), the planar support is above .18. The reflected quarters wind once. These margins survive position and tangential changes below \(3\,10^{-6}\), so the perturbed mirror boundary still bounds a star disk.

For F1 and F2 the moved oriented area vector differs by at most \(\sqrt2 z u r+u^2r^2<3\,10^{-6}\), with initial distance to either site below 1. All spatial unit supports therefore exceed .37 throughout the ball. Cone each face from its incident site by \(X\mapsto z_b+t(X-z_b)\), \(0\le t\le1\), on the abstract chamber. The Jacobian has fixed positive sign for \(t>0\) by these supports. Identical boundary images glue this to a continuous piecewise \(C^1\) map of the closed complex to the torus. Its total positive volume counts degree times 8. Pairing the opposite cones on every face, their contributions sum to the site difference dotted with the oriented face area vector divided by three. With the two site distances below 1.12 and 1.23, F1 and F2 areas below .47 and .34, and F3 area below 1.1 by the isoperimetric inequality and perimeter \(4(.60/2+.60)(1+2r)\), this gives
\[
 0<8\deg\le [24(1.12\cdot.47+1.23\cdot.34)+6\cdot1.1]/3<16 .
\]


For precision about injectivity, every fiber is finite. On each closed face radial projection from either site is locally injective even at an arm or corner by positive support and local \(C^1\) extension, hence has finite fibers by compactness. A chamber apex is a single point of its abstract cone, and all lifts have bounded extent. Around any isolated preimage take a small neighborhood whose boundary avoids the target value. Its local degree is positive, since interior cone images approach the value, are open there, and one can choose a nearby regular value avoiding all lower-dimensional strata. All its preimages have positive sign. Thus degree one forces one preimage everywhere. This proves embeddedness of the incidence complex inside the ball without assuming a minimum sampled nonincident distance. If using a different abstract complex one must verify the chamber pairing and orientations anew.

**[PROVED drift estimate]** In specific cell units the two full faces have multiplicity 6 each and the mirror quarter has multiplicity 6. The quarter area variation is bounded by the swept boundary integral since the symmetry cuts have zero normal velocity. With length below 1.01 and displacement at most \(2.8r\),
\[
 |\Delta S_{\rm cell}|\le 6(.77)(\sqrt2 z u r+u^2r^2)
                   +6(1.01)2.8r(1+ur)<30.30r .
\]
The two allowances are \(3.03\,10^{-5}\) and \(3.03\,10^{-6}\). **[CONDITIONAL]** Given the archived center margin .017937 and a root in the ball, the larger ball retains more than .017906. Even \(S_{\rm conf}\le5.29\) would suffice with the stated Kelvin lower bound. Neither the existence of the root nor certification of this center area is implied by the drift inequality alone.

## 6. Deterministic interval enclosure plan

**[OPEN · required to promote the estimates]** Use outward real or complex balls at 169 bits minimum. Accumulate dyadics as exact rational sums from the four limbs, verify hashes, reconstruct the locked analytic frame and coefficients, and increase precision before cancellation consumes the error budget. Mathematical common knots, exact images and endpoint jets must be specified once. Literal machine comparisons in the QD kernel cannot define a smooth function. A suitable reproducible subdivision rule is longest normalized side first, ties in parameter order, left child first, with integer dyadic panel addresses. Reject any unresolved box at the depth limit and record its address. Never replace a failing enclosure by node values.

1. **Curves and weld.** Use the two mirror implicit equations, the axial line and the two F1 equations plus chord coordinate for e48. For each parameter box use a midpoint predictor and parametric interval Newton or Krawczyk inclusion strictly in the unknown box. Check uniqueness and continuation across neighboring boxes, fixed orientation, lower speed, monotonicity of each required projected \(u\), and cutoff plateaux. Solve the same enclosed Jacobian for the first three implicit derivatives. For each weld invert the projected welded \(u\) with another scalar inclusion, evaluate the height discrepancy and differentiate it, including the axial and vertical factors. Verify vanishing of the axial pure trace, differentiability of the zero extensions and parity. Enclose every knot preimage for every incident branch, including shifted and unshifted feet. Split or hull both analytic pieces on a straddling box. Verify shared derivatives through four using the exact ramp endpoint jets.
2. **Tips without sampling gaps.** Below a common radius at most \(10^{-7}\), factor the affine jet and use the locked series in scaled variables \(r^{\nu-1}(\log r)^j\). Bound each positive-power remainder on the entire terminal interval by its endpoint or stationary value \(r=e^{-j/\gamma}\) for exponent \(\gamma>0\). Use differentiated series and the scaled implicit inverse for both arms. The exponent \(\nu_2-1>.64\) leaves a positive excess for the .36 and 1.36 tests. For the derivative of curvature factor \(r^{1.36}\) before evaluation. Prove the disk transfer in §2 on the welded branch. Above the terminal interval use log-radius boxes split at every true break and the clipping radius.
3. **Boundary guards.** Enclose oriented support and squared radius relative to the two fan centers, tangent orientation and its dot product with the chord direction, \(m\), \(k_m,k_n,k_a,k_p\) and the additional absolute curvature bounds. Use \(v,a,j\) for the first three parameter derivatives and \(\kappa'=\sigma[\det(v,j)/|v|^4-3\det(v,a)(v\cdot a)/|v|^6]\). Apply §1's strip proof. Solve the two monotone distance equations on the same radius box. Compute the interior opening by oriented atan2 and compare the unoriented normal-line angle to \(.55\omega\). Test \(5/3,2,\pi/\mu\), the radial speeds and support limits on every box.
4. **Lengths, area and log weights.** Integrate speed and the signed Green area with outward Taylor quadrature on each analytic panel, bounding the remainder by the interval next derivative or using interval range times panel length. Sum lower and upper prefix and suffix lengths independently. Near a tip enclose \(s/r\) from the integrated \(ds/dr\) range, avoiding two intervals containing zero in a quotient. Form \(\rho=s(L-s)/L\) from the two lengths, split at every \(\ell_s,d_e\) switch, and compute the two chain derivatives of \(m,\beta\) as in §1. Apply Faber–Krahn to the area upper endpoints. For contracted residuals also integrate the oriented volume and the surface area including the mirror quarter on these same domains.
5. **Bulk.** Cover caps by the enclosed angular intervals, with exact endpoint rays and the full parity copies. Cover the complement by fan boxes with boundary curves from step 1, splitting at nearest-vertex switches, knot circles and cutoff interfaces or taking the union of all possible analytic cases. Evaluate the Cartesian tensor jets of the original ring graph plus the differentiated weld. Form \(p,H,D^3h,A,DA,b_A,Db_A\) by interval tensor contractions before taking Frobenius norms. Check the slope and every scaled bulk limit, including the two new derivative limits. For the interior residual use Taylor models for the contracted numerator to retain cancellation, square only after contraction, and integrate with the positive fan Jacobian and planar weights. Verify center area and volume by the same boxes. Include analytic terminal radial integrals.
6. **Complete norm.** A way to close the numerical FFT gap is to choose a smooth compact taper, approximate the remaining \(Y\) by a piecewise polynomial matching values and first derivatives, and bound the \(H^{3/2}\) error by its \(H^2\) error from interval-enclosed derivatives through two. Integrate the transform of the polynomial on a finite frequency interval with outward Taylor integration, using moments near zero. The omitted squared Bessel norm at \(|\xi|>K\) is at most \((1+K^2)^{-1/2}\|Y_{\rm poly}\|_{H^2}^2\). Add the analytic taper error in norm. For the physical integral split at the clipping points and use interval divided differences with the full diagonal derivative on each smooth panel. Bound corner boxes crossing a clip by the larger one-sided derivative and integrate both cross triangles. Enclose far tails by the half-order multiplier and the differentiated analytic bounds. Repeat P3-A and §4 comparisons with the resulting continuum constants.

**[OPEN]** The work remaining is a proof-producing interval evaluation of these steps and a same-coordinate inverse bound. Reporting an unconditional Newton pass, or treating the measured ceiling as a bound on the inverse itself, would exceed the evidence.
