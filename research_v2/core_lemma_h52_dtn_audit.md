# Below the first nonrigid root — a proof and obstruction audit

16 December 2026 · Fixed period 2, eight labelled chambers · D31 and D32

## Decision

| Claim | Verdict |
|---|---|
| H1, material CMC and angle map | **[PROVED]** in broken-edge \(H^{5/2}\) and affine-augmented \(K^3_{3/2}\), with different trace spaces. Ordinary \(K^2_{3/2}\) fails. |
| H1, single-face elimination | **[PROVED]** locally at an admissible Dirichlet solution, including the derivative in a vertex direction. **[OPEN]** validated radii at the supplied data. |
| H2, endpoint projection and index | **[PROVED]** rank five before restriction, also five in total after restriction over the three representatives. Both corrected coupled realizations and their Schur complements have index zero under the center hypotheses below. **[OPEN]** triviality of the global kernel. |
| H3, local constants | **[PROVED]** sharp Cartesian order-three homogeneous norm \(3.70424827\) (rounded), sharp norm with angle data and built-in incidence \(9.57710291\) (pilot ray units) or \(10.55663694\) (log units). The intrinsic skeleton inverse alone costs \(4.80651235\) in log units. |
| H3, continuum certification | **[OBSTRUCTED]** a finite matrix alone cannot enclose this DtN in operator norm with vanishing error. **[CONDITIONAL]** cap thresholds and a two-sided test of the remaining global problem are given below. **[OPEN]** a useful certified radius for the conforming center and its global inverse. |
| H4 | **[PROVED]** qualitative leading expansion with possibly zero coefficients under the exact geometric equations below. **[OBSTRUCTED]** automatic nonvanishing, all-order corner smoothness from symmetry, or a quantitative B/C certificate from the existence norm. |
| H5 | **[PROVED]** symmetric minimization gives stationarity under the stated volume hypothesis. **[OBSTRUCTED]** the direct deductions of regularity and WP topology. **[OPEN]** an isolated variational construction. |

**Recommendation.** Enforce incidence as a domain condition, use the full faces, and validate the strong system with a skeleton Schur complement for the high frequencies. Price the two Dirichlet solves and the compact remainder before committing to a large matrix. Keep the affine modes and pressure border. Reconstruct once, with exact incidence, before computing the center residual. The result here is an operator analysis, not a certificate of Goal A.

The internal references are [D31](../docs/debates/D31_clean_slate_wp_existence.md), [D32](../docs/debates/D32_informed_wp_existence.md), [P1 §§1–3,7–9](../paper3/pilot_Lstar/P1_operator_boundary_index_proof.md), [P2 §5](../paper3/pilot_Lstar/P2_simpler_architecture_and_salvage_audit.md) and [P4 §§2–3](../paper3/pilot_Lstar/P4_boundary_lift_H_matrix_and_bounds.md). I use their geometrical conventions where specified. No earlier inverse or release claim is assumed.

## 1. H1 — the correct domain and the material equation

### 1.1 [PROVED] Which angle matters

Write \(\alpha=\arccos(-1/3)\), \(t=\pi/\alpha=1.644267771536\ldots\), \(n=2t-1\). Then
\[
 \sin(3\alpha/2)=\sqrt6/9,\qquad \cos(3\alpha/2)=-5/(3\sqrt3).
\]
These follow by the half-angle and addition formulas. Five copies of \(\alpha\) sum to more than \(3\pi\). **A straight Euclidean pentagon with the five specified angles does not exist.** Orthogonal projection of an intrinsic sector need not preserve its angle either. The angle relevant to the linearized graph equation is computed in the frozen first fundamental form. If the embedding differential at the tip is \(B\), the metric is \(B^TB\), so the two reference rays acquire exactly the angle between their spatial images. The vertical graph linearization has the same principal metric up to a positive scalar. One can use a genuine convex polygon as parameter domain and a nonidentity base map, or smooth curvilinear sides with angular charts. Ordinary flat Laplacian tests on that parameter domain use its own angles.

**Center hypotheses for the index and local inversions.** Use a conforming reference, uniformly transverse graph projections and regular boundary parametrizations. Use distinct rays with the prescribed tetrahedral first jets, and triples with cyclic normal directions enclosing zero strictly in their convex hull (near balance suffices). Require the charts and coefficients smooth enough on compact regular patches for order three, with convergence to the linear model on unit shells at rate \(O(a^\delta)\), including scaled derivatives through the orders used, for some \(\delta>0\). For example spatial maps equal to affine maps plus \(O_c(r^{1+\delta})\) through order four suffice. Here \(O_c\) bounds the corresponding derivatives after scaling. For the scalar zero-Dirichlet index one only needs frozen angles \(<2\pi/3\) on this line. The properties persist as Fredholm conclusions on an open neighborhood in operator norm. Analyticity itself needs much less regularity. These hypotheses describe an attainable class of centers, not a claim that the archived gapped surface already satisfies them. One construction uses smooth patch approximations with exact shared skeleton, affine tips and compatible lifts. Convergence alone gives no quantitative Newton test.

### 1.2 [PROVED] Sobolev constants, endpoint jets and extensions

Use restriction Bessel norms on planar domains, unitary Fourier transform, weight \(\langle\xi\rangle^s\). With this convention one explicit product constant is
\[
 \|ab\|_{H^{1/2}}\le
 \big(2^{3/2}/\sqrt{2\pi}\big)^{1/3}
 \big(1/\sqrt{2\pi}\big)^{2/3}
 \|a\|_{H^{3/2}}\|b\|_{H^{1/2}} .
\]
Indeed \(\|\widehat a\|_1\le\sqrt{2\pi}\|a\|_{3/2}\) by radial integration. The \(L^2\) multiplier bound follows by inversion. For the \(H^{3/2}\) algebra use \(\langle\xi\rangle^{3/2}\le\sqrt2(\langle\eta\rangle^{3/2}+\langle\xi-\eta\rangle^{3/2})\) and Young. Interpolate the fixed multiplier on the whole plane at \(1/3\), then take infima over both extensions. The constant is \(1/\sqrt\pi\). It is independent of the angle in this norm. A code using intrinsic or element norms owes its own norm conversions. In particular an unrestricted sum of element seminorms misses cross-element differences. Fourier inversion with \(\min(2,|\xi||x-y|)\) in the same estimate gives the \(1/2\)-Hölder estimate on gradients.

Use **one trace per full open side**, with its two endpoint values. \(H^2_{\rm comp}\) means \(H^2\) in each regular parameter and agreement of limiting values at a common tip. Do not match the first derivatives of different sides. The two one-sided first derivatives uniquely specify a planar gradient because the two rays span the plane. This works componentwise for a vector map. The \(H^1\) normal or angle traces are also broken. In general a normal derivative along a kink is discontinuous. On an artificial symmetry cut first extend by the correct parity and take the full norm. In particular an odd \(H^{1/2}\) forcing across a regular seam does have a critical cross-term. This seam condition disappears from the list of physical corner constraints when using full faces.

Here is a constructive trace and weight argument. On successive shells of radius \(a=2^{-j}a_0\), use enlarged unit domains, a smooth partition with uniformly bounded rescaled derivatives and bounded overlap. Use \(K^m_b\) for the space with squared norm \(\sum_a a^{-2b}\|u(a\,\cdot)\|_{H^m}^2\) on these shells. A second-order right side uses \(b-2\), a flux \(b-1\), a value \(b\), with trace orders decreased by \(1/2\) per ordinary trace. Include ordinary norms elsewhere. Finite orientation changes and affine maps of individual wedges are harmless. At \(b=3/2\) the following are norm equivalences on straight sectors after localization.
\[
\begin{array}{c|c}
 H^{5/2} & \text{cutoff affine Taylor jet}\ \oplus K^{5/2}_{3/2}\\
 H^{1/2} & K^{1/2}_{-1/2}\\
 H^2(e)& \text{cutoff value and slope}\ \oplus K^2_{3/2}(e)\\
 H^1(e)& \text{cutoff value}\ \oplus K^1_{1/2}(e).
\end{array}
\]
For the fractional interior assertion, the extra low moment is \(\int |f|^2/r\). Subtract each shell mean \(m_j\). Fractional Poincaré on neighboring shells bounds both the fluctuations with this weight and \(\sum a|m_j-m_{j+1}|^2\) by the ordinary seminorm (use the double integral and the diameter). Summing the differences to obtain \(a^{1/2}m_j\) costs the summable convolution \(2^{-k/2}\) and an outer mean. Conversely distant shell pairs cost at most \(C\int |f|^2/r\) by integrating the kernel outside distance comparable to \(r\). Apply this to \(D^2u\). The lower moments follow successively by radial Hardy
\[
 \int_0^R |v|^2r^{-1-2b}\,dr\le b^{-2}\int_0^R |v'|^2r^{1-2b}\,dr,\quad b>0,\quad v(0)=0,
\]
first with \(b=1/2\), then \(3/2\), on smooth functions after jet subtraction and then by density. The edge statements follow directly from the same inequality. The local intrinsic and restriction norms used here are equivalent by extension on Lipschitz sectors, or by flattening a straight wedge linearly to a quadrant and using order-matched finite reflections. In the latter construction across \(x=0\) use \(\sum_{j=1}^3 c_j u(-jx,y)\), \(\sum c_j(-j)^k=1\) for \(k=0,1,2\). For each second derivative the corresponding coefficients sum to one, so the cross-half-space fractional differences reduce to ordinary ones by a change of variables. Iterate in the other coordinate.

Lift the affine jets first by cutoffs. Lift the residual separately on each shell and side in a strip of depth a fixed small fraction of the shell radius. In unit coordinates take the Fourier multiplier \(e^{-d\langle\xi\rangle}\) in inward depth \(d\), with lateral and depth cutoffs preserving the trace on its support. Integrating each derivative in \(d\) gives bounded \(H^{m-1/2}\to H^m\) for \(m=2,3\), hence \(m=5/2\) by interpolation. Sum by the shell argument. An extra term \(d e^{-d\langle\xi\rangle}\) gives a prescribed derivative with zero value. This proves surjectivity and a bounded linear right inverse. Symmetrize by finite group averaging. The construction also works at \(m=3\) in the weighted norms, **with \(K^{5/2}_{3/2}\) side remainders** and \(K^{3/2}_{1/2}\) flux remainders. The weight does not buy the missing half derivative on a compact subarc.

For each face use a fixed edge parameter, a smooth transverse frame and prescribed interpolants of the longitudinal endpoint shifts. Profile remainders have zero value at endpoints, and the derivative there is free in the transverse plane. Use symmetry-related copies of the same physical displacement. The axial edge still changes length. The map \(\Psi=\Psi_0+E(\pi\,\delta\Gamma)\) is affine in these coordinates, and \(\tilde h\) has boundary values given by the fixed vertical projection of \(\Gamma-O\). Small \(C^1\) perturbations remain injective by a lower Lipschitz bound on \(\Psi_0\) and an upper Lipschitz bound on the increment (use whole-space extension). One must supply these bounds in a verified ball. Using a moving Frenet frame or reparametrizing every trial curve to arclength inside the nonlinear map would require a separate regularity proof.

### 1.3 [PROVED] No hidden endpoint condition for Dirichlet data

On a bounded straight polygon with all openings strictly below \(2\pi/3\),
\[
 -\Delta:H^{5/2}\cap H^1_0\longrightarrow H^{1/2}
\]
is an isomorphism. To see the surjectivity step explicitly, start with the energy solution and localize at a vertex. With \(x=\log r\) the equation becomes \(-(\partial_x^2+\partial_\theta^2)u=r^2 f\) plus cutoff commutators away from the vertex. On the line \(b\) solve by Fourier transformation of \(e^{-bx}u\), dividing the angular sine components by \((j\pi/\omega)^2-(b+i\xi)^2\). For \(0\le b\le 3/2\) the real part is bounded below by a positive multiple of \(1+\xi^2+(j\pi/\omega)^2\). This gives \(L^2\to H^2\). Differentiate tangentially in \(x\) and recover \(u_{\theta\theta\theta}\) from the ODE for the broken \(H^1\to H^3\) estimate. Interpolation gives \(H^{1/2}\to H^{5/2}\) with **no** sine-series weight on the derivative of the forcing. A common localized forcing on the two lines gives the same energy solution since no exponential of the homogeneous ODE intervenes. Equivalently subtract the solutions and test each mode at both ends of the cylinder. Energy implies the zero-line \(L^2\) condition by angular Poincaré. Regular-side estimates follow by whole-space extension of the forcing, solving a shifted full-plane equation and subtracting a Poisson trace lift, with localization and the lower-order term treated by regularity at order two first. Uniqueness follows by energy. Nonzero values reduce by §1.2. For example even \(f=1\) is allowed, despite its odd reflection across a straight side failing \(H^{1/2}\).

For smooth-off-tip graph centers as above the vertical derivative in physical planar coordinates is, up to sign,
\[
 -\operatorname{div}(A\nabla v),\qquad A=I/W-pp^T/W^3,\quad p=\nabla h,\quad W=(1+|p|^2)^{1/2}.
\]
It has eigenvalues \(W^{-1},W^{-3}\). Pullback in the weak equation includes the positive Jacobian and inverse Jacobians. In particular no potential estimate is needed. The same strong Dirichlet isomorphism holds in the weighted order-three spaces with affine jets (zero for zero Dirichlet on both rays). For completeness, the extension from constant coefficients uses the local inverse on the line just proved. On a sufficiently small cap multiply the difference by a fixed translated log cutoff, extending by zero to the cylinder. Its norm \(H^m\to H^{m-2}\) in conjugated coordinates is \(O(a_0^\delta)\) by the scaled derivative hypothesis, also on the zero line. Invert by Neumann on both lines. Ordinary annulus regularity puts the cutoff commutators in both spaces. Agreement follows term by term as for the constant operator, first bringing the energy solution to order two on the zero line by local scaled energy-to-\(H^2\) estimates and summation, then to order \(m\) there. This proves the claimed strong inverse. In particular a graph Dirichlet solution, if obtained, is unique among bounded-slope graphs with that boundary by strict monotonicity of \(p/W\). Positivity alone supplies no nonlinear existence radius.

### 1.4 [PROVED] Exact differentiation

Put \(P=D\Psi\) with physical row index, \(Q=P^{-1}\), \(u=\tilde h\),
\[
 p=P^{-T}Du,\quad B=Q A(p)Q^T,\quad C_{ab}=u_{ab}-p_j\Psi^j_{ab}.
\]
With the choice of sign giving positive divergence, \(H=B:C\) denotes twice mean curvature. For a variation \((v,V)\),
\[
 \dot Q=-Q(DV)Q,\quad
 \dot p=P^{-T}(Dv-DV^Tp),\quad
 \dot B=\dot Q A Q^T+Q DA(p)[\dot p]Q^T+QA\dot Q^T,
\]
\[
 \dot H=\dot B:C+B:(D^2v-\dot p_jD^2\Psi^j-p_jD^2 V^j).
\]
The normal is \((N_0-Ep)/W\) with \(E\) the planar orthonormal basis. The pressure forcing is constant, or a first-jet Jacobian times a constant in a density formulation. All derivatives of the displayed nondivergence expression have **at most one second-jet factor**. In particular \(D^2V\,D^2u\) is absent. At order three one additional spatial derivative can produce two second derivatives on a unit shell, controlled there by \(H^1\hookrightarrow L^4\) twice. No third derivative of the center is needed for the unweighted material formula. Angle rows use only first traces and analytic functions of nondegenerate frames. Area and volume use smooth finite-dimensional expressions in positions and first derivatives, with consistent lifts or a swept-volume formula on the torus.

The algebra in §1.2, inversion about an invertible first jet and the convergent power series for the square root give local real analyticity (smooth composition gives membership of the base inverse, also obtainable by local constant approximation and cutoff). For the weighted case subtract the affine part. The unit-shell \(H^2\) norm of the slope remainder is \(a^{1/2}\) times an \(\ell^2\) sequence. Use the unit-shell algebra and its trace followed by the shell sum. Constant pressure belongs at \(b<2\), and linear flux in radius belongs at \(b-1<1\), removing D31's pressure objection. A rigid shift extended constantly at a tip has \(DV=D^2V=0\) there. More generally the displayed derivative maps the stated spaces continuously. Differentiating an Eulerian translate of a fixed \(r^t\) gives degree \(t-1\), which would fail the domain test. The unknown here is solved in material coordinates. The analytic implicit function theorem gives the asserted analytic Dirichlet solution map **at a solution**, or after a validated correction of the approximate interior equation. Its normal output is analytic into broken \(H^1\). A nonzero residual center can first be treated by adding a right-side parameter. Reaching zero requires a radius bound.

**[OBSTRUCTED] Space shortcuts.** In \(K^2\) the regular two-dimensional patches still have \(H^1\) slopes. For example a cutoff of \(x_1\log\log(e^2/|x|)\) at an interior point has square-integrable second derivatives and unbounded gradient. Arbitrarily small multiples can destroy chart admissibility. For \(H^{2+s}\), \(0<s<t-1\), the line is \(1+s\), traces \(H^{3/2+s},H^{1/2+s}\). For \(W^{2,p}\), \(2<p<2/(2-t)\), the line is \(2-2/p\), traces \(W^{2-1/p,p},W^{1-1/p,p}\). The material product argument works in both. The Hilbert line avoids an additional multiplier theorem. Bare \(K^3_{3/2}\) excludes constants and affine functions, and cannot describe the claimed movable vertices.


## 2. H2 — constraints, symmetry and index

### 2.1 [PROVED] Endpoint maps

Let \(r_i\) be outgoing unit rays, \(g_{ij}=r_i\cdot r_j\). The angle on ray \(i\) between the projections of \(r_j,r_k\) has cosine
\[
 C_{i;jk}=\frac{g_{jk}-g_{ij}g_{ik}}{\sqrt{1-g_{ij}^2}\sqrt{1-g_{ik}^2}},\qquad
 dC_{i;jk}=\tfrac98(dg_{jk}+\tfrac12 dg_{ij}+\tfrac12 dg_{ik})
\]
at the regular star for the second formula. In a single triangle of indices the three rows have diagonal 1 and off-diagonal \(1/2\) after permutation and rescaling, hence are invertible. All six Gram variations are detected. Of the three cyclic angular gaps on each ray only two are independent, since they sum to \(2\pi\) and cosine has nonzero derivative there. The signed conormal sum in transverse coordinates is equivalent at zero by the rank-two map taking three infinitesimal planar rotations to the variation of the sum, with common rotations its kernel.

Write \(R=[r_1,\ldots,r_4]\). A zero Gram derivative forces \(\dot R\ker R=0\) since \(R^T\) is injective. Thus \(\dot R=LR\) and \(L+L^T=0\). The kernel on directions is exactly the rotations. The Gram rank is \(8-3=5\), also seen from the single relation \(\sum_{i<j}dg_{ij}=0\). Vertex translation changes none of the angles.

| stabilizer | position | ray directions | total affine jets | axial rotations | independent raw angle coordinates before endpoint projection | endpoint rank | discarded |
|---|---:|---:|---:|---:|---:|---:|---:|
| trivial | 3 | 8 | 11 | 3 | 8 | 5 | 3 |
| `16i`, \(C_3\) | 1 | 2 | 3 | 1 | 2 | 1 | 1 |
| `24k`, \(C_s\) | 2 | 4 | 6 | 1 | 4 | 3 | 1 |
| `6d`, \(D_{2d}\) | 0 | 1 | 1 | 0 | 1 | 1 | 0 |
| sum over representatives | 3 | 7 | 10 | 2 | 7 | 5 | 2 |

These are geometric directions. Arbitrary radial speeds of the four parametrizations would add one scalar per ray orbit (4, 2, 3, 1 respectively) and create gauge kernels if not fixed. The ray and raw force modules are both \(\bigoplus_i r_i^\perp\), using polar conormals for the latter. At \(C_3\) the fixed ray has no transverse invariant and the other three give a free two-vector. A mirror fixes two rays and exchanges two, giving \(1+1+2\). \(D_{2d}\) is transitive with reflection stabilizer, giving one. Rotations transform by \(\det(Q)Q\). The numbers were checked independently by exact SymPy ranks. To reproduce, use the four columns of signs with product \(+1\) in a \(3\times4\) matrix \(S\). For a permutation \(p\) set \(Q_p=S_pS^T/4\) and \(\Pi=\operatorname{diag}(I-s_i s_i^T/3)\sum_{p\in H}(P_p\otimes Q_p)\), where \(P_pe_i=e_{p(i)}\). Take successively the identity, the subgroup generated by (234), the one generated by (12), and all permutations preserving the unordered partition \(12|34\). The ranks of \(\Pi,Dg\Pi,DC\Pi\) are \((8,5,5),(2,1,1),(4,3,3),(1,1,1)\). Unnormalized \(s_i\) may be used in \(Dg\) up to a common factor.

Choose fixed residual frames and a projection onto the tangent image at the regular star. Split the edge target by a bounded endpoint evaluation and a smooth right inverse \(J\) equal to the desired vectors at the endpoints. Replace \(y\) by \(y-J(I-P)\operatorname{ev}y\). This keeps the entire zero-endpoint remainder. In the weighted target the endpoint component is its explicit constant summand. On a slice transverse to rotations the projected angle map has invertible derivative. The ordinary local inverse theorem, or its restriction to each fixed slice by averaging the splitting, gives a unique zero there. Rotating the regular star gives actual zeros, so the implicit-function description over the rotation variables yields only such zeros even in fixed residual coordinates. Thus zero projected residual **alone** recovers the raw residual locally. If the full open-edge errors already vanish this also follows by continuity. The image is generally curved, so imposing a linear endpoint identity on the *raw nonlinear* output without projection is unjustified.

### 2.2 [PROVED] Link reduction used below

Orient the six sectors by ordered pairs of rays using normals proportional to \(r_i\times r_j\). At each end change the scalar sign to use the normal pointing according to the outgoing ray first. Value triples sum to zero, and signed outward derivatives lie in the common line of equal components. On the twelve directed ends let \(P\) subtract the mean at each ray, \(M=\operatorname{ran}P\), and \(Jv_{ij}=-v_{ji}\). Thus allowed values lie in \(M\), and natural data are \(P\partial_\eta u\) in these signs. \(J\) is an orthogonal involution. The compression \(C=PJ|_M\) has eigenvalues \(1,-1,-1/3\). Indeed \((I-P)J\) on row constants is minus the normalized adjacency matrix of \(K_4\), with eigenvalues \(-1,1/3,1/3,1/3\). The off-diagonal block of \(J^2=I\) pairs the three \(1/3\) directions to \(-1/3\). The remaining intersections with the \(+1,-1\) eigenspaces have dimensions 3 and 2 (skew arrays of row sum zero and symmetric off-diagonal arrays of row sum zero).

For \(\sin(z\alpha)\ne0\) the angular solution of \(u''+z^2u=0\) with values \(v\in M\) has flux
\[
 S(z)v=\frac{z}{\sin(z\alpha)}(\cos(z\alpha)I-C)v.                     \tag{1}
\]
The reduced link can equally be computed without oriented signs on the full star by the half-links in P1 §7. With \(h=\alpha/2\), \(c=\cos(z\alpha),s=\sin(z\alpha)\), their positive-root factors are
\[
 \mathrm{24k}\colon s\sin(zh)(3c+1),\quad
 \mathrm{6d}\colon \cos(zh),\quad \mathrm{16i}\colon -(1-c)(1+3c).
\]
Indeed at the mirror star one has three Neumann arms of lengths \(\alpha,\alpha,h\), value sum zero at the node and equal outward derivatives. At the dihedral star the arm is ND of length \(h\). At the cyclic star the first interval returns to the node with reversed incidence sign, and the second ends at the axis with zero value. Solving by sines and cosines, including the exceptional sine zeros, gives the geometric multiplicities
\[
\begin{array}{c|rrrr}
 &0&1&t&n\\\hline
 24k&2&1&1&1\\
 6d&0&0&1&0\\
 16i&1&1&0&1
\end{array}
\]
and no other positive roots below \(2t\). Integration by parts identifies the angular operator with the nonnegative self-adjoint operator of \(\int |u'|^2\) on allowed values. Compactness of the form embedding gives a complete orthonormal basis. Its scalar radial equations have no complex roots, a length-two constant/log chain at zero and simple radial roots at positive frequencies. The zero angular modes are precisely normal projections of translations and the linear modes are rotations by the dimensions and explicit fields. Neither a pressure mode at 2 nor a Jordan chain at 1 exists.

### 2.3 [PROVED] Index transfer with a material chart

Here and below the index is that of the derivative. The coupled domain consists of compatible edge variables, zero-Dirichlet height increments after their lift, and pressure. Alternatively impose shared boundary positions directly. Normalize angle rows by smooth local differences of the three cyclic angles, or by smoothly equivalent coordinates with the same principal action. In the unbalanced case take the angles between pairs of actual conormals. At a mirror use the one angle in the mirror reduction. Use a full equivariant space or an isometric set of representatives with full parity norms.

**Step 1, zero jets.** Remove the ten affine jets, and take zero-endpoint flux data. At each tip the remaining domain is the clamped \(K^m_b\) realization with \(b=3/2\), \(m=5/2\) or 3. On this space only, change variables from a material velocity \(V_i\) to \(f_i=N_i\cdot V_i\). On open edges the traces are \(f_i=N_i\cdot w\) for a common transverse motion \(w\) in the chosen gauge. This is a bounded isomorphism onto a rank-two subspace \(L(s)\) since two normals span the transverse plane and the gauge is transverse. In signed coordinates its annihilator is spanned by a positive vector. Mirrors reduce to a free value and the axis to zero. Recover \(w\), apply the same extension of its planar projections, then solve for the vertical component using \(N_i\cdot N_{0i}\ne0\). Boundedness in both directions follows by unit-shell multiplication and the trace lift. This argument **does not multiply a nonzero translation by a rough normal in the strong space**.

In these variables the principal interior operator is the metric Laplacian, and the principal angle operator takes differences of signed unit conormal derivatives. Indeed the principal normal variation is \(-\nabla_\Sigma f\). Components along the edge tangent drop out on differentiating the mutual dot products. Each angle variation is a difference of rotations in the transverse plane. Remaining terms use curvature times the tangential velocity on the edge, and \(|A|^2 f\) and tangential transport of curvature in the interior. From the center assumptions their coefficients in scaled coordinates vanish at least as \(a^\delta\) or \(a^{2\delta}\) after multiplying by \(a,a^2\) respectively. They are compact by truncating the tips, using lower differential order and Rellich on compact patches, and taking a norm limit. This includes terms with the bounded extension of \(w\). The leading coefficient differences require a separate localization argument.

**Step 2, comparison index.** Homotope the projected derivative constraints to the natural projection onto \(L(s)\), keeping values in \(L(s)\). In signed coordinates the killed line moves between the vector of ones and the positive annihilator of \(L(s)\), by convex interpolation. Identify each quotient with \(L(s)\) along that line. On flattening each sheet in intrinsic coordinates at an edge, the decaying homogeneous solution has unit conormal derivative \(|\xi|v_i\) in common arclength. The projection is invertible on \(L(s)\) throughout. The limiting tip conditions are unchanged. Next freeze the metric to the cone and \(L\) to the balanced space in smaller tip neighborhoods. One may interpolate positive metrics in the same coordinates, using edge densities in the natural rows, and interpolate the positive annihilators. Identify varying trace spaces by projecting along the common line and extending the trace difference. All limiting pencils stay fixed. Add a positive mass supported away from the tips, positive on a patch in every sheet, at the comparison end.

Here are details behind Fredholm continuity. In a tip chart the clamped full-cylinder problem has a bounded inverse by the angular argument of §1.3 with §2.2 and an independent flux lift. For the latter use the derivative lift in §1.2 in log strips, zero value, outward derivative the requested projected vector. Recover the third angular derivative by the equation, then interpolate for fractional order. In regular boundary patches the constant problem reduces by a constant change of components to Dirichlet and Neumann half-planes, since the allowed space and killed line are complementary. A shifted equation removes the zero-frequency difficulty. The full-plane Fourier solve and decaying Poisson lifts give the two endpoint estimates. Localize with nested cutoffs, the same scalar on every incident trace, radially constant in angle on tips. On sufficiently small regular patches scaled coefficient differences are small by continuity with bounded rescaled derivatives. On the end they are \(O(a_0^\delta)\). In both cases a cutoff extension of the differences gives actual chart inverses by Neumann. A partition and larger cutoffs now give left and right regularizers modulo lower-order commutators supported on regular compact pieces, compact by Rellich including trace loss. Varying trace value subspaces can first be straightened by a matrix on the three half-strips extended constantly in depth near the boundary, or by the value-lift isomorphism on the tip. In the latter case the deviation from the identity is small at the end. Local inverses with pointwise incidence are patched on the original spaces. Thus index is constant, including on the finite-group invariant realization by equivariant cutoffs or averaging regularizers.

At the comparison end the energy form is coercive by the mass patches, connectedness on each sheet and compactness (a zero-gradient limit would be constant and vanish on its patch). An energy solution exists uniquely for the strong data. Near a tip remove a flux lift and localize. The forcing is in the positive-line space. Solving on that line and subtracting from the energy solution leaves a homogeneous expansion on the end. Energy excludes logs and negative powers. The only nondecaying or too slowly decaying terms are the constant and linear modes. To justify the remainder, cut once more at a regular cross-section. The positive modes above the line have coefficients multiplied by exponentially decaying factors on a smaller cap, so every fixed polynomial factor from differentiating their series is summable by the spectral gap. Conversely all five invariant cutoff modes lie in the augmented domain with regular annular forcing. Thus adding those five modes to the clamped domain makes the comparison an isomorphism onto the zero-endpoint target. Its clamped index is **−5**. The scalar pressure column and volume equation have not yet been counted.

**Step 3, restore the variables.** The material map on the ten omitted jets is bounded by §1.4. The projected endpoint output has dimension five. Adding pressure and volume contributes \(+1-1\). Therefore the exact coupled index is
\[
                 -5+10-5+1-1=0.                                    \tag{2}
\]
With seven raw endpoints the index would be \(-2\). Equivalently one can solve the five independent nonlinear endpoint constraints by the local slice and work with five rigid jets and zero-endpoint data. The choice matters to actual conditioning. The single-face Dirichlet derivative is an isomorphism by §1.3. Block triangular elimination preserves the index, so the \(H^2_{\rm comp}\to H^1_{\rm proj}\) skeleton with its scalar border also has index zero. The weighted skeleton uses **different** orders as in §1.2. At a corrected Dirichlet center the same proof applies if it satisfies the hypotheses or lies in the open Fredholm neighborhood. The index eliminates any *net* missing compatibility count. It does not exclude equal nonzero kernel and cokernel dimensions.


## 3. H3 — sharp local costs and what a computer proof would need

### 3.1 [PROVED] Exact skeleton symbol on the complete ends

Use \(x=\log r\), \(z=m_0+i\xi\) with \(m_0=3/2\), \(X=\xi^2,\ \lambda=\sqrt{1+X}\). Remove \(r^{m_0}\) on fields and \(r^{m_0-1}\) on fluxes. In the orthogonal signed coordinates of (1), with value-to-flux Sobolev orders \(s\to s-1\), log Fourier weights \(\lambda^s,\lambda^{s-1}\), one has
\[
 \|S^{-1}\|=\frac{\tan(m_0 h)}{m_0}=4.8065123467\ldots,\qquad
 \|S\|=m_0\tan(m_0 h)=10.8146527802\ldots .                         \tag{3}
\]
For the forward bound the worst scalar \(c\in[-1,1]\) in (1) is \(+1\) since \(\Re\cos(z\alpha)<0\). The ratio \(|\tan(zh)|^2=(\cosh(\alpha\xi)-C_0)/(\cosh(\alpha\xi)+C_0)\), \(C_0=\cos(m_0\alpha)\), decreases with \(X\), as does \(|z|/\lambda\). The \(+1\) channel occurs by the constant mode. For the inverse, for \(c=1\) the cotangent ratio is at most one, and for \(-1/3\) the ratio \(|\sin(z\alpha)/(\cos(z\alpha)+1/3)|\le 1/(|C_0|-1/3)\). For \(-1\), put \(y=\cosh(\alpha\xi)\), \(d=-C_0\). The squared ratio is \((1+X)(y+d)/((m_0^2+X)(y-d))\). To compare to its value at zero, expand
\[
 (m_0^2+X)(y-d)(1+d)-m_0^2(1+X)(y+d)(1-d)
 =2m_0^2d(y-1)+X[(1+d-m_0^2(1-d))(y-1)-(m_0^2-1)(1-d^2)].
\]
Use \(y-1\ge\alpha^2X/2\). The \(-1\) channel occurs at `6d`. Long log cutoffs approach both suprema. Formula (3) is a cone norm after subtracting the jets. Conversion to actual profile units, global gluing and the finite border cost extra.

### 3.2 [PROVED] Exact Cartesian \(K^3_{3/2}\) model with arbitrary interior and angle data

This calculation uses the P1 Cartesian Frobenius norm of orders 0 through 3 and its order-one interior norm, with **unclipped** powers as in P4 §2. The incidence is exact in the domain, so there is no value residual. The natural data are in orthogonal flux coordinates. The same global maximum holds for P1's divided mirror and \(A\)-triple coordinates, since \(AA^T=(3/2)I\) only increases the cost of triple data and `6d` needs just the mirror. Unfolding the half-links multiplies all squared norms for a representative by the same multiplicity. Let \(k\) be the **squared** natural Fourier weight. I use the following two conventions.
\[
 k_{\log}=(1+X)^{3/2},\quad
 k_{\rm ray}=1+(1/4+X)(1+|\xi|\coth(\pi|\xi|)-1/\pi).
\]
The latter follows from P4's half-difference kernel in log arclength, with derivative multiplier \(z-1\). Its value at zero is \(5/4\). Both satisfy \(k\ge\max(k(0),|\xi|^3)\).

| complete cone realization | sharp norm enclosure |
|---|---:|
| homogeneous angles | \((3.70424826,3.70424828)\) |
| arbitrary angles, log data | \((10.55663694,10.55663695)\) |
| arbitrary angles, P1 ray data | \((9.57710290,9.57710292)\) |

The exact expressions follow. The nonhomogeneous calculation below reduces the problem to one scalar equation, including its infinite tail. The jump from homogeneous to nonhomogeneous is substantial even when the incidence gap is zero.

**Fiber norm.** Write \(U=|z|^2,\ B=|z-1|^2=|z-2|^2,\ w=1+B,\ F=u''+z^2u\) with angular derivatives. For a fiber \(u\) the squared output is
\[
 a_0\|u\|^2+a_1\|u'\|^2+a_2\|u''+zu\|^2+\|u'''+(3z-2)u'\|^2,
\quad
 a_0=1+U+UB(1+B),\quad a_1=1+2B+3B^2,\quad a_2=1+3B .
\]
The squared input is \(w\|F\|^2+\|F'\|^2+k\|g\|^2\) for prescribed projected outward derivative \(g\). These formulas follow by differentiating the orthonormal polar frame, as in P2. In particular the \(F'\) norm is broken.

**Homogeneous inverse.** On the \(t\) mode and its odd multiples in the \(-1\) channel the squared ratios are
\[
 d_V=\frac{D_V}{(w+V)S_V},\quad
 S_V=(V-m_0^2)^2+2(V+m_0^2)X+X^2,\quad
 D_V=V^3-13V^2/4+43V/16+505/64+
 (3V^2+7V/2+211/16)X+(3V+27/4)X^2+X^3.
\]
Here \(V\) is the squared angular frequency. The sharp squared homogeneous norm is \(d_{t^2}(0)\). The \(t\) projection splits orthogonally even on broken forcing because its angular derivative vanishes at physical ends. At an odd seam use the unfolded integral. For \(V=t^2\) cross multiplication against \(d_V(0)\) gives zero constant coefficient and positive remaining coefficients. For the complement I used P2 §5's polynomial bound \(6.5+1/(1-.45)<8.319\), verified again by invoking the read-only `flat("1.5",3,"3.7","6.5",".45","3.7042483")` in [verify_p2_alternatives.py](../paper3/pilot_Lstar/verify_p2_alternatives.py) at 169 bits. Its argument splits off the \(n\) projection by the mean of its angular eigenfunction, bounds the rest by positive coefficients at \(0,1,4t^2+Y\), \(Y\ge0\), and pays for the broken \(F'\) term separately. A sine spectral forcing norm on all channels would give a different operator.

**Decoupling.** Represent a function on the six intervals by its twelve directed copies \(f(\theta)\), with \(f(\alpha-\theta)=Jf(\theta)\) and half the doubled integral. For an eigenvector \(v\) of \(C\), the span of \(v,Jv\) is invariant under \(P,J\). Orthogonal eigenvectors give orthogonal spans, including their derivative norms. Complete with the orthogonal complement. For \(c=-1\) one has \(Jv=-v\). Thus this block is precisely a scalar arm \(0\le\theta\le h\) with Neumann datum at 0, Dirichlet at \(h\), odd extension across \(h\). Its forcing has zero trace at \(h\) because the original function is an uncut interval there. This decoupling commutes with the stabilizers. In particular the ND block is realized by the `6d` half-link.

**Flux column.** For unit \(g\) in a \(c\) channel the harmonic solution \(H\) has value \(T_c g\), \(T_c=\sin(z\alpha)/(z(\cos(z\alpha)-c))\). Green's identity gives
\[
 I=\|H\|^2=\Im T_c/(3\xi),\quad J_1=\|H'\|^2=\Re T_c+(m_0^2-X)I,\quad
 \ell_c=A I+B_1 J_1,
\]
\[
 A=1+U+2UB+4UB^2,\qquad B_1=1+2B+4B^2 .
\]
At zero use the limit. For \(c=-1\), \(H=\sin(z(h-\theta))/(z\cos(zh))\). With \(s_0=\sin(m_0\alpha)\), \(y=\cosh(\alpha\sqrt X)\), \(b=\sinh(\alpha\sqrt X)/\sqrt X\),
\[
 \ell_{-1}(X)=
 \frac{(A/U)(b/4-s_0/6)+B_1(b/4+s_0/6)}{(C_0+y)/2},\qquad
 \ell_{-1}(0)=98.75276327420074\ldots .
\]

**Coupling to the interior.** On the ND arm use \(\phi_j=\sqrt{2/h}\cos((2j+1)t\theta)\), \(V_j=(2j+1)^2t^2\). Then
\(\langle H,\phi_j\rangle=\sqrt{2/h}/(V_j-z^2)\) and
\(\langle H',\phi'_j\rangle=V_j\langle H,\phi_j\rangle\).
The homogeneous columns are mutually orthogonal, with their squared lengths \(d_V\). The squared scalar product of the unscaled flux column with a unit-input interior column is
\[
 p_V=\frac{(2/h)|M_V|^2}{(w+V)S_V^2},\qquad
 M_V=a_0+a_1V+a_2(z-z^2)(\bar z-V)
       +V(3z-2-z^2)(3\bar z-2-V).
\]
This follows by inserting \(H''=-z^2H\) in the output norm. By completing squares in the interior coefficients, the squared norm at zero is the unique \(L>\sup d_V\) satisfying
\[
 \boxed{\quad k(0)L=\ell_{-1}(0)+\sum_{j\ge0}\frac{p_{V_j}(0)}{L-d_{V_j}(0)} .\quad}       \tag{4}
\]
The right side decreases strictly and has a pole at the first diagonal value. At zero, \(M_V=-V^2/4+29V/8+127/64\), with \(p_{t^2}=1240.0580658348\ldots\). The single column \(\sqrt{\ell/k}\) is only a lower test.

**Proof of the supremum and numerical enclosures.** The following gives details to reproduce the interval work. I used python-flint 0.9.0 Arb balls, `ctx.prec=169`, integers and rational endpoints, with \(\alpha=\arccos(-1/3)\).

1. For \(V\ge9t^2>24\) at zero, \(S_V>.8V^2,\ |M_V|\le V^2/4,\ p_V<1/(4V)\). For \(N=5000\) the omitted sum in (4) is \(<1/(16\cdot77\cdot t^2(N-1))<6.1\,10^{-8}\). At the squares of the table endpoints the defects \(k(0)L-\ell-\sum_{j<N}p/(L-d)\) are in \((-8.37,-8.36)10^{-8},(1.54,1.56)10^{-7}\) for log and \((-2.38,-2.36)10^{-7},(3.19,3.21)10^{-7}\) for ray. These signs survive the tail.
2. For all \(c\), outside the small ND window \(X<.001\), use \(\|[D,H]\|^2\le 13.722+\ell_c/k\), where \(D\) is the homogeneous inverse. On \(0\le X\le4\) enclose \(X\) in \([i,i+1]/1000\), \(0\le i<4000\), skipping \(i=0\) for \(c=-1\). Enclose \(y,b\) by their monotone endpoint values, with \(b(0)=\alpha\). For \(c=-1\) use the displayed \(\ell\), otherwise evaluate
\[
 K=(C_0 y-c)^2+s_0^2(y^2-1),\quad R=s_0(C_0-c y)/K,\quad D_0=b(y-c C_0)/K,
\quad I=(m_0D_0-R)/(3U),\quad J_1=(m_0 R+XD_0)/U+(m_0^2-X)I .
\]
Dividing by \(\max(k(0),(i/1000)^{3/2})\) gives upper bounds \(94.72,77.8\) respectively for log and ray in the ND channel and \(11\) in the other channels. These are below the required thresholds after adding 13.722. For \(x=|\xi|\ge2\), \(|T_c|\le \cosh(\alpha x)/[(\sinh(\alpha x)-1)|z|]<1.06/|z|\). Decompose the solution into even and odd functions about the midpoint. Integrating the squared cosine and sine gives \(\max(I,J_1/U)\le |T_c|^2(\sinh(\alpha x)/(2x)+1/(2m_0))/(\cosh(\alpha x)-1)<.8/(xU)\). Thus \(\ell_c/k\le .8(A/U+B_1)/x^4<10\) by substitution. The homogeneous-only complement causes no increase.
3. In \(0\le X\le.001\) it suffices to keep \(k=k(0)\) and show the right side of (4) decreases at fixed \(L\) in either enclosure. For \(\ell_{-1}\) the numerator is \(>1.85\) with derivative \(<12\) in absolute value, and the denominator lies in \((.0188,.0199)\) with derivative \(>.91\). These bounds follow by \(y=\sum \alpha^{2j}X^j/(2j)!\), \(b=\sum \alpha^{2j+1}X^j/(2j+1)!\), retaining terms through \(j=3\) and bounding each remaining series and its derivative by twice its first omitted term. Hence \(\ell_{-1}'<-3000\). For \(V=t^2\), \(S_V'/S_V>44,\ D_V'/D_V<5,\ (|M_V|^2)'/|M_V|^2<3\), so the first summand decreases. For transparency, use
\[
 \Re M_V=M_V(0)+(-V^2+13V/2+7/16)X+9X^2/4+X^3,\quad
 \Im M_V=\xi[11V/4-63/16+(3V-17/2)X-3X^2].
\]
For the tail \(V>24\) the same polynomials give \(|M_V|^2\le V^4,\ |(|M_V|^2)'|\le 4V^4,\ D_V'\le4V^2\). Dropping negative quotient derivatives gives \(p_V\le4/V,\ p_V'\le14/V,\ d_V'\le5/V\). The total positive derivative of the tail is \(<1\) by \(L-d_V>77\) and \(\sum_{j\ge1}V_j^{-1}<1\). This proves the maximum. Continuity and long smooth log cutoffs give the lower bounds on the complete cylinder.

**[PROVED] Comparison to 189.355.** That number in P4 is an upper bound with additional incidence and axis data at \(11/4\). It is not a sharp norm. Even if one restores those P1 value rows at \(3/2\), the minimal witness extension costs \(\le1/3\), has zero natural derivative, and its Laplacian costs \(\le\sqrt2/3\). With \(C_0'=3.70424828,\ C'=9.57710292\), the resulting joint bound is \(\sqrt{(C')^2+(1+\sqrt2 C_0')^2/9}<9.81\) by first lifting the values and using the homogeneous inverse only for the additional interior forcing on the sectors. This last bound is not asserted sharp for independent value defects. In the proposed exact-incidence chart (4) is the sharp nonhomogeneous constant. No factor of 50 for the full operator follows.


### 3.3 [PROVED] A sufficient material cap test, including the lift

The following deliberately conservative estimate gives a reproducible radius test in a **specified** material gauge. It does not use a normal graph over a curved sheet. Use Cartesian sector coordinates, intrinsic tangent isometry \(B_f\), \(Z=DX\) for the center immersion, and let
\[
 M_j(q)=\sum_{\ell=0}^j r^\ell |D^\ell q|/\ell!,\quad
 d=\sup_{f,\,r\le2R_v} M_2(Z-B_f)\le10^{-4}.
\]
Use Frobenius tensors for derivatives and the operator bound for constant isometries. All estimates below also allow Frobenius on \(Z\). Use the same radial coordinate on touching rays. For zero jets use \(u_f=n_{v,f}\cdot V_f\) as the frozen scalar, with the signed value constraint. The transverse displacement on each ray is \(w=(2/3)\sum n_i u_i\) in consistent signs (the three normals are a tight frame), with zero longitudinal component. For each face choose a bounded extension of its fixed-plane projection \(\psi=E\pi_i w\). Then
\[
 V_f=b_f u_f+(I-b_fn_{v,f}^T)E_i\psi,\qquad b_f=N_{0i}/(n_{v,f}\cdot N_{0i}).
\]
Here \(E_i\) embeds planar coordinates and \(|n_{v,f}\cdot N_{0i}|>.98\) as in P1. This gives precisely the endpoint displacement and uses no differentiated true normal. For an identically planar mirror include its in-plane chart velocity too (its scalar is zero).

A concrete cap extension is the minimum norm in the complete-sector Cartesian space for the prescribed two side values. It is linear by orthogonal projection. A competitor for its bound pulls the three incident scalar fields at each end into the receiving sector by orthogonal identifications matching that end, combines them by the same tight-frame formula and multiplies by \(1-\theta/\alpha\) measured from that end. The other end is treated in reverse. Each source occurs at most three times per side pairing, at most six overall. The masks have \(M_3\le4\) since the first three scaled derivative norms of the argument are \(1,\sqrt2,4\). Product cost is \(\le 3!M_3\) by the discrete convolution bound on the derivative tuple. Summing two ends by Cauchy gives \(\|\psi\|\le24\sqrt{12}\|u\|\) in the direct sum. Thus \(\|V\|_{K^3}\le200\|u\|\), using the oblique projection norm \(1/|n_v\cdot N_0|\). The minimum extension need not be compactly supported. Use the operator below on complete ends with coefficient differences cut off, and budget the outer commutators separately. One can patch this extension to regular strips by a radial partition preserving common traces.

Here is one explicit estimate in log edge units. Cut off **the row differences** by a scalar \(\chi\), one for \(r\le R_v\), zero for \(r\ge2R_v\), with \(M_2(\chi)\le30\). For example \(1-3s^2+2s^3\) on \(s=r/R_v-1\in[0,1]\) has this bound and is \(C^{1,1}\). Without cutoff use the same bound for fields and their lifts supported inside the cap.
\[
 \|\chi(L_X-L_{\rm cone})\|_{K^3\to K^1\oplus H^{3/2}_{\log}}\le 10^7 d.                \tag{5}
\]
The pressure, volume and free-jet columns are outside this clamped model. To check constants, put \(g=Z^TZ\), \(a=g^{-1}\otimes N(Z)\). Linearization of \(a:D^2 X\) gives principal difference \((a-a_0):D^2V\) and drift \(Da[DV]:D^2X\). On an end with planar exterior covector \(e\), the angle rotation has coefficient \(b=N\otimes g^{-1}e/\sqrt{e^Tg^{-1}e}\) on \(DV\), up to orientation. Indeed differentiating the normal projected on the conormal gives this row. Common spin of the transverse frame is removed by the mean projection, so the projected three **direction angles** relative to balanced directions work also at imperfect balance. Use signed directions continuous near the center. This normalizes natural data to orthogonal coordinates.

For details on the bounds, \(M_j\) is submultiplicative for contracted products. \(M_2(g-I)\le3d\), \(M_2(g^{-1}-I)\le4d\) by geometric summation. Normalizing the cross product (deviation \(\le3d\)) by the inverse square root of its squared norm gives \(M_2(N-N_v)\le 12d\). These yield \(M_2(a-a_0)\le30d,\ M_2(b-b_0)\le40d\). Differentiating \(g^{-1}\) gives \(-g^{-1}\dot g g^{-1}\), and \(DN[\dot Z]=-Zg^{-1}\dot Z^TN\). Thus \(M_1(Da)\le100\) even counting all six coordinate directions separately. In the drift, \(r|D^2 X|+r^2|D^3 X|\le 2d\). Charging the cutoff in the zeroth and first derivative sums gives interior cost below \(4\,10^4 d\) per unit of \(V\) (principal \(\le 2\cdot30\cdot30d\), drift \(\le 4\cdot30\cdot100\cdot2d\)). For the edge coefficient extend \(e\) constantly across the sector separately for each end. The resulting field \(W=\chi(b-b_0)DV\) has order-two Cartesian norm at weight \(1/2\) at most \(2\cdot30\cdot40d\|V\|\). Its log trace costs at most 6 per end. Indeed for \(f=r^{-1/2}W\) in log variables the one-end inequality
\[
 \lambda^3|\hat f(0)|^2\le(1+1/\alpha)\lambda^4\|\hat f\|^2+\lambda^2\|\partial_\theta\hat f\|^2
\]
follows by averaging the fundamental theorem and Young. Here \(\partial_x^2 f=r^{-1/2}(r^2D^2_{rr}W+W/4)\) and \(\partial_x\partial_\theta f\) costs one scaled Hessian and half a scaled gradient. These estimates give the stated 6. Combining the two ends in squares, then the interior, then multiplying by 200 gives (5). For clarity, the last product uses \(\sqrt{40000^2+2(6\cdot2400)^2}\cdot200<10^7\).

**[CONDITIONAL] Numerical radii.** In any sharper measurement \(\|\chi(L_X-L_0)\|\le B(2R_v)^{.64}\), an adequate test is
\[
 R_v\le\tfrac12(1/(4\cdot10.556637 B))^{1/.64},\qquad
 \|\chi(L_X-L_0)\|\le 1/(4\cdot10.556637)\simeq .02368 .
\]
For \(B=.1,1,10,100,10^3\) respectively, sufficient radii rounded down are \(.05266,.001442,3.949\,10^{-5},1.081\,10^{-6},2.961\,10^{-8}\), subject to geometric containment. They are sensitivities, not measured radii.

For a conservative concrete check one can import **only** the P4 §3 tiny-cap spatial jet bound under its stated geometry guards. Here are the details of a local conforming reconstruction and its loss. On \(r\le10^{-50}\) the two normalized log columns of the original active sector differ from the polar tangent frame in the degree-three Taylor norm at radius .001 by at most \(10^5 r^{.64}\) each. Integrate the radial log-column error from zero to get the position error \(\le10^5 r^{1.64}\). The scaled ordinary log derivatives through order three of the position error are \(\le10^{12}r^{1.64}\) by the factorial bounds (at most two further derivatives of \(r\) times a column error). On each ray choose the average of all incident **active** spatial traces, including reflected copies. At mirrors this lies in the plane and at the axis on the axis by symmetry. Add the discrepancy on each end multiplied by the linear angular mask used above, using full sectors and equivariant copies. A flat mirror sector can be made from its limiting plane and the two in-plane discrepancies. The masks have angular slope \(<1\). Hence through three log derivatives the position error is bounded by \(2\,10^{13}r^{1.64}\) per partial (at most two ends, two traces and \(1+3\) product terms). Differentiating in Cartesian coordinates amounts to \(r^{-1}\) times a sine/cosine combination of two log derivatives. Through order three a bound of \(10^3\) times the largest scaled partial covers products and tensor multiplicities (at each step there are two directions, frame derivatives and at most two radial powers). Consequently \(d\le10^{17}(2R_v)^{.64}\). This reconstruction is local, preserves tangent planes and can be joined to outer trace corrections by a cutoff outside the test cap. It does not certify the residual on the joining annulus.

For **\(R_v=5\,10^{-51}\)** the imported range is respected, (5) gives \(10^{-8}\) and the local Neumann factor is \(<1.06\,10^{-7}<1/4\). A cap this small demonstrates absorption only. It does not justify practical gluing or imply a small maximum radius. The same pilot comparison at \(11/4\) had a different curved operator and different input units. An actual **largest useful** radius is **[OPEN]** until the chart, extension, cutoffs and reconstructed center for production are fixed and bounded. Sampling Hessians or substituting a pointwise curvature amplitude for \(B\) cannot establish it. The curvature coefficient, metric, lift and their differentiated contributions enter differently.


### 3.4 [PROVED] What the Schur reduction buys

Let \(D\) be the two zero-value Dirichlet derivatives, \(B\) all interior columns due to the lifted edge data and pressure, \(C\) the flux and volume response to the interior variables, and \(E\) the direct edge/pressure block. Then
\[
 \mathcal L=\begin{pmatrix}D&B\\ C&E\end{pmatrix},\quad
 T=E-CD^{-1}B,\qquad
 \mathcal L^{-1}=
 \begin{pmatrix}D^{-1}&0\\0&0\end{pmatrix}
 +\binom{-D^{-1}B}{I}T^{-1}(-CD^{-1},I).
\]
Thus an upper bound is \(d+\sqrt{1+\|D^{-1}B\|^2}\sqrt{1+\|CD^{-1}\|^2}\,\|T^{-1}\|\), \(d=\|D^{-1}\|\). This includes the **direct pressure response of the volume after elimination**. For a symmetric saddle system with an initially zero pressure diagonal it becomes \(-c_I^TD^{-1}c_I\) in the indicated sign convention. Dropping it changes the problem. With exact Dirichlet solutions the differential of the nonlinear output is this Schur complement. For changing coefficients,
\[
 \dot T=\dot E-\dot C D^{-1}B-CD^{-1}\dot B+
 CD^{-1}\dot D D^{-1}B .
\]
Equivalently, for face residual \(F(u,q)\), \(u_j=-D^{-1}F_q q_j\), \(u_{12}=-D^{-1}D^2F[(u_1,q_1),(u_2,q_2)]\). Differentiate the output by the ordinary chain rule including \(u_{12}\). These are strong operator norm estimates with explicit products from §1. They require no derivative of a numerical mesh.

The energy cost of a Dirichlet solve has a particularly simple lower test. In physical planar coordinates \(A\ge(1+P^2)^{-3/2}I\). Using P1's *original* bounds \(P=.108,.172\) gives \(>.982,.957\) respectively in gradient units. For a pullback with singular values in \([l,L]\) the two-dimensional energy factor is at least \(l/L\). In \(L^2\) multiply by the Dirichlet Poincaré lower bound, for example \(\pi^2/\mathrm{width}^2\) by slicing and extension by zero. Recheck the slopes on reconstruction. This proves an energy margin without Robin data, moving mesh or curvature potential. It does **not** give the strong inverse \(d\).

**[OBSTRUCTED] Three false economies.**

* For \(q\) a supported open-edge oscillation \(j^{-2}\chi(s)e^{ijs}\), the \(H^2\) norm stays of order one and the sequence tends weakly to zero. Its order-one elliptic DtN image has \(H^1\) norm bounded away from zero. This follows directly from the decaying exponential half-plane symbol and localization, or from the Fredholm estimate of §2. A finite-rank approximant sends it to zero. The same issue applies to the full strong Dirichlet inverse in its top norm. Compactness of an energy-to-\(L^2\) embedding cannot repair this.
* Ordinary continuous piecewise polynomials with derivative jumps fail \(H^{5/2}\). Even a jump of the Hessian across an element edge has infinite intrinsic \(H^{1/2}\) seminorm. Use globally \(C^2\) splines for a direct strong residual, equilibrium/flux reconstructions that actually meet these trace requirements, or a separate weak-to-strong estimate. A scalar convex-polygon Poisson \(H^2\) estimate and a verified first eigenvalue do not bound the normal trace in \(H^1\). A fixed chart still has variable divergence coefficients, and its projected sides need not be convex.
* The single-sheet DtN at fixed geometry is simpler than its **material derivative**. The latter also contains the lifts, the base Hessian, variable trace matrices and the volume row. There is no coupled Robin condition in the individual Dirichlet solve. The geometric couplings persist in \(T\). Retaining the singular tip profiles in a trial basis can improve the columns but cannot be used as bounded coefficient extraction on arbitrary \(H^{5/2}\) inputs. A localized \(r^t\) with unit amplitude has norm \(O(\rho^{t-3/2})\) as its support shrinks.

### 3.5 [CONDITIONAL] A checkable 169-bit certificate plan

1. **Fix the norms and center.** Use exact lifted incidence, with a common transverse parameter on each orbit and full reflected seams. Enclose the Jacobians, singular values, positive annihilator components, tip angles and global embedding margins on the reference. Recompute all residuals in the target norms including correction annuli, parity and endpoint projection. A supremum residual cannot substitute for \(H^{1/2}\) or \(H^1\). In particular arbitrarily small high-frequency amplitudes can have large differentiated residuals. In the fractional option use a genuine whole-face \(L^2,H^1\) extension pair for interpolation, or integrate all neighboring and distant differences. In the weighted option bound the tails by geometric series with any log powers retained. Use rational dyadic center coordinates and 169-bit outward balls for all transcendentals and quadratures, increasing working precision when cancellation exhausts it.
2. **Build a continuum regularizer first.** For the Dirichlet subproblem use cutoffs on tangent sectors and frozen positive half-planes and planes away from tips. For the latter, in normalized coordinates the inverse of \(1-\Delta\) has whole-space Bessel norm 1 from order \(s\) to \(s+2\). For homogeneous boundary correction use the exact Poisson multiplier of §1.2. Solve the interior forcing by extension first. On the infinite Dirichlet sector the angular gap is \(t^2-9/4>.453\) for the intrinsic angle. The \(L^2\) inverse there costs \(1/(t^2-9/4)\) on the conjugated cylinder. To price its *Cartesian* order-three norm without imposing extra side conditions on the forcing, use the P2 tensor bound after deleting \(F'\), then add its norm by Cauchy. Explicitly \(P_3=1+U+V+UB+2BV+f+B(UB+4BV+3f)\), \(f=(m_0-V)^2+X\). A sufficient bound is \(\sqrt{1+\sup_{V=j^2t^2,X\ge0}P_3/(w S_V)}\). The coefficient test \(P_3\le 50wS_V\) at \(V=t^2\) and \(4t^2+Y\), \(Y\ge0\), gives \(\sqrt{51}\). There is no appeal to a Neumann property of Dirichlet eigenfunctions. The same recipe must use the actual frozen angles for another choice of centers.
3. **Account for leading terms.** In a partition regularizer \(R=\sum\tilde\chi_i R_i\chi_i\), bound \(I-DR\) by explicit matrix products of localization, frozen inverses, coefficient differences and cutoff commutators. For example a second-order coefficient acts on the top derivative in the weighted order-three realization at cost bounded by \(\sup |a|+\sup r|Da|\) in the corresponding interior tensor units. The term \(rDa\) is essential. For the skeleton use the exact cone block (1), and on open edges the decaying half-plane multiplier \(|\xi|\) in unit arclength times the trace and force matrices. In the intrinsic balanced normal variables it is the identity times \(|\xi|\). This can be implemented by applying the coupled frozen inverse to data and taking its boundary trace. Inserting this solve in the actual rows gives a defect in both rows. Eliminate the interior defect by the validated \(D^{-1}\) and charge its flux by \(\|CD^{-1}\|\). This avoids assuming an unproved pseudodifferential remainder estimate for rough coefficients.
4. **Separate small from compact.** One precise finite test is as follows. Write \(I-\mathcal L R=E_s+K\) or use \(T\) in its place. Require \(\|E_s\|\le q<1\). Bound the regular-patch commutators into a space \(Y^+\) one or a fractional derivative smoother than the output, on bounded charts. For example an interior first-order commutator applied to \(H^3\) has order two and a zeroth-order boundary commutator has order \(5/2\). An extension into a box and periodic Fourier projection to \(|j|\le N\) gives an error \(\le C_{\rm ext}C_{\rm res}(1+(2\pi N/L_{\rm box})^2)^{-\varepsilon/2}\|K\|_{Y\to Y^+}\) for a gain \(\varepsilon\). Use smooth collars for periodicity. For end coefficient differences take a small norm tail first. Avoid cutting the full trace norm into discontinuous pieces. Account for any commutator with nonlocal lifts by direct mapping estimates, or patch the clamped normal variables of §2 before undoing the change. Jets, endpoint rows and the border are finite rank.
5. **Correct the finite defect.** Suppose the resulting approximation is \(UV\) of rank \(r\), with \(\|I-\mathcal L R-UV\|\le e\) including all small terms. Take a verified inverse of \(I_r-VU\) and \(W=I+U(I_r-VU)^{-1}V\). If \(e\|W\|<1\), then
\[
 \|\mathcal L^{-1}\|\le \frac{\|RW\|}{1-e\|W\|}.
\]
This is a right inverse test, with injectivity supplied by index zero. If the finite correction magnifies the small terms, first absorb \(E_s\) by a Neumann approximation through power \(j\), charging \(q^{j+1}/(1-q)\) before the finite test. Use block weights or verified singular-value enclosures in the actual Sobolev Gram matrices. For every approximate Dirichlet column \(v_h\) charge \(d\|f-Dv_h\|\) plus any boundary lifting error. For multiple columns use a verified residual Gram bound or the square root of the sum of squared column costs in orthonormal input coordinates. This distinguishes certifying specified columns from enclosing the whole operator. For finite matrix inverses one reproducible test is an approximate inverse \(Z\) and an outward bound on \(\|I-ZM\|_2\le\sqrt{\|I-ZM\|_1\|I-ZM\|_\infty}<1\).
6. **Close the nonlinear test.** Let \(\eta\) be the actual residual norm, \(M\) the strong inverse bound, and \(L\) the derivative Lipschitz bound on the proposed ball, including composition with the implicit solves. It suffices that \(2M^2L\eta<1\) and the ball of radius \(2M\eta\) fit all charts and estimates. A derivative defect at a relocated center costs the ordinary Neumann factor. Certify the equality of volumes by the scalar equation and symmetry, local embeddedness by tangent and ray margins, nonincident and periodic-copy separation by actual positive distances, and the area change by integrating the surface Jacobian difference including reconstruction. The D31 gap \(>.01793702696\) is the available budget, not a bound on this change.

**Complexity comparison.** With \(n_1,n_2\) interior trial coordinates and \(b\) edge and border coordinates, a dense symmetric elimination costs \(\sum n_i^3/3+\sum 2n_i^2b+\sum O(n_i b^2)+O(b^3)\) real operations for Cholesky, solves and Schur construction, up to lower-order terms and the choice of triangular storage. General unsymmetric LU uses \(2n_i^3/3\) for the leading factorization term. Four profiles with \(N\) zero-value interior coefficients each and the three position scalars plus pressure give \(b=4N+4\) before eliminating slopes, if the basis already implements reflections. Two bulk meshes of comparable resolution have \(n_i=O(N^2)\) on a quasiuniform grid. A monolithic dense solve costs \(O((n_1+n_2+b)^3)\) and sparse coupled elimination can reproduce the same Schur costs. A 1D reduced dense inverse is cheap only *after* pricing both 2D solution operators. Finite-correction rank depends on smoothness, geometry, partitions and the actual budgets above. There is no specified exact DOF count or bit-operation count for a continuum proof.

**Third route.** My first implementation would use the explicit frozen harmonic transfers (1) with localized particular solves for the interior defects, taking the full two-row residual before Schur elimination. This needs no separate global boundary-integral jump calculus, no extraction functional in the Newton space and no independent moving-boundary mesh. Test it against a direct coupled regularizer with the **same** partitions. If the factor \(\|CD^{-1}\|\) dominates, use the latter. A useful discriminator is the smallest certified norm of the right defect after finite correction, not the sampled condition number. No global defect, interval inverse, or Newton radius has been measured here.


## 4. H4 — what regularity follows from an exact solution

### 4.1 [PROVED] Open strata and scaled estimates

Assume an exact embedded solution in either corrected space, with the stated incidence, nondegenerate projections, and Plateau and CMC equations. Regularity here concerns the **physical images**. An arbitrary rough material parametrization need never become smooth. The interior graph equation is uniformly elliptic with Hölder slopes, and the interior Schauder iteration gives smooth open faces.

For clarity, the following local argument handles the pressure terms at an open triple. It avoids applying a theorem for stationary *minimal* varifolds directly to nonzero pressure. For comparison see [Kinderlehrer, Nirenberg and Spruck, J. Analyse Math. 34](https://doi.org/10.1007/BF02790009) and the zero-mean-curvature hypotheses of [Krummel, Theorem A](https://arxiv.org/pdf/1609.08036).

Pin an edge point, take its tangent \(T\), inward planar directions \(\eta_i\) and cyclic normals \(n_i\). For \(i=1,2,3\) use three copies of the same half-disk with coordinates \(s,d\), and write
\[
 X_i=sT+(d+\ell_i(u))\eta_i+u_i n_i,\qquad
 \ell_i(u)=\eta_i\cdot(2/3)\sum_j n_j u_j.
\]
At \(d=0\) impose \(\sum u_i=0\). This gives precisely a common boundary. To construct these coordinates from the known surfaces, extend their individual small-slope planar graph functions \(h_i\) across the common boundary in the projected planes, and solve \(u_i=h_i(s,d+\ell_i(u))\) by the small Lipschitz constant. At \(d=0\) the known transverse displacement solves this system and uniqueness identifies it. The depth derivatives of the planar maps are positive on shrinking the patch. The extensions can be obtained by reflecting in a flattened \(C^{1,\beta}\) graph with matching first derivatives. Hence the physical interior is used for \(d>0\).

The area integrand is a smooth function \(A(Du)\). For a single summand the squared area density is
\[
 (1+\partial_d\ell_i)^2+u_{i,d}^2+
 ((1+\partial_d\ell_i)u_{i,s}-\partial_s\ell_i\,u_{i,d})^2.
\]
Thus the linear term in the area is \(\partial_d\ell_i\), and its quadratic term is \(|Du_i|^2/2\). The sum of the linear terms vanishes. The weak equations tested against \(\sum v_i=0\) on the side are
\[
 \int DA(Du):Dv=\int b(Du)\cdot v,
\]
where \(b\) is the pressure-weighted cross product of the two coordinate derivatives paired with the constant coordinate velocities. This follows by first variation, using conormal balance on the common boundary. In scaled coordinates \(b\) and its derivatives on a fixed slope ball are bounded by a constant times the scaled pressure. At zero slope the boundary system is a Dirichlet component and two Neumann components after an orthogonal change of variables.

Here are details of the first regularity gain. Use a tangential difference quotient \(w=\delta_s u\) with any sufficiently small step, normalized by the step. Its weak equation has principal coefficient the segment average of \(D^2A\), and right side \(B Dw\) with \(B\) the segment average of \(Db\). The constraint on \(w\) is unchanged. On a scaled patch where \(\|Du\|_{C^{0,\beta}}\) and scaled pressure are sufficiently small, the local divergence Schauder estimate for the constant half-disk gives, for \(0<\beta'<\beta\),
\[
 \|w\|_{C^{1,\beta'}(B_\rho^+)}
 \le C(R-\rho)^{-p}\|w\|_\infty+
 \varepsilon\,\|w\|_{C^{1,\beta'}(B_R^+)} .
\]
Indeed move the coefficient error to divergence data with its matching natural boundary flux, bounded in \(C^{0,\beta'}\) by the product estimate, and \(B Dw\) to the bounded source term. The scalar local estimate used here is the Dirichlet or natural Neumann estimate for \(\int\nabla w\nabla v=\int F\nabla v+\int f v\), with data \(F\in C^{0,\beta'}, f\in L^\infty\). It follows from the Newton potential and the Poisson extension of its value or normal mismatch on the line (for the divergence term take a Hölder extension of \(F\) first), plus the interior harmonic estimate after homogeneous reflection. Apply on balls of radius proportional to \(R-\rho\) with scaled norms, rescale and cover. The lower-order terms carrying negative powers of the radius times \(\|Dw\|_\infty\) are absorbed by interpolation against \([Dw]_{\beta'}\) and \(\|w\|_\infty\), increasing the fixed exponent \(p\). The top coefficient can be made \(<2^{-p-1}\) by shrinking the patch. Iterating over geometrically increasing radii removes the last term since the individual difference quotient already has finite \(C^{1,\beta'}\) norm. This proves the tangential gain uniformly in the step. Solve the interior nondivergence system for \(u_{dd}\) using invertibility of its \(dd\) block (identity at zero), taking limits up to the side. This operation is legitimate in distributions by the weak equation for the depth flux and pointwise inversion of that flux in \(u_d\), or in the smooth interior followed by continuity. Repeated tangential differentiation and recovery of depth derivatives now give all orders.

In a vertex-free unit shell after dilation by \(a\), the \(C^{1,\beta}\) deviation from each tangent plane is \(O(a^\beta)\), for example \(\beta=.4\) by §1.2 or scaled \(H^3\) embedding. Common boundary curves have the same bounds. Finitely many uniform half-disks and interior disks suffice because the limiting rays are separated. Center each boundary construction on the local tangent triple. The difference quotient estimate is linear in the slope size, and the depth recovery adds \(O(a|p|)\). Higher estimates have the same order by induction since nonlinear terms contain a small derivative or the scaled pressure. Thus in geometric charts the deviations are \(O_c(r^{1+\beta})\) through every fixed finite order. This argument supplies qualitative constants. A quantitative proof must bound the chart radii, extensions and Schauder estimates used in this step.

### 4.2 [PROVED] Leading powers and the pressure term

Work now with the **exact** tip and tangent cone. Use the projection of each outgoing curve on its limiting ray as \(r\), which is monotone near the tip. Interpolate its two projected tangential discrepancies on each sector by the linear angular masks of §3.3. Denote the normal component in the limiting plane frame by \(u_f\). All displacements are \(O_c(r^{1+\beta})\). The value condition is exactly \(u|_{\rm ends}\in M\). Linearization at the frozen affine planes kills every tangential displacement in the interior and in the angle equations. Consequently in the divergence sign convention of §1.4,
\[
 \Delta u=p_f+O_c(r^{2\beta-1}),\qquad
 P\partial_\eta u=O_c(r^{2\beta}).
\]
Indeed the interior error is a first-jet deviation times a second derivative and the boundary Taylor remainder is quadratic in the first jets. The same exponents hold under scaled differentiation. The signed jumps form an angular constant mode by telescoping the three chamber pressures at every edge. Thus \(p_f r^2/4\) has the correct signed traces, zero angular derivative and the required Laplacian. Reverse the sign for P1's curvature orientation.

Subtract that polynomial and localize. Starting below \(1+\beta\), move the Mellin line to any \(b'\) strictly between \(t\) and \(1+2\beta\), for example 1.75 with \(\beta=.4\). Use the full-cylinder lift of the flux and the scalar mode argument of §2.3. More explicitly one may take a smooth angular profile supported near each end with specified outward derivative and zero value, multiplied by the scaled flux. The conormal estimates here are to all orders, so this elementary lift loses no needed regularity. The two solutions with the same lifted forcing differ only by the homogeneous powers in the intervening strip. Indeed on the negative log end their difference belongs to the lower weight and on the positive log end to the higher weight, so the scalar exponential test applies to each angular projection. Subtracting the prescribed tip and tangent has already removed the degree-zero and degree-one modes. Unit-shell Sobolev embedding at higher orders gives an \(O_c(r^{b'})\) remainder. The coefficient at \(t\) is zero at `16i`. The ray displacement itself is recovered from the common trace by the tight frame, so the tangential extension has the improved bound too.

Repeat with first-jet deviation \(O_c(r^{t-1})\). The next forcing threshold is \(2t-1=n\), with no intervening eigenvalue. In the chosen chart this proves for every \(0<\epsilon<n-2\)
\[
 u_f=c_v r^t\Phi_{v,f}(\theta)+p_fr^2/4+O_c(r^{n-\epsilon}).
\]
Here \(\Phi\) spans the invariant \(t\) mode where it exists. Its normalized direction is fixed by the link, with four nonzero sectors in the full star. For example the signed centered-angle coefficients in P1 order are proportional to \((0,-1,1,1,-1,0)\) times \(\sin(t\theta_{\rm centered})\). The statement concerns a leading expansion and permits logarithms at higher thresholds. It gives \(C^{2,\gamma}\) at `16i` for every \(0<\gamma<n-2\) by the scaled derivative bounds, including between shells. The allowed \(n\) mode there rules out any inference of \(C^3\) from the symmetry and linear spectrum. Whether its coefficient vanishes is an additional calculation. Likewise one must establish lower bounds on \(|c_{24}|,|c_6|\) to assert a nonzero singularity.

**[CONDITIONAL] Extraction without differentiating the approximate normal field.** For a normalized link eigenfunction \(\Phi\) of frequency \(t\), let \(w(r)=\langle u,\Phi\rangle\) and \(F(r)=\langle \Delta u,\Phi\rangle-r^{-1}\langle P\partial_\eta u,\Phi|_{\rm ends}\rangle\), using outward physical derivatives. Integration by parts gives \(w''+w'/r-t^2w/r^2=F\). Consequently
\[
 c_v=\frac{r^{-t}(rw'+tw)}{2t}
      -\frac1{2t}\int_0^r s^{1-t}F(s)\,ds .
\]
For \(|F|\le M r^{b-2}, b>t\) the omitted integral including the prefactor costs \(Mr^{b-t}/[2t(b-t)]\). Orthogonality removes the constant pressure projection. This is a computable target for a verified annulus solve and tail estimate. A raw strong ball does not bound that coefficient by a continuous functional. For unit peak cosine normalization the leading Hessian Frobenius norm is \(\sqrt2\,t(t-1)|c_v|r^{t-2}\) on an active sector, by differentiating the harmonic power. Adjust \(c_v\) for link normalization. The bounded pressure Hessian and the \(O_c(r^{n-\epsilon-2})\) correction, including metric and graph conversion products, then give a curvature majorant once their constants are known. In particular \(|A|\in L^q_{\rm loc}\) for \(q<2/(2-t)\), and the edge trace has the analogous threshold \(1/(2-t)\).

**[OPEN] Goals B and C.** This argument gives no numerical curvature bounds on the outer rings or on the error of the leading amplitude. Unrestricted coercivity needs a separate form estimate in every symmetry sector, removal of translations, the full volume constraints and correct edge curvature signs and measures. The invariant Newton inverse cannot replace it. A strong local minimum still needs a passage to arbitrary \(L^1\) competitors, including topology changes and a volume repair with uniform cost. None of those conclusions follows from the order of the existence norm.


## 5. H5 — variational alternatives and their exact stopping points

### 5.1 [PROVED] The direct method and the first variation survive symmetry

Minimize \(P=\tfrac12\sum_i |D1_{E_i}|\) among labelled partitions with the prescribed isometric action on labels and all volumes one. Assuming a finite-perimeter competitor, BV compactness on the torus and lower semicontinuity give a minimizer. Disjointness, covering, volumes and all 48 equivariance identities pass to the \(L^1\) limit. If the competitor is exactly feasible and \(2P/8<S_K\), the same strict upper bound transfers. For an approximate competitor, one first needs actual traces and a volume correction. A supported normal bump on an open 12–14 interface, copied over its orbit with orientation out of the 12-cell, has nonzero derivative of the total 12-volume. An interval lower bound for this derivative on a short path and an upper bound for the area derivative suffice by the intermediate value theorem. Neither a tiny incidence gap nor a tiny volume error alone supplies feasibility.

Let \(V\) denote total volume of the first orbit. Its ambient first variation on a field \(X\) is the integral of \(\operatorname{div}X\) on the union of those labels. This derivative cannot vanish on every field since that union has volume 2 on a connected volume-8 torus, so its characteristic function is not distributionally constant. Average a nonzero test over the finite group to preserve its derivative. On invariant flows \(V\) is the sole independent constraint. A two-flow implicit correction then gives \(P'[X]=pV'[X]\) on invariant fields. For every smooth ambient \(X\), both derivatives are invariant linear functionals, computed for perimeter by differentiating the tangential Jacobian on reduced boundaries. Thus they agree at \(X\) with their values at \(|G|^{-1}\sum_{g\in G}g_*X\). This proves the multiplier identity for **all** ambient fields, even fields supported at fixed strata. There is no need to put a smooth Banach-manifold structure on the space of partitions. This is the averaging mechanism underlying [Palais, *The principle of symmetric criticality*](https://celebratio.org/Palais_RS/article/917/). In a regular region it gives the pressure jumps and, where exactly three distinct smooth sheets meet, the \(120^\circ\) law. Stationarity alone does not classify tangent cones. For example the union of two orthogonal complete planes is stationary by the first variation of each plane, with four half-planes along the crossing.

### 5.2 [OBSTRUCTED] The missing comparison and topology

For ordinary cluster almost-minimality the pertinent local inequality is
\[
 P(E;B_r)\le P(F;B_r)+\Lambda\,d(E,F)
\]
for **every** labelled competitor agreeing off a compact subset of \(B_r\), uniformly for small \(r\). Here \(d\) is half the sum of symmetric differences in volume. A free orbit of disjoint balls permits copying and an invariant remote volume correction of cost \(O(d)\). Near a fixed point the disjoint radius tends to zero. At the point itself, the copy operation needs invariance under the stabilizer, respectively a mirror at `24k`, a three-cycle at `16i` and the order-eight dihedral action at `6d`. Averaging characteristic functions instead gives mixed densities. Taking a cheaper half and reflecting may create a charged interface on the fixed plane when labels are exchanged. The pointwise cost on that plane must be established for the actual label action. There is no fundamental reflection half-ball for the axial rotation argument either.

This distinction has mathematical content. [Morgan, §5.11](https://arxiv.org/pdf/math/0404481#page=31) describes additional cones for invariant soap films with imposed symmetry. That is a warning about the comparison class, not a counterexample with these particular eight labels. [Leonardi–Maggi II, Theorem 1.1 and Appendix A](https://arxiv.org/pdf/1505.06709) give the Taylor-type plane, Y, T structure under ordinary cluster almost-minimality in dimension three. Local Euclidean charts suffice for the local hypothesis here. Epiperimetry uses a competing filling. Stationarity cannot substitute for a perimeter comparison with that filling. Even the ordinary theorem then gives allowed local strata, without fixing their numbers, orbit types or adjacency.

A second problem survives removal of the symmetry restriction. The prescribed graph type is not closed merely by BV compactness. A tube of length \(\ell\) and radius \(\epsilon\) can join two components for added lateral area \(2\pi\epsilon\ell\) and volume \(\pi\epsilon^2\ell\), both tending to zero. Copying at disjoint free orbits and repairing volumes preserves the same phenomenon. Topological control needs a quantitative no-collapse or isolation argument. Nearby periodic existence results concern different admissible classes. [Cesaroni–Novaga](https://arxiv.org/abs/2302.07112) minimize with equal translated cells. [Nobili–Novaga, §§3–5](https://arxiv.org/pdf/2406.12461) treat periodic partitions, with distinctions between penalization and fixed volumes and between their general and planar conclusions. These results do not identify the labelled WP pattern.

For Goal C in particular [Leonardi–Maggi II, Theorem 1.3 and Remark 1.2](https://arxiv.org/pdf/1505.06709#page=4) assume a bounded Euclidean limit cluster of class \(C^{2,1}\) which itself is \((\Lambda,r_0)\)-minimizing, and a convergent sequence with uniform almost-minimality. With nonzero \(t\) coefficients the closed-face curvature is unbounded. Invoking that global diffeomorphism theorem directly would lose a hypothesis. The local structure theorem has a different scope.

### 5.3 [OBSTRUCTED] Specific shortcuts, [OPEN] alternative proofs

* **Paired calibrations.** The comparison by flux of [Lawlor–Morgan](https://msp.org/pjm/1994/166-1/pjm-v166-n1-p04-p.pdf) requires the relevant pairwise norm bounds and saturation by the interface normals, with a boundary or divergence identity making the flux comparable. Constant vectors cannot saturate a curved sheet. There is a sharper torus obstruction to the elementary volume-multiplier version. If global periodic fields have \(\operatorname{div}(z_i-z_j)=p_i-p_j\) constant distributionally, integration forces all pressures equal. Then the integral of the common divergence over the partition is zero. Saturation and Gauss–Green would give total perimeter zero. Thus a positive-area partition cannot have this global single-valued calibration. Local, cut, nonperiodic or error-controlled comparisons need extra terms and are not excluded.
* **Parallel obstacles.** For principal curvatures in the \(2H=\operatorname{div}N\) convention a normal parallel has \(k_i(s)=k_i/(1+s k_i)\) before a focal point. The derivative of their sum at zero is \(-|A|^2\). At equal target pressure this gives the wrong sign for a general strictly repelling parallel upper wall, and there is no two-sided uniform normal tube near a nonzero saddle singularity of order \(t\). Uniform normal shifts also need not preserve junctions and volumes. A valid barrier must bound the unknown multiplier, rule out contact including Y and T strata and preserve separation. The sign computation does not exclude a different barrier.
* **Min-max.** For example [Wang's equivariant hypersurface theorem](https://arxiv.org/abs/2009.10995) in dimensions 3–7 assumes cohomogeneity at least three and, in that theorem, a smooth nonprincipal locus of dimension at most \(n-2\) in ambient dimension \(n+1\). Here mirror planes already violate the latter condition. More fundamentally its output is a smooth closed minimal hypersurface. An eight-phase constrained width would require a different competitor space, compactness, junction regularity, a multiplicity and topology theorem and a strict upper bound. A single-surface width supplies none of those conclusions.

**[CONDITIONAL] A logically sufficient inverse-free route.** In an invariant closed \(L^1\) neighborhood of a feasible sub-Kelvin reference, minimize over all labelled equal-volume competitors without a symmetry restriction. Prove a strict lower perimeter barrier on the boundary of the neighborhood, and uniqueness of the interior minimizer in a fixed translation slice with a compatible action (or another proof of its symmetry). Interior minimality then permits small local replacements with volume repair. For the latter select a finite set of smooth vector fields whose volume variations span the seven-dimensional zero-sum space. The annihilator consists only of constant vectors since \(\sum a_i1_{E_i}\) would have zero distributional gradient. Removing one possible replacement point does not disconnect the torus, so the fields can avoid that point. Compactness gives finitely many choices and a uniform small radius. The volume Jacobian stays invertible for nearby partitions by integration of the smooth divergences, and the area cost is bounded by the flow derivative times bounded perimeter and volume discrepancy. This gives ordinary almost-minimality. A further quantitative entry and gluing theorem must identify the whole labelled WP complex, including mirror faces and no extra strata. Under those premises direct minimization and §5.1 deliver the equilibrium. The barrier, symmetry selection and topology identification are precisely the unproved global parts. No general impossibility of variational existence follows from these failures.

## 6. Final audit gates

1. **[PROVED]** The below-root material formulation removes the translated-normal derivative loss, the forced quadratic trace problem and the net endpoint index defect. Use the right trace order and physical angle.
2. **[OPEN]** Supply a conforming center with validated strong residuals, a useful localized perturbation budget, and a norm-scaled continuum right inverse including pressure and volume. A tiny sufficient cap and an exact flat spectrum are insufficient.
3. **[OPEN]** Close the nonlinear ball, embedding and strict area checks. Then extract the two leading coefficients from the **equations**, and verify the independent unrestricted stability and \(L^1\) comparison estimates.
4. **[OPEN]** The variational alternative needs global isolation and topology control. Symmetric first variation is already available. Treating it as a regularity or combinatorics theorem is the error.

