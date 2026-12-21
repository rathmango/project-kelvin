# Quantitative local minimality of the A15 cluster on the fixed torus

## Scope, hypotheses and results

The input is the embedded equilibrium of Goal A (8094433). The only stability input is the frozen Goal B contract stated below. The numerical inequalities in this proof are the six C2 gates in **goal_c_gates_cert.json**. Each uses exact integers and rationals or 224-bit outward interval arithmetic on authenticated Goal A bounds. We give their geometric derivations here. No uniqueness of the zero in a full ball or prior minimizing property is assumed.

Write $T=\mathbb R^3/(2\mathbb Z)^3$ with the flat metric and Lebesgue measure, of mass eight. A labelled partition $E=(E_b)_{b=0}^7$ consists of disjoint measurable sets covering $T$ up to null sets, identified modulo null sets, with indicators of bounded variation. For open $U$ put
\[
 P(E;U)=\tfrac12\sum_b |D\mathbf1_{E_b}|(U),\qquad
 P(E)=P(E;T),\quad K(E)=\operatorname{spt}\sum_b|D\mathbf1_{E_b}|.
\]
The two-phase structure theorem for finite Caccioppoli partitions identifies this measure with area counted once on the reduced interfaces. Closed label supports mean supports of the volume measures. Write $\mathcal E^*=(C_b^*)$, $P_*=P(\mathcal E^*)$, $\Sigma^*=K(\mathcal E^*)$. Equal volumes mean each volume is one. Use
\[
 d(E,F)=\tfrac12\sum_b |E_b\triangle F_b|,\qquad D(E)=\min_{a\in T}d(E,\mathcal E^*+a).
\]
Here $d$ measures the volume of the changed labels. Compactness and continuity in $L^1$ give the minimum, and $D$ is 1-Lipschitz in $d$.

**Goal A data.** The eight equal-volume chambers have the A15 incidences and the signed permutation symmetries specified below. Their closed interface has 54 faces (24 F1, 24 F2, six F3), 92 triple curves (12, 24, 48 and eight in the orbits e12, e24, e48 and e8), and 46 vertices (24k, 6d, 16i with multiplicities 24, six, 16). Each edge has the $120^\circ$ law. The four outgoing rays at each vertex have mutual dot product $-1/3$. The tangent fan consists of the six shorter planar sectors between them. Put $l=\arccos(-1/3)$, $\beta=\pi/l-1$ and
$\alpha_{\max}=\min(\beta,\min_{f,v}(\pi/\omega_{fv}-1))$ using the projected interior angles in the fixed frames below.

The material map of each curved representative is the welded graph plus a vector increment $V$ with matching traces on the entire complex. With $d_0=\min(.14,\operatorname{dist}(\cdot,\text{center corners}))$ the sum over the two projected representatives of
\[
 \int\left(d_0^{-5}|V_{\rm rem}|^2+d_0^{-3}|DV_{\rm rem}|^2+
 d_0^{-1}|D^2V|^2+d_0|D^3V|^2\right)
\]
plus squared affine tip coefficients and squared pressure increment is at most $r_A^2$, $r_A=4.5027\,10^{-8}$. Here remainders subtract the local affine jet in each tip cap, derivatives of remainders are taken piecewise, and derivative arrays use Euclidean tensor norms including binomial multiplicities. The physical zero satisfies the pressure and balance equations in R1, with exact symmetry, degree one on the $10^{-6}$ ball and cell area change below $1.365\,10^{-6}$. The center slope and derivative bounds below include the weld. The affine coefficients are the value and first derivative at each projected tip, the caps are the radius-$.14$ neighborhoods, and no jet is subtracted outside them.

**Orientation and the Goal B contract.** Indices on the eight labels may equivalently be shifted by one. With $C_b=E_b$ in one-based notation set
\[
 \mathcal L(E)=P(E)-\sum_{b=1}^{8}p_b |C_b|.
\]
We use the true pressures of the zero. In zero-based indexing choose $p_0=p_1=\Delta p^*$ on the two twelve-faced cells, $p_2=\cdots=p_7=0$ on the fourteen-faced cells, where $\Delta p^*$ is the exact pressure unknown of Goal A. Adding a common constant changes $\mathcal L$ by a constant. For a face oriented from $b$ to $c$ let $N=\nu_f=\nu_{bc}$ be the outward unit normal of $C_b^*$, $p_{bc}=p_b-p_c$, $A=-d_f N$. Thus $\operatorname{div}_f N=p_{bc}$ and $\operatorname{tr}A=-p_{bc}$.

Use $L^p,W^{k,p}$ with respect to induced measure, weak derivatives in charts and $H^k=W^{k,2}$. We square and sum the individual $H^1$ norms before taking the square root, with
$\|v\|_{H^1}^2=\sum_f\int_f(|v_f|^2+|\nabla_f v_f|^2)$
on the reference faces. Use the same convention for vector fields and $L^2$. On a curve $H^{1/2}$ has squared norm $\|g\|_2^2+\iint |g(x)-g(y)|^2/|x-y|^2\,ds_xds_y$ in a lift. Use the whole boundary in the polygon trace norm. In a cyclic ordering of the three chambers at an edge orient each incident normal $n_i$ from one chamber to the next, and multiply scalar traces by the signs carrying $\nu_{f_i}$ to $n_i$. Denote signed traces by $v_i$. Define
\[
 \mathcal H_{\rm coup}=\{v\in\prod_f H^1(f):\ \sum_{i=1}^3 v_i=0
 \text{ in }H^{1/2}(e)\text{ on every edge}\},\quad
 (\Phi_{\rm vol}v)_b=\sum_f \sigma_{bf}\int_f v_f ,
\]
where $\sigma_{bf}=1,-1,0$ for outgoing, incoming and nonincident faces. Let $\mathcal V_0=\ker\Phi_{\rm vol}$ in this space, $T_{1u}=\{(a\cdot\nu_f)_f:a\in\mathbb R^3\}\subset\mathcal V_0$ by balance and constant-field divergence. For outward conormals $\eta_i$ choose the common sign $\sigma$ so that
\[
 \eta_i=\sigma(n_{i+1}-n_{i-1})/\sqrt3,\quad
 \kappa_i=A_i(\eta_i,\eta_i),\quad q_i=\sigma(\kappa_{i+1}-\kappa_{i-1})/\sqrt3 ,
\]
where $A_i$ uses $n_i$ and indices are cyclic. The assumed uncut form is
\[
 Q_{\Sigma^*}(u,v)=\sum_f\int_f(\nabla_f u_f\cdot\nabla_f v_f-|A_f|^2u_fv_f)
   +\sum_e\int_e\sum_i q_i u_i v_i .
\]
The plus sign agrees with the cyclic expression $\sum_i\kappa_i v_i\,\sigma(v_{i+1}-v_{i-1})/\sqrt3$ since $v_i(v_{i+1}-v_{i-1})=v_{i-1}^2-v_{i+1}^2$.

Lipschitz stationarity (prop:lipschitz_stationarity) means zero first derivative along $I+t\psi$ for every periodic Lipschitz field $\psi$. It also follows by integration of the tangential divergence on each face, cancelling the pressure term by R1 and the conormal terms by balance. The omitted tip boundaries have length $O(r)$ and vanish in the limit. For ambient $C^2$ fields assume the second derivative is $Q(v,v)$, $v_f=\psi\cdot\nu_f$. Indeed the flow differs from the straight path by $t^2 D\psi\,\psi/2+o(t^2)$ in $C^1$. Area Jacobians and volume determinants are smooth near identity, so their second derivatives along these paths differ by $\delta\mathcal L[D\psi\,\psi]=0$. The quadratic Taylor coefficient in either case is $Q/2$. N5 extends this computation to the gauge displacement.

Assume $Q(T_{1u},\mathcal H_{\rm coup})=0$ and
\[
 \alpha_G\|\nabla v\|_2^2-C_G\|v\|_2^2\le Q(v,v)\le M_Q\|v\|_{H^1}^2,\qquad
 Q(v,v)\ge\mu_{\rm cert}\|v\|_2^2\quad(v\in\mathcal V_0\cap T_{1u}^{\perp_{L^2}})
\]
with the first two bounds on the entire coupled space, positive $\alpha_G,\mu_{\rm cert}$ and finite nonnegative $C_G,M_Q$. Write $c_0=\alpha_G\mu_{\rm cert}/(\mu_{\rm cert}+C_G+\alpha_G)>0$. Equivalently for our use one may supply the resulting coupled $H^1$ coercivity on this complement and continuity directly.

[CONDITIONAL on Goal B c_0 > 0] **Theorem 1.3.** Fix $0<\alpha<\alpha_{\max}$. There exists $\delta_0(\alpha)>0$ such that the following holds for every $E\in\mathcal S_\alpha(\Sigma^*,\delta)$ of N1, $0<\delta\le\delta_0$. This means the same incidence, small vertex shifts, small edge parametrization differences and small graph differences on the moving projected Jordan disks using extensions recentered at the shifted corners. Equivalently one can start with a sufficiently small stratified homeomorphism after removing a translation. There is a centering translation of size $O(\delta)$ after that alignment, with a gauge displacement $\Psi$ and normal part $\varphi_f=\Psi\cdot\nu_f^*$ orthogonal to translations. For a finite $C_{\rm slave}(\alpha)$,
\[
 P(E)-P_*\ge \tfrac{c_0}4\|\varphi\|_{H^1}^2
 \ge \frac{c_0}{4C_{\rm slave}^2}\|\Psi\|_{H^1}^2,\qquad
 P(E)-P_*\ge c_L(\alpha)D(E)^2,\qquad
 c_L(\alpha)=\frac{c_0}{16P_* C_{\rm slave}(\alpha)^2}.
\]
Zero deficit characterizes labelled translates. Competitors need not satisfy an angle law.

[CONDITIONAL on Goal B c_0 > 0] **Theorem 1.1(ii).** Reduce the positive exponent of the local set regularity theorem to $0<a\le\beta$ and take $\alpha_*=a/6$. For each $0<c_*<c_L(\alpha_*)$ there exists $\varepsilon>0$ such that **every** labelled partition into eight sets of finite perimeter and volume one with $D(E)\le\varepsilon$ satisfies $P(E)-P_*\ge c_*D(E)^2$. Only torus translations are quotiented out. There is no restriction on symmetry, connectedness or topology.

**Theorem 1.4.** G1 gives $P(E)-P_*\ge-C_5 D(E)^{4/5}$ for all partitions without using B. [CONDITIONAL on Goal B c_0 > 0] G7 improves this to $-m_*D(E)$ at equal volumes near the translation orbit.

Constants in $\lesssim$ or $O(\cdot)$ may depend on the fixed reference geometry and displayed exponents. After cutoffs and charts are fixed they may depend on those choices. The second-variation identity is used in N5. Dependence on the coercivity constants enters in N6 and subsequent selections. No such constant depends on an individual small displacement, shell or selection index.

## Certified geometric estimates

**Reproducible integer enumeration.** Work in quarter units modulo 8, retaining an adjacent pair of site lifts for each representative. In label order use sites
\[
 (000),(444),(204),(604),(420),(460),(042),(046).
\]
Each triple of digits denotes its three coordinates. Start with the identity, use a last-in first-out stack, left-multiply by the three coordinate sign changes in order, the transposition of the first two coordinates followed by translation $(444)$, and then the cycle $(x,y,z)\mapsto(y,z,x)$. Append and push unseen actions in discovery order. The translations are invariant modulo 8 under signed permutations. This gives 48 distinct actions preserving the sites, one per signed permutation. The translation is $(444)$ exactly for odd permutation parity. For F1, F2, F3 use midpoint and label representatives $(102\mid 0,2),(123\mid 2,6),(004\mid 3,2)$ respectively, where the F3 first site uses the neighboring lift. Apply the actions to the midpoint and both labels. Within each orbit the midpoint stabilizer preserves the unordered pair and the projected disk. Its respective orders are $2,2,8$, giving $24,24,6$ distinct faces. A chamber swap reverses the normal. The midpoints distinguish all 54 faces.

In Cartesian coordinates divide site digits by four. Normalize each of the following direction vectors separately. They give the two planar axes and the positive height axis in the representative order.
\[
\begin{array}{c|ccc}
 &U&V&n\\\hline
 F1&(-2,0,1)&(0,1,0)&(1,0,2)\\
 F2&(-1,0,1)&(-1,-1,-1)&(-1,2,-1)\\
 F3&(0,1,0)&(0,0,1)&(1,0,0)
\end{array}
\]
For F1 take origin zero, for F2 take $(1/2,1/2,1/2)$, and for F3 take $(0,0,1)$. Use affine projections for points, linear ones for displacements. For F1 and F2 $U\times V=-n$ after normalization. Reverse coordinate order for oriented area, and account for determinant and chamber-order signs under transport. To see the full incidence explicitly, write $A=(0,b_k,a_k)$, $U_0=(s_i,s_i,s_i)$, $D=(0,1/2,1)$, $B=(a_k,0,b_k)$ for the center vertices. Put $m(x,y,z)=(x,-y,z)$, $o(x,y,z)=(1-z,1-y,1-x)$ and $j(x,y,z)=(x,y,2-z)$. Use the cycles $(A,U_0,B,mU_0,mA)$, $(D,A,U_0,oU_0,oA)$ and $(mA,A,D,jA,jmA,mD)$ respectively, reversing the first two to orient by $n$. Acting on their endpoints modulo periods and identifying unordered consecutive pairs gives the 92 edges. Three cycles meet at each, and the six sectors at each of the 46 vertices link the four rays in all six pairs. The labels in the numerical enumeration use the normal from lower to higher. Either orientation gives the same $Q$ when the signs above are used.

### Transport from the welded center

The center fan axes in planar coordinates are $(-.04,0),(.30,0)$, checked in both regular and terminal branches of the pinned curve producer. Radii are below $.439,.408$ and supports above $.3278,.2496$. The boundaries are simple with winding one. Positive support from every point in the radius-$.24$ kernel disk implies monotone polar argument and one intersection per ray. With $r=r_A$ the material estimate gives
\[
 \|DV\|_\infty\le 2r,\quad \|V\|_\infty\le2.8r,\quad
 |\Delta\nu|\le6r,\quad |\Delta\tau|\le4r .
\]
Here and in the next estimates differences are taken at corresponding material points. To see the first bound, aim a sector of half-angle $\delta_c=.55$ and depth $a d_0$ with $a=.8$ at the kernel center. Each ray reaches the disk since $.45\sin(.55)<.24$. The far intersection is at least $.24$ away by concavity of $s\cos\delta_c+\sqrt{.24^2-s^2\sin^2\delta_c}$ on $[0,.45]$ and evaluation at the endpoints. Average the first-order Taylor formula for $DV$ backwards to the apex. The affine contribution is bounded by the jet norm. The squared dual weights for the remaining average of $DV$, the linear term and the integral of $D^3V$ are at most
\[
 \frac{d_0}{\delta_c}\left(\frac{(1+a)^3}{a^2},\ \frac{1+a}{2},\
              \frac{-a-\log(1-a)}2\right)
\]
componentwise. Indeed at radius $t$ the weight distance is between $d_0-t$ and $d_0+t$. Use sector area $\delta_c a^2d_0^2$, mean squared radius $a^2d_0^2/2$ and bound the integral remainder by the angular mean of $\int_0^{ad_0} t|D^3V|\,dt$, with squared dual factor $\int_0^{ad_0} t/(d_0-t)\,dt/(2\delta_c)$. The Taylor estimate follows first inside the chart by local Sobolev approximation, then up to the sides by R1's weighted continuity argument, independent of the numerical embedding. One plus the sum is below four. A path from a vertex through the fan center costs at most $.90$, giving the second bound. The area vector changes by at most $\sqrt2(1.02)2r+4r^2<3r$. Normalization of a vector of original length at least one costs at most twice its change, proving the remaining two bounds.

For planar points $x,y$ shrink the kernel disk toward them with radius fraction $b=|x-y|/(.48+|x-y|)$. The disks touch, yielding an interior path of length $\le2b(.45+.24)\le2.875|x-y|$. Thus planar transport has lower Lipschitz factor $1-5.75r$. The welded slope bounds $.107570,.171707$ give true slopes below $.108,.172$ by $(p+2r)/(1-2r)$. The F3 filling remains planar with edge displacements inherited from its neighbors.

### Site geometry and lifts (C2-G1)

**C2-G1.** For a site $z$ the unit support means $(x-z)\cdot N_{\rm out}(x)$. The two F1 unit supports exceed $.404055,.425593$, both F2 supports exceed $.456680$ and F3 gives exactly $.5$. Thus all exceed $.37$. Cone each closed face to each incident site by $(1-t)z+tx$ for $0\le t\le1$, identifying lateral triangles within each chamber. This is the degree-one coning of Goal A. Positive support gives local radial inverses on the closed sheets by extension. Each fiber of the compact coning complex is finite, with an apex counted once. Interior regular values approaching any isolated preimage have positive signed count in its neighborhood. Thus each local degree is positive, and degree one gives a homeomorphism, including on seams.

To test a radius upper bound directly, take the two adjacent sites in the same lift, using the actual frames and both signs. On center F1 the common planar foot is zero and the site normal coordinates are $0,\sqrt5/2$. Height at the V10 vertex $(a_k,0,b_k)$ is $(a_k+2b_k)/\sqrt5\in(.547,.550)$. With $.63989<a_k<.63990$ and $.29294<b_k<.29295$ from the four-limb center coordinates, the path through the fan center and the slope bound give height in $[.448,.649]$ and planar distance below .49. The largest normal distance is below .68. On F2 the planar foot is $(1/\sqrt8,0)$, the sites have normal coordinates $\pm\sqrt{3/8}$ and the center is odd across $v=0$. Thus $|h_2|<.079$ and planar distance is below .505. Check
\[
 \max\left(\sqrt{.49^2+.68^2},\sqrt{.505^2+(.079+\sqrt{3/8})^2}\right)+2.8r<.89 .
\]
On F3 the foot is $(0,0,1)$ with normal offsets $\pm.5$. Use $|y|\le.5$, $|1-z|<.401$ at the center. In the bottom quarter e12 has $|dz/dy|\le\sqrt5(.11)/(2-.11)<.131$ and runs to $(b_k,a_k)$ in $(y,z)$. For e24 differentiate the F2 equation $x=0$ along the arm to obtain $(\sqrt3+h_u)u^\prime=-(\sqrt2+h_v)$. Thus the e24 equation gives $-1.03<du/dv<-.64$, with both $y,z$ decreasing from $(.5,1)$ to that endpoint. Mirror these bounds and maximize the planar radius on the boundary. Add $2.8r$ for the true boundary. Thus $\sqrt{.5^2+.5^2+.401^2}+2.8r<.89$. This proves lift diameters below 1.78. The period margin exceeds $.22$.

The center disks about the **site feet** have radii at least $.3278-.04$ on F1 and $.2496-|1/\sqrt8-.30|$ on F2 by the fan supports. For F3 the bulk `planar_mirror_lower` components exceed .28335 and .18427. The boundary homotopy keeps the feet inside by winding and moves the projected boundaries by at most $2.8r$. Thus every closed radius-.14 disk is strictly interior. This test also supplies the B4 supports without moving the bump locations with an unknown graph parametrization.

### Angles and chords (C2-B1 and C2-B2)

**C2-B1 and B2.** The true slopes $(p+2r)/(1-2r)$ as upper bounds are below $.108,.172$ for F1,F2. F3 is planar. Projecting two unit rays of dot product $-1/3$ with normal components bounded by $p_0=.172$ puts their cosine between $(-1/3-p_0^2)/(1-p_0^2)$ and $-1/3+p_0^2$. Projection is invertible on the convex sector. All 276 angles are in $(107.599^\circ,112.083^\circ)$, with sine above $.92$ and $\alpha_{\max}>1/2$. The two reflected projected pentagons have chords in $(.31,.60)$ and disjoint chord separation above $.29$. Arm offsets are below $.019$. On each of e12, e24, e48 and e8, integration of the tangent projection gives length/chord at most $1/\cos(.06)$ in the center plane. With $M=.175/\cos(.06)$, transport of the tangent and both chord ends gives
\[
 c_{\rm edge}\ge\frac{\cos(.06)-M^2}{1+M^2}-4r-\frac{4(2.8r)}{.31}>.93861,
 \qquad c_{\det}\ge\sqrt3\,c_{\rm edge}/2>.81286.
\]

For clarity the center projected pentagons are given by the ordered triples
\[
 ((b_k-2a_k)/\sqrt5,0),\ (-s_i/\sqrt5,s_i),\ (a_k/\sqrt5,b_k)
\]
and
\[
 (1/\sqrt2,0),\ (a_k/\sqrt2,(1.5-a_k-b_k)/\sqrt3),\ (0,\sqrt3(.5-s_i)),
\]
completed by reflecting entries three and two across the first axis. The third vertex parameter satisfies $.40804<s_i<.40805$. These are orthogonal projections of the center vertices. For disjoint chords take the larger of the two supporting-line distance bounds, using zero on a straddle. Deviation below $.06$ radians gives offset $\le .30\tan(.06)<.019$. Each orbit has a curved incident face. Normalizing the change of the endpoint difference costs $4(2.8r)/.31$, giving the stated tangent-to-chord bound. For two incident normals the absolute determinant with the unit chord is $\sqrt3/2$ times that cosine.

### Isolation at $r_0=10^{-5}$ (C2-B3)

In the two curved projections the center .125 caps meet just their two arms by the preceding disjoint-chord test, since $(.29-.019)(1-5.75r)>.125$. The lower Lipschitz factor keeps the .01 collars separated after perturbation. For F3 use the preceding mirror coordinates. In the lower half e12 has $|y|\le b_k$, $z$ within $.131b_k$ of $a_k$, e24 in the right quarter has $b_k\le y\le.5$ and $a_k\le z\le1$, with monotone $y,z$. Reflect across $y=0$ and $z=1$. The endpoints are $(\pm b_k,a_k)$ and $(\pm.5,1)$ and the reflected lower endpoints. The boxes and monotonicity separate each tip from every nonincident arm by more than .01 after perturbation. The two adjacent halves on the same e12 count as one arm through its midpoint. On the other half of e24 the separation from a lower 24k point follows from the $z$ gap. Distinct same-face corners are separated as well. A perturbation bound for F3 positions on its boundary comes directly from the adjoining F1/F2 material chart.

To exclude unrelated torus pieces use the homeomorphic abstract coning of Goal A. Around any tip $v$ retain on each incident face just the patch of **spatial** radius .005 about it. Its boundary on the surface consists of its two adjacent arms and the outer cut. In the curved charts single radial crossings follow from C2-B2's planar chord control on the center, the .12 tangent-to-radius bound, the slope bound and the derivative perturbation. In F3 use the preceding monotone boxes and the same spatial arm bounds inherited from the curved faces. For curved graphs radial level sets have no interior critical points there since the height difference divided by projected separation is below .51 and slope below .172. Monotone edge radii give one intersection with each side. Proper continuation from the tangent sector then gives one arc on each shell.

Cone these patches to **both** adjacent sites. The lateral triangles over the incident arms glue in pairs within each chamber. The tip is interior to this union in the abstract complex, and its only possible frontier is over the outer cuts or at the sites. For a point $x=(1-t)z+t b$ from a cut point $b$ to its site $z$, take the compatible lift. Write $a=|x-v|$ and use $P$ for projection on the face plane. C2-G1's site geometry gives $|(v-z)\cdot n|>.44$, $|P(v-z)|<.51$ on F1,F2. The preceding path estimate gives $|(b-v)\cdot n|\le .51|P(b-v)|$ by the initial 2.875 bound, perturbed by the bi-Lipschitz factors, and true slope $<.172$. Hence
\[
 t|P(b-v)|\le a+.51(1-t),\qquad
 .44(1-t)\le a+.51\big(a+.51(1-t)\big).
\]
Thus $1-t<9a$ and $|b-v|\le\sqrt{1+.51^2}(1+9\cdot.51)a/(1-9\cdot10^{-4})<8a$ when $0<a\le10^{-4}$. For $a=0$ the two inequalities force $t=1$ and $b=v$. In either case a cut point cannot occur when $a\le10^{-4}$ since the cut radius is $.005$. For F3 the height difference vanishes, site offset is .5, and the same conclusion holds even with planar distance .65 from the site foot. Other period shifts cannot be this close since both points are inside the same lifted site ball of radius $<.89$ and the period is 2. Thus the whole spatial ball of radius $10^{-4}$ lies inside this union. Its only interfaces are the retained patches, with no other vertices.

In particular all spatial tips are separated by more than $8r_0$ and nonincident strata by more than $4r_0$ from each tip. In each projected polygon different tips are more than $.02$ apart and unrelated arms are more than $.01$ away. For the spatial monotonicity used above, planar tangents and initial secants deviate from the same chord by at most $.06$ each. Their lifted dot product, before normalization and per unit planar lengths, is bounded below by $\cos(.12)-.175^2/\cos(.06)-4r(1.02)-4r^2>0$. The same calculation without the height term works for the transported projection. Thus the $4r_0$ planar disks isolate single corner sectors.

# Part I. A posteriori regularity and tip asymptotics

## R1. From the weighted zero to physical graphs

For a compatible oriented graph of height $h$ and fixed axis $n$, set $W=(1+|Dh|^2)^{1/2}$. The normal is $(n-Dh)/W$. The physical zero gives
\[
 \operatorname{div}_f N=-\operatorname{div}(Dh/W)=p_{bc},\qquad
 \operatorname{tr} A=-p_{bc}.
\]
Thus the trace on a representative F1 is $-\Delta p^*$, while on F2 and F3 it vanishes. Reflection makes F3 flat.

On a shell of radius $a$ the rescaling $V_{\rm rem}(a\,\cdot)/a$ has $H^3$ norm bounded by $Ca^{1/2}$ times the shell energy norm, by changing variables in all four weights on that shell. Alternatively $|D^2V|^2\in W^{1,1}$ by weighted Cauchy–Schwarz, hence $D^2V\in L^4$ on these bounded Lipschitz polygons. Morrey gives $C^{1,1/2}$, and the welded graphs themselves have the required initial regularity by the center derivative and arm estimates. Inverting the planar part preserves this class by the lower factor $1-5.75r_A$. This gives $C^{1,\gamma}$ up to either side for every $0<\gamma<1/2$. Only on open faces does interior uniformly elliptic graph regularity immediately give $C^{2,\gamma}$ and then all orders. One can first differentiate the divergence equation by interior difference quotients and apply the scalar divergence Schauder estimate. Artificial symmetry cuts are internal seams with matched values and slopes, so opposing weak fluxes cancel there.

Indeed the $L^1$ norm of $D|D^2 V|^2$ is at most $2\|d_0^{-1/2}D^2V\|_2\|d_0^{1/2}D^3V\|_2$ and the function itself is integrable. The two-dimensional $W^{1,1}\to L^2$ embedding applies. For the center, $\|D^2h\|\le .23 d_0^{-.36}$ is fourth-power integrable and projected arm curvature $\le .13 d_0^{-.36}$ gives the corresponding side regularity by integration and radial monotonicity.

The exact residual supplies the CMC equations on physical interiors and the angle law up to every open edge by continuity. On e48 the two transverse conditions govern F1b, F2, F1a with the signed cyclic convention. On e12 and e24 the single condition plus reflection supplies the full triple with F3 and two F1 or two F2 copies respectively. The e24 motion is free in the transverse mirror direction. On e8 the three F2 sheets rotate about the straight axis. At the ends the tangent cones are the exact tetrahedra of Goal A.

## R2. Boundary regularity with pressure

**Claim.** Every open edge and incident sheet up to that edge is real analytic locally. On annuli at tips the rescaled derivatives of each fixed order obey linear estimates in the initial rescaled deviation and scaled pressure.

Locally there are exactly three distinct embedded multiplicity-one hypersurfaces in Euclidean dimension three with only a common one-dimensional boundary. It and the sheets are $C^{1,\gamma}$ to the side, interiors are smooth, the angle is constant and nondegenerate and the conormals sum to zero. The minimal equation holds for all three sheets at e24 and e8. It fails for the two F1 sheets at e12 and e48. A common graph projection can be chosen with depth axis along one conormal, with other projected depths $-1/2,-1/2$ and different slopes $\pm\sqrt3$ on that side. Thus even a hodograph using the difference of those heights has a nonzero depth derivative. We prove the result directly for all four types, retaining the pressure terms.

**Flatten the unknown boundary simultaneously.** At the edge point center and rotate to the tangent $T$, three inward directions $\eta_i$ and $n_i=T\times\eta_i$. The $n_i$ sum to zero and $\sum n_i\otimes n_i=(3/2)I$ transversely. In common half-disk coordinates $(s,d)$ put
\[
 L_i(u)=\eta_i\cdot\tfrac23\sum n_j u_j,\qquad
 X_i=sT+(d+L_i(u))\eta_i+u_i n_i,\qquad \sum u_i(s,0)=0.
\]
To obtain the coordinates, project each small-slope sheet on its own tangent half-plane and flatten its projected $C^{1,\gamma}$ boundary, extending the height across by $3h(s,-d)-2h(s,-2d)$ in flattened coordinates on the other side. On a smaller patch solve $u_i=h_i(s,d+L_i(u))$ by contraction, since the extended slopes are small after dilation. The inverse matrix of this finite system is uniformly bounded, as are its Hölder norms by the product rule. At $d=0$ the actual common point solves it by the frame identity. The derivatives of the planar depths are $1+O(|Du|)>0$, so $d>0$ uses only physical sheets. In the interior all coordinate changes are smooth.

With $A_0(Du)$ the sum of the three area densities, summand $i$ is
\[
 \sqrt{(1+\partial_d L_i)^2+u_{i,d}^2+
 ((1+\partial_dL_i)u_{i,s}-(\partial_sL_i)u_{i,d})^2}.
\]
Its linear term is $\partial_dL_i$, summing to zero. Its quadratic term is $|Du_i|^2/2$. Hence $DA_0(0)=0$, $D^2 A_0(0)=I$. For local tests $v$ with zero sum on the side, the three velocities $L_i(v)\eta_i+v_i n_i$ coincide there. Integration of first variation on $d>\epsilon$, followed by the continuous trace limit, gives
\[
 \int DA_0(Du):Dv=\int b(Du)\cdot v,\qquad
 b(Du)\cdot v=\sum p_i (X_{i,s}\times X_{i,d})\cdot(L_i(v)\eta_i+v_i n_i)
\]
where $p_i=a(p_b-p_c)$ in the orientation of the cross product at physical scale $a$. Thus the coefficients are analytic in the slopes and all fixed-order norms of $b$ on the small slope ball are $O(a\max |p_{bc}|)$ at scale $a$. The natural condition is projection of the depth flux onto the zero-sum space equal to zero. At zero slope a decaying mode $c\exp(i\xi s-|\xi|d)$ satisfies $\sum c_i=0$ and $|\xi|P c=0$ for the zero-sum projection $P$, hence $c=0$ for $\xi\ne0$. This gives uniform complementing and strong ellipticity on small patches.

### Strip Inverse Lemma

Let $\mathcal D=(\mathbb R/8\mathbb Z)\times(0,2)$ with coordinates $(s,d)$. Let $Y\subset H^1(\mathcal D;\mathbb R^3)$ have zero upper trace and lower trace in $M_0=\{z:\sum z_i=0\}$. For $0<\sigma<1$ let $Y_\sigma=Y\cap C^{1,\sigma}(\overline{\mathcal D})$ with the latter norm. For data $F\in C^{0,\sigma}(\overline{\mathcal D};\mathbb R^{3\times2})$, $f\in C^{0,\sigma}(\overline{\mathcal D};\mathbb R^3)$ define $\ell(v)=\int(F:Dv+f\cdot v)$ on $Y$. There is a unique $z=S\ell\in Y$ satisfying
\[
 \int Dz:Dv=\ell(v)\quad(v\in Y),\qquad
 \|z\|_{1,\sigma}\le C_\sigma(\|F\|_{0,\sigma}+\|f\|_{0,\sigma}).
\]
The solution belongs to $Y_\sigma$. The inverse is linear and bounded for the quotient norm given by the infimum of the displayed data norms over representations of $\ell$.

**Proof.** Both spaces are closed kernels of the upper trace and the sum of lower traces, continuous into $H^{1/2}$ and $C^{1,\sigma}$ respectively. The vertical fundamental theorem and zero upper trace give Poincaré. Lax–Milgram supplies the unique weak solution and bounds its $H^1$ norm by the data. Two representations of one functional give a difference with zero gradient by testing against that difference, hence identical solutions.

Rotate the three components by an orthogonal matrix with first row $(1,1,1)/\sqrt3$. The first component has Dirichlet data zero at both ends. The other two have upper Dirichlet data and lower conormal condition $(Dz_j-F_j)\cdot n=0$ in the weak sense. Each equation is $-\Delta z_j=f_j-\operatorname{div}F_j$ in the rotated variables. Use Gilbarg–Trudinger, [*Elliptic Partial Differential Equations of Second Order*, second edition](https://doi.org/10.1007/978-3-642-61798-0), Theorems 8.32 and 8.33 (interior and Dirichlet divergence Schauder estimates). Their local versions on smaller disks and Dirichlet half-disks bound $C^{1,\sigma}$ by the sup norm and Hölder data. Here the leading matrix is the identity. We give the conormal reduction to the interior estimate explicitly.

On the lower half-chart write $g(s)=F_{j,d}(s,0)$. Subtract $H(s,d)=d(\zeta_d*g)(s)$, using a smooth compactly supported mollifier of integral one at scale $d$. This has zero trace, $H_d=g$ on the side and $\|H\|_{1,\sigma}\le C\|g\|_{0,\sigma}$. Indeed cancellation in each differentiated kernel gives $|DH-(0,g(s))|\le C d^\sigma [g]_\sigma$ and $|D^2H|\le C d^{\sigma-1}[g]_\sigma$. Compare points closer than half their depth by integration and all other pairs by the boundary estimates. Now $F_j-DH$ has zero normal trace. Reflect $z_j-H$ evenly, its new tangential flux and $f_j$ evenly, and its new normal flux oddly. All data are Hölder and adding the two reflected tests gives the interior weak equation without a seam term. Local boundedness on the smaller charts follows from the scalar local $L^2$ to sup estimate (ibid., Theorem 8.17), using the same reflection for the natural modes. For zero Dirichlet data odd reflection of the solution and scalar source, odd tangential and even normal flux suffice for that boundedness estimate with bounded data. One can apply the Schauder bounds first to smooth approximations of the data with uniformly bounded Hölder norms. The constant-coefficient solutions are smooth up to each separate boundary by tangential difference quotients and the equation for the second depth derivative. Energy convergence and passage of the uniform Hölder inequalities then give the claimed estimate for the original data. A finite periodic cover has no junction between boundary types. This proves the lemma.

### Analytic dependence on tangential shifts

On the rescaled patch choose $0<\sigma<\gamma<1/2$. Multiply $u$ by a smooth cutoff supported there up to the bottom and equal to one on a smaller half-disk. Extend by zero on the strip to get $w\in Y_\sigma$.

Let $R$ denote the weak nonlinear operator (left minus right) on this strip. Thus $R(z)[v]=\int(DA_0(Dz):Dv-b(Dz)\cdot v)$. Its residual $R(w)$ annihilates tests supported where the cutoff is one. For a smooth $\chi$ compactly supported there up to the bottom, equal to one nearer the point, use $F_\lambda(s,d)=(s+\lambda\chi(s,d),d)$. Pull both unknown and test through this change of coordinates to get $R_\lambda$. Its coefficients acquire only $DF_\lambda^{-1}$ evaluated at the corresponding image (the inverse matrix of $DF_\lambda$) and the determinant. There is no composition with unknown spatial data. More explicitly replace $Dz,Dv$ by $Dz(DF_\lambda)^{-1},Dv(DF_\lambda)^{-1}$ and multiply both integrands by $\det DF_\lambda$. In particular
\[
 S\{R_\lambda(w\circ F_\lambda)-R(w)\}=0
\]
because changing the test only changes it in the homogeneous patch. This equation in an independent variable $z$ replacing $w\circ F_\lambda$ is analytic from the strip space to itself by the Hölder algebra. At $(0,w)$ its derivative in $z$ differs from identity by at most $C(\|w\|_{1,\sigma}+a\max|p_{bc}|)$. Shrink the patch so this is below $1/2$. On a fixed small complex parameter disk this remains a contraction after subtracting the equation from $z$ on a fixed small ball, and the value of that iteration at zero is $O(\|w\|_{1,\sigma}+a\max |p_{bc}|)$. The fixed point is analytic and has this same bound. Real compositions converge in $C^{1,\sigma}$ since the original exponent is larger, so uniqueness identifies the branch. Cauchy estimates bound every $\partial_s^j u$ in $C^{1,\sigma}$ on the smaller half-disk linearly in the same size, with constants depending on $j$.

The interior strong equations solve for $u_{dd}$ by the positive depth block, with right side analytic in $Du,u_{ss},u_{sd}$ and scaled pressure. This extends the second derivatives to the side with $C^{0,\sigma}$ bounds, then differentiation supplies every fixed order by induction. For analyticity, $U=(u,u_s,u_d)$ satisfies a first-order analytic system $\partial_d U=F(U,\partial_s U)$ with analytic initial profiles at any fixed depth by the parameter argument. The analytic Cauchy theorem gives joint analyticity up to the edge. To justify uniqueness here even among these tangentially analytic solutions, the parameter bounds give a common complex $s$ disk with uniform sup bounds for $U$ and $\partial_s U$, continuously differentiable in depth on a smaller disk by the equation. The difference from the analytic solution obeys $\partial_d Z=B Z+C\partial_s Z$ with bounded holomorphic coefficients. Iterating the integral equation $k$ times across a fixed disk-width loss $b$ in $k$ equal steps gives the factor $(C'(1+k/b)|d|)^k/k!$, tending to zero for sufficiently small depth. Thus their germs agree. Interior analyticity follows also by the same parameter method with both translations on a compactly localized disk with zero Dirichlet data. The analytic immersions recover analytic physical strata. Smoothness and bounds concern those strata, with no extra regularity asserted for arbitrary material gauges.

On unit dyadic shells around an exact tip take finitely many such edge half-disks and interior disks of uniform relative size by separated limiting rays and initial $C^{1,1/2}$ closeness. Use $\gamma=2/5$ and local tangent frames, then return to tip frames. The normalized deviations, including the common curves, are $O(a^\gamma)$ in $C^{1,\gamma}$, and scaled pressure is $O(a)$. The preceding bounds are linear in this size for each order. In physical units the remainders are $O_c(r^{1+\gamma})$, where $O_c(r^b)$ means that every fixed number of $r\partial_r,\partial_\theta$ derivatives obeys the same bound on closed angular shells. This uniformity is needed for R3. Pointwise analyticity by itself supplies no such constants.

## R3. Spectrum and expansion at a tetrahedral vertex

Use the exact cone, with angular length $l=\arccos(-1/3)$ on each of the six intervals. Use projection along each limiting ray as common radial parameter on its displaced edge. It is strictly increasing near zero. Extend the component of the displacement in the sector plane by linear interpolation of its two end values in angle, and evaluate the actual normal height $u$ in these shifted coordinates. These maps are the identity plus $O_c(r^{1+\gamma})$ with first derivatives close to identity. They map the boundary rays to the projected arcs and cover a smaller corner by injectivity and degree. Here $O_c$ also controls traces on the moving sides by the shell bounds. The end displacement is transverse to the ray and determined by the three normal traces by the $2/3$ frame formula. In particular an improved bound on those traces improves the tangential extension with no loss of conormal order. Use the same masks on permuted sectors.

Denote the limiting unit rays by $t_i$, $0\le i\le3$. In sector $ij$ orient the normal by $t_i\times t_j$ normalized, measure angle from $i$ and change sign at the other end to use the outgoing-ray-first convention. Let $M$ be the space of twelve end values with row sums zero, and $P$ its orthogonal projector. The value constraint is exactly $u_{\rm ends}\in M$ because at ray $i$ the three normals $n_{ij}=(t_i\times t_j)/|t_i\times t_j|$ sum to zero and span $t_i^\perp$. The same signed endpoint convention applies to derivative traces. Linearizing the area normal equation at a plane gives $\Delta u$, since pure in-plane shifts keep the plane fixed. For conormal balance the first variation of an inward unit conormal has transverse component $(\partial_{\rm inward}u)n_{ij}$ and a longitudinal component from rotation of the common tangent. The latter sums to zero by the original balance. The three transverse components sum to zero exactly when the signed derivatives are equal. In scaled derivative norms the nonlinear residual is therefore
\[
 \Delta u=p_f^{\rm graph}+O_c(r^{2\gamma-1}),\qquad
 P\partial_{\rm out}u=O_c(r^{2\gamma}),\quad
 p_f^{\rm graph}=-(p_b-p_c)
\]
for the chosen orientation. Indeed the interior coefficient error is $O_c(r^\gamma)$ times a second derivative $O_c(r^{\gamma-1})$, with any scaled pressure error of higher order. The angle remainder is quadratic in first derivatives. The physical outward derivative in this formula is the flat sector derivative $\pm r^{-1}\partial_\theta$. Pressure jumps telescope in the signed rows, so $p_f^{\rm graph}r^2/4$ has allowed values, zero angular flux and the required constant Laplacian.

**Link calculation.** The angular operator $L=-\partial_\theta^2$ from the closed nonnegative form on $H^1$ with endpoint traces in $M$ has compact resolvent, with the zero projected outward flux condition. For $\sin(zl)\ne0$, solving on each interval gives the signed flux map $z(\cos(zl)I-PJ|_M)/\sin(zl)$, where $(Jv)_{ij}=-v_{ji}$. On row constants the complementary compression is minus the normalized adjacency of $K_4$, with eigenvalues $-1,1/3,1/3,1/3$. From $J^2=I$ the off-diagonal block sends the latter three directions injectively to the $-1/3$ eigenspace on $M$. The remaining skew and symmetric row-zero arrays have dimensions three and two and eigenvalues $+1$ and $-1$. Thus below $2t$, $t=\pi/l$, the nonexceptional positive roots are $1$ and $n=2t-1$. Frequency zero gives the skew constant triples. At $t$ write $u_{ij}=v_{ij}\cos(t\theta)+b_{ij}\sin(t\theta)$. Reversal gives $v_{ji}=v_{ij}$ and $b_{ji}=-b_{ij}$. Equal outward derivatives make $b$ constant within each row, hence zero by the triangle. Opposite pairs of $v$ agree, with the three resulting values summing to zero. These are all the modes at $t$. In particular there is no eigenfrequency 2. Simplicity of the positive radial roots within each angular eigendirection excludes a logarithm at $t$.

**Weight shift with estimates.** Subtract the pressure polynomial and cut off radially away from the tip. Put $s=\log r$. Multiply the interior equation by $r^2$ and the flux by $r$. Lift the remaining flux by endpoint-supported smooth angular functions with zero end value and prescribed signed outward derivative, multiplied by the individual projected flux components. This costs $O_c(r^{1+2\gamma})$ by R2. The remainder $w$ satisfies homogeneous link conditions and $(\partial_s^2-L)w=f$, with $f=O_c(e^{(1+2\gamma)s})$ at $-\infty$ and cutoff errors away from the tip.

For a weight $b>0$ avoiding the frequencies solve in $e^{-bs}w\in L^2(ds\,d\theta)$ by Fourier transform in $s$ and link eigenfunctions with frequencies $\lambda$. The multiplier is $((b+i\xi)^2-\lambda^2)^{-1}$. Its absolute value times $1+\xi^2+\lambda^2$ is bounded for fixed $b$ by separation and the large-frequency bound. Apply it also to each $s$ derivative of the forcing. The equation then recovers higher ordinary angular derivatives on each closed interval by induction, without imposing higher boundary compatibility on $f$. Sobolev on overlapping bounded strips yields $O_c(r^b)$. Start at $b=1.3<1+\gamma$, where the given solution is already in this space, and solve also at $b'=1.75<1+2\gamma$. The difference solves the homogeneous equation. Each projection lies in the lower weighted space at $-\infty$ and the upper one at $+\infty$. Among $e^{\pm\lambda s}$ and the zero-frequency $1,s$, only $e^{ts}$ qualifies. Completeness thus gives the leading term with remainder $O_c(r^{1.75})$. The recovered tangential extensions improve to $O_c(r^t)$. Repeat with $\gamma=t-1$ and upper weight $n-\epsilon$ for any $0<\epsilon<n-2$. Writing $c_v\Phi_v$ for the resulting vector in the cosine eigenspace (zero allowed), the result in the specified coordinates is
\[
 u_f=c_v r^t\Phi_{v,f}(\theta)+p_f^{\rm graph}r^2/4+O_c(r^{n-\epsilon}).
\]
Undoing the in-plane correction changes the leading term by $O_c(r^{2t-1})$ and the polynomial by $O_c(r^{1+t})$, with sectorwise smooth continuation of the profiles across the slightly shifted sides.

## R4. Symmetry and derivative estimates

In this paragraph use the sector indices local to each orbit, with $01$ chosen as a flat sector when available. An isometry permuting rays acts on the symmetric end arrays by permutation times its determinant, because the normals were defined by cross products. At 16i the order-three stabilizer cycles the three opposite pairs, whose common invariant value must be zero. At 24k the mirror swaps the last two rays. It fixes the first opposite pair as a pair and interchanges the other two. With its determinant sign the fixed array is proportional to $(0,-1,1,1,-1,0)$ in order $01,02,03,12,13,23$. At 6d the stabilizer preserves the partition $01|23$, generated by the two within-pair transpositions and a double transposition exchanging the pairs. The same line survives. At 24k the four potentially active sectors are two F1 and two F2, while at 6d they are four F2. All F3 sheets are flat. At 16i the three F1 and three F2 therefore have bounded curvature and are $C^{2,\sigma}$ for $0<\sigma<n-2$ in graph charts. There is no automatic $C^3$ conclusion there.

The mode is a cosine from an endpoint or a sine from the **centered** angle up to sign. A sine from an endpoint has zero radial second derivative along that ray. In the correct convention a nonzero coefficient gives Hessian norm $\sqrt2|c_v v_{ij}|t(t-1)r^{t-2}$ in tangent coordinates. The ray traces then recover the order of the transverse curvature on incident rays. The analysis requires no lower bound on the singular coefficients at 24k or 6d.

With $\beta=t-1=0.64426777\ldots$, the shell estimates give $|D^j(u-L)|\le C r^{1+\beta-j}$ through $j=3$ in every fixed transverse graph chart, by inversion of the uniformly transverse planar maps. The common curves satisfy the corresponding estimates in arclength from either end. Thus $|A|\le C_A d_T^{\beta-1}$, $|\nabla A|\le C_{A,1}d_T^{\beta-2}$ since $|D^2u|^2$ has the less singular order $r^{2\beta-2}$. Here $L$ is the tangent affine height, $d_T$ is distance to the actual torus tips and planar distances use the incident corners in the chosen lift. Nearby and remote scales are combined by compactness. On comparable shells use the derivative bound along uniformly short paths and on separated shells compare to the tip, giving the exact $C^{1,\beta}$ endpoint estimate. The normal has difference $O(r^\beta)$ from the limiting sector normal. Integrating $r^{p(\beta-1)}r\,dr$ gives $A,D^2u\in L^p$ for $p<2/(1-\beta)$, and $|A|^2$ on faces and $q$ on edges for $p<1/(1-\beta)$. All constants here are qualitative. In particular $\nu_f$ extends with exponent $\beta$ on each closed face. Only the upper bounds will enter the stability proof.

# Part II. Stratified nonlinear local minimality

## N1. Coordinates, reference extension and competitors

Fix $0<\alpha<\alpha_{\max}$, $q=1+\alpha$. Use
\[
 [g]_{\alpha,D}=\sup_{x\ne y\in D}|g(x)-g(y)|/|x-y|^\alpha,\qquad
 \|g\|_{1,\alpha;D}=\|g\|_\infty+\|Dg\|_\infty+[Dg]_{\alpha,D}
\]
with interior derivatives continued to the closure. On each face use the lift containing its two adjacent sites in the chosen frames, with coordinates relative to the fixed origin. Write $P_f$ for the base plane with normal $n_f$ oriented as the chosen normal at small slope, $\pi_f$ for projection, $x_f^*(y)=y+u_f^*(y)n_f$ over the closed projected disk $\overline\Omega_f$ and $J_0=\sqrt{1+|Du_f^*|^2}$. Vector subscripts $P,n$ denote planar and scalar height components. Measure face maps after composition with $x_f^*$. These charts are bi-Lipschitz by the path estimate and by flatness for F3. A reference edge has a chosen unit-speed parametrization $\gamma_e^*:[0,L_e^*]\to T$, with endpoints and chord taken in its continuous lift. In a compact open-edge subarc use the ordinary coordinates $\gamma_e^*(s)+y_1 b_1(s)+y_2 b_2(s)$ in a smooth orthonormal normal frame, shrinking the radius for injectivity. On face interiors use $x_f^*(y)+t\nu_f(y)$ locally. At endpoints use the conical coordinates of N2, which agree on each common ray. No fixed width of an open-stratum normal tube at the tips is required.

### Four-sample extension

For each projected tip $p=\pi_f(v^*)$ subtract $L_p$, the affine Taylor polynomial of $u_f^*$ there. On shells of radii $s\le4r_0$ the residual rescaled to unit size has $C^3$ norm $\le C s^{1+\beta}$ by R4. The two sides have uniformly regular rescaled charts separated on each such shell by transversality and compactness. In flattened coordinates $(z,d)$ with $d\ge0$ inside, extend the residual $H$ to $d<0$ by
\[
 \sum_{j=1}^4 a_j H(z,-jd),\qquad
 \sum_{j=1}^4 a_j(-j)^k=1\quad(0\le k\le3).
\]
The Vandermonde matrix is invertible. Tangential differentiation and the four identities match all derivatives through order three. Use a collar thinner than a quarter of the chart depth, a smooth partition on the enlarged unit shell, and a dyadic radial partition with derivatives of order $k$ bounded by $Cs^{-k}$. Cut off the residual away from the tip, with room beyond $4r_0$ on the outer chart, and add $L_p$ back. This gives a function $U_p$ on the plane, equal to $u_f^*$ on the disk portion within $4r_0$, smooth to order three off $p$, satisfying
\[
 |D^j(U_p-L_p)(y)|\le C |y-p|^{1+\beta-j}\quad(0\le j\le3).
\]
Comparison on nearby shells and through the center for distant shells gives $C^{1,\beta}$ locally with globally bounded derivatives of order one. Extend $u_f^*$ away from the radius-$r_0$ disks to a compactly supported $C^3$ function $U_{\rm reg}$ by ordinary side charts with the same reflection. Fix disjoint smooth planar cutoffs $\chi_p$ equal to one on $B_{5r_0/2}(p)$ and supported in $B_{3r_0}(p)$, valued in $[0,1]$. For vertex shifts $h_v=v-v^*$ of size $\le r_0/4$, set
\[
 U_{f,h}(z)=(1-\sum_p\chi_p(z))U_{\rm reg}(z)
       +\sum_{p=\pi_f(v^*)}\chi_p(z) U_p(z-h_{v,P}).
\]
Then $U_{f,0}=u_f^*$ on the reference domain. The heights include the competitor's vertical shifts in their differences from this planar recentering.

### Definition of $\mathcal S_\alpha(\Sigma^*,\delta)$

Require equal volumes and a labelled isomorphism of the closed perimeter supports, preserving face sides, cyclic incidences, the 46 matched tips, 92 open triple curves and 54 open sheets. Here the isomorphism means a matching of strata and their attaching cycles. Each matched edge admits an embedded $C^{1,\alpha}$ parametrization $\gamma_e$ on the same interval with the matched endpoints. Each closed face is a single normal graph in the fixed direction $n_f$ over the closure of the bounded Jordan component $\Omega_f(E)$ in the base plane, of height $u_f\in C^{1,\alpha}$. Its boundary is exactly the specified curves. The nearby lifts agree with the reference period choices along overlaps. For such a presentation require
\[
 \|E-\mathcal E^*\|_{C^{1,\alpha}_{\rm strat}}:=
 \max\left\{\max_v|h_v|,\ \max_e\|\gamma_e-\gamma_e^*\|_{1,\alpha},\
 \max_f\|u_f-U_{f,h}\|_{1,\alpha;\overline{\Omega_f(E)}}\right\}\le\delta.
\]
This is the maximum norm on the difference data. Membership requires some such presentation. There is no constraint on angles, symmetries or sums of tangent velocities. In the alternative homeomorphism formulation one asks for a periodic orientation-preserving homeomorphism matching chambers and strata with displacement after a common translation bounded facewise in $\|\cdot\|_{1,\alpha}$ by $\delta$ (or $2\delta$ for an infimum). These neighborhoods agree up to fixed factors and translation.

### Shifted-extension estimate and bridge

If $w=I+b$ takes every $p$ to $p+h_{v,P}$ and $\epsilon=\|b\|_{1,\alpha}$ is small, then
$\|U_{f,h}\circ w-u_f^*\|_{1,\alpha}\le C\epsilon$.
Indeed on a corner plateau write $B(y)=b(y)-b(p)$ and $r=|y-p|$. Quasiconvexity gives $|B|\le C\epsilon r$. Thus $U_p(y+B)-U_p(y)=O(\epsilon r)$ and the derivative change before applying the chain rule is
\[
 H=\int_0^1 D^2U_p(y+tB(y))B(y)\,dt .
\]
It is $O(\epsilon r^\beta)$ with differences on comparable shells bounded by $C\epsilon r^{\beta-1}|y-z|$ by R4 and paths outside the half-radius disk. On distant scales use the size bound. The other term $Db^\top DU_p(y+B)$ has $C^{0,\alpha}$ norm $O(\epsilon)$ by the product estimate. The regular collar uses ordinary $C^3$ composition. This proves the shifted estimate before any fixed point argument, including for a homeomorphism whose projected displacement has small norm. Its projection is globally injective by the lower Lipschitz bound $1-C_\Omega\epsilon$, and inversion and composition preserve the asserted estimate. Edge restrictions use the $C^{1,\beta}$ arclength chart.

For a homeomorphism apply this argument to the planar part of its face map. The difference between the pulled-back new and old heights is the vertical displacement. Subtract the just-estimated reference change and compose with $w^{-1}$ to obtain the required norm. The edge and vertex bounds follow by restriction. For independence of the extension choices harmonically continue the projected edge displacements by N3, which depends only on the reference domain. The resulting $w$ maps the polygon onto the new disk by the lower Lipschitz estimate and Jordan separation. Apply the estimate to both extensions and subtract. N5 supplies the converse homeomorphism.

For $|a|\le r_0/8$ the translated graph of $E-a$ is $u_{f,a}(z)=u_f(z+a_P)-a_n$. Define $C_{\rm tr,0}$ as one plus the supremum over faces, $|h|\le r_0/8$ (maximum over tips) and $0<|a|\le r_0/8$ of
\[
 |a|^{-1}\|U_{f,h}(\cdot+a_P)-a_n-U_{f,h-a}\|_{1,\alpha}
\]
on the base plane. This is finite. The two tip arguments agree exactly on $B_{2r_0}(p)$, leaving only $-a_n$. On the overlapping regular region the mean value theorem through order two applies with uniform third derivatives, including derivatives of the cutoffs. A finite cover and sup bounds for separated points give the global estimate. Thus the translated proximity is at most $\delta+C_{\rm tr,0}|a|$.

## N2. Synchronized annuli on the curved $K_4$ link

For each tip $v^*$ and physical radius $s$ let the six face sections be written in the corresponding tangent-sector frames. Write $u_\theta$ for a unit tangent-plane ray, $n_0$ for the limiting normal and $\lambda$ for latitude. We first establish the uniform bounds used to define coordinates. In the numerical estimates here $r_A$ is the material radius.

**Quantitative angular guard.** Up to spatial distance $2r_0$ from a true tip the corresponding center planar radius is below $10^{-4}$ by the lower Lipschitz bound. For the center on a projected arm integrate $.13 d_0^{-.36}$ using the tangent-to-radius bound and $ds/dr_{\rm planar}\le1.05$. Over a circular section of angle at most 2 and then down the incident arm the gradient variation is at most
\[
 .23(2+1.05/.64)(10^{-4})^{.64}<.0024 .
\]
The six projected center cap openings are each below $113^\circ$ by direct interval comparison. The projected-to-spatial speed ratio exceeds $.98$ and the tangent makes at most $.12$ radians with the secant, giving $ds/dr_{\rm planar}\le1/(.98\cos(.12))<1.05$. Each arm's radial direction changes from the endpoint tangent by at most $.13(1.05)(10^{-4})^{.64}/.64<.0006$. Lift the planar tangent via $(t,Dh\cdot t)$ and normalize. Before normalization its variation costs at most $1.02(.0006)+.0024$, and normalization costs at most a factor two. Include both endpoint and point perturbations $4r_A$ for tangents and $6r_A$ for normals. The resulting uniform bounds relative to the **actual** limiting directions are .007 and .005 respectively. F3 uses its constant normal and the same spatial edges. This computes first-jet oscillations throughout the required ball, independently of a numerical endpoint curvature constant for the solution.

In axes of a true tangent sector write the radial direction $e=\cos\lambda\,u_\theta+\sin\lambda\, n_0$, with $u_\theta$ in the tangent plane. One has $|\sin\lambda|\le .02$ by integrating the normal deviation on paths of length $\le4s$ to the tip for spatial radius $s$. Such paths exist by the projected quasiconvexity and slope bounds. For the oscillation estimate on the path one may use the whole center cap up to $10^{-4}$, since the path from a point of radius $2r_0$ to the tip has length below $8r_0$ and $8r_0/(1-5.75r_A)<10^{-4}$. F3 has $\lambda=0$. Tangent oscillation along each edge places its normalized secant within .014 of the corresponding ray, giving endpoint polar angle error below .02. The sphere is transverse to the sheet and sides. On the spherical section $\nu\cdot e_\lambda$ is positive, where $e_\lambda=\partial_\lambda e$. Indeed $|e_\lambda-n_0|\le .021$ and $|\nu-n_0|\le.005$. Thus angular projection has no critical point. The single arc identified above cannot acquire a full extra turn, by continuous continuation from the cone with its endpoints restricted to those angular neighborhoods. In $(s,\theta)$ the area factor divided by $s$ is
\[
 \frac{\cos\lambda}{|\nu\cdot e_\lambda|}\in[1-.002,1+.002].
\]
This follows by taking the $e_\lambda$ component of the cross product. The normal projector perturbation in operator norm is at most .005.

In particular a section has the form $v^*+s e(s,\theta)$ on a single interval $[\theta_-(s),\theta_+(s)]$. Use $\theta=\theta_-(s)+(\theta_+(s)-\theta_-(s))\vartheta/l$, $0\le\vartheta\le l$. This synchronizes endpoint radii on all incident sheets. The shell map after division by the scale has derivative $I+O(r^\beta)$ in tangent coordinates by R4, and Jacobian $1+O(r^\beta)$. For the unrescaled polar angle the additional graph and coarea factors are $1+O(r^{2\beta})$ since height divided by radius and slopes are $O(r^\beta)$. One may instead use the weaker $O(r^\beta)$ throughout. Curved evaluation of a flat piecewise-linear field means its synchronized pullback, or its linear expression on tangent projections with $O(r^{1+\beta})$ discrepancy.

Choose a nonnegative $\eta\in C_c^\infty((1/2,1))$ with $\int t\eta(t)\,dt=1$. Define $k(t)=2\eta(t)-\eta(t/2)/4$ and $K_r(s)=r^{-2}k(s/r)$. For $0<r\le r_0$ put $A_r=\{r/2<|x-v^*|<2r\}\cap\Sigma^*$ and define, using the actual normal on each face,
\[
 R_r[\varphi]=\int_{A_r}K_r(s)\varphi\nu\,d\mathcal H^2,\quad
 G_v(r)=\int_{A_r}K_r(s)\nu\otimes\nu\,d\mathcal H^2,\quad
 V_v[\varphi](r)=G_v(r)^{-1}R_r[\varphi].
\]
Fix $0\le\chi_0\le1$ smooth, one on $[0,1/2]$, supported in $[0,1)$. For a tuple $V$ write $W[V](x)=\sum_v\chi_0(s_v/r_0)V_v(s_v)$ with $s_v=|x-v^*|$ in the isolated ball and zero summands outside. At the center use the limit when it exists.

The moments of $k$ against $t,t^2$ are $2-2^2/4=1$ and $2-2^3/4=0$. Its absolute first moment is $2+2^2/4=3$ by disjoint supports. Six flat normal projectors sum to $2I$ by tetrahedral isotropy and trace, hence $G_0=2lI$ for the flat construction. Comparing each angular integral to its flat value costs at most $.04+.002(1.96)+.005(1.002)(1.96)$ since $l+.04<1.96$. Taking the operator norm after integrating gives
\[
 \lambda_{\min}(G_v(r'))\ge 2l-18\big(.04+.002(1.96)+.005(1.002)(1.96)\big)>2.85395>1
 \quad(0<r'\le r_0).
\]

**Two mapping estimates.** For a continuous vector field $\Psi$ on the skeleton, piecewise $C^{1,\alpha}$, let $\varphi=\Psi\cdot\nu$ and $h_v=\Psi(v^*)$. Then for $0\le j\le2$
\[
 |\partial_r^j(V_v[\varphi]-h_v)|\le C r^{q-j}\max_f\|\Psi\|_{1,\alpha;f}.
\]
Write $\tilde\eta=k$, $G=G_v(r)$ and $R=R_r$ locally. For a constant $h$, $R[h\cdot\nu]=Gh$ identically, also after all radial derivatives. For a linear sector term only its flat radial integral vanishes, independently on each sector. For $k=0,1,2$ differentiate $r^{-2}\tilde\eta(s/r)$ at fixed $s$. These kernels have size $O(r^{-2-k})$ and still integrate to zero against $s^2ds$. For $k=2$ the numerator is $6\tilde\eta+6t\tilde\eta'+t^2\tilde\eta''$. The angular limits, normal and area errors cost $O(r^{1+\beta-k})$ on a degree-one field. The Taylor error after subtraction of $\Psi(v^*)$ and the sectorwise differential applied to the tangent projection costs $O(r^{1+\alpha-k})$. Similarly $|(G-G_0)^{(k)}|\le C r^{\beta-k}$. Differentiating $G(V-h)=R[(\Psi-h)\cdot\nu]$ proves all three weighted estimates. Radial differentiation in space and the two-scale comparison give a vanishing gradient at the center. No vertex $C^2$ assumption or relation among the four ray velocities appears.

In particular $G^{-1}$ and its first two derivatives are bounded by $Cr^{-j}$ in order $j$. If $|\varphi(x)|\le B s_v^q$ on every $2r_0$ ball, the same conclusion with $h=0$ and right side $CB r^{q-j}$ follows by integrating the differentiated kernels, without derivatives of $\varphi$.

For general coupled $H^1$ data consider the flat annulus of radii $1/2,2$. A constant on each sector gives antisymmetric values on the ordered pairs of four chambers. The signed sums require zero circulation on every triangle, hence these values are differences of four potentials (fix one potential to zero and use the triangles through that label). They are exactly $c\cdot n^0$ for a common vector $c$ and the flat face normals $n^0$. Indeed the normals are the differences of the four vectors $-\sqrt{3/8}\,t_i$ indexed by opposite chambers, which are affinely independent. On the fixed connected link annulus, a normalized sequence orthogonal in the sense of zero flat moment with gradient tending to zero has an $L^2$ limit by Rellich. Weak trace convergence preserves the constraints, so it is a constant tuple killed by an operator reproducing that tuple, a contradiction. Apply this Poincaré inequality after subtracting the flat translation moment of the synchronized pullback. For the pulled-back datum $f$, the difference between the flat and curved recovered vectors is at most $Cr^\beta\|f\|_2$, since both moment kernels (including normal and Jacobian) and the two Gram matrices differ by $O(r^\beta)$ on the unit annulus, with uniformly bounded inverses. Replacing the constant normal by the varying normal costs the same. Rescale the $L^2$ norm by $r$ and the gradient norm by one. With $A_r$ the shell,
\[
 \|\varphi-V(r)\cdot\nu\|_{2,A_r}
 \le C(r\|\nabla\varphi\|_{2,A_r}+r^\beta\|\varphi\|_{2,A_r}).
\]
Freezing $V(r)$ in the derivative of $R$ gives $V'=G^{-1}R'[\varphi-V(r)\cdot\nu]$. Hence $|V|\lesssim r^{-1}\|\varphi\|_2$ and $|V'|\lesssim r^{-1}\|\nabla\varphi\|_2+r^{\beta-2}\|\varphi\|_2$ on the shell. Integration with $r\,dr$ uses overlap $\log 4$ and $\|\varphi\|_{2,A_r}^2\lesssim r^{4/3}\|\varphi\|_{H^1}^2$ from $L^6$. The remaining exponent $2\beta-5/3>-1$ suffices. Coarea and the fixed cutoff yield the $H^1$ bound for $W$ including its cutoff derivative. For nonsmooth data extend across the tip by the zero $H^1$ capacity of a point in two dimensions, or truncate componentwise and use logarithmic cutoffs.

## N3. Harmonic extension at corners

Let $\mathcal V_f$ denote the projected corners. Choose a common $\rho_0\le r_0/4$ so the enlarged sectors in the following proof contain the corresponding portions through $\rho_0$ and the disks are disjoint. For each reference disk let $H_f$ be harmonic extension, componentwise for vectors.

1. For continuous boundary data $g$ of piecewise $C^{1,\alpha}$ norm at most $M$ in side arclength, $\|H_fg\|_{1,\alpha}\le C_{\rm Sch}M$.
2. For continuous data alone, if $|g(z)|\le M_0\min(\rho_0^q,\operatorname{dist}(z,\mathcal V_f)^q)$ on the **whole boundary**, then $|H_fg(y)|\le C_{\rm bar}M_0\min(\rho_0^q,\operatorname{dist}(y,\mathcal V_f)^q)$ on the closed disk.
3. For arbitrary $H^{1/2}$ boundary data the unique weak solution satisfies $\|H_fg\|_{H^1}\le C_H\|g\|_{H^{1/2}}$. No continuity is presumed.

**Proof.** The whole-boundary hypothesis in assertion 2 controls the circular cut. At each boundary point a positive exterior cone gives regularity for the Perron problem. The global trace right inverse on bounded Lipschitz domains, energy minimization and Poincaré with boundary trace give assertion 3, including the full cross terms. For piecewise smooth Hölder data continuity at the corners makes the trace globally Lipschitz by transversality. The weak and Perron solutions agree by approximating the data by smooth restrictions in both the trace norm and the uniform norm (extend Lipschitzly and mollify, use uniform Lipschitz domination in the double integral). For smooth restrictions solve with continuous boundary values by the exterior cone barriers and weak comparison. This avoids presupposing finite energy on an arbitrary artificial half-disk.

At a projected corner of opening $\omega$ use polar coordinates $(r,\theta)$ with limiting sides at $0,\omega$. In assertion 1 subtract the harmonic affine function $L$ interpolating the value and the two incoming derivatives. Its gradient has norm at most $2M/|\sin\omega|$. Tangential cancellation gives $|g-L|\le CM r^q$ on the sides, and on the circular cut the global maximum and the affine bound cost $CM\rho_0^{-q}r^q$. For the continuous-only conclusion take $L=0$ and use the stipulated global maximum $M_0\rho_0^q$. With $\eta=\pi-q\omega$, $\gamma=q+\eta/(3\omega)$, the enlarged angle $[-\eta/(6\gamma),\omega+\eta/(6\gamma)]$ contains the sides for small fixed $\rho_0$. There
\[
 B=r^q\cos(\gamma(\theta-\omega/2))\ge r^q\sin(\eta/6),\qquad
 \Delta B=(q^2-\gamma^2)B/r^2<0 .
\]
Compare every signed scalar projection. Use the nearest corner and the global maximum elsewhere. This proves the continuous-only assertion and the order-$q$ remainder in the first assertion.

On shells rescale the remainder by $r^{-q}$. The trace has bounded $C^{1,\alpha}$ norm there, since its derivative vanishes at the corner with bound $CMr^\alpha$ before scaling. Local flattenings after recentering and rotating give uniformly elliptic divergence coefficients in $C^{0,\alpha}$. Extend the trace locally constant in the flattened normal direction and subtract it. The local Dirichlet estimate of Gilbarg–Trudinger, Theorem 8.33, with this Hölder flux and the sup estimate on a larger shell gives a uniform $C^{1,\alpha}$ bound on smaller shells, away from artificial circular cuts. Adjacent shells overlap. For separated radii the scaled-back bound $|D(H_fg-L)|\lesssim Mr^\alpha$ suffices. This checks both uses of the lemma without any second derivative of a competitor.

## N4. Gauge slice and slave estimate

**Lemma.** For sufficiently small proximity $d_1$ the image determines a unique solution in the ball below, with
\[
 \max_f\|\Psi\|_{1,\alpha;f}\le C_{\rm slice}d_1,\qquad
 \|\Psi\|_{H^1(\Sigma^*)}\le C_{\rm slave}(\alpha)\|\Psi\cdot\nu\|_{H^1(\Sigma^*)}.
\]
Its vertex and edge restrictions agree on all incident faces. The first estimate uses only the geometric class, and the second requires no volume correction.

### Definition of the map

Take $E\in\mathcal S_\alpha(\Sigma^*,\delta)$ and allow $|a|\le\rho\le r_0/8$. Use the common proximity $d_1=\delta+C_{\rm tr,0}\rho$ for all $E-a$. The case $a=0$ alone permits $d_1=\delta$. Write $h_v(a)=v-a-v^*$ and $\gamma_{e,a}=\gamma_e-a$, and use $u_{f,a}$ from N1. Define
\[
 \begin{split}
 X_{\rm gauge}&=\{U\in\prod_{v^*} C^2((0,r_0];\mathbb R^3):\|U\|_X<\infty\},\\
 \|U\|_X&=\max_{v^*}\sup_{0<r\le r_0}
 (r^{-q}|U_v(r)|+r^{-\alpha}|U'_v(r)|+r^{1-\alpha}|U''_v(r)|),\\
 B_{\rm gauge}(a,d_1)&=h(a)+\{U\in X_{\rm gauge}:\|U\|_X\le R(d_1)\},
 \qquad R(d_1)=2C_{\rm init}d_1.
 \end{split}
\]
The metric is $\|V_1-V_2\|_X$. Cauchy sequences converge in $C^2$ on every compact subinterval, and passage to the limit in the uniform weighted Cauchy bound gives completeness. Constants will be fixed using arbitrary trial radii $R$ with $\epsilon=d_1+R$ small, before specializing $R$. Use the following four steps.

1. Extend $V=h(a)+U$ by $W=W[V]$ of N2 on the torus, with $W(v^*)=h_v(a)$. Put $\Psi(v^*)=h_v(a)$. Then $\|W\|_{1,\alpha}\le C_{\rm emb}\epsilon$. Indeed the gradient of its variable part near a center is bounded by $Rr^\alpha$, its second derivative by $2Rr^{\alpha-1}$. Integrate on comparable shells and compare through zero at separated scales. The cutoff terms on the fixed outer shell are bounded by $C(r_0)\epsilon$.
2. On each edge take the fixed unit chord $u_e=(v_+^*-v_-^*)/|v_+^*-v_-^*|$. In its lift define
\[
 \sigma_e(t)=\gamma_{e,a}(t)\cdot u_e,\qquad
 \tau_e(s)=\sigma_e^{-1}((\gamma_e^*(s)+W(\gamma_e^*(s)))\cdot u_e),
 \qquad \Psi_e(\gamma_e^*(s))=\gamma_{e,a}(\tau_e(s))-\gamma_e^*(s).
\]
3. On each face use the common projected boundary values to set
\[
 b_f=H_f[(\Psi_e\circ x_f^*)_P] ,\quad w_f(y)=y+b_f(y),\quad
 \Psi[V,a](x_f^*(y))=b_f(y)+(u_{f,a}(w_f(y))-u_f^*(y))n_f.
\]
The bracket denotes the data assembled over every side. The lifted normal difference, in the oriented frame, is
\[
 \varphi_f[V,a]=J_0^{-1}\{u_{f,a}(w_f(y))-u_f^*(y)-Du_f^*(y)\cdot b_f(y)\}.
\]
Thus it is the component of the actual vector displacement in the old unit normal direction.
4. Form $\mathcal T_a(V)_v(r)=G_v(r)^{-1}R_r[\varphi[V,a]]$ on each tip annulus. The vertex moment equations are $G_v(r)V_v(r)=R_r[\varphi[V,a]]$ for every $0<r\le r_0$. The chord equations enforce $(\Psi-W)\cdot u_e=0$, and the harmonic equations fix the remaining in-plane motion.

### Forward estimate for arbitrary small trials

In the following bounds each auxiliary constant can be taken as one plus the supremum of the stated output/input ratios over nonzero inputs in its specified range. For linear maps use the operator norm enlarged to at least one. We establish uniform bounds on a fixed preliminary range before defining the ball.

Suppress $a,e$ and write $\gamma=\gamma^*+\eta$, $\sigma=\gamma\cdot u_e$, and $\sigma(\tau(s))=(\gamma^*(s)+W(s))\cdot u_e$ with $W$ restricted to the edge. Both derivatives exceed $.8$ once $(1+C_{\rm emb})\epsilon<.93861-.8$. The speed of $\gamma\circ\sigma^{-1}$ is at most $(1+d_1)/.8\le2$. Endpoints match, hence $|\tau-s|\le C\epsilon\min(s,L-s)$ by integrating the mismatch from either end. Then
\[
 \tau'-1=
 {(\gamma^{*\,\prime}(s)-\gamma^{*\,\prime}(\tau)+W'-\eta'(\tau))\cdot u_e
 \over \sigma'(\tau)} .
\]
R4 first gives sup norm $O(\epsilon)$ for this expression. Apply N1 in one dimension to the first difference using only that sup bound on $(\tau-s)'$. The integral containing $\gamma^{*\,\prime\prime}$ has shell Lipschitz bound $C\epsilon r^{\beta-1}$ by the third derivative estimate. The denominator has a uniformly Hölder inverse since $\tau$ is Lipschitz. Thus $\|\tau'-1\|_{0,\alpha}\le C\epsilon$, giving the required edge estimate at both ends. This argument would fail with just a Hölder translation modulus for the tangent.

In detail the first numerator term is bounded by $C\epsilon r^\beta$ at distance $r=\min(s,L-s)$ from the ends, by integrating the second derivative on the short segment. That segment lies at distance at least $r/2$ from the ends for small $\epsilon$. The resulting sup bound on $\tau'-1$ permits the shell argument just given. The identity $\Psi_e=\gamma^*(\tau)-\gamma^*(s)+\eta(\tau)$ gives a $C^{1,\alpha}$ norm at most $C_E\epsilon$, also in each reference projected side coordinate after enlarging $C_E$ by the fixed chart factors.

Put $C_P=C_{\rm Sch} C_E$ for this paragraph. Then $\|b_f\|_{1,\alpha}\le C_P\epsilon$. Fix a common reference path constant $C_\Omega\ge1$ and impose $C_\Omega C_P\epsilon\le1/4$. This makes $w_f$ globally lower Lipschitz with factor $3/4$, locally orientation preserving with determinant at least $9/16$, and at most $5/4$ Lipschitz. Its boundary homeomorphism follows from the strictly increasing chord matches. Jordan separation and invariance of domain give exactly the bounded disk as image of the interior, with a uniformly $C^{1,\alpha}$ inverse. The lifts reproduce the full edge displacement since the new boundary points are on the target graph. Thus the maps give a homeomorphism of the labelled skeleton by matching all common boundary values and by the incidence assumption.

In the height increment split off $(u_{f,a}-U_{f,h(a)})\circ w_f$, bounded by $C_{\rm comp}d_1$ by the chain rule and the preceding uniform bounds. The rest is bounded by $C_{\rm shift}C_P\epsilon$ by N1. With
$C_*=1+C_P+C_{\rm comp}+C_{\rm shift}C_P$
we have $\max_f\|\Psi[V,a]\|_{1,\alpha;f}\le C_*\epsilon$. Here $C_{\rm shift}$ is the uniform N1 composition bound, and $C_{\rm comp}$ is for pullback by maps with the preceding bounds. Decrease the preliminary range as necessary for N1. None of these constants uses the annular update. With $C_{\rm mom}$ bounding the first N2 estimate in the summed weighted norm, set
\[
 C_{\rm init}=1+C_{\rm mom}C_*,\qquad
 \|\mathcal T_a(h(a))-h(a)\|_X\le C_{\rm init}d_1.
\]
This uses the forward estimate at $R=0$. N2 also shows the update belongs to the affine space for each trial.

### Difference estimate and fixed point

For two trials at the same $a$ write $m=\|V_1-V_2\|_X$. Their edge difference vanishes off the cutoff balls and has norm at most $2m s^q$ inside, $s=|x-v^*|$, by the chord inverse. Let $C_s\ge1$ bound the ratio of spatial to projected corner distance there, finite by the graph path bound. Every such projected point has this corner as its nearest corner by separation. Hence the entire projected boundary difference satisfies assertion 2 of N3 with
\[
 M_0=C m\max(1,(r_0/\rho_0)^{1+\alpha}),\qquad C=2C_s^q .
\]
In particular $|w_1(y)-w_2(y)|\le C_D m r^q$ for $r=|y-p|\le2r_0$, where $C_D=C_{\rm bar}C\max(1,(r_0/\rho_0)^q)$. The assertion for $r>\rho_0$ uses the global maximum.

Join $w_1(y)$ and $w_2(y)$ inside the target closure by transporting a reference path under $w_1$. Its length is at most $2C_\Omega|\Delta w|$ by the two Lipschitz bounds. Since $w_1(p)=p+h_{v,P}(a)$, each path point $z$ satisfies
\[
 |z-h_{v,P}(a)-y|\le C_\Omega C_P\epsilon r+2C_\Omega C_D m r^q
 \le C_L\epsilon r,\quad C_L=C_\Omega(C_P+4C_D(2r_0)^\alpha).
\]
Fix the preliminary range further so $C_L\epsilon\le1/8$ and $d_1\le r_0/8$. Thus the path lies in the $5r_0/2$ plateau and its recentered points stay on comparable shells. By the Hessian estimate in N1,
\[
 \begin{split}
 |Du_{f,a}(z)-Du_f^*(y)|&\le d_1+C_U C_L\epsilon r^\beta,\\
 J_0\Delta\varphi_f&=\int_{w_2(y)}^{w_1(y)}(Du_{f,a}(z)-Du_f^*(y))\cdot dz .
 \end{split}
\]
Here $C_U$ bounds the rescaled Hessian on the segment to each recentered point. Therefore on each required $2r_0$ spatial ball, $|\Delta\varphi|\le C_\Delta\epsilon m s^q$ with $C_\Delta=2C_\Omega C_D(1+C_U C_L(2r_0)^\beta)$. With $C_K$ the second N2 weighted bound for size-only data, let $C_{\rm lip}=C_K C_\Delta$. This gives
\[
 \|\mathcal T_a(V_1)-\mathcal T_a(V_2)\|_X\le C_{\rm lip}(d_1+R)m .
\]
Only the kernels and inverse Gram are differentiated in this inequality.

Let $\epsilon_F>0$ be any common upper cutoff satisfying all the strict preliminary requirements even at its endpoint. Choose
\[
 \delta_1=\frac{\min(\epsilon_F,1/(4C_{\rm lip}))}{1+2C_{\rm init}},\qquad
 R=R(d_1)=2C_{\rm init}d_1,\qquad C_{\rm slice}=C_*(1+2C_{\rm init}).
\]
For $d_1\le\delta_1$ the factor is $\le1/4<1/2$, and
$\|\mathcal T_a(V)-h(a)\|_X\le R/2+R/4\le R$.
Banach's theorem proves existence and uniqueness within the displayed closed ball and the slice bound. Only the inverse chord graph and the face image enter, so reparametrization has no effect. For the reference image the zero trial solves every equation.

### Translation continuity

Identify the balls by subtracting $h(a)$. For $a_j\to a$ in the common closed parameter ball, the lifts at their fixed points are uniformly bounded in $C^{1,\alpha}$ on the fixed reference faces. Pass to a subsequence converging in $C^{1,\alpha'}$ for any fixed $0<\alpha'<\alpha$. The normal components converge uniformly. On each compact radial interval away from zero the annular identities then give uniform convergence of the moments with their first two derivatives, by kernel differentiation. Pointwise passage in the weighted bound retains the same closed ball at $a$. The associated $W$ converge uniformly even near the tips since the tails differ from their centers by at most $Rr^q$. The monotone chord inverses converge by the uniform lower derivative, the harmonic extensions by the maximum principle, and the heights by evaluating the original graph at the translated arguments. The limit thus solves all four equations. Uniqueness identifies it for every convergent subsequence, proving continuity into $C^0$ of the lift and locally $C^2$ in radius of the fixed point.

The centered fixed points are continuous even in $X$. Hold $U$ fixed and compare the two trials $h(a_j)+U$ and $h(a)+U$. On every edge inside the $r_0/2$ plateau, the lifted points **after adding back the translation** are identical, since $W[h(a)+U]+a$ there is independent of $a$. Everywhere their difference is $O(|a_j-a|)$ by the chord inverse, also at the endpoints. The difference of $w_j+(a_j)_P$ and $w+a_P$ is harmonic with these projected boundary differences. They vanish near all corners, so N3 gives a bound $C|a_j-a|r^q$ near every projected tip and the maximum principle gives the unweighted bound elsewhere. The original graph is Lipschitz in chord distance by the transported path estimate. Thus
$|\varphi_j-\varphi+(a_j-a)\cdot\nu|\le C|a_j-a|s^q$
on the moment supports. Exact reproduction of translations and the second N2 estimate imply continuity in $X$ of $\mathcal T_a(h(a)+U)-h(a)$ at a fixed trial. Moving from this trial at the limiting fixed point to the varying fixed point costs a factor at most $(1-1/4)^{-1}$ by contraction. If the proximity bound is decreased the smaller solution belongs to the larger ball and is the same by uniqueness.

### Slave estimate including the cross-side trace

For the slave estimate $\varphi=\Psi\cdot\nu$ is coupled by common traces and angle balance. It belongs to $H^1$ by R4. By N2, $W$ is controlled by $\|\varphi\|_{H^1}$. So is $z=(\Psi-W)\cdot\nu=\varphi-W\cdot\nu$ by $A\in L^3$ and $H^1\hookrightarrow L^6$. Let $\tau$ denote the unit edge tangent in chord orientation. The matrix with rows $\nu_1,\nu_2,u_e$ has determinant in absolute value $\sqrt3\,(\tau\cdot u_e)/2$ before inversion, hence exceeds $.81286$. Its inverse recovers the edge residual displacement from $(z_1,z_2,0)$ and is a bounded $H^{1/2}$ multiplier. Indeed by R4 and the determinant bound the inverse is $C^{0,\beta}$. Expanding a product difference in the trace seminorm contributes at most a constant times the original seminorm squared plus the squared $L^2$ norm times $\int_0^1 t^{2\beta-2}dt<\infty$.

Cross-side kernels are bounded by $C/(s+t)^2$ near a tip by transversality, with spatial radial variables on both sides. To bound the cross terms split the product difference and integrate $1/(s+t)^2$ first in the opposite parameter. This leaves Hardy integrals with weight $1/s$. For $\rho/2<s<\rho$ inside the plateau freeze $V_\rho=V(\rho)$. Split $z=(\varphi-V_\rho\cdot\nu)+(V_\rho-V(s))\cdot\nu$. Apply the side trace inequality scaled from the unit shell to the first summand. For the second, $|V_\rho-V(s)|^2\le(\log2)\int_{\rho/2}^\rho|V^\prime|^2r\,dr$. Hence
\[
 \int_{\rho/2}^\rho |z|^2\,ds/s\lesssim
 \rho^{-2}\|\varphi-V_\rho\cdot\nu\|_{2,A_\rho}^2+
 \|\nabla\varphi\|_{2,A_\rho}^2+
 |V_\rho|^2\|A\|_{2,A_\rho}^2+
 \int_{\rho/2}^\rho |V'|^2 r\,dr .
\]
Sum over $\rho=2^{-j}r_0$ for $j\ge2$. The first term uses N2, and $\|A\|_{2,A_\rho}^2\lesssim\rho^{2\beta}$. The zeroth-order errors are bounded by $C\rho^{2\beta-2/3}\|\varphi\|_{H^1}^2$, summable. Sum the gradient and radial terms by bounded overlap and N2. Away from the tips ordinary traces suffice. This controls the full boundary norm including $W$. N3 now bounds $\Psi_P$ in $H^1$. Differentiate $\Psi_n=J_0\varphi+Du^*\cdot\Psi_P$ and use $D^2u^*\in L^4$ and $H^1\hookrightarrow L^4$. Summing finitely many face norms proves the stated $C_{\rm slave}(\alpha)$ estimate.

More explicitly let $C_W$ bound $W$ in N2, $C_z$ bound the product map $(\varphi,W)\mapsto\varphi-W\cdot\nu$ in $H^1$ with sum norm, and $C_{\partial}$ bound the assembled projected residual boundary norm by $\|z\|_{H^1}+\|\varphi\|_{H^1}$. The latter bound follows from the just-proved inverse matrix and Hardy estimates, since $\int_0^{r_0}(s+t)^{-2}\,dt\le1/s$. Let $C_T$ bound projected traces of $W$, and include chart conversions in these constants. Write $C_B=C_H[C_T C_W+C_{\partial}(1+C_z(1+C_W))]$. Then $\|\Psi_P\|_{H^1}\le C_B\|\varphi\|_{H^1}$. Let $C_N$ bound $(\varphi,b)\mapsto J_0\varphi+Du_f^*\cdot b$ from the sum of the two $H^1$ norms to $H^1$, finite by the $L^4$ estimate above. We may take
\[
 C_{\rm slave}(\alpha)=\sqrt{54}\,(1+C_B)(1+C_N).
\]
This even controls the sum of the 54 individual norms. All constants here depend only on the reference, the exponent, the fixed kernel, charts and cutoffs.

## N5. Centering, approximation and second order expansion

The matrix $\int_{\Sigma^*}\nu\otimes\nu$ commutes with every signed permutation by Goal A symmetry. Sign changes kill off-diagonal entries and permutations equate the diagonal entries. Its trace is $P_*$, so it equals $m_T I$, $m_T=P_*/3>7.05$ by C2-B4 ($21.15335<P_*<21.15337$, since $P_*=4 S_{\rm cell}^*$ counts every interface once).

### Centering by degree

Write $\Psi_a$ for the gauge of $E-a$ and $F(a)=\int_{\Sigma^*}(\Psi_a\cdot\nu)\nu$. N4 gives continuity on each common closed ball. Put $\xi=\Psi_a+a$. Then $|\xi_P|\le C_1(\delta+\rho)$ where $C_1=1+C_{\rm slice}(1+C_{\rm tr,0})$. The identity $u_f^*(y)+\xi_n=u_f(y+\xi_P)$ gives, for $z=y+\xi_P$ and original shifts $h=h(0)$,
\[
 J_0(\Psi_a\cdot\nu+a\cdot\nu)
 =(u_f-U_{f,h})(z)+(U_{f,h}-U_{f,0})(z)
 +U_{f,0}(z)-U_{f,0}(y)-DU_{f,0}(y)\cdot\xi_P .
\]
The first term costs $\delta$. The second costs $C_2\delta$ with $C_2=\max_{f,p}\|DU_p\|_\infty$, by disjoint cutoffs. Bound the last three terms together by $C_3(\delta^{1+\beta}+\rho^{1+\beta})$, with
$C_3=2^\beta C_1^{1+\beta}\max_f[DU_{f,0}]_\beta/(1+\beta)$.
Set $C_4=1+C_2+C_3$ for $\delta\le1$. Integration componentwise yields
\[
 |F(a)+m_Ta|\le3\sqrt3\,m_T C_4(\delta+\rho^{1+\beta}).
\]
Put $C_{\rm cen}=12C_4+1$ and
\[
 \delta_2=\min\left(1,\frac{\delta_1}{1+C_{\rm tr,0}C_{\rm cen}},
 \frac{r_0}{8C_{\rm cen}}, C_{\rm cen}^{-(1+\beta)/\beta}\right).
\]
For $0<\delta\le\delta_2$ take $\rho=C_{\rm cen}\delta$. Then $\rho^{1+\beta}\le\delta$ and on $|a|=\rho$ the error is at most $6\sqrt3\,m_T C_4\delta<m_T\rho$. The straight homotopy to $-m_T a$ avoids zero there. Degree $-1$ therefore gives a zero $a_*$ inside. This is precisely orthogonality to the three translation traces. No uniqueness of $a_*$ is needed.

**Order of choices.** Fix the geometry, $r_0=10^{-5}$, exponent and cutoff functions first, then the N3 corner radius $\rho_0$ and harmonic constants. Prove the N4 estimates on arbitrary small trial balls and fix $C_{\rm init},C_{\rm lip}$ and $\delta_1$. Fix the radius **function** $R(d_1)=2C_{\rm init}d_1$ and $C_{\rm slice}$ before the centering constants. Then fix the function $\rho(\delta)=C_{\rm cen}\delta$ and $\delta_2$. Take $\delta$ below this threshold and the further bounds in N6. Evaluate $\rho$, $d_1=\delta+C_{\rm tr,0}\rho$, then $R(d_1)$ once for the entire translation ball. This order does not require the fixed point to choose its own domain. The comparison scale $R$ and normalized comparison cutoff in Part III are independent of these gauge parameters.

### Ambient realization and approximation

For the reverse bridge and moving chambers, the closed reference skeleton is locally quasiconvex. On a flat fan connect nearby points in a common sector by a segment and points on distinct sheets by a path through their intersection of length at most a fixed multiple of their distance (use transverse angles on the compact link, or project onto the common ray and clip at the tip). The synchronized tip charts of N2 give a bi-Lipschitz parametrization of the whole fan locally. Indeed their piecewise displacement has small derivative, hence small Lipschitz constant by the flat estimate. The same proof on a Y product uses smooth edge charts. Compactness treats separated pairs. It follows that $\Psi$ is Lipschitz on the skeleton with constant $O(d_1)$. Extend components by the metric McShane formula on the torus, clamping to their ranges. The lift of $I+t\Psi_{\rm ext}$ is bi-Lipschitz for $0\le t\le1$ by small Lipschitz constant and surjective by contraction. It is equivariant under periods. This maps even the labelled chambers correctly by continuity of their sides and the given incidence. It supplies the converse stratified homeomorphism and avoids any lift diameter issue.

**Approximation.** Let $L$ bound the Lipschitz norm just obtained. Freeze the common value in balls of radius $\varepsilon$ using a common cutoff out to $2\varepsilon$. The local sup error is $O(L\varepsilon)$ and the tangential derivative error $O(L)$ on area $O(\varepsilon^2)$ per tip. For fixed $\varepsilon$, take a finite cover by constant regions, short vertex-free edge tubes, open-face and exterior patches. In an edge normal frame take $e_i$ along the three inward rays and $e_i^\perp$ their common quarter turns. Write the three sheets as $s,u\mapsto\gamma(s)+u e_i+h_i(s,u)e_i^\perp$ with $h_i=u^2\tilde h_i$ by Taylor, extending smoothly across $u=0$ by R2. For $\ell_i=y\cdot e_i^\perp$, $-4\ell_{i+1}\ell_{i-1}/3$ vanishes on the other two lines and equals $u^2$ on line $i$. Thus the map in the normal frame is explicitly
\[
 (s,y)\mapsto \gamma(s)+y-\tfrac43\sum_i
 \ell_{i+1}(y)\ell_{i-1}(y)\,\tilde h_i(s,y\cdot e_i)e_i^\perp .
\]
It has the required restrictions on $y=u e_i$ and invertible derivative on the axis. Shorten the tubes for injectivity. In these coordinates write $g_i(s,r)$ for the frozen field on ray $i$ and $g_0(s)$ for its common value. Extend as
\[
 g_0(s)+\sum_i b_i(\theta)(g_i(s,r)-g_0(s))
\]
with disjoint smooth angular cutoffs equal to one on open wedges. The polar $1/r$ is paid for by $|g_i-g_0|\le Cr$. This extension is Lipschitz and $C^1$ near each open sheet off the axis. Normal projection works on face patches. An ambient smooth partition preserves the exact trace of the frozen field. Periodic mollification at fixed $\varepsilon$ converges uniformly and tangential derivatives converge almost everywhere on the faces with a fixed integrable bound. Use dominated convergence and then a diagonal sequence. No uniform tube or derivative bound as $\varepsilon\downarrow0$ is required. The approximants preserve coupling by a common ambient value, without keeping each edge value fixed. Normal components converge in $H^1$ since the extra error is at most $\|A\|_2\|\Delta\Psi\|_\infty$. Thus B continuity suffices even for the uncut $Q$.

### Swept volumes and the area expansion

**Volumes.** Orient $X_i=\partial_i x$ consistently and expand $N(t)=(X_1+t\Psi_1)\times(X_2+t\Psi_2)=N_0+tN_1+t^2N_2$ with subscripts on $\Psi$ denoting derivatives. The signed volume difference equals the integral over the swept chamber boundary of $\Psi\cdot N(t)$. Indeed apply Stokes to the pullback of the closed periodic volume form on $[0,1]\times C_b^*$ by the preceding isotopy, or approximate the Lipschitz map by smooth maps in the volume and use the current homotopy formula. Each oriented edge cylinder occurs exactly twice with opposite orientations for a chamber. Common traces give identical maps on it. Vertex lines have zero area. In particular if $N_0=X_1\times X_2$, $N_1=\Psi_1\times X_2+X_1\times\Psi_2$, $N_2=\Psi_1\times\Psi_2$, the exact integrated identity is
\[
 |E'_b|-|C_b^*|=\sum_f\sigma_{bf}\int_{\Omega_f}
 \Psi\cdot(N_0+\tfrac12N_1+\tfrac13N_2)\,dy ,
\]
where $E'=E-a_*$ and the cross products are ordered to give $N_0=J_0\nu$. The identity applies without constraints on intermediate volumes. Equivalently it passes from smooth fields since $N_1$ converges in $L^2$, $N_2$ in $L^1$ and displacements uniformly.

**Area.** On a face from $b$ to $c$ subtract $p=p_{bc}$ times the volume flux with R1 signs. The first-order density is $\nu\cdot N_1-p\Psi\cdot N_0$, and the quadratic one is
\[
 \nu\cdot N_2+\frac{|(I-\nu\otimes\nu)N_1|^2}{2J_0}
       -\tfrac12 p\Psi\cdot N_1 .
\]
Reduce the threshold so $|N_1|+|N_2|\le J_0/2$. The third derivative of the Euclidean norm is bounded on the relevant annulus. Since $N_1=O(|D\Psi|)$ and $N_2=O(|D\Psi|^2)$ the remaining area and pressure densities cost at most $C(\|D\Psi\|_\infty+\|\Psi\|_\infty)|D\Psi|^2$. No curvature enters. Allow dependence on $\alpha$ when converting to the proximity parameter through $C_{\rm slice}$. Apply B stationarity and its smooth second-variation identity to the first two integrated coefficients of the approximants and pass to the limit as above. The factor of $1/2$ multiplies the full $Q$.

In particular for the centered field of sufficiently small initial proximity $\delta$ we obtain
\[
 \left|\mathcal L(E')-\mathcal L(\mathcal E^*)-\tfrac12 Q(\varphi,\varphi)\right|
 \le C_{\rm rem}\delta\|\Psi\|_{H^1}^2,\qquad \varphi=\Psi\cdot\nu .
\]
Here $C_{\rm rem}$ may be taken as the uniform integrated Taylor bound above times $C_{\rm slice}(1+C_{\rm tr,0}C_{\rm cen})$, including the fixed chart and pressure factors.

## N6. Flux inverse and coercivity

### An interior right inverse (C2-B4)

For the graph metric $g=I+Du_f^*\otimes Du_f^*$, the slope estimates give $1\le J_0\le1.02$ and $J_0g^{-1}\preceq1.02I$. Use **radius $R_d=.14$ for both F1 and F3** on every selected face. Center at the common projected site feet from C2-G1. For $s$ the projected radius divided by $R_d$, put $b(s)=\exp[-1/(1-s^2)]$ for $s<1$, zero otherwise. On the pairs $(a,b)=(2,3),(4,5),(6,7)$ use the two F3 faces with normals from chamber $a$ and identical positive scalar bumps. Opposite normals give zero translation moment. For each pair about site 0 and the first pair about site 1 choose two inversion-related F1 faces and identical outward bumps. The exact inversion transports area, radial coordinate and opposite normals. In the globally chosen scalar conventions multiply each restriction by its orientation sign. These seven fields are smooth and compactly supported away from seams. In the order just given one choice of midpoint pairs is $(004,404),(440,400),(040,044),(102,706),(210,670),(021,067),(364,524)$ in quarter units.

In the full zero-sum Euclidean target the flux columns, before multiplying each by its positive one-face mass, are $2(e_a-e_b)$ and $2e_z-e_a-e_b$ with $z=0,1$ as just specified. The integer Gram matrix has blocks $8I_3$ and
\[
 G=\begin{pmatrix}
 6&4&4&2\\4&6&4&0\\4&4&6&0\\2&0&0&6
 \end{pmatrix}.
\]
Leading minors of $10G-13I$ are $47,609,6223,48881$ and of $145I-10G$ are $85,5625,78125,4390625$. By Sylvester’s criterion the full Gram has spectrum in $(1.3,14.5)$.

Put $u=s^2$, $x=(1-u)^{-1}$. Enclose
\[
 I=\pi\int_0^1e^{-x}du,\quad J_b=\pi\int_0^1e^{-2x}du,\quad
 K_b=4\pi\int_0^1 u x^4e^{-2x}du .
\]

On each of the first 255 closed panels $[u,v]$ of width $1/256$ bound $e^{-x}$ and $e^{-2x}$ by their endpoint values, and $u x^4e^{-2x}$ by separately bounding the increasing polynomial factors and decreasing exponential. On the last panel $x\ge256$ gives zero lower bounds and upper bounds $e^{-256},e^{-512},256^4e^{-512}$ by monotonicity. Summing these products times width with the indicated prefactors gives
\[
 .00909<m_d=R_d^2 I<.00919,\qquad
 Z=\sqrt{2(1.02)(R_d^2 J_b+K_b)}<1.35 .
\]
The radial substitution $u=s^2$ gives the planar mass $m_d$, squared norm $R_d^2J_b$ and Dirichlet energy $K_b$. Thus each pair norm is bounded by $Z$, and its two identical masses lie in $[m_d,1.02m_d]$. For the resulting matrix $B:\mathbb R^7\to\mathbf1^\perp\subset\mathbb R^8$ we obtain using the actual panel enclosure endpoints
\[
 \sigma_{\min}\ge\sqrt{1.3}\inf m_d>.01037,\qquad
 \kappa\le1.02\sqrt{14.5/1.3}\,\sup m_d/\inf m_d<3.45 .
\]
For $y\in\mathbf1^\perp$ define $\mathcal R y$ to be the sum of these seven fields with coefficients $(B^\top B)^{-1}B^\top y$. The rank and cancellation calculations give $\Phi_{\rm vol}\mathcal R y=y$, $\mathcal R y\perp T_{1u}$ and $\|\mathcal R\|_{2\to H^1}\le C_{\rm right}=\sqrt7\sup Z/\inf\sigma_{\min}<345$.

### Proof of Theorem 1.3 [CONDITIONAL on Goal B c_0 > 0]

Use B exactly on the coupled space. Its two one-sided inequalities give $|Q(v,w)|\le M\|v\|_{H^1}\|w\|_{H^1}$ with $M=\max(C_G,M_Q)$ by normalized polarization. Using $M_Q$ alone requires the absolute version. On the constrained complement combine the gradient lower bound with weight $\mu_{\rm cert}/(\mu_{\rm cert}+C_G+\alpha_G)$ and the spectral estimate with the remaining weight, giving $c_0=\alpha_G\mu_{\rm cert}/(\mu_{\rm cert}+C_G+\alpha_G)$. No numerical gap, extra symmetry restriction, or full-ball uniqueness has been used.

Equal volumes cancel the left side of N5's exact volume identity. The linear term is $\Phi_{\rm vol}\varphi$ since $N_0=J_0\nu$. The remaining terms are bounded by a fixed multiple of $\|\Psi\|_\infty(\|D\Psi\|_1+\|D\Psi\|_2^2)$. Use the slice estimate including the centering factor, $\|D\Psi\|_\infty\le1$, finite area and N4 to obtain
$|\Phi_{\rm vol}\varphi|\le C_{\rm vol}\delta\|\varphi\|_{H^1}$
with $C_{\rm vol}$ the resulting product of the geometry, slice, centering and slave bounds. Put $z=\mathcal R\Phi_{\rm vol}\varphi$. Then $\varphi-z$ is in the constrained complement and $\|z\|_{H^1}\le t\|\varphi\|_{H^1}$, $t=C_{\rm right} C_{\rm vol}\delta$. For $t\le1/2$ expand $Q$ at $\varphi-z$. The coefficient of $\|\varphi\|_{H^1}^2$ is bounded from below by
\[
 c_0(1-t)^2-M(2(1+t)t+t^2)
 \ \ge\ c_0-(2c_0+7M/2)t .
\]

Reduce $\delta_0\le\delta_2$ so that N5 applies, $t\le1/2$ and
$\tfrac12(2c_0+7M/2)t+C_{\rm rem} C_{\rm slave}^2\delta\le c_0/4$
throughout $0<\delta\le\delta_0$. Since $E'$ has the reference volumes, the Lagrangian difference equals $P(E)-P_*$. It is at least $(c_0/4)\|\varphi\|_{H^1}^2\ge c_0\|\Psi\|_{H^1}^2/(4C_{\rm slave}^2)$. Zero deficit forces $\Psi=0$ after alignment. The converse holds by translation invariance. In the homeomorphism formulation restore also the initial translation.

Changed points lie in the sweep by the ambient isotopy. Its absolute Jacobian is at most $2J_0|\Psi|$. Edges and vertices sweep zero volume. Thus $D(E)\le d(E^\prime,\mathcal E^*)\le2\int_{\Sigma^*}|\Psi|$, counting each swept interface once. Cauchy–Schwarz gives
\[
 D^2\le4P_* C_{\rm slave}^2\|\varphi\|_{H^1}^2,\qquad
 P-P_*\ge c_L(\alpha)D^2,\quad c_L(\alpha)=c_0/(16P_* C_{\rm slave}(\alpha)^2).
\]

# Part III. Local minimality for arbitrary finite-perimeter partitions

## G1. Eight paired calibration fields

We construct a field $\xi_p$ on the **whole** torus for each label, with $\xi_c-\xi_d=\nu_{cd}$ on reference interfaces and $|\xi_c-\xi_d|\le1$ everywhere for every unordered pair. Here $p_c$ in the next two paragraphs denotes a vector at a vertex, independent of the scalar pressures.

Use globally fixed chamber labels and the ray $t_c$ opposite label $c$ at a T point. The four vectors $p_c=-\sqrt{3/8}\,t_c$ sum to zero, with $p_d-p_c=\nu_{cd}$ by the side convention. Set $\bar\xi_c=-p_c=\sum_{d\ne c}\nu_{cd}/4$ over the incident labels and all absent fields zero. Incident pairs have norm one, mixed pairs $\sqrt{3/8}$ and the rest zero. This formula is intrinsic at each of the 46 points, with no frame transported around a loop.

On each of the 92 oriented edges let $J$ be the incident triple, $i_\pm$ the extra label at either end, and $\tau$ the oriented tangent. Choose genuine disjoint arclength cutoffs $\psi_\pm\in[0,1]$ equal to one near their respective ends and supported in the end quarters. With $a=\sqrt{2/3}/4$, set
\[
 w_c=\tfrac13\sum_{d\in J\setminus\{c\}}\nu_{cd},\qquad
 \bar\xi_c=w_c-a(\psi_--\psi_+)\tau\ (c\in J),\qquad
 \bar\xi_p=3a(\mathbf1_{p=i_-}\psi_--\mathbf1_{p=i_+}\psi_+)\tau\ (p\notin J).
\]
Balance gives $w_c-w_d=\nu_{cd}$, $w_c\perp\tau$, $|w_c|^2=1/3$. At the first end $-p_c-w_c=p_{i_-}/3=-a\tau$ and the extra field is $3a\tau$, with reversed signs at the last. Reversing orientation exchanges the cutoffs and the signs. The formula covers $i_-=i_+$ without double-counting. For the single active value $\psi$, the squared distances for two incident, incident and active extra, incident and inactive, active extra and inactive, or two inactive labels are respectively
\[
 1,\quad 1/3+2\psi^2/3,\quad 1/3+\psi^2/24,\quad 3\psi^2/8,\quad 0.
\]
Thus periodic seams and repeated extra labels give the same traces. No global choice of a lift for the 1-skeleton is involved.

On each face project a fixed planar basis vector to $\nu^\perp$ and normalize. Its projected length is at least $|\nu\cdot n_f|>0$. Complete with a cross product. Express all eight traces in this one orthonormal frame with first axis $\nu_{cd}$ and harmonically extend **coefficients** on the projected disk. On the boundary the $c,d$ first components are $\pm1/2$ and their two remaining components agree, by the formulas above. Uniqueness gives the exact jump throughout. For any two labels the squared norm of the coefficient difference has Laplacian twice the sum of squared coefficient gradients. The maximum principle and pointwise orthonormality prove all 28 constraints everywhere on the disk. Extending Cartesian components harmonically would lose the prescribed varying normal.

R4 gives edge and frame oscillation $O(r^\beta)$ from a corner, first and second derivative bounds $O(r^{\beta-j})$ for $j=1,2$ in arclength, with uniform rescaled constants. Repeat the N3 barrier with $q=\beta$ after subtracting the corner value. Scaled local boundary estimates give $|D\bar\xi|\le C r^{\beta-1}$ up to either side, since the rescaled data have bounded $C^{1,\sigma}$ norm after division by $r^\beta$. The same order holds after restoring the frame. Integrating on comparable shells, using the value estimate on separated shells and common traces on the fan gives global $C^{0,\beta}$.

The Goal A embedded coning construction gives unique radial boundary points $y=z+R(\omega)\omega$ in each site lift. Positive unit support $\sigma$ implies $R\ge\sigma$ and on smooth pieces $|D_{\mathbb S^2}R|\le R_{\max}^2/\sigma$ by implicit differentiation. The radial projection of a face has everywhere invertible differential up to each side by the same support. The inverse is continuous by compactness. Gluing the piecewise bounds on the sphere gives a Lipschitz inverse, for example by weak differentiation across the piecewise Lipschitz arcs and the bounded gradients. A lift of diameter below 2 projects injectively and locally isometrically. It need not preserve all pairwise distances.

Extend **every** label inside this chamber by
$\xi_p(z+r\omega)=(r/R(\omega))\bar\xi_p(y)$, and set zero at the site. The factor is the same for every pair and lies in $[0,1]$. This proves the requested bound even inside the eight chambers. On common chamber boundaries the factor is one on both sides. Lipschitz dependence of $R$ and the angular parametrization gives Hölder continuity by comparing first radii, then angles at the smaller radius. Finitely many transverse fan charts glue these estimates (one can split a segment in a flattened polyhedral fan into finitely many subsegments).

In polar differentiation $1/r$ cancels the radial prefactor. The derivative is bounded by a constant times $1+\operatorname{dist}_{\mathbb S^2}(\omega,\Omega_T)^{\beta-1}$ for the finite set of vertex directions. The singularities in a chamber run along rays of codimension two. The decisive integral is $\int_0^1 s^{1-5(1-\beta)}ds<\infty$, since $5(1-\beta)<2$. The radial factor integrates against $r^2dr$. There is no inverse distance to a Y edge. Weak derivatives glue with no jump across edge cones and chamber faces. Equivalently excise thin tubes about the finite rays and balls about the sites, whose boundary areas tend to zero against the bounded fields, before integrating by parts. This proves the supercritical $W^{1,5}$ estimate.

Periodic convolution gives smooth approximants converging uniformly and in $W^{1,5}$. Apply the defining BV integration formula to each labelled set, pass to the limit against its finite perimeter measure and the volume characteristic function, and use the two-phase decomposition of a finite Caccioppoli partition almost everywhere on its reduced interfaces. Each unordered pair contributes at most its area and exactly its area for the reference. Write $E'$ for an optimal translate of $E$. Then
\[
 P-P_*\ge\sum_b\int(\mathbf1_{E_b'}-\mathbf1_{C_b^*})\operatorname{div}\xi_b
 \ge-2^{7/5}\max_b\|\operatorname{div}\xi_b\|_5 D^{4/5}=-C_5D^{4/5}.
\]
The last factor is $8^{1/5}2^{4/5}$. No volume assumption or Gauss–Green assertion on an arbitrary topological boundary is needed.

## G2. Two Almgren correction families and the first selection

### Certified supports (C2-G2)

Take the **true graph point** $p$ over the common site foot for each face. F2 has zero height there by its symmetry, F3 is its own mirror filling. Their points are the site midpoints. On F1 the height at the fixed foot differs from $\sqrt5/4$ by less than .065. Indeed the center V10 projected coordinate is $((b_k-2a_k)/\sqrt5,0)$ and the interval between it and zero is in the face by the fan center at $(-.04,0)$. Its length is below .45. Add $.45(.11)$ to the height discrepancy at V10. For the true graph add $2.8r$ in height and $.108(2.8r)$ to return from the transported foot to the fixed foot inside the disk. This still leaves a strict margin. Both adjacent sites are therefore at axial distances exceeding .49 from $p$ in all cases.

**Whole-ball clearance.** In the abstract coning join the closed graph disk of radius .14 to both sites. Its two solid cones occupy a neighborhood of $p$ by the Goal A homeomorphism. The frontier is swept out by the disk rim and includes the apexes. At fraction $t$ from a site to the rim the projected radius is $.14t$. For $t\ge.6$ this is at least .084. For $t<.6$ the axial distance to $p$ is at least $.4(.49)-.14(.172)>.084$ since the variation of the rim height is bounded along a disk radius. Every shifted lift of such a frontier is also far away, because $p$ and the frontier point are both in their common site's radius-.89 lift, so any nonzero period costs at least $2-1.78$. Therefore the entire open radius-.084 ball meets only this graph disk and the two chambers. Each closed radius-$1/20$ ball has clearance at least .034 to singular strata and to **all** other interfaces, including translated copies. A smooth cutoff in its interior is positive on an open face patch, so its normal flux is strictly positive.

Use the quarter-unit midpoint convention of the geometric estimates. The exact signed actions give the following lists. In T1 the first three entries are F1 and the last is F3. In T2 the first four are F1. All remaining entries are F2.

|Tree|Midpoints in column order|Label pairs|Reduced determinant|Squared inverse Frobenius norm|
|---|---|---|---|---|
|T1|061 270 243 312 576 165 440|06 05 16 24 35 27 45|1|15|
|T2|021 645 610 524 125 316 572|06 17 04 13 27 24 35|1|22|

For a column take $e_{\rm high}-e_{\rm low}$ and delete row 0. Direct integer elimination gives the last two columns of the table. Equivalently, remove a leaf other than 0 and expand along its row recursively, and obtain inverse rows up to sign as indicators of the components away from 0 on deleting each edge. The determinant gives rank seven and hence connectivity, so each family is a tree. No face is repeated. The full 54-column incidence matrix times its transpose has characteristic polynomial $x(x-12)(x-16)^6$.

For each pair of stamps compute the componentwise shortest residues $\Delta_i$ modulo 8. A true center distance lower bound is
\[
 \tfrac14\sqrt{\sum_i\Delta_i^2}-.065(\mathbf1_{\rm F1,left}+\mathbf1_{\rm F1,right}).
\]
Subtract $.10$ for the two ball radii. The minima of these expressions over the 21 unordered pairs in each family exceed $.382$, and over all 49 cross pairs exceed $.584$. Thus every closed test ball of radius $\le .1$ misses one whole family. Shift both families with the aligned reference.

### Uniform volume correction

Use smooth nonnegative bumps supported strictly inside each selected ball, positive near the center. Multiply by the fixed plane normal pointing from the higher to the lower label and divide by its positive outgoing flux from the higher label. Only one interface meets the ball. The divergence theorem therefore gives exactly the above volume columns.

Call the seven resulting fields $X_j$. Let $F_t$ compose their flows for times $t_j$ in column order. The seven volume increments on any partition $\mathcal F$ are integrals of $\det DF_t-1$ on its chambers. At $t=0$ their differential differs from the reference matrix in norm by at most $14\max_j\|\operatorname{div}X_j\|_\infty d(\mathcal F,\mathcal E^*)$ in aligned coordinates. Second derivatives are uniformly bounded on a fixed parameter box by compactness and smoothness of the flows. Multiply by the reference inverse and shrink the proximity and parameter box so the deviation from identity has norm below $1/2$. Explicitly let $B$ be the reduced incidence matrix, $H(t)$ the seven increments, and $\Delta V$ the required seven changes. The map $t\mapsto t+B^{-1}(\Delta V-H(t))$ has derivative norm $<1/2$ and maps the closed ball of radius $2\|B^{-1}\|\,|\Delta V|$ to itself for small defects. Its fixed point restores prescribed small volume defects with $|t|\le C|\Delta V|_2$ by contraction. The last volume follows by total volume. This verifies the uniform part of the Almgren argument directly, even for oscillatory finite-perimeter data.

Cofactor bounds give $P(F_t\mathcal F)-P(\mathcal F)\le C_P P(\mathcal F)|\Delta V|_2$. Integrating the derivative of a smooth approximation to each indicator along the inverse path $F_{st}^{-1}$, changing variables with bounded Jacobian and taking a strict BV limit gives $d(F_t\mathcal F,\mathcal F)\le C_D P(\mathcal F)|\Delta V|_2$. No uniform perimeter upper bound follows from proximity alone. Fix $\varepsilon_{\rm vf}>0$ and a positive defect radius small enough for both families with the same bounds $C_P,C_D$.

### Comparison on shrinking balls

Compactness of translations and $L^1$ continuity of translations attain the infimum, and the triangle inequality gives $|D(E)-D(F)|\le d(E,F)$. Minimize $P+mD$ on equal volumes with $D\le\varepsilon_1=\varepsilon_{\rm vf}/2$. A bounded minimizing sequence is BV compact componentwise. The partition and volumes pass to the limit, and lower semicontinuity gives existence. Comparison with the reference and G1 give $P\le P_*$ and $D\le C_5^5m^{-5}$, including zero. Take $m$ large so $D\le\varepsilon_1/2$.

For a partition $\mathcal F$ differing from the minimizer $E$ compactly inside $B_r$, with smaller perimeter and $r\le r_m\le .1$, $d_0=d(E,\mathcal F)\le4\pi r^3/3$, $|\Delta V|_2\le 2d_0$, $P(\mathcal F)\le P_*$. Larger perimeter needs no correction for the comparison inequality. Use the missed tree in the aligned coordinates. Take $r_m=c_{\rm sc}/m$ small enough that the uncorrected replacement is in the volume box and $d_0(1+2 C_D P_*)<\varepsilon_1/2$. Here $c_{\rm sc}>0$ is a fixed sufficiently small number, also making $2d_0$ smaller than the defect radius. The corrected replacement is admissible. Its distance to $E$ is at most $(1+2C_D P_*)d_0$ and its perimeter increase at most $2C_P P_*d_0$. Subtraction of the common exterior perimeter yields
\[
 P(E;B_r)\le P(\mathcal F;B_r)+\Lambda_m d_0,\qquad
 \Lambda_m=2 C_P P_*+m(1+2 C_D P_*).
\]
Test changes compactly contained in the ball, enlarging slightly within the allowed radius if necessary. In units of $r_m$ the constant is $\Lambda_m r_m$ and the test radius is 1. The bound $\widehat\Lambda=c_{\rm sc}(2 C_P P_*+1+2 C_D P_*)$ is independent of $m$. Use periodic lifts, so tests at every center of the rescaled space are valid.

## G3. Closed support, set comparison and scaling

Let $R\le .1$ be the comparison radius and $\Lambda$ the distance coefficient, with $\Lambda R\le\widehat\Lambda$. This holds for $R=r_m$ above and for the fixed-radius selection of G8. Use periodic lifts, scaling lengths by $1/R$, volumes by $R^{-3}$ and areas by $R^{-2}$. Thus the comparison coefficient in those units is $\Lambda R$.

### Infiltration before set comparison

In scaled units let $v(s)$ be the volume of any proper nonempty subset of labels inside a ball of radius $s<1$. For almost every $s$, absorb it into an outside label with the largest internal contact area. There are at most seven choices. This removes at least a seventh of the relative perimeter of the union and costs at most $v'(s)$ on the spherical seam. Test in a slightly larger ball. Euclidean isoperimetry on the cut union gives
\[
 c_3 v^{2/3}\le 7\widehat\Lambda v+8v',\qquad c_3=(36\pi)^{1/3}.
\]
Assume $0<\rho<1$ and $v(\rho)<\min((c_3/(14\widehat\Lambda))^3,(c_3/96)^3)\rho^3$, omitting the first bound for zero constant. Wherever $v>0$ below $\rho$, $(v^{1/3})'\ge c_3/48$. Consequently $v(\rho/2)=0$. Indeed if $v(\rho/2)>0$, integration gives $v(\rho)^{1/3}\ge c_3\rho/96$, a contradiction. Every interface point has at least two present labels, since otherwise a neighborhood is pure. Apply the estimate to any present label and its complement to get two lower volume fractions. The reference has uniform fractions on its closed incident sides from the finite transverse charts.

Use the closed support $K=\operatorname{spt}|D\mathcal E|$ of the sum of perimeter measures, and the closed label supports of $\mathbf1_{E_b}\,dx$. In an open ball off $K$ exactly one label is present by BV constancy. Infiltration gives two uniform positive volume fractions at every support point on sufficiently small balls. Relative isoperimetry gives $P(B_r)\ge c r^2$. A subset of $K$ null for perimeter is then $\mathcal H^2$-null by covering in open sets of arbitrarily small perimeter measure and the five-ball lemma. Thus $K$ agrees with the union of reduced interfaces up to $\mathcal H^2$-null sets, has Radon area equal to cluster perimeter locally and is reduced in the set-theoretic sense that every centered ball has positive area. These assertions lift periodically.

### Passing to arbitrary Lipschitz deformations

Return temporarily to physical units. Let $W=\{f\ne I\}$, $\operatorname{diam}(W\cup f(W))=r<R/3$ for a Lipschitz map of $\mathbb R^3$. The empty case is immediate. Around a point of $W$ both sets are contained in the closed $r$-ball. Work in the lift. Truncate **all eight** pieces in a good larger Euclidean ball of radius between $1/2$ and 1, denoted $B$, where the map is identity near the cut. Push forward their oriented volume currents. They are integral with integer multiplicities $n_b$, and $\sum n_b=\mathbf1_B$ by boundary commutation and constancy for compactly supported top-dimensional currents. Equivalently the degree of the ball is unchanged. Take the odd carriers of each $n_b$ and assign overlaps in a fixed order. They cover $B$ almost everywhere because the sum is odd there. They agree with the original partition outside $\overline B_r$.

Each parity carrier has finite perimeter, with reduced boundary contained up to null sets in the image of the original reduced boundary by [Leonardi–Maggi, Proposition A.1](https://arxiv.org/pdf/1505.06709#page=31). One can see this from the integer BV multiplicity, the Lipschitz parity function on integers and domination of the derivative by the pushforward boundary mass. Disjointification creates no new interfaces outside the union by the BV set operations. Inside $B_{3r}$ the new interface measure is thus bounded by the area of $(K\setminus W)\cup f(K\cap W)$ there. There is an unchanged collar, so project this local competitor, leaving the rest unchanged. Since $R\le1/6$, the needed chart projects isometrically. Subtract the fixed part, allowing overlap of the image with that part, and bound the penalty by $\Lambda |B_{3r}|$. This proves
\[
 \mathcal H^2(K\cap W)\le\mathcal H^2(f(K\cap W))+36\pi\Lambda r^3.
\]
This local proof avoids applying a theorem about finite chamber volumes globally to an infinite periodic lift. No upper bound on the Lipschitz constant of $f$ enters.

### Lemma. Uniform Theorem A Input at Scale $R$

In coordinates centered at any point of the periodic lift and divided by $R$, **every** selected support satisfies [Leonardi–Maggi (2015), Theorem A, equations (2.7)–(2.9)](https://arxiv.org/pdf/1505.06709#page=7) with
\[
 L=36\pi\widehat\Lambda,\qquad \rho_0=1/3 .
\]
Here $\rho_0$ is a dimensionless test cutoff unrelated to N3. There are common positive $\varepsilon_0,\tilde\alpha,C_0$ and a common monotonicity coefficient $\lambda$. In a chart with scaled radius $t$ furnished by that theorem the physical derivative and inverse derivative are bounded by $C_0$ and their Hölder seminorms by $C_0 R^{-\tilde\alpha}$ in ordinary unweighted scaled-coordinate norm, or by $C_0(tR)^{-\tilde\alpha}$ with the chart itself normalized to radius one. In particular the latter weaker estimate suffices at every fixed ratio $t$.

**Proof.** Closedness, Radon area and positive area on centered balls were proved above. For a deformation of scaled diameter $s<1/3$ conjugate by the dilation. The area error after division by $R^2$ is $36\pi\Lambda (sR)^3/R^2\le Ls^3$. This is exactly (2.7) for all such maps, uniformly in $m$. We use the three-dimensional formulation in Theorem A. Its opening quantifiers fix $\tilde\alpha,\varepsilon_0\in(0,1)$ and $C_0\ge1$ before the choice of set, $L$ and $\rho_0$. Part (a) gives $\lambda=\lambda(L,\rho_0)$ making $\mathcal H^2(K\cap B_s(x))/s^2+\lambda s$ nondecreasing. Write $\theta_K(x)$ for its limit at zero, with $K$ here the scaled set. It also gives at each point a centered minimal cone and a radius $0<s<\rho_0/2$ satisfying (2.8) with equal density. For part (b), one may prescribe **any** centered model $X'$ at such a radius if
\[
 \theta_{X'}\le\theta_K(x),\qquad
 \varepsilon=\frac{\operatorname{hd}_{x,s}(K,x+X')}{s}
      +\frac{\mathcal H^2(K\cap B_s(x))}{s^2}+\lambda s-\theta_K(x)
      \le\varepsilon_0 .
\]

Here $\theta_{X'}=\mathcal H^2(X'\cap B_1)$, and $\operatorname{hd}_{x,s}$ is the maximum of the suprema of distance of points of either set inside $B_s(x)$ to the other set. Part (b) gives a cone $X$ of density $\theta_K(x)$ with $\operatorname{hd}_{0,1}(X,X')\le C_0\varepsilon$ and normalized distance from $K$ to $x+X$ at scale $t<s/C_0$ bounded by $C_0\varepsilon(t/s)^{\tilde\alpha}$. Thus $X$ is the tangent model. For $t\le s/C_0$, (2.9) supplies a $C^{1,\tilde\alpha}$ diffeomorphism $\Phi$ on $B_{2t}(0)$ with $\Phi(0)=x$, $B_{t/C_0}\subset\Phi^{-1}(B_t(x))$ and $B_t(x)$ covered. Inside that ball it carries the cone and its triple locus onto the set and its triple locus. Its norm and inverse norm are controlled by $C_0$.

For the explicit conversion first center the scaled coordinates so $x=0$. If the physical center is $x_{\rm ph}$ the chart and inverse are
\[
 \Phi_{\rm ph}(z)=x_{\rm ph}+R\Phi(z/R),\qquad
 \Phi_{\rm ph}^{-1}(w)=R\Phi^{-1}((w-x_{\rm ph})/R).
\]
The centered sup norms multiply by $R$, first derivatives are unchanged at corresponding points, and derivative seminorms multiply by $R^{-\tilde\alpha}$ exactly. Equivalently use $\widehat\Phi(z)=t^{-1}\Phi(tz)$, with seminorm multiplied by $t^{\tilde\alpha}$, and return with length $tR$. Restrict to $t<1$. Thus uniform estimates in a fixed fraction of the test ball have the claimed dependence and no hidden $m$ dependence.

The source for these precise quantifiers and chart statements is Leonardi–Maggi. Their proof attributes the monotonicity input to [David (2010), equation (3.13) and Proposition 3.14](https://doi.org/10.1007/s12220-010-9138-z) and the decay and parametrization input to his Theorem 12.8 and Corollary 12.25. We use the assembled additive version, with the plane, Y and tetrahedral cone classification in dimension three. This completes the lemma.

### A simultaneous area and distance test

**Good radius.** Align translations. For $\rho$ with $2\rho<R$, coarea on $(\rho,2\rho)$ chooses $s$ there with half the sum of spherical discrepancies at most $D/\rho$, ordinary BV traces and no perimeter mass on the sphere. Paste the reference inside $B_s$ and test on $B_{2\rho}$. Across the cut one pays exactly one unit per changed label location. Cancel the annulus, obtaining
\[
 P(E;B_\rho)\le P(E;B_s)\le P_* (B_s)+D/\rho+\Lambda D .
\]
Here $P_*(B_s)$ is local reference perimeter with the **same center**. At $\rho=\tau R$ the normalized error is $O(D/\rho^3)$ since $\Lambda R$ is bounded. It is $O(\tau^{-3}m^{-2})$ for $r_m=c_{\rm sc}/m$, and $o(1)$ for any fixed positive $\rho$ in G8. Use $s$ in both denominators. Replacing it by $\rho$ in the main term would lose the density threshold.

## G4. Simultaneous localization by labels

For both applications $D/R^3\to0$. Infiltration in G3 and the lower reference fractions are independent of the selection index.

For $h=C D^{1/3}$ with $C$ sufficiently large, $h/R\to0$. A competitor label support point farther than $h$ from that reference closed chamber contradicts infiltration and the total discrepancy. Reversing the roles uses the reference lower volume fractions. An interface point far from the reference interface has a single reference label throughout its ball and no other competitor label in the half ball. Conversely a ball at a reference interface contains two reference labels in fractions bounded below, hence both competitor labels and an interface. This proves bilateral Hausdorff distance $O(h)$ and purity in reference cores. When $D=0$ use equality of the BV partitions directly.

A stronger simultaneous localization is needed. At P, Y and T points the reference partition is locally bi-Lipschitz equivalent to its labelled polyhedral fan. At T use N2 on all sectors with synchronized radial traces. The difference from the identity has Lipschitz constant $O(r^\beta)$ on the flat skeleton by N5. Extend it componentwise on a local ball and use the near-identity inverse. The resulting map takes the whole skeleton onto the local one on a smaller ball by the sector charts, and maps the complementary wedges by a core sample. At Y use common arclength and smooth transverse directions, at P the graph. Thus for any incident subset $J$,
\[
 \operatorname{dist}(x,\bigcap_{j\in J}\overline C_j^*)
 \le C\max_{j\in J}\operatorname{dist}(x,\overline C_j^*)
\]
whenever the right side is sufficiently small. In a flat fan this is the linear inequality error bound for intersections of finitely many polyhedral cones. Indeed project on their intersection, decompose the projection residual into a nonnegative combination of linearly independent active unit normals by eliminating dependencies, and take its inner product with itself. The coefficients are bounded by a fixed multiple of the residual norm since there are finitely many independent subsets. This proves the bound. Compactness and smaller charts transfer it to the reference. Empty intersections have positive minimum maximal distance. No sharp $\sqrt{3/2}$ constant is required.

Each pair intersection is a union of closed faces. At a common tip or edge exactly one local sector has that pair. Analogously a triple determines one local ray at a tip and a four-tuple there determines the point. Distinct components of the same pair, triple or quadruple are disjoint compact sets, hence separated by positive distances. Choose tubes smaller than these separations for each label set. A nearest-vertex clearance does not supply them. A competitor point with all labels in $J$ present is now within $O(h)$ of the correct type of reference intersection, with a unique component whenever several are possible.

## G5. Correct centers and buffered charts

**First identify type without a quantitative scale.** Apply parts (a) and (b) of the theorem in G3 at every support point, on a point-dependent radius. Here P denotes a plane, Y is the product of three $120^\circ$ rays with a line, and T denotes the tetrahedral fan. Their local complements have two, three, four wedges respectively, each carrying one label by BV constancy. Every two are adjacent across a regular sheet. Equal labels on adjacent wedges would make that sheet absent from the reduced support, a contradiction. Thus the number of distinct closed labels at a point is exactly its type. This use precedes any comparison with a chosen reference cone. Finding a point near a reference vertex by Hausdorff distance alone would not give the requisite density inequality.

**Existence of centers by a simplex test.** Take $q=4$ at a reference tip and $q=3$ in a normal slice at a reference edge point a distance at least a fixed positive multiple of $R$ from the tips. In a flattening as in G4, use the centered regular $(q-1)$-simplex of radius $L_0h$ whose vertex directions point into the respective wedges. The flat chambers in this slice are the loci of maximal barycentric coordinate, since the vertices have equal norm and constant mutual inner product. Each facet opposite $i$ has distance at least $c L_0h$ from closed chamber $i$ by compact separation in the unit simplex. The same holds in space for the Y product. Local flattenings can be taken uniform on balls of radius comparable to distance from tips at the edge, by R4 and transverse limiting rays. Thus by G4 for fixed sufficiently large $L_0$ and eventually small $h/R$, the competitor closed supports of just these $q$ labels cover the simplex, and each misses its opposite facet.

If there were no common point, slightly enlarged relatively open neighborhoods of the closed sets would still have empty total intersection and still miss the respective facets by compactness. A subordinate partition of unity would map the simplex to its boundary, carrying every face to itself. Its restriction to the boundary is homotopic to identity by straight interpolation, impossible for a map extending over the simplex. Thus a common point exists within $O(h)$, of type T or Y respectively. This gives actual centers for all 46 tips and throughout the edge region. It uses no assumption about a linking loop on the unknown partition. At a competitor point far from the reference singular set on the $R$ scale, G4 gives exactly two labels, hence type P.

**Enter the quantitative theorem.** For each matched center $x$ with reference center $y$, $|x-y|\le Ch$, use the tangent model $X'$ at $y$ translated to $x$. Choose $\rho=\tau R$ with $2\rho$ much smaller than the distance to higher strata in the Y and P cases. The reference there is a near-identity parametrization of this model with derivative error $O(\rho^\beta)$ by R4, also on Y patches using tangent and sheet $C^{1,\beta}$ up to their boundaries. The constants are uniform on smaller relative patches by transverse separation. Take $s$ here to be the physical good radius from G3 and use $s/R$ as theorem radius. The bilateral normalized distance at the good $s$ is at most $C(h/\rho+\rho^\beta)$ by G4, allowing enlarged reference patches. For the reference area include the center shift by enclosing the cut in a model ball of radius $s+O(h+s^{1+\beta})$ and use its Jacobian bound. The model densities, obtained by summing half the angular lengths of the sectors, in ascending order are $\pi,3\pi/2,3\arccos(-1/3)$. Hence G3's total smallness expression in scaled units is at most
\[
 C\big(h/\rho+\rho^\beta+D/\rho^3\big)+2\lambda\tau .
\]
The density condition holds with equality by the type argument. For fixed $R$ choose the physical radii small enough as well. This establishes both excess and bilateral flatness, independently of the reference being almost-minimizing.

**Direction and margin.** Fix the desired derivative error $\kappa$ sufficiently small compared to all reference transversality bounds. Same-type cones close at unit scale are carried to each other by an orthogonal map arbitrarily close to identity as the error decreases. Otherwise a sequence of rotations has a convergent subsequence in the compact group whose limit stabilizes the reference cone, and composing by its inverse gives a contradiction. If $\Phi$ is the chart at $x$, $A=D\Phi(0)$ maps its source cone onto the tangent cone by blowing up the two-sided chart and using the decay in G3. Precompose with $A^{-1}$ and the small orthogonal identification from $X'$. The derivative is now within $\kappa$ of identity on a ball of a fixed smaller fraction of $s$, by the chart and inverse bounds and Hölder continuity. All statements here use translated and rescaled coordinates. With the smaller fraction denoted $b>0$, ensure coverage of a physical ball $B_{8b\rho}(x)$, with preimages in a convex source ball and a margin to both chart boundaries. This is possible by reducing $b$ using the inverse bound. Choose $\varepsilon$ before $b$ and use the same smaller $b$ for all three types. Derivative seminorms in physical units are at most $C\rho^{-\tilde\alpha}$. The labels in the chart agree with the reference sectors by sampling each wedge strictly inside at distance comparable to $b\rho\gg h$ from the walls and using G4. Work on connected smaller source wedges to propagate these samples.

One permissible order is to fix $L,\rho_0,\lambda$, then the directional tolerance and smallness target below $\varepsilon_0$, then $b$. Take $\tau^{\rm test}_T\ll1/24$ meeting the gauge and reference smallness tests. Take a tip core radius $\tau_T R\ll b\tau^{\rm test}_T R$. Choose a Y test ratio much smaller than $\tau_T$ with the same tests, taking edge centers outside the half tip core. Choose the edge core radius $\rho_1 R$ much smaller than $b$ times this Y test radius. Finally take the P test ratio much smaller than $\rho_1$. All these ratios are fixed before sending $h/R$ to zero. Every competitor point in a tip core is in a buffered T chart. Outside those cores but within $\rho_1 R$ of a reference edge the nearest edge point admits the preceding Y center and the buffered Y chart covers the point. All other points admit the P test. Thus every point has a whole ambient neighborhood of radius $cR$ inside one of the smaller charts for a common $c>0$. Reduction of $R$ in the fixed-scale application can be done before these choices with the same upper bound on $\Lambda R$.

## G6. Recovery of the global graph class

**Vertices and edges.** By G4 every T point is $O(h)$ from a reference T point with the same four labels. Each such neighborhood lies inside a G5 T chart with exactly one tip. Its outgoing rays are matched by the triple labels and the sample wedges. This gives a bijection and $O(h)$ vertex shifts at all three orbits. Each Y point belongs to the tube of its unique closed reference triple component. Work in that edge lift, possible since the reference arc is embedded with a fixed thin tubular neighborhood, including end caps. The charts give a compact one-dimensional manifold with boundary after adjoining just the corresponding two tips in this tube. Locally there is one ray of this triple at each end and no branching elsewhere. There is no artificial tube frontier by G4.

The projection on the **fixed** unit chord has derivative bounded away from zero on the edge in every chart by C2-B2 ($c_{\rm edge}>.93861$), the derivative tolerance and uniform continuity of reference directions. A circle would have an extremum of this function. A compact one-dimensional manifold has finitely many components by its finite connected chart cover, and each interval component uses two endpoints. Hence the only component is the required interval, and the projection is strictly monotone. If $l(s)=\gamma_e^*(s)\cdot u_e$, compose the inverse competitor projection with
\[
 l_m(s)=l_m^-+(l_m^+-l_m^-)\frac{l(s)-l(0)}{l(L)-l(0)}
\]
where $l_m^\pm$ are its two endpoint projections. This gives the required domain $[0,L_e^*]$. The difference in projection is $O(h)$ and G4 puts the point near the reference arc, so its full position error is $O(h)$ by the reference inverse. The inverse function formula in the buffered charts gives derivative seminorm $C R^{-a}$, $a=\min(\tilde\alpha,\beta)$, for nearby pairs. For pairs separated in parameter by at least $c'R$ use the uniform derivative bound.

**Faces.** For a fixed pair collect the points of simultaneous closed-label presence in the tube of a single reference component. G4 places them within $Ch$ of its closure. In the G5 charts they form exactly one closed sector per chart containing the pair, possibly restricted to a smaller ball, because every pair of wedges is adjacent on just one sector. Its boundary is precisely the prescribed cycle of the already matched arcs. Each boundary point is approached by points from the sector interior. This gives a compact surface with corners, potentially still disconnected at this stage. Use a lift of this face and its small neighborhood, for example inside a site lift of radius less than 1 enlarged slightly as in C2-G1. Overlaps continue the actual physical labels, including in the periodic copies.

Let $p,q$ be points of this candidate surface and $\pi_f$ its fixed plane projection. The global Lipschitz extension of the reference height (finite by quasiconvexity) and the two nearest reference points give
\[
 |p-q|\le C(|\pi_f p-\pi_f q|+h).
\]
Equal projections force both points into one buffered chart since $h=o(R)$. So do projected distances below $c'R$ with a suitably small fixed $c'$. In that chart pull back under the normalized G5 map to the **same** plane, half-plane or convex closed T sector (opening $<\pi$). The straight segment stays in the enlarged source ball and the sector. The linear reference projection on its span has least singular value bounded below by transversality. Integration of the derivative perturbation along this segment gives a strictly positive lower Lipschitz bound on the perturbed projection. The reference plane used at a chart center agrees up to uniformly small angular error with the relevant sector direction by R4. Thus projection is globally injective and has uniform local inverse bounds. This argument also works on the boundary with vertex endpoints included.

The projected cycle is consequently Jordan. Projection of the surface interior is open by local invertibility, bounded by compactness and relatively closed off the cycle by compactness and identification of its entire boundary. It misses the cycle by injectivity. It is nonempty and must therefore be the bounded Jordan component. This excludes extra components, bubbles, handles, multiply covered disks and wrong attachments. For nearby projected pairs the common chart and the inverse derivative formula give $[Du_m]_a\le C R^{-a}$, and for distant pairs the bounded slope suffices. Values differ by $O(h)$ from the shifted extension by G4, its Lipschitz bound and the $O(h)$ vertex shifts. In particular these statements hold on the moving domain, including points outside the old polygon. The argument only uses sufficiently small displacements of the three kinds of tips and imposes no competitor angle equations at the level of the initial graph class.

The resulting graph data specify the whole interface. Once G7 gives small $C^{1,\alpha_*}$ norms, N1 and the geometric part of N4–N5 give an ambient isotopy even if chamber connectivity has not yet been assumed. For this use take $V=h_v$ in the forward construction and extend the resulting small skeleton map. Reference chamber interior samples retain their labels by G4, so the complements match as well. This avoids using global chamber topology in order to prove it. In physical units $h=O(m^{-5/3})$ and $R^{-a}=O(m^a)$ in the first selection.

## G7. Interpolation and finite slope

For each point of a projected face one needs two line segments of length $cR$ with uniform positive sine between them. In a buffered G5 chart the model projected cone is a plane, a half-plane or a convex sector with angles bounded away from zero and $\pi$. Choose two unit directions strictly inside it with uniform distance from its bounding lines on the unit circle. From any point of the model, translation by $t$ times either direction stays inside with margin at least $c' t$ from those lines. In planar coordinates the actual projection is identity plus a map of arbitrarily small Lipschitz norm after the invertible linear part is removed. Extend this perturbation from the patch by McShane with small norm and invert by contraction. The inverse image of the desired segment differs from the model translated point by at most $C\kappa t$. Take $C\kappa<c'$ and shorten to remain in the buffer. This proves the segment assertion at and near corners, including points near two sides. A single one-sided interval of fixed length suffices on the edge parameter domain.

Reduce the exponent of Theorem A to $0<a\le\beta$ and, if needed, smaller so $\alpha_*=a/6<\alpha_{\max}$. By C2-B1 one has $1+\alpha_*<3/2$. For a shifted height difference or edge difference $w$, N1 and G6 give $M_0=\|w\|_\infty\le C m^{-5/3}$ and $K=[Dw]_a\le C m^a$. Each directional derivative costs $2M_0/\ell+K\ell^a$ by integration. The uniformly invertible directions yield the same bound up to a constant for the full derivative. Choose
\[
 \ell=m^{-(5+3a)/(3(1+a))}=o(R),\qquad
 \|Dw\|_\infty\lesssim m^{-2a/(3(1+a))},\qquad
 [Dw]_{a/6}\le(2\|Dw\|_\infty)^{5/6}K^{1/6}
 \lesssim m^{a(3a-7)/(18(1+a))}.
\]
This tends to zero for **every** positive such $a$. The estimate loses exponent. The two-stage limit does not need an effective lower bound on $a$. Constants for entry may depend on the symbolic threshold in N6.

[CONDITIONAL on Goal B c_0 > 0] Choose one sufficiently large integer $m_*$. The aligned minimizer of $P+m_*D$ now has $P\ge P_*$ by N6. Since the minimum is at most $P_*$ it equals $P_*$, and every admissible competitor satisfies $P-P_*\ge-m_*D$. The alternative of a strictly smaller penalized minimum for every finite slope has been excluded. This proves the finite slope on the closed neighborhood, which is all that selection requires. If a whole-space linear estimate is desired enlarge the slope to at least $P_*/\varepsilon_1$ using $P\ge0$ outside.

## G8. Fixed-penalty selection and conclusion

[CONDITIONAL on Goal B c_0 > 0] **Proof of Theorem 1.1(ii).** Suppose for some $0<\gamma<c_L(\alpha_*)$ there are labelled equal-volume competitors $F_k$ with $d_k=D(F_k)>0$ decreasing to zero and $P(F_k)<P_*+\gamma d_k^2$. Zero distance is already a translate by compactness. Set $M=2m_*+1$. Minimize $P+M|D-d_k|$ over the same closed neighborhood. G2's compactness proof applies directly. Only the penalty is Lipschitz. No square-root smoothing or derivative of the translation optimizer is needed. For a minimizer with $d=D(E_k)$, comparison and G7 imply
\[
 M|d-d_k|\le m_* d+\gamma d_k^2,\qquad
 \frac{M-\gamma d_k}{M+m_*}d_k\le d\le\frac{M+\gamma d_k}{M-m_*}d_k .
\]
Hence eventually $d_k/2\le d\le3d_k$, with room to the neighborhood boundary and $P(E_k)\le P_*+1$. Use G2 with $m$ replaced by $M$ and $P_*$ by $P_*+1$ in the comparison constants. The penalty change is at most $M(1+2C_D(P_*+1))d_0=O(M r^3)$. This gives a fixed positive radius and finite constant independent of $k$. Shrink this radius once so the scaled constant fits G3's common upper bound before choosing chart ratios. Then $h=O(d_k^{1/3})$, $K=O(1)$ and G7 with $\ell=d_k^{1/(3(1+a))}$ gives norm $O(d_k^{5a/(18(1+a))})$. All graph and labelling conclusions hold after alignment.

By N6, $c_Ld^2+M|d-d_k|<\gamma d_k^2$. In particular $d/d_k\ge1-\gamma d_k/M$. The resulting $c_L(1-\gamma d_k/M)^2<\gamma$ contradicts $\gamma<c_L$ in the limit. Thus some $\delta_*>0$ works for each such coefficient. This proves the claimed implication against arbitrary finite-perimeter partitions with the prescribed labelled volumes, modulo the three translations of the fixed torus only. No numerical radius follows from these compactness arguments.
