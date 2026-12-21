# Goal B · Coercivity on the fixed torus and Goal A uniqueness

## Theorem

[PROVED] For the exact equilibrium of the [Goal A master](../cert/goal_a_master_cert.json), with the coupled trace, volume and physical mass conventions of the [interface](../bc_interface_spec.md), take

\[
 \alpha_G=0.38848,\qquad C_G=M_Q=180.271,\qquad
 \mu_{\rm cert}=1.8537324666415381,\qquad
 c_0=\frac{22504312145028272534}{5703537889582548065625}>0.00394567 .
\]

The constants bound the form on the full coupled space by
\[
 \alpha_G\|\nabla v\|_2^2-C_G\|v\|_2^2\le Q_*(v,v),\qquad
 |Q_*(v,w)|\le M_Q\|v\|_{H^1}\|w\|_{H^1}.
\]
The fourth eigenvalue on the exact volume kernel is at least \(\mu_{\rm cert}\), and \(Q_*(v,v)\ge c_0\|v\|_{H^1}^2\) for every volume-preserving field orthogonal to translations in physical mass. The zero of Goal A is unique in the closed radius \(10^{-7}\) ball about the welded center. The derivative at the zero is injective and the derivative at the center has two-sided inverse \(R\).

[PROVED] The analytic inputs and sign conventions are [B1 §§2–7 and 9](b1_coercivity_audit_and_bridge.md). In particular §2 derives unrestricted Lipschitz stationarity, the uncut second variation with **plus** the cyclic Robin term and the bilinear translation Ward identity. The finite tests below discharge the numerical hypotheses in §§6, 7, 9 and 10. This uses the fixed torus and no pointwise estimate on the unknown equilibrium's curvature at a tip. The [verifier](verify_goal_b_coercivity.py) checks the master SHA-256 and all 69 transitive files, including the P4-C center, C1.1 curves, C1.2 weld and **replacement** C1.3 bulk bounds. Only the replacement bounds are invoked where the original ceilings were rejected. No stability data or arithmetic from the old second-variation computation enter the proof.

## Geometric enclosure

[PROVED] The two projected half pentagons and planar quarter hexagon are stamped in 48, 48 and 24 copies. The square order is \(00,10,01,11\) in B1's character checker. The bottom seam is straight. The left, right and top sides respectively are \((a,12,-b)\), \((8,24,-2)\), and (straight, flat 24, flat 12), with a minus reversing the parameter. The common half-knots in thousandths are \(0,6,18,38,66,110,166,230,312,405,500\), reflected exactly. The diagonal is 00–11 except at indices (0,19) and (19,0). Thus there are 96,000 triangles.

[PROVED] The 224-bit backend reconstructs the locked limb sums, exact subthreshold orbit enclosures and common ramps as in C1.1. It revisits 5,384 panel intervals. On 12, 24 and 48 it solves the same joined implicit equations with 32 Taylor slots, covering all candidate regimes on knot slabs and retesting adjacent continuation tubes. The terminal pieces use the pinned one-sided velocity calculation and integration from the tip. The axis is exact after subtracting its original height, with zero cyclic coefficient by rotation. Its projected coordinates are \((0,v_{22}t)\), so the one-sided projected derivative at the terminal tip is exactly \((0,v_{22})\). At 48 the solver first takes the two-F1 root \(X\), then forms \(G=X+(h_2(P_2X)-H_2X)N_{20}/3\). Both F1 graphs use the shifted feet, and \(P_2G=P_2X\). For the planar face the exact curves in centered coordinates are
\[
 (v_1,1-\sqrt5 u_1),\qquad
 (1.5-\sqrt2 u_2-\sqrt3v_2,1-\sqrt2u_2).
\]
Welded graph jets are enclosed by adding the whole C1.2 partial-error intervals to the reconstructed base jets on these domains. B1 §3.1 extends the bounds through order two to the tips. No small incidence gap is treated as equality.

[PROVED] The code checks strict angular increase of each oriented side around the mean of the four corners. Each side stays in the open half-plane through this mean parallel to its chord, so its angle increase lies in \((0,\pi)\). By exact incidence the four increments add to a positive multiple of \(2\pi\) below \(4\pi\). The boundary is simple of degree one. On a depth-four dyadic subdivision in both local cell coordinates the Coons formula combines the mixed term before widening. Its planar determinant is everywhere greater than 0.07259976. Consequently the chart covers its Jordan interior once, including the boundary by continuity, and has bounded local inverse derivatives. Compactness gives the required bi-Lipschitz charts.

[PROVED] Each 4 by 4 group of small boxes on a curved chart uses a 12-slot graph slope enclosure at an interior anchor and integrates the C1.3 Hessian bound along images of parameter segments. The entire path stays in that group, with speed bounded using both derivative columns. In groups touching a tip the slope uses the locked jet and \(1.05(0.23)s^{0.64}/0.64\) along the straightened polar ray instead. The surface density is the planar determinant times \(\sqrt{1+|\nabla h|^2}\). Both triangles include every subbox bisected by their diagonal.

[PROVED] For lifted tangent columns \(U,V\), let \(G=\operatorname{Gram}(V,-U)/J\). A dyadic triangular \(L\) gives \(G_c=LL^T\). For \(B=L^{-1}GL^{-T}\), \(D=\det B=1/\det(G_c)\), the code bounds \(t^2\ge ((B_{11}-B_{22})/2)^2+B_{12}^2\). The checks
\[
 0<\ell<\sqrt{D+t^2}-t,\qquad D+\ell^2-2\ell\sqrt{D+t^2}>0
\]
prove positive leading and full minors of \(B-\ell I\) by monotonicity and hence positivity in original coordinates. The minimum \(\ell\) exceeds 0.91197307. The transformed squared diameter uses all three edge differences and the exact rational inverse of \(G_c\).

[PROVED] During synthesis the anchor uses point midpoints of the lifted columns and density for division and square root, followed by downward quantization of the three entries of \(L\) to 40 fractional bits. These points serve only to choose a candidate. During verification the candidate is the stored rational \(L\). Both modes then use **all** original 224-bit subbox enclosures. For any real ball \(X\) use \(H(X)=\max(\sup(-X),\sup X)\) with outward endpoints. With \(y=V/a\) and \(z=-(U+by)/c\) for the entries \((a,b,c)\) of \(L\), each contribution to \(t\) is bounded above by
\[
 \frac{\sqrt{H((y\cdot y-z\cdot z)/2)^2+H(y\cdot z)^2}}{\inf J}.
\]
The denominator is a positive point lower bound. This avoids a loss of working precision from division by a wide density ball. During synthesis only, outward dyadic padding (\(2^{-28}\) on \(\ell\) and regular Robin bounds; \(2^{-32}\) on planar determinants, nonzero tip distances and densities) places the stored rational certificate comfortably inside FLINT's 30-bit `mag_t` radius quantization across ARM64 and x86-64 builds. Verification applies the exact zero-tolerance 224-bit containment and strict minor tests directly to the stored rationals, reporting exact cell, triangle, subbox and margin diagnostics on any failure.

## Disk and boundary charges

[PROVED] For every full-face tip, including reflected images, the verifier bounds planar distances on each closed cell. Each corner cell lies inside its own disk of radius \(a\) strictly below \(b=.085\), disjoint from all other outer disks. With \(\delta=.35\), each row below uses the dyadic upward rounding of the positive Young split root from B1 §10 and recomputes both costs from §4.2. Displayed entries are rounded upward. The exact values in the certificate govern allocation.

| Face and tip | Inner radius | Angular split | Gradient cost | Annular mass |
|---|---:|---:|---:|---:|
| F1 c0 | 0.006505269 | 0.285136571 | 0.379305458 | 9.872527008 |
| F1 c1 | 0.003381278 | 0.220398432 | 0.292956372 | 6.444763145 |
| F1 c2 | 0.002894138 | 0.206627402 | 0.274610468 | 5.827719091 |
| F2 c0 | 0.005977716 | 0.276177122 | 0.367344059 | 9.339038611 |
| F2 c1 | 0.003193587 | 0.215268725 | 0.286121689 | 6.210865813 |
| F2 c2 | 0.002901468 | 0.206846195 | 0.274901892 | 5.837255394 |
| F3 c0 | 0.004828811 | 0.254325196 | 0.327443689 | 8.101595680 |
| F3 c1 | 0.002588106 | 0.197129699 | 0.253804488 | 5.412206412 |

[PROVED] Wherever a lower distance is at most \(b\), the outer disk pays its full gradient cost. The annular mass is omitted only on its verified corner cell. The verifier checks that every corner cell has lower distance greater than \(2b=0.17\) to every other tip, including reflected tips. The minimum certified lower bound is \(341007363/1073741824>0.31758\). It also checks that at most one outer disk is active on each of the 1,200 cells. These checks close audit item M-2. Every tip uses \(.27s^{-.36}\) with both signs allowed. Every curved noncorner cell also pays \(.23^2\min(.14,d_-)^{-.72}\).

[PROVED] On regular arcs, each panel is subdivided to width at most \(1/2048\), with every intersecting piece included in the segment hull. The velocity uses the Cauchy derivative remainder for the same physical curve. Applying the inverse graph metric to the outward planar normal and normalizing gives the conormal. The second form uses the welded Hessian and the cyclic normal orientation. For 48 the signed cycle is \((b,2,-a)\). For a mirror use \((n,-\mathrm{reflection}(n),-\operatorname{sign}(n_x)e_x)\). The dot product determining the outward cyclic sign has absolute value above 1.7, well beyond the normal and conormal errors in B1 §3.5. Reflection gives the flat coefficient \(-2q_{\rm curved}\). The negative charge uses the lower signed endpoint and upper speed, while the positive Jensen term requires a strictly positive lower endpoint and uses lower speed. This calculation takes no samples and makes no extrapolation of a sign into a cap.

[PROVED] The global ranges below are hulls of the regular segment bounds. The verifier makes its sign decision separately for each segment. The counts omit the axis, whose coefficient vanishes identically.

| Recipient | Regular segments | Positive infimum | Negative part charged | Lower \(q\) | Upper \(q\) |
|---|---:|---:|---:|---:|---:|
| 48 on F1a | 18 | 0 | 18 | -0.94962406 | -0.08067633 |
| 48 on F1b | 18 | 16 | 2 | -0.01540050 | 0.41277025 |
| 48 on F2 | 18 | 18 | 0 | 0.09587112 | 0.53700031 |
| 12 on F1 | 19 | 19 | 0 | 0.03696605 | 0.48064149 |
| 24 on F2 | 18 | 18 | 0 | 0.15835916 | 0.68827436 |
| 12 on F3 | 19 | 0 | 19 | -0.96128297 | -0.07393211 |
| 24 on F3 | 18 | 0 | 18 | -1.37654870 | -0.31671833 |

## Exact discrete comparison

[PROVED] The Crouzeix–Raviart map takes **parameter** side means. With the B1 §5 interpolation constant .1893, use the rational splits \(\max(.02,V_Kc_K/(.20w_K))\) and \(\max(.08,t_K\sum R_-/(.35w_K))\). Exact local assembly gives \(a_K>0.33461795\) and \(k\le 0.0002551095917283\). Each triangle uses its own density endpoints in the diagonal mass and their exact midpoint in the flux. The edge signs and cap costs are the same on every symmetry copy.

[PROVED] Symbolic labels distinguish four free coordinate orbits and the half and integer orbits modulo two. The ordered patch lists, positive physical side directions and chamber pairs determine each segment uniquely, including reversals on the top edges. There are 1,160 interior side pairs per patch, 72 seams with one free coordinate per segment and 112 triple sides with two. The total is 145,120. A sorted chamber pair orients each normal. For the three sorted pairs of chambers \(a<b<c\), the plane is \(v_{ab}-v_{ac}+v_{bc}=0\). The generators are \((1,1,0),(0,1,1)\). Sum their signed images over the 16 group elements with character weights, divide by integer content and retain independent restrictions at one orbit representative. The code checks equivariance on all images, independence by minors and completeness by the character dimensions. Strictly positive triangle masses then give positive definite discrete mass.

[PROVED] Both a field and the difference of a volume vector on a chamber pair acquire the same orientation and character factors. Thus each representative patch contributes its orbit size times its exact product. With unnormalized flux columns \(W\), the matrix tested is
\[
 \mathcal A=\begin{pmatrix} K_h-\lambda M_h&W\\ W^T&-\operatorname{diag}(A_p/24)\end{pmatrix},
 \qquad \lambda=39/20.
\]
Schur complementation subtracts precisely the active rank \(r\) from the negative index. The multiplicity-weighted volume rank is seven.

[PROVED] The following are one-sided inertia bounds. The margin column rounds the smallest exact row margin downward. The last column is the certified sector lower bound after transfer on a subspace of codimension at most \(b\).

| Block | Dimension | Copies | \(r\) | \(b\) | \(n_-(D)\) | Entries of \(L\) | Margin | \(\mu_B\) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `++++` | 7320 | 1 | 2 | 0 | 2 | 124589 | 0.000000238354455 | 1.8537324666415381 |
| `+++-` | 7340 | 1 | 2 | 0 | 2 | 126210 | 0.000000238417763 | 1.8537324666415381 |
| `++-+` | 8520 | 3 | 0 | 1 | 1 | 147009 | 0.000000238417722 | 1.9428346274709584 |
| `++--` | 8500 | 3 | 1 | 0 | 1 | 154843 | 0.000000238417427 | 1.9059320192731743 |
| `--++` | 9640 | 3 | 0 | 0 | 0 | 180729 | 0.000000238417902 | 1.9428346274709584 |
| `--+-` | 9660 | 3 | 0 | 0 | 0 | 180789 | 0.000000238417844 | 1.9428346274709584 |
| `---+` | 10760 | 1 | 0 | 0 | 0 | 215552 | 0.000000238417806 | 1.9428346274709584 |
| `----` | 10740 | 1 | 0 | 0 | 0 | 215492 | 0.000000238417699 | 1.9428346274709584 |

[PROVED] A build uses sparse floating elimination at shift \(2^{-22}\) to propose a simultaneous permutation and factors. Only integer arrays are stored. The archive has one group per zero-based block, with original-to-permuted indices S, CSC arrays ptr and idx, and L and D in signed 128-bit two's-complement integers stored low limb first, divided by \(2^{80}\). Replay disables pickle. It checks the permutation, strict index order, unit diagonal and every pivot sign. The full lower support products include every off-pattern entry. For each input \(p/q\) the residual has numerator \(2^{240}p-q\sum L_{ik}D_kL_{jk}\) with integer factors and denominator \(2^{240}q\). Absolute row sums count off-diagonal entries in both rows. All 32,776,692 lower-triangle products are included. The strict margins prove
\[
 S\mathcal A S^T-LDL^T\succ0,\qquad
 n_-(\mathcal A)\le n_-(D)\le b+r .
\]
The smallest margin occurs in `++++` and exceeds \(2.38354\times 10^{-7}\). The digest identifies the witness. Its mathematical validity follows independently from this inequality.

## Transfer and uniqueness

[PROVED] The exact rational B1 checks give \(\varepsilon_{\rm grad}\le1.0624\,10^{-5}\), \(\varepsilon_{\rm mass}\le0.001209\), \(\varepsilon_{\rm vol}\le8.162\,10^{-6}\). In B1 §6 the penalty is 24 and the split is .90. The unrounded volume sums are built as rational numbers. The certificate stores their numerator and denominator in hexadecimal. The following upper bounds are passed to the scalar estimate.

| Blocks | \(\Gamma\) | \(D_v\) | \(f\) | \(d\) |
|---|---:|---:|---:|---:|
| `++++`, `+++-` | 2.1135237522652420 | 0.0017579063541728 | 0.0245866162786094 | 0.0890803542436094 |
| `++--` | 1.0499871001136348 | 0.0007280088782122 | 0.0122144971876067 | 0.0368917101941282 |
| Remaining five | 0.0000000000000000 | 0.0000000000000000 | 0.0000000000000000 | 0.0000000000000000 |

[PROVED] On the **exact** volume kernel subtract the zero true flux from each midpoint row. The three terms are the CR remainder, the density variation and the moved-area error. With \(j\) the relative area error, the mass term has coefficient \((1+j)\sqrt{D_v}+j\sqrt\Gamma\). This gives the penalty drain \(f<1\) and mass loss \(d\) of §6. Apply
\[
 m=\lambda/(1+\lambda k/(1-f))-d,\qquad
 \mu=\frac{(1-\varepsilon_{\rm grad}/\alpha)m-\varepsilon_{\rm mass}
 -\varepsilon_{\rm grad}C/\alpha}{1+j}.
\]
The uniform envelope \((k,\Gamma,D_v)=(.0005,2.3,.005)\) gives \(\mu\ge 1.6884504967319709\) and \(c_0>0.003597130206\). At the weaker shift 1.5 the same envelope still gives \(\mu>1.23928\). The theorem uses the minimum of the sharper sector bounds in the table. No optimization of the shift is claimed.

[PROVED] Cyclic conjugates recover all mirror parities with the indicated multiplicities. Only the third row spends a negative-index slot, with three copies. Min–max gives the fourth eigenvalue bound. The exact three translations are linearly independent by the coordinate flat faces and annihilate the entire form by the Ward identity. They exhaust the subspace below the gap. Combining the mass bound with Gårding gives \(c_0=\alpha_G\mu_{\rm cert}/(\mu_{\rm cert}+C_G+\alpha_G)\).

[PROVED] In the invariant sector the augmented index is at most two, exactly the volume allowance. This discharges B1 §9 step 8. Indeed the five endpoint coordinates recover the raw linearized angle equations by the locked star image argument there. For a kernel vector at the zero, the normal component is coupled, volume preserving and invariant. Green's formula with the linearized angle law gives zero quadratic form, since the pressure variation multiplies zero chamber flux and the tip collar terms vanish. Invariance gives translation orthogonality by inversion. The invariant comparison forces the normal field to vanish. The common residual velocity is tangent to every junction, hence zero at vertices. The fixed transverse gauges kill the remaining edge components, the minimum-norm lift vanishes and the vertical transversality and F1 equation kill the graph and pressure components.

[PROVED] Write \(S=D\mathcal F(u^*)\), \(L=D\mathcal F(\tilde u)\) and \(E=S-L\). The right inverse \(R(I+ER)^{-1}\) is now a two-sided inverse of \(S\). The tested bounds are
\[
 \rho=5947\cdot1629\cdot4.502612\,10^{-8}=0.43619787675756,
 \quad \frac{\rho}{1-\rho}<.7737,\qquad
 5947\cdot1629\cdot10^{-7}=.9687663<1.
\]
Thus \(L=(I-ES^{-1})S\) is invertible, \(L^{-1}=R\), and integration of the derivative along a segment between any two zeros in the closed ball bounds their distance by .9687663 times itself. This proves full-ball uniqueness.

## Reproduction and data layout

The earlier Linux x86-64 and macOS ARM64 comparison found 18 cells with different 40-bit tensor entries, and a subsequent x86-64 verification caught 96 curved-face triangles where FLINT's `arb_mat_mul` block `double` multiplication inside pinned `Polar.fields` shifted the slope midpoint by ~10^-16 (ARM64 FMA vs x86-64 SSE2/AVX2), crossing a 30-bit `mag_t` binade boundary in `tensor()` by up to ~1.3e-11 — larger than the previous 2^-40 (~9.1e-13) synthesis margin. Synthesis now uses conservative outward dyadic padding (`2^-28` on `ell` and regular Robin bounds; `2^-32` on planar determinants, nonzero tip distances and densities), while `--verify` retains exact zero-tolerance 224-bit containment and strict minor assertions with detailed cell/triangle/margin diagnostics on failure.

Use Python 3.13 with python-flint 0.9.0, NumPy and mpmath. The build also uses SciPy. Run from the repository root with assertions enabled. The following checks preserve the supplied certificate and archive.

```sh
B=research_v2/goal_b
python3 -B "$B/b1_bridge_check.py"
python3.13 -B "$B/verify_goal_b_coercivity.py" --verify --workers 12
python3.13 -B "$B/verify_goal_b_coercivity.py" --strict-resynth --workers 12
python3.13 -B "$B/verify_goal_b_coercivity.py" --negative-tests
```

- **`--verify`** is the cross-platform proof check. It validates the master, 69 pins, bridge, source and witness digests. It reconstructs all 5,384 panels, Coons charts and subboxes at 224 bits. Every stored determinant and tip distance must enclose the fresh extrema in the prescribed direction. Both triangles per cell must pass density containment and both strict minor tests for the stored \(L,\ell\). All 128 regular Robin intervals must enclose both coefficient and speed. No numerical tolerance is used. The proved rational records feed the exact CR assembly. The verifier checks the local and eight block digests, all integer products, positive row margins and every derived rational, including the transfer and uniqueness bounds.
- **`--strict-resynth`** is a reproducibility diagnostic. It regenerates the geometry and Robin records from scratch, reuses the archived factors and compares the complete serialized certificate byte for byte. A mismatch writes the regenerated bytes to `goal_b_resynth_diag.json`, prints the count and paths of differing JSON values and the fresh margins, and exits nonzero. A formatting-only difference has zero differing value paths.
- **`--negative-tests`** first accepts valid in-memory fixtures, then requires rejection of a raised \(\ell\), lowered \(J_+\), raised planar determinant bound, tightened Robin lower bound, altered positive pivot and altered off-pattern fill. The fill sign change leaves the diagonal residual unchanged and breaks cancellation at a position absent from the input matrix.
- **Build** with `python3.13 -B "$B/verify_goal_b_coercivity.py" --workers 12` only to replace both outputs. Different floating proposals may yield different valid witnesses.

[MEASURED] On macOS ARM64 the bridge check and 12-worker build exited 0. The build and replays used Python 3.13.15 directly with python-flint 0.9.0, NumPy 2.5.5, mpmath 1.3.0 and SciPy 1.18.1 installed in an isolated directory on `PYTHONPATH`. The test home `HOME=/tmp/clean_home_b` remained empty. With 12 workers each, `--verify` and `--strict-resynth` exited 0 and preserved both file hashes. Strict resynthesis matched every byte. The six negative tests passed in 0.29 seconds. Running `python3.13 -B -O "$B/verify_goal_b_coercivity.py" --verify` raised `RuntimeError: Assertions required` before loading the inputs.

| File | SHA-256 |
|---|---|
| `../cert/goal_a_master_cert.json` | `59c582ade66146af21d4ea6a1eca35ae924e2559ab93f3329c65829ce7d54f79` |
| `b1_bridge_check.py` | `a2b0064811daf203a2a4a16e32606d90de0499243d933dfff6772387ea26a3c0` |
| `verify_goal_b_coercivity.py` | `3b2ccbef943ba2e736109fe4c1a0543ca7eaf8db93d7877e265b7bb6a50801df` |
| `goal_b_ldl_factors.npz` | `93a96b7ba26f2488ff862c06b8dde923885376bd4fb159e6d0f77514f9fe1e45` |
| `goal_b_coercivity_cert.json` | `1a70abe424ed1fc6c62d67a3ddcd033a5ab9e1552e4cf2f7859cec071e2584bc` |

[PROVED] The [certificate](goal_b_coercivity_cert.json) records exact ratios as strings and the two long ratios per block as pairs of hexadecimal integers. Cell keys are zero-based (face family, horizontal index, vertical index). Values are the planar determinant lower bound, all lower and upper tip distances and two records \((L,\ell,J_-,J_+)\), with \(L\) stored as its three lower entries. In the same cell and triangle order, local bounds contain \((w,V,a_K,c_K/a_K,h^2,\epsilon_v,\epsilon_r)\). Caps contain \((a,\eta,\eta_c,V_c)\). Regular boundary records contain signed lower and upper coefficients followed by lower and upper common speeds. Matrix digests cover sorted lower-triangle index pairs and exact values in compact JSON with one terminal newline. The [factor archive](goal_b_ldl_factors.npz) contains no geometry or matrix data.

### Exact replay values

The following values use the certificate's rational representation. Each block line gives the character, matrix SHA-256 and exact minimum row margin.

```text
local_matrices_sha256 = 4088c6f4dba44079a8bb19c260bc718cddbcbb444cfb815ee58e679008ebf411
min_det = 77953403/1073741824
min_ell = 61201477/67108864
a_min = 12589721295912107886386804296110856980299805236700281075701749461143552902820391/37624165423919800256014081720447813626471202840395942583933138370560000000000000
k = 2551095917283/10000000000000000
mu_cert = 18537324666415381/10000000000000000
c0 = 22504312145028272534/5703537889582548065625
rho = 10904946918939/25000000000000
reverse = 10904946918939/14095053081061
full_ball = 9687663/10000000
r_exist = 1125653/25000000000000

++++ 2fcf47ce39a1af6d8a0cd3f7c7816cb5f674aa0160dea9f6c00e651d15b9a34f 574531262914369033300389823100238845292486847611515695187869/2410407066388485413312943138511743903783304490674189252952064000000
+++- a0f1365813e1941f84cfe68e6014686de4cbfde003a203d7cfb2a8a69113f3b0 18707156926596287433895106346673550501432904034366877146413/78463771692333509547947367790095830201279443055800431411200000000
++-+ c31b93e38661dd2178dc3d08a1e8fd260876a4e7816645976047da528488c662 1197257837766765049421451517274842728980087292297387311777507/5021681388309344611068631538566133132881884355571227610316800000000
++-- 5041855f096745eec99f19f14b0a2104af520f52667bb3296c44aa94d0629271 155168009803137231899921120420920848908879648521/650824947873917705762578402068969782190532460544000000
--++ 4eff956e2726f999e50ee58e47ee28219d8f957005eaa56f4ccfe5f4fbe84652 446013637954553741725892004068077860592078541308843/1870722095783555735300716585876842265159593655009280000000
--+- db0df5822e680c32f209adaff3f7f58443050c5692f58fab7ca84e385c91b143 63018291049340276422738530465645122166341194482499728604754027062558339329909446063199230286416132400851060417410228049/264318685154563894827114245709658131034725909336904174577740058366908031880720984681753514817203049327625794224128000000000000
---+ e4e5bc84497a2307f90f8a9fd9f3643289754a840f0816a6e40a557575653c12 392700709322963559198321162326382368321472155702958920476403917/1647111495365465032430511144649691667585258068627362656183910400000000
---- 62a53a77abc303e5335c61b773ac003c84585f8fb2c40d763225020de2966e65 14558653910603192745525088150745659992765988651092629279006951/61063645681841630470594559508964178895843713763746127741452288000000
```
