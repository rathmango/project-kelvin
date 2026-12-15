# Stage 1 (`Spec S22`): Computer-Assisted, Symmetry-Free Nonlinear Local Minimality of the Certified Curved Weaire–Phelan (`A15`) Foam on $\mathbb{T}^3$

- **Spec Reference:** `docs/specs/S22_stage1_nonlinear_local_minimality.md` (`Gate S22-C`)
- **Upstream Frozen Anchor (`Spec S21`, `Audit V11` `[P]`):** `docs/proofs/S21_analytic_S1_S3_S8_and_LM2017_gap.md`, `experiments/results/S21_gate20a2c_theorem20a_certificate.json`, `experiments/results/S21_gate20b_theorem20b_certificate.json`, `experiments/results/S21_stage0_certificate.json`
- **Stage 1 Computational Certificate (`Gates S22-A`, `S22-B`, `S22-D`):** `experiments/results/S22_stage1_certificate.json` (generated deterministically by `experiments/scripts/s22_stage1_verify.py`)
- **Evidence Status:** **`PASS [P]`** (`Audit V12`, Independent `L3` Verifier `claude/opus` `xhigh`, `0 P0 / 0 P1`, `docs/verifications/V12_S22_stage1_audit.md`; post-audit revision closing non-blocking `P2-A`, `P2-B`, and `N1–N15`)
- **Certificate Generation:** The certified quantitative bounds quoted in this document are those of the current primary certificates in `experiments/results/` (Spec S20v2 Amendment A1, remediation rounds R1 and R2 of its amendment log and round R3, including the shifted F2 evaluation, weighted inverse norms, directed penalty sums and interval quadrature updates. Precision is 169-bit `mpmath.iv`, `mp.iv.dps = 50`), with lower bounds rounded down and upper bounds rounded up at the displayed precision. `Audit V11` and `Audit V12`, cited in this header and in the text, examined the preceding certificate generation and are cited as historical records; the theorem statements and analytic arguments are unchanged.

---

## 1. Standing Setup, Frozen Stage 0 Anchor, and Interval-Certified Geometric Constants

### 1.1 Reference Periodic Foam $\Sigma^* \subset \mathbb{T}^3$ and Frozen `Spec S21` Inputs

Let $\mathbb{T}^3 := (\mathbb{R}/2\mathbb{Z})^3$ denote the flat cubic three-torus of total volume $\mathcal{L}^3(\mathbb{T}^3) = 8$, equipped with the Euclidean metric inherited from $\mathbb{R}^3$ and canonical basis $\{e_1, e_2, e_3\}$. By frozen **Theorem 20A** (`S21_gate20a2c_theorem20a_certificate.json`, SHA-256 `6534451118eaaffa5b25e36e89b63006903733ba2e9d5af2593ac82ff217e6c0`) and **Stage 0 (`S1`, `S3`, `S8`)** (`S21_analytic_S1_S3_S8_and_LM2017_gap.md`, SHA-256 `15d7c59f9c84c2df27e6e110ef478f9a6440120dd9b0465ddbc82facebf3caa7`; `S21_gate20b_theorem20b_certificate.json`, SHA-256 `1c975d9262763d9d2d1de270c01fcaa8fdd95b25a7e08a82c2202a312cc02023`), there exists a certified $Pm\bar{3}n$-symmetric ($|G| = 48$) Weaire–Phelan (`A15`) equal-volume stationary 8-chamber partition
$$
\mathcal{E}^* = (C_0^*, C_1^*, \dots, C_7^*), \qquad \mathcal{L}^3(C_b^*) = 1 \quad (b = 0, \dots, 7),
$$
with reduced topological boundary (interface 2-skeleton)
$$
\Sigma^* := \partial\mathcal{E}^* = \bigcup_{b=0}^7 \partial C_b^* = \Sigma_{\mathrm{reg}}^* \sqcup \Sigma_Y^* \sqcup \Sigma_T^* \subset \mathbb{T}^3,
$$
stratified into:
1. **54 open constant-mean-curvature (CMC) faces** $\Sigma_{\mathrm{reg}}^* = \bigsqcup_{f=1}^{54} f^*$ across three $Pm\bar{3}n$ orbits ($24$ curved pentagonal faces in orbit $F_1$ separating the two $Z_{12}$ pyritohedral cells $b \in \{0,1\}$ from the six $Z_{14}$ tetrakaidecahedral cells $b \in \{2,\dots,7\}$; $24$ curved minimal pentagonal faces in orbit $F_2$ separating distinct $Z_{14}$ barrels; and $6$ flat hexagonal faces in orbit $F_3$ separating coaxial $Z_{14}$ pairs $\{2,3\}$, $\{4,5\}$, $\{6,7\}$), with certified total torus interface area $\mathcal{A}(\Sigma^*) = \mathcal{H}^2(\Sigma^*) = 4 S_{\mathrm{cell}}^*$ where
   $$
   S_{\mathrm{cell}}^* \in [5.2883379919352449,\, 5.2883399942349649], \qquad \mathcal{A}(\Sigma^*) \in [21.1533519677409796,\, 21.1533599769398593].
   $$
   Each face $f^*$ separates an ordered canonical pair of distinct cells $(c_{\mathrm{out}}(f), c_{\mathrm{in}}(f))$ ($0 \le c_{\mathrm{out}}(f) \neq c_{\mathrm{in}}(f) \le 7$), carries the smooth unit normal $\nu_f^*$ pointing from $C_{c_{\mathrm{out}}(f)}^*$ into $C_{c_{\mathrm{in}}(f)}^*$, and satisfies the exact interior CMC balance
   $$
   2H_f^* := \operatorname{div}_{f^*} \nu_f^* = p_{c_{\mathrm{out}}(f)}^* - p_{c_{\mathrm{in}}(f)}^* =: \Delta p_f^* \qquad \text{on } f^*,
   $$
   with hydrostatic cell pressures $p_0^* = p_1^* = \Delta p^*$ ($\Delta p^* \in [0.1662020056529370,\, 0.1662020061322825]$) and $p_2^* = \dots = p_7^* = 0$ (our sign convention matches frozen `S21` Section I.2: $A_{f^*} := -d\nu_f^*$ on $Tf^*$, so $\operatorname{tr} A_{f^*} = -\operatorname{div}_{f^*}\nu_f^* = -\Delta p_f^*$).
2. **92 smooth open triple-junction curves** $\Sigma_Y^* = \bigsqcup_{e=1}^{92} e^*$ across four $Pm\bar{3}n$ orbits ($12$ in $e_{12}$, $24$ in $e_{24}$, $48$ in $e_{48}$, and $8$ straight lines in $e_8$), along each of which three distinct faces $(f_1^*, f_2^*, f_3^*)$ meet at exact $120^\circ$ dihedral angles:
   $$
   \sum_{i=1}^3 \sigma_{f_i,e}\,\nu_{f_i}^*(x) = 0 \quad \text{and} \quad \sum_{i=1}^3 \eta_{f_i,e}^*(x) = 0 \qquad \forall\, x \in e^*,
   $$
   where $\eta_{f_i,e}^*$ is the outward unit conormal of $f_i^*$ along $e^*$ and $\sigma_{f_i,e} \in \{+1, -1\}$ are the cyclic normal orientation signs around $e^*$.
3. **46 tetrahedral ($K_4$) vertices** $\Sigma_T^* = \{v_1^*, \dots, v_{46}^*\}$ across three $Pm\bar{3}n$ orbits ($24$ in Wyckoff orbit `24k` with site symmetry $C_s$, $6$ in `6d` with site symmetry $D_{2d}$, and $16$ in `16i` with site symmetry $C_3$), at each of which four triple edges meet at the exact tetrahedral angle $\arccos(-1/3) \approx 109.4712206^\circ$ and six faces meet over the minimal tetrahedral cone $K_{4,v^*}^0 \subset T_{v^*}\mathbb{T}^3$.

#### Asymptotic Conical Regularity of $\Sigma^*$ Near $\Sigma_T^*$

Let
$$
\theta_0 := \arccos\!\left(-\frac{1}{3}\right) \approx 1.9106332362490186, \qquad \nu_2 := \frac{\pi}{\theta_0} \approx 1.6442677715360020, \qquad \beta := \nu_2 - 1 \approx 0.6442677715360020
$$
denote the tetrahedral sector opening angle, the leading non-affine Steklov/Laplace conical exponent of the regular $K_4$ minimal cone (frozen `S21` Remark II.1; cf. Kinderlehrer–Nirenberg–Spruck 1978 for smooth $Y$-edges away from $K_4$ vertices), and the corresponding $C^{1,\beta}$ Hölder exponent. Each closed face $\overline{f^*}$ is a $C^{1,\beta}$ graph
$$
\overline{f^*} = \big\{ y + u_f^*(y)\,\mathbf{n}_f : y \in \overline{\Omega}_f \big\}
$$
over a fixed $C^{1,\beta}$ curved polygon $\overline{\Omega}_f := \Pi_{P_f}(\overline{f^*}) \subset P_f$ in the reference face plane $P_f$ (with constant unit normal $\mathbf{n}_f$ aligned with $\nu_f^*$, so $\nu_f^* \cdot \mathbf{n}_f > 0$), where $\Pi_{P_f}$ denotes orthogonal projection onto $P_f$ and $u_f^* \in C^{1,\beta}(\overline{\Omega}_f) \cap C^\infty(\overline{\Omega}_f \setminus \Pi_{P_f}(\Sigma_T^*))$.

> **Lemma 1.1 (Pointwise Curvature and Higher-Derivative Scaling Near $\Sigma_T^*$).** *There exist finite constants $C_A, C_{A,1}, C_u, C_A' > 0$ depending only on $\Sigma^*$ such that for every face $f \in \{1,\dots,54\}$ and every $x = y + u_f^*(y)\mathbf{n}_f \in f^*$ with $d_T(x) := \operatorname{dist}_{\mathbb{T}^3}(x, \Sigma_T^*)$:*
> $$
> |A_{f^*}(x)| \le C_A\, d_T(x)^{\beta - 1}, \qquad |\nabla_{f^*} A_{f^*}(x)| \le C_{A,1}\, d_T(x)^{\beta - 2}, \qquad |D_y^2 u_f^*(y)| \le C_u\, \operatorname{dist}(y, \Pi_{P_f}(\Sigma_T^*))^{\beta - 1},
> $$
> *and for every vertex $v^* \in \Sigma_T^*$ and $x \in \overline{f^*} \cap B_{2r_0}(v^*)$ ($f \in \mathcal{F}(v^*)$), letting $\mathbf{n}_{f,v^*}^0 := \nu_f^*(v^*)$ denote the limiting flat $K_4$ sector normal at $v^*$:*
> $$
> \big|\nu_f^*(x) - \mathbf{n}_{f,v^*}^0\big| \le C_A'\,|x - v^*|^\beta.
> $$
> *Furthermore, on the certified radius $2r_0 = 0.030 < 1$, frozen Theorem 20A explicitly certifies the outward-rounded interval bound $r_{2\mathrm{D}}^{0.36}\|D^2 h_f^*\|_F \le M_{036}^* \le 0.2699705403$ (with certified exponent $\beta_0 := 1 - 0.36 = 0.64 < \beta$), which yields the explicit rigorous bound $|\nu_f^*(x) - \mathbf{n}_{f,v^*}^0| \le 0.42272524\,|x - v^*|^{0.64}$ for all $|x - v^*| \le 2r_0$ (`Gate S22-B3`).*

*Proof.* Away from $\Sigma_T^*$, each triple junction $e^* \subset \Sigma_Y^*$ is a real-analytic ($C^\infty$) free-boundary curve of three real-analytic CMC sheets meeting at $120^\circ$ (Kinderlehrer–Nirenberg–Spruck 1978), so $u_f^*, A_{f^*}, \nabla_{f^*} A_{f^*}$ are uniformly bounded on $\Sigma^* \setminus \bigcup_{v^*\in\Sigma_T^*} B_{\rho}(v^*)$ for every $\rho > 0$. Near any vertex $v^* \in \Sigma_T^*$, Theorem 20A (`S21_gate20a2c_theorem20a_certificate.json`) constructs $\Sigma^*$ in the Kondratiev-weighted $C^{2,\gamma}$ Banach space around the singular $K_4$ conical ansatz with first possible non-affine exponent $\nu_2 = 1 + \beta$, giving $u_{f,v^*}^*(z) = \sum_{k} c_k |z|^{\nu_k}\phi_k(\theta) + O(|z|^2)$ in tangent-plane coordinates $z \in T_{v^*} f^*$ ($\nu_2 < \nu_3 < \dots$), whence $|D^2 u_{f,v^*}^*(z)| \le C |z|^{\beta - 1}$ and $|A_{f^*}(x)| \le C_A |x - v^*|^{\beta - 1}$. Integrating $|\nabla_{f^*}\nu_f^*| = |A_{f^*}| \le C_A s^{\beta - 1}$ along radial rays from $v^*$ immediately gives $|\nu_f^*(x) - \mathbf{n}_{f,v^*}^0| \le (C_A / \beta)|x - v^*|^\beta =: C_A'|x - v^*|^\beta$. To obtain the **scale-uniform** third-derivative estimate $|\nabla_{f^*} A_{f^*}(x)| \le C_{A,1}|x - v^*|^{\beta - 2}$, fix $r \in (0, r_0]$ and rescale the vertex-free dyadic annulus $\{3r/8 < |x - v^*| < 5r/2\} \cap \Sigma^*$ by $z = (x - v^*)/r$ to unit scale $\{3/8 < |z| < 5/2\}$. On this vertex-free unit annulus, the six rescaled sheets $\tilde{f}_r$ satisfy the uniformly elliptic CMC system $2H_{\tilde{f}_r} = r\Delta p_f^*$ ($|r\Delta p_f^*| \le C r$) with exact $120^\circ$ triple-junction boundary conditions along four smooth vertex-free curves, and subtracting the affine tangent cone $L_{v^*}$ gives $\|\tilde{u}_{f,r} - L_{f,v^*}\|_{C^{2,\gamma}(\{3/8 < |z| < 5/2\})} \le C r^\beta$ uniformly in $r \in (0, r_0]$ (by Theorem 20A's Kondratiev-weighted $C^{2,\gamma}$ enclosure). Applying the partial Legendre/hodograph straightening of Kinderlehrer–Nirenberg–Spruck (1978) maps each triple-junction arc $e_r$ locally onto a flat half-space boundary $\{t_1 = 0\}$ carrying a uniformly elliptic second-order quasilinear transmission system whose coefficients are uniformly bounded in $C^{1,\gamma}$ (as perturbations of size $O(r^\beta)$ around the flat $120^\circ$ $Y$-cone) and satisfy the Agmon–Douglis–Nirenberg (1964) complementing (Lopatinskii–Shapiro) boundary condition with ellipticity and complementing constants uniform in $r \in (0, r_0]$. Applying the standard uniform Agmon–Douglis–Nirenberg boundary Schauder estimate (Agmon–Douglis–Nirenberg 1964, Theorem 9.3; cf. Gilbarg–Trudinger, Theorem 6.6) on $\{1/2 \le |z| \le 2\} \Subset \{3/8 < |z| < 5/2\}$ yields a scale-independent constant $C' > 0$ such that $\|D^3(\tilde{u}_{f,r} - L_{f,v^*})\|_{L^\infty(\{1/2 \le |z| \le 2\})} \le C'\big(\|\tilde{u}_{f,r} - L_{f,v^*}\|_{C^{2,\gamma}(\{3/8 < |z| < 5/2\})} + r|\Delta p_f^*|\big) \le C'' r^\beta$ (since $\beta < 1$), which scales back by $r^{-2}$ to $|D^3 u_f^*(y)| \le C'' |y - y_{v^*}|^{\beta - 2}$ and $|\nabla_{f^*} A_{f^*}(x)| \le C_{A,1} |x - v^*|^{\beta - 2}$. Finally, for $s = |x - v^*| \in (0, 2r_0] \subset (0, 1)$, monotonicity $s^\beta < s^{0.64}$ (since $\beta \approx 0.64427 > \beta_0 = 0.64$) ensures that the interval-certified $\beta_0 = 0.64$ bound from Theorem 20A is a valid upper majorant on $(0, 2r_0]$. $\blacksquare$

---

### 1.2 Summary of Certified Stage 0 (`S21`) and Stage 1 (`Gate S22-B`) Constants on True $\Sigma^*$

Every numerical constant entering the Stage 1 proof has been rigorously certified on **true $\Sigma^*$** in 169-bit outward-rounded interval arithmetic (`mpmath.iv`, `dps = 50`) in `experiments/results/S22_stage1_certificate.json` and frozen `experiments/results/S21_gate20b_theorem20b_certificate.json`:

| Symbol | Geometric / Analytic Meaning on True $\Sigma^*$ | Certified Bound (`S21` / `Gate S22-B`) | Source Gate |
| :--- | :--- | :--- | :--- |
| $\beta = \nu_2 - 1$ | Leading $K_4$ conical Hölder exponent $\pi/\arccos(-1/3) - 1$ | $\beta \in [0.6442677715360019,\, 0.6442677715360020]$ | `Gate S22-B1` |
| $\max_{f,v}\omega_{f,v}$ | Max interior planar corner angle of $\Omega_{F_1}, \Omega_{F_2}, \Omega_{F_3} \subset P_f$ | $\max_{f,v}\omega_{f,v} \le 109.601729^\circ < 120^\circ$ (`1.91291104 rad`, at `F1_c1_16i`) | `Gate S22-B1` |
| $\alpha_{\max}$ | $\min\big(\beta,\, \min_{f,v}(\pi/\omega_{f,v} - 1)\big)$ | $\alpha_{\max} \ge \alpha_{\max}^{\mathrm{cert}} := 0.64230986 > 0.50$ | `Gate S22-B1` |
| $c_{\mathrm{edge}}$ | Edge-chord transversality $\inf_{e, x\in\overline{e^*}} \tau_{e^*}(x)\cdot\mathbf{u}_e$ | $c_{\mathrm{edge}} \ge 0.93602386 > 0.80$ (attained on `e48`) | `Gate S22-B2` |
| $c_{\det}$ | Edge normal-chord determinant $\inf_{e, x\in\overline{e^*}} |\det B_e^*(x)| = \frac{\sqrt{3}}{2}c_{\mathrm{edge}}$ | $c_{\det} \ge 0.81062044 > 0.69$ | `Gate S22-B2` |
| $d_{\min}(\Sigma_T^*)$ | Minimum pairwise Euclidean distance between the 46 vertices on $\mathbb{T}^3$ | $d_{\min}(\Sigma_T^*) \ge 0.31854329$ | `Gate S22-B3` |
| $d_{\mathrm{vf,noninc}}$ / $d_{\mathrm{ve,noninc}}$ | Min distance from any vertex $v^* \in \Sigma_T^*$ to any non-incident closed face $\overline{f^*}$ on $\mathbb{T}^3$, and min planar distance to any non-incident edge of $\partial\Omega_f$ | $d_{\mathrm{vf,noninc}} \ge 0.27882584 > 4r_0$, $d_{\mathrm{ve,noninc}} \ge 0.31854160 > 4r_0$ | `Gate S22-B3` |
| $\max_b \operatorname{diam}(\widetilde{C}_b^*)$ | 169-bit interval enclosure of lifted fundamental chamber diameter ($Z_{12}$ and $Z_{14}$) | $\max_b \operatorname{diam}(\widetilde{C}_b^*) \le 1.533038 < 1.80 < 2.0$ | `Gate S22-B3` |
| $r_0$ | Vertex cutoff radius ($4r_0 = 0.060 < \min(d_{\min}, d_{\mathrm{vf,noninc}}, d_{\mathrm{ve,noninc}})$, $2r_0 = 0.030 < R_{\mathrm{jet}} = 0.155$) | $r_0 = 0.015$ | `Gate S22-B3` |
| $\lambda_{G,\min}$ | $\inf_{v^*\in\Sigma_T^*,\, r\in(0, r_0]} \lambda_{\min}(G_{v^*}(r))$ (flat limit $2\theta_0 \ge 3.821266$) | $\lambda_{G,\min} \ge 1.854746$ (all $\eta\ge 0$), $\ge 2.146864$ (concrete $\eta$) $> 1.0$ | `Gate S22-B3` |
| $\max_f \|\nabla u_f^*\|_{L^\infty}$ | Max graph slope of all 54 faces over their fixed planes $P_f$ | $\max_f \|\nabla u_f^*\|_{L^\infty(\overline{\Omega}_f)} \le 0.17159106 < 0.20$ | `Gate S22-B4` |
| $M_{T_{1u}}$ | $T_{1u}$ translation mass matrix $\int_{\Sigma^*} (\nu^*\otimes\nu^*)\,d\mathcal{H}^2 = \frac{\mathcal{A}(\Sigma^*)}{3} I_3$ | $M_{T_{1u}} = m_{T_{1u}} I_3$ with $m_{T_{1u}} \ge 7.05111732 \ge 7.05$ | `Gate S22-B4` |
| $\lambda_2(L_{\mathrm{adj}})$ | Fiedler algebraic connectivity of the 8-cell, 54-face adjacency graph on $\mathbb{T}^3$ | $\lambda_2(L_{\mathrm{adj}}) = 12 > 0$ (exact rational spectrum $\{0, 12, 16^{(6)}\}$, exact integer rank $7$ & BFS connected) | `Gate S22-B4` |
| $\{\zeta_1,\dots,\zeta_7\}$ | Smooth face-interior volume-flux basis in $C_c^\infty(\Sigma_{\mathrm{reg}}^*) \cap T_{1u}(\Sigma^*)^{\perp_{L^2}}$ | $\max_j \|\zeta_j\|_{H^1(\Sigma^*)} \le 1.340568$, $\kappa_{7\times 7} \le 3.2240$, $\|\mathcal{R}_{\mathrm{vol}}\|_{H^1} \le 198.8686$ | `Gate S22-B4` |
| $c_0$ | Stage 0 `S8` $H^1(\Sigma^*)$ coercivity constant of $Q_{\Sigma^*}$ on $\mathcal{V}_0(\Sigma^*) \cap T_{1u}(\Sigma^*)^{\perp_{L^2}}$ | $c_0 \ge 0.0286579887 > 0$ (strictly rounded down from `0.028657988734...`) | Frozen `S21` (`Gate 20B`) |
| $M_Q$ | Stage 0 `S8` Hilbert continuity constant $|Q_{\Sigma^*}(u,v)| \le M_Q\|u\|_{H^1}\|v\|_{H^1}$ | $M_Q \le 36.07525817$ | Frozen `S21` (`Gate 20B`) |

---

## 2. Stratified Piecewise-$C^{1,\alpha}$ Competitor Neighborhood $\mathcal{C}_{\delta,\alpha}(\Sigma^*)$

To make face proximity completely coordinate-intrinsic near moving vertices (where $D^2 u_f^*$ has the upper bound $O(|y - y_{v^*}|^{\beta - 1})$ at $y_{v^*} := \Pi_{P_f}(v^*)$ while a competitor's corner sits at $y_v := \Pi_{P_f}(v)$), we fix once and for all the **vertex-shifted reference graph family** $\{u_{f,\mathbf{v}}^*\}$. Specifically, for each face $f \in \{1,\dots,54\}$:
- By `Gate S22-B3`, the planar disks $B_{4r_0}(y_{v^*}) \subset P_f$ ($v^* \in \mathcal{V}(f) := \overline{f^*} \cap \Sigma_T^*$) are pairwise disjoint ($8r_0 = 0.120 < 0.318543\cdot(1 + 0.1716^2)^{-1/2}$) and each intersects $\overline{\Omega}_f$ in a single corner sector bounded exclusively by the two boundary arcs incident to $y_{v^*}$ (since `Gate S22-B3` certifies $\min_{f, v^*\in\mathcal{V}(f), e\not\ni v^*} \operatorname{dist}_{P_f}(y_{v^*}, \Gamma_{f,e}) \ge 0.318541 > 4r_0 = 0.060$). Fix a smooth planar partition of unity $\{\chi_{f,v^*}\}_{v^*\in\mathcal{V}(f)} \cup \{\chi_{f,0}\}$ on $P_f$ such that $\chi_{f,v^*} \equiv 1$ on $B_{5r_0/2}(y_{v^*})$ and $\operatorname{supp}\chi_{f,v^*} \subset B_{3r_0}(y_{v^*})$.
- Let $\widehat{u}_{f,v^*}^* \in C^{1,\beta}(P_f) \cap C^3(P_f \setminus \{y_{v^*}\})$ be a fixed **conically scaled $C^3$-weighted extension** of $u_f^*|_{\overline{\Omega}_f \cap B_{4r_0}(y_{v^*})}$ constructed explicitly by subtracting the tangent affine plane $L_{f,v^*}(z) := u_f^*(y_{v^*}) + \nabla u_f^*(y_{v^*})\cdot(z - y_{v^*})$, rescaling $u_f^* - L_{f,v^*}$ on each dyadic annulus $A_k = \overline{\Omega}_f \cap \{2^{-k-1}(4r_0) \le |z - y_{v^*}| \le 2^{-k}(4r_0)\}$ to unit scale (where the $C^3$ norm is $O(2^{-k(1+\beta)})$ by Lemma 1.1 and the two smooth boundary arcs $\Gamma_\pm$ are uniformly $C^3$ with uniformly bounded separation), applying Hestenes–Seeley 3-term linear $C^3$ reflection across each smooth boundary arc, and gluing the resulting dyadic extensions with a homogeneous radial partition of unity $\sum_k \phi_k(2^k|z - y_{v^*}|) = 1$. By construction, $\widehat{u}_{f,v^*}^* \equiv u_f^*$ on $\overline{\Omega}_f \cap B_{4r_0}(y_{v^*})$, $\widehat{u}_{f,v^*}^* \in C^{1,\beta}(P_f)$, and for all $z \neq y_{v^*}$ and $m \in \{0, 1, 2, 3\}$:
  $$
  \big|D^m\big(\widehat{u}_{f,v^*}^* - L_{f,v^*}\big)(z)\big| \le C_{u,m}\,|z - y_{v^*}|^{1 + \beta - m} \qquad (m = 0, 1, 2, 3),
  $$
  in particular $|D^2\widehat{u}_{f,v^*}^*(z)| \le C_u |z - y_{v^*}|^{\beta - 1}$ and $|D^3\widehat{u}_{f,v^*}^*(z)| \le C_{u,1} |z - y_{v^*}|^{\beta - 2}$ for all $z \neq y_{v^*}$. Let $U_{f,\mathrm{reg}}^* \in C^3(P_f)$ be a fixed $C^3$ extension of the smooth vertex-excised function $u_f^*|_{\overline{\Omega}_f \setminus \bigcup_{v^*\in\mathcal{V}(f)} B_{r_0}(y_{v^*})}$.
- Given any shifted vertex tuple $\mathbf{v} = (v)_{v^*\in\Sigma_T^*} \subset \mathbb{T}^3$ with $\max_{v^*} |v - v^*| \le r_0/4$, define on $P_f$:
  $$
  u_{f,\mathbf{v}}^*(z) := \chi_{f,0}(z)\,U_{f,\mathrm{reg}}^*(z) + \sum_{v^*\in\mathcal{V}(f)} \chi_{f,v^*}(z)\,\widehat{u}_{f,v^*}^*\!\big(z - (y_v - y_{v^*})\big), \qquad y_v := \Pi_{P_f}(v).
  $$
  Note that when $\mathbf{v} = \mathbf{v}^*$, $u_{f,\mathbf{v}^*}^*|_{\overline{\Omega}_f} \equiv u_f^*$; and under any rigid translation $\Sigma = \Sigma^* + a$ ($|a| \le r_0/4$), $u_f(z) - u_{f,\mathbf{v}^* + a}^*(z) = a\cdot\mathbf{n}_f$ is constant on every corner ball $B_{r_0}(y_{v^*}) + a_{P_f}$ and $C^3$-smooth of size $O(|a|)$ outside, so $\|u_f - u_{f,\mathbf{v}^*+a}^*\|_{C^{1,\alpha}(\overline{\Omega}_f + a_{P_f})} \le C_{\mathrm{tr},0}|a|$ with zero $C^{1,\alpha}$ blowup at the $K_4$ corners.

### Definition 2.1 (Admissible Stratified Piecewise-$C^{1,\alpha}$ Competitor Class $\mathcal{C}_{\delta,\alpha}(\Sigma^*)$)

Fix any Hölder exponent
$$
\alpha \in (0, \alpha_{\max}), \qquad \alpha_{\max} := \min\!\left(\beta,\; \min_{f\in\{1,\dots,54\},\, v^*\in\mathcal{V}(f)} \left(\frac{\pi}{\omega_{f,v^*}} - 1\right)\right) \ge \alpha_{\max}^{\mathrm{cert}} = 0.64230986,
$$
and let $\delta > 0$. An 8-chamber partition $\mathcal{E} = (C_0, \dots, C_7)$ of $\mathbb{T}^3$ with reduced interface $\Sigma = \partial\mathcal{E} \subset \mathbb{T}^3$ belongs to $\mathcal{C}_{\delta,\alpha}(\Sigma^*)$ if:
1. **Combinatorial Isomorphism (Fixed Foam Topology on $\mathbb{T}^3$):** $\Sigma = \Sigma_{\mathrm{reg}} \sqcup \Sigma_Y \sqcup \Sigma_T$ has the exact cell-face-edge-vertex incidence graph of $\Sigma^*$ ($54$ open faces $f$ separating $C_{c_{\mathrm{out}}(f)}$ and $C_{c_{\mathrm{in}}(f)}$, $92$ open triple-junction curves $e$, and $46$ four-valent vertices $v$).
2. **Exact Equal-Volume & Periodicity Preservation:** Every chamber preserves unit volume in the fixed periodic torus $\mathbb{T}^3 = (\mathbb{R}/2\mathbb{Z})^3$:
   $$
   \mathcal{L}^3(C_b) = 1 \qquad \forall\, b \in \{0, 1, \dots, 7\}.
   $$
3. **Stratified Piecewise-$C^{1,\alpha}$ Regularity (No Symmetry, No Plateau Angle Assumption on $\Sigma$):** Each closed face $\overline{f}$ projects bijectively under $\Pi_{P_f}$ onto $\overline{\Omega_f(\Sigma)} := \Pi_{P_f}(\overline{f}) \subset P_f$ as the graph $\overline{f} = \{z + u_f(z)\mathbf{n}_f : z \in \overline{\Omega_f(\Sigma)}\}$ of $u_f \in C^{1,\alpha}(\overline{\Omega_f(\Sigma)})$, and each closed triple curve $\overline{e}$ admits a $C^{1,\alpha}$ parameterization $\gamma_e : [0, L_e^*] \to \mathbb{T}^3$ connecting its corresponding vertices $v_-(e), v_+(e) \in \Sigma_T$ (where $\gamma_e^* : [0, L_e^*] \to \overline{e^*}$ is unit-speed arclength parameterization of $\overline{e^*}$, so $\gamma_e$ is within $O(\delta)$ of $\gamma_e^*$ in $C^{1,\alpha}([0, L_e^*])$).
4. **Quantitative Stratified $C^{1,\alpha}$-Proximity:** With $\mathbf{v} = (v)_{v^*\in\Sigma_T^*}$ denoting the vertices of $\Sigma$,
   $$
   \max_{v^*\in\Sigma_T^*} |v - v^*| \le \delta, \qquad \max_{e\in\{1,\dots,92\}} \|\gamma_e - \gamma_e^*\|_{C^{1,\alpha}([0, L_e^*])} \le \delta, \qquad \max_{f\in\{1,\dots,54\}} \|u_f - u_{f,\mathbf{v}}^*\|_{C^{1,\alpha}(\overline{\Omega_f(\Sigma)})} \le \delta.
   $$
   (Here $\|w\|_{C^{1,\alpha}(D)} := \|w\|_{C^0(D)} + \|\nabla w\|_{C^0(D)} + [\nabla w]_{C^{0,\alpha}(D)}$ with $[\nabla w]_{C^{0,\alpha}(D)} := \sup_{z_1\neq z_2 \in D} \frac{|\nabla w(z_1) - \nabla w(z_2)|}{|z_1 - z_2|^\alpha}$; for maps $F : \overline{f^*} \to \mathbb{R}^3$ on a reference face, $\|F\|_{C^{1,\alpha}(\overline{f^*})} := \|F \circ x_f^*\|_{C^{1,\alpha}(\overline{\Omega}_f)}$ via the certified $C^{1,\beta}$ graph chart $x_f^*(y) = y + u_f^*(y)\mathbf{n}_f$. Different choices of the auxiliary smooth cutoffs $\chi_{f,v^*}$, Hestenes–Seeley extensions $\widehat{u}_{f,v^*}^*$, and interior extensions $U_{f,\mathrm{reg}}^*$ produce equivalent nested neighborhoods $\mathcal{C}_{c\delta,\alpha}(\Sigma^*) \subset \mathcal{C}_{\delta,\alpha}'(\Sigma^*) \subset \mathcal{C}_{C\delta,\alpha}(\Sigma^*)$ for small $\delta$.)

#### Lemma 2.2 (Embedding of the Sealed `Spec S22` Stratified Homeomorphism Class $\mathcal{C}_{\delta,\alpha}^{\mathrm{homeo}}(\Sigma^*)$ into $\mathcal{C}_{C\delta,\alpha}(\Sigma^*)$)

> **Lemma 2.2 (Spec-to-Graph Equivalence Bridge).** *Let $\mathcal{E} = (C_0,\dots,C_7)$ satisfy Definition 2.1 of sealed `docs/specs/S22_stage1_nonlinear_local_minimality.md` ($\mathcal{L}^3(C_b) = 1$, and there exists an orientation-preserving periodic homeomorphism $\widetilde{\Phi} : \mathbb{T}^3 \to \mathbb{T}^3$ mapping $C_b^* \to C_b$, $\overline{f^*} \to \overline{f}$, $\overline{e^*} \to \overline{e}$, $v^* \to v$ with $\inf_{a\in\mathbb{T}^3}\max_{f=1,\dots,54}\|\widetilde{\Phi}|_{\overline{f^*}} - \mathrm{Id} - a\|_{C^{1,\alpha}(\overline{f^*})} \le \delta$). There exist $\delta_{\mathrm{homeo}} > 0$ and $C_{\mathrm{homeo}} \ge 1$ depending only on $(\Sigma^*, \alpha)$ such that whenever $0 < \delta \le \delta_{\mathrm{homeo}}$, selecting a translation $a_0 \in \mathbb{T}^3$ achieving $\max_f \|\widetilde{\Phi}|_{\overline{f^*}} - \mathrm{Id} - a_0\|_{C^{1,\alpha}(\overline{f^*})} \le 2\delta$ yields $\mathcal{E} - a_0 \in \mathcal{C}_{C_{\mathrm{homeo}}\delta,\alpha}(\Sigma^*)$ in the sense of Definition 2.1 above.*

*Proof.* Replace $\mathcal{E}$ by $\mathcal{E} - a_0$ and $\widetilde{\Phi}$ by $\widetilde{\Phi}_0 := \widetilde{\Phi} - a_0$, so $\max_{f=1,\dots,54}\|\widetilde{\Phi}_0|_{\overline{f^*}} - \mathrm{Id}\|_{C^{1,\alpha}(\overline{f^*})} \le 2\delta$ (measured in the chart $x_f^*$, equivalently $\max_f \|\widetilde{\Phi}_0\circ x_f^* - x_f^*\|_{C^{1,\alpha}(\overline{\Omega}_f)} \le C_0\delta$ with $C_0 \ge 2$ depending only on $\|x_f^*\|_{C^{1,\beta}}$). (1) Combinatorial isomorphism and exact unit cell volumes follow immediately because $\widetilde{\Phi}_0$ is a stratum-preserving periodic homeomorphism of $\mathbb{T}^3$ and translation preserves Lebesgue measure. (2) For every vertex $v^* \in \Sigma_T^*$, $|v - v^*| = |\widetilde{\Phi}_0(v^*) - v^*| \le C_0\delta$. (3) For every triple edge $e^*$ with unit-speed arclength curve $\gamma_e^* \in C^{1,\beta}([0, L_e^*])$ ($\beta > \alpha$), the pushed-forward curve $\gamma_e(t) := \widetilde{\Phi}_0(\gamma_e^*(t))$ satisfies $\|\gamma_e - \gamma_e^*\|_{C^{1,\alpha}([0, L_e^*])} \le C_1\delta$ by composing $\widetilde{\Phi}_0|_{\overline{f^*}} - \mathrm{Id}$ with $\gamma_e^*$ on any face $f^* \supset e^*$. (4) On each face $f^*$, write $\widetilde{\Phi}_0(x_f^*(y)) = \widetilde{\Theta}_f(y) + \widetilde{U}_f(y)\mathbf{n}_f$ where $\widetilde{\Theta}_f(y) := \Pi_{P_f}(\widetilde{\Phi}_0(x_f^*(y)))$ and $\widetilde{U}_f(y) := \widetilde{\Phi}_0(x_f^*(y))\cdot\mathbf{n}_f$ for $y \in \overline{\Omega}_f$. Since $\|\widetilde{\Theta}_f - \mathrm{Id}_{\overline{\Omega}_f}\|_{C^{1,\alpha}(\overline{\Omega}_f)} \le C_0\delta \le \frac{1}{4}$ (for $C_0\delta_{\mathrm{homeo}} \le \frac{1}{4}$), the mean value theorem gives $|\widetilde{\Theta}_f(y_1) - \widetilde{\Theta}_f(y_2)| \ge (1 - C_0 C_{\Omega}\delta)|y_1 - y_2| \ge \frac{3}{4}|y_1 - y_2|$ on $\overline{\Omega}_f$ (using quasi-convexity of $\overline{\Omega}_f$ with Lipschitz constant $C_{\Omega}$ and $C_0 C_{\Omega}\delta \le \frac{1}{4}$), so $\widetilde{\Theta}_f : \overline{\Omega}_f \to \overline{\Omega_f(\Sigma - a_0)} := \widetilde{\Theta}_f(\overline{\Omega}_f)$ is a global orientation-preserving $C^{1,\alpha}$ diffeomorphism with $\|\widetilde{\Theta}_f^{-1}\|_{C^{1,\alpha}} \le C_2$. Hence $\overline{f} - a_0$ is the graph of $u_f(z) := \widetilde{U}_f(\widetilde{\Theta}_f^{-1}(z)) \in C^{1,\alpha}(\overline{\Omega_f(\Sigma - a_0)})$. Writing $z = \widetilde{\Theta}_f(y)$ gives
$$
(u_f - u_{f,\mathbf{v}}^*)(\widetilde{\Theta}_f(y)) = \big(\widetilde{U}_f(y) - u_f^*(y)\big) - \big(u_{f,\mathbf{v}}^*(\widetilde{\Theta}_f(y)) - u_f^*(y)\big).
$$
The first term equals $(\widetilde{\Phi}_0(x_f^*(y)) - x_f^*(y))\cdot\mathbf{n}_f$ and has $C^{1,\alpha}(\overline{\Omega}_f)$ norm $\le C_0\delta$; the second term satisfies $\|u_{f,\mathbf{v}}^*\circ\widetilde{\Theta}_f - u_f^*\|_{C^{1,\alpha}(\overline{\Omega}_f)} \le C_3\delta$ by the exact shifted-vertex integral identity proved in Lemma C3, Layer (iii) below (since $\widetilde{\Theta}_f(y_{v^*}) = y_v$ and $\|\widetilde{\Theta}_f - \mathrm{Id}\|_{C^{1,\alpha}} \le C_0\delta$). Composing with $\widetilde{\Theta}_f^{-1}$ yields $\|u_f - u_{f,\mathbf{v}}^*\|_{C^{1,\alpha}(\overline{\Omega_f(\Sigma - a_0)})} \le C_4\delta$, establishing $\mathcal{E} - a_0 \in \mathcal{C}_{C_{\mathrm{homeo}}\delta,\alpha}(\Sigma^*)$. $\blacksquare$

*(By translation invariance of $\mathcal{A}(\Sigma)$ and $\inf_{a\in\mathbb{T}^3}\mathrm{d}(\mathcal{E}, \mathcal{E}^* + a)$, Theorem S22.1 and Corollary S22.2 proved below for $\mathcal{C}_{\delta_0,\alpha}(\Sigma^*)$ therefore apply verbatim to every competitor in the sealed `Spec S22` homeomorphism class $\mathcal{C}_{\delta,\alpha}^{\mathrm{homeo}}(\Sigma^*)$ for $0 < \delta \le \min(\delta_{\mathrm{homeo}}, \delta_0 / C_{\mathrm{homeo}})$.)*

#### Explicit Scope & Competitor-Class Transparency Disclosures

1. **Zero Symmetry Assumption:** No subgroup of $Pm\bar{3}n$ or $D_{4h}$ is imposed on $\mathcal{E} \in \mathcal{C}_{\delta,\alpha}(\Sigma^*)$; all 46 vertices, 92 triple curves, and 54 faces may deform completely independently.
2. **Zero Hidden Vertex Tangential-Sum Lock & Full `16i` $r^{\nu_2}$ Admissibility:** Unlike global ambient-$C^2$ diffeomorphism models $(\mathrm{Id} + \psi)(\Sigma^*)$ ($\psi \in C^2(\mathbb{T}^3; \mathbb{R}^3)$), which force the tetrahedral linear identity $\sum_{m=1}^4 \partial_{\mathbf{t}_m}\psi(v^*) = D\psi(v^*)\big(\sum_{m=1}^4 \mathbf{t}_m\big) = 0$ at every $K_4$ vertex and exclude $r^{\nu_2}$ modes ($\nu_2 \approx 1.64427 < 2$), $\mathcal{C}_{\delta,\alpha}(\Sigma^*)$ imposes **no** linear compatibility relation across the four meeting edge tangents at any vertex, and includes **every** $C_3$-breaking $r^{\nu_2}$ Plateau perturbation at the 16 Wyckoff-`16i` vertices (verified numerically in `Gate S22-A5`: the 2D $E$-irrep nullspace of the $12\times 12$ $K_4$ harmonic boundary matrix $M(\nu_2)$ contains modes with $|D^2(r^{\nu_2}\phi_E)| \propto r^{\nu_2 - 2}$ on sectors of nonzero amplitude, so these modes fail to be $C^2$ while belonging to $C^{1,\beta} \subset C^{1,\alpha}$ for every $\alpha \in (0, \alpha_{\max})$, since $\alpha_{\max} \le \beta$).
3. **Stage 1 vs. Stage 2–3 Scope:** $\mathcal{C}_{\delta,\alpha}(\Sigma^*)$ fixes the `A15` combinatorial foam topology (`54` faces, `92` edges, `46` $K_4$ vertices) and the cubic lattice period $(\mathbb{R}/2\mathbb{Z})^3$. Topology-changing finite-perimeter competitors ($L^1(\mathbb{T}^3)$ Caccioppoli clusters, $C^{1,\nu_2-1}$ periodic improved convergence `G5`, and quantitative $L^1$ selection principles `G1–G7`) belong to **Stage 2–3** and remain strictly held pending separate approval.

---

## 3. Lemma C1: Curved-Normal Annular $K_4$ Vertex Operator $\mathbf{V}_{v^*}$

Fix a radial bump function $\eta \in C_c^\infty((1/2, 1))$ satisfying $\eta(t) \ge 0$ and $\int_{1/2}^1 \eta(t)\,t\,dt = 1$, and define the **second-moment-cancelled kernel**
$$
\tilde{\eta}(t) := 2\eta(t) - \frac{1}{4}\eta\!\left(\frac{t}{2}\right) \in C_c^\infty((1/2, 2)).
$$
Using the exact change of variables $u = t/2$ ($t\,dt = 4u\,du$, $t^2\,dt = 8u^2\,du$), $\tilde{\eta}$ satisfies the exact moment identities
$$
\int_{1/2}^2 \tilde{\eta}(t)\,t\,dt = 2(1) - \frac{1}{4}(4\cdot 1) = 1, \qquad \int_{1/2}^2 \tilde{\eta}(t)\,t^2\,dt = 2\int_{1/2}^1 \eta(t)\,t^2\,dt - \frac{1}{4}\cdot 8\int_{1/2}^1 \eta(u)\,u^2\,du = 0,
$$
and for every $p \ge 1$, $\int_{1/2}^2 |\tilde{\eta}(t)|\,t^p\,dt \le (2 + 2^{p-1})\int_{1/2}^1 \eta(t)\,t^p\,dt \le 2 + 2^{p-1}$. Also fix a radial cutoff $\chi_0 \in C_c^\infty([0, 1))$ with $0 \le \chi_0 \le 1$, $\chi_0 \equiv 1$ on $[0, 1/2]$, and $\chi_0' = \chi_0'' = 0$ at $0$.

For each of the 46 vertices $v^* \in \Sigma_T^*$, let $\mathcal{F}(v^*)$ denote the 6 incident faces of $\Sigma^*$ at $v^*$, let $s(x) := |x - v^*|$ denote the **exact 3D Euclidean sphere radius** (computed in the lifted ball $B_{2r_0}(v^*)$, where $4r_0 = 0.060 < 0.318543 \le d_{\min}(\Sigma_T^*)$ by `Gate S22-B3`), and for $r \in (0, r_0]$ define on the curved $K_4$ annulus $A_r(v^*) := \Sigma^* \cap \{r/2 < |x - v^*| < 2r\}$:
$$
G_{v^*}(r) := r^{-2}\sum_{f\in\mathcal{F}(v^*)}\int_{f^*} \tilde{\eta}\!\left(\frac{|x - v^*|}{r}\right)\nu_f^*(x)\otimes\nu_f^*(x)\,d\mathcal{H}^2(x) \in \mathbb{R}_{\mathrm{sym}}^{3\times 3},
$$
$$
\mathbf{R}_{v^*}[\varphi](r) := r^{-2}\sum_{f\in\mathcal{F}(v^*)}\int_{f^*} \tilde{\eta}\!\left(\frac{|x - v^*|}{r}\right)\varphi_f(x)\,\nu_f^*(x)\,d\mathcal{H}^2(x) \in \mathbb{R}^3.
$$
By `Gate S22-B3`, $G_{v^*}(r)$ is symmetric and uniformly positive-definite for all $v^* \in \Sigma_T^*$ and all $r \in (0, r_0]$ (note that $\operatorname{supp}\tilde{\eta}(\cdot/r) \subset (r/2, 2r) \subset (0, 2r_0]$; by `Gate S22-B3`'s 169-bit interval separation bounds $d_{\mathrm{vf,noninc}} := \min_{v^*\in\Sigma_T^*,\, f^*\notin\mathcal{F}(v^*)}\operatorname{dist}_{\mathbb{T}^3}(v^*, \overline{f^*}) \ge 0.278825 > 4r_0 = 0.060$ and $d_{\mathrm{ve,noninc}} := \min_{f, v^*\in\mathcal{V}(f), e\not\ni v^*}\operatorname{dist}_{P_f}(y_{v^*}, \Gamma_{f,e}) \ge 0.318541 > 4r_0$, together with $2r_0 = 0.030 < R_{\mathrm{jet}} = 0.155$, $\Sigma^* \cap B_{2r_0}(v^*)$ consists exclusively of the 6 incident single-corner sectors $\mathcal{F}(v^*)$ and `Gate S22-B3` integrates over all 6 incident sectors up to $s_{\max} = 2r_0$), with
$$
\lambda_{\min}\big(G_{v^*}(r)\big) \ge \lambda_{G,\min} = 1.854746 > 1.0 \quad (\text{and } \ge 2.146864 \text{ for the concrete bump } \eta), \qquad \lim_{r\to 0^+} G_{v^*}(r) = G_0 := 2\theta_0 I_3 \approx 3.821266\,I_3.
$$
We therefore define the **curved-normal annular vertex operator** and its **localized 3D vector extension** (supported strictly in $\overline{B_{r_0}(v^*)}$):
$$
\mathbf{V}_{v^*}[\varphi](r) := G_{v^*}(r)^{-1}\,\mathbf{R}_{v^*}[\varphi](r) \quad (0 < r \le r_0), \qquad \mathbf{W}_{v^*}[\varphi](x) := \chi_0\!\left(\frac{|x - v^*|}{r_0}\right)\mathbf{V}_{v^*}[\varphi](|x - v^*|),
$$
with $\mathbf{W}_{v^*}[\varphi](x) := 0$ for $|x - v^*| \ge r_0$.

### Statement of Lemma C1

> **Lemma C1 (Properties of the Curved-Normal Annular $K_4$ Vertex Operator).** *For every vertex $v^* \in \Sigma_T^*$ and every $\alpha \in (0, \alpha_{\max})$:*
> 1. **Exact Constant-Translation Reproduction on Curved $\Sigma^*$:** *For every $h \in \mathbb{R}^3$ and every $r \in (0, r_0]$, $\mathbf{V}_{v^*}[h\cdot\nu^*](r) \equiv h$ and $\frac{d^k}{dr^k}\mathbf{V}_{v^*}[h\cdot\nu^*](r) \equiv 0$ ($k \ge 1$) identically (with zero $O(r^\beta)$ curvature leakage).*
> 2. **Exact Degree-1 Piecewise-Linear $K_4$ Annihilation (Without $\sum_{m=1}^4 w_m = 0$):** *On the flat $K_4$ tangent cone $K_{4,v^*}^0 = \bigcup_{f=1}^6 K_{f,v^*}^0$ with sector normals $\mathbf{n}_{f,v^*}^0$, let $\Psi_{\mathrm{PL}} : K_{4,v^*}^0 \to \mathbb{R}^3$ be **any** continuous homogeneous degree-1 piecewise-linear map determined by four arbitrary ray velocities $w_1, w_2, w_3, w_4 \in \mathbb{R}^3$ along the four tetrahedral rays $\mathbf{t}_1, \mathbf{t}_2, \mathbf{t}_3, \mathbf{t}_4$ (with **no** restriction on $\sum_{m=1}^4 w_m$). Then the flat-cone annular moment vanishes identically for all $r > 0$:*
>    $$
>    \mathbf{R}_{v^*}^{(0)}[\Psi_{\mathrm{PL}}\cdot\mathbf{n}^0](r) := r^{-2}\sum_{f=1}^6 \int_{K_{f,v^*}^0} \tilde{\eta}\!\left(\frac{|z|}{r}\right)\big(\Psi_{\mathrm{PL}}(z)\cdot\mathbf{n}_{f,v^*}^0\big)\,\mathbf{n}_{f,v^*}^0\,d\mathcal{H}^2(z) \equiv 0.
>    $$
>    *Consequently, on curved $\Sigma^*$, any such $\Psi_{\mathrm{PL}}$ (extended continuously across the curved faces near $v^*$) satisfies $|\mathbf{V}_{v^*}[\Psi_{\mathrm{PL}}\cdot\nu^*](r)| \le C\big(\max_m |w_m|\big) r^{1+\beta}$.*
> 3. **$C^{1,\alpha}$ Regularity and Vanishing Vertex Gradient:** *For any continuous piecewise-$C^{1,\alpha}$ displacement $\Psi \in C^0(\Sigma^*; \mathbb{R}^3) \cap \bigoplus_{f=1}^{54} C^{1,\alpha}(\overline{f^*}; \mathbb{R}^3)$ with $\varphi_\Psi := (\Psi\cdot\nu_f^*)_{f=1}^{54}$, we have $(\Psi - \Psi(v^*))\cdot\nu_f^* \in C^{1,\alpha}(\overline{f^*} \cap B_{2r_0}(v^*))$ for every $f \in \mathcal{F}(v^*)$, and $\mathbf{V}_{v^*}[\varphi_\Psi]$ extends continuously to $r = 0$ with $\mathbf{V}_{v^*}[\varphi_\Psi](0) = \Psi(v^*)$ and*
>    $$
>    \big|\mathbf{V}_{v^*}[\varphi_\Psi](r) - \Psi(v^*)\big| \le C_1 M_\Psi\, r^{1+\alpha}, \qquad \big|\mathbf{V}_{v^*}'[\varphi_\Psi](r)\big| \le C_1 M_\Psi\, r^\alpha, \qquad \big|\mathbf{V}_{v^*}''[\varphi_\Psi](r)\big| \le C_1 M_\Psi\, r^{\alpha - 1} \qquad \forall\, r \in (0, r_0],
>    $$
>    *where $M_\Psi := \max_{f\in\mathcal{F}(v^*)} \|\Psi - \Psi(v^*)\|_{C^{1,\alpha}(\overline{f^*}\cap B_{2r_0}(v^*))}$ (matching the full annular support $\operatorname{supp}\tilde{\eta}(|\cdot - v^*|/r) \subset (r/2, 2r) \subset (0, 2r_0]$ for all $r \in (0, r_0]$). Hence $\mathbf{W}_{v^*}[\varphi_\Psi] \in C^{1,\alpha}(\mathbb{T}^3; \mathbb{R}^3)$ satisfies $\mathbf{W}_{v^*}[\varphi_\Psi](v^*) = \Psi(v^*)$, $\nabla\mathbf{W}_{v^*}[\varphi_\Psi](v^*) = 0$, and $\|\mathbf{W}_{v^*}[\varphi_\Psi]\|_{C^{1,\alpha}(\mathbb{T}^3)} \le C_W'\big(|\Psi(v^*)| + M_\Psi\big)$.*
> 4. **Exact $G_{v^*}'(r)$ Annihilation in $\mathbf{V}_{v^*}'(r)$:** *For every $\varphi \in \bigoplus_{f\in\mathcal{F}(v^*)} L^2(f^*)$ and every $r \in (0, r_0]$,*
>    $$
>    \mathbf{V}_{v^*}'[\varphi](r) = G_{v^*}(r)^{-1}\,\mathbf{R}_{v^*}'\Big[\varphi - \mathbf{V}_{v^*}[\varphi](r)\cdot\nu^*\Big](r),
>    $$
>    *where $\mathbf{R}_{v^*}'[\psi](r) := -r^{-3}\sum_{f\in\mathcal{F}(v^*)}\int_{f^*} \vartheta_1\!\left(\frac{|x - v^*|}{r}\right)\psi_f(x)\,\nu_f^*(x)\,d\mathcal{H}^2(x)$ with $\vartheta_1(t) := 2\tilde{\eta}(t) + t\tilde{\eta}'(t) \in C_c^\infty((1/2, 2))$.*
> 5. **Coupled $K_4$-Annular Poincaré Inequality & Scale-Uniform $H^1$-Slave Bound:** *There exists a constant $C_W > 0$ depending only on $(\Sigma^*, r_0, \eta)$ such that for every coupled normal field $\varphi \in \mathcal{H}^1_{\mathrm{coup}}(\Sigma^*)$:*
>    $$
>    \sum_{v^*\in\Sigma_T^*} \left(\|\mathbf{W}_{v^*}[\varphi]\|_{H^1(\Sigma^*)}^2 + \int_0^{r_0} \Big(|\mathbf{V}_{v^*}[\varphi](r)|^2 + |\mathbf{V}_{v^*}'[\varphi](r)|^2\Big)\,r\,dr\right) \le C_W^2\,\|\varphi\|_{H^1(\Sigma^*)}^2.
>    $$

### Proof of Lemma C1

**(1) Exact constant-translation reproduction.** For any $h \in \mathbb{R}^3$ and $x \in f^*$, $(h\cdot\nu_f^*(x))\nu_f^*(x) = (\nu_f^*(x)\otimes\nu_f^*(x))h$. Pulling the constant vector $h$ outside the sum and integral gives
$$
\mathbf{R}_{v^*}[h\cdot\nu^*](r) = \left(r^{-2}\sum_{f\in\mathcal{F}(v^*)}\int_{f^*}\tilde{\eta}\!\left(\frac{|x - v^*|}{r}\right)\nu_f^*(x)\otimes\nu_f^*(x)\,d\mathcal{H}^2(x)\right) h = G_{v^*}(r) h,
$$
whence $\mathbf{V}_{v^*}[h\cdot\nu^*](r) = G_{v^*}(r)^{-1} G_{v^*}(r) h \equiv h$ for all $r \in (0, r_0]$, and all $r$-derivatives vanish identically. (Note that dividing instead by the flat limit $G_0 = 2\theta_0 I_3$ leaves an $O(r^\beta)$ error whose $r$-derivative blows up as $r^{\beta - 1} \notin C^{0,\alpha}$; `Gate S22-A1` confirms $|\mathbf{V}_{v^*}[h\cdot\nu^*](r) - h| \le 4.52\times 10^{-15}$ and $|\mathbf{V}_{v^*}'| \le 4.78\times 10^{-14}$ vs. unnormalized slope $-0.3537$.)

**(2) Exact degree-1 piecewise-linear annihilation.** On each of the 6 flat triangular sectors $K_{f,v^*}^0 = \{\rho\,\mathbf{e}_f(\vartheta) : \rho \ge 0,\; \vartheta \in [0, \theta_0]\}$ bounded by two tetrahedral rays $\mathbf{t}_{m_-(f)}, \mathbf{t}_{m_+(f)}$, any homogeneous degree-1 linear map $\Psi_{\mathrm{PL}}|_{K_{f,v^*}^0}$ takes the polar form $\Psi_{\mathrm{PL}}(\rho\,\mathbf{e}_f(\vartheta)) = \rho\,\mathbf{w}_f(\vartheta)$ where $\mathbf{w}_f(\vartheta) = \frac{\sin(\theta_0 - \vartheta)}{\sin\theta_0} w_{m_-(f)} + \frac{\sin\vartheta}{\sin\theta_0} w_{m_+(f)}$. Since the flat sector metric is $d\mathcal{H}^2 = \rho\,d\rho\,d\vartheta$ and $|z| = \rho$, changing variables to $t = \rho / r$ gives
$$
\mathbf{R}_{v^*}^{(0)}[\Psi_{\mathrm{PL}}\cdot\mathbf{n}^0](r)
= r^{-2}\sum_{f=1}^6 \int_0^{\theta_0}\int_{r/2}^{2r} \tilde{\eta}\!\left(\frac{\rho}{r}\right)\big(\rho\,\mathbf{w}_f(\vartheta)\cdot\mathbf{n}_{f,v^*}^0\big)\,\mathbf{n}_{f,v^*}^0\,\rho\,d\rho\,d\vartheta
= r\left(\int_{1/2}^2 \tilde{\eta}(t)\,t^2\,dt\right) \sum_{f=1}^6 \left(\int_0^{\theta_0} \big(\mathbf{w}_f(\vartheta)\cdot\mathbf{n}_{f,v^*}^0\big)\,d\vartheta\right)\mathbf{n}_{f,v^*}^0 = 0
$$
for **every** $(w_1, w_2, w_3, w_4) \in (\mathbb{R}^3)^4$ because $\int_{1/2}^2 \tilde{\eta}(t)\,t^2\,dt = 0$ (`Gate S22-A2`). Note that a positive kernel $\eta \ge 0$ relies on angular cancellation $\sum_f \int_0^{\theta_0} (\mathbf{w}_f\cdot\mathbf{n}_f^0)\mathbf{n}_f^0\,d\vartheta = 0$, which fails both for $T_d$-symmetric linear shears $\Phi(x) = x + \varepsilon(x_2 e_3 + x_3 e_2)$ and whenever $\sum_{m=1}^4 w_m \neq 0$, producing an $O(r)$ error whose second derivative blows up as $r^{-1} \notin C^{1,\alpha}$. On curved $\Sigma^*$, parameterizing $f^* \cap B_{2r_0}(v^*)$ in spherical-polar coordinates $(s, \vartheta)$ where $s = |x - v^*| \in (0, 2r_0]$ and $\vartheta \in [\vartheta_{f,-}(s), \vartheta_{f,+}(s)]$ along $f^* \cap \partial B_s(v^*)$, Lemma 1.1 implies $|\vartheta_{f,\pm}(s) - \vartheta_{f,\pm}(0)| \le C s^\beta$, $|\nu_f^*(s,\vartheta) - \mathbf{n}_{f,v^*}^0| \le C_A' s^\beta$, and surface area element $d\mathcal{H}^2 = J_f^*(s,\vartheta)\,s\,ds\,d\vartheta$ with $|J_f^*(s,\vartheta) - 1| \le C s^{2\beta}$ (since $f^*$ is tangent to $K_{f,v^*}^0$ at $v^*$, so the normal deflection is $O(s^\beta)$, $|\partial_s x - \hat{r}| \le C s^\beta$, and $J_f^* = \sqrt{1 + O(s^{2\beta})} = 1 + O(s^{2\beta})$). Subtracting the vanishing flat-cone integral therefore leaves $|\mathbf{R}_{v^*}[\Psi_{\mathrm{PL}}\cdot\nu^*](r)| \le C(\max_m |w_m|) r^{1+\beta}$, hence $|\mathbf{V}_{v^*}[\Psi_{\mathrm{PL}}\cdot\nu^*](r)| \le \lambda_{G,\min}^{-1} C(\max_m |w_m|) r^{1+\beta}$.

**(3) $C^{1,\alpha}$ regularity and $\nabla\mathbf{W}_{v^*}(v^*) = 0$.** Let $\Psi \in C^0(\Sigma^*; \mathbb{R}^3) \cap \bigoplus_{f=1}^{54} C^{1,\alpha}(\overline{f^*}; \mathbb{R}^3)$, set $h := \Psi(v^*)$, and define $\widetilde{\Psi}(x) := \Psi(x) - h$, so $\widetilde{\Psi}(v^*) = 0$ and $\|\widetilde{\Psi}\|_{C^{1,\alpha}(\overline{f^*}\cap B_{2r_0}(v^*))} \le M_\Psi$ for every $f \in \mathcal{F}(v^*)$ (note that by `Gate S22-B3`, $2r_0 = 0.030 < R_{\mathrm{jet}} = 0.155$ and $4r_0 = 0.060 < \min(d_{\min}(\Sigma_T^*), d_{\mathrm{vf,noninc}}, d_{\mathrm{ve,noninc}})$, so $\Sigma^* \cap B_{2r_0}(v^*)$ contains exclusively the 6 incident single-corner sectors $\mathcal{F}(v^*)$ and encloses $\operatorname{supp}\tilde{\eta}(|\cdot - v^*|/r) \subset B_{2r}(v^*) \subset B_{2r_0}(v^*)$ for every $r \in (0, r_0]$).
- *First, verify $\tilde{\varphi}_f := \widetilde{\Psi}\cdot\nu_f^* \in C^{1,\alpha}(\overline{f^*}\cap B_{2r_0}(v^*))$:* On $f^* \setminus \{v^*\}$, $\nabla_{f^*}\tilde{\varphi}_f = (\nabla_{f^*}\widetilde{\Psi})^\top\nu_f^* - A_{f^*}(\widetilde{\Psi}_{Tf^*})$. For the first term, $\nu_f^* \in C^{0,\beta}(\overline{f^*}) \subset C^{0,\alpha}(\overline{f^*})$ (as $\alpha < \alpha_{\max} \le \beta$) and $\nabla_{f^*}\widetilde{\Psi} \in C^{0,\alpha}$, so $(\nabla_{f^*}\widetilde{\Psi})^\top\nu_f^* \in C^{0,\alpha}$. For the second term, $F(x) := A_{f^*}(x)\widetilde{\Psi}_{Tf^*}(x)$ satisfies $|\widetilde{\Psi}(x)| \le C_f M_\Psi |x - v^*|$ on $\overline{f^*}\cap B_{2r_0}(v^*)$, hence $|F(x)| \le C_A C_f M_\Psi |x - v^*|^\beta \to 0$ as $x \to v^*$; and by Lemma 1.1,
  $$
  |\nabla_{f^*} F(x)| \le |\nabla_{f^*} A_{f^*}(x)|\,|\widetilde{\Psi}(x)| + |A_{f^*}(x)|\,|\nabla_{f^*}\widetilde{\Psi}(x)| \le (C_{A,1} C_f + C_A) M_\Psi\,|x - v^*|^{\beta - 1}.
  $$
  For any two points $x_1, x_2 \in \overline{f^*}\cap B_{2r_0}(v^*)$ with $r_1 = |x_1 - v^*| \le r_2 = |x_2 - v^*|$: if $r_2 \le 2r_1$ ($r_1 > 0$), join $x_1$ to $x_2$ inside $\overline{f^*}\cap\{r_1 \le |x - v^*| \le r_2\} \subset \overline{f^*}\cap B_{2r_0}(v^*)$ by following the spherical-sector arc $f^*\cap\partial B_{r_1}(v^*)$ at constant radius $r_1$ and then the radial-angle trajectory in $f^*$ from $r_1$ to $r_2$ (a piecewise-$C^1$ path of length $\le C'|x_1 - x_2|$ lying wholly at distance $\ge r_1$ from $v^*$); integrating $|\nabla_{f^*} F| \le C M_\Psi s^{\beta - 1} \le C M_\Psi r_1^{\beta - 1}$ along this path gives $|F(x_1) - F(x_2)| \le C'' M_\Psi r_1^{\beta - 1}|x_1 - x_2| \le C'' 3^{1-\beta} M_\Psi |x_1 - x_2|^\beta$; if $r_2 > 2r_1$, then $|x_1 - x_2| \ge r_2 - r_1 > \frac{1}{2} r_2$, so $|F(x_1) - F(x_2)| \le |F(x_1)| + |F(x_2)| \le 2 C_A C_f M_\Psi r_2^\beta \le 2^{1+\beta} C_A C_f M_\Psi |x_1 - x_2|^\beta$. Thus $F \in C^{0,\beta} \subset C^{0,\alpha}$ and $\tilde{\varphi}_f \in C^{1,\alpha}(\overline{f^*}\cap B_{2r_0}(v^*))$ with $\|\tilde{\varphi}_f\|_{C^{1,\alpha}(\overline{f^*}\cap B_{2r_0}(v^*))} \le C M_\Psi$.
- *Second, bound $\mathbf{U}(r) := \mathbf{V}_{v^*}[\varphi_\Psi](r) - h$ and its first two radial derivatives:* By Part (1), $\mathbf{U}(r) = \mathbf{V}_{v^*}[\tilde{\varphi}](r)$, so $G_{v^*}(r)\mathbf{U}(r) = \widetilde{\mathbf{R}}(r) := \mathbf{R}_{v^*}[\tilde{\varphi}](r)$. Note that in $\widetilde{\mathbf{R}}(r) = \sum_{f\in\mathcal{F}(v^*)}\int_{f^*} r^{-2}\tilde{\eta}(|x - v^*|/r)\tilde{\varphi}_f(x)\nu_f^*(x)\,d\mathcal{H}^2(x)$, the radial variable $r \in (0, r_0]$ appears **exclusively** inside the smooth compactly supported kernel $K(s, r) := r^{-2}\tilde{\eta}(s/r)$ ($s = |x - v^*| \in (r/2, 2r) \subset (0, 2r_0]$), whose $r$-derivatives are
  $$
  \partial_r K(s, r) = -r^{-3}\vartheta_1\!\left(\frac{s}{r}\right), \qquad \partial_r^2 K(s, r) = r^{-4}\vartheta_2\!\left(\frac{s}{r}\right),
  $$
  with $\vartheta_1(t) := 2\tilde{\eta}(t) + t\tilde{\eta}'(t)$ and $\vartheta_2(t) := 6\tilde{\eta}(t) + 6t\tilde{\eta}'(t) + t^2\tilde{\eta}''(t) \in C_c^\infty((1/2, 2))$. Crucially, differentiating the identity $\int_0^\infty K(s, r)\,s^2\,ds = r\int_{1/2}^2 \tilde{\eta}(t)\,t^2\,dt \equiv 0$ once and twice with respect to $r$ shows that $\vartheta_1$ and $\vartheta_2$ **also** have exact vanishing $t^2$-moments: $\int_{1/2}^2 \vartheta_1(t)\,t^2\,dt = \int_{1/2}^2 \vartheta_2(t)\,t^2\,dt = 0$.
  On each face $f \in \mathcal{F}(v^*)$, Taylor-expand $\widetilde{\Psi}(x)$ at $v^*$ along the tangent plane $T_{v^*} f^*$ for all $x \in \overline{f^*}\cap B_{2r_0}(v^*)$:
  $$
  \widetilde{\Psi}(x) = L_f\big(\Pi_{T_{v^*} f^*}(x - v^*)\big) + E_f(x), \qquad |L_f| \le M_\Psi, \qquad |E_f(x)| \le C M_\Psi\,|x - v^*|^{1+\alpha}.
  $$
  Because $\tilde{\eta}, \vartheta_1, \vartheta_2$ all annihilate homogeneous degree-1 functions on the flat sector $K_{f,v^*}^0$ (Part (2)), the linear part $L_f$ contributes at most $C M_\Psi r^{1+\beta - k}$ to $\partial_r^k \widetilde{\mathbf{R}}(r)$ ($k = 0, 1, 2$) via the $O(s^\beta)$ curved-cone geometric deviation on $s \in (r/2, 2r) \subset (0, 2r_0]$, while $E_f(x)\cdot\nu_f^*(x)$ contributes at most $C M_\Psi r^{1+\alpha - k}$. Since $\alpha < \alpha_{\max} \le \beta$ implies $r^{1+\beta} \le r_0^{\beta - \alpha} r^{1+\alpha}$ on $(0, r_0]$, we obtain
  $$
  |\widetilde{\mathbf{R}}(r)| \le C_0 M_\Psi\, r^{1+\alpha}, \qquad |\widetilde{\mathbf{R}}'(r)| \le C_0 M_\Psi\, r^\alpha, \qquad |\widetilde{\mathbf{R}}''(r)| \le C_0 M_\Psi\, r^{\alpha - 1}.
  $$
  Similarly, since the flat-cone Gram integral $r^{-2}\sum_f \int_{K_{f,v^*}^0}\tilde{\eta}(|z|/r)\mathbf{n}_{f,v^*}^0\otimes\mathbf{n}_{f,v^*}^0\,d\mathcal{H}^2 = G_0 = 2\theta_0 I_3$ is constant in $r$ (so its $r$-derivatives vanish identically!) and pulling back $f^* \cap \partial B_s(v^*)$ to $K_{f,v^*}^0 \cap \partial B_s(0)$ combines the normal deviation $|\nu_f^*\otimes\nu_f^* - \mathbf{n}_{f,v^*}^0\otimes\mathbf{n}_{f,v^*}^0| \le 2 C_A' s^\beta$ with the $O(s^\beta)$ curved boundary-angle deviation $|\vartheta_{f,\pm}(s) - \vartheta_{f,\pm}(0)| \le C s^\beta$ and $O(s^{2\beta})$ coarea/Jacobian deviation $|J_f^*(s,\vartheta) - 1| \le C s^{2\beta}$ (all three bounded explicitly in `Gate S22-B3`), differentiating $G_{v^*}(r) - G_0$ with all $r$-derivatives on $K(s, r)$ yields
  $$
  \|G_{v^*}(r) - G_0\| \le C_G\,r^\beta, \qquad \|G_{v^*}'(r)\| \le C_G\,r^{\beta - 1}, \qquad \|G_{v^*}''(r)\| \le C_G\,r^{\beta - 2} \qquad \forall\, r \in (0, r_0].
  $$
  Using $\|G_{v^*}(r)^{-1}\| \le \lambda_{G,\min}^{-1}$:
  - $|\mathbf{U}(r)| = |G_{v^*}(r)^{-1}\widetilde{\mathbf{R}}(r)| \le \lambda_{G,\min}^{-1} C_0 M_\Psi\, r^{1+\alpha}$;
  - From $G_{v^*}(r)\mathbf{U}'(r) = \widetilde{\mathbf{R}}'(r) - G_{v^*}'(r)\mathbf{U}(r)$, $|G_{v^*}'(r)\mathbf{U}(r)| \le C_G \lambda_{G,\min}^{-1} C_0 M_\Psi\, r^{\alpha + \beta} \le C' M_\Psi r_0^\beta r^\alpha$, hence $|\mathbf{U}'(r)| \le C_1 M_\Psi\, r^\alpha$;
  - From $G_{v^*}(r)\mathbf{U}''(r) = \widetilde{\mathbf{R}}''(r) - 2G_{v^*}'(r)\mathbf{U}'(r) - G_{v^*}''(r)\mathbf{U}(r)$, both $|G_{v^*}'\mathbf{U}'|$ and $|G_{v^*}''\mathbf{U}|$ are bounded by $C'' M_\Psi r^{\alpha + \beta - 1} \le C'' M_\Psi r_0^\beta r^{\alpha - 1}$, hence $|\mathbf{U}''(r)| \le C_1 M_\Psi\, r^{\alpha - 1}$.
- *Third, deduce $\mathbf{W}_{v^*}[\varphi_\Psi] \in C^{1,\alpha}(\mathbb{T}^3; \mathbb{R}^3)$ with $\nabla\mathbf{W}_{v^*}(v^*) = 0$:* Write $\mathbf{W}_{v^*}(x) = \chi_0(|x-v^*|/r_0) h + \chi_0(|x-v^*|/r_0)\mathbf{U}(|x-v^*|)$. The first term is $C^\infty$ on $\mathbb{T}^3$ with value $h$ and gradient $0$ at $v^*$ and $C^{1,\alpha}$ norm $\le C_{r_0}|h|$. For $F_U(x) := \chi_0(r/r_0)\mathbf{U}(r)$ ($r = |x - v^*|$), we have $F_U(v^*) = 0$; for $x \neq v^*$, $DF_U(x) = \big(\chi_0(r/r_0)\mathbf{U}'(r) + r_0^{-1}\chi_0'(r/r_0)\mathbf{U}(r)\big)\otimes \hat{x}$ ($\hat{x} := (x - v^*)/r$), so $|DF_U(x)| \le C M_\Psi r^\alpha \to 0$ as $x \to v^*$ (proving Fréchet differentiability at $v^*$ with $DF_U(v^*) = 0$, hence $\nabla\mathbf{W}_{v^*}(v^*) = 0$!), and for $0 < r \le r_0$,
  $$
  |D^2 F_U(x)| \le |\chi_0|\Big(|\mathbf{U}''(r)| + \frac{2}{r}|\mathbf{U}'(r)|\Big) + \frac{2|\chi_0'|}{r_0}\Big(|\mathbf{U}'(r)| + \frac{|\mathbf{U}(r)|}{r}\Big) + \frac{|\chi_0''|}{r_0^2}|\mathbf{U}(r)| \le C_2 M_\Psi\, r^{\alpha - 1}.
  $$
  Since $F_U \equiv 0$ outside $B_{r_0}(v^*)$, applying the exact same two-case dyadic comparison on $B_{r_0}(v^*)$ ($r_2 \le 2r_1$ via path integration of $|D^2 F_U| \le C_2 M_\Psi s^{\alpha - 1}$ along the spherical-arc-plus-radial path in $\{r_1 \le |x-v^*| \le r_2\} \subset B_{r_0}(v^*)$, and $r_2 > 2r_1$ via $|DF_U(x_1)| + |DF_U(x_2)| \le 2 C M_\Psi r_2^\alpha \le 2^{1+\alpha} C M_\Psi |x_1 - x_2|^\alpha$), $[DF_U]_{C^{0,\alpha}(\mathbb{T}^3)} \le C_3 M_\Psi$, completing Part (3).

**(4) Exact $G_{v^*}'(r)$ annihilation in $\mathbf{V}_{v^*}'(r)$.** Fix $r_1 \in (0, r_0]$ and set $c := \mathbf{V}_{v^*}[\varphi](r_1) \in \mathbb{R}^3$ (treated as a fixed constant vector in $\mathbb{R}^3$). Differentiating $G_{v^*}(r)\mathbf{V}_{v^*}[\varphi](r) = \mathbf{R}_{v^*}[\varphi](r)$ at $r = r_1$ gives $G_{v^*}(r_1)\mathbf{V}_{v^*}'[\varphi](r_1) = \mathbf{R}_{v^*}'[\varphi](r_1) - G_{v^*}'(r_1) c$. Differentiating the identity $G_{v^*}(r) c \equiv \mathbf{R}_{v^*}[c\cdot\nu^*](r)$ (Part (1)) with respect to $r$ at $r = r_1$ yields $G_{v^*}'(r_1) c = \mathbf{R}_{v^*}'[c\cdot\nu^*](r_1)$. Substituting this into the previous equation gives $G_{v^*}(r_1)\mathbf{V}_{v^*}'[\varphi](r_1) = \mathbf{R}_{v^*}'[\varphi - c\cdot\nu^*](r_1)$, and multiplying by $G_{v^*}(r_1)^{-1}$ proves Part (4).

**(5) Coupled $K_4$-annular Poincaré inequality and scale-uniform $H^1$-slave bound.**
- *Step 5a (Simplicial cohomology $H^1(\Delta^3;\mathbb{R}) = 0$ characterization of piecewise-constant cocycles on $K_4^0$):* Let $\Delta^3$ be the 3-simplex whose 4 vertices $\{0, 1, 2, 3\}$ represent the 4 tetrahedral chambers around $v^*$ (with regular tetrahedral unit-sphere centers $p_0, p_1, p_2, p_3 \in \mathbb{R}^3$, $|p_b - p_a| = \ell > 0$ for $a \neq b$), whose $\binom{4}{2} = 6$ oriented edges $(a, b)$ ($a < b$) represent the 6 flat sectors $K_{ab}^0$ with unit normals $\mathbf{n}_{ab}^0 = (p_b - p_a)/\ell$, and whose $\binom{4}{3} = 4$ oriented 2-simplices $(a, b, c)$ ($a < b < c$) represent the 4 triple rays $e_{abc}^0$. Any tuple of constants $q = (q_{ab})_{a < b} \in \mathbb{R}^6$ (extended antisymmetrically by $q_{ba} := -q_{ab}$) defines a simplicial 1-cochain $q \in C^1(\Delta^3; \mathbb{R})$, and the coupled trace-sum condition $\sum_{i=1}^3 \sigma_{f_i,e} q_{f_i} = 0$ along each of the 4 triple rays is precisely the 1-cocycle equation $(\delta q)_{abc} = q_{ab} + q_{bc} + q_{ca} = 0$. Since $\Delta^3$ is contractible, $H^1(\Delta^3; \mathbb{R}) = 0$, so $\ker\delta = \operatorname{Im}\delta_0 \cong \mathbb{R}^4 / \mathbb{R}\mathbf{1}$ has dimension $3$. Conversely, the linear map $c \in \mathbb{R}^3 \mapsto (c\cdot\mathbf{n}_{ab}^0)_{a < b} \in \ker\delta$ (which equals $\delta_0 \Phi$ for $\Phi_a := (c\cdot p_a)/\ell$) is injective because $\sum_{a<b} (c\cdot\mathbf{n}_{ab}^0)^2 = \theta_0^{-1} c^\top G_0 c = 2|c|^2$. By dimension equality ($\dim = 3$), **every** piecewise-constant 1-cocycle on $K_4^0$ is of the form $q_f = c\cdot\mathbf{n}_f^0$ for a unique $c \in \mathbb{R}^3$.
- *Step 5b (Uniform Poincaré estimate on curved annuli $A_r(v^*)$):* Let $A_1^0 := K_{4,v^*}^0 \cap \{1/2 < |z| < 2\}$ and define the closed Hilbert subspace
  $$
  \mathcal{W}^1(A_1^0) := \left\{ w = (w_f)_{f=1}^6 \in \bigoplus_{f=1}^6 H^1(K_{f,v^*}^0 \cap \{1/2 < |z| < 2\}) \;:\; \sum_{i=1}^3 \sigma_{f_i,e}\,w_{f_i}\big|_{e^0} = 0 \text{ in } L^2(e^0)\;\forall e^0 \right\},
  $$
  together with the continuous linear projector $\mathcal{L}_0(w) := G_0^{-1}\sum_{f=1}^6 \int_{K_{f,v^*}^0 \cap \{1/2 < |z| < 2\}} \tilde{\eta}(|z|) w_f(z) \mathbf{n}_{f,v^*}^0\,d\mathcal{H}^2(z)$, which satisfies $\mathcal{L}_0(c\cdot\mathbf{n}^0) = c$ for all $c \in \mathbb{R}^3$. By Rellich–Kondrachov compactness $\bigoplus_{f=1}^6 H^1 \Subset \bigoplus_{f=1}^6 L^2$ and Step 5a, there exists $C_P > 0$ such that
  $$
  \big\|w - \mathcal{L}_0(w)\cdot\mathbf{n}^0\big\|_{L^2(A_1^0)} \le C_P\,\|\nabla w\|_{L^2(A_1^0)} \qquad \forall\, w \in \mathcal{W}^1(A_1^0).
  $$
  (If not, a sequence $w_n \in \mathcal{W}^1(A_1^0)$ with $\mathcal{L}_0(w_n) = 0$, $\|w_n\|_{L^2(A_1^0)} = 1$, and $\|\nabla w_n\|_{L^2(A_1^0)} \to 0$ would admit a subsequence converging strongly in $L^2$ — hence strongly in $H^1$, preserving the closed trace constraint! — to a piecewise-constant cocycle $w_\infty \in \mathcal{W}^1(A_1^0)$ with $\mathcal{L}_0(w_\infty) = 0$ and $\|w_\infty\|_{L^2} = 1$; by Step 5a, $w_\infty = c\cdot\mathbf{n}^0$, so $c = \mathcal{L}_0(w_\infty) = 0$, a contradiction.)
  For $r \in (0, r_0]$, map $A_1^0$ onto the rescaled curved annulus $r^{-1}(A_r(v^*) - v^*)$ on each sphere $\{|z| = t\}$ ($t \in (1/2, 2)$) by mapping each flat circular arc $K_{f,v^*}^0 \cap \partial B_t(0)$ affinely in arclength onto the curved spherical arc $r^{-1}(f^* - v^*) \cap \partial B_t(0)$. By Lemma 1.1, this defines a sector-preserving bi-Lipschitz homeomorphism $\Upsilon_r : A_1^0 \to A_r(v^*)$ satisfying $|\Upsilon_r(z) - v^*| \equiv r|z|$ and surface metric distortion $C^{-1} r^2 \le J_{\Upsilon_r} \le C r^2$ with $|r^{-2} J_{\Upsilon_r}(z) - 1| \le C r^\beta$ uniformly in $r \in (0, r_0]$. Pulling $\varphi|_{A_r(v^*)}$ back to $w_r := \varphi \circ \Upsilon_r \in \mathcal{W}^1(A_1^0)$, comparing $c(r) := \mathbf{V}_{v^*}[\varphi](r)$ with $c_0(r) := \mathcal{L}_0(w_r)$ via $|\nu_f^*(\Upsilon_r(z)) - \mathbf{n}_{f,v^*}^0| \le C_A'(2r)^\beta$ and $\|G_{v^*}(r)^{-1} - G_0^{-1}\| \le C r^\beta$ gives $|c(r) - c_0(r)| \le C r^{\beta - 1}\|\varphi\|_{L^2(A_r(v^*))}$ and $|c_0(r)| \le C r^{-1}\|\varphi\|_{L^2(A_r(v^*))}$, whence scaling back the unit-scale Poincaré inequality yields
  $$
  \big\|\varphi - \mathbf{V}_{v^*}[\varphi](r)\cdot\nu^*\big\|_{L^2(A_r(v^*))} \le C_{\mathrm{ann}}\Big(r\,\|\nabla_{\Sigma^*}\varphi\|_{L^2(A_r(v^*))} + r^\beta\,\|\varphi\|_{L^2(A_r(v^*))}\Big) \qquad \forall\, r \in (0, r_0].
  $$
- *Step 5c (Fubini + 2D Sobolev $L^6$ integration over $r \in (0, r_0]$):* By Cauchy–Schwarz on $A_r(v^*)$ ($\mathcal{H}^2(A_r(v^*)) \le C r^2$) and $\|G_{v^*}(r)^{-1}\| \le \lambda_{G,\min}^{-1}$:
  1. $|\mathbf{V}_{v^*}[\varphi](r)| \le C r^{-1}\|\varphi\|_{L^2(A_r(v^*))}$, so by Fubini's theorem,
     $$
     \int_0^{r_0} |\mathbf{V}_{v^*}[\varphi](r)|^2\,r\,dr \le C^2 \int_0^{r_0} r^{-1}\|\varphi\|_{L^2(A_r(v^*))}^2\,dr = C^2 \sum_{f\in\mathcal{F}(v^*)}\int_{f^*\cap B_{2r_0}(v^*)} |\varphi_f(x)|^2 \left(\int_{|x-v^*|/2}^{2|x-v^*|} \frac{dr}{r}\right) d\mathcal{H}^2(x) \le C^2(\ln 4)\,\|\varphi\|_{L^2(\Sigma^*)}^2.
     $$
  2. By Part (4) and Step 5b,
     $$
     |\mathbf{V}_{v^*}'[\varphi](r)| \le C r^{-2}\big\|\varphi - \mathbf{V}_{v^*}[\varphi](r)\cdot\nu^*\big\|_{L^2(A_r(v^*))} \le C'\Big(r^{-1}\|\nabla_{\Sigma^*}\varphi\|_{L^2(A_r(v^*))} + r^{\beta - 2}\|\varphi\|_{L^2(A_r(v^*))}\Big).
     $$
     Squaring and integrating against $r\,dr$ on $(0, r_0]$:
     - For the gradient term, Fubini's theorem gives $\int_0^{r_0} r^{-1}\|\nabla_{\Sigma^*}\varphi\|_{L^2(A_r(v^*))}^2\,dr \le (\ln 4)\|\nabla_{\Sigma^*}\varphi\|_{L^2(\Sigma^*)}^2$ (**scale-invariant**, explaining the uniform $M \to \infty$ bound on logarithmic necks in `Gate S22-A3`!).
     - For the curvature-deviation term, 2D Sobolev embedding $H^1(f^*) \hookrightarrow L^6(f^*)$ and Hölder's inequality on $A_r(v^*)$ ($\frac{1}{2} = \frac{1}{6} + \frac{1}{3}$) give $\|\varphi\|_{L^2(A_r(v^*))}^2 \le (\mathcal{H}^2(A_r(v^*)))^{2/3}\|\varphi\|_{L^6(A_r(v^*))}^2 \le C r^{4/3}\|\varphi\|_{H^1(\Sigma^*)}^2$. Therefore
       $$
       \int_0^{r_0} r^{2\beta - 3}\|\varphi\|_{L^2(A_r(v^*))}^2\,dr \le C\,\|\varphi\|_{H^1(\Sigma^*)}^2 \int_0^{r_0} r^{2\beta - 5/3}\,dr = \frac{C\,r_0^{2\beta - 2/3}}{2\beta - 2/3}\,\|\varphi\|_{H^1(\Sigma^*)}^2 < \infty,
       $$
       because $2\beta - \frac{2}{3} > 1.2885355 - 0.6666667 = 0.6218688 > 0$.
  3. Finally, on each face $f \in \mathcal{F}(v^*)$, $|\nabla_{f^*}\mathbf{W}_{v^*}[\varphi](x)| \le |\mathbf{V}_{v^*}'[\varphi](r)| + \|\chi_0'\|_{L^\infty} r_0^{-1}|\mathbf{V}_{v^*}[\varphi](r)|$ for $r = |x - v^*| \in (0, r_0]$, and since the spherical-radius coarea Jacobian on $f^*$ satisfies $d\mathcal{H}^2(x) \le C\,r\,dr\,d\vartheta$, integrating over $f^* \cap B_{r_0}(v^*)$ and summing over the 46 pairwise-disjoint balls $B_{r_0}(v^*)$ yields Part (5). $\blacksquare$

---

## 4. Lemma C2: Flat 2D Euclidean Harmonic Extension on $C^{1,\beta}$ Curved Polygons $\Omega_f \subset P_f$

For each of the 54 reference faces $f^*$, identify its fixed reference plane $P_f$ isometrically with $\mathbb{R}^2$, and consider the projected $C^{1,\beta}$ curved polygon $\Omega_f = \Pi_{P_f}(f^*) \subset \mathbb{R}^2$ whose boundary $\partial\Omega_f = \bigcup_{e \subset \partial f^*} \overline{\Gamma_{f,e}}$ consists of $N_f \in \{5, 6\}$ smooth $C^{1,\beta}$ curves $\overline{\Gamma_{f,e}} := \Pi_{P_f}(\overline{e^*})$ meeting at the corners $p_v := \Pi_{P_f}(v^*)$ ($v^* \in \mathcal{V}(f)$) at interior planar angles $\omega_{f,v^*}$. By `Gate S22-B1`,
$$
\max_{f\in\{1,\dots,54\},\, v^*\in\mathcal{V}(f)} \omega_{f,v^*} \le 109.601729^\circ < 120^\circ, \qquad \alpha_{\max} = \min\!\left(\beta,\; \min_{f,v^*}\left(\frac{\pi}{\omega_{f,v^*}} - 1\right)\right) \ge 0.64230986 > 0.50.
$$
Define the piecewise-$C^{1,\alpha}$ continuous boundary space
$$
C_{\mathrm{pw}}^{1,\alpha}(\partial\Omega_f; \mathbb{R}^2) := \left\{ g \in C^0(\partial\Omega_f; \mathbb{R}^2) \;:\; g|_{\overline{\Gamma_{f,e}}} \in C^{1,\alpha}(\overline{\Gamma_{f,e}}; \mathbb{R}^2)\;\;\forall\, e \subset \partial f^* \right\},
$$
with norm $\|g\|_{C_{\mathrm{pw}}^{1,\alpha}(\partial\Omega_f)} := \max_{e \subset \partial f^*} \|g|_{\overline{\Gamma_{f,e}}}\|_{C^{1,\alpha}(\overline{\Gamma_{f,e}})}$.

> **Lemma C2 (Corner Schauder and $H^{1/2}$ Estimates for Flat 2D Harmonic Extension on $\Omega_f$).** *For every face $f \in \{1,\dots,54\}$ and every $\alpha \in (0, \alpha_{\max})$, the unique classical solution $\Psi_{P_f} \in C^0(\overline{\Omega}_f; \mathbb{R}^2) \cap C^\infty(\Omega_f; \mathbb{R}^2)$ of the flat 2D Euclidean Dirichlet problem*
> $$
> \Delta_y \Psi_{P_f} = 0 \quad \text{in } \Omega_f, \qquad \Psi_{P_f}\big|_{\partial\Omega_f} = g,
> $$
> *satisfies:*
> 1. **Global $C^{1,\alpha}(\overline{\Omega}_f)$ Corner Schauder Estimate:** *For every $g \in C_{\mathrm{pw}}^{1,\alpha}(\partial\Omega_f; \mathbb{R}^2)$, $\Psi_{P_f} \in C^{1,\alpha}(\overline{\Omega}_f; \mathbb{R}^2)$ and*
>    $$
>    \|\Psi_{P_f}\|_{C^{1,\alpha}(\overline{\Omega}_f)} \le C_{\mathrm{Sch}}\,\|g\|_{C_{\mathrm{pw}}^{1,\alpha}(\partial\Omega_f)},
>    $$
>    *for a finite constant $C_{\mathrm{Sch}} = C_{\mathrm{Sch}}(\Sigma^*, \alpha) > 0$. Moreover, if $g$ vanishes at a corner $p_v$ together with its tangential derivatives along both incident boundary arcs at $p_v$ (or more generally if $|g(y)| \le M_0 \min(\rho_0^{1+\alpha}, |y - p_v|^{1+\alpha})$ on $\partial\Omega_f$ for every $v^* \in \mathcal{V}(f)$ and $g \in C^0(\partial\Omega_f; \mathbb{R}^2)$), then $|\Psi_{P_f}(y)| \le C_B M_0 \min(\rho_0^{1+\alpha}, \operatorname{dist}(y, \Pi_{P_f}(\Sigma_T^*))^{1+\alpha})$ on $\overline{\Omega}_f$ using **only** $C^0$ barrier comparison.*
> 2. **$H^{1/2}(\partial\Omega_f) \to H^1(\Omega_f)$ Trace-Extension Bound:** *For every $g \in H^{1/2}(\partial\Omega_f; \mathbb{R}^2)$, the unique weak harmonic extension $\Psi_{P_f} \in H^1(\Omega_f; \mathbb{R}^2)$ satisfies*
>    $$
>    \|\Psi_{P_f}\|_{H^1(\Omega_f)} \le C_{\mathrm{tr}}\,\|g\|_{H^{1/2}(\partial\Omega_f)},
>    $$
>    *where $\|g\|_{H^{1/2}(\partial\Omega_f)}^2 := \|g\|_{L^2(\partial\Omega_f)}^2 + \iint_{\partial\Omega_f\times\partial\Omega_f} \frac{|g(y_1) - g(y_2)|^2}{|y_1 - y_2|^2}\,d\mathcal{H}^1(y_1)\,d\mathcal{H}^1(y_2)$.*

### Proof of Lemma C2

Since $\Delta_y$ acts componentwise on $\mathbb{R}^2$, it suffices to prove both bounds for scalar $g$. Existence and uniqueness of $\Psi_{P_f} \in C^0(\overline{\Omega}_f) \cap C^\infty(\Omega_f)$ for $g \in C^0(\partial\Omega_f)$ follow from Perron's method (every boundary point of the $C^{1,\beta}$ polygon $\Omega_f$ satisfies the exterior cone condition with exterior opening $2\pi - \omega_{f,v^*} > \pi$, hence admits an elementary barrier; Gilbarg–Trudinger, *Elliptic Partial Differential Equations of Second Order*, §2.8), and $\|\Psi_{P_f}\|_{C^0(\overline{\Omega}_f)} \le \|g\|_{C^0(\partial\Omega_f)}$ by the maximum principle.

**(1) Proof of the $C^{1,\alpha}(\overline{\Omega}_f)$ estimate.**
- *Step 1a (Unique corner affine subtraction $L_v$):* Fix any corner $p_v = \Pi_{P_f}(v^*)$ of $\Omega_f$, where two boundary arcs $\Gamma_-, \Gamma_+$ meet with unit inward tangent vectors $\mathbf{t}_-, \mathbf{t}_+ \in \mathbb{S}^1$ forming interior angle $\omega := \omega_{f,v^*} \in (0, 2\pi/3)$. Since $\det[\mathbf{t}_-, \mathbf{t}_+] = \sin\omega \ge \sin(109.61^\circ) > 0.94 > 0$, $\{\mathbf{t}_-, \mathbf{t}_+\}$ is a well-conditioned basis of $\mathbb{R}^2$, so there exists a **unique** affine function $L_v(y) := g(p_v) + \mathbf{a}_v \cdot (y - p_v)$ ($\mathbf{a}_v \in \mathbb{R}^2$) satisfying
  $$
  \mathbf{a}_v \cdot \mathbf{t}_- = \partial_{\mathbf{t}_-}(g|_{\Gamma_-})(p_v), \qquad \mathbf{a}_v \cdot \mathbf{t}_+ = \partial_{\mathbf{t}_+}(g|_{\Gamma_+})(p_v), \qquad |\mathbf{a}_v| \le \frac{2}{\sin\omega}\,\|g\|_{C_{\mathrm{pw}}^{1,\alpha}(\partial\Omega_f)}.
  $$
  Because $\Delta_y L_v \equiv 0$, $\tilde{w}_v := \Psi_{P_f} - L_v$ is harmonic in $\Omega_f$, with boundary trace $\tilde{g}_v := g - L_v|_{\partial\Omega_f}$ satisfying $\tilde{g}_v(p_v) = 0$ and $\partial_{\mathbf{t}_\pm}(\tilde{g}_v|_{\Gamma_\pm})(p_v) = 0$. Parameterizing $\Gamma_\pm$ near $p_v$ by arclength $\sigma \mapsto \gamma_\pm(\sigma)$ ($\gamma_\pm(0) = p_v$, $\dot{\gamma}_\pm(0) = \mathbf{t}_\pm$, $|\dot{\gamma}_\pm(\sigma) - \mathbf{t}_\pm| \le C_\Gamma \sigma^\beta$), we have for $0 \le \sigma \le \sigma_0$:
  $$
  \left|\frac{d}{d\sigma}\tilde{g}_v(\gamma_\pm(\sigma))\right| = \big|\partial_{\dot{\gamma}_\pm(\sigma)} g_\pm(\gamma_\pm(\sigma)) - \mathbf{a}_v \cdot \dot{\gamma}_\pm(\sigma)\big| \le \big|\partial_{\dot{\gamma}_\pm(\sigma)} g_\pm(\gamma_\pm(\sigma)) - \partial_{\mathbf{t}_\pm} g_\pm(p_v)\big| + |\mathbf{a}_v|\,|\dot{\gamma}_\pm(\sigma) - \mathbf{t}_\pm| \le C\big(\sigma^\alpha + \sigma^\beta\big)\|g\|_{C_{\mathrm{pw}}^{1,\alpha}}.
  $$
  Since $\alpha < \alpha_{\max} \le \beta$, $\sigma^\beta \le \sigma_0^{\beta - \alpha}\sigma^\alpha$, and integrating from $0$ to $\sigma$ yields
  $$
  |\tilde{g}_v(y)| \le C_0\,\|g\|_{C_{\mathrm{pw}}^{1,\alpha}(\partial\Omega_f)}\,|y - p_v|^{1+\alpha} \qquad \forall\, y \in \partial\Omega_f \cap B_{\rho_1}(p_v).
  $$
- *Step 1b (Superharmonic corner barrier with explicit angular buffer for $O(r^\beta)$ curved arcs):* Choose polar coordinates $(r, \theta)$ centered at $p_v$ so that $\mathbf{t}_-$ lies at $\theta = 0$ and $\mathbf{t}_+$ lies at $\theta = \omega$. Because $\alpha < \alpha_{\max} \le \frac{\pi}{\omega} - 1$, the angular gap $\eta_\alpha := \pi - (1 + \alpha)\omega > 0$ is strictly positive. Set
  $$
  \gamma := (1 + \alpha) + \frac{\eta_\alpha}{3\omega} > 1 + \alpha, \qquad \varepsilon_\theta := \frac{\eta_\alpha}{6\gamma} > 0, \qquad B(r, \theta) := r^{1+\alpha}\cos\!\left(\gamma\!\left(\theta - \frac{\omega}{2}\right)\right).
  $$
  For every $\theta \in [-\varepsilon_\theta, \omega + \varepsilon_\theta]$, we have $\gamma\left|\theta - \frac{\omega}{2}\right| \le \gamma\left(\frac{\omega}{2} + \varepsilon_\theta\right) = \frac{(1+\alpha)\omega}{2} + \frac{\eta_\alpha}{6} + \frac{\eta_\alpha}{6} = \frac{\pi}{2} - \frac{\eta_\alpha}{6} < \frac{\pi}{2}$, so $\cos\big(\gamma(\theta - \omega/2)\big) \ge \sin(\eta_\alpha / 6) =: c_B > 0$, whence
  $$
  B(r, \theta) \ge c_B\, r^{1+\alpha} > 0 \quad \text{and} \quad \Delta_y B(r, \theta) = \big((1 + \alpha)^2 - \gamma^2\big) r^{\alpha - 1}\cos\!\left(\gamma\!\left(\theta - \frac{\omega}{2}\right)\right) \le -\big(\gamma^2 - (1 + \alpha)^2\big) c_B\, r^{\alpha - 1} < 0.
  $$
  Since $\Gamma_\pm$ have polar angles $\theta_-(r) = O(r^\beta)$ and $\theta_+(r) = \omega + O(r^\beta)$, there exists $\rho_0 \in (0, \min(\rho_1, r_0))$ depending only on $(\Sigma^*, \alpha)$ such that $\overline{\Omega}_f \cap \overline{B_{\rho_0}(p_v)} \subset \{-\varepsilon_\theta \le \theta \le \omega + \varepsilon_\theta\}$ and the disks $B_{\rho_0}(p_v)$ ($v^* \in \mathcal{V}(f)$) are pairwise disjoint. On $\partial\Omega_f \cap \overline{B_{\rho_0}(p_v)}$, $|\tilde{g}_v(y)| \le C_0\|g\|_{C_{\mathrm{pw}}^{1,\alpha}} r^{1+\alpha} \le (C_0 / c_B)\|g\|_{C_{\mathrm{pw}}^{1,\alpha}} B(r,\theta)$; on the interior circular arc $\Omega_f \cap \partial B_{\rho_0}(p_v)$, $|\tilde{w}_v(y)| \le \|\Psi_{P_f}\|_{C^0} + \|L_v\|_{C^0(\overline{\Omega}_f)} \le C_1\|g\|_{C_{\mathrm{pw}}^{1,\alpha}} \le (C_1 \rho_0^{-(1+\alpha)} / c_B)\|g\|_{C_{\mathrm{pw}}^{1,\alpha}} B(\rho_0, \theta)$. Setting $M_* := c_B^{-1}\max(C_0, C_1 \rho_0^{-(1+\alpha)})\|g\|_{C_{\mathrm{pw}}^{1,\alpha}}$, the functions $M_* B \pm \tilde{w}_v$ are superharmonic on $\Omega_f \cap B_{\rho_0}(p_v)$ and non-negative on $\partial(\Omega_f \cap B_{\rho_0}(p_v))$, so the maximum principle gives
  $$
  |\tilde{w}_v(y)| \le M_*\,B(r, \theta) \le M_*\,|y - p_v|^{1+\alpha} \qquad \forall\, y \in \overline{\Omega}_f \cap \overline{B_{\rho_0}(p_v)}.
  $$
  (Note that if $g \in C^0(\partial\Omega_f)$ directly satisfies $|g(y)| \le M_0 \min(\rho_0^{1+\alpha}, |y - p_v|^{1+\alpha})$ on $\partial\Omega_f$ for every corner $p_v$, then $\|\Psi_{P_f}\|_{C^0(\overline{\Omega}_f)} \le M_0 \rho_0^{1+\alpha}$ by the maximum principle and applying the exact same barrier $B$ directly to $\Psi_{P_f}$ without subtracting $L_v$ proves $|\Psi_{P_f}(y)| \le C_B M_0 \min(\rho_0^{1+\alpha}, \operatorname{dist}(y, \Pi_{P_f}(\Sigma_T^*))^{1+\alpha})$ using **zero** derivatives of $g$.)
- *Step 1c (Dyadic scaling, $C^{1,\beta}$ boundary flattening, divergence-form $C^{1,\alpha}$ boundary Schauder estimate, and uniform dyadic gluing):* For each integer $k \ge 1$, define the overlapping dyadic shells
  $$
  A_k := \overline{\Omega}_f \cap \big\{ 2^{-k-1}\rho_0 \le |y - p_v| \le 2^{-k}\rho_0 \big\}, \qquad \widetilde{A}_k := \overline{\Omega}_f \cap \big\{ 2^{-k-2}\rho_0 \le |y - p_v| \le 2^{-k+1}\rho_0 \big\} \quad (k \ge 2; \text{ cap outer radius at } \rho_0 \text{ for } k=1),
  $$
  and rescale $\tilde{w}_v$ to unit scale $S_k := 2^k(A_k - p_v) \subset \{\rho_0/2 \le |z| \le \rho_0\}$, $\widetilde{S}_k := 2^k(\widetilde{A}_k - p_v) \subset \{\rho_0/4 \le |z| \le 2\rho_0\}$ via
  $$
  W_k(z) := 2^{k(1+\alpha)}\,\tilde{w}_v\big(p_v + 2^{-k} z\big).
  $$
  Then $\Delta_z W_k = 0$ in $\operatorname{int}(\widetilde{S}_k)$, $\|W_k\|_{L^\infty(\widetilde{S}_k)} \le (2\rho_0)^{1+\alpha} M_* \le C_2\|g\|_{C_{\mathrm{pw}}^{1,\alpha}}$ uniformly in $k$ by Step 1b, and on the external boundary $\partial_{\mathrm{ext}}\widetilde{S}_k := 2^k(\partial\Omega_f - p_v) \cap \{\rho_0/4 \le |z| \le 2\rho_0\}$ — which consists of **two disjoint, vertex-free $C^{1,\beta}$ arcs** $\Gamma_{k,-}, \Gamma_{k,+}$ separated by Euclidean distance $\ge \frac{\rho_0}{2}\sin(\omega/2) > 0$ uniformly in $k$ — the rescaled Dirichlet data $G_k(z) := 2^{k(1+\alpha)}\tilde{g}_v(p_v + 2^{-k} z)$ satisfies
  $$
  \|G_k\|_{C^0(\Gamma_{k,\pm})} \le C_0(2\rho_0)^{1+\alpha}\|g\|_{C_{\mathrm{pw}}^{1,\alpha}}, \qquad \|\partial_\tau G_k\|_{C^0(\Gamma_{k,\pm})} \le C_3(2\rho_0)^\alpha\|g\|_{C_{\mathrm{pw}}^{1,\alpha}}, \qquad [\partial_\tau G_k]_{C^{0,\alpha}(\Gamma_{k,\pm})} = [\partial_\tau\tilde{g}_v]_{C^{0,\alpha}} \le C_4\|g\|_{C_{\mathrm{pw}}^{1,\alpha}},
  $$
  uniformly for all $k \ge 1$. Because $\Gamma_{k,\pm}$ are $C^{1,\beta}$ (and **not** $C^{2,\alpha}$), we do **not** invoke non-divergence $C^{2,\alpha}$ Schauder theory; instead, around any point $z_0 \in \Gamma_{k,\pm} \cap S_k$, rotate coordinates so the inward normal to $\Gamma_{k,\pm}$ at $z_0$ is $e_2$, representing $\Gamma_{k,\pm}$ locally as $z_2 = \psi_k(z_1)$ with $\psi_k(0) = \psi_k'(0) = 0$ and $[\psi_k']_{C^{0,\beta}} \le 2^{-k\beta}[\psi_0']_{C^{0,\beta}} \le C_\Gamma$. The $C^{1,\beta}$ boundary-flattening diffeomorphism $\Phi_k(z_1, z_2) := (z_1, z_2 - \psi_k(z_1))$ ($\det D\Phi_k \equiv 1$) maps $\widetilde{S}_k$ locally onto a half-disk $B_{r_*}^+ := B_{r_*}(0) \cap \{\xi_2 > 0\}$ ($r_* > 0$ independent of $k$) and transforms the divergence-form Laplace equation $\operatorname{div}_z(\nabla_z W_k) = 0$ into the uniformly elliptic **divergence-form** equation
  $$
  \sum_{i,j=1}^2 \partial_{\xi_i}\!\Big(a_{ij}^{(k)}(\xi)\,\partial_{\xi_j}\widehat{W}_k(\xi)\Big) = 0 \quad \text{in } B_{r_*}^+, \qquad \widehat{W}_k(\xi_1, 0) = \widehat{G}_k(\xi_1),
  $$
  with symmetric coefficient matrix $A^{(k)}(\xi) = (D\Phi_k)(D\Phi_k)^\top = \begin{pmatrix} 1 & -\psi_k'(\xi_1) \\ -\psi_k'(\xi_1) & 1 + (\psi_k'(\xi_1))^2 \end{pmatrix}$ satisfying uniform ellipticity $\frac{1}{2}I_2 \preceq A^{(k)} \preceq 2 I_2$ and uniform $C^{0,\alpha}$ coefficient bound $\|a_{ij}^{(k)}\|_{C^{0,\alpha}(B_{r_*}^+)} \le C'$ (since $\alpha < \beta$). Note that on every vertex-free half-ball $B_{r_*}^+$, the smooth boundary data $\widehat{G}_k \in C^{1,\alpha}(\partial B_{r_*}^+ \cap \{\xi_2 = 0\})$ and the classical Perron solution $\widehat{W}_k \in C^0(\overline{B_{r_*}^+}) \cap C^\infty(B_{r_*}^+)$ coincide with the unique $H^1(B_{r_*}^+)$ weak solution on $B_{r_*}^+$ by uniqueness of bounded harmonic functions with continuous boundary trace on Lipschitz domains (maximum principle + Lax–Milgram). Applying the standard divergence-form $C^{1,\alpha}$ boundary Schauder estimate on $B_{r_*/2}^+ \subset B_{r_*}^+$ (Gilbarg–Trudinger, *Elliptic Partial Differential Equations of Second Order*, §8.11 / Corollary 8.36; cf. Giaquinta, *Multiple Integrals in the Calculus of Variations and Nonlinear Elliptic Systems*, Chapter III) together with interior harmonic derivative bounds on the uniformly quasi-convex shells $S_k$ away from $\Gamma_{k,\pm}$ gives a $k$-independent constant $C_5 > 0$ such that
  $$
  \|W_k\|_{C^{1,\alpha}(S_k)} \le C_5\Big(\|W_k\|_{L^\infty(\widetilde{S}_k)} + \|G_k\|_{C^{1,\alpha}(\Gamma_{k,-})} + \|G_k\|_{C^{1,\alpha}(\Gamma_{k,+})}\Big) \le C_6\,\|g\|_{C_{\mathrm{pw}}^{1,\alpha}(\partial\Omega_f)} \qquad \forall\, k \ge 1.
  $$
  Scaling back $\nabla_y \tilde{w}_v(y) = 2^{-k\alpha}\nabla_z W_k(2^k(y - p_v))$ yields on every shell $A_k$ (and overlapped shell $A_k \cup A_{k+1}$):
  $$
  |\nabla_y\tilde{w}_v(y)| \le C_6'\,\|g\|_{C_{\mathrm{pw}}^{1,\alpha}}\,|y - p_v|^\alpha, \qquad [\nabla_y\tilde{w}_v]_{C^{0,\alpha}(A_k \cup A_{k+1})} = [\nabla_z W_k]_{C^{0,\alpha}} \le C_6'\,\|g\|_{C_{\mathrm{pw}}^{1,\alpha}},
  $$
  with exact cancellation $2^{k(1+\alpha)} \cdot 2^{-k} \cdot 2^{-k\alpha} = 1$. To glue across arbitrary point pairs $y_1, y_2 \in \overline{\Omega}_f \cap B_{\rho_0/2}(p_v)$, set $r_i := |y_i - p_v|$ with $0 \le r_1 \le r_2 \le \rho_0/2$ (setting $\nabla\tilde{w}_v(p_v) := 0$ by continuity): if $r_2 \le 2r_1$ ($r_1 > 0$), then $y_1, y_2$ lie in a single overlapped shell $A_k \cup A_{k+1}$, so $|\nabla\tilde{w}_v(y_1) - \nabla\tilde{w}_v(y_2)| \le C_6'\|g\|_{C_{\mathrm{pw}}^{1,\alpha}}|y_1 - y_2|^\alpha$; if $r_2 > 2r_1$, then $|y_1 - y_2| \ge r_2 - r_1 > \frac{1}{2} r_2$, so
  $$
  |\nabla\tilde{w}_v(y_1) - \nabla\tilde{w}_v(y_2)| \le |\nabla\tilde{w}_v(y_1)| + |\nabla\tilde{w}_v(y_2)| \le C_6'\|g\|_{C_{\mathrm{pw}}^{1,\alpha}}(r_1^\alpha + r_2^\alpha) \le 2^{1+\alpha} C_6'\|g\|_{C_{\mathrm{pw}}^{1,\alpha}}|y_1 - y_2|^\alpha.
  $$
  Adding back the affine piece $L_v$ gives $\|\Psi_{P_f}\|_{C^{1,\alpha}(\overline{\Omega}_f \cap B_{\rho_0/2}(p_v))} \le C_7\|g\|_{C_{\mathrm{pw}}^{1,\alpha}}$ for each corner $p_v$. On the remaining vertex-free compact subdomain $\overline{\Omega}_f \setminus \bigcup_{v^*\in\mathcal{V}(f)} B_{\rho_0/4}(p_v)$, $\partial\Omega_f$ is smooth $C^{1,\beta}$ without corners, so the same divergence-form boundary Schauder estimate yields $\|\Psi_{P_f}\|_{C^{1,\alpha}(\overline{\Omega}_f \setminus \bigcup B_{\rho_0/4})} \le C_8\|g\|_{C_{\mathrm{pw}}^{1,\alpha}}$. Finite open-cover gluing across $\overline{\Omega}_f$ yields $\|\Psi_{P_f}\|_{C^{1,\alpha}(\overline{\Omega}_f)} \le C_{\mathrm{Sch}}\|g\|_{C_{\mathrm{pw}}^{1,\alpha}(\partial\Omega_f)}$.

**(2) Proof of the $H^{1/2}(\partial\Omega_f) \to H^1(\Omega_f)$ bound.** In frozen `S21` (`S21_gate20b_theorem20b_certificate.json`, `per_face_star_shaped_trace`), every projected domain $\Omega_f$ ($F_1, F_2, F_3$) is certified strictly star-shaped around an explicit interior point $y_{c,f} \in \Omega_f$ with support-function lower bound $(y - y_{c,f})\cdot\nu_{\partial\Omega_f}(y) \ge h_{\min,f} \ge 0.235985 > 0$ (`F1`: `0.291000`, `F2`: `0.235985`, `F3`: `0.327804`) and outer radius $r_{\max,f} \le 0.511331$ (`F1`: `0.447116`, `F2`: `0.385355`, `F3`: `0.511331`). Consequently, in polar coordinates around $y_{c,f}$, $\partial\Omega_f$ is the radial graph $r = R_f(\theta)$ of a strictly positive Lipschitz function $R_f : \mathbb{S}^1 \to [h_{\min,f}, r_{\max,f}]$ ($|R_f'(\theta)| \le R_f(\theta)\sqrt{(R_f(\theta)/h_{\min,f})^2 - 1} \le C_R$), so $\Upsilon_{\mathbb{D},f}(\rho\mathbf{e}_\theta) := y_{c,f} + \rho R_f(\theta)\mathbf{e}_\theta$ is an explicit **bi-Lipschitz homeomorphism** from the closed unit disk $\overline{\mathbb{D}}$ onto $\overline{\Omega}_f$. For any $g \in H^{1/2}(\partial\Omega_f)$, $h(\theta) := g(\Upsilon_{\mathbb{D},f}(\mathbf{e}_\theta)) \in H^{1/2}(\partial\mathbb{D})$ satisfies $\|h\|_{H^{1/2}(\partial\mathbb{D})} \le C_1\|g\|_{H^{1/2}(\partial\Omega_f)}$ by bi-Lipschitz invariance of the Gagliardo norm, and its Poisson harmonic extension $P[h](\rho\mathbf{e}_\theta) = \sum_{n\in\mathbb{Z}} \hat{h}_n \rho^{|n|} e^{in\theta}$ on $\mathbb{D}$ satisfies $\|P[h]\|_{L^2(\mathbb{D})}^2 + \|\nabla P[h]\|_{L^2(\mathbb{D})}^2 = \pi|\hat{h}_0|^2 + \pi\sum_{n\neq 0}\big(\frac{1}{|n|+1} + 2|n|\big)|\hat{h}_n|^2 \le C_2\|h\|_{H^{1/2}(\partial\mathbb{D})}^2$. Pushing forward $E_f := P[h]\circ\Upsilon_{\mathbb{D},f}^{-1} \in H^1(\Omega_f)$ produces an $H^1(\Omega_f)$ extension of $g$ with $\|E_f\|_{H^1(\Omega_f)} \le C_3\|g\|_{H^{1/2}(\partial\Omega_f)}$. By Dirichlet's principle, the harmonic extension $\Psi_{P_f}$ minimizes Dirichlet energy among all $H^1(\Omega_f)$ functions with trace $g$, so $\|\nabla\Psi_{P_f}\|_{L^2(\Omega_f)} \le \|\nabla E_f\|_{L^2(\Omega_f)} \le C_3\|g\|_{H^{1/2}(\partial\Omega_f)}$, and Poincaré's trace inequality $\|\Psi_{P_f}\|_{L^2(\Omega_f)} \le C_4\big(\|\nabla\Psi_{P_f}\|_{L^2(\Omega_f)} + \|g\|_{L^2(\partial\Omega_f)}\big)$ yields $\|\Psi_{P_f}\|_{H^1(\Omega_f)} \le C_{\mathrm{tr}}\|g\|_{H^{1/2}(\partial\Omega_f)}$. $\blacksquare$

---

## 5. Lemma C3: Nonlinear Stratified Gauge Slice via Banach Contraction & Scale-Exact $H^1$-Slave Bound

We now construct a canonical, symmetry-free, tangential-flow-invariant displacement vector field $\Psi = \Psi_\Sigma : \Sigma^* \to \mathbb{R}^3$ mapping $\Sigma^*$ bijectively onto any competitor $\Sigma \in \mathcal{C}_{\delta,\alpha}(\Sigma^*)$ while locking the full 2-skeleton norm $\sum_{f=1}^{54}\|\Psi\|_{H^1(f^*)}$ to its normal component $\varphi_\Psi := (\Psi\cdot\nu_f^*)_{f=1}^{54} \in \mathcal{H}^1_{\mathrm{coup}}(\Sigma^*)$.

For each triple edge $e \in \{1,\dots,92\}$ connecting reference vertices $v_-^*(e), v_+^*(e) \in \Sigma_T^*$, define the unit **reference chord vector**
$$
\mathbf{u}_e := \frac{v_+^*(e) - v_-^*(e)}{|v_+^*(e) - v_-^*(e)|} \in \mathbb{S}^2
$$
(computed in the lifted fundamental copy of $\overline{e^*}$ in $\mathbb{R}^3$), and along $\overline{e^*}$ with cyclically ordered incident faces $(f_1^*, f_2^*, f_3^*)$, define the $3\times 3$ matrix
$$
B_e^*(x) := \begin{pmatrix} (\nu_{f_1}^*(x))^\top \\ (\nu_{f_2}^*(x))^\top \\ \mathbf{u}_e^\top \end{pmatrix} \qquad (x \in \overline{e^*}).
$$
Since $\nu_{f_1}^*(x) \times \nu_{f_2}^*(x) = \pm \frac{\sqrt{3}}{2}\tau_{e^*}(x)$ along the $120^\circ$ junction $e^*$, `Gate S22-B2` certifies across all 92 edges:
$$
\tau_{e^*}(x)\cdot\mathbf{u}_e \ge c_{\mathrm{edge}} = 0.93602386 > 0.80, \qquad |\det B_e^*(x)| = \frac{\sqrt{3}}{2}\big(\tau_{e^*}(x)\cdot\mathbf{u}_e\big) \ge c_{\det} = 0.81062044 > 0.69 \qquad \forall\, x \in \overline{e^*}.
$$

### Statement of Lemma C3

> **Lemma C3 (Nonlinear Stratified Gauge Slice & Full 2-Skeleton $H^1$-Slave Bound).** *Fix $\alpha \in (0, \alpha_{\max})$. There exist constants $\delta_1 > 0$, $C_{\mathrm{slice}} > 0$, and $C_{\mathrm{slave}} > 0$ depending only on $(\Sigma^*, \alpha, r_0, \eta)$ such that for every competitor $\Sigma \in \mathcal{C}_{\delta,\alpha}(\Sigma^*)$ with $0 < \delta \le \delta_1$, there exists a **unique** coupled pair $(\mathbf{V}_\Sigma, \Psi_\Sigma)$ with $\mathbf{V}_\Sigma = (\mathbf{V}_{\Sigma,v^*})_{v^*\in\Sigma_T^*} \in \overline{B}_{R(\delta)}^{\mathcal{X}}(\mathbf{h})$ ($h_{v^*} := v - v^*$) and $\Psi = \Psi_\Sigma \in C^0(\Sigma^*; \mathbb{R}^3) \cap \bigoplus_{f=1}^{54} C^{1,\alpha}(\overline{f^*}; \mathbb{R}^3)$ satisfying the coupled stratified gauge-slice system:*
> 1. **Vertex Annular Fixed-Point Coupling:** *$\mathbf{W}(x) := \sum_{v^*\in\Sigma_T^*} \chi_0(|x - v^*|/r_0)\mathbf{V}_{\Sigma,v^*}(|x - v^*|)$ satisfies $\mathbf{V}_{\Sigma,v^*}(r) = \mathbf{V}_{v^*}[\varphi_\Psi](r)$ for all $r \in (0, r_0]$ and $v^* \in \Sigma_T^*$, where $\varphi_\Psi := (\Psi\cdot\nu_f^*)_{f=1}^{54}$.*
> 2. **Linear Edge-Chord Slice (`0` Macroscopic Neck Leak):** *For every edge $e \in \{1,\dots,92\}$ and every $x \in \overline{e^*}$, $x + \Psi(x) \in \overline{e}$ and*
>    $$
>    \big(x + \Psi(x)\big)\cdot\mathbf{u}_e = \big(x + \mathbf{W}(x)\big)\cdot\mathbf{u}_e,
>    $$
>    *so $\overline{e^*} \ni x \mapsto x + \Psi(x) \in \overline{e}$ is an orientation-preserving $C^{1,\alpha}$ diffeomorphism sending $v_\pm^*(e) \mapsto v_\pm(e)$ and satisfying $\Psi(x)\cdot\mathbf{u}_e \equiv 0$ outside $\bigcup_{v^*\in\Sigma_T^*} B_{r_0}(v^*)$.*
> 3. **2D Harmonic Face-Plane Diffeomorphism & Oblique Graph Lift:** *On each face $f \in \{1,\dots,54\}$ ($x = y + u_f^*(y)\mathbf{n}_f$, $y \in \overline{\Omega}_f$), decomposing $\Psi(y) = \Psi_{P_f}(y) + \Psi_{\mathbf{n}_f}(y)\mathbf{n}_f$ with $\Psi_{P_f}(y) \in P_f$, the tangential component satisfies*
>    $$
>    \Delta_y \Psi_{P_f} = 0 \quad \text{in } \Omega_f, \qquad \Psi_{P_f}\big|_{\partial\Omega_f} = \Pi_{P_f}\big(\Psi|_{\partial f^*}\big),
>    $$
>    *the map $\Theta_f(y) := y + \Psi_{P_f}(y)$ is an **orientation-preserving $C^{1,\alpha}$ diffeomorphism** from $\overline{\Omega}_f$ onto $\overline{\Omega_f(\Sigma)} = \overline{\Pi_{P_f}(f)}$, and the vertical component is given by the oblique graph lift*
>    $$
>    \Psi_{\mathbf{n}_f}(y) = u_f\big(y + \Psi_{P_f}(y)\big) - u_f^*(y) \qquad \forall\, y \in \overline{\Omega}_f,
>    $$
>    *so that $\overline{f^*} \ni x \mapsto x + \Psi(x) \in \overline{f}$ is an orientation-preserving $C^{1,\alpha}$ diffeomorphism for every $f \in \{1,\dots,54\}$ and $\Sigma^* \ni x \mapsto x + \Psi(x) \in \Sigma$ is a global homeomorphism satisfying $\max_{f=1,\dots,54}\|\Psi\|_{C^{1,\alpha}(\overline{f^*})} \le C_{\mathrm{slice}}\delta$.*
> 4. **Tangential-Flow Invariance & Continuous Translation Dependence:** *If $\Sigma = \Sigma^*$ (regardless of how $\Sigma^*$ is reparameterized tangentially on faces and edges!), the unique solution is $\Psi_{\Sigma^*} \equiv 0$ (`Gate S22-A4`). Moreover, for fixed $\Sigma \in \mathcal{C}_{\delta,\alpha}(\Sigma^*)$, the map $a \mapsto \Psi_{\Sigma - a} \in C^0(\Sigma^*; \mathbb{R}^3)$ is continuous on $\{|a| \le \rho\}$ whenever $\delta + C_{\mathrm{tr},0}\rho \le \delta_1$.*
> 5. **Full 2-Skeleton $H^1$-Slave Bound:** *The fixed-point field $\Psi = \Psi_\Sigma$ satisfies $\varphi_\Psi \in \mathcal{H}^1_{\mathrm{coup}}(\Sigma^*)$ and the scale-exact linear $H^1$-slave inequality*
>    $$
>    \sum_{f=1}^{54} \|\Psi\|_{H^1(f^*)} \le C_{\mathrm{slave}}\,\|\varphi_\Psi\|_{H^1(\Sigma^*)}.
>    $$

### Proof of Lemma C3

#### Step 1: Conical Banach Space $(\mathcal{X}_h, \|\cdot\|_{\mathcal{X}})$ and Forward Construction of $\Psi[\mathbf{V}]$

Given $\Sigma \in \mathcal{C}_{\delta,\alpha}(\Sigma^*)$, let $\mathbf{h} := (h_{v^*})_{v^*\in\Sigma_T^*}$ where $h_{v^*} := v - v^*$ ($\max_{v^*}|h_{v^*}| \le \delta$). Define the linear Banach space
$$
\mathcal{X}_0 := \left\{ \mathbf{U} = (\mathbf{U}_{v^*})_{v^*\in\Sigma_T^*} \in \prod_{v^*\in\Sigma_T^*} C^2((0, r_0]; \mathbb{R}^3) \;:\; \|\mathbf{U}\|_{\mathcal{X}} < \infty \right\},
$$
equipped with the weighted conical $C^2$ norm
$$
\|\mathbf{U}\|_{\mathcal{X}} := \max_{v^*\in\Sigma_T^*}\,\sup_{0 < r \le r_0} \Big( r^{-(1+\alpha)}|\mathbf{U}_{v^*}(r)| + r^{-\alpha}|\mathbf{U}_{v^*}'(r)| + r^{1-\alpha}|\mathbf{U}_{v^*}''(r)| \Big),
$$
and let $\mathcal{X}_h := \mathbf{h} + \mathcal{X}_0$ (identifying $\mathbf{h}$ with the constant radial profile $\mathbf{V}_{0,v^*}(r) \equiv h_{v^*}$), which is a complete metric space under $d_{\mathcal{X}}(\mathbf{V}^{(1)}, \mathbf{V}^{(2)}) := \|\mathbf{V}^{(1)} - \mathbf{V}^{(2)}\|_{\mathcal{X}}$. For any $\mathbf{V} = \mathbf{h} + \mathbf{U} \in \mathcal{X}_h$, define $\mathbf{W}[\mathbf{V}](x) := \sum_{v^*\in\Sigma_T^*}\chi_0(|x - v^*|/r_0)\mathbf{V}_{v^*}(|x - v^*|)$. By the exact calculation at the end of Lemma C1(3), $\mathbf{W}[\mathbf{V}] \in C^{1,\alpha}(\mathbb{T}^3; \mathbb{R}^3)$ satisfies $\mathbf{W}[\mathbf{V}](v^*) = h_{v^*}$, $\nabla\mathbf{W}[\mathbf{V}](v^*) = 0$,
$$
\|\mathbf{W}[\mathbf{V}]\|_{C^{1,\alpha}(\mathbb{T}^3)} \le C_{\mathrm{emb}}\big(\delta + \|\mathbf{U}\|_{\mathcal{X}}\big), \qquad \text{and} \qquad \big|\mathbf{W}[\mathbf{V}^{(1)}](x) - \mathbf{W}[\mathbf{V}^{(2)}](x)\big| \le \|\mathbf{V}^{(1)} - \mathbf{V}^{(2)}\|_{\mathcal{X}}\,|x - v^*|^{1+\alpha} \quad \text{on } B_{r_0}(v^*).
$$

Assume $\delta \le \delta_1'$ and $\mathbf{V} \in \overline{B}_R^{\mathcal{X}}(\mathbf{h}) := \{\mathbf{h} + \mathbf{U} : \|\mathbf{U}\|_{\mathcal{X}} \le R\}$ with $\delta + R$ sufficiently small (specifically $C_{\mathrm{emb}}(\delta + R) \le \frac{1}{8}$ and $\delta \le \frac{1}{8}$). We construct $\Psi = \Psi[\mathbf{V}]$ uniquely through three deterministic layers:

1. **Layer (i) — Edge determination via linear chord slice:** Fix any edge $e \in \{1,\dots,92\}$ with reference arclength curve $\gamma_e^* : [0, L_e^*] \to \overline{e^*}$ and competitor curve $\gamma_e : [0, L_e^*] \to \overline{e}$. Define the scalar chord projection $\sigma_e(\tau) := \gamma_e(\tau)\cdot\mathbf{u}_e$ for $\tau \in [0, L_e^*]$. Since $\|\gamma_e - \gamma_e^*\|_{C^{1,\alpha}([0, L_e^*])} \le \delta$ and $\frac{d}{d\tau}(\gamma_e^*(\tau)\cdot\mathbf{u}_e) = \tau_{e^*}(\gamma_e^*(\tau))\cdot\mathbf{u}_e \ge c_{\mathrm{edge}} \ge 0.936023$, we have
   $$
   \sigma_e'(\tau) = \dot{\gamma}_e^*(\tau)\cdot\mathbf{u}_e + \big(\dot{\gamma}_e(\tau) - \dot{\gamma}_e^*(\tau)\big)\cdot\mathbf{u}_e \ge c_{\mathrm{edge}} - \delta > 0.80 > 0 \qquad \forall\, \tau \in [0, L_e^*].
   $$
   Hence $\sigma_e : [0, L_e^*] \to [v_-(e)\cdot\mathbf{u}_e,\, v_+(e)\cdot\mathbf{u}_e]$ is a strictly increasing $C^{1,\alpha}$ diffeomorphism, with $C^{1,\alpha}$ inverse $\sigma_e^{-1}$ satisfying $\|\Gamma_e\|_{C^{1,\alpha}} \le C_e$ where $\Gamma_e(\xi) := \gamma_e(\sigma_e^{-1}(\xi))$. Meanwhile, along $\overline{e^*}$, define $\xi_{\mathbf{W}}(s) := \big(\gamma_e^*(s) + \mathbf{W}(\gamma_e^*(s))\big)\cdot\mathbf{u}_e$ ($s \in [0, L_e^*]$). Because $\mathbf{W}(v_\pm^*(e)) = v_\pm(e) - v_\pm^*(e)$, we have $\xi_{\mathbf{W}}(0) = v_-(e)\cdot\mathbf{u}_e = \sigma_e(0)$, $\xi_{\mathbf{W}}(L_e^*) = v_+(e)\cdot\mathbf{u}_e = \sigma_e(L_e^*)$, and
   $$
   \xi_{\mathbf{W}}'(s) = \tau_{e^*}(\gamma_e^*(s))\cdot\mathbf{u}_e + \big(D\mathbf{W}(\gamma_e^*(s))\dot{\gamma}_e^*(s)\big)\cdot\mathbf{u}_e \ge c_{\mathrm{edge}} - C_{\mathrm{emb}}(\delta + R) > 0.80 > 0.
   $$
   Thus $\xi_{\mathbf{W}}([0, L_e^*]) = [\sigma_e(0), \sigma_e(L_e^*)]$ and there is a **unique** point $x + \Psi_e(x) \in \overline{e}$ ($x = \gamma_e^*(s)$) satisfying $(x + \Psi_e(x))\cdot\mathbf{u}_e = (x + \mathbf{W}(x))\cdot\mathbf{u}_e$, given explicitly by
   $$
   \Psi_e\big(\gamma_e^*(s)\big) := \Gamma_e\big(\xi_{\mathbf{W}}(s)\big) - \gamma_e^*(s) \in C^{1,\alpha}([0, L_e^*]; \mathbb{R}^3).
   $$
   To prove $\|\Psi_e\|_{C^{1,\alpha}(\overline{e^*})} \le C_{\mathrm{edge},1}(\delta + R)$ **linearly** in $(\delta + R)$ without differentiating $\gamma_e$ twice, let $\tau_{\mathbf{W}}(s) := \sigma_e^{-1}(\xi_{\mathbf{W}}(s)) \in [0, L_e^*]$ and write $\gamma_e(\tau) = \gamma_e^*(\tau) + \eta_e(\tau)$ where $\|\eta_e\|_{C^{1,\alpha}([0, L_e^*])} \le \delta$. Since $\sigma_e(\tau_{\mathbf{W}}(s)) - \sigma_e(s) = \big(\mathbf{W}(\gamma_e^*(s)) - \eta_e(s)\big)\cdot\mathbf{u}_e$ vanishes at $s = 0$ and $s = L_e^*$ (because $\mathbf{W}(v_\pm^*) = \eta_e|_{\{0, L_e^*\}}$) and has Lipschitz constant $\le C(\delta + R)$, $\sigma_e' \ge 0.80$ yields $|\tau_{\mathbf{W}}(s) - s| \le C(\delta + R)\min(s, L_e^* - s)$ for all $s \in [0, L_e^*]$, as well as $\operatorname{Lip}(\tau_{\mathbf{W}}) \le 2$. Differentiating $\Psi_e(\gamma_e^*(s)) = \gamma_e(\tau_{\mathbf{W}}(s)) - \gamma_e^*(s)$ gives
   $$
   \frac{d}{ds}\Psi_e(\gamma_e^*(s)) = d_*(s)\,\tau_{\mathbf{W}}'(s) + \dot{\eta}_e(\tau_{\mathbf{W}}(s))\,\tau_{\mathbf{W}}'(s) + \dot{\gamma}_e^*(s)\big(\tau_{\mathbf{W}}'(s) - 1\big), \qquad d_*(s) := \dot{\gamma}_e^*(\tau_{\mathbf{W}}(s)) - \dot{\gamma}_e^*(s),
   $$
   where $\tau_{\mathbf{W}}'(s) - 1 = \big(\sigma_e'(\tau_{\mathbf{W}}(s))\big)^{-1}\big[(D\mathbf{W}(\gamma_e^*(s))\dot{\gamma}_e^*(s))\cdot\mathbf{u}_e - d_*(s)\cdot\mathbf{u}_e - \dot{\eta}_e(\tau_{\mathbf{W}}(s))\cdot\mathbf{u}_e\big]$. Because $\|\dot{\eta}_e\|_{C^{0,\alpha}} \le \delta$ and $\operatorname{Lip}(\tau_{\mathbf{W}}) \le 2$, $\|\dot{\eta}_e \circ \tau_{\mathbf{W}}\|_{C^{0,\alpha}} \le 2\delta$. Meanwhile, away from the endpoints ($s \in [r_0/4, L_e^* - r_0/4]$), $\gamma_e^* \in C^\infty$ implies $\|d_*\|_{C^{0,\alpha}} \le C(\delta + R)$; near $s = 0$ ($s \in (0, r_0/2]$), $|\tau_{\mathbf{W}}(s) - s| \le C(\delta + R)s \le \frac{1}{2}s$ keeps the segment between $s$ and $\tau_{\mathbf{W}}(s)$ inside $[s/2, 3s/2]$ where $|\ddot{\gamma}_e^*(\tau)| \le C\tau^{\beta - 1}$ and $|d^3\gamma_e^*/d\tau^3| \le C\tau^{\beta - 2}$ (Lemma 1.1), giving $|d_*(s)| \le C(\delta + R)s^\beta$ and $|d_*'(s)| \le C(\delta + R)s^{\beta - 1} \le C(\delta + R)r_0^{\beta - \alpha} s^{\alpha - 1}$ (once $|\tau_{\mathbf{W}}'(s) - 1| \le C(\delta + R)$ is first read off from the $C^0$ bound on $d_*$). Dyadic integration therefore yields $\|d_*\|_{C^{0,\alpha}([0, L_e^*])} \le C(\delta + R)$, hence $\|\tau_{\mathbf{W}}' - 1\|_{C^{0,\alpha}([0, L_e^*])} \le C(\delta + R)$ and $\|\Psi_e\|_{C^{1,\alpha}(\overline{e^*})} \le C_{\mathrm{edge},1}(\delta + R)$.

2. **Layer (ii) — Flat 2D harmonic extension & Brouwer degree diffeomorphism proof:** On each face $f \in \{1,\dots,54\}$, let $g_f := \Pi_{P_f}(\Psi|_{\partial f^*}) \in C_{\mathrm{pw}}^{1,\alpha}(\partial\Omega_f; P_f)$ be the projected boundary trace assembled from Layer (i) (continuous at every corner $p_v = \Pi_{P_f}(v^*)$ where $g_f(p_v) = \Pi_{P_f}(v - v^*)$), satisfying $\|g_f\|_{C_{\mathrm{pw}}^{1,\alpha}(\partial\Omega_f)} \le C_{\mathrm{edge},1}(\delta + R)$. By **Lemma C2(1)**, the unique harmonic extension $\Psi_{P_f}$ ($\Delta_y \Psi_{P_f} = 0$ in $\Omega_f$, $\Psi_{P_f}|_{\partial\Omega_f} = g_f$) satisfies
   $$
   \|\Psi_{P_f}\|_{C^{1,\alpha}(\overline{\Omega}_f)} \le C_{\mathrm{Sch}}\,C_{\mathrm{edge},1}(\delta + R).
   $$
   We now prove rigorously by **2D topological degree** that $\Theta_f(y) := y + \Psi_{P_f}(y)$ is an orientation-preserving $C^{1,\alpha}$ diffeomorphism from $\overline{\Omega}_f$ onto $\overline{\Omega_f(\Sigma)} = \overline{\Pi_{P_f}(f)}$:
   - *Strict Jacobian positivity:* Choosing $\delta_1'$ and $R$ small enough that $C_{\mathrm{Sch}} C_{\mathrm{edge},1}(\delta + R) \le \frac{1}{4}$, we have $\|D\Psi_{P_f}\|_{L^\infty(\overline{\Omega}_f)} \le \frac{1}{4}$, so $\det D\Theta_f(y) = \det\big(I_2 + D\Psi_{P_f}(y)\big) \ge (1 - \frac{1}{4})^2 = \frac{9}{16} > 0$ at every $y \in \overline{\Omega}_f$. In particular, $\Theta_f|_{\Omega_f} : \Omega_f \to P_f$ is a local $C^{1,\alpha}$ diffeomorphism (hence an open map) and every point $q \in P_f \setminus \Theta_f(\partial\Omega_f)$ is a regular value of $\Theta_f$.
   - *Boundary Jordan homeomorphism:* By Layer (i), $x \mapsto x + \Psi_e(x)$ maps each edge $\overline{e^*}$ of $\partial f^*$ homeomorphically (preserving edge orientation) onto the corresponding edge $\overline{e}$ of $\partial f$, gluing bijectively at the corners $v^* \mapsto v$ to form an orientation-preserving homeomorphism $\partial f^* \to \partial f$. By Definition 2.1(3), $\Pi_{P_f}|_{\overline{f}} : \overline{f} \to \overline{\Omega_f(\Sigma)}$ is a homeomorphism mapping $\partial f$ onto the simple closed Jordan curve $\partial\Omega_f(\Sigma) \subset P_f$. Since $\Theta_f(y) = \Pi_{P_f}(y + u_f^*(y)\mathbf{n}_f + \Psi_e(y + u_f^*(y)\mathbf{n}_f))$ on $\partial\Omega_f$, $\Theta_f|_{\partial\Omega_f} : \partial\Omega_f \to \partial\Omega_f(\Sigma)$ is an orientation-preserving homeomorphism of simple closed Jordan curves (preserving counterclockwise orientation in $P_f$ by continuity from $\delta = R = 0$).
   - *Global bijectivity via Brouwer degree:* For every $q \in P_f \setminus \partial\Omega_f(\Sigma) = P_f \setminus \Theta_f(\partial\Omega_f)$, boundary determination of the Brouwer degree gives $\operatorname{deg}(\Theta_f, \Omega_f, q) = W(\Theta_f|_{\partial\Omega_f}, q) = W(\mathrm{Id}_{\partial\Omega_f(\Sigma)}, q)$, which equals $+1$ for $q \in \operatorname{int}(\Omega_f(\Sigma))$ and $0$ for $q \in P_f \setminus \overline{\Omega_f(\Sigma)}$. Since $\det D\Theta_f(y) > 0$ everywhere on $\Omega_f$, the regular-value degree formula yields
     $$
     \#\big(\Theta_f^{-1}(q) \cap \Omega_f\big) = \sum_{y \in \Theta_f^{-1}(q)\cap\Omega_f} \operatorname{sgn}\det D\Theta_f(y) = \operatorname{deg}(\Theta_f, \Omega_f, q) = \begin{cases} 1, & q \in \operatorname{int}(\Omega_f(\Sigma)), \\ 0, & q \in P_f \setminus \overline{\Omega_f(\Sigma)}. \end{cases}
     $$
     Because $\Theta_f(\Omega_f)$ is open in $P_f$, it cannot intersect $\partial\Omega_f(\Sigma)$ without intersecting $P_f \setminus \overline{\Omega_f(\Sigma)}$; hence $\Theta_f(\Omega_f) = \operatorname{int}(\Omega_f(\Sigma))$ and $\Theta_f|_{\Omega_f} : \Omega_f \to \operatorname{int}(\Omega_f(\Sigma))$ is a bijection. Together with bijectivity of $\Theta_f|_{\partial\Omega_f} : \partial\Omega_f \to \partial\Omega_f(\Sigma)$ and compactness of $\overline{\Omega}_f$, $\Theta_f : \overline{\Omega}_f \to \overline{\Omega_f(\Sigma)}$ is a homeomorphism whose inverse satisfies $D(\Theta_f^{-1})(z) = (D\Theta_f(\Theta_f^{-1}(z)))^{-1} \in C^{0,\alpha}(\overline{\Omega_f(\Sigma)})$, proving $\Theta_f$ is an orientation-preserving $C^{1,\alpha}$ diffeomorphism.

3. **Layer (iii) — Oblique graph lift & shifted-vertex $C^{1,\alpha}$ bound:** Because $\Theta_f(\overline{\Omega}_f) = \overline{\Omega_f(\Sigma)} = \operatorname{dom}(u_f)$, the vertical displacement
   $$
   \Psi_{\mathbf{n}_f}(y) := u_f\big(y + \Psi_{P_f}(y)\big) - u_f^*(y) \qquad (y \in \overline{\Omega}_f)
   $$
   is well-defined on all of $\overline{\Omega}_f$, maps every $x = y + u_f^*(y)\mathbf{n}_f \in \overline{f^*}$ to $x + \Psi(x) = \Theta_f(y) + u_f(\Theta_f(y))\mathbf{n}_f \in \overline{f}$, and agrees with $\Psi_e(x)\cdot\mathbf{n}_f$ on $\partial\Omega_f$ because $x + \Psi_e(x) \in \partial f \subset \overline{f}$ lies on the graph of $u_f$ over $\Theta_f(y)$. To bound $\|\Psi_{\mathbf{n}_f}\|_{C^{1,\alpha}(\overline{\Omega}_f)}$ linearly in $(\delta + R)$ without corner blowup, split at $w(y) := y + \Psi_{P_f}(y)$:
   $$
   \Psi_{\mathbf{n}_f}(y) = \underbrace{\big(u_f(w(y)) - u_{f,\mathbf{v}}^*(w(y))\big)}_{\delta u_f(w(y))} + \big(u_{f,\mathbf{v}}^*(w(y)) - u_f^*(y)\big).
   $$
   For the first term, Definition 2.1(4) gives $\|\delta u_f\|_{C^{1,\alpha}(\overline{\Omega_f(\Sigma)})} \le \delta$, and since $\|w\|_{C^{1,\alpha}(\overline{\Omega}_f)} \le C$, $\|\delta u_f \circ w\|_{C^{1,\alpha}(\overline{\Omega}_f)} \le C'\delta$. For the second term, away from the corner balls ($y \in \overline{\Omega}_f \setminus \bigcup_{v^*\in\mathcal{V}(f)} B_{r_0/2}(y_{v^*})$), $u_{f,\mathbf{v}}^*(w(y))$ and $u_f^*(y)$ lie in the smooth $C^3$ region ($\chi_{f,v^*} \in C^\infty$, $\widehat{u}_{f,v^*}^* \in C^3$ for $|z - y_{v^*}| \ge r_0/4$), giving $C^{1,\alpha}$ norm $\le C(\delta + R)$. On each corner region $y \in \overline{\Omega}_f \cap B_{3r_0/4}(y_{v^*})$, we have $|w(y) - y_{v^*}| < r_0$, so $\chi_{f,v^*}(w(y)) = 1$ and $u_{f,\mathbf{v}}^*(w(y)) = \widehat{u}_{f,v^*}^*(\tilde{w}(y))$ where
   $$
   \tilde{w}(y) := w(y) - (y_v - y_{v^*}) = y + \big(\Psi_{P_f}(y) - \Psi_{P_f}(y_{v^*})\big), \qquad \tilde{w}(y_{v^*}) = y_{v^*}.
   $$
   Because $\tilde{w}(y_{v^*}) = y_{v^*}$ and $\|\Psi_{P_f}\|_{C^{1,\alpha}(\overline{\Omega}_f)} \le C(\delta + R)$, we have $|\tilde{w}(y) - y| \le C(\delta + R)|y - y_{v^*}| \le \frac{1}{4}|y - y_{v^*}|$. Hence the segment from $y$ to $\tilde{w}(y)$ stays at distance $\ge \frac{3}{4}|y - y_{v^*}|$ from $y_{v^*}$, where $|D^2\widehat{u}_{f,v^*}^*(z)| \le C_u |z - y_{v^*}|^{\beta - 1}$ and $|D^3\widehat{u}_{f,v^*}^*(z)| \le C_{u,1}|z - y_{v^*}|^{\beta - 2}$ by our conically scaled $C^3$-weighted construction in Section 2. Writing $q(y) := \widehat{u}_{f,v^*}^*(\tilde{w}(y)) - u_f^*(y)$ gives $\nabla q(y) = (D\Psi_{P_f}(y))^\top\nabla\widehat{u}_{f,v^*}^*(\tilde{w}(y)) + H(y)$ where $H(y) := \nabla\widehat{u}_{f,v^*}^*(\tilde{w}(y)) - \nabla u_f^*(y)$. The first summand is a product of $D\Psi_{P_f}$ ($\|D\Psi_{P_f}\|_{C^{0,\alpha}} \le C(\delta + R)$) and $\nabla\widehat{u}_{f,v^*}^*\circ\tilde{w} \in C^{0,\beta} \subset C^{0,\alpha}$ (norm $\le C$). For $H(y)$, the Fundamental Theorem of Calculus gives $|H(y)| = \big|\int_0^1 D^2\widehat{u}_{f,v^*}^*(y + t(\tilde{w}(y) - y))(\tilde{w}(y) - y)\,dt\big| \le C'(\delta + R)|y - y_{v^*}|^\beta$. For any pair $y_1, y_2 \in \overline{\Omega}_f \cap B_{3r_0/4}(y_{v^*})$ with $r_1 = |y_1 - y_{v^*}| \le r_2 = |y_2 - y_{v^*}|$: if $r_2 > 2 r_1$, then $|y_1 - y_2| > \frac{1}{2}r_2$ and $|H(y_1) - H(y_2)| \le 2C'(\delta + R)r_2^\beta \le 2^{1+\beta}C'(\delta + R)|y_1 - y_2|^\beta$; if $r_2 \le 2r_1$ ($r_1 > 0$), setting $z_k(t) := y_k + t(\tilde{w}(y_k) - y_k)$ ($|z_k(t) - y_{v^*}| \ge \frac{3}{4}r_1$, $|z_1(t) - z_2(t)| \le 2|y_1 - y_2|$) gives
   $$
   \begin{aligned}
   |H(y_1) - H(y_2)| &\le \int_0^1 \Big(|D^2\widehat{u}_{f,v^*}^*(z_1(t))|\,\big|\Psi_{P_f}(y_1) - \Psi_{P_f}(y_2)\big| + \big|D^2\widehat{u}_{f,v^*}^*(z_1(t)) - D^2\widehat{u}_{f,v^*}^*(z_2(t))\big|\,|\tilde{w}(y_2) - y_2|\Big)\,dt \\
   &\le C''(\delta + R)\big(r_1^{\beta - 1}|y_1 - y_2| + r_1^{\beta - 2}|y_1 - y_2|\cdot r_1\big) \le C'''(\delta + R)|y_1 - y_2|^\beta \le C''''(\delta + R)|y_1 - y_2|^\alpha,
   \end{aligned}
   $$
   where $|D^2\widehat{u}_{f,v^*}^*(z_1(t)) - D^2\widehat{u}_{f,v^*}^*(z_2(t))| \le C r_1^{\beta - 2}|y_1 - y_2|$ is obtained by integrating $|D^3\widehat{u}_{f,v^*}^*| \le C_{u,1}|z - y_{v^*}|^{\beta - 2}$ along a piecewise-$C^1$ circular-arc-plus-radial detour in $P_f \setminus B_{r_1/2}(y_{v^*})$ of length $\le \pi|z_1(t) - z_2(t)|$ (which never approaches $y_{v^*}$ closer than $r_1/2$), and using $|y_1 - y_2| \le 3 r_1 \implies r_1^{\beta - 1}|y_1 - y_2| \le 3^{1-\beta}|y_1 - y_2|^\beta$. Thus $\|H\|_{C^{0,\alpha}(\overline{\Omega}_f \cap B_{3r_0/4}(y_{v^*}))} \le C(\delta + R)$, and consequently $\|\Psi[\mathbf{V}]\|_{C^{1,\alpha}(\overline{f^*})} \le C_*\big(\delta + R\big)$ for every $f \in \{1,\dots,54\}$ (taking $C_* \ge 1$).

#### Step 2: Self-Map Bound and Strict $O(\delta)$ Contraction of $\mathcal{T}(\mathbf{V}) := \big(\mathbf{V}_{v^*}[\varphi_{\Psi[\mathbf{V}]}]\big)_{v^*\in\Sigma_T^*}$

Define the operator $\mathcal{T} : \overline{B}_R^{\mathcal{X}}(\mathbf{h}) \to \mathcal{X}_h$ by $(\mathcal{T}(\mathbf{V}))_{v^*}(r) := \mathbf{V}_{v^*}[\varphi_{\Psi[\mathbf{V}]}](r)$ ($0 < r \le r_0$).

1. **Initial displacement bound at the center $\mathbf{V}_0 = \mathbf{h}$:** For $\mathbf{V}_0 = \mathbf{h}$ ($\|\mathbf{V}_0 - \mathbf{h}\|_{\mathcal{X}} = 0$), Step 1 gives $\Psi^{(0)} := \Psi[\mathbf{h}]$ with $\Psi^{(0)}(v^*) = h_{v^*}$ and $\max_f \|\Psi^{(0)}\|_{C^{1,\alpha}(\overline{f^*})} \le C_* \delta$ (so $M_{\Psi^{(0)}} := \max_{f\in\mathcal{F}(v^*)}\|\Psi^{(0)} - h_{v^*}\|_{C^{1,\alpha}(\overline{f^*}\cap B_{2r_0}(v^*))} \le 2 C_* \delta$ directly from the global face norm on $\overline{f^*} \supset \overline{f^*}\cap B_{2r_0}(v^*)$). Applying **Lemma C1(3)** to $\Psi^{(0)}$ directly yields $\mathcal{T}(\mathbf{h}) \in \mathcal{X}_h$ and
   $$
   \|\mathcal{T}(\mathbf{h}) - \mathbf{h}\|_{\mathcal{X}} \le 3 C_1 (2 C_* \delta) =: C_{\mathrm{init}}\,\delta.
   $$
2. **Contraction bound (using ZERO second derivatives of competitor $\gamma_e$ or $u_f$):** Let $\mathbf{V}^{(1)}, \mathbf{V}^{(2)} \in \overline{B}_R^{\mathcal{X}}(\mathbf{h})$, set $M := \|\mathbf{V}^{(1)} - \mathbf{V}^{(2)}\|_{\mathcal{X}}$, and write $\Psi^{(k)} := \Psi[\mathbf{V}^{(k)}]$, $\Delta\Psi := \Psi^{(1)} - \Psi^{(2)}$, $\Delta\varphi_f := \Delta\Psi \cdot \nu_f^*$.
   - *Pointwise $C^0$ bound on $\Delta\Psi_{P_f}$ via maximum principle + corner barrier:* Along every edge $e^*$, since $\|\dot{\gamma}_e\|_{L^\infty} \le 1 + \delta$ and $\sigma_e' \ge 0.80$, we have $\|\Gamma_e'\|_{L^\infty} \le (1 + \delta)/0.80 \le 2$; applying the 1-derivative Mean Value Theorem to $\Gamma_e \in C^{1,\alpha}$ between $\xi_{\mathbf{W}^{(1)}}(s)$ and $\xi_{\mathbf{W}^{(2)}}(s)$ gives
     $$
     \big|\Delta\Psi_e(\gamma_e^*(s))\big| = \big|\Gamma_e(\xi_{\mathbf{W}^{(1)}}(s)) - \Gamma_e(\xi_{\mathbf{W}^{(2)}}(s))\big| \le \|\Gamma_e'\|_{L^\infty}\,\big|(\mathbf{W}^{(1)}(\gamma_e^*(s)) - \mathbf{W}^{(2)}(\gamma_e^*(s)))\cdot\mathbf{u}_e\big| \le \frac{1 + \delta}{0.80}\,\big|\Delta\mathbf{W}(\gamma_e^*(s))\big|.
     $$
     Since $\Delta\mathbf{W}(x) = 0$ outside $\bigcup_{v^*\in\Sigma_T^*} B_{r_0}(v^*)$ and $|\Delta\mathbf{W}(x)| \le M|x - v^*|^{1+\alpha} \le C M |y - y_{v^*}|^{1+\alpha}$ on $B_{r_0}(v^*)$, the harmonic difference $\Delta\Psi_{P_f} = \Psi_{P_f}^{(1)} - \Psi_{P_f}^{(2)}$ ($\Delta_y(\Delta\Psi_{P_f}) = 0$ in $\Omega_f$) satisfies $|\Delta\Psi_{P_f}(y)| \le C' M \min\big(r_0^{1+\alpha}, \operatorname{dist}(y, \Pi_{P_f}(\Sigma_T^*))^{1+\alpha}\big)$ on $\partial\Omega_f$, hence on **all of $\overline{\Omega}_f$** by the $C^0$ barrier statement in **Lemma C2(1)**:
     $$
     \big|\Delta\Psi_{P_f}(y)\big| \le C_0\,M\,|y - y_{v^*}|^{1+\alpha} \qquad \forall\, y \in \overline{\Omega}_f \cap B_{2r_0}(y_{v^*}).
     $$
   - *Exact first-order tangential cancellation in $\Delta\varphi_f(y)$:* Fix $y \in \overline{\Omega}_f \cap B_{2r_0}(y_{v^*})$ and set $w_k(y) := y + \Psi_{P_f}^{(k)}(y) \in \overline{\Omega_f(\Sigma)}$ ($k = 1, 2$). Because the competitor boundary curves satisfy $\|\gamma_e - \gamma_e^*\|_{C^{1,\alpha}} \le \delta$, each interior corner angle of the $C^{1,\alpha}$ curved polygon $\Omega_f(\Sigma)$ satisfies $\omega_{f,v}(\Sigma) \le \omega_{f,v^*}(\Sigma^*) + O(\delta) < 120^\circ$ (for $\delta_1'$ small enough, using $\max \omega_{f,v^*}(\Sigma^*) \le 109.61^\circ$ from `Gate S22-B1`), so $w_1(y)$ and $w_2(y)$ can be joined inside $\overline{\Omega_f(\Sigma)} \cap B_{5r_0/2}(y_{v^*})$ by a quasi-convex piecewise-segment path of length $\le C_{\mathrm{qc}}|w_1(y) - w_2(y)| = C_{\mathrm{qc}}|\Delta\Psi_{P_f}(y)|$ (for a uniform constant $C_{\mathrm{qc}} \ge 1$ depending only on the corner angle bound $< 120^\circ$, choosing $\delta_1'$ small enough that $C_{\mathrm{Sch}} C_{\mathrm{edge},1}(\delta + R) + C_{\mathrm{qc}} C_0 (2R)(2r_0)^{1+\alpha} \le r_0 / 4$ so both endpoints and the entire joining path remain strictly inside $B_{5r_0/2}(y_{v^*})$ where $\chi_{f,v^*} \equiv 1$). By the Fundamental Theorem of Calculus along this path (requiring **only** $\nabla u_f \in C^0$) and $\nu_f^*(y) = (1 + |\nabla u_f^*(y)|^2)^{-1/2}(-\nabla u_f^*(y) + \mathbf{n}_f)$:
     $$
     \begin{aligned}
     \sqrt{1 + |\nabla u_f^*(y)|^2}\;\Delta\varphi_f(y) &= -\nabla u_f^*(y)\cdot\Delta\Psi_{P_f}(y) + \big(u_f(w_1(y)) - u_f(w_2(y))\big) \\
     &= \int_{\gamma_{w_2 \to w_1}} \big(\nabla u_f(z) - \nabla u_f^*(y)\big)\cdot dz.
     \end{aligned}
     $$
     For every point $z \in B_{5r_0/2}(y_{v^*})$ on this path between $w_1(y)$ and $w_2(y)$, we have $\chi_{f,v^*}(z) = 1$, so $u_{f,\mathbf{v}}^*(z) = \widehat{u}_{f,v^*}^*(\tilde{z})$ where $\tilde{z} := z - (y_v - y_{v^*})$. Since $\Psi_{P_f}^{(k)}(y_{v^*}) = y_v - y_{v^*}$ and $\|\Psi_{P_f}^{(k)}\|_{C^1} \le C(\delta + R)$, we have $|\tilde{z} - y| \le \max_{k=1,2}|\Psi_{P_f}^{(k)}(y) - \Psi_{P_f}^{(k)}(y_{v^*})| + C_{\mathrm{qc}}|\Delta\Psi_{P_f}(y)| \le C(\delta + R)|y - y_{v^*}| \le \frac{1}{4}|y - y_{v^*}|$. Therefore
     $$
     \big|\nabla u_f(z) - \nabla u_f^*(y)\big| \le \big|\nabla u_f(z) - \nabla u_{f,\mathbf{v}}^*(z)\big| + \big|\nabla\widehat{u}_{f,v^*}^*(\tilde{z}) - \nabla u_f^*(y)\big|
     \le \delta + C_u\left(\frac{3}{4}|y - y_{v^*}|\right)^{\beta - 1} \cdot C(\delta + R)|y - y_{v^*}| \le C_1(\delta + R).
     $$
     Multiplying by the path length $\le C_{\mathrm{qc}}|\Delta\Psi_{P_f}(y)| \le C_{\mathrm{qc}} C_0 M |y - y_{v^*}|^{1+\alpha}$ proves the **shifted-vertex pointwise normal difference estimate**:
     $$
     \big|\Delta\varphi_f(x)\big| \le C_2\big(\delta + R\big)\,M\,|x - v^*|^{1+\alpha} \qquad \forall\, x \in \overline{f^*} \cap B_{2r_0}(v^*),\;\forall\, f \in \mathcal{F}(v^*).
     $$
   - *Closing the contraction in $\|\cdot\|_{\mathcal{X}}$:* For every $r \in (0, r_0]$, $\operatorname{supp}\tilde{\eta}(\cdot/r) \subset (r/2, 2r) \subset (0, 2r_0]$, and $\Delta\mathbf{U}(r) := (\mathcal{T}(\mathbf{V}^{(1)}) - \mathcal{T}(\mathbf{V}^{(2)}))_{v^*}(r) = G_{v^*}(r)^{-1}\mathbf{R}_{v^*}[\Delta\varphi](r)$ has all $r$-derivatives acting strictly on $K(s, r) = r^{-2}\tilde{\eta}(s/r)$ ($s = |x - v^*|$). Inserting $|\Delta\varphi_f(x)| \le C_2(\delta + R) M |x - v^*|^{1+\alpha}$ for all $|x - v^*| \le 2r_0$ directly into $G_{v^*}(r)\Delta\mathbf{U}(r) = \mathbf{R}_{v^*}[\Delta\varphi](r)$ gives $|\mathbf{R}_{v^*}[\Delta\varphi](r)| \le C_3(\delta + R) M r^{1+\alpha}$, $|\mathbf{R}_{v^*}'[\Delta\varphi](r)| \le C_3(\delta + R) M r^\alpha$, and $|\mathbf{R}_{v^*}''[\Delta\varphi](r)| \le C_3(\delta + R) M r^{\alpha - 1}$, whence
     $$
     \big\|\mathcal{T}(\mathbf{V}^{(1)}) - \mathcal{T}(\mathbf{V}^{(2)})\big\|_{\mathcal{X}} \le C_{\mathrm{lip}}\big(\delta + R\big)\,\|\mathbf{V}^{(1)} - \mathbf{V}^{(2)}\|_{\mathcal{X}}.
     $$
3. **Non-circular radius choice & Banach fixed point:** Set $R(\delta) := 2 C_{\mathrm{init}}\delta$, and choose $\delta_1 \in (0, \delta_1']$ small enough that $C_{\mathrm{lip}}(1 + 2 C_{\mathrm{init}})\delta_1 \le \frac{1}{2}$. Then for all $\delta \in (0, \delta_1]$, $\mathcal{T}$ is a $\frac{1}{2}$-contraction on $\overline{B}_{R(\delta)}^{\mathcal{X}}(\mathbf{h})$ and maps $\overline{B}_{R(\delta)}^{\mathcal{X}}(\mathbf{h})$ into itself because for every $\mathbf{V} \in \overline{B}_{R(\delta)}^{\mathcal{X}}(\mathbf{h})$:
   $$
   \|\mathcal{T}(\mathbf{V}) - \mathbf{h}\|_{\mathcal{X}} \le \|\mathcal{T}(\mathbf{V}) - \mathcal{T}(\mathbf{h})\|_{\mathcal{X}} + \|\mathcal{T}(\mathbf{h}) - \mathbf{h}\|_{\mathcal{X}} \le \frac{1}{2} R(\delta) + \frac{1}{2} R(\delta) = R(\delta).
   $$
   By the Banach Contraction Mapping Theorem, there exists a **unique** fixed point $\mathbf{V}_\Sigma \in \overline{B}_{R(\delta)}^{\mathcal{X}}(\mathbf{h})$, defining the unique gauge-sliced field $\Psi_\Sigma := \Psi[\mathbf{V}_\Sigma]$ with $\max_f \|\Psi_\Sigma\|_{C^{1,\alpha}(\overline{f^*})} \le C_*(1 + 2 C_{\mathrm{init}})\delta =: C_{\mathrm{slice}}\delta$.

#### Step 3: Tangential-Flow Invariance, Continuous Dependence on Translation $a$, and Full 2-Skeleton $H^1$-Slave Bound

- **Tangential-flow invariance (`Part 4a`):** Notice that Layer (i) depends **only** on the geometric image curve $\overline{e} = \gamma_e([0, L_e^*])$ ($\Gamma_e(\xi)$ is the unique point of $\overline{e} \cap \{z\cdot\mathbf{u}_e = \xi\}$, invariant under every $C^{1,\alpha}$ reparameterization of $\gamma_e$!), and Layer (iii) depends **only** on the geometric graph surface $\overline{f}$. When $\Sigma = \Sigma^*$, $\mathbf{h} = 0$, and testing $\mathbf{V} = 0$ ($\mathbf{W} \equiv 0$) gives $\xi_0(s) = \gamma_e^*(s)\cdot\mathbf{u}_e \implies \Psi_e \equiv 0 \implies \Psi_{P_f} \equiv 0 \implies \Psi_{\mathbf{n}_f}(y) = u_f^*(y) - u_f^*(y) \equiv 0 \implies \mathcal{T}(0) = 0$. By uniqueness of the fixed point in $\overline{B}_{R(\delta)}^{\mathcal{X}}(0)$, $\Psi_{\Sigma^*} \equiv 0$.
- **Continuous dependence on $a$ (`Part 4b`):** Fix $\Sigma \in \mathcal{C}_{\delta,\alpha}(\Sigma^*)$ and let $a_n \to a$ in $\mathbb{R}^3$ with $\delta' := \delta + C_{\mathrm{tr},0}\max_n |a_n| \le \delta_1$. Let $(\mathbf{V}_n, \Psi_n)$ be the unique fixed point in $\overline{B}_{R(\delta')}^{\mathcal{X}}(\mathbf{h} - a_n)$ for $\Sigma - a_n$. Since $\sup_n \|\mathbf{V}_n - (\mathbf{h} - a_n)\|_{\mathcal{X}} \le R(\delta')$ and $\sup_n \max_f \|\Psi_n\|_{C^{1,\alpha}(\overline{f^*})} \le C_{\mathrm{slice}}\delta'$, fix any $\alpha' \in (0, \alpha)$: by Arzelà–Ascoli compactness $C^{1,\alpha}(\overline{f^*}) \Subset C^{1,\alpha'}(\overline{f^*})$ together with diagonal Arzelà–Ascoli extraction of $\mathbf{U}_n := \mathbf{V}_n - (\mathbf{h} - a_n)$ on $[\varepsilon, r_0]$ ($\varepsilon \downarrow 0$, preserving the closed pointwise supremum bound $\|\mathbf{U}_\infty\|_{\mathcal{X}} \le R(\delta')$), every subsequence of $(\mathbf{V}_n, \Psi_n)$ admits a further subsequence converging in $C^0(\Sigma^*; \mathbb{R}^3) \cap \bigoplus_f C^{1,\alpha'}(\overline{f^*}; \mathbb{R}^3)$ to a pair $(\mathbf{V}_\infty, \Psi_\infty)$ satisfying the three gauge-slice equations (1)–(3) for $\Sigma - a$ — in particular $\mathbf{V}_{\infty,v^*}(r) = \mathbf{V}_{v^*}[\varphi_{\Psi_\infty}](r)$ is automatically $C^2((0, r_0]; \mathbb{R}^3)$ by smoothness of the kernel $r^{-2}\tilde{\eta}(s/r)$ and inherits the closed pointwise supremum bound $\|\mathbf{V}_\infty - (\mathbf{h} - a)\|_{\mathcal{X}} \le R(\delta')$, so $\mathbf{V}_\infty \in \overline{B}_{R(\delta')}^{\mathcal{X}}(\mathbf{h} - a)$. By uniqueness of the fixed point for $\Sigma - a$ in $\overline{B}_{R(\delta')}^{\mathcal{X}}(\mathbf{h} - a)$, $(\mathbf{V}_\infty, \Psi_\infty) = (\mathbf{V}_{\Sigma - a}, \Psi_{\Sigma - a})$, so the full sequence $\Psi_n$ converges to $\Psi_{\Sigma - a}$ in $C^0(\Sigma^*; \mathbb{R}^3)$.
- **Full 2-skeleton $H^1$-slave bound (`Part 5`):** Let $\Psi = \Psi_\Sigma$, $\varphi := \varphi_\Psi \in \mathcal{H}^1_{\mathrm{coup}}(\Sigma^*)$, and $\mathbf{W} := \mathbf{W}[\mathbf{V}_\Sigma]$.
  1. *Vertex cutoff piece:* By **Lemma C1(5)**, $\|\mathbf{W}\|_{H^1(\Sigma^*)} \le C_W\|\varphi\|_{H^1(\Sigma^*)}$. Moreover, on each face $f^*$, $\tilde{\varphi}_f := \varphi_f - \mathbf{W}\cdot\nu_f^* = (\Psi - \mathbf{W})\cdot\nu_f^*$ satisfies $\nabla_{f^*}(\mathbf{W}\cdot\nu_f^*) = (\nabla_{f^*}\mathbf{W})^\top\nu_f^* - A_{f^*}\mathbf{W}_{Tf^*}$. By Lemma 1.1, $|A_{f^*}(x)|^3 \le C_A^3 d_T(x)^{3\beta - 3}$ with $3\beta - 3 \approx -1.067197 > -2$, so $A_{f^*} \in L^3(f^*)$ ($\int_0^{2r_0} s^{3\beta - 3} s\,ds = \frac{(2r_0)^{3\beta - 1}}{3\beta - 1} < \infty$ since $3\beta - 1 \approx +0.9328 > 0$). By 2D Sobolev embedding $H^1(f^*) \hookrightarrow L^6(f^*)$ and Hölder's inequality ($\frac{1}{2} = \frac{1}{3} + \frac{1}{6}$),
     $$
     \|A_{f^*}\mathbf{W}_{Tf^*}\|_{L^2(f^*)} \le \|A_{f^*}\|_{L^3(f^*)}\,\|\mathbf{W}\|_{L^6(f^*)} \le C\,\|\mathbf{W}\|_{H^1(f^*)},
     $$
     whence $\|\tilde{\varphi}_f\|_{H^1(f^*)} \le \|\varphi_f\|_{H^1(f^*)} + C'\|\mathbf{W}\|_{H^1(f^*)}$ and $\sum_{f=1}^{54}\|\tilde{\varphi}_f\|_{H^1(f^*)}^2 \le C''\|\varphi\|_{H^1(\Sigma^*)}^2$.
  2. *Exact linear edge reconstruction of $\widetilde{\Psi} := \Psi - \mathbf{W}$:* Along any triple edge $e^*$ with incident faces $(f_1^*, f_2^*, f_3^*)$, $\widetilde{\Psi}$ is continuous across $e^*$, satisfies $\widetilde{\Psi}(x)\cdot\mathbf{u}_e \equiv 0$ identically by the linear chord slice (Part (2)), and satisfies $\widetilde{\Psi}(x)\cdot\nu_{f_i}^*(x) = \tilde{\varphi}_{f_i}|_{e^*}(x)$ ($i = 1, 2$). Therefore
     $$
     \widetilde{\Psi}\big|_{e^*}(x) = B_e^*(x)^{-1}\begin{pmatrix} \tilde{\varphi}_{f_1}|_{e^*}(x) \\ \tilde{\varphi}_{f_2}|_{e^*}(x) \\ 0 \end{pmatrix} \qquad \forall\, x \in \overline{e^*}.
     $$
  3. *$C^{0,\beta}$ multiplier bound on $H^{1/2}(e^*)$ & dyadic corner Hardy gluing on $\partial\Omega_f$:* Since $|\det B_e^*(x)| \ge c_{\det} = 0.810620$ (`Gate S22-B2`) and $\nu_{f_i}^* \in C^{0,\beta}(\overline{e^*})$, we have $M_e := (B_e^*)^{-1} \in C^{0,\beta}(\overline{e^*}; \mathbb{R}^{3\times 3})$. For any $m \in C^{0,\beta}(\overline{e^*})$ and $u \in H^{1/2}(e^*)$,
     $$
     \iint_{e^*\times e^*} \frac{|m(s)u(s) - m(t)u(t)|^2}{|s - t|^2}\,ds\,dt \le 2\|m\|_{L^\infty}^2 [u]_{H^{1/2}(e^*)}^2 + 2[m]_{C^{0,\beta}}^2 \int_{e^*} |u(s)|^2\!\left(\int_{e^*} |s - t|^{2\beta - 2}\,dt\right)ds \le C\|m\|_{C^{0,\beta}}^2 \|u\|_{H^{1/2}(e^*)}^2,
     $$
     because $2\beta - 1 \approx 0.2885355 > 0 \implies \sup_{s\in e^*}\int_{e^*}|s - t|^{2\beta - 2}\,dt \le \frac{2(L_e^*)^{2\beta - 1}}{2\beta - 1} < \infty$. Thus $\|\widetilde{\Psi}|_{e^*}\|_{H^{1/2}(e^*)} \le C\big(\|\tilde{\varphi}_{f_1}\|_{H^1(f_1^*)} + \|\tilde{\varphi}_{f_2}\|_{H^1(f_2^*)}\big)$ on each individual edge $e^* \subset \partial f^*$.
     To glue the edge traces into the global closed-boundary Gagliardo space $H^{1/2}(\partial\Omega_f)$, it suffices to bound the cross-edge Gagliardo integrals $\int_0^{r_0/4}\int_0^{r_0/4} \frac{|\widetilde{\Psi}_{e_+}(s) - \widetilde{\Psi}_{e_-}(t)|^2}{|y_+(s) - y_-(t)|^2}\,ds\,dt$ at each corner $v^* \in \mathcal{V}(f)$. Since the interior corner angle satisfies $\omega_{f,v^*} \in (108^\circ, 110^\circ)$, $|y_+(s) - y_-(t)| \ge c_\omega(s + t)$ ($c_\omega > 0$), so $\int_0^{r_0/4}\frac{dt}{|y_+(s) - y_-(t)|^2} \le \frac{1}{c_\omega^2 s}$ and the cross-edge integral is bounded by $\frac{2}{c_\omega^2}\sum_{e\ni v^*}\int_0^{r_0/4}\frac{|\widetilde{\Psi}_e(s)|^2}{s}\,ds \le C\sum_{i=1}^2 \int_0^{r_0/4}\frac{|\tilde{\varphi}_{f_i}(s)|^2}{s}\,ds$. Decompose $(0, r_0/4] = \bigcup_{k=2}^\infty I_k$ into dyadic intervals $I_k := [2^{-k-1}r_0, 2^{-k}r_0]$ ($\rho_k := 2^{-k}r_0$) and set $F_{i,k} := f_i^* \cap \{\rho_k/2 \le |x - v^*| \le \rho_k\}$. Scaling the standard 1D-from-2D trace inequality on $[1/2, 1] \times [0, \theta_0]$ by $\rho_k$ gives
     $$
     \int_{I_k} \frac{|\tilde{\varphi}_{f_i}(s)|^2}{s}\,ds \le C\Big(\rho_k^{-2}\|\tilde{\varphi}_{f_i}\|_{L^2(F_{i,k})}^2 + \|\nabla_{f_i^*}\tilde{\varphi}_{f_i}\|_{L^2(F_{i,k})}^2\Big).
     $$
     Notice that for $x \in F_{i,k}$, $|x - v^*| \le \rho_k \le r_0 / 4 < r_0 / 2$, so $\chi_0(|x - v^*|/r_0) \equiv 1$ and $\mathbf{W}(x) \equiv \mathbf{V}_{v^*}(|x - v^*|)$! Splitting $\tilde{\varphi}_{f_i}(x) = \big(\varphi_{f_i}(x) - \mathbf{V}_{v^*}(\rho_k)\cdot\nu_{f_i}^*(x)\big) + \big(\mathbf{V}_{v^*}(\rho_k) - \mathbf{V}_{v^*}(|x - v^*|)\big)\cdot\nu_{f_i}^*(x)$, Step 5b of Lemma C1 bounds $\rho_k^{-2}\|\varphi - \mathbf{V}_{v^*}(\rho_k)\cdot\nu^*\|_{L^2(A_{\rho_k}(v^*))}^2 \le C\big(\|\nabla\varphi\|_{L^2(A_{\rho_k})}^2 + \rho_k^{2\beta - 2}\|\varphi\|_{L^2(A_{\rho_k})}^2\big)$, while Cauchy–Schwarz bounds $\sup_{r\in[\rho_k/2,\rho_k]}|\mathbf{V}_{v^*}(r) - \mathbf{V}_{v^*}(\rho_k)|^2 \le (\ln 2)\int_{\rho_k/2}^{\rho_k}|\mathbf{V}_{v^*}'(r)|^2 r\,dr$ (contributing $C\rho_k^2 \cdot \rho_k^{-2} = C$ times $\int_{\rho_k/2}^{\rho_k}|\mathbf{V}_{v^*}'(r)|^2 r\,dr$!). Summing over $k \ge 2$ (using finite dyadic overlap, $\sum_{k\ge 2}\rho_k^{2\beta - 2 + 4/3} < \infty$ via $H^1 \hookrightarrow L^6$, and Lemma C1(5)) proves $\int_0^{r_0/4}\frac{|\tilde{\varphi}_{f_i}(s)|^2}{s}\,ds \le C\|\varphi\|_{H^1(\Sigma^*)}^2$. Hence $\|\Pi_{P_f}(\widetilde{\Psi}|_{\partial f^*})\|_{H^{1/2}(\partial\Omega_f)} \le C\|\varphi\|_{H^1(\Sigma^*)}$.
  4. *Harmonic tangential bound & exact algebraic vertical recovery:* Let $\mathcal{H}_{P_f}(g)$ denote the flat 2D harmonic extension of $g$ on $\Omega_f$. Splitting $\Psi_{P_f} = \mathcal{H}_{P_f}\big(\Pi_{P_f}(\widetilde{\Psi}|_{\partial f^*})\big) + \mathcal{H}_{P_f}\big(\Pi_{P_f}(\mathbf{W}|_{\partial f^*})\big)$, **Lemma C2(2)** bounds the first term by $C_{\mathrm{tr}}\|\Pi_{P_f}(\widetilde{\Psi}|_{\partial f^*})\|_{H^{1/2}(\partial\Omega_f)} \le C\|\varphi\|_{H^1(\Sigma^*)}$, while Dirichlet's principle bounds the harmonic extension of $\Pi_{P_f}(\mathbf{W}|_{\partial f^*})$ by $\|\nabla\mathcal{H}_{P_f}(\Pi_{P_f}(\mathbf{W}|_{\partial f^*}))\|_{L^2(\Omega_f)} \le \|\nabla_y\Pi_{P_f}(\mathbf{W}|_{f^*})\|_{L^2(\Omega_f)} \le C\|\mathbf{W}\|_{H^1(f^*)}$ (with $L^2$ controlled by Poincaré's trace inequality from $\|\mathbf{W}\|_{H^1(f^*)}$), yielding $\|\Psi_{P_f}\|_{H^1(\Omega_f)} \le C_1\|\varphi\|_{H^1(\Sigma^*)}$. Finally, from $\varphi_f(y) = \Psi(y)\cdot\nu_f^*(y) = (1 + |\nabla u_f^*(y)|^2)^{-1/2}\big(\Psi_{\mathbf{n}_f}(y) - \nabla u_f^*(y)\cdot\Psi_{P_f}(y)\big)$, we solve algebraically for $\Psi_{\mathbf{n}_f}$:
     $$
     \Psi_{\mathbf{n}_f}(y) = \sqrt{1 + |\nabla u_f^*(y)|^2}\,\varphi_f(y) + \nabla u_f^*(y)\cdot\Psi_{P_f}(y).
     $$
     Differentiating in $y \in \Omega_f$ gives
     $$
     |\nabla_y\Psi_{\mathbf{n}_f}| \le \sqrt{1 + |\nabla u_f^*|^2}\,|\nabla_y\varphi_f| + |\nabla u_f^*|\,|D\Psi_{P_f}| + |D^2 u_f^*|\,\big(|\varphi_f| + |\Psi_{P_f}|\big).
     $$
     By `Gate S22-B4`, $\|\nabla u_f^*\|_{L^\infty(\overline{\Omega}_f)} \le 0.171592 < 0.20$; and by Lemma 1.1, $|D^2 u_f^*(y)|^4 \le C_u^4 \operatorname{dist}(y, \Pi_{P_f}(\Sigma_T^*))^{4(\beta - 1)}$ with $4(\beta - 1) \approx -1.422929 > -2$, so $D^2 u_f^* \in L^4(\Omega_f)$! Using the 2D Sobolev embedding $H^1(\Omega_f) \hookrightarrow L^4(\Omega_f)$ and Hölder's inequality ($\frac{1}{2} = \frac{1}{4} + \frac{1}{4}$),
     $$
     \big\||D^2 u_f^*|\,(|\varphi_f| + |\Psi_{P_f}|)\big\|_{L^2(\Omega_f)} \le \|D^2 u_f^*\|_{L^4(\Omega_f)}\big(\|\varphi_f\|_{L^4(\Omega_f)} + \|\Psi_{P_f}\|_{L^4(\Omega_f)}\big) \le C\big(\|\varphi_f\|_{H^1(\Omega_f)} + \|\Psi_{P_f}\|_{H^1(\Omega_f)}\big).
     $$
     Summing over $f = 1, \dots, 54$ and using metric equivalence between $f^*$ and $\Omega_f$ ($1 \le \sqrt{1 + |\nabla u_f^*|^2} \le 1.015$) yields $\sum_{f=1}^{54}\|\Psi\|_{H^1(f^*)} \le C_{\mathrm{slave}}\|\varphi_\Psi\|_{H^1(\Sigma^*)}$. $\blacksquare$

---

## 6. Lemma C4: Brouwer Degree-$\pm 1$ (Nonzero-Degree) $T_{1u}$-Translation Centering

Recall from frozen `S21` Theorem II.2 (`S21_analytic_S1_S3_S8_and_LM2017_gap.md`, §II.2) that the 3-dimensional rigid translation subspace
$$
T_{1u}(\Sigma^*) := \operatorname{span}\Big\{ (e_1\cdot\nu_f^*)_{f=1}^{54},\; (e_2\cdot\nu_f^*)_{f=1}^{54},\; (e_3\cdot\nu_f^*)_{f=1}^{54} \Big\} \subset \mathcal{V}_0(\Sigma^*) \subset \mathcal{H}^1_{\mathrm{coup}}(\Sigma^*)
$$
lies in the exact bilinear nullspace of $Q_{\Sigma^*}$, and its $3\times 3$ $L^2(\Sigma^*)$ Gram matrix is
$$
\big(M_{T_{1u}}\big)_{kl} := \int_{\Sigma^*} (e_k\cdot\nu^*)(e_l\cdot\nu^*)\,d\mathcal{H}^2 = \frac{\mathcal{A}(\Sigma^*)}{3}\,\delta_{kl} \qquad (k, l \in \{1, 2, 3\}).
$$
(Indeed, cubic $O_h / Pm\bar{3}n$ symmetry of $\Sigma^*$ exchanges the three coordinate axes up to sign, forcing $(M_{T_{1u}})_{kl} = m_{T_{1u}}\delta_{kl}$, and $\operatorname{tr} M_{T_{1u}} = \int_{\Sigma^*}|\nu^*|^2\,d\mathcal{H}^2 = \mathcal{A}(\Sigma^*) \implies m_{T_{1u}} = \frac{\mathcal{A}(\Sigma^*)}{3} \ge 7.05111732 \ge 7.05$ by `Gate S22-B4`.) Because $\Sigma^*$ has the uniform curvature bound $O(r^{\beta - 1})$ at all 46 vertices, attained in order on the four active sectors at each of the 30 vertices of types `24k` and `6d`, one cannot apply the smooth Implicit Function Theorem by differentiating $\Psi_{\Sigma - a}$ with respect to $a$. Instead, we establish translation centering via topological Brouwer degree without differentiating $\Sigma^*$ in $a$.

> **Lemma C4 (Brouwer Nonzero-Degree $T_{1u}$-Translation Centering).** *Fix $\alpha \in (0, \alpha_{\max})$. There exist constants $C_{\mathrm{cen}} > 0$ and $\delta_2 \in (0, \delta_1 / (1 + C_{\mathrm{tr},0} C_{\mathrm{cen}})]$ depending only on $(\Sigma^*, \alpha)$ such that for every competitor $\mathcal{E} \in \mathcal{C}_{\delta,\alpha}(\Sigma^*)$ ($\Sigma = \partial\mathcal{E}$) with $0 < \delta \le \delta_2$, there exists a translation vector $a_* \in B_{C_{\mathrm{cen}}\delta}(0) \subset \mathbb{R}^3$ such that $\Sigma_{a_*} := \Sigma - a_* \in \mathcal{C}_{(1 + C_{\mathrm{tr},0} C_{\mathrm{cen}})\delta,\alpha}(\Sigma^*)$ and its unique gauge-sliced normal field $\varphi_{\Sigma - a_*} := (\Psi_{\Sigma - a_*}\cdot\nu_f^*)_{f=1}^{54}$ satisfies*
> $$
> \int_{\Sigma^*} \varphi_{\Sigma - a_*}(x)\,\big(e_k\cdot\nu^*(x)\big)\,d\mathcal{H}^2(x) = 0 \qquad \forall\, k \in \{1, 2, 3\}, \quad \text{i.e.,}\quad \varphi_{\Sigma - a_*} \perp_{L^2(\Sigma^*)} T_{1u}(\Sigma^*).
> $$

### Proof of Lemma C4

For any $\rho > 0$ with $\delta' := \delta + C_{\mathrm{tr},0}\rho \le \delta_1$ and $\rho \le r_0 / 8$, every translated interface $\Sigma - a$ ($|a| \le \rho$) belongs to $\mathcal{C}_{\delta',\alpha}(\Sigma^*)$: its vertices $v - a$ satisfy $|(v - a) - v^*| \le \delta + \rho$, its edges satisfy $\|(\gamma_e - a) - \gamma_e^*\|_{C^{1,\alpha}} \le \delta + \rho$, and its graphs $u_{f,a}(z) := u_f(z + a_{P_f}) - a\cdot\mathbf{n}_f$ over $\overline{\Omega_f(\Sigma)} - a_{P_f}$ satisfy
$$
u_{f,a}(z) - u_{f,\mathbf{v}-a}^*(z) = \big(u_f(z + a_{P_f}) - u_{f,\mathbf{v}}^*(z + a_{P_f})\big) + \big(u_{f,\mathbf{v}}^*(z + a_{P_f}) - a\cdot\mathbf{n}_f - u_{f,\mathbf{v}-a}^*(z)\big),
$$
where the second difference equals the constant $-a\cdot\mathbf{n}_f$ on every corner disk $B_{2r_0}(y_{v^*})$ (since $|a| \le r_0/8$ implies both $z$ and $z + a_{P_f}$ lie inside $B_{5r_0/2}(y_{v^*})$ where $\chi_{f,v^*} \equiv 1$, and shifting both $z$ and $y_v$ by $-a_{P_f}$ cancels inside $\widehat{u}_{f,v^*}^*(z - (y_v - y_{v^*}))$, leaving $-a\cdot\mathbf{n}_f$ with $C^{1,\alpha}$ norm $|a\cdot\mathbf{n}_f| \le |a|$) and equals a smooth $C^3$ difference of $C^{1,\alpha}$ norm $\le C'|a|$ on the complement (and across $\partial B_{2r_0}(y_{v^*})$ where $\widehat{u}_{f,v^*}^*$ is $C^3$), giving $\|u_{f,a} - u_{f,\mathbf{v}-a}^*\|_{C^{1,\alpha}} \le \delta + C_{\mathrm{tr},0}\rho = \delta'$ once $C_{\mathrm{tr},0} \ge 1 + C'$ absorbs the constant term $|a\cdot\mathbf{n}_f|$.

By **Lemma C3(4)**, the map $F_\Sigma : \overline{B_\rho(0)} \to \mathbb{R}^3$ defined by
$$
\big(F_\Sigma(a)\big)_k := \int_{\Sigma^*} \big(\Psi_{\Sigma - a}(x)\cdot\nu^*(x)\big)\,\big(e_k\cdot\nu^*(x)\big)\,d\mathcal{H}^2(x) \qquad (k = 1, 2, 3)
$$
is continuous on $\overline{B_\rho(0)}$. We expand $F_\Sigma(a)$ uniformly on $\overline{B_\rho(0)}$ valid right up to every $K_4$ vertex without differentiating $\Sigma^*$ in $a$. Fix any face $f \in \{1,\dots,54\}$ and any $x = y + u_f^*(y)\mathbf{n}_f \in \overline{f^*}$ ($y \in \overline{\Omega}_f$). Write $\Psi_a := \Psi_{\Sigma - a}$ and set $\xi_a(y) := \Psi_a(y) + a = \xi_{a,P_f}(y) + \xi_{a,\mathbf{n}_f}(y)\mathbf{n}_f$. Since $\|\Psi_a\|_{C^0(\Sigma^*)} \le C_{\mathrm{slice}}(\delta + C_{\mathrm{tr},0}\rho)$, we have $|\xi_{a,P_f}(y)| \le C_1(\delta + \rho)$. Moreover, because $x + \Psi_a(x) \in \overline{f} - a$, the shifted point $x + \Psi_a(x) + a = (y + \xi_{a,P_f}(y)) + (u_f^*(y) + \xi_{a,\mathbf{n}_f}(y))\mathbf{n}_f$ lies on $\overline{f}$, so $u_f^*(y) + \xi_{a,\mathbf{n}_f}(y) = u_f(y + \xi_{a,P_f}(y))$. Using $\nu_f^*(y) = (1 + |\nabla u_f^*(y)|^2)^{-1/2}(-\nabla u_f^*(y) + \mathbf{n}_f)$, we compute:
$$
\begin{aligned}
\sqrt{1 + |\nabla u_f^*(y)|^2}\,\big(\Psi_a(x)\cdot\nu_f^*(x) + a\cdot\nu_f^*(x)\big)
&= \xi_{a,\mathbf{n}_f}(y) - \nabla u_f^*(y)\cdot\xi_{a,P_f}(y) \\
&= u_f\big(y + \xi_{a,P_f}(y)\big) - u_f^*(y) - \nabla u_f^*(y)\cdot\xi_{a,P_f}(y) \\
&= \Big[u_f(z) - u_{f,\mathbf{v}}^*(z)\Big]_{z = y + \xi_{a,P_f}(y)} + \Big[u_{f,\mathbf{v}}^*(z) - u_{f,\mathbf{v}^*}^*(z)\Big]_{z = y + \xi_{a,P_f}(y)} \\
&\quad + \Big[u_{f,\mathbf{v}^*}^*\big(y + \xi_{a,P_f}(y)\big) - u_f^*(y) - \nabla u_f^*(y)\cdot\xi_{a,P_f}(y)\Big].
\end{aligned}
$$
We bound each of the three bracketed terms uniformly for all $y \in \overline{\Omega}_f$ (including at every corner $y_{v^*}$!):
1. By Definition 2.1(4), $|u_f(z) - u_{f,\mathbf{v}}^*(z)| \le \|u_f - u_{f,\mathbf{v}}^*\|_{C^0(\overline{\Omega_f(\Sigma)})} \le \delta$.
2. By definition of $u_{f,\mathbf{v}}^*$, $u_{f,\mathbf{v}}^*(z) - u_{f,\mathbf{v}^*}^*(z) = \sum_{v^*\in\mathcal{V}(f)}\chi_{f,v^*}(z)\big(\widehat{u}_{f,v^*}^*(z - (y_v - y_{v^*})) - \widehat{u}_{f,v^*}^*(z)\big)$, which is bounded in magnitude by $\big(\max_{v^*}\|\nabla\widehat{u}_{f,v^*}^*\|_{L^\infty}\big)\max_{v^*}|y_v - y_{v^*}| \le C_2\delta$ (**independent of $\rho$**!).
3. Because $u_{f,\mathbf{v}^*}^* \in C^{1,\beta}(P_f)$ globally on $P_f$ and agrees with $u_f^*$ on $\overline{\Omega}_f$ (so $\nabla u_{f,\mathbf{v}^*}^*(y) = \nabla u_f^*(y)$ for all $y \in \overline{\Omega}_f$), the first-order Taylor remainder of $u_{f,\mathbf{v}^*}^* \in C^{1,\beta}(P_f)$ satisfies
   $$
   \Big|u_{f,\mathbf{v}^*}^*\big(y + \xi_{a,P_f}(y)\big) - u_{f,\mathbf{v}^*}^*(y) - \nabla u_{f,\mathbf{v}^*}^*(y)\cdot\xi_{a,P_f}(y)\Big|
   \le \frac{[\nabla u_{f,\mathbf{v}^*}^*]_{C^{0,\beta}(P_f)}}{1 + \beta}\,\big|\xi_{a,P_f}(y)\big|^{1+\beta}
   \le C_3\big(\delta^{1+\beta} + \rho^{1+\beta}\big).
   $$
Combining (1)–(3) yields the global uniform bound
$$
\sup_{x\in\Sigma^*} \big|\Psi_{\Sigma - a}(x)\cdot\nu^*(x) + a\cdot\nu^*(x)\big| \le C_4\big(\delta + \rho^{1+\beta}\big) \qquad \forall\, a \in \overline{B_\rho(0)}.
$$
Multiplying by $e_k\cdot\nu^*(x)$ ($|e_k\cdot\nu^*| \le 1$) and integrating over $\Sigma^*$ using $\int_{\Sigma^*}(a\cdot\nu^*)(e_k\cdot\nu^*)\,d\mathcal{H}^2 = (M_{T_{1u}} a)_k = \frac{\mathcal{A}(\Sigma^*)}{3} a_k$ gives
$$
\left|F_\Sigma(a) - \left(-\frac{\mathcal{A}(\Sigma^*)}{3}\,a\right)\right| \le \sqrt{3}\,\mathcal{A}(\Sigma^*)\,C_4\big(\delta + \rho^{1+\beta}\big) = 3\sqrt{3}\,m_{T_{1u}} C_4\big(\delta + \rho^{1+\beta}\big) \qquad \forall\, a \in \overline{B_\rho(0)}.
$$
Crucially, $1 + \beta \approx 1.644268 > 1$ is strictly superlinear in $\rho$. Fix $C_{\mathrm{cen}} := 12 C_4 + 1$, set $\rho := C_{\mathrm{cen}}\delta$, and choose $\delta_2 > 0$ small enough that $\delta_2 + C_{\mathrm{tr},0} C_{\mathrm{cen}}\delta_2 \le \delta_1$, $C_{\mathrm{cen}}\delta_2 \le r_0 / 8$, and $C_{\mathrm{cen}}^{1+\beta}\delta_2^\beta \le 1$; then for every $\delta \in (0, \delta_2]$ and every $a \in \partial B_\rho(0)$ ($|a| = C_{\mathrm{cen}}\delta$), we have $\rho^{1+\beta} = C_{\mathrm{cen}}^{1+\beta}\delta^\beta\delta \le \delta$ and therefore
$$
\left|F_\Sigma(a) - \left(-\frac{\mathcal{A}(\Sigma^*)}{3}\,a\right)\right| \le 6\sqrt{3}\,m_{T_{1u}} C_4\,\delta < 11 m_{T_{1u}} C_4\,\delta < m_{T_{1u}} C_{\mathrm{cen}}\,\delta = \left|-\frac{\mathcal{A}(\Sigma^*)}{3}\,a\right|.
$$
Consequently, the affine homotopy $H(t, a) := (1 - t)\big(-\frac{\mathcal{A}(\Sigma^*)}{3} a\big) + t F_\Sigma(a)$ ($t \in [0, 1]$) never vanishes on $\partial B_\rho(0)$, so by homotopy invariance of the Brouwer degree on $B_\rho(0) \subset \mathbb{R}^3$,
$$
\operatorname{deg}\big(F_\Sigma, B_\rho(0), 0\big) = \operatorname{deg}\!\left(-\frac{\mathcal{A}(\Sigma^*)}{3}\,\mathrm{Id}_{\mathbb{R}^3},\, B_\rho(0),\, 0\right) = \operatorname{sgn}\det\!\left(-\frac{\mathcal{A}(\Sigma^*)}{3} I_3\right) = -1 \neq 0.
$$
By Brouwer's existence theorem, there exists $a_* \in B_\rho(0) = B_{C_{\mathrm{cen}}\delta}(0)$ such that $F_\Sigma(a_*) = 0$. $\blacksquare$

---

## 7. Lemma C5: Strong $C^0(\Sigma^*) \cap \bigoplus_{f=1}^{54} H^1(f^*)$ Approximation by Global $C^\infty(\mathbb{T}^3; \mathbb{R}^3)$ Vector Fields

To connect the piecewise-$C^{1,\alpha}$ 2-skeleton gauge-sliced field $\Psi \in C^0(\Sigma^*; \mathbb{R}^3) \cap \bigoplus_{f=1}^{54} C^{1,\alpha}(\overline{f^*}; \mathbb{R}^3)$ to the ambient smooth variational identities (`S1`, `S3`) of frozen `Spec S21` without creating $120^\circ$ sheet conflicts or singular $K_4$ corner artifacts, we prove density of global $C^\infty(\mathbb{T}^3; \mathbb{R}^3)$ restrictions in $C^0(\Sigma^*; \mathbb{R}^3) \cap \bigoplus_{f=1}^{54} H^1(f^*; \mathbb{R}^3)$.

> **Lemma C5 (Two-Step Global $C^\infty(\mathbb{T}^3; \mathbb{R}^3)$ Approximation on the Foam 2-Skeleton).** *Let $\Psi \in C^0(\Sigma^*; \mathbb{R}^3) \cap \bigoplus_{f=1}^{54} C^{1,\alpha}(\overline{f^*}; \mathbb{R}^3)$ for some $\alpha \in (0, 1)$. Then there exists a sequence of globally smooth periodic ambient vector fields $\{\Psi^{(m)}\}_{m=1}^\infty \subset C^\infty(\mathbb{T}^3; \mathbb{R}^3)$ such that*
> $$
> \lim_{m\to\infty} \left( \|\Psi^{(m)}|_{\Sigma^*} - \Psi\|_{C^0(\Sigma^*)} + \sum_{f=1}^{54} \|\Psi^{(m)}|_{f^*} - \Psi|_{f^*}\|_{H^1(f^*)} \right) = 0.
> $$

### Proof of Lemma C5

Let $L := \max_{f=1,\dots,54} \|\Psi\|_{C^1(\overline{f^*})} < \infty$. We construct $\Psi^{(m)}$ in two explicit steps.

#### Step A: $O(\varepsilon)$ Vertex Freeze on $\Sigma^*$ Near $\Sigma_T^*$

Fix a radial cutoff $\theta \in C_c^\infty([0, 2))$ satisfying $0 \le \theta \le 1$, $\theta \equiv 1$ on $[0, 1]$, and $|\theta'| \le 2$. For any $\varepsilon \in (0, r_0 / 2)$, the 46 balls $B_{2\varepsilon}(v^*) \subset B_{r_0}(v^*)$ ($v^* \in \Sigma_T^*$) are pairwise disjoint (`Gate S22-B3`). Define $\Psi_\varepsilon : \Sigma^* \to \mathbb{R}^3$ by
$$
\Psi_\varepsilon(x) := \Psi(x) + \sum_{v^*\in\Sigma_T^*} \theta\!\left(\frac{|x - v^*|}{\varepsilon}\right)\big(\Psi(v^*) - \Psi(x)\big) \qquad (x \in \Sigma^*).
$$
Then:
1. Because $\Psi$ and $|x - v^*|$ are continuous across $\Sigma_Y^*$, $\Psi_\varepsilon \in C^0(\Sigma^*; \mathbb{R}^3) \cap \bigoplus_{f=1}^{54} C^{1,\alpha}(\overline{f^*}; \mathbb{R}^3)$, and on every ball $\Sigma^* \cap B_\varepsilon(v^*)$ ($v^* \in \Sigma_T^*$), $\Psi_\varepsilon(x) \equiv \Psi(v^*)$ is **locally constant**.
2. On $\Sigma^* \setminus \bigcup_{v^*\in\Sigma_T^*} B_{2\varepsilon}(v^*)$, $\Psi_\varepsilon \equiv \Psi$. On each face intersection $f^* \cap B_{2\varepsilon}(v^*)$, $|\Psi(x) - \Psi(v^*)| \le C_f L |x - v^*| \le 2 C_f L \varepsilon$ (by quasi-convexity of $\overline{f^*} \cap B_{r_0}(v^*)$), so $\|\Psi_\varepsilon - \Psi\|_{C^0(\Sigma^*)} \le 2 C_f L \varepsilon \to 0$ as $\varepsilon \to 0^+$.
3. Moreover, on $f^* \cap B_{2\varepsilon}(v^*)$,
   $$
   |\nabla_{f^*}(\Psi_\varepsilon - \Psi)(x)| \le \frac{1}{\varepsilon}\left|\theta'\!\left(\frac{|x - v^*|}{\varepsilon}\right)\right|\,|\Psi(v^*) - \Psi(x)| + \theta\!\left(\frac{|x - v^*|}{\varepsilon}\right)|\nabla_{f^*}\Psi(x)| \le (4 C_f + 1) L,
   $$
   uniformly in $\varepsilon$, while $\mathcal{H}^2(f^* \cap B_{2\varepsilon}(v^*)) \le C \varepsilon^2$. Hence $\sum_{f=1}^{54}\|\Psi_\varepsilon - \Psi\|_{H^1(f^*)}^2 \le C' L^2 \varepsilon^2 \to 0$ as $\varepsilon \to 0^+$.

#### Step B: Explicit $C^\infty$ $Y$-Arc Straightening, Angular-Bump $W^{1,\infty}(\mathbb{T}^3)$ Extension, and 3D Mollification

Fix $\varepsilon \in (0, r_0 / 2)$. We construct a globally Lipschitz ambient extension $G_\varepsilon \in W^{1,\infty}(\mathbb{T}^3; \mathbb{R}^3)$ such that $G_\varepsilon|_{\Sigma^*} \equiv \Psi_\varepsilon$ and $G_\varepsilon$ is $C^{1,\alpha}$ on an open **3D** neighborhood of every point $x \in \Sigma_{\mathrm{reg}}^* = \bigsqcup_{f=1}^{54} f^*$:

1. **Vertex neighborhoods:** On $U_{v^*} := B_{3\varepsilon/4}(v^*)$ ($v^* \in \Sigma_T^*$), define $G_{v^*}(x) \equiv \Psi(v^*) \in C^\infty(U_{v^*}; \mathbb{R}^3)$, which agrees identically with $\Psi_\varepsilon$ on $\Sigma^* \cap U_{v^*}$.
2. **Excised $Y$-junction tubes via explicit Lagrange-quadratic $C^\infty$ straightening:** For each triple edge $e \in \{1,\dots,92\}$, consider the compact vertex-excised arc $e_{\varepsilon/2}^* := \{x \in e^* : \operatorname{dist}(x, \Sigma_T^*) \ge \varepsilon/2\} \subset e_{\varepsilon/3}^*$. Away from $\Sigma_T^*$, $e_{\varepsilon/3}^*$ is a smooth ($C^\infty$) curve of length $L_{e,\varepsilon}$ parameterized by arclength $s \in [-\delta_e, L_{e,\varepsilon} + \delta_e] \mapsto \gamma_e^*(s)$, and the three meeting faces $f_1^*, f_2^*, f_3^*$ are smooth ($C^\infty$) surfaces meeting along $e_{\varepsilon/3}^*$ at exact $120^\circ$ dihedral angles. Choose a smooth orthonormal normal frame $(E_1(s), E_2(s))$ along $e_{\varepsilon/3}^*$ such that at every $s$, the inward unit conormals of $f_1^*, f_2^*, f_3^*$ are $\sum_{a=1}^2 (\mathbf{e}_{\theta_i})_a E_a(s)$ where $\theta_i := \frac{2\pi(i-1)}{3}$ ($i = 1, 2, 3$), $\mathbf{e}_\theta := (\cos\theta, \sin\theta) \in \mathbb{R}^2$, and $\mathbf{e}_\theta^\perp := (-\sin\theta, \cos\theta)$.
   In local tubular normal coordinates $(s, y_1, y_2)$ ($|y| < \rho_e'$), each smooth sheet $f_i^*$ is the graph $y\cdot\mathbf{e}_{\theta_i}^\perp = h_i(s, y\cdot\mathbf{e}_{\theta_i})$ over $\{y\cdot\mathbf{e}_{\theta_i} \ge 0\}$ for a smooth function $h_i \in C^\infty([-\delta_e, L_{e,\varepsilon}+\delta_e] \times [0, \rho_e'))$ satisfying $h_i(s, 0) = \partial_u h_i(s, 0) = 0$. Extending each $h_i(s, \cdot)$ smoothly to $u \in (-\rho_e', \rho_e')$ via Borel/Seeley smooth half-line extension (so $h_i \in C^\infty([-\delta_e, L_{e,\varepsilon}+\delta_e] \times (-\rho_e', \rho_e'))$ still satisfies $h_i(s, 0) = \partial_u h_i(s, 0) = 0$), Hadamard's lemma gives $h_i(s, u) = u^2 \tilde{h}_i(s, u)$ with $\tilde{h}_i(s, u) := \int_0^1 (1 - \tau)\partial_u^2 h_i(s, \tau u)\,d\tau \in C^\infty$ defined smoothly for all $u \in (-\rho_e', \rho_e')$. Define the three quadratic forms on $\mathbb{R}^2$ (indices $i \pmod 3$):
   $$
   \ell_i(y) := y\cdot\mathbf{e}_{\theta_i}^\perp, \qquad q_i(y) := \ell_{i+1}(y)\,\ell_{i-1}(y) \qquad (i = 1, 2, 3).
   $$
   Along any of the three $120^\circ$ rays $y = u\,\mathbf{e}_{\theta_j}$ ($u \ge 0$), $\ell_j(u\mathbf{e}_{\theta_j}) = 0$ (so $q_i(u\mathbf{e}_{\theta_j}) = 0$ whenever $j \neq i$), while for $j = i$, $\ell_{i+1}(u\mathbf{e}_{\theta_i})\,\ell_{i-1}(u\mathbf{e}_{\theta_i}) = (-\frac{\sqrt{3}}{2} u)(+\frac{\sqrt{3}}{2} u) = -\frac{3}{4} u^2$, so $-\frac{4}{3} q_i(u\mathbf{e}_{\theta_j}) = u^2 \delta_{ij}$! Therefore, the explicit $C^\infty$ map
   $$
   \Upsilon_e(s, y) := \gamma_e^*(s) + \sum_{a=1}^2 y_a E_a(s) - \frac{4}{3}\sum_{i=1}^3 q_i(y)\,\tilde{h}_i\big(s, y\cdot\mathbf{e}_{\theta_i}\big)\,\Big((\mathbf{e}_{\theta_i}^\perp)_1 E_1(s) + (\mathbf{e}_{\theta_i}^\perp)_2 E_2(s)\Big)
   $$
   satisfies $\Upsilon_e(s, u\mathbf{e}_{\theta_i}) = \gamma_e^*(s) + \sum_{a=1}^2 \big(u(\mathbf{e}_{\theta_i})_a + h_i(s, u)(\mathbf{e}_{\theta_i}^\perp)_a\big) E_a(s) \in f_i^*$ for all $i \in \{1, 2, 3\}$ and $D\Upsilon_e(s, 0) = [\dot{\gamma}_e^*(s), E_1(s), E_2(s)] \in SO(3)$. By the Inverse Function Theorem on the compact arc $e_{\varepsilon/2}^*$, there exists $\rho_e > 0$ such that $\Upsilon_e$ restricts to a $C^\infty$ diffeomorphism from $D_e := (-\delta_e/2, L_{e,\varepsilon}+\delta_e/2) \times B_{\rho_e}^{2\mathrm{D}}(0)$ onto an open tubular neighborhood $V_e \subset \mathbb{T}^3$ of $e_{\varepsilon/2}^*$ (with $\Xi_e := \Upsilon_e^{-1} \in C^\infty(V_e; D_e)$), straightening $f_i^* \cap V_e$ onto the flat half-plane $H_i := \{(s, r\mathbf{e}_{\theta_i}) : 0 \le r < \rho_e\}$ ($i = 1, 2, 3$).
   Pull $\Psi_\varepsilon$ back to $g_i(s, r) := \Psi_\varepsilon(\Upsilon_e(s, r\mathbf{e}_{\theta_i})) \in C^{1,\alpha}$ ($i = 1, 2, 3$), noting that $g_1(s, 0) = g_2(s, 0) = g_3(s, 0) =: g_0(s) \in C^{1,\alpha}$ by continuity of $\Psi_\varepsilon$ on $e^*$. Fix three smooth $2\pi$-periodic angular cutoff functions $\phi_1, \phi_2, \phi_3 \in C^\infty(\mathbb{R}/2\pi\mathbb{Z})$ with **pairwise disjoint supports** $\operatorname{supp}\phi_i \subset (\theta_i - \frac{\pi}{4}, \theta_i + \frac{\pi}{4})$ such that **$\phi_i(\theta) \equiv 1$ on the open interval $(\theta_i - \frac{\pi}{8}, \theta_i + \frac{\pi}{8})$**, and define in cylindrical coordinates $(s, r, \theta)$ on $D_e$:
   $$
   \widetilde{G}_e(s, r, \theta) := g_0(s) + \sum_{i=1}^3 \phi_i(\theta)\,\big(g_i(s, r) - g_0(s)\big), \qquad G_e := \widetilde{G}_e \circ \Xi_e \quad \text{on } V_e.
   $$
   Then:
   - On each sheet $f_i^* \cap V_e$ ($\theta = \theta_i$), $\phi_i(\theta_i) = 1$ and $\phi_j(\theta_i) = 0$ ($j \neq i$), so $G_e|_{f_i^* \cap V_e} \equiv \Psi_\varepsilon|_{f_i^* \cap V_e}$.
   - Because $|g_i(s, r) - g_0(s)| \le \|\partial_r g_i\|_{L^\infty}\,r$ for all $r \in [0, \rho_e)$, the cylindrical gradient components satisfy $|\partial_s\widetilde{G}_e| \le C$, $|\partial_r\widetilde{G}_e| \le C$, and $\frac{1}{r}|\partial_\theta\widetilde{G}_e| \le \sum_{i=1}^3 |\phi_i'(\theta)|\,\|\partial_r g_i\|_{L^\infty} \le C$ uniformly on $D_e \setminus \{r = 0\}$ (while $\{r = 0\}$ is a 1D line of $W^{1,\infty}$-capacity / $\mathcal{L}^3$-measure zero across which $\widetilde{G}_e$ is continuous!). Hence $\widetilde{G}_e \in W^{1,\infty}(D_e; \mathbb{R}^3)$ and $G_e \in W^{1,\infty}(V_e; \mathbb{R}^3)$.
   - Crucially, because $\phi_i \equiv 1$ on the **open 3D wedge** $\{r > 0,\; |\theta - \theta_i| < \pi/8\}$, $\widetilde{G}_e(s, y) \equiv g_i(s, |y|) \in C^{1,\alpha}$ on that open wedge, so $G_e$ is **$C^{1,\alpha}$ on an open 3D neighborhood of $(f_i^* \setminus e^*) \cap V_e$**!
3. **Face-interior tubes, global partition of unity, and 3D mollification:** On the compact regular complement $K_f := f^* \setminus \big(\bigcup_{v^*} U_{v^*} \cup \bigcup_e V_e\big) \subset \operatorname{int}(f^*)$, normal projection $\pi_f : V_f \to \operatorname{int}(f^*)$ onto a smooth thin tubular neighborhood $V_f$ (disjoint from $\Sigma^* \setminus \operatorname{int}(f^*)$) defines $G_f := \Psi_\varepsilon \circ \pi_f \in C^{1,\alpha}(V_f; \mathbb{R}^3)$. Choose a smooth partition of unity $\{\chi_{v^*}\}_{v^*\in\Sigma_T^*} \cup \{\chi_e\}_{e=1}^{92} \cup \{\chi_f\}_{f=1}^{54} \cup \{\chi_{\mathrm{ext}}\} \subset C^\infty(\mathbb{T}^3)$ subordinate to $\{U_{v^*}\} \cup \{V_e\} \cup \{V_f\} \cup \{\mathbb{T}^3 \setminus \Sigma^*\}$ (decreasing $V_e, V_f$ slightly if needed so $V_e$ meets $\Sigma^*$ only along $\bigcup_{i=1}^3 f_i^*$) and set
   $$
   G_\varepsilon := \sum_{v^*\in\Sigma_T^*} \chi_{v^*} G_{v^*} + \sum_{e=1}^{92} \chi_e G_e + \sum_{f=1}^{54} \chi_f G_f \in W^{1,\infty}(\mathbb{T}^3; \mathbb{R}^3).
   $$
   Since every active summand agrees with $\Psi_\varepsilon$ on $\Sigma^*$ and $\chi_{\mathrm{ext}}|_{\Sigma^*} = 0$, we have $G_\varepsilon|_{\Sigma^*} \equiv \Psi_\varepsilon$. Furthermore, at **every** point $x \in \Sigma_{\mathrm{reg}}^* = \bigsqcup_{f=1}^{54} f^*$, $x \notin \Sigma_T^* \cup \Sigma_Y^*$, so every active term in $G_\varepsilon$ is $C^{1,\alpha}$ on an open **3D** ball $B_{\delta(x)}(x) \subset \mathbb{T}^3$ around $x$.
   Now let $\rho_\eta(z) := \eta^{-3}\rho_1(z/\eta)$ ($\eta \in (0, 1/4)$, $\rho_1 \in C_c^\infty(B_1(0))$, $\rho_1 \ge 0$, $\int_{\mathbb{R}^3}\rho_1 = 1$) be the standard 3D mollifier on $\mathbb{T}^3$, and set $\Psi_{\varepsilon,\eta} := \rho_\eta * G_\varepsilon \in C^\infty(\mathbb{T}^3; \mathbb{R}^3)$:
   - *Uniform $C^0(\Sigma^*)$ convergence:* Because $G_\varepsilon \in W^{1,\infty}(\mathbb{T}^3)$ is globally Lipschitz with Lipschitz constant $M_\varepsilon := \|DG_\varepsilon\|_{L^\infty(\mathbb{T}^3)} < \infty$, $\|\Psi_{\varepsilon,\eta}|_{\Sigma^*} - \Psi_\varepsilon\|_{C^0(\Sigma^*)} \le \|\Psi_{\varepsilon,\eta} - G_\varepsilon\|_{C^0(\mathbb{T}^3)} \le M_\varepsilon\,\eta \to 0$ as $\eta \to 0^+$.
   - *Strong $\bigoplus_{f=1}^{54} H^1(f^*)$ convergence via Dominated Convergence:* For every $\eta > 0$ and every $x \in f^*$, $|\nabla_{f^*}\Psi_{\varepsilon,\eta}(x)| \le |D\Psi_{\varepsilon,\eta}(x)| \le \|DG_\varepsilon\|_{L^\infty(\mathbb{T}^3)} = M_\varepsilon$. Moreover, for every $x \in \operatorname{int}(f^*)$, $G_\varepsilon \in C^{1,\alpha}(B_{\delta(x)}(x); \mathbb{R}^3)$, so for $0 < \eta < \delta(x)$, $D\Psi_{\varepsilon,\eta}(x) = (\rho_\eta * DG_\varepsilon)(x) \to DG_\varepsilon(x)$ as $\eta \to 0^+$; projecting onto $T_x f^*$ gives $\nabla_{f^*}\Psi_{\varepsilon,\eta}(x) \to \nabla_{f^*}(G_\varepsilon|_{f^*})(x) = \nabla_{f^*}\Psi_\varepsilon(x)$ pointwise at every $x \in \operatorname{int}(f^*)$ (hence $\mathcal{H}^2$-a.e. on $\overline{f^*}$, as $\mathcal{H}^2(\partial f^*) = 0$). Since $\mathcal{H}^2(f^*) < \infty$ and $|\nabla_{f^*}\Psi_{\varepsilon,\eta} - \nabla_{f^*}\Psi_\varepsilon|^2 \le 4 M_\varepsilon^2 \in L^1(f^*)$, Lebesgue's Dominated Convergence Theorem yields $\sum_{f=1}^{54}\|\Psi_{\varepsilon,\eta}|_{f^*} - \Psi_\varepsilon|_{f^*}\|_{H^1(f^*)} \to 0$ as $\eta \to 0^+$.

Choosing $\varepsilon_m := r_0 / (4m)$ in Step A and then $\eta_m > 0$ sufficiently small in Step B gives $\Psi^{(m)} := \Psi_{\varepsilon_m, \eta_m} \in C^\infty(\mathbb{T}^3; \mathbb{R}^3)$ converging strongly to $\Psi$ in $C^0(\Sigma^*) \cap \bigoplus_{f=1}^{54} H^1(f^*)$. $\blacksquare$

---

## 8. Lemma C6: Exact 2-Skeleton Piola/Homotopy Volume Identity, Uncut Stationarity, Second-Variation Identification, and $A_f$-Free Cubic Area Remainder

For each reference face $f \in \{1,\dots,54\}$, parameterize $\overline{f^*}$ over $\overline{\Omega}_f \subset P_f$ by the right-handed graph chart $y \in \overline{\Omega}_f \mapsto x_f^*(y) := y + u_f^*(y)\mathbf{n}_f$ (choosing orthonormal coordinates $(y_1, y_2)$ on $P_f$ such that $e_{P_f,1} \times e_{P_f,2} = +\mathbf{n}_f$, so $N_{0,f}(y) := \partial_{y_1} x_f^*(y) \times \partial_{y_2} x_f^*(y) = -\nabla_y u_f^*(y) + \mathbf{n}_f = J_{0,f}(y)\,\nu_f^*(y)$ points along $+\nu_f^*$ from $C_{c_{\mathrm{out}}(f)}^*$ into $C_{c_{\mathrm{in}}(f)}^*$, with $J_{0,f}(y) := \sqrt{1 + |\nabla_y u_f^*(y)|^2} \in [1, 1.015]$). For any vector field $\psi \in C^0(\Sigma^*; \mathbb{R}^3) \cap \bigoplus_{f=1}^{54} H^1(f^*; \mathbb{R}^3)$, define on each $\Omega_f$:
$$
N_{1,f}(\psi) := \partial_{y_1} x_f^* \times \partial_{y_2}\psi + \partial_{y_1}\psi \times \partial_{y_2} x_f^*, \qquad N_{2,f}(\psi) := \partial_{y_1}\psi \times \partial_{y_2}\psi.
$$
For each cell $b \in \{0,\dots,7\}$ and face $f \subset \partial C_b^*$, let $\sigma_{b,f} \in \{+1, -1\}$ denote the outward orientation sign of $f^*$ relative to $C_b^*$ ($\sigma_{b,f} := +1$ if $b = c_{\mathrm{out}}(f)$, $\sigma_{b,f} := -1$ if $b = c_{\mathrm{in}}(f)$, and $\sigma_{b,f} := 0$ if $f \not\subset \partial C_b^*$, so $\sigma_{b,f} N_{0,f}$ is the **outward** area-weighted normal element of $\partial C_b^*$).

> **Lemma C6 (Exact 2-Skeleton Volume Identity & Taylor Expansion of the Area–Volume Lagrangian).** *Let $\mathcal{E} = (C_0,\dots,C_7) \in \mathcal{C}_{\delta,\alpha}(\Sigma^*)$ ($0 < \delta \le \delta_1$) be any competitor (or translated competitor $\mathcal{E} - a$) with gauge-sliced displacement $\Psi = \Psi_\Sigma \in C^0(\Sigma^*; \mathbb{R}^3) \cap \bigoplus_{f=1}^{54} C^{1,\alpha}(\overline{f^*}; \mathbb{R}^3)$ from Lemma C3 and normal field $\varphi_\Psi := (\Psi\cdot\nu_f^*)_{f=1}^{54} \in \mathcal{H}^1_{\mathrm{coup}}(\Sigma^*)$. Then:*
> 1. **Exact 2-Skeleton Piola/Homotopy Volume Identity:** *For every chamber $b \in \{0,\dots,7\}$,*
>    $$
>    0 = \mathcal{L}^3(C_b) - \mathcal{L}^3(C_b^*) = \sum_{f=1}^{54} \sigma_{b,f} \int_{\Omega_f} \Psi \cdot \left(N_{0,f} + \frac{1}{2} N_{1,f}(\Psi) + \frac{1}{3} N_{2,f}(\Psi)\right) dy,
>    $$
>    *where the first-order term is $\sum_{f=1}^{54}\sigma_{b,f}\int_{\Omega_f}\Psi\cdot N_{0,f}\,dy = \sum_{f=1}^{54}\sigma_{b,f}\int_{f^*}\varphi_{\Psi,f}\,d\mathcal{H}^2$.*
> 2. **Exact Lagrangian Area Expansion, Uncut Stationarity, Second-Variation Identification, and $A_f$-Free Cubic Remainder:** *There exists a constant $C_3 > 0$ depending only on $\Sigma^*$ such that*
>    $$
>    \mathcal{A}(\Sigma) - \mathcal{A}(\Sigma^*) = \mathcal{B}_1(\Psi) + \frac{1}{2}\mathcal{B}_2(\Psi, \Psi) + \mathcal{R}_3(\Psi) = \frac{1}{2}\,Q_{\Sigma^*}(\varphi_\Psi, \varphi_\Psi) + \mathcal{R}_3(\Psi),
>    $$
>    *where $\mathcal{B}_1(\Psi) = 0$, $\mathcal{B}_2(\Psi, \Psi) = Q_{\Sigma^*}(\varphi_\Psi, \varphi_\Psi)$, and the nonlinear remainder satisfies the curvature-free ($A_f$-free) cubic bound*
>    $$
>    \big|\mathcal{R}_3(\Psi)\big| \le C_3\,\delta \sum_{f=1}^{54} \|\Psi\|_{H^1(f^*)}^2 \le C_3\,C_{\mathrm{slave}}^2\,\delta\,\|\varphi_\Psi\|_{H^1(\Sigma^*)}^2.
>    $$

### Proof of Lemma C6

#### Part (1): Proof of the Exact 2-Skeleton Piola/Homotopy Volume Identity

- *Step 1a (4-line algebraic 3D Piola divergence identity for smooth $\psi \in C^\infty(\mathbb{T}^3; \mathbb{R}^3)$):* Let $\psi \in C^\infty(\mathbb{R}^3; \mathbb{R}^3)$ be $2\mathbb{Z}^3$-periodic and set $A := D\psi \in \mathbb{R}^{3\times 3}$ ($A_{ij} = \partial_j\psi_i$).
  1. Expanding $\det(I_3 + A)$ by homogeneity degree in $A$ gives $\det(I_3 + A) - 1 = \operatorname{tr} A + \frac{1}{2}\big((\operatorname{tr} A)^2 - \operatorname{tr}(A^2)\big) + \det A$.
  2. At degree $1$: $\operatorname{tr}(D\psi) = \operatorname{div}\psi$.
  3. At degree $2$: $\operatorname{div}\big((\operatorname{div}\psi)\psi - (D\psi)\psi\big) = \partial_i\big((\partial_k\psi_k)\psi_i - (\partial_j\psi_i)\psi_j\big) = (\partial_i\partial_k\psi_k)\psi_i + (\operatorname{div}\psi)^2 - (\partial_i\partial_j\psi_i)\psi_j - (\partial_j\psi_i)(\partial_i\psi_j) = (\operatorname{div}\psi)^2 - \operatorname{tr}\big((D\psi)^2\big)$ by symmetry of $\partial_i\partial_j$.
  4. At degree $3$: Using $(\operatorname{cof} D\psi)_{ij} = \frac{1}{2}\epsilon_{ipq}\epsilon_{jrs}\partial_r\psi_p\partial_s\psi_q$, Piola's cofactor identity $\partial_j(\operatorname{cof} D\psi)_{ij} = \frac{1}{2}\epsilon_{ipq}\epsilon_{jrs}(\partial_j\partial_r\psi_p\partial_s\psi_q + \partial_r\psi_p\partial_j\partial_s\psi_q) \equiv 0$ (antisymmetry of $\epsilon_{jrs}$ against symmetric second partials) gives $\operatorname{div}\big((\operatorname{cof} D\psi)^\top\psi\big) = \partial_j\big((\operatorname{cof} D\psi)_{ij}\psi_i\big) = (\operatorname{cof} D\psi)_{ij}\partial_j\psi_i = 3\det D\psi$.
  Summing (2)–(4) yields the exact divergence identity:
  $$
  \det(I_3 + D\psi) - 1 = \operatorname{div}\!\left(\psi + \frac{1}{2}\Big((\operatorname{div}\psi)\psi - (D\psi)\psi\Big) + \frac{1}{3}(\operatorname{cof} D\psi)^\top\psi\right).
  $$

- *Step 1b (Lifted chamber boundary $\partial\widetilde{C}_b^* \subset \mathbb{R}^3$, orientation matching, and exact surface-Stokes reduction):* Fix any chamber $b \in \{0,\dots,7\}$. Lift $C_b^*$ to its connected fundamental copy $\widetilde{C}_b^* \subset \mathbb{R}^3$ centered at the `A15` Wyckoff cell center (`Gate S22-B3` certifies in 169-bit interval arithmetic $\operatorname{diam}(\widetilde{C}_b^*) \le 1.533038 < 1.80 < 2.0$, with $\operatorname{diam}(\widetilde{C}_{Z_{12}}^*) \le 1.533038$ and $\operatorname{diam}(\widetilde{C}_{Z_{14}}^*) \le 1.513528$). Since $\|\Psi\|_{C^0(\Sigma^*)} \le C_{\mathrm{slice}}\delta \le 0.05$, the deformed lifted closed surface $(\mathrm{Id} + \Psi)(\partial\widetilde{C}_b^*) \subset \mathbb{R}^3$ has diameter $< 1.70 < 2.0$, so the covering projection $\pi : \mathbb{R}^3 \to \mathbb{T}^3 = (\mathbb{R}/2\mathbb{Z})^3$ restricts injectively and measure-preservingly to the bounded region $\widetilde{C}_b \subset \mathbb{R}^3$ enclosed by $(\mathrm{Id} + \Psi)(\partial\widetilde{C}_b^*)$ ($\pi(\widetilde{C}_b) = C_b$). By **Lemma C3(3)**, each face map $y \in \overline{\Omega}_f \mapsto \widetilde{x}_f^*(y) + \Psi(y)$ ($\widetilde{x}_f^*$ denoting the continuous lift of $x_f^*$ on $\partial\widetilde{C}_b^*$, with $\partial_{y_a}\widetilde{x}_f^* = \partial_{y_a} x_f^*$) is an orientation-preserving $C^{1,\alpha}$ diffeomorphism onto the lifted face $\overline{\widetilde{f}} \subset \partial\widetilde{C}_b$, whose outward area-weighted normal vector element relative to $\widetilde{C}_b$ is $\sigma_{b,f}\big(\partial_{y_1}(\widetilde{x}_f^* + \Psi) \times \partial_{y_2}(\widetilde{x}_f^* + \Psi)\big) = \sigma_{b,f}\big(N_{0,f} + N_{1,f}(\Psi) + N_{2,f}(\Psi)\big)$! Applying the 3D Gauss–Green theorem to the constant-divergence vector field $\frac{1}{3} z$ ($\operatorname{div}_z(\frac{1}{3}z) \equiv 1$) on the piecewise-$C^{1,\alpha}$ Lipschitz domain $\widetilde{C}_b$ (and on $\widetilde{C}_b^*$) gives
  $$
  \mathcal{L}^3(C_b) - \mathcal{L}^3(C_b^*) = \frac{1}{3}\sum_{f=1}^{54}\sigma_{b,f}\int_{\Omega_f} \Big[(\widetilde{x}_f^* + \Psi)\cdot\big(N_{0,f} + N_{1,f}(\Psi) + N_{2,f}(\Psi)\big) - \widetilde{x}_f^*\cdot N_{0,f}\Big]\,dy.
  $$
  Now take any smooth periodic approximant $\psi = \Psi^{(m)} \in C^\infty(\mathbb{T}^3; \mathbb{R}^3)$ from **Lemma C5** (lifted $2\mathbb{Z}^3$-periodically to $\mathbb{R}^3$). On every face chart $\Omega_f \subset \mathbb{R}^2$ ($y_1, y_2$), writing $y_* := \widetilde{x}_f^*$, direct differentiation and the scalar triple-product cyclic rule $A\cdot(B\times C) = B\cdot(C\times A) = C\cdot(A\times B)$ yield the exact pointwise identity (matching Step 1a's Piola flux across $\partial\widetilde{C}_b^*$):
  - *Degree 1:* $\partial_{y_1}\big[y_*\cdot(\psi\times\partial_{y_2} y_*)\big] + \partial_{y_2}\big[y_*\cdot(\partial_{y_1} y_*\times\psi)\big] = \partial_{y_1} y_*\cdot(\psi\times\partial_{y_2} y_*) + \partial_{y_2} y_*\cdot(\partial_{y_1} y_*\times\psi) + y_*\cdot(\partial_{y_1}\psi\times\partial_{y_2} y_* + \partial_{y_1} y_*\times\partial_{y_2}\psi) + y_*\cdot(\psi\times\partial_{y_1 y_2}^2 y_* + \partial_{y_1 y_2}^2 y_*\times\psi) = -2\psi\cdot N_{0,f} + y_*\cdot N_{1,f}(\psi) + 0$, so
    $$
    \frac{1}{3}\big(\psi\cdot N_{0,f} + y_*\cdot N_{1,f}(\psi)\big) - \psi\cdot N_{0,f} = \frac{1}{3}\partial_{y_1}\big[y_*\cdot(\psi\times\partial_{y_2} y_*)\big] + \frac{1}{3}\partial_{y_2}\big[y_*\cdot(\partial_{y_1} y_*\times\psi)\big].
    $$
  - *Degree 2:* $\partial_{y_1}\big[y_*\cdot(\psi\times\partial_{y_2}\psi)\big] + \partial_{y_2}\big[y_*\cdot(\partial_{y_1}\psi\times\psi)\big] = \partial_{y_1} y_*\cdot(\psi\times\partial_{y_2}\psi) + \partial_{y_2} y_*\cdot(\partial_{y_1}\psi\times\psi) + 2 y_*\cdot(\partial_{y_1}\psi\times\partial_{y_2}\psi) + y_*\cdot(\psi\times\partial_{y_1 y_2}^2\psi + \partial_{y_1 y_2}^2\psi\times\psi) = -\psi\cdot N_{1,f}(\psi) + 2 y_*\cdot N_{2,f}(\psi) + 0$, so
    $$
    \frac{1}{3}\big(\psi\cdot N_{1,f}(\psi) + y_*\cdot N_{2,f}(\psi)\big) - \frac{1}{2}\psi\cdot N_{1,f}(\psi) = \frac{1}{6}\partial_{y_1}\big[y_*\cdot(\psi\times\partial_{y_2}\psi)\big] + \frac{1}{6}\partial_{y_2}\big[y_*\cdot(\partial_{y_1}\psi\times\psi)\big].
    $$
  - *Degree 3:* $\frac{1}{3}\psi\cdot N_{2,f}(\psi) - \frac{1}{3}\psi\cdot N_{2,f}(\psi) \equiv 0$.
  Integrating over $\Omega_f$ and applying Green's theorem converts the difference on each face $\widetilde{f}^* \subset \partial\widetilde{C}_b^*$ into the intrinsic boundary 1-form line integral
  $$
  \sigma_{b,f}\oint_{\partial\widetilde{f}^*} \frac{1}{3}\,y_*\cdot\left(\psi\times dy_* + \frac{1}{2}\,\psi\times d\psi\right),
  $$
  oriented along the induced boundary orientation of $\sigma_{b,f}\widetilde{f}^*$. Because $\partial\widetilde{C}_b^*$ is a **closed oriented piecewise-smooth 2-cycle in $\mathbb{R}^3$** ($\partial(\partial\widetilde{C}_b^*) = 0$: every edge $\tilde{e}^* \subset \partial\widetilde{C}_b^*$ is shared by **exactly two** faces $\widetilde{f}_1^*, \widetilde{f}_2^*$ of $\partial\widetilde{C}_b^*$ whose outward orientations $\sigma_{b,f_1}, \sigma_{b,f_2}$ induce **opposite** orientations along $\tilde{e}^*$, while both the lifted position $y_* \in \mathbb{R}^3$ and the periodic field $\psi(y_*)$ are single-valued along $\tilde{e}^*$!), summing over all faces $f \subset \partial C_b^*$ cancels all boundary line integrals identically to zero:
  $$
  \frac{1}{3}\sum_{f=1}^{54}\sigma_{b,f}\int_{\Omega_f} \Big[(\widetilde{x}_f^* + \Psi^{(m)})\cdot\big(N_{0,f} + N_{1,f}(\Psi^{(m)}) + N_{2,f}(\Psi^{(m)})\big) - \widetilde{x}_f^*\cdot N_{0,f}\Big]\,dy
  = \sum_{f=1}^{54}\sigma_{b,f}\int_{\Omega_f} \Psi^{(m)}\cdot\left(N_{0,f} + \frac{1}{2} N_{1,f}(\Psi^{(m)}) + \frac{1}{3} N_{2,f}(\Psi^{(m)})\right) dy.
  $$
  Passing to the limit $m \to \infty$: by **Lemma C5**, $\|\Psi^{(m)} - \Psi\|_{C^0(\Sigma^*)} \to 0$ and $\sum_{f=1}^{54}\|\nabla_{y}\Psi^{(m)} - \nabla_{y}\Psi\|_{L^2(\Omega_f)} \to 0$, which imply $N_{1,f}(\Psi^{(m)}) \to N_{1,f}(\Psi)$ strongly in $L^2(\Omega_f)$ and $N_{2,f}(\Psi^{(m)}) \to N_{2,f}(\Psi)$ strongly in $L^1(\Omega_f)$. Since $\widetilde{x}_f^* \in L^\infty(\Omega_f)$ and $\sup_m \|\Psi^{(m)}\|_{C^0(\Sigma^*)} < \infty$, both sides pass continuously to $\Psi$, proving Part (1) (cross-checked numerically to $5.28\times 10^{-13} \le 10^{-12}$ across all 8 cells in `Gate S22-D`).

#### Part (2): Exact Lagrangian Expansion, Stationarity, Second Variation, and $A_f$-Free Cubic Remainder

Because $\mathcal{L}^3(C_b) = 1 = \mathcal{L}^3(C_b^*)$ for every $b \in \{0,\dots,7\}$, subtracting $\sum_{b=0}^7 p_b^*\big(\mathcal{L}^3(C_b) - \mathcal{L}^3(C_b^*)\big) = 0$ and rewriting $\sum_{b=0}^7 p_b^*\sigma_{b,f} = p_{c_{\mathrm{out}}(f)}^* - p_{c_{\mathrm{in}}(f)}^* = \Delta p_f^*$ via Part (1) gives the exact equality
$$
\mathcal{A}(\Sigma) - \mathcal{A}(\Sigma^*) = \sum_{f=1}^{54}\int_{\Omega_f} \Big(\big|N_{0,f} + N_{1,f}(\Psi) + N_{2,f}(\Psi)\big| - |N_{0,f}|\Big)\,dy - \sum_{f=1}^{54}\Delta p_f^*\int_{\Omega_f} \Psi\cdot\left(N_{0,f} + \frac{1}{2} N_{1,f}(\Psi) + \frac{1}{3} N_{2,f}(\Psi)\right) dy.
$$
On each face $\Omega_f$, set $J_0 := |N_{0,f}| \ge 1$, $\nu_f^* = N_{0,f} / J_0$, and decompose the normalized first- and second-order normal increments into normal and tangential parts:
$$
a_1(\psi) := \nu_f^*\cdot\frac{N_{1,f}(\psi)}{J_0}, \qquad \mathbf{b}_1(\psi) := \frac{N_{1,f}(\psi)}{J_0} - a_1(\psi)\nu_f^*, \qquad \mathbf{c}_2(\psi) := \frac{N_{2,f}(\psi)}{J_0}.
$$
Notice that $a_1(\psi), \mathbf{b}_1(\psi)$ depend **only** on first derivatives $(\partial_{y_a} x_f^*, \partial_{y_a}\psi)$ ($|a_1(\psi)| + |\mathbf{b}_1(\psi)| \le C|\nabla_y\psi|$) and $\mathbf{c}_2(\psi)$ depends **only** on $\partial_{y_1}\psi \times \partial_{y_2}\psi$ ($|\mathbf{c}_2(\psi)| \le |\nabla_y\psi|^2$) — **no second fundamental form $A_{f^*}$ or second derivative $D^2 u_f^*$ appears anywhere in $a_1, \mathbf{b}_1, \mathbf{c}_2$!** Expanding $J_0^{-2}|N_{0,f} + N_{1,f}(\psi) + N_{2,f}(\psi)|^2 = |\nu_f^* + (a_1\nu_f^* + \mathbf{b}_1) + \mathbf{c}_2|^2 = 1 + \Xi(\psi)$ yields
$$
\Xi(\psi) = 2 a_1 + \xi_2 + \xi_3, \qquad \xi_2 := a_1^2 + |\mathbf{b}_1|^2 + 2\nu_f^*\cdot\mathbf{c}_2, \qquad \xi_3 := 2 a_1(\nu_f^*\cdot\mathbf{c}_2) + 2\mathbf{b}_1\cdot\mathbf{c}_2 + |\mathbf{c}_2|^2.
$$
Using the exact scalar Taylor formula $\sqrt{1 + \Xi} - 1 = \frac{1}{2}\Xi - \frac{1}{8}\Xi^2 + r_{\sqrt{}}(\Xi)$ where $r_{\sqrt{}}(\Xi) := \frac{\Xi^3}{16}\int_0^1 \frac{3(1-t)^2}{(1 + t\Xi)^{5/2}}\,dt$, observe the exact cancellation $\frac{1}{2}(a_1^2) - \frac{1}{8}(2a_1)^2 \equiv 0$, which isolates the linear, quadratic, and cubic+ terms:
$$
\sqrt{1 + \Xi(\psi)} - 1 = a_1(\psi) + \frac{1}{2}\Big(|\mathbf{b}_1(\psi)|^2 + 2\nu_f^*\cdot\mathbf{c}_2(\psi)\Big) + \rho_3(\psi),
$$
$$
\rho_3(\psi) := \frac{1}{2}\xi_3 - \frac{1}{8}\Big(4 a_1\xi_2 + 4 a_1\xi_3 + (\xi_2 + \xi_3)^2\Big) + r_{\sqrt{}}(\Xi).
$$
Substituting this into $\mathcal{A}(\Sigma) - \mathcal{A}(\Sigma^*)$ yields $\mathcal{A}(\Sigma) - \mathcal{A}(\Sigma^*) = \mathcal{B}_1(\Psi) + \frac{1}{2}\mathcal{B}_2(\Psi, \Psi) + \mathcal{R}_3(\Psi)$, where:
$$
\mathcal{B}_1(\psi) := \sum_{f=1}^{54}\int_{\Omega_f} \Big(J_0\,a_1(\psi) - \Delta p_f^*\,\psi\cdot N_{0,f}\Big)\,dy,
$$
$$
\mathcal{B}_2(\psi, \psi) := \sum_{f=1}^{54}\int_{\Omega_f} \Big(J_0\big(|\mathbf{b}_1(\psi)|^2 + 2\nu_f^*\cdot\mathbf{c}_2(\psi)\big) - \Delta p_f^*\,\psi\cdot N_{1,f}(\psi)\Big)\,dy,
$$
$$
\mathcal{R}_3(\psi) := \sum_{f=1}^{54}\int_{\Omega_f} \left(J_0\,\rho_3(\psi) - \frac{1}{3}\Delta p_f^*\,\psi\cdot N_{2,f}(\psi)\right) dy.
$$

1. **Exact vanishing $\mathcal{B}_1(\Psi) = 0$ and exact second-variation identification $\mathcal{B}_2(\Psi, \Psi) = Q_{\Sigma^*}(\varphi_\Psi, \varphi_\Psi)$:**
   Let $\{\Psi^{(m)}\}_{m=1}^\infty \subset C^\infty(\mathbb{T}^3; \mathbb{R}^3)$ be the smooth periodic sequence from **Lemma C5** converging to $\Psi$ in $C^0(\Sigma^*) \cap \bigoplus_{f=1}^{54} H^1(f^*)$. For each fixed $m$ and $t \in (-\varepsilon_m, \varepsilon_m)$, consider the smooth ambient deformation $x \mapsto x + t\Psi^{(m)}(x)$: by Step 1b, the first and second derivatives at $t = 0$ of the area–volume Lagrangian $\mathcal{L}((\mathrm{Id} + t\Psi^{(m)})(\Sigma^*)) = \mathcal{A}((\mathrm{Id} + t\Psi^{(m)})(\Sigma^*)) - \sum_{b=0}^7 p_b^*\mathcal{V}_b((\mathrm{Id} + t\Psi^{(m)})(C_b^*))$ are precisely $\mathcal{B}_1(\Psi^{(m)})$ and $\mathcal{B}_2(\Psi^{(m)}, \Psi^{(m)})$. By frozen `Spec S21` **Theorem I.1 (`S1`)** and **Theorem II.1 (`S3`)** (`S21_analytic_S1_S3_S8_and_LM2017_gap.md`, §I.3 and §II.1, audited `[P]` in `Audit V11` — note that Theorem II.1 holds for **all** $\psi \in C^2(\mathbb{T}^3; \mathbb{R}^3)$ without any zero-flux restriction!), we have for every $m \ge 1$:
   $$
   \mathcal{B}_1(\Psi^{(m)}) = \delta\mathcal{L}(\Sigma^*)[\Psi^{(m)}] = 0, \qquad \mathcal{B}_2(\Psi^{(m)}, \Psi^{(m)}) = \delta^2\mathcal{L}(\Sigma^*)[\Psi^{(m)}, \Psi^{(m)}] = Q_{\Sigma^*}(\varphi_{\Psi^{(m)}}, \varphi_{\Psi^{(m)}}).
   $$
   Now pass to the limit $m \to \infty$:
   - Directly from the integral definitions of $\mathcal{B}_1$ and $\mathcal{B}_2$ (where $|a_1(\psi)|, |\mathbf{b}_1(\psi)|, |N_{1,f}(\psi)| \le C|\nabla_y\psi| \in L^2(\Omega_f)$ and $|\mathbf{c}_2(\psi)| \le |\nabla_y\psi|^2 \in L^1(\Omega_f)$), strong convergence $\Psi^{(m)} \to \Psi$ in $\bigoplus_{f=1}^{54} H^1(f^*)$ immediately implies $\mathcal{B}_1(\Psi) = \lim_{m\to\infty}\mathcal{B}_1(\Psi^{(m)}) = 0$ and $\mathcal{B}_2(\Psi, \Psi) = \lim_{m\to\infty}\mathcal{B}_2(\Psi^{(m)}, \Psi^{(m)})$.
   - On the right-hand side, $\varphi_{\Psi^{(m)}} - \varphi_\Psi = (\Psi^{(m)} - \Psi)\cdot\nu^*$ satisfies $\|\varphi_{\Psi^{(m)}} - \varphi_\Psi\|_{L^2(\Sigma^*)} \le \sqrt{\mathcal{A}(\Sigma^*)}\|\Psi^{(m)} - \Psi\|_{C^0(\Sigma^*)} \to 0$ and, on each face $f^*$,
     $$
     \|\nabla_{f^*}(\varphi_{\Psi^{(m)}} - \varphi_\Psi)\|_{L^2(f^*)} \le \|\nabla_{f^*}(\Psi^{(m)} - \Psi)\|_{L^2(f^*)} + \|A_{f^*}\|_{L^2(f^*)}\,\|\Psi^{(m)} - \Psi\|_{C^0(\Sigma^*)} \to 0
     $$
     (since $|A_{f^*}| \in L^3(f^*) \subset L^2(f^*)$ by Lemma 1.1). Thus $\varphi_{\Psi^{(m)}} \to \varphi_\Psi$ strongly in $\mathcal{H}^1_{\mathrm{coup}}(\Sigma^*)$. By frozen `Spec S21` **`S8` Hilbert continuity** $|Q_{\Sigma^*}(u, v)| \le M_Q\|u\|_{H^1(\Sigma^*)}\|v\|_{H^1(\Sigma^*)}$ ($M_Q \le 36.07525817$), $Q_{\Sigma^*}(\varphi_{\Psi^{(m)}}, \varphi_{\Psi^{(m)}}) \to Q_{\Sigma^*}(\varphi_\Psi, \varphi_\Psi)$, proving $\mathcal{B}_2(\Psi, \Psi) = Q_{\Sigma^*}(\varphi_\Psi, \varphi_\Psi)$.
2. **$A_f$-free cubic remainder bound:** By **Lemma C3(3)**, $\max_f \|\Psi\|_{C^1(\overline{f^*})} \le C_{\mathrm{slice}}\delta$. Decreasing $\delta_1 > 0$ if needed so that $|\Xi(\Psi)(y)| \le \frac{1}{2}$ everywhere on $\overline{\Omega}_f$, we have $(1 - |\Xi|)^{-5/2} \le 2^{5/2} < 6$, so $|r_{\sqrt{}}(\Xi)| \le |\Xi|^3 \le C|\nabla_y\Psi|^3$ and hence
   $$
   |\rho_3(\Psi)(y)| \le C'\,|\nabla_y\Psi(y)|^3 \le C'\,C_{\mathrm{slice}}\delta\,|\nabla_y\Psi(y)|^2 \qquad \forall\, y \in \overline{\Omega}_f.
   $$
   Meanwhile, $|\Delta p_f^*\,\Psi(y)\cdot N_{2,f}(\Psi)(y)| \le |\Delta p^*|\,\|\Psi\|_{C^0(\Sigma^*)}\,|\nabla_y\Psi(y)|^2 \le |\Delta p^*|\,C_{\mathrm{slice}}\delta\,|\nabla_y\Psi(y)|^2$. Integrating over $\Omega_f$, summing over $f = 1,\dots,54$, and applying **Lemma C3(5)** ($\sum_{f=1}^{54}\|\Psi\|_{H^1(f^*)} \le C_{\mathrm{slave}}\|\varphi_\Psi\|_{H^1(\Sigma^*)}$) yields $|\mathcal{R}_3(\Psi)| \le C_3\delta\sum_{f=1}^{54}\|\Psi\|_{H^1(f^*)}^2 \le C_3 C_{\mathrm{slave}}^2 \delta\,\|\varphi_\Psi\|_{H^1(\Sigma^*)}^2$. $\blacksquare$

---

## 9. Lemma C7: 7-Dimensional Smooth Face-Interior Volume-Flux Right Inverse & `S8` Quadratic Drift Absorption

Let $\mathbb{R}_0^8 := \big\{v = (v_0,\dots,v_7) \in \mathbb{R}^8 : \sum_{b=0}^7 v_b = 0\big\} \cong \mathbb{R}^7$, and define the linear flux-and-translation operator $\Lambda = (\Phi_{\mathrm{vol}}, \Pi_{T_{1u}}) : \mathcal{H}^1_{\mathrm{coup}}(\Sigma^*) \to \mathbb{R}_0^8 \times \mathbb{R}^3$ by
$$
\Phi_{\mathrm{vol}}(u) := \left(\sum_{f=1}^{54} \sigma_{b,f}\int_{f^*} u_f\,d\mathcal{H}^2\right)_{b=0}^7 \in \mathbb{R}_0^8, \qquad \Pi_{T_{1u}}(u) := \left(\int_{\Sigma^*} u\,(e_k\cdot\nu^*)\,d\mathcal{H}^2\right)_{k=1}^3 \in \mathbb{R}^3.
$$
(Note $\sum_{b=0}^7 (\Phi_{\mathrm{vol}}(u))_b = \sum_{f=1}^{54}(\sum_{b=0}^7 \sigma_{b,f})\int_{f^*} u_f\,d\mathcal{H}^2 \equiv 0$ because every face $f^*$ has $\sigma_{c_{\mathrm{out}}(f),f} + \sigma_{c_{\mathrm{in}}(f),f} = (+1) + (-1) = 0$.) Recall the volume-preserving coupled space $\mathcal{V}_0(\Sigma^*) := \{u \in \mathcal{H}^1_{\mathrm{coup}}(\Sigma^*) : \Phi_{\mathrm{vol}}(u) = 0\}$.

> **Lemma C7 (Face-Interior Volume-Flux Right Inverse & `S8` Coercivity Absorption).**
> 1. **Rank-10 Surjectivity & Concrete Certified 7D Basis:** *The restriction $\Lambda|_{C_c^\infty(\Sigma_{\mathrm{reg}}^*)} : C_c^\infty(\Sigma_{\mathrm{reg}}^*) \to \mathbb{R}_0^8 \times \mathbb{R}^3$ is surjective ($\operatorname{rank}\Lambda = 10$). Specifically, there exists an explicit 7-element smooth face-interior basis $\{\zeta_1,\dots,\zeta_7\} \subset C_c^\infty(\Sigma_{\mathrm{reg}}^*) \cap T_{1u}(\Sigma^*)^{\perp_{L^2}}$ (supported strictly on interior disks of $F_3^*$ and antipodal $F_1^*$ pairs, vanishing identically on $\Sigma_Y^* \cup \Sigma_T^*$, and certified in 169-bit interval arithmetic on true $\Sigma^*$ in `Gate S22-B4` with $\max_j\|\zeta_j\|_{H^1(\Sigma^*)} \le 1.340568$ and $7\times 7$ condition number $\kappa \le 3.2240$) such that $\Phi_{\mathrm{vol}}|_{\operatorname{span}\{\zeta_1,\dots,\zeta_7\}} : \operatorname{span}\{\zeta_1,\dots,\zeta_7\} \to \mathbb{R}_0^8$ is a linear isomorphism with right inverse $\mathcal{R}_{\mathrm{vol}} : \mathbb{R}_0^8 \to \operatorname{span}\{\zeta_1,\dots,\zeta_7\} \subset C_c^\infty(\Sigma_{\mathrm{reg}}^*) \cap T_{1u}(\Sigma^*)^{\perp_{L^2}}$ satisfying $\|\mathcal{R}_{\mathrm{vol}}(v)\|_{H^1(\Sigma^*)} \le C_{\mathrm{right}}|v|_2$ ($C_{\mathrm{right}} \le 198.8686$).*
> 2. **Splitting & Quadratic Volume-Drift Absorption:** *Let $\mathcal{E} \in \mathcal{C}_{\delta,\alpha}(\Sigma^*)$ ($0 < \delta \le \delta_2$), let $a_* \in B_{C_{\mathrm{cen}}\delta}(0)$ be the centering translation from Lemma C4, and let $\Psi := \Psi_{\Sigma - a_*}$ and $\varphi_\Psi := (\Psi\cdot\nu_f^*)_{f=1}^{54} \in \mathcal{H}^1_{\mathrm{coup}}(\Sigma^*) \cap T_{1u}(\Sigma^*)^{\perp_{L^2}}$. Setting $\varphi_{\mathrm{vol}} := \mathcal{R}_{\mathrm{vol}}(\Phi_{\mathrm{vol}}(\varphi_\Psi))$ and $\varphi_0 := \varphi_\Psi - \varphi_{\mathrm{vol}}$, we have $\varphi_0 \in \mathcal{V}_0(\Sigma^*) \cap T_{1u}(\Sigma^*)^{\perp_{L^2}}$,*
>    $$
>    \|\varphi_{\mathrm{vol}}\|_{H^1(\Sigma^*)} \le C_{\mathrm{flux}}\,\delta\,\|\varphi_\Psi\|_{H^1(\Sigma^*)},
>    $$
>    *and using frozen `Spec S21` `S8` ($c_0 \ge 0.0286579887$, $M_Q \le 36.07525817$), there exists $C_Q > 0$ depending only on $(\Sigma^*, \alpha)$ such that*
>    $$
>    Q_{\Sigma^*}(\varphi_\Psi, \varphi_\Psi) \ge \big(c_0 - C_Q\,\delta\big)\,\|\varphi_\Psi\|_{H^1(\Sigma^*)}^2.
>    $$

### Proof of Lemma C7

**(1) 5-line orthogonality proof of surjectivity & concrete `Gate S22-B4` basis.** Suppose $(c, a) \in \mathbb{R}_0^8 \times \mathbb{R}^3$ satisfies $\langle c, \Phi_{\mathrm{vol}}(\zeta)\rangle_{\mathbb{R}^8} + \langle a, \Pi_{T_{1u}}(\zeta)\rangle_{\mathbb{R}^3} = 0$ for all $\zeta \in C_c^\infty(\Sigma_{\mathrm{reg}}^*)$. Testing against $\zeta \in C_c^\infty(f^*)$ on each open face $f^*$ yields $(c_{c_{\mathrm{out}}(f)} - c_{c_{\mathrm{in}}(f)}) + a\cdot\nu_f^*(x) = 0$ pointwise on $f^*$ for all $f \in \{1,\dots,54\}$. Define the piecewise-constant function $\sigma_{\mathbf{c}} \in L^2(\Sigma^*)$ by $\sigma_{\mathbf{c}}|_{f^*} := c_{c_{\mathrm{out}}(f)} - c_{c_{\mathrm{in}}(f)}$; by the 3D Gauss–Green theorem on each cell $C_b^*$,
$$
\big\langle \sigma_{\mathbf{c}},\, a\cdot\nu^*\big\rangle_{L^2(\Sigma^*)} = \sum_{b=0}^7 c_b \int_{\partial C_b^*} a\cdot\nu_{C_b^*}\,d\mathcal{H}^2 = \sum_{b=0}^7 c_b \int_{C_b^*} \operatorname{div}(a)\,dx = 0.
$$
Taking the $L^2(\Sigma^*)$ inner product of $\sigma_{\mathbf{c}} + a\cdot\nu^* = 0$ with $a\cdot\nu^*$ therefore gives $0 = \langle \sigma_{\mathbf{c}}, a\cdot\nu^*\rangle_{L^2(\Sigma^*)} + \langle a\cdot\nu^*, a\cdot\nu^*\rangle_{L^2(\Sigma^*)} = a^\top M_{T_{1u}} a \ge 7.05111732\,|a|^2$, forcing $a = 0$. Consequently $c_{c_{\mathrm{out}}(f)} = c_{c_{\mathrm{in}}(f)}$ across all 54 shared faces; since the 8-cell adjacency graph on $\mathbb{T}^3$ is connected (`Gate S22-B4`, Laplacian Fiedler eigenvalue $\lambda_2 = 12.0 > 0$) and $\sum_{b=0}^7 c_b = 0$, we obtain $c = 0$, proving $\Lambda(C_c^\infty(\Sigma_{\mathrm{reg}}^*)) = \mathbb{R}_0^8 \times \mathbb{R}^3$. Explicitly, `Gate S22-B4` certifies 7 smooth radial-bump functions $\{\zeta_1,\dots,\zeta_7\} \subset C_c^\infty(\Sigma_{\mathrm{reg}}^*)$ ($\zeta_1,\zeta_2,\zeta_3$ supported on disks of radius $0.20 < h_{\min,F_3} = 0.3278$ on the three parallel $F_3^*$ pairs $\{2,3\}, \{4,5\}, \{6,7\}$ with equal outward signs from $c_{\mathrm{out}} \to c_{\mathrm{in}}$ on each pair — equivalently, opposite signs relative to the fixed ambient axis $+e_k$; $\zeta_4,\dots,\zeta_7$ supported on disks of radius $0.18 < h_{\min,F_1} = 0.2910$ on inversion-symmetric antipodal $F_1^*$ pairs around $Z_{12}$ cells $0$ and $1$ with equal outward signs, which are **identically** $L^2(\Sigma^*)$-orthogonal to $T_{1u}(\Sigma^*)$ by $Pm\bar{3}n$ inversion symmetry of true $\Sigma^*$, verified programmatically from the 54-face incidence table in `Gate S22-B4`), certifying rank-7 flux isomorphism with $\sigma_{\min}(\Phi_{\mathrm{vol}}|_{\operatorname{span}\{\zeta_j\}}) \ge 0.01783494 > 0$, $\kappa_{7\times 7} \le 3.2240$, $\max_j\|\zeta_j\|_{H^1(\Sigma^*)} \le 1.340568$, and $C_{\mathrm{right}} := \sqrt{7}\max_j\|\zeta_j\|_{H^1} / \sigma_{\min} \le 198.8686$ (augmenting with 3 parallel-$F_3^*$ sum modes confirms the full rank-10 surjectivity of $\Lambda$).

**(2) Splitting and `S8` quadratic drift absorption.** Because $\Sigma - a_*$ preserves all 8 cell volumes ($\mathcal{L}^3(C_b - a_*) = 1 = \mathcal{L}^3(C_b^*)$), **Lemma C6(1)** expresses each linear volume flux of $\varphi_\Psi$ purely in terms of quadratic and cubic 2-skeleton terms:
$$
\big(\Phi_{\mathrm{vol}}(\varphi_\Psi)\big)_b = -\sum_{f=1}^{54}\sigma_{b,f}\int_{\Omega_f} \Psi\cdot\left(\frac{1}{2} N_{1,f}(\Psi) + \frac{1}{3} N_{2,f}(\Psi)\right) dy \qquad (b = 0,\dots,7).
$$
Since $\|\Psi\|_{C^1(\overline{f^*})} \le C_{\mathrm{slice}}(1 + C_{\mathrm{tr},0} C_{\mathrm{cen}})\delta =: \widetilde{C}_{\mathrm{slice}}\delta$, Cauchy–Schwarz on each face $\Omega_f$ gives $|\int_{\Omega_f}\Psi\cdot N_{1,f}(\Psi)\,dy| \le C\|\Psi\|_{L^2(f^*)}\|\nabla_{f^*}\Psi\|_{L^2(f^*)} \le C'\delta\|\Psi\|_{H^1(f^*)}$ (indeed, even sharper: $\|\Psi\|_{L^\infty}\|\nabla_{f^*}\Psi\|_{L^1} \le C''\delta\|\Psi\|_{H^1(f^*)}$, and $|\int_{\Omega_f}\Psi\cdot N_{2,f}(\Psi)\,dy| \le C\|\Psi\|_{C^0}\|\nabla_{f^*}\Psi\|_{L^2}^2 \le C'''\delta^2\|\Psi\|_{H^1(f^*)}$). Applying **Lemma C3(5)** ($\sum_f\|\Psi\|_{H^1(f^*)} \le C_{\mathrm{slave}}\|\varphi_\Psi\|_{H^1(\Sigma^*)}$) yields $|\Phi_{\mathrm{vol}}(\varphi_\Psi)|_2 \le C_{\mathrm{vol}}\delta\,\|\varphi_\Psi\|_{H^1(\Sigma^*)}$, so $\varphi_{\mathrm{vol}} := \mathcal{R}_{\mathrm{vol}}(\Phi_{\mathrm{vol}}(\varphi_\Psi)) \in C_c^\infty(\Sigma_{\mathrm{reg}}^*) \cap T_{1u}(\Sigma^*)^{\perp_{L^2}} \subset \mathcal{H}^1_{\mathrm{coup}}(\Sigma^*)$ satisfies
$$
\|\varphi_{\mathrm{vol}}\|_{H^1(\Sigma^*)} \le C_{\mathrm{right}}\,|\Phi_{\mathrm{vol}}(\varphi_\Psi)|_2 \le C_{\mathrm{right}} C_{\mathrm{vol}}\,\delta\,\|\varphi_\Psi\|_{H^1(\Sigma^*)} =: C_{\mathrm{flux}}\,\delta\,\|\varphi_\Psi\|_{H^1(\Sigma^*)}.
$$
Setting $\varphi_0 := \varphi_\Psi - \varphi_{\mathrm{vol}}$, we have:
- $\varphi_0 \in \mathcal{H}^1_{\mathrm{coup}}(\Sigma^*)$ (since $\varphi_{\mathrm{vol}}$ vanishes identically on $\Sigma_Y^*$),
- $\Phi_{\mathrm{vol}}(\varphi_0) = \Phi_{\mathrm{vol}}(\varphi_\Psi) - \Phi_{\mathrm{vol}}(\mathcal{R}_{\mathrm{vol}}(\Phi_{\mathrm{vol}}(\varphi_\Psi))) = 0 \implies \varphi_0 \in \mathcal{V}_0(\Sigma^*)$, and
- $\varphi_0 \perp_{L^2(\Sigma^*)} T_{1u}(\Sigma^*)$ (since both $\varphi_\Psi$ and $\varphi_{\mathrm{vol}}$ belong to $T_{1u}(\Sigma^*)^{\perp_{L^2}}$ by Lemma C4 and Part (1)).

Assume $C_{\mathrm{flux}}\delta \le \frac{1}{2}$, so $(1 - C_{\mathrm{flux}}\delta)\|\varphi_\Psi\|_{H^1(\Sigma^*)} \le \|\varphi_0\|_{H^1(\Sigma^*)} \le (1 + C_{\mathrm{flux}}\delta)\|\varphi_\Psi\|_{H^1(\Sigma^*)}$. By frozen `Spec S21` **Theorem 20B / `S8`** (`S21_gate20b_theorem20b_certificate.json` & `S21_analytic_S1_S3_S8_and_LM2017_gap.md`, §III), $Q_{\Sigma^*}(\varphi_0, \varphi_0) \ge c_0\|\varphi_0\|_{H^1(\Sigma^*)}^2$ ($c_0 \ge 0.0286579887$) and $|Q_{\Sigma^*}(u, v)| \le M_Q\|u\|_{H^1(\Sigma^*)}\|v\|_{H^1(\Sigma^*)}$ ($M_Q \le 36.07525817$). Expanding $Q_{\Sigma^*}(\varphi_0 + \varphi_{\mathrm{vol}}, \varphi_0 + \varphi_{\mathrm{vol}})$ gives
$$
\begin{aligned}
Q_{\Sigma^*}(\varphi_\Psi, \varphi_\Psi) &= Q_{\Sigma^*}(\varphi_0, \varphi_0) + 2 Q_{\Sigma^*}(\varphi_0, \varphi_{\mathrm{vol}}) + Q_{\Sigma^*}(\varphi_{\mathrm{vol}}, \varphi_{\mathrm{vol}}) \\
&\ge c_0(1 - C_{\mathrm{flux}}\delta)^2\|\varphi_\Psi\|_{H^1(\Sigma^*)}^2 - 2 M_Q(1 + C_{\mathrm{flux}}\delta) C_{\mathrm{flux}}\delta\,\|\varphi_\Psi\|_{H^1(\Sigma^*)}^2 - M_Q C_{\mathrm{flux}}^2\delta^2\,\|\varphi_\Psi\|_{H^1(\Sigma^*)}^2 \\
&\ge \Big(c_0 - \big(2 c_0 + \tfrac{7}{2} M_Q\big) C_{\mathrm{flux}}\,\delta\Big)\,\|\varphi_\Psi\|_{H^1(\Sigma^*)}^2 =: \big(c_0 - C_Q\,\delta\big)\,\|\varphi_\Psi\|_{H^1(\Sigma^*)}^2. \qquad \blacksquare
\end{aligned}
$$

---

## 10. Main Theorem S22.1 and Corollary S22.2: Computer-Assisted, Symmetry-Free Nonlinear Local Minimality, Translation Rigidity, and Quantitative $L^1(\mathbb{T}^3)$ Stability within $\mathcal{C}_{\delta_0',\alpha}(\Sigma^*)$

> **Theorem S22.1 (Symmetry-Free Nonlinear Local Minimality of Certified Weaire–Phelan `A15` on $\mathbb{T}^3$).** *Fix any Hölder exponent $\alpha \in (0, \alpha_{\max})$ (where $\alpha_{\max} \ge \alpha_{\max}^{\mathrm{cert}} = 0.64230986 > 0.50$). Conditional on the certified computer-assisted interval bounds of Theorems 20A, 20B (`Spec S21`) and `Gate S22-B`, there exist strictly positive constants $\delta_0 > 0$, $C_{\mathrm{cen}} > 0$, and $c_{\mathrm{nl}} := \frac{c_0}{4} \ge 0.00716449 > 0$ depending only on $(\Sigma^*, \alpha)$ (with $\delta_0, C_{\mathrm{cen}}, C_{\mathrm{slave}}$ qualitative) such that for **every** equal-volume periodic 8-chamber competitor $\mathcal{E} = (C_0,\dots,C_7) \in \mathcal{C}_{\delta_0,\alpha}(\Sigma^*)$ with interface $\Sigma = \partial\mathcal{E} \subset \mathbb{T}^3$ (with **no** symmetry constraint on $\mathcal{E}$ and **no** Plateau angle assumption on $\Sigma$), there exists a rigid torus translation $a_* \in B_{C_{\mathrm{cen}}\delta_0}(0) \subset \mathbb{R}^3$ whose unique stratified gauge-sliced displacement $\Psi := \Psi_{\Sigma - a_*}$ satisfies*
> $$
> \mathcal{A}(\Sigma) - \mathcal{A}(\Sigma^*) \ge \frac{c_0}{4}\,\|\varphi_\Psi\|_{H^1(\Sigma^*)}^2 \ge \frac{c_0}{4\,C_{\mathrm{slave}}^2}\sum_{f=1}^{54} \|\Psi\|_{H^1(f^*)}^2 \ge 0.
> $$
> *Moreover, equality $\mathcal{A}(\Sigma) = \mathcal{A}(\Sigma^*)$ holds if and only if $\mathcal{E} = \mathcal{E}^* + a_*$ up to that rigid torus translation.*

### Proof of Theorem S22.1

Let $\mathcal{E} \in \mathcal{C}_{\delta,\alpha}(\Sigma^*)$ with $0 < \delta \le \delta_0$, where $\delta_0 \in (0, \delta_2]$ will be fixed immediately below. By **Lemma C4**, there exists $a_* \in B_{C_{\mathrm{cen}}\delta}(0)$ such that $\Sigma_{a_*} := \Sigma - a_* \in \mathcal{C}_{\delta', \alpha}(\Sigma^*)$ ($\delta' := (1 + C_{\mathrm{tr},0} C_{\mathrm{cen}})\delta \le \delta_1$) has unique stratified gauge-sliced displacement $\Psi := \Psi_{\Sigma - a_*}$ (**Lemma C3**) satisfying $\varphi_\Psi \perp_{L^2(\Sigma^*)} T_{1u}(\Sigma^*)$. Because rigid torus translation is an isometry of $\mathbb{T}^3$ preserving all chamber volumes, $\mathcal{A}(\Sigma) = \mathcal{A}(\Sigma - a_*)$ and $\mathcal{L}^3(C_b - a_*) = \mathcal{L}^3(C_b) = 1$ for all $b \in \{0,\dots,7\}$.

Applying **Lemma C6(2)** and **Lemma C7(2)** to $\Sigma - a_*$ (with $\delta' = (1 + C_{\mathrm{tr},0} C_{\mathrm{cen}})\delta$ in Lemma C6(2)) gives
$$
\begin{aligned}
\mathcal{A}(\Sigma) - \mathcal{A}(\Sigma^*) = \mathcal{A}(\Sigma - a_*) - \mathcal{A}(\Sigma^*) &= \frac{1}{2}\,Q_{\Sigma^*}(\varphi_\Psi, \varphi_\Psi) + \mathcal{R}_3(\Psi) \\
&\ge \frac{1}{2}\big(c_0 - C_Q\,\delta\big)\|\varphi_\Psi\|_{H^1(\Sigma^*)}^2 - C_3 C_{\mathrm{slave}}^2 (1 + C_{\mathrm{tr},0} C_{\mathrm{cen}})\,\delta\,\|\varphi_\Psi\|_{H^1(\Sigma^*)}^2 \\
&= \left(\frac{c_0}{2} - C_{\mathrm{tot}}\,\delta\right)\|\varphi_\Psi\|_{H^1(\Sigma^*)}^2,
\end{aligned}
$$
where $C_{\mathrm{tot}} := \frac{1}{2} C_Q + C_3 C_{\mathrm{slave}}^2(1 + C_{\mathrm{tr},0} C_{\mathrm{cen}}) > 0$ depends only on $(\Sigma^*, \alpha)$. Choose
$$
\delta_0 := \min\!\left(\delta_2,\; \frac{1}{2 C_{\mathrm{flux}}},\; \frac{c_0}{4 C_{\mathrm{tot}}}\right) > 0.
$$
Then for every $\mathcal{E} \in \mathcal{C}_{\delta_0,\alpha}(\Sigma^*)$, $\frac{c_0}{2} - C_{\mathrm{tot}}\delta_0 \ge \frac{c_0}{4}$, so **Lemma C3(5)** gives
$$
\mathcal{A}(\Sigma) - \mathcal{A}(\Sigma^*) \ge \frac{c_0}{4}\,\|\varphi_\Psi\|_{H^1(\Sigma^*)}^2 \ge \frac{c_0}{4\,C_{\mathrm{slave}}^2}\sum_{f=1}^{54}\|\Psi\|_{H^1(f^*)}^2 \ge 0.
$$
Finally, examine the equality case:
- ($\Leftarrow$) If $\mathcal{E} = \mathcal{E}^* + a$, then $\mathcal{A}(\Sigma) = \mathcal{A}(\Sigma^* + a) = \mathcal{A}(\Sigma^*)$ by translation invariance of $\mathcal{H}^2$ on $\mathbb{T}^3$.
- ($\Rightarrow$) Suppose $\mathcal{A}(\Sigma) \le \mathcal{A}(\Sigma^*)$. The lower bound above forces $\sum_{f=1}^{54}\|\Psi\|_{H^1(f^*)}^2 = 0$, so $\|\Psi\|_{L^2(f^*)} = 0$ for every $f \in \{1,\dots,54\}$. Because $\Psi|_{\overline{f^*}} \in C^{1,\alpha}(\overline{f^*}; \mathbb{R}^3)$ is continuous up to $\partial f^*$, $\Psi \equiv 0$ pointwise on all of $\Sigma^*$. By **Lemma C3(3)**, $\overline{f} - a_* = (\mathrm{Id} + \Psi)(\overline{f^*}) = \overline{f^*}$ for every $f \in \{1,\dots,54\}$, so $\Sigma - a_* = \Sigma^*$. Thus the 8 open chambers $\{\operatorname{int}(C_b - a_*)\}_{b=0}^7$ coincide with the 8 connected components $\{\operatorname{int}(C_b^*)\}_{b=0}^7$ of $\mathbb{T}^3 \setminus \Sigma^*$; since every face $f - a_* = f^*$ separates $C_{c_{\mathrm{out}}(f)} - a_*$ from $C_{c_{\mathrm{in}}(f)} - a_*$ with the same outward orientation as $C_{c_{\mathrm{out}}(f)}^*$ from $C_{c_{\mathrm{in}}(f)}^*$ (Definition 2.1(1) & Lemma C3(3)), we have $C_b - a_* = C_b^*$ (up to $\mathcal{L}^3$-null boundary) for every $b \in \{0,\dots,7\}$, i.e. $\mathcal{E} = \mathcal{E}^* + a_*$. $\blacksquare$

---

> **Corollary S22.2 (Quantitative Fraenkel / $L^1(\mathbb{T}^3)$ Stability within $\mathcal{C}_{\delta_0',\alpha}(\Sigma^*)$).** *Under the hypotheses of Theorem S22.1, letting $\mathrm{d}(\mathcal{E}, \mathcal{E}^* + a) := \frac{1}{2}\sum_{b=0}^7 \mathcal{L}^3(C_b \triangle (C_b^* + a))$ denote the periodic 8-cell $L^1$ cluster distance (`Spec S22` Corollary S22.2), there exist a radius $\delta_0' \in (0, \delta_0]$ and a positive constant $c_{L^1} := 4 c_{\mathrm{stab}} = \frac{c_0}{16\,\mathcal{A}(\Sigma^*)\,C_{\mathrm{slave}}^2} > 0$ (with $c_{\mathrm{stab}} := \frac{c_0}{64\,\mathcal{A}(\Sigma^*)\,C_{\mathrm{slave}}^2} > 0$, depending on $(\Sigma^*, \alpha)$ via the non-explicit gauge constant $C_{\mathrm{slave}}$) such that for every $\mathcal{E} = (C_0,\dots,C_7) \in \mathcal{C}_{\delta_0',\alpha}(\Sigma^*)$,*
> $$
> \mathcal{A}(\Sigma) - \mathcal{A}(\Sigma^*) \ge c_{L^1}\,\inf_{a\in\mathbb{T}^3}\mathrm{d}\big(\mathcal{E},\, \mathcal{E}^* + a\big)^2 = c_{\mathrm{stab}}\,\inf_{a\in\mathbb{T}^3}\left(\sum_{b=0}^7 \mathcal{L}^3\big(C_b \triangle (C_b^* + a)\big)\right)^2.
> $$
> *(Note: this estimate holds within the fixed-topology stratified $C^{1,\alpha}$ neighborhood $\mathcal{C}_{\delta_0',\alpha}(\Sigma^*)$; extending it to arbitrary topology-changing finite-perimeter competitors in an $L^1(\mathbb{T}^3)$ neighborhood is an independent open GMT problem.)*

### Proof of Corollary S22.2

Choose $\delta_0' \in (0, \delta_0]$ small enough that $|N_{1,f}(\Psi)| + |N_{2,f}(\Psi)| \le J_{0,f}$ pointwise on every $\overline{\Omega}_f$ whenever $\mathcal{E} \in \mathcal{C}_{\delta_0',\alpha}(\Sigma^*)$, and let $a_* \in B_{C_{\mathrm{cen}}\delta_0'}(0)$ and $\Psi := \Psi_{\Sigma - a_*}$ be as in Theorem S22.1. Fix any chamber $b \in \{0,\dots,7\}$, and as in Step 1b of Lemma C6 lift $C_b^*$ and $C_b - a_*$ to their bounded simply-connected copies $\widetilde{C}_b^*, \widetilde{C}_b' \subset \mathbb{R}^3$ ($\operatorname{diam}(\widetilde{C}_b^* \cup \widetilde{C}_b') < 1.80 < 2.0$), where the projection $\pi : \mathbb{R}^3 \to \mathbb{T}^3$ is injective on $\widetilde{C}_b^* \cup \widetilde{C}_b'$, so $\mathcal{L}^3\big(C_b \triangle (C_b^* + a_*)\big) = \mathcal{L}^3\big((C_b - a_*) \triangle C_b^*\big) = \mathcal{L}^3\big(\widetilde{C}_b' \triangle \widetilde{C}_b^*\big)$.

Consider the linear homotopy $F : \partial\widetilde{C}_b^* \times [0, 1] \to \mathbb{R}^3$ defined by $F(x, s) := x + s\Psi(x)$. Then $F(\cdot, 0) = \mathrm{Id}_{\partial\widetilde{C}_b^*}$ maps onto $\partial\widetilde{C}_b^*$ and $F(\cdot, 1) = \mathrm{Id} + \Psi$ is an orientation-preserving homeomorphism from $\partial\widetilde{C}_b^*$ onto $\partial\widetilde{C}_b'$ (Lemma C3(3)). We claim that
$$
\big(\operatorname{int}(\widetilde{C}_b') \triangle \operatorname{int}(\widetilde{C}_b^*)\big) \subset F\big(\partial\widetilde{C}_b^* \times [0, 1]\big).
$$
Indeed, fix any point $z \in \mathbb{R}^3 \setminus F(\partial\widetilde{C}_b^* \times [0, 1])$. Because $z \notin F(\partial\widetilde{C}_b^* \times \{s\})$ for every $s \in [0, 1]$, the family of continuous maps $\Theta_{z,s} : \partial\widetilde{C}_b^* \to \mathbb{S}^2$ given by $\Theta_{z,s}(x) := \frac{F(x, s) - z}{|F(x, s) - z|}$ is a continuous homotopy of maps from the closed oriented surface $\partial\widetilde{C}_b^*$ to $\mathbb{S}^2$. By homotopy invariance of topological degree (Gauss winding number around $z$), $\operatorname{deg}(\Theta_{z,0}) = \operatorname{deg}(\Theta_{z,1})$. For any bounded piecewise-$C^1$ domain $D \subset \mathbb{R}^3$ and $z \notin \partial D$, the 3D Gauss–Green theorem applied to $\operatorname{div}_y \frac{y - z}{|y - z|^3} = 4\pi\delta_z$ shows that the Gauss winding number of $\partial D$ around $z$ equals $1$ if $z \in \operatorname{int}(D)$ and $0$ if $z \in \mathbb{R}^3 \setminus \overline{D}$. Because $F(\cdot, 1) : \partial\widetilde{C}_b^* \to \partial\widetilde{C}_b'$ is an orientation-preserving homeomorphism, $\operatorname{deg}(\Theta_{z,1})$ equals the Gauss winding number of $\partial\widetilde{C}_b'$ around $z$. Thus $\mathbf{1}_{\operatorname{int}(\widetilde{C}_b^*)}(z) = \operatorname{deg}(\Theta_{z,0}) = \operatorname{deg}(\Theta_{z,1}) = \mathbf{1}_{\operatorname{int}(\widetilde{C}_b')}(z)$, proving $z \notin \operatorname{int}(\widetilde{C}_b') \triangle \operatorname{int}(\widetilde{C}_b^*)$.

Since $\mathcal{L}^3(\partial\widetilde{C}_b^*) = \mathcal{L}^3(\partial\widetilde{C}_b') = 0$ and $\mathcal{L}^3(F(\partial\widetilde{f}^* \times [0, 1])) = 0$ (each edge sweep $F(\overline{\tilde{e}^*} \times [0, 1])$ is a Lipschitz image of a 2D rectangle in $\mathbb{R}^3$), subadditivity of Lebesgue measure yields
$$
\mathcal{L}^3\big(\widetilde{C}_b' \triangle \widetilde{C}_b^*\big) \le \sum_{f \subset \partial C_b^*} \mathcal{L}^3\big(F(\widetilde{f}^* \times (0, 1))\big).
$$
On each smooth face chart $\Omega_f \times (0, 1) \ni (y, s) \mapsto \widetilde{F}_f(y, s) := \widetilde{x}_f^*(y) + s\Psi(y)$, $\widetilde{F}_f$ is $C^{1,\alpha}$ with 3D Jacobian determinant
$$
\big|\det D\widetilde{F}_f(y, s)\big| = \Big|\Psi(y) \cdot \big((\partial_{y_1}\widetilde{x}_f^* + s\partial_{y_1}\Psi) \times (\partial_{y_2}\widetilde{x}_f^* + s\partial_{y_2}\Psi)\big)\Big| = \big|\Psi(y) \cdot \big(N_{0,f} + s N_{1,f}(\Psi) + s^2 N_{2,f}(\Psi)\big)\big|.
$$
By our choice of $\delta_0'$, $|N_{1,f}(\Psi)| + |N_{2,f}(\Psi)| \le J_{0,f}$ pointwise on every $\overline{\Omega}_f$, so $|\det D\widetilde{F}_f(y, s)| \le 2|\Psi(y)|\,J_{0,f}(y)$ for all $(y, s) \in \Omega_f \times (0, 1)$. By the 3D area formula (Federer, *Geometric Measure Theory*, §3.2; Evans–Gariepy, *Measure Theory and Fine Properties of Functions*, §3.3),
$$
\mathcal{L}^3\big(F(\widetilde{f}^* \times (0, 1))\big) \le \int_0^1 \int_{\Omega_f} \big|\det D\widetilde{F}_f(y, s)\big|\,dy\,ds \le 2\int_{\Omega_f} |\Psi(y)|\,J_{0,f}(y)\,dy = 2\,\|\Psi\|_{L^1(f^*)}.
$$
Summing over $b = 0,\dots,7$ (noting that every face $f \in \{1,\dots,54\}$ bounds **exactly two** chambers $c_{\mathrm{out}}(f)$ and $c_{\mathrm{in}}(f)$, so each face appears twice!) and applying Cauchy–Schwarz on $\Sigma^*$ together with Theorem S22.1:
$$
\begin{aligned}
\left(\sum_{b=0}^7 \mathcal{L}^3\big(C_b \triangle (C_b^* + a_*)\big)\right)^2
&\le \left(4\sum_{f=1}^{54} \|\Psi\|_{L^1(f^*)}\right)^2
\le 16\,\mathcal{A}(\Sigma^*) \sum_{f=1}^{54} \|\Psi\|_{L^2(f^*)}^2 \\
&\le 16\,\mathcal{A}(\Sigma^*) \sum_{f=1}^{54} \|\Psi\|_{H^1(f^*)}^2
\le \frac{64\,\mathcal{A}(\Sigma^*)\,C_{\mathrm{slave}}^2}{c_0}\,\big(\mathcal{A}(\Sigma) - \mathcal{A}(\Sigma^*)\big).
\end{aligned}
$$
Dividing by $64\mathcal{A}(\Sigma^*) C_{\mathrm{slave}}^2 / c_0$ completes the proof of Corollary S22.2. $\blacksquare$

---

## 11. Adversarial Obstruction Matrix & Primary-Source Literature Positioning

### 11.1 Complete Closure Against All 9 Key Structural Obstructions

| Attack / Obstruction Class | Potential Failure Mode in Naive Approaches | Exact Stage 1 Resolution (`Spec S22`) | Analytic Proof / Interval Gate / Numerical Corroboration |
| :--- | :--- | :--- | :--- |
| **1. Curved-normal fractional moment leak** | Dividing annular integral by flat $G_0 = 2\theta_0 I_3$ leaks $O(r^\beta)$ on constant translations, causing $r^{\beta-1} \notin C^{0,\alpha}$ derivative blowup | Exact curved-normal matrix inversion $\mathbf{V}_{v^*}[\varphi](r) = G_{v^*}(r)^{-1}\mathbf{R}_{v^*}[\varphi](r)$ reproduces $\mathbf{V}_{v^*}[h\cdot\nu^*] \equiv h$ to $0$ analytic error | Analytic: Lemma C1(1); Interval cert: `Gate S22-B3` ($\lambda_{G,\min} \ge 1.8547$); FP corroboration: `Gate S22-A1` ($4.51\times 10^{-15}$) |
| **2. Non-centrosymmetric $T_d$ linear shear** | $K_4$ lacks central inversion ($-I \notin T_d$), so positive radial averaging of $\Phi(x) = x + \varepsilon(x_2 e_3 + x_3 e_2)$ leaks $O(r) \implies D^2\mathbf{W} \sim r^{-1} \notin C^{0,\alpha}$ | Second-moment-cancelled kernel $\tilde{\eta}(t) = 2\eta(t) - \frac{1}{4}\eta(t/2)$ ($\int \tilde{\eta}(t)t^2\,dt = 0$) kills all degree-1 modes radially | Analytic: Lemma C1(2)–(3); FP corroboration: `Gate S22-A2` (slope $2.3021$ vs. positive-$\eta$ slope $1.0009$) |
| **3. Piecewise-linear $K_4$ mode with $\sum_{m=1}^4 w_m \neq 0$** | Ambient-$C^2$ models secretly enforce $\sum_{m=1}^4 \partial_{\mathbf{t}_m}\psi(v^*) = 0$, locking out generic non-$C^2$ $K_4$ edge velocity tuples | Radial $t^2$-moment cancellation $\int_{1/2}^2 \tilde{\eta}(t)t^2\,dt = 0$ annihilates degree-1 modes on each sector individually without $\sum w_m = 0$ | Analytic: Definition 2.1, Lemma C1(2); FP corroboration: `Gate S22-A2` (slope $1.6432 \approx 1+\beta$ at $|\sum w|=1.58$) |
| **4. Logarithmic-neck $H^1 \not\hookrightarrow C^0$ blowup** | Pointwise subtraction $\Psi(x) - \Psi(v^*)$ or arclength edge reparameterization fails $H^1$-slave bound by $\sim \sqrt{M}$ on logarithmic necks $\Psi_M$ | Annular averaging + coupled $K_4$ Poincaré ($H^1(\Delta^3)=0$) + Fubini + linear chord slice $(x+\Psi)\cdot\mathbf{u}_e = (x+\mathbf{W})\cdot\mathbf{u}_e$ (`0` leak outside $B_{r_0}$) | Analytic: Lemma C1(4)–(5), Lemma C3(2),(5); FP corroboration: `Gate S22-A3` (uniform ratio $\le 2.786$, leak $0.0$) |
| **5. Pure tangential flow artifact** | Naive normal projection $(\Phi_t - \mathrm{Id})\cdot\nu^*$ of tangential flow $\Phi_t = \mathrm{Flow}_t^X(\Sigma^*)$ creates spurious $O(t^2)$ normal mode | Geometric chord-intersection + harmonic-extension + oblique graph fixed-point slice depends only on image strata $\Sigma$, yielding $\Psi_{\Sigma^*} \equiv 0$ | Analytic: Lemma C3(4); FP corroboration: `Gate S22-A4` ($\|\Psi\|_{L^\infty} \le 1.26\times 10^{-14}$ vs. naive $O(t^2)$ slope $1.9745$) |
| **6. 2D harmonic plane-map fold / non-surjectivity** | $u_f(y + \Psi_{P_f}(y))$ is undefined or multi-valued unless $y \mapsto y + \Psi_{P_f}(y)$ maps $\overline{\Omega}_f$ bijectively onto $\overline{\Pi_{P_f}(f)}$ | $C^{1,\alpha}$ corner Schauder ($\omega_{f,v} \le 109.61^\circ < 120^\circ$, $\det(I_2 + D\Psi_{P_f}) \ge \frac{9}{16} > 0$) + Jordan boundary homeomorphism + Brouwer degree $=1$ | Analytic: Lemma C2(1), Lemma C3(3); Interval cert: `Gate S22-B1` ($\alpha_{\max}^{\mathrm{cert}} \ge 0.642309$) |
| **7. Singular $K_4$ vertex differentiation in translation $a$** | Applying IFT to $a \mapsto \Psi_{\Sigma - a}$ differentiates $u_f^*(\cdot + a_{P_f})$ twice at $K_4$ corners on active sheets where $|D^2 u_f^*| \asymp r^{\beta - 1} \to \infty$ | Derivative-free Brouwer degree homotopy using global $C^{1,\beta}$ Taylor remainder $O(\delta + \rho^{1+\beta})$ ($1+\beta \approx 1.644 > 1$) against $-M_{T_{1u}} a$ | Analytic: Lemma C4; Interval cert: `Gate S22-B4` ($M_{T_{1u}} \succeq 7.051117 I_3$) |
| **8. 2-skeleton Piola orientation & $120^\circ$ mollification** | 3D mollification of a discontinuous normal field across $120^\circ$ sheets destroys surface gradient convergence; mismatched lifts break Stokes cancellation | Continuous 2-skeleton $\Psi$ + $O(\varepsilon)$ vertex freeze + Lagrange-quadratic $C^\infty$ $Y$-straightening + open-wedge bump $\phi_i \equiv 1$ + exact lifted 2-cycle orientation | Analytic: Lemma C5, Lemma C6(1); Interval cert: `Gate S22-B3` ($\operatorname{diam}(\widetilde{C}_b^*) < 1.80$); FP corroboration: `Gate S22-D` ($\le 5.28\times 10^{-13}$) |
| **9. Orbit-`16i` $C_3$-breaking $r^{\nu_2}$ admissibility** | Unperturbed $Pm\bar{3}n$ $\Sigma^*$ has $c_{\nu_2}^* = 0$ at `16i` by $C_3$ symmetry, but generic $C_3$-breaking Plateau competitors excite the 2D $E$-doublet $r^{\nu_2} \notin C^2$ | $\mathcal{C}_{\delta,\alpha}(\Sigma^*)$ admits all $C^{1,\alpha}$ ($\alpha < \alpha_{\max} \le \beta = \nu_2 - 1$) competitors, including the full $r^{\nu_2} \in C^{1,\beta}\setminus C^2$ doublet at all 16 `16i` vertices | Analytic: Definition 2.1; FP corroboration: `Gate S22-A5`, `Gate S22-D` (`orbit_16i_c3_breaking_r_nu2` slope $3.0303$) |

---

### 11.2 Primary-Source Literature Positioning Table

| Primary Source | Scope, Setting & Regularity Framework | Relation & Exact Boundary Relative to Stage 1 (`Spec S22`) |
| :--- | :--- | :--- |
| **Taylor (1976)**, *Ann. of Math.* **103**, 489–539 | Complete classification of Almgren $(M,\varepsilon,\delta)$-minimal cones in $\mathbb{R}^3$ ($Y$ triple line at $120^\circ$, $T = K_4$ tetrahedral vertex at $\arccos(-1/3)$) and $C^{1,\alpha}$ parametrization of singular strata | Supplies the local $Y$- and $K_4$-conical singular structure of 3D soap-film foams; does not derive second-variation stability or volume-constrained local minimality of multi-cell clusters. |
| **Kinderlehrer–Nirenberg–Spruck (1978)**, *J. Analyse Math.* **34**, 86–119 | Analyticity and higher elliptic free-boundary Schauder regularity of three minimal/CMC sheets meeting along a smooth $120^\circ$ triple-junction curve away from tetrahedral vertices | Underpins interior-plus-$Y$-edge smoothness of $\Sigma^* \setminus \Sigma_T^*$ (used in Lemma 1.1 dyadic $D^3 u_f^*$ scaling and Lemma C5 excised $Y$-tube $C^\infty$ straightening). |
| **White (1994)**, *J. Reine Angew. Math.* **457**, 203–218 (`DOI: 10.1515/crll.1994.457.203`) | *"A strong minimax property of nondegenerate minimal submanifolds"*: strict second-variation positivity implies strict local area minimality in an $L^\infty$ (tubular) neighborhood for smooth nondegenerate minimal submanifolds | Classic strict-Jacobi-positivity $\implies$ local-minimality paradigm on smooth minimal submanifolds without boundary singularities; does not cover 8-cell periodic partitions with moving $K_4$ vertices and coupled cell-volume constraints. |
| **Lawlor–Morgan (1994)**, *Pacific J. Math.* **166**(1), 55–83 (`DOI: 10.2140/pjm.1994.166.55`) | Paired calibrations proving global area minimality of the flat tetrahedral $K_4$ cone and low-cell networks with fixed boundary | Establishes local conical minimality of $T_{v^*}\Sigma^* = K_4^0$ at fixed boundary; paired calibrations do not extend to curved unequal-pressure CMC faces ($F_1^*$ on Weaire–Phelan `A15`). |
| **Kusner–Sullivan (1996)**, *Forma* **11**(3), 233–242 (reprinted in *The Kelvin Problem*, ed. D. Weaire, Taylor & Francis, 1996, pp. 71–80) | *"Comparing the Weaire–Phelan equal-volume foam to Kelvin's foam"*: numerical Surface Evolver comparison of curved `BCC` vs. `A15` foams and geometric analysis of Voronoi / weighted-Voronoi polyhedral approximations | Establishes the benchmark curved Surface Evolver comparison ($S_{\mathrm{cell}} \approx 5.2883$) and polyhedral geometric comparison; does not provide a certified existence proof for the curved CMC equilibrium, a non-symmetric spectral gap, or a nonlinear local minimality proof. |
| **Hutchings–Morgan–Ritoré–Ros (2002)**, *Ann. of Math.* **155**, 459–489 | Proof of the Double Bubble Conjecture in $\mathbb{R}^3$ ($2$ chambers, smooth circular triple curve $\Sigma_Y$, **zero** $K_4$ tetrahedral vertices: $\Sigma_T = \emptyset$) | Standard reference for the second-variation index form $Q$ on triple junctions (matched with opposite Robin sign $q^{\mathrm{HMRR}} = -q^{\mathrm{code}}$ in `S21` Theorem II.1), in a $\Sigma_T = \emptyset$ setting. |
| **Acerbi–Fusco–Morini (2013)**, *Comm. Math. Phys.* **322**(2), 515–557 (`arXiv:1211.0164`) | *"Minimality via second variation for a nonlocal isoperimetric problem"*: strict second-variation positivity $\implies$ quantitative $L^1$-local minimality for smooth single-phase periodic/bounded interfaces ($\Sigma_Y = \Sigma_T = \emptyset$) | Introduces second-variation selection-principle techniques for smooth single-phase interfaces without triple junctions or $K_4$ vertices. |
| **Cicalese–Leonardi–Maggi (2016 / 2017)**, *Indiana Univ. Math. J.* **65**(6), 1979–2050 (`arXiv:1409.6652`) & *Interfaces Free Bound.* **19**(3), 305–350 (`arXiv:1211.3698`) | *"Improved convergence theorems for bubble clusters. I. The planar case"* & *"Sharp stability inequalities for planar double bubbles"*: almost-normal $C^{1,\alpha}$ diffeomorphisms and quantitative stability for planar 2D clusters | Planar 2D cluster theory (smooth circular arcs meeting at isolated 0D triple points in $\mathbb{R}^2$, without 3D 1D $Y$-curves meeting at 0D $K_4$ singularities where $H^1 \not\hookrightarrow C^0$ and on active sheets $|A| \asymp r^{\nu_2 - 2} \notin L^\infty$). |
| **Leonardi–Maggi (2017)**, *Indiana Univ. Math. J.* **66**(2), 559–608 (`DOI: 10.1512/iumj.2017.66.6016`, `arXiv:1505.06709`, verbatim `ICP2_submit.tex` audited in `S21` Part IV) | *"Improved convergence theorems for bubble clusters. II. The three-dimensional case"*: upgrades $L^1$ convergence of $(\Lambda, r_0)$-minimizing clusters in $\mathbb{R}^3$ to $C^{1,\alpha}$ boundary diffeomorphisms under **Remark 1.2's closed-face $C^{2,1}$ hypothesis** `(\ref{hp})` | As audited line-by-line in frozen `S21` Part IV, `LM2017` Remark 1.2's closed-face $C^{2,1}$ hypothesis fails on $\Sigma^*$ at the 30 singular vertices `24k` and `6d` ($|A| \asymp r^{\nu_2-2} \notin L^\infty$ on the four active sectors at each such vertex), breaking Lemma 4.6, Lemma 4.7's $f_k$-step, Lemma 4.8, and Section 5; moreover, `LM2017` neither proves uncut second-variation coercivity nor establishes fixed-topology nonlinear local minimality with moving $K_4$ vertices. Stage 1 (`Spec S22`) closes fixed-topology stratified $C^{1,\alpha}$ local minimality on `A15` via computer-assisted certification (conditional on the certified TCB of Theorems 20A, 20B, and Gate S22-B); periodic $C^{1,\nu_2 - 1}$ improved convergence (`G5`) and $L^1$ promotion (`G1–G7`) belong to Stage 2–3. |
| **Cristoferi (2018)**, *ESAIM Control Optim. Calc. Var.* **24**(1), 401–435 (`arXiv:1604.04143`) | *"A second order local minimality criterion for the triple junction singularity of the Mumford–Shah functional"*: second-variation local minimality for planar 2D triple-point configurations | Treats planar 2D triple-point junctions of the Mumford–Shah functional without 3D multi-cell volume constraints or 4-valent tetrahedral $K_4$ foam vertices. |
| **Colombo–Edelen–Spolaor (2022)**, *J. Differential Geom.* **120**(3), 411–503 (`arXiv:1709.09957`) | *"The singular set of minimal surfaces near polyhedral cones"*: Simon–Łojasiewicz epiperimetric/decay methods and $C^{1,\alpha}$-regularity of minimal varifolds near equiangular geodesic-net cones ($Y$ and $T = K_4$) | Provides local varifold $C^{1,\alpha}$-regularity and tangent-cone uniqueness for stationary minimal surfaces near $K_4$ cones, rather than volume-constrained nonlinear area positivity of non-stationary $C^{1,\alpha}$ foam competitors. |
| **Novaga–Paolini–Tortorelli (2025)**, *Trans. Amer. Math. Soc.* **378**(4), 2517–2548 (`arXiv:2312.13709`) | *"Locally isoperimetric partitions"*: locally isoperimetric $N$-partitions of $\mathbb{R}^d$ under compactly supported volume-preserving variations (lens, peanut, Reuleaux, tetrahedral partitions; $d=2$ characterization; flat-at-infinity closure) | Studies unbounded Euclidean partitions of $\mathbb{R}^d$ without computer-assisted certification, uncut $H^1$-coercivity, or symmetry-free nonlinear local minimality of the curved periodic Weaire–Phelan `A15` 8-cluster on $\mathbb{T}^3$. |
