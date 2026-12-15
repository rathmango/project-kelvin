# Stage 2–3 (`Spec S23`): Quantitative $L^1(\mathbb{T}^3)$ Local Minimality of the Certified Curved Weaire–Phelan (`A15`) Foam Without A Priori $(\Lambda, r_0)$-Minimality or Topological Restrictions (Computer-Assisted)

- **Spec Reference:** `docs/specs/S23_stage2_3_l1_local_minimality.md` (`Gate S23-G`, `Lemmas L1–L6`, `Theorem S23.1`)
- **Upstream Frozen Stage 0 Anchor (`Spec S21`, `Audit V11` `[P]`):** `docs/proofs/S21_analytic_S1_S3_S8_and_LM2017_gap.md`, `experiments/results/S21_gate20a2c_theorem20a_certificate.json`, `experiments/results/S21_gate20b_theorem20b_certificate.json`, `experiments/results/S21_stage0_certificate.json`
- **Upstream Frozen Stage 1 Anchor (`Spec S22`, `Audit V12` `[P]`):** `docs/proofs/S22_stage1_nonlinear_local_minimality_proof.md`, `experiments/results/S22_stage1_certificate.json`
- **Stage 2–3 Computational Certificate (`Gate S23-G`):** `experiments/results/S23_stage2_3_certificate.json` (generated deterministically by `experiments/scripts/s23_stage2_3_verify.py` in 169-bit `mpmath.iv` interval arithmetic with explicit 27-shift torus distance verification, portable `-O3 -ffp-contract=off` C99 compilation without `-march=native`, and SHA-256 verification of all 15 frozen upstream JSON/Markdown and C99 TCB sources)
- **Evidence Status:** **`[L-PROBE]`** Audit V13 (`0 P0 / 0 P1 / 4 P2 / 13 N`) surgical closure pass
- **Certificate Generation:** The certified quantitative bounds quoted in this document are those of the current primary certificates in `experiments/results/` (Spec S20v2 Amendment A1, remediation rounds R1 and R2 of its amendment log and round R3, including the shifted F2 evaluation, weighted inverse norms, directed penalty sums and interval quadrature updates. Precision is 169-bit `mpmath.iv`, `mp.iv.dps = 50`), with lower bounds rounded down and upper bounds rounded up at the displayed precision. `Audit V11`, `Audit V12` and `Audit V13`, cited in this header, examined the preceding certificate generation and are cited as historical records; the theorem statements are unchanged, and Section 5 (`Lemma L4`, Steps 2–3) and Section 6 (`Lemma L5`, Step 1) are synchronized with the scale-invariant sub-ball $C^1$ directional factorization, intrinsic chamber-core McShane short-fibre capture, and two-face Plateau cross-product projected triple-line tangent rotation proofs of Lemmas 8.1 and 8.2 of `paper3/main.tex`.

---

## 1. Standing Setup, Main Theorem (`Theorem S23.1`), and Certified `Gate S23-G` Constants

### 1.1 Finite-Perimeter 8-Chamber Partitions on $\mathbb{T}^3$ and Periodic $L^1$ Asymmetry

Let $\mathbb{T}^3 := (\mathbb{R}/2\mathbb{Z})^3$ denote the flat cubic three-torus of total Lebesgue volume $\mathcal{L}^3(\mathbb{T}^3) = 8$, equipped with the flat Riemannian metric inherited from $\mathbb{R}^3$, canonical quotient projection $\pi : \mathbb{R}^3 \to \mathbb{T}^3$, and geodesic distance
$$
d_{\mathbb{T}^3}\big(\pi(x), \pi(y)\big) := \min_{\ell \in (2\mathbb{Z})^3} |x - y + \ell|_2 \qquad (x, y \in \mathbb{R}^3).
$$
Note the exact local-vs-global geometry of $\pi$:
1. **Strict local isometric lifting on balls of radius $< 1/2$:** For any $x_0 \in \mathbb{R}^3$ and any $\rho \in (0, 1/2)$, every pair $y_1, y_2 \in B_\rho(x_0)$ satisfies $|y_1 - y_2|_2 < 2\rho < 1$, whereas every non-zero lattice vector $\ell \in (2\mathbb{Z})^3 \setminus \{0\}$ has $|\ell|_2 \ge 2$, so $|y_1 - y_2 + \ell|_2 \ge 2 - |y_1 - y_2|_2 > 1 > |y_1 - y_2|_2$. Consequently, $\pi|_{B_\rho(x_0)} : B_\rho(x_0) \to B_\rho(\pi(x_0)) \subset \mathbb{T}^3$ is a **global metric isometry** whenever $0 < \rho < 1/2$.
2. **Global injectivity on domains of circumradius $< 1$ (without global metric isometry):** If a subset $K \subset \mathbb{R}^3$ is contained in an open ball $B_R(z_0)$ of radius $R < 1.0$, then any two distinct points $y_1 \neq y_2 \in K$ satisfy $0 < |y_1 - y_2|_2 \le |y_1 - z_0|_2 + |y_2 - z_0|_2 < 2R < 2$, so $y_1 - y_2 \notin (2\mathbb{Z})^3 \setminus \{0\}$. Hence $\pi|_K : K \to \pi(K) \subset \mathbb{T}^3$ is **injective** (and a local Riemannian isometry on $\operatorname{int}(K)$, though point pairs in $K$ with $1 < |y_1 - y_2|_2 < 2$ have shorter torus wrap-around distance $d_{\mathbb{T}^3}(\pi(y_1), \pi(y_2)) < |y_1 - y_2|_2$; we never treat $\pi|_K$ as a global metric isometry).

A **finite-perimeter 8-chamber partition** (or **Caccioppoli 8-cluster**) on $\mathbb{T}^3$ is an ordered 8-tuple $\mathcal{E} = (E_0, E_1, \dots, E_7)$ of Borel subsets $E_b \subset \mathbb{T}^3$ of finite perimeter (`Maggi 2012`, Chapter 12 & Chapter 29) such that
$$
\mathcal{L}^3(E_b \cap E_c) = 0 \quad (0 \le b < c \le 7), \qquad \mathcal{L}^3\!\left(\mathbb{T}^3 \setminus \bigcup_{b=0}^7 E_b\right) = 0.
$$
By Federer's structure theorem for finite-perimeter partitions (`Maggi 2012`, Theorem 16.3 & Proposition 29.4), up to $\mathcal{H}^2$-negligible sets the reduced boundary $\partial^*\mathcal{E} := \bigcup_{b=0}^7 \partial^* E_b$ decomposes into the 28 pairwise interfaces $\Sigma_{bc}(\mathcal{E}) := \partial^* E_b \cap \partial^* E_c$ ($0 \le b < c \le 7$), with opposite measure-theoretic outward unit normals $\nu_{E_b}(x) = -\nu_{E_c}(x) =: \nu_{bc}^{\mathcal{E}}(x)$ for $\mathcal{H}^2$-a.e. $x \in \Sigma_{bc}(\mathcal{E})$, and $\mathcal{H}^2(\partial^* E_a \cap \partial^* E_b \cap \partial^* E_c) = 0$ for distinct $a, b, c$. For every Borel set $U \subset \mathbb{T}^3$, the **single-counted cluster perimeter** of $\mathcal{E}$ in $U$ is
$$
P(\mathcal{E}; U) := \frac{1}{2}\sum_{b=0}^7 P(E_b; U) = \sum_{0 \le b < c \le 7} \mathcal{H}^2\big(U \cap \partial^* E_b \cap \partial^* E_c\big) = \mathcal{H}^2\big(U \cap \partial^*\mathcal{E}\big).
$$
We denote the **equal-volume admissible finite-perimeter competitor class** (imposing **zero** topological, connectedness, smoothness, or symmetry assumptions on the chambers $E_b$) by
$$
\mathcal{A}_{\mathrm{eq}}(\mathbb{T}^3) := \Big\{ \mathcal{E} = (E_0, \dots, E_7) \text{ finite-perimeter 8-partition of } \mathbb{T}^3 \;:\; \mathcal{L}^3(E_b) = 1 \;\;\forall\, b \in \{0, \dots, 7\} \Big\}.
$$

Let $\mathcal{E}^* = (C_0^*, \dots, C_7^*) \in \mathcal{A}_{\mathrm{eq}}(\mathbb{T}^3)$ be the certified $Pm\bar{3}n$-symmetric curved Weaire–Phelan (`A15`) stationary 8-chamber equilibrium foam established in frozen **Theorem 20A** (`S21_gate20a2c_theorem20a_certificate.json`), with stratified reduced topological boundary $\Sigma^* = \partial\mathcal{E}^* = \Sigma_{\mathrm{reg}}^* \sqcup \Sigma_Y^* \sqcup \Sigma_T^*$ ($54$ open CMC faces $f^*$, $92$ smooth $120^\circ$ triple-junction edges $e^*$, $46$ tetrahedral $K_4$ vertices $v^*$) and $P(\mathcal{E}^*; \mathbb{T}^3) = \mathcal{H}^2(\Sigma^*) = \mathcal{A}(\Sigma^*) = 4 S_{\mathrm{cell}}^*$. For any two 8-partitions $\mathcal{E}, \mathcal{F}$ of $\mathbb{T}^3$, define the $L^1$ cluster distance and translation-invariant periodic $L^1$ distance to $\mathcal{E}^*$:
$$
\mathrm{d}(\mathcal{E}, \mathcal{F}) := \frac{1}{2}\sum_{b=0}^7 \mathcal{L}^3(E_b \triangle F_b), \qquad D(\mathcal{E}) := \inf_{a \in \mathbb{T}^3} \mathrm{d}\big(\mathcal{E},\, \mathcal{E}^* + a\big) = \inf_{a \in \mathbb{T}^3} \frac{1}{2}\sum_{b=0}^7 \mathcal{L}^3\big(E_b \triangle (C_b^* + a)\big).
$$
Note three immediate properties of $\mathrm{d}$ and $D$:
1. **Metric & $1$-Lipschitz subadditivity:** $\mathrm{d}$ is a metric on 8-partitions modulo $\mathcal{L}^3$-null sets, and for any $\mathcal{E}, \widetilde{\mathcal{E}}$ and $a \in \mathbb{T}^3$, $\mathrm{d}(\widetilde{\mathcal{E}}, \mathcal{E}^* + a) \le \mathrm{d}(\widetilde{\mathcal{E}}, \mathcal{E}) + \mathrm{d}(\mathcal{E}, \mathcal{E}^* + a)$; taking the infimum over $a \in \mathbb{T}^3$ and exchanging $\mathcal{E} \leftrightarrow \widetilde{\mathcal{E}}$ gives
   $$
   \big|D(\widetilde{\mathcal{E}}) - D(\mathcal{E})\big| \le \mathrm{d}(\widetilde{\mathcal{E}}, \mathcal{E}).
   $$
2. **Attainment of optimal translation:** Because $a \mapsto \frac{1}{2}\sum_{b=0}^7 \|\mathbf{1}_{E_b} - \mathbf{1}_{C_b^*}(\cdot - a)\|_{L^1(\mathbb{T}^3)}$ is continuous on the compact torus $\mathbb{T}^3$, for every $\mathcal{E}$ there exists at least one $a_{\mathcal{E}} \in \mathbb{T}^3$ such that $D(\mathcal{E}) = \mathrm{d}(\mathcal{E}, \mathcal{E}^* + a_{\mathcal{E}})$.
3. **Vanishing characterization:** $D(\mathcal{E}) = 0$ if and only if there exists $a \in \mathbb{T}^3$ such that $\mathcal{L}^3(E_b \triangle (C_b^* + a)) = 0$ for every $b \in \{0, \dots, 7\}$.

---

### 1.2 Statement of Main Theorem (`Theorem S23.1`)

Let $\theta_0 := \arccos(-1/3)$, $\nu_2 := \pi/\theta_0 \approx 1.64426777$, $\beta := \nu_2 - 1 \approx 0.64426777$, and $\alpha_{\max} := \min(\beta, \min_{f,v}(\pi/\omega_{f,v} - 1)) \ge \alpha_{\max}^{\mathrm{cert}} = 0.64230986$ be the certified Stage 1 regularity threshold (`S22` Definition 2.1). By frozen **Theorem S22.1** and **Corollary S22.2** (`docs/proofs/S22_stage1_nonlinear_local_minimality_proof.md`, §10), for every fixed $\alpha \in (0, \alpha_{\max})$ there exist $\delta_0(\alpha) > 0$ and $c_{L^1}(\alpha) = \frac{c_0}{16\,\mathcal{A}(\Sigma^*)\,C_{\mathrm{slave}}(\alpha)^2} > 0$ such that
$$
P(\mathcal{E}; \mathbb{T}^3) - P(\mathcal{E}^*; \mathbb{T}^3) \ge c_{L^1}(\alpha)\, D(\mathcal{E})^2 \qquad \forall\, \mathcal{E} \in \mathcal{C}_{\delta_0(\alpha), \alpha}(\Sigma^*).
$$
Let $\tilde{\alpha} \in (0, 1)$ denote the universal 3D Almgren–Taylor–David Hölder regularity exponent from `Leonardi–Maggi (2017)` `Theorem A` (`David 2010`, Theorem 12.8 & Corollary 12.25; replacing $\tilde{\alpha}$ by $\min(\tilde{\alpha}, \beta)$ if larger, we assume without loss of generality $0 < \tilde{\alpha} \le \beta < 1$), fix the target Stage 1 interpolation exponent
$$
\alpha_* := \min\!\left(\frac{\tilde{\alpha}}{6},\; \frac{1}{2}\right) = \frac{\tilde{\alpha}}{6} \in (0, 0.11) \subset (0, \alpha_{\max}),
$$
and write $\delta_0 := \delta_0(\alpha_*) > 0$ and $c_{L^1} := c_{L^1}(\alpha_*) > 0$.

> **Theorem S23.1 (Quantitative $L^1(\mathbb{T}^3)$ Local Minimality of the Curved Weaire–Phelan `A15` Foam Without A Priori $(\Lambda, r_0)$-Minimality or Topological Restrictions — Computer-Assisted).** *Let $\mathcal{E}^* = (C_0^*, \dots, C_7^*) \in \mathcal{A}_{\mathrm{eq}}(\mathbb{T}^3)$ be the certified $Pm\bar{3}n$-symmetric Weaire–Phelan (`A15`) equal-volume stationary 8-chamber foam on $\mathbb{T}^3 = (\mathbb{R}/2\mathbb{Z})^3$. For every constant $c_* \in (0, c_{L^1})$, there exists a threshold $\varepsilon_{L^1} = \varepsilon_{L^1}(c_*) > 0$ such that for **every** finite-perimeter 8-chamber partition $\mathcal{E} = (E_0, \dots, E_7) \in \mathcal{A}_{\mathrm{eq}}(\mathbb{T}^3)$ satisfying*
> $$
> D(\mathcal{E}) := \inf_{a \in \mathbb{T}^3} \frac{1}{2}\sum_{b=0}^7 \mathcal{L}^3\big(E_b \triangle (C_b^* + a)\big) < \varepsilon_{L^1}
> $$
> *(without a priori $(\Lambda, r_0)$-minimality of $\mathcal{E}^*$ and without topological restrictions — allowing arbitrary topology changes, arbitrary droplets, handles, or disconnected chambers, and arbitrary $T_1 / T_2$ topological transitions, and imposing zero symmetry, zero smoothness, and zero fixed-graph assumptions), one has*
> $$
> P(\mathcal{E}; \mathbb{T}^3) - P(\mathcal{E}^*; \mathbb{T}^3) \ge c_*\, D(\mathcal{E})^2,
> $$
> *with equality $P(\mathcal{E}; \mathbb{T}^3) = P(\mathcal{E}^*; \mathbb{T}^3)$ if and only if $\mathcal{E} = \mathcal{E}^* + a$ (up to $\mathcal{L}^3$-null sets) for some rigid torus translation $a \in \mathbb{T}^3$.*

**Conditionality (Computer-Assisted Trusted Computing Base).** `Theorem S23.1` is a computer-assisted mathematical theorem conditional on:
1. **Upstream & Stage 2–3 Interval Certificates:** the frozen Stage 0 certificates (`Spec S21`: `Theorem 20A` existence, $C^{1,\beta}$ regularity, and true-vs-surrogate bridge enclosure in `S21_gate20a2c_theorem20a_certificate.json`, `Gate 20B` uncut 54-face coupled-$H^1$ second-variation coercivity $c_0 \ge 0.0286579887$ in `S21_gate20b_theorem20b_certificate.json`, and `S21_stage0_certificate.json`), the frozen Stage 1 results and certificate (`Spec S22`: `Theorem S22.1` and `Corollary S22.2` in `docs/proofs/S22_stage1_nonlinear_local_minimality_proof.md` §10, and `S22_stage1_certificate.json`), and the Stage 2–3 certificate `Gate S23-G` (`experiments/results/S23_stage2_3_certificate.json`); and
2. **Runtime, Compiler & Hardware Trusted Computing Base (TCB):** `CPython`, 169-bit arbitrary-precision interval arithmetic `mpmath.iv` (`dps = 50`), `clang` compiling the temporary C99 Taylor-model library with portable flags `-O3 -ffp-contract=off -shared -fPIC -lm -lpthread` (zero host-dependent `-march=native`), IEEE-754 round-to-nearest-even (`FE_TONEAREST`) hardware floating-point semantics verified at load time by `dd_iv_core.h` (106-bit `ddiv` error-free transforms and self-certified upward/downward rounding), `NumPy` (used solely for data marshaling to C99 and non-certifying `[N]` float64 diagnostics), and the 15 SHA-256-pinned JSON, Markdown, and C99 source inputs (`dd_iv_core.h`, `s20v2_t2d_tm.h`, `s20v2_gate20a2a_iv_core.c`, `s20v2_coons_fem_iv.c`) recorded in `S23_stage2_3_certificate.json`.

---

### 1.3 Certified Constants (`S21`, `S22`, and `Gate S23-G`) and Non-Circularity Audit

All numerical geometry inputs used in `Lemmas L1–L6` are certified on the **true** curved equilibrium $\Sigma^*$ in 169-bit outward-rounded interval arithmetic (`mpmath.iv`, `dps = 50`) in `experiments/results/S23_stage2_3_certificate.json`, `experiments/results/S22_stage1_certificate.json`, and `experiments/results/S21_gate20a2c_theorem20a_certificate.json`:

| Symbol | Geometric / Analytic Meaning on True $\Sigma^*$ | Certified Bound | Source |
| :--- | :--- | :--- | :--- |
| $S_{\mathrm{cell}}^*$ | Normalized single-cell area $\frac{1}{4} P(\mathcal{E}^*; \mathbb{T}^3)$ | $[5.2883379919352449,\, 5.2883399942349649]$ | Frozen `S21` (`Theorem 20A`) |
| $c_0$ | Uncut 54-face $H^1(\Sigma^*)$ second-variation coercivity constant | $c_0 \ge 0.0286579887 > 0$ | Frozen `S21` (`Gate 20B`) |
| $\beta = \nu_2 - 1$ | Leading $K_4$ conical Hölder exponent $\pi/\arccos(-1/3) - 1$ | $\beta \in [0.6442677715360019,\, 0.6442677715360020]$ | Frozen `S22` (`Gate S22-B1`) |
| $\alpha_{\max}^{\mathrm{cert}}$ | $\min(\beta, \min_{f,v}(\pi/\omega_{f,v} - 1))$ ($\max_{f,v}\omega_{f,v} \le 109.601729^\circ$) | $\alpha_{\max} \ge 0.64230986 > 0.50$ | Frozen `S22` (`Gate S22-B1`) |
| $c_{\mathrm{edge}}$ | Edge-chord transversality $\inf_{e, x\in\overline{e^*}}\tau_{e^*}(x)\cdot\mathbf{u}_e$ | $c_{\mathrm{edge}} \ge 0.93602386 > 0.80$ | Frozen `S22` (`Gate S22-B2`) |
| $\max_f\|\nabla u_f^*\|_{L^\infty}$ | Max face graph slope over fixed plane $P_f$ ($\nu_f^*\cdot\mathbf{n}_f \ge 0.9855$) | $\max_f\|\nabla u_f^*\|_{L^\infty(\overline{\Omega}_f)} \le 0.17159106 < 0.20$ | Frozen `S22` (`Gate S22-B4`) |
| $d_{\min}(\Sigma_T^*)$ | Minimum pairwise Euclidean distance among all 46 $K_4$ vertices on $\mathbb{T}^3$ | $d_{\min}(\Sigma_T^*) \ge 0.31854329$ | Frozen `S22` (`Gate S22-B3`) |
| $\Delta X_{\mathrm{true}}$ | True-vs-surrogate 3D position bound $\sup_{X_0\in\Sigma_0}|X^* - X_0|_2$ | $\Delta X_{\mathrm{true}} \le 1.0668698 \times 10^{-7}$ | `Gate S23-G` (`S21` Thm. 20A) |
| $\Delta\nu_{\mathrm{true}}$ | True-vs-surrogate 3D unit-normal bound $\sup_{X_0\in\Sigma_0}|\nu^*(X^*) - \nu_0(X_0)|_2$ | $\Delta\nu_{\mathrm{true}} \le 9.208029 \times 10^{-6}$ | `Gate S23-G` (`S21` Thm. 20A) |
| $\sigma_{\mathrm{star}}^{\mathrm{cert}}$ | $\inf_{b\in\{0..7\}}\inf_{y\in\partial\widetilde{C}_b^*} (y - z_b^*)\cdot\nu_{\partial\widetilde{C}_b^*}(y)$ (`Z12` & `Z14`, incl. $F_2^\pm$) | $\sigma_{\mathrm{star}}^{\mathrm{cert}} \ge 0.39121346 > 0$ | `Gate S23-G` (`Check G1`) |
| $[R_{\min}^{\mathrm{cert}}, R_{\max}^{\mathrm{cert}}]$ | Lifted chamber boundary radius $|y - z_b^*|_2$ across all 8 chambers | $[0.49999989,\, 0.72504415] \subset (0, 1.0)$ | `Gate S23-G` (`Check G1`) |
| $\rho_{\mathrm{vol}},\, r_{\mathrm{vf}}$ | Dual spanning-tree Almgren ball radius $\rho_{\mathrm{vol}}$ and $r_{\mathrm{vf}} = 2\rho_{\mathrm{vol}}$ | $\rho_{\mathrm{vol}} = \tfrac{1}{20} = 0.05,\quad r_{\mathrm{vf}} = \tfrac{1}{10} = 0.10,\quad 4\rho_{\mathrm{vol}} = \tfrac{1}{5} = 0.20$ | `Gate S23-G` (`Check G2`) |
| $\delta_{\mathrm{sing}}^{\mathrm{cert}}$ | 27-shift ball clearance $\min_{a,\ell}\operatorname{dist}_{\mathbb{T}^3}(B_{\rho_{\mathrm{vol}}}(x_\ell^{(a)}), \Sigma_Y^* \cup \Sigma_T^*)$ | $\delta_{\mathrm{sing}}^{\mathrm{cert}} \ge 0.21123008 > 0$ | `Gate S23-G` (`Check G2`) |
| $\delta_{\mathrm{noninc}}^{\mathrm{cert}}$ | 27-shift ball clearance to all 53 non-incident faces & 26 non-zero self-shifts | $\delta_{\mathrm{noninc}}^{\mathrm{cert}} \ge 0.20133933 > 0$ | `Gate S23-G` (`Check G2`) |
| $\delta_{\mathrm{intra}}^{\mathrm{cert}}$ | 27-shift intra-family ball gap $\min_{a,\ell\neq m}\operatorname{dist}_{\mathbb{T}^3}(B_{\rho_{\mathrm{vol}}}(x_\ell^{(a)}), B_{\rho_{\mathrm{vol}}}(x_m^{(a)}))$ | $\delta_{\mathrm{intra}}^{\mathrm{cert}} \ge 0.51237208 > 0$ | `Gate S23-G` (`Check G2`) |
| $\delta_{\mathrm{cross}}^{\mathrm{cert}}$ | 27-shift cross-family ball separation $\min_{\ell,m}\operatorname{dist}_{\mathbb{T}^3}(B_{\rho_{\mathrm{vol}}}(x_\ell^{(1)}), B_{\rho_{\mathrm{vol}}}(x_m^{(2)}))$ | $\delta_{\mathrm{cross}}^{\mathrm{cert}} \ge 0.60710647 > 4\rho_{\mathrm{vol}} = 0.20$ | `Gate S23-G` (`Check G2`) |

*Technical Notes on `Gate S23-G` Enclosures (`Check G1` & `Check G2`):*
- **Pointwise Euclidean chamber radius vs. 3D Cartesian sub-box hull:** In `Lemma L1` Step 4 below, the proof uses the certified pointwise Euclidean radius enclosure $R_{\max}^{\mathrm{cert}} \le 0.72504415 < 1.0$ (evaluated directly on the 2D Coons/Taylor-model and near-corner FTC sub-cells of $\partial\widetilde{C}_b^*$ plus $\Delta X_{\mathrm{true}}$). In `S23_stage2_3_certificate.json` (`all_8_lifted_chambers_stamped`), `Check G1` also records the coarser 3D axis-aligned Cartesian sub-box hull diagnostic `lifted_box_radius_hi <= 0.72819 < 1.0` obtained after wrapping curved surface sub-cells in 3D `[x_lo, x_hi] x [y_lo, y_hi] x [z_lo, z_hi]` boxes; both bounds lie strictly below $1.0$.
- **Closed-form `e48` 3D edge coordinate recovery (`Check G2`):** The reference `e48` triple-junction curve $X(t) = (x(t), y(t), z(t))$ is the intersection of the reference `F1` face ($O_1 = (0,0,0)$, $E_{1,U} = (-\frac{2}{\sqrt{5}}, 0, \frac{1}{\sqrt{5}})$, $E_{1,V} = (0, 1, 0)$) with its cyclic $C_3$-partner ($X_{C_3} = (z, x, y)$ in the same `F1` frame). The certified `edge_id = 3` boundary slices `f1_top_nr` (offset `0`) and `f1_lft` (offset `4`) enclose the in-plane coordinates $(u_{1b}, v_{1b}) = (X\cdot E_{1,U},\, X\cdot E_{1,V}) = \big(\frac{-2x + z}{\sqrt{5}},\, y\big)$ and $(u_{1a}, v_{1a}) = (X_{C_3}\cdot E_{1,U},\, X_{C_3}\cdot E_{1,V}) = \big(\frac{-2z + y}{\sqrt{5}},\, x\big)$. Inverting directly yields the exact closed-form 3D coordinate recovery $X = \big(v_{1a},\; v_{1b},\; \sqrt{5}\,u_{1b} + 2\,v_{1a}\big)$ (independently cross-checked to $< 10^{-12}$ against the brute-force 106-bit C99 `ddiv` face sub-boxes across all 27 periodic shifts).

#### Explicit Compliance with All Four Anti-Shortcut Guardrails (`Spec S23` §2)

1. **Zero $C^{2,1}$ Regularity Leak from `Leonardi–Maggi (2017)`:** As audited in frozen `S21` Part IV, `Leonardi–Maggi (2017)` Remark 1.2 (`\eqref{hp}`, line 808 of `ICP2_submit.tex`) requires closed faces of class $C^{2,1}$ up to $\Sigma_T^*$, which fails on $\Sigma^*$ (`|A_{f^*}| \asymp d_T^{\nu_2-2} \notin L^\infty$ on sectors 1–4 at each `24k` and `6d` vertex, with zero leading coefficient on sectors 0 and 5 and on all sectors at `16i`). Accordingly, **nowhere in this document** do we invoke `Theorem 1.3`, `Remark 1.2`, `Lemmas 4.6–4.8`, or `Section 5` of `Leonardi–Maggi (2017)`. We use **exclusively**:
   - `Theorem A` (`\label{thm david}`, lines 431–468 of `ICP2_submit.tex`, citing `David 2010` Definition 1.10, eq. (1.13), eq. (3.13), Proposition 3.14, Theorem 12.8, and Corollary 12.25) for single $(\mathbf{M}, \xi, \delta)$-almost-minimal sets in $\mathbb{R}^3$;
   - `Theorem 2.1` (`\label{thm david plug}`, lines 476–483 & Appendix A `Proposition A.1` `\label{lemma F}`, lines 1917–2078 of `ICP2_submit.tex`), which converts $(\Lambda, r_0)$-minimality of a single competitor cluster $\mathcal{E}^{(m)}$ into David's local Lipschitz deformation inequality `\eqref{david almost-minimal}` with **zero** reference cluster $\mathcal{E}^*$; and
   - `Theorem 1.1` (`\label{thm structure in R3}`, statement at line 249; proof in §2.3, lines 487–568 of `ICP2_submit.tex`), which describes the local $(\Sigma_{\mathrm{reg}}, \Sigma_Y, \Sigma_T)$ stratification of $(\Lambda, r_0)$-minimizers themselves, again with **zero** reference cluster $\mathcal{E}^*$.
2. **Zero A Priori $(\Lambda, r_0)$-Minimality Assumption on $\mathcal{E}^*$:** We never assume that $\mathcal{E}^*$ is $(\Lambda, r_0)$-minimizing. Instead, `Lemma L1` establishes a global calibration floor $P(\mathcal{E}) - P(\mathcal{E}^*) \ge -C_5 D(\mathcal{E})^{4/5}$ across all finite-perimeter 8-clusters on $\mathbb{T}^3$ (requiring zero a priori $(\Lambda, r_0)$-minimality or topological assumptions), and `Lemma L3` derives the David excess bound at every point of $\Sigma^{(m)}$ directly by spherical coarea slicing against $\mathcal{E}^* + a_m$ using $D(\mathcal{E}^{(m)}) \le C_5^5 m^{-5}$.
3. **Strict Local Isometric Torus Lifting:** All blowups, current pushforwards, and David diffeomorphism charts operate inside Euclidean balls $B_{3r}(x_0)$ with $3r < 1/2$, where $\pi$ is an exact metric isometry, while global radial chamber coordinates in `Lemma L1` use only the certified injectivity $R_{\max}^{\mathrm{cert}} \le 0.725045 < 1.0$.
4. **169-Bit Interval Certification of Chamber Star-Shapedness:** Both $Pm\bar{3}n$ chamber orbits $\widetilde{Z}_{12}^*$ ($12$ `F1` faces) and $\widetilde{Z}_{14}^*$ ($2$ `F3` + $4$ `F1` + $8$ `F2` faces, including both $F_2^+$ and the $C_2'$-antisymmetric half $F_2^-$ where $h_2(u, -v) = -h_2(u, v)$) are certified strictly star-shaped in 169-bit `mpmath.iv` with full `S20v4`/`S21` true-vs-surrogate position and normal error transfers.

---

## 2. `Lemma L1`: Global $C^{0,\beta}(\mathbb{T}^3) \cap W^{1,5}(\mathbb{T}^3)$ Paired Calibration & Supercritical Perimeter Floor

> **Lemma L1 (Global Paired Calibration & Supercritical $D(\mathcal{E})^{4/5}$ Floor).** *There exist eight periodic vector fields $\xi_0, \xi_1, \dots, \xi_7 \in C^{0,\beta}(\mathbb{T}^3; \mathbb{R}^3) \cap W^{1,5}(\mathbb{T}^3; \mathbb{R}^3)$ (where $\beta = \nu_2 - 1 \approx 0.64426777$) satisfying:*
> 1. **Global 28-Pair Calibration Bound:** *$\big|\xi_p(x) - \xi_q(x)\big|_2 \le 1$ for every $0 \le p < q \le 7$ and every $x \in \mathbb{T}^3$;*
> 2. **Exact Interface Normal Saturation on $\Sigma^*$:** *$\xi_b(x) - \xi_c(x) = \nu_{bc}^*(x)$ for every $0 \le b \neq c \le 7$ and every $x \in \Sigma_{bc}^* = \partial^* C_b^* \cap \partial^* C_c^*$ (where $\nu_{bc}^* = \nu_{C_b^*}$ is the unit normal pointing from $C_b^*$ into $C_c^*$);*
> 3. **Zero Distributional Surface Jump:** *Each $\xi_b$ belongs globally to $W^{1,5}(\mathbb{T}^3; \mathbb{R}^3)$, so its distributional divergence $\operatorname{div}\xi_b \in L^5(\mathbb{T}^3)$ is an $L^5(\mathbb{T}^3)$ function with zero singular measure on $\Sigma^*$ or on internal chamber ray fans.*
>
> *Consequently, setting $C_5 := 2^{7/5}\max_{0\le b\le 7}\|\operatorname{div}\xi_b\|_{L^5(\mathbb{T}^3)} < \infty$, every finite-perimeter 8-chamber partition $\mathcal{E} = (E_0, \dots, E_7)$ of $\mathbb{T}^3$ satisfies*
> $$
> P(\mathcal{E}; \mathbb{T}^3) - P(\mathcal{E}^*; \mathbb{T}^3) \ge -C_5\, D(\mathcal{E})^{4/5}.
> $$

### Proof of Lemma L1

We construct continuous trace fields $\bar{\xi}_0, \dots, \bar{\xi}_7 : \Sigma^* \to \mathbb{R}^3$ bottom-up across the 0-skeleton $\Sigma_T^*$, the 1-skeleton $\Sigma_Y^*$, and the 2-skeleton $\Sigma_{\mathrm{reg}}^*$, then extend all eight fields simultaneously into each of the eight star-shaped chambers $C_0^*, \dots, C_7^*$ by radial homogeneity of degree $1$, and finally apply the $W^{1,5} \cap C^0$ Gauss–Green theorem for sets of finite perimeter.

#### Step 1: Intrinsic 8-Field Definition on the 46 $K_4$ Vertices $\Sigma_T^*$ (Zero Monodromy on $\mathbb{T}^3$)

Fix any vertex $v^* \in \Sigma_T^*$, and let $\mathcal{C}(v^*) \subset \{0, \dots, 7\}$ denote the set of $4$ distinct chambers meeting at $v^*$. Because the tangent cone $T_{v^*}\Sigma^* = K_{4,v^*}^0$ is isometric to the regular tetrahedral minimal cone, the $4$ outward unit edge tangents $\{\mathbf{t}_{v^*,c}\}_{c\in\mathcal{C}(v^*)} \subset \mathbb{S}^2$ (indexed so that $\mathbf{t}_{v^*,c}$ is the ray of $K_{4,v^*}^0$ **opposite** chamber $c$, i.e., shared by the three chambers $\mathcal{C}(v^*) \setminus \{c\}$) satisfy $\sum_{c\in\mathcal{C}(v^*)} \mathbf{t}_{v^*,c} = 0$ and $\mathbf{t}_{v^*,c} \cdot \mathbf{t}_{v^*,d} = -\frac{1}{3}$ ($c \neq d$). Setting $p_{v^*,c} := -\sqrt{3/8}\,\mathbf{t}_{v^*,c}$ (pointing into chamber $c$), we have $|p_{v^*,c}|_2 = \sqrt{3/8}$, $\sum_{c\in\mathcal{C}(v^*)} p_{v^*,c} = 0$, and $|p_{v^*,d} - p_{v^*,c}|_2^2 = \frac{3}{8}(2 + \frac{2}{3}) = 1$ for $c \neq d$, so the limiting unit normal $\nu_{cd}^*(v^*)$ of the incident face $f_{cd}^*$ pointing from $C_c^*$ into $C_d^*$ is precisely $\nu_{cd}^*(v^*) = p_{v^*,d} - p_{v^*,c}$.

Define $\bar{\xi}_p(v^*) \in \mathbb{R}^3$ for all $p \in \{0, \dots, 7\}$ intrinsically in terms of the oriented face normals by
$$
\bar{\xi}_c(v^*) := \frac{1}{4}\sum_{d \in \mathcal{C}(v^*)\setminus\{c\}} \nu_{cd}^*(v^*) = -p_{v^*,c} = +\frac{3}{4}\sqrt{\frac{2}{3}}\,\mathbf{t}_{v^*,c} \quad (c \in \mathcal{C}(v^*)), \qquad \bar{\xi}_p(v^*) := 0 \quad (p \notin \mathcal{C}(v^*)).
$$
*(Here we used $\sum_{d\in\mathcal{C}(v^*)\setminus\{c\}}(p_{v^*,d} - p_{v^*,c}) = (-p_{v^*,c}) - 3 p_{v^*,c} = -4 p_{v^*,c}$ and $\sqrt{3/8} = \frac{3}{4}\sqrt{2/3}$.)* Notice that this definition is **purely analytic**: it depends **solely** on the local oriented normals $\nu_{cd}^*(v^*)$ of $\Sigma^*$ and therefore exhibits zero global orientation or permutation monodromy around periodic loops of $\mathbb{T}^3$ (with non-certifying float64 diagnostic corroboration `[N]` at tolerance `1e-13` across all 46 vertices in `Gate S23-G`, `Check G3`; the $\le 1$ pairwise bound below is 100% analytic and does not rely on `Check G3`). Moreover, all $\binom{8}{2} = 28$ pairs satisfy $|\bar{\xi}_p(v^*) - \bar{\xi}_q(v^*)|_2 \le 1$ analytically:
- If $c \neq d \in \mathcal{C}(v^*)$: $\bar{\xi}_c(v^*) - \bar{\xi}_d(v^*) = p_{v^*,d} - p_{v^*,c} = \nu_{cd}^*(v^*)$, so $|\bar{\xi}_c(v^*) - \bar{\xi}_d(v^*)|_2 = 1$.
- If $c \in \mathcal{C}(v^*)$ and $p \notin \mathcal{C}(v^*)$: $|\bar{\xi}_c(v^*) - \bar{\xi}_p(v^*)|_2 = |p_{v^*,c}|_2 = \sqrt{3/8} < 1$.
- If $p, q \notin \mathcal{C}(v^*)$: $|\bar{\xi}_p(v^*) - \bar{\xi}_q(v^*)|_2 = 0 \le 1$.

#### Step 2: Intrinsic Extension Along All 92 $Y$-Edges $\Sigma_Y^*$ (All 28 Pairwise Bounds Verified Explicitly)

Fix any triple-junction curve $e^* \subset \Sigma_Y^*$, fix an orientation of $e^*$ from endpoint $v_-^* \in \Sigma_T^*$ to endpoint $v_+^* \in \Sigma_T^*$ ($v_-^* \neq v_+^*$ on `A15`), and let $\tau_{e^*}(x) \in C^{0,\beta}(\overline{e^*}; \mathbb{S}^2) \cap C^\infty(e^*; \mathbb{S}^2)$ denote the unit tangent vector pointing from $v_-^*$ toward $v_+^*$. Thus the outward ray tangent of $e^*$ from $v_-^*$ is $\mathbf{t}_{v_-^*, i_-} = +\tau_{e^*}(v_-^*)$, whereas the outward ray tangent of $e^*$ from $v_+^*$ (pointing into $e^*$ from $v_+^*$) is $\mathbf{t}_{v_+^*, i_+} = -\tau_{e^*}(v_+^*)$. Here:
- $\{i_1, i_2, i_3\} := \mathcal{C}(v_-^*) \cap \mathcal{C}(v_+^*)$ are the three distinct chambers meeting along $e^*$;
- $i_- \in \mathcal{C}(v_-^*) \setminus \{i_1, i_2, i_3\}$ is the fourth chamber incident to $v_-^*$ (opposite $e^*$ at $v_-^*$); and
- $i_+ \in \mathcal{C}(v_+^*) \setminus \{i_1, i_2, i_3\}$ is the fourth chamber incident to $v_+^*$ (opposite $e^*$ at $v_+^*$; note that on periodic $\mathbb{T}^3$, $i_-$ and $i_+$ may either be distinct or coincide — diagnostic `Check G3` `[N]` counts $12$ edges with $i_- = i_+$ — and our unified analytic Kronecker-delta formula below handles both cases simultaneously with zero reliance on `Check G3`).

For each of the three incident chambers $c \in \{i_1, i_2, i_3\}$ and every $x \in \overline{e^*}$, define the transverse $120^\circ$ component
$$
w_c(x) := \frac{1}{3}\sum_{d \in \{i_1, i_2, i_3\}\setminus\{c\}} \nu_{cd}^*(x) \in \tau_{e^*}(x)^\perp,
$$
where $\nu_{cd}^*(x) \in \tau_{e^*}(x)^\perp$ is the smooth unit normal to the incident face $f_{cd}^*$ along $e^*$ pointing from $C_c^*$ into $C_d^*$. Because the three unit normals around $e^*$ meet at exact $120^\circ$ angles ($\nu_{ab}^* + \nu_{bc}^* + \nu_{ca}^* = 0$ and $\nu_{ab}^*\cdot\nu_{ac}^* = +\frac{1}{2}$ for $\{a, b, c\} = \{i_1, i_2, i_3\}$), we have at every $x \in \overline{e^*}$:
1. $w_c(x) \cdot \tau_{e^*}(x) = 0$ and $\sum_{c\in\{i_1,i_2,i_3\}} w_c(x) = 0$;
2. For $a \neq b \in \{i_1, i_2, i_3\}$ with third chamber $d$: $w_a(x) - w_b(x) = \frac{1}{3}\big(\nu_{ab}^* + \nu_{ad}^* - (\nu_{ba}^* + \nu_{bd}^*)\big) = \frac{1}{3}\big(2\nu_{ab}^* + (\nu_{ad}^* + \nu_{db}^*)\big) = \nu_{ab}^*(x)$;
3. $|w_a(x)|_2^2 = \frac{1}{9}\big(|\nu_{ab}^*|_2^2 + |\nu_{ad}^*|_2^2 + 2\nu_{ab}^*\cdot\nu_{ad}^*\big) = \frac{1}{9}(1 + 1 + 1) = \frac{1}{3}$.

Furthermore, check the exact endpoint differences at $v_-^*$ and $v_+^*$: for $c \in \{i_1, i_2, i_3\}$,
$$
\bar{\xi}_c(v_-^*) - w_c(v_-^*) = -p_{v_-^*,c} - \left(-p_{v_-^*,c} - \frac{1}{3}\,p_{v_-^*,i_-}\right) = +\frac{1}{3}\,p_{v_-^*,i_-} = -\frac{1}{3}\sqrt{\frac{3}{8}}\,\mathbf{t}_{v_-^*,i_-} = -\frac{1}{4}\sqrt{\frac{2}{3}}\,\tau_{e^*}(v_-^*),
$$
since $\sum_{d\in\{i_1,i_2,i_3\}\setminus\{c\}}(p_{v_-^*,d} - p_{v_-^*,c}) = (-p_{v_-^*,c} - p_{v_-^*,i_-}) - 2 p_{v_-^*,c} = -3 p_{v_-^*,c} - p_{v_-^*,i_-}$; and identically at $v_+^*$, since $\mathbf{t}_{v_+^*,i_+} = -\tau_{e^*}(v_+^*)$,
$$
\bar{\xi}_c(v_+^*) - w_c(v_+^*) = -\frac{1}{4}\sqrt{\frac{2}{3}}\,\mathbf{t}_{v_+^*,i_+} = +\frac{1}{4}\sqrt{\frac{2}{3}}\,\tau_{e^*}(v_+^*),
$$
while $\bar{\xi}_{i_-}(v_-^*) = +\frac{3}{4}\sqrt{\frac{2}{3}}\,\tau_{e^*}(v_-^*)$ and $\bar{\xi}_{i_+}(v_+^*) = +\frac{3}{4}\sqrt{\frac{2}{3}}\,\mathbf{t}_{v_+^*,i_+} = -\frac{3}{4}\sqrt{\frac{2}{3}}\,\tau_{e^*}(v_+^*)$.

Fix two smooth arclength cutoff functions $\psi_-, \psi_+ \in C^\infty(\overline{e^*}; [0, 1])$ such that $\psi_- \equiv 1$ on $B_{L_e^*/6}(v_-^*) \cap \overline{e^*}$, $\operatorname{supp}\psi_- \subset B_{L_e^*/3}(v_-^*) \cap \overline{e^*}$, $\psi_+ \equiv 1$ on $B_{L_e^*/6}(v_+^*) \cap \overline{e^*}$, and $\operatorname{supp}\psi_+ \subset B_{L_e^*/3}(v_+^*) \cap \overline{e^*}$, so $\psi_-(x)\psi_+(x) = 0$ everywhere on $\overline{e^*}$. Define the tangential shift
$$
s(x) := -\frac{1}{4}\sqrt{\frac{2}{3}}\,\Big(\psi_-(x) - \psi_+(x)\Big)\tau_{e^*}(x) \qquad (x \in \overline{e^*}),
$$
and define all eight fields $\bar{\xi}_0, \dots, \bar{\xi}_7$ along $\overline{e^*}$ by
$$
\bar{\xi}_c(x) := w_c(x) + s(x) \quad \big(c \in \{i_1, i_2, i_3\}\big), \qquad\qquad \bar{\xi}_p(x) := \frac{3}{4}\sqrt{\frac{2}{3}}\,\Big(\delta_{p, i_-}\psi_-(x) - \delta_{p, i_+}\psi_+(x)\Big)\tau_{e^*}(x) \quad \big(p \notin \{i_1, i_2, i_3\}\big),
$$
where $\delta_{p,q}$ is the Kronecker delta. By construction:
- **Exact endpoint trace continuity:** At $x = v_-^*$ ($\psi_- = 1, \psi_+ = 0$), $\bar{\xi}_c(v_-^*) = w_c(v_-^*) - \frac{1}{4}\sqrt{\frac{2}{3}}\tau_{e^*}(v_-^*)$ for $c \in \{i_1, i_2, i_3\}$, $\bar{\xi}_{i_-}(v_-^*) = +\frac{3}{4}\sqrt{\frac{2}{3}}\tau_{e^*}(v_-^*)$, and $\bar{\xi}_p(v_-^*) = 0$ for all $p \notin \mathcal{C}(v_-^*)$, matching Step 1 identically; the same holds at $x = v_+^*$ ($\psi_- = 0, \psi_+ = 1$), whether $i_- \neq i_+$ or $i_- = i_+$.
- **All 28 pairwise inequalities $|\bar{\xi}_p(x) - \bar{\xi}_q(x)|_2 \le 1$ on $\overline{e^*}$:** Because $\psi_-(x)\psi_+(x) = 0$, at any $x \in \overline{e^*}$ at most one of $\psi_-(x), \psi_+(x)$ is non-zero. Suppose $\psi_+(x) = 0$ and $\psi := \psi_-(x) \in [0, 1]$ (the case $\psi_-(x) = 0, \psi_+(x) \in [0, 1]$ is identical with $-\tau_{e^*}$ replacing $+\tau_{e^*}$ and $i_+$ replacing $i_-$). Using $w_c(x) \perp \tau_{e^*}(x)$ and $|w_c(x)|_2^2 = \frac{1}{3}$:
  1. For $c \neq d \in \{i_1, i_2, i_3\}$: $\bar{\xi}_c(x) - \bar{\xi}_d(x) = w_c(x) - w_d(x) = \nu_{cd}^*(x)$, so $|\bar{\xi}_c(x) - \bar{\xi}_d(x)|_2^2 \equiv 1$.
  2. For $c \in \{i_1, i_2, i_3\}$ and $p = i_-$: $\bar{\xi}_c(x) - \bar{\xi}_{i_-}(x) = w_c(x) - \big(\frac{1}{4} + \frac{3}{4}\big)\sqrt{\frac{2}{3}}\,\psi\,\tau_{e^*}(x) = w_c(x) - \psi\sqrt{\frac{2}{3}}\,\tau_{e^*}(x)$, so
     $$
     \big|\bar{\xi}_c(x) - \bar{\xi}_{i_-}(x)\big|_2^2 = |w_c(x)|_2^2 + \frac{2}{3}\psi^2 = \frac{1}{3} + \frac{2}{3}\psi^2 \le 1.
     $$
  3. For $c \in \{i_1, i_2, i_3\}$ and $p \notin \{i_1, i_2, i_3, i_-\}$ (here $\bar{\xi}_p(x) = 0$):
     $$
     \big|\bar{\xi}_c(x) - \bar{\xi}_p(x)\big|_2^2 = |w_c(x)|_2^2 + |s(x)|_2^2 = \frac{1}{3} + \frac{1}{16}\cdot\frac{2}{3}\psi^2 = \frac{1}{3} + \frac{1}{24}\psi^2 \le \frac{3}{8} < 1.
     $$
  4. For $p = i_-$ and $q \notin \{i_1, i_2, i_3, i_-\}$ (including $q = i_+$ when $i_+ \neq i_-$):
     $$
     \big|\bar{\xi}_{i_-}(x) - \bar{\xi}_q(x)\big|_2^2 = \left(\frac{3}{4}\right)^{\!2}\frac{2}{3}\psi^2 = \frac{3}{8}\psi^2 \le \frac{3}{8} < 1.
     $$
  5. For $p, q \notin \{i_1, i_2, i_3, i_-\}$: $|\bar{\xi}_p(x) - \bar{\xi}_q(x)|_2^2 = 0 \le 1$.
- **Regularity along $\overline{e^*}$:** By `S22` Lemma 1.1, $\nu_{cd}^*, \tau_{e^*} \in C^{0,\beta}(\overline{e^*}) \cap C^\infty(e^*)$ with $|\partial_s^m \nu_{cd}^*(x)| + |\partial_s^m \tau_{e^*}(x)| \le C_m d_T(x)^{\beta - m}$ ($m = 1, 2$, where $d_T(x) := \operatorname{dist}_{\mathbb{T}^3}(x, \Sigma_T^*)$), and $\partial_s \psi_\pm \equiv 0$ near $v_\pm^*$. Thus $\bar{\xi}_p|_{\overline{e^*}} \in C^{0,\beta}(\overline{e^*}; \mathbb{R}^3) \cap C^\infty(e^*; \mathbb{R}^3)$ satisfies $|\partial_s^m \bar{\xi}_p(x)| \le C_m' d_T(x)^{\beta - m}$ ($m = 1, 2$) for all $p \in \{0, \dots, 7\}$.

#### Step 3: 2D Planar Harmonic Extension on All 54 Faces in the Gram–Schmidt Frame of $\nu_{12}^*(y)^\perp$

Fix any face $f^*$ separating $c_1 := c_{\mathrm{out}}(f)$ and $c_2 := c_{\mathrm{in}}(f)$ with unit normal $\nu_{12}^* := \nu_f^*$ pointing from $C_{c_1}^*$ into $C_{c_2}^*$. Let $P_f$ be the reference face plane (`S22` §1.1) with constant orthonormal basis $\{\mathbf{e}_{f,1}^0, \mathbf{e}_{f,2}^0\}$ and unit normal $\mathbf{n}_f$, so $\overline{f^*} = \{x_f^*(y) := y + u_f^*(y)\mathbf{n}_f : y \in \overline{\Omega}_f\}$ with $u_f^* \in C^{1,\beta}(\overline{\Omega}_f) \cap C^\infty(\overline{\Omega}_f \setminus \Pi_{P_f}(\Sigma_T^*))$. By `Gate S22-B4`, $\|\nabla_y u_f^*\|_{L^\infty(\overline{\Omega}_f)} \le 0.171592 < 0.20$, so $\nu_{12}^*(x_f^*(y)) \cdot \mathbf{n}_f = (1 + |\nabla_y u_f^*(y)|^2)^{-1/2} \ge 0.9855 > 0$ on $\overline{\Omega}_f$. Consequently, Gram–Schmidt orthogonal projection of $\mathbf{e}_{f,1}^0$ onto $\nu_{12}^*(x_f^*(y))^\perp$,
$$
\tilde{e}_1(y) := \mathbf{e}_{f,1}^0 - \big(\mathbf{e}_{f,1}^0 \cdot \nu_{12}^*(x_f^*(y))\big)\nu_{12}^*(x_f^*(y)), \qquad e_1(y) := \frac{\tilde{e}_1(y)}{|\tilde{e}_1(y)|_2}, \qquad e_2(y) := \nu_{12}^*(x_f^*(y)) \times e_1(y),
$$
is non-degenerate everywhere on $\overline{\Omega}_f$ (since $|\tilde{e}_1(y)|_2 = \sqrt{1 - (\mathbf{e}_{f,1}^0\cdot\nu_{12}^*)^2} \ge \nu_{12}^*\cdot\mathbf{n}_f \ge 0.9855$) and defines a global orthonormal frame $\{\nu_{12}^*(x_f^*(y)), e_1(y), e_2(y)\}$ on $\overline{\Omega}_f$ belonging to $C^{0,\beta}(\overline{\Omega}_f) \cap C^\infty(\overline{\Omega}_f \setminus \Pi_{P_f}(\Sigma_T^*))$ with
$$
\big|D_y^m \nu_{12}^*(x_f^*(y))\big| + \big|D_y^m e_1(y)\big| + \big|D_y^m e_2(y)\big| \le C_m\,\operatorname{dist}\big(y, \Pi_{P_f}(\Sigma_T^*)\big)^{\beta - m} \qquad (m \in \{1, 2\})
$$
by `S22` Lemma 1.1.

For each $p \in \{0, \dots, 7\}$, decompose the already-constructed continuous 1-skeleton trace $y \in \partial\Omega_f \mapsto \bar{\xi}_p(x_f^*(y))$ in this orthonormal frame:
$$
g_{p,0}(y) := \bar{\xi}_p(x_f^*(y)) \cdot \nu_{12}^*(x_f^*(y)), \qquad \vec{g}_p(y) := \Big(\bar{\xi}_p(x_f^*(y))\cdot e_1(y),\; \bar{\xi}_p(x_f^*(y))\cdot e_2(y)\Big) \in \mathbb{R}^2 \qquad (y \in \partial\Omega_f).
$$
Observe the exact simplification for $p \in \{c_1, c_2\}$ on $\partial\Omega_f$: along every boundary edge $e^* \subset \partial f^*$, $\{c_1, c_2\} \subset \{i_1, i_2, i_3\}$, $\nu_{12}^* = w_{c_1} - w_{c_2} \perp \tau_{e^*}$, $s(x) \parallel \tau_{e^*} \implies s(x)\cdot\nu_{12}^* \equiv 0$, and $(w_{c_1} + w_{c_2})\cdot(w_{c_1} - w_{c_2}) = |w_{c_1}|_2^2 - |w_{c_2}|_2^2 = \frac{1}{3} - \frac{1}{3} = 0$. Therefore,
$$
g_{c_1,0}\big|_{\partial\Omega_f} \equiv +\frac{1}{2}, \qquad g_{c_2,0}\big|_{\partial\Omega_f} \equiv -\frac{1}{2} \quad \Big(c_{12}\big|_{\partial\Omega_f} := \frac{1}{2}(g_{c_1,0} + g_{c_2,0})\big|_{\partial\Omega_f} \equiv 0\Big), \qquad \vec{g}_{c_1}\big|_{\partial\Omega_f} \equiv \vec{g}_{c_2}\big|_{\partial\Omega_f} =: \vec{g}_{12},
$$
with $|\vec{g}_{12}(y)|_2^2 = |\bar{\xi}_{c_1}|_2^2 - \frac{1}{4} = \frac{1}{3} + |s|_2^2 - \frac{1}{4} \le \frac{1}{12} + \frac{1}{24} = \frac{1}{8} \le \frac{3}{4}$ on $\partial\Omega_f$.

For every $p \in \{0, \dots, 7\}$, let $\alpha_p \in C^0(\overline{\Omega}_f) \cap C^\infty(\Omega_f)$ and $\vec{\eta}_p = (\eta_{p,1}, \eta_{p,2}) \in C^0(\overline{\Omega}_f; \mathbb{R}^2) \cap C^\infty(\Omega_f; \mathbb{R}^2)$ be the unique classical flat 2D harmonic extensions on $\Omega_f \subset P_f$ (Perron's method on the $C^{1,\beta}$ polygon $\Omega_f$ whose exterior corner angles satisfy $2\pi - \omega_{f,v^*} > \pi$; Gilbarg–Trudinger, *Elliptic Partial Differential Equations of Second Order*, §2.8):
$$
\Delta_{P_f} \alpha_p = 0 \quad \text{in } \Omega_f, \quad \alpha_p\big|_{\partial\Omega_f} = g_{p,0}, \qquad\qquad \Delta_{P_f} \vec{\eta}_p = 0 \quad \text{in } \Omega_f, \quad \vec{\eta}_p\big|_{\partial\Omega_f} = \vec{g}_p,
$$
and define on $\overline{f^*}$:
$$
\bar{\xi}_p\big(x_f^*(y)\big) := \alpha_p(y)\,\nu_{12}^*\big(x_f^*(y)\big) + \eta_{p,1}(y)\,e_1(y) + \eta_{p,2}(y)\,e_2(y) \qquad (y \in \overline{\Omega}_f,\; p = 0, \dots, 7).
$$
We verify three properties on $\overline{f^*}$:
1. **Exact normal jump on $f^*$ and boundary trace matching:** By uniqueness of harmonic extension, $\alpha_{c_1} \equiv +\frac{1}{2}$, $\alpha_{c_2} \equiv -\frac{1}{2}$ ($c_{12} \equiv 0$), and $\vec{\eta}_{c_1} \equiv \vec{\eta}_{c_2} =: \vec{\eta}_{12}$ on $\overline{\Omega}_f$. Hence $\bar{\xi}_{c_1}(x) - \bar{\xi}_{c_2}(x) = (+\frac{1}{2} - (-\frac{1}{2}))\nu_{12}^*(x) = \nu_{12}^*(x)$ identically on $\overline{f^*}$, and on $\partial f^*$ every $\bar{\xi}_p$ coincides with its 1-skeleton trace from Step 2.
2. **Preservation of $|\vec{\eta}_{12}|_2^2 \le \frac{3}{4}$ and all 28 pairwise bounds $|\bar{\xi}_p - \bar{\xi}_q|_2 \le 1$ via the Maximum Principle:**
   Because $\Delta_{P_f}\vec{\eta}_{12} = 0$, $\Delta_{P_f}|\vec{\eta}_{12}|_2^2 = 2|\nabla_{P_f}\eta_{12,1}|_2^2 + 2|\nabla_{P_f}\eta_{12,2}|_2^2 \ge 0$ in $\Omega_f$, so $\max_{\overline{\Omega}_f}|\vec{\eta}_{12}|_2^2 = \max_{\partial\Omega_f}|\vec{g}_{12}|_2^2 \le \frac{1}{8} \le \frac{3}{4}$. More generally, for **every** pair $0 \le p < q \le 7$, pointwise orthonormality of $\{\nu_{12}^*(x_f^*(y)), e_1(y), e_2(y)\}$ yields
   $$
   F_{pq}(y) := \big|\bar{\xi}_p(x_f^*(y)) - \bar{\xi}_q(x_f^*(y))\big|_2^2 = \big(\alpha_p(y) - \alpha_q(y)\big)^2 + \big|\vec{\eta}_p(y) - \vec{\eta}_q(y)\big|_2^2 \qquad (y \in \overline{\Omega}_f).
   $$
   Since $\alpha_p - \alpha_q$ and $\vec{\eta}_p - \vec{\eta}_q$ are harmonic in $\Omega_f$, $F_{pq}$ is subharmonic in $\Omega_f$:
   $$
   \Delta_{P_f} F_{pq} = 2\big|\nabla_{P_f}(\alpha_p - \alpha_q)\big|_2^2 + 2\big|\nabla_{P_f}(\eta_{p,1} - \eta_{q,1})\big|_2^2 + 2\big|\nabla_{P_f}(\eta_{p,2} - \eta_{q,2})\big|_2^2 \ge 0 \qquad \text{in } \Omega_f.
   $$
   By the Maximum Principle on $\overline{\Omega}_f$ and Step 2 on $\partial\Omega_f$, $\max_{y\in\overline{\Omega}_f}|\bar{\xi}_p(x_f^*(y)) - \bar{\xi}_q(x_f^*(y))|_2^2 = \max_{y\in\partial\Omega_f} F_{pq}(y) \le 1$ for all 28 pairs $(p, q)$, and $|\bar{\xi}_p(x)|_2 \le \sqrt{3/8} < 1$ for all $p \in \{0, \dots, 7\}$.
3. **$C^{0,\beta}(\overline{f^*})$ regularity and isolated $O(d_T^{\beta - 1})$ corner gradient bound (zero interior-face or $Y$-edge singularities):**
   *(Note a crucial regularity subtlety: on $\partial\Omega_f$, $g_p := (g_{p,0}, \vec{g}_p)$ takes inner products with $\{\nu_{12}^*, e_1, e_2\}$, which are $C^{0,\beta}$ and need not be $C^{1,\beta}$ at the corners $p_v = \Pi_{P_f}(v^*)$. We therefore prove $H_p := (\alpha_p, \eta_{p,1}, \eta_{p,2}) \in C^{0,\beta}(\overline{\Omega}_f) \cap C^\infty(\overline{\Omega}_f \setminus \Pi_{P_f}(\Sigma_T^*))$ and $|\nabla_y H_p(y)| \le C \operatorname{dist}(y, \Pi_{P_f}(\Sigma_T^*))^{\beta - 1}$ directly by a constant-subtracted superharmonic barrier and dyadic Schauder scaling, without subtracting any corner affine plane.)*
   - Fix any scalar component $h$ of $H_p$ with boundary data $g = h|_{\partial\Omega_f}$. Along each smooth boundary arc $\Gamma_\pm$ meeting at a corner $p_v = \Pi_{P_f}(v^*)$ (interior opening angle $\omega := \omega_{f,v^*} \le 109.6018^\circ < \frac{2\pi}{3}$ by `Gate S22-B1`), Step 2 and the frame derivative bound give $|\partial_\sigma g(\gamma_\pm(\sigma))| \le C_1 \sigma^{\beta - 1}$ and $|\partial_\sigma^2 g(\gamma_\pm(\sigma))| \le C_2 \sigma^{\beta - 2}$ in arclength $\sigma > 0$ from $p_v$, whence $|g(y) - g(p_v)| \le (C_1/\beta)\sigma^\beta \le C_0 |y - p_v|^\beta$ on $\partial\Omega_f \cap B_{\rho_1}(p_v)$.
   - Because $\beta \approx 0.64427 < 1.64230 \le \frac{\pi}{\omega}$ (`Gate S22-B1`), the angular gap $\eta_\beta := \pi - \beta\omega > \pi - 0.65\cdot\frac{2\pi}{3} = \frac{17}{30}\pi > 0$ is strictly positive. In polar coordinates $(r, \theta)$ around $p_v$ aligned with the corner rays $\theta = 0$ and $\theta = \omega$, set $\gamma_\beta := \beta + \frac{\eta_\beta}{3\omega} > \beta$, $\varepsilon_\theta := \frac{\eta_\beta}{6\gamma_\beta} > 0$, and
     $$
     B_\beta(r, \theta) := r^\beta \cos\!\left(\gamma_\beta\!\left(\theta - \frac{\omega}{2}\right)\right).
     $$
     For all $\theta \in [-\varepsilon_\theta, \omega + \varepsilon_\theta]$, $\gamma_\beta|\theta - \omega/2| \le \frac{\pi}{2} - \frac{\eta_\beta}{6}$, so $\cos(\gamma_\beta(\theta - \omega/2)) \ge \sin(\eta_\beta/6) =: c_B > 0$ and $\Delta_y B_\beta = (\beta^2 - \gamma_\beta^2) r^{\beta - 2}\cos(\gamma_\beta(\theta - \omega/2)) \le -(\gamma_\beta^2 - \beta^2) c_B r^{\beta - 2} < 0$. Choosing $\rho_0 \in (0, \rho_1)$ small enough that $\overline{\Omega}_f \cap \overline{B_{\rho_0}(p_v)} \subset \{-\varepsilon_\theta \le \theta \le \omega + \varepsilon_\theta\}$, the maximum principle applied to $M_* B_\beta \pm (h - g(p_v))$ on $\Omega_f \cap B_{\rho_0}(p_v)$ yields
     $$
     \big|h(y) - g(p_v)\big| \le M_*\,|y - p_v|^\beta \qquad \forall\, y \in \overline{\Omega}_f \cap \overline{B_{\rho_0}(p_v)}.
     $$
   - For each dyadic shell $A_k := \overline{\Omega}_f \cap \{2^{-k-1}\rho_0 \le |y - p_v| \le 2^{-k}\rho_0\}$ ($k \ge 1$) inside $\widetilde{A}_k := \overline{\Omega}_f \cap \{2^{-k-2}\rho_0 \le |y - p_v| \le \min(\rho_0, 2^{-k+1}\rho_0)\}$, rescale $W_k(z) := 2^{k\beta}\big(h(p_v + 2^{-k}z) - g(p_v)\big)$ onto $\widetilde{S}_k := 2^k(\widetilde{A}_k - p_v) \subset \{\rho_0/4 \le |z| \le 2\rho_0\}$. Then $\Delta_z W_k = 0$, $\|W_k\|_{L^\infty(\widetilde{S}_k)} \le M_*(2\rho_0)^\beta$, and on the two disjoint vertex-free $C^{1,\beta}$ boundary arcs $\Gamma_{k,\pm}$ of $\widetilde{S}_k$, the rescaled Dirichlet trace $G_k(z) := 2^{k\beta}(g(p_v + 2^{-k}z) - g(p_v))$ has uniformly bounded $C^2(\Gamma_{k,\pm})$ norm $\|G_k\|_{C^0} + \|\partial_\tau G_k\|_{C^0} + \|\partial_\tau^2 G_k\|_{C^0} \le C_3$ independent of $k$ (since $2^{k\beta} \cdot 2^{-km} (2^{-k}|z|)^{\beta - m} = |z|^{\beta - m}$ for $m = 1, 2$!). Flattening $\Gamma_{k,\pm}$ via the $C^{1,\beta}$ area-preserving shear of `S22` Lemma C2(1) Step 1c and applying the divergence-form $C^{1, 1/2}$ boundary Schauder estimate (Gilbarg–Trudinger, §8.11) plus interior harmonic gradient bounds gives $\|\nabla_z W_k\|_{C^0(S_k)} \le C_4$ uniformly for all $k \ge 1$. Scaling back $\nabla_y h(y) = 2^{k(1-\beta)}\nabla_z W_k(2^k(y - p_v))$ (and applying the same boundary Schauder bound on the vertex-free complement $\overline{\Omega}_f \setminus \bigcup_{v^*} B_{\rho_0/4}(p_v)$) proves $h \in C^{0,\beta}(\overline{\Omega}_f) \cap C^\infty(\overline{\Omega}_f \setminus \Pi_{P_f}(\Sigma_T^*))$ and $|\nabla_y h(y)| \le C_5 \operatorname{dist}(y, \Pi_{P_f}(\Sigma_T^*))^{\beta - 1}$ on $\overline{\Omega}_f \setminus \Pi_{P_f}(\Sigma_T^*)$.
   - Multiplying $H_p \in C^{0,\beta}(\overline{\Omega}_f)$ by $\{\nu_{12}^*, e_1, e_2\} \subset C^{0,\beta}(\overline{\Omega}_f)$ and pulling back via the bi-Lipschitz chart $x_f^* : \overline{\Omega}_f \to \overline{f^*}$ yields $\bar{\xi}_p \in C^{0,\beta}(\Sigma^*; \mathbb{R}^3)$ globally on $\Sigma^*$ and, on every open face $f^*$, $\bar{\xi}_p|_{f^*} \in C^\infty(f^*; \mathbb{R}^3)$ with
     $$
     \big|\nabla_{f^*}\bar{\xi}_p(x)\big| \le C_\xi\, d_T(x)^{\beta - 1} \qquad \forall\, x \in f^*, \quad \forall\, p \in \{0, \dots, 7\}.
     $$
     *(In particular, for every $\alpha_f \in (0, \beta]$ — e.g. $\alpha_f = 0.6423 < \alpha_{\max}^{\mathrm{cert}} \le \beta$ — we have $|\nabla_{f^*}\bar{\xi}_p(x)| \le C_\xi' d_T(x)^{\alpha_f - 1}$, with singularities **strictly isolated at the 46 $K_4$ corners $\Sigma_T^*$** and bounded derivatives up to every open $Y$-edge $e^* \subset \Sigma_Y^*$.)*

#### Step 4: Joint Chamber-Wise Radial Extension Into All 8 Chambers (`Gate S23-G`)

Fix any chamber $b \in \{0, \dots, 7\}$ and lift $C_b^*$ to its bounded simply-connected representative $\widetilde{C}_b^* \subset \mathbb{R}^3$ centered at $z_b^* \in \mathbb{R}^3$ (`b \in \{0, 1\}` in pyritohedral orbit $Z_{12}$, $z_0^* = (0,0,0)$, $z_1^* = (1,1,1)$; `b \in \{2..7\}` in tetrakaidecahedral orbit $Z_{14}$, $z_2^* = (\frac{1}{2}, 0, 1)$, etc.). By `Gate S23-G` (`Check G1`),
$$
\inf_{y \in \partial\widetilde{C}_b^*} (y - z_b^*) \cdot \nu_{\partial\widetilde{C}_b^*}(y) \ge \sigma_{\mathrm{star}}^{\mathrm{cert}} \ge 0.39121346 > 0, \qquad 0.49999989 \le R_{\min}^{\mathrm{cert}} \le |y - z_b^*|_2 \le R_{\max}^{\mathrm{cert}} \le 0.72504415 < 1.0.
$$
By Section 1.1(2), since $R_{\max}^{\mathrm{cert}} < 1.0$, $\pi|_{\overline{\widetilde{C}_b^*}} : \overline{\widetilde{C}_b^*} \to \overline{C_b^*} \subset \mathbb{T}^3$ is injective and restricts to an isometric diffeomorphism from $\operatorname{int}(\widetilde{C}_b^*)$ onto $\operatorname{int}(C_b^*)$.

Consider the radial direction map $\Pi_{\mathbb{S}^2} : \partial\widetilde{C}_b^* \to \mathbb{S}^2$, $\Pi_{\mathbb{S}^2}(y) := \frac{y - z_b^*}{|y - z_b^*|_2}$. Near any point $y_0 \in \partial\widetilde{C}_b^*$ (whether on a smooth face, a $120^\circ$ $Y$-edge, or a $K_4$ corner), every incident face normal $\nu_i$ satisfies $(y_0 - z_b^*)\cdot\nu_i \ge \sigma_{\mathrm{star}}^{\mathrm{cert}} > 0$, so $\partial\widetilde{C}_b^*$ is locally a single-valued Lipschitz radial graph $r = R_b(\hat{u})$ over $\hat{u} \in \mathbb{S}^2$ near $\hat{u}_0 = \Pi_{\mathbb{S}^2}(y_0)$. Hence $\Pi_{\mathbb{S}^2} : \partial\widetilde{C}_b^* \to \mathbb{S}^2$ is a local homeomorphism from the compact topological 2-sphere $\partial\widetilde{C}_b^*$ to the simply-connected 2-sphere $\mathbb{S}^2$ with positive Jacobian $J_{\Pi_{\mathbb{S}^2}}(y) = \frac{(y - z_b^*)\cdot\nu_{\partial\widetilde{C}_b^*}(y)}{|y - z_b^*|_2^3} \ge \frac{\sigma_{\mathrm{star}}^{\mathrm{cert}}}{(R_{\max}^{\mathrm{cert}})^3} > 0$ on every face, hence a covering map of degree $1$ — i.e., a **global bi-Lipschitz homeomorphism** with inverse $y_b(\hat{u}) = z_b^* + R_b(\hat{u})\hat{u}$ ($R_b \in C^{0,1}(\mathbb{S}^2)$, $R_{\min}^{\mathrm{cert}} \le R_b(\hat{u}) \le R_{\max}^{\mathrm{cert}}$). Differentiating $(y_b(\hat{u}) - z_b^*)\cdot\nu = R_b(\hat{u})(\hat{u}\cdot\nu)$ along any spherical face sector $\Pi_{\mathbb{S}^2}(\tilde{f}^*)$ ($0 = \partial_\tau y_b \cdot \nu = (\partial_\tau R_b)(\hat{u}\cdot\nu) + R_b(\tau\cdot\nu)$ for $\tau \in T_{\hat{u}}\mathbb{S}^2$) gives
$$
\nabla_{\mathbb{S}^2} R_b(\hat{u}) = -\frac{R_b(\hat{u})}{\hat{u}\cdot\nu_{\partial\widetilde{C}_b^*}(y_b(\hat{u}))}\,\Pi_{T_{\hat{u}}\mathbb{S}^2}\!\big(\nu_{\partial\widetilde{C}_b^*}(y_b(\hat{u}))\big), \qquad \big|\nabla_{\mathbb{S}^2} R_b(\hat{u})\big|_2 \le \frac{(R_{\max}^{\mathrm{cert}})^2}{\sigma_{\mathrm{star}}^{\mathrm{cert}}} \le 1.35.
$$

For **all eight** indices $p \in \{0, \dots, 7\}$ simultaneously, define $\widetilde{\xi}_{b,p} : \overline{\widetilde{C}_b^*} \to \mathbb{R}^3$ by degree-$1$ radial homogeneity from $z_b^*$:
$$
\widetilde{\xi}_{b,p}\big(z_b^* + s(y - z_b^*)\big) := s\,\bar{\xi}_p\big(\pi(y)\big) \quad \big(s \in [0, 1],\; y \in \partial\widetilde{C}_b^*\big), \qquad \text{i.e.} \quad \widetilde{\xi}_{b,p}(z_b^* + r\hat{u}) = \frac{r}{R_b(\hat{u})}\,\bar{\xi}_p\big(\pi(y_b(\hat{u}))\big),
$$
with $\widetilde{\xi}_{b,p}(z_b^*) := 0$. We verify all required properties of $\{\widetilde{\xi}_{b,p}\}$:
1. **All 28 pairwise bounds inside $\overline{\widetilde{C}_b^*}$:** Because all eight fields use the **same** radial factor $s \in [0, 1]$ inside chamber $b$, for every $0 \le p < q \le 7$ and $x = z_b^* + s(y - z_b^*) \in \overline{\widetilde{C}_b^*}$,
   $$
   \big|\widetilde{\xi}_{b,p}(x) - \widetilde{\xi}_{b,q}(x)\big|_2 = s\,\big|\bar{\xi}_p(\pi(y)) - \bar{\xi}_q(\pi(y))\big|_2 \le s \cdot 1 \le 1.
   $$
2. **$C^{0,\beta}(\overline{\widetilde{C}_b^*})$ continuity and exact $r \cdot r^{-1} = 1$ cancellation at $z_b^*$:** Let $g(\hat{u}) := R_b(\hat{u})^{-1}\bar{\xi}_p(\pi(y_b(\hat{u})))$. Since $R_b \in C^{0,1}(\mathbb{S}^2)$ ($R_b \ge R_{\min}^{\mathrm{cert}} > 0$), $y_b \in C^{0,1}(\mathbb{S}^2; \partial\widetilde{C}_b^*)$, and $\bar{\xi}_p \in C^{0,\beta}(\Sigma^*)$, we have $g \in C^{0,\beta}(\mathbb{S}^2)$ with $\|g\|_{C^0} \le (R_{\min}^{\mathrm{cert}})^{-1}$. For any $x_1 = z_b^* + r_1\hat{u}_1$ and $x_2 = z_b^* + r_2\hat{u}_2 \in \overline{\widetilde{C}_b^*}$ ($0 \le r_1 \le r_2 \le R_{\max}^{\mathrm{cert}}$): if $r_1 = 0$, $|\widetilde{\xi}_{b,p}(x_2)| \le (R_{\min}^{\mathrm{cert}})^{-1} r_2 \le C |x_2 - x_1|^\beta$; if $r_1 > 0$, using $|\hat{u}_1 - \hat{u}_2|_2 \le \frac{2}{r_2}|x_1 - x_2|_2$ gives
   $$
   \big|\widetilde{\xi}_{b,p}(x_1) - \widetilde{\xi}_{b,p}(x_2)\big|_2 \le |r_1 - r_2|\,\|g\|_{C^0} + r_2\,[g]_{C^{0,\beta}(\mathbb{S}^2)}\,|\hat{u}_1 - \hat{u}_2|_2^\beta \le \|g\|_{C^0}|x_1 - x_2|_2 + 2^\beta (R_{\max}^{\mathrm{cert}})^{1-\beta}[g]_{C^{0,\beta}} |x_1 - x_2|_2^\beta,
   $$
   proving $\widetilde{\xi}_{b,p} \in C^{0,\beta}(\overline{\widetilde{C}_b^*}; \mathbb{R}^3)$.
3. **Codimension-2 ray integrability in $W^{1,5}(\widetilde{C}_b^*)$ (`5(1 - \beta) < 1.78 < 2`):**
   Let $\hat{\mathcal{V}}_b := \Pi_{\mathbb{S}^2}(\partial\widetilde{C}_b^* \cap \pi^{-1}(\Sigma_T^*)) \subset \mathbb{S}^2$ be the finite set of corner directions (`20` points for $Z_{12}$, `24` points for $Z_{14}$), $\mathcal{R}_{b,T} := \{z_b^* + s(\tilde{v}^* - z_b^*) : s \in [0, 1],\, \tilde{v}^* \in \partial\widetilde{C}_b^* \cap \pi^{-1}(\Sigma_T^*)\}$ the finite union of 1D corner segments, and $\mathcal{R}_{b,Y}$ the finite union of 2D radial fans over the $Y$-edges of $\partial\widetilde{C}_b^*$. On each open 3D face-cone sector $V_{b,f} := \{z_b^* + r\hat{u} : \hat{u} \in \Pi_{\mathbb{S}^2}(\tilde{f}^*),\, 0 < r < R_b(\hat{u})\}$, $\widetilde{\xi}_{b,p}$ is $C^\infty$, and in spherical coordinates $\nabla_x = \hat{u}\,\partial_r + \frac{1}{r}\nabla_{\mathbb{S}^2}$:
   $$
   \partial_r \widetilde{\xi}_{b,p}(z_b^* + r\hat{u}) = \frac{\bar{\xi}_p(\pi(y_b(\hat{u})))}{R_b(\hat{u})}, \qquad
   \frac{1}{r}\nabla_{\mathbb{S}^2}\widetilde{\xi}_{b,p}(z_b^* + r\hat{u}) = -\frac{\nabla_{\mathbb{S}^2} R_b(\hat{u})}{R_b(\hat{u})^2}\,\bar{\xi}_p(\pi(y_b(\hat{u}))) + \frac{1}{R_b(\hat{u})}\,D_{f^*}\bar{\xi}_p(\pi(y_b(\hat{u})))\circ D_{\hat{u}} y_b(\hat{u}),
   $$
   where the $1/r$ factor cancels $r$ identically at $z_b^*$. Because $y_b : \mathbb{S}^2 \to \partial\widetilde{C}_b^*$ is bi-Lipschitz ($|D_{\hat{u}} y_b| \le C_1$ and $d_T(\pi(y_b(\hat{u}))) \ge c_1\operatorname{dist}_{\mathbb{S}^2}(\hat{u}, \hat{\mathcal{V}}_b)$), Step 3 yields
   $$
   \big|D_x \widetilde{\xi}_{b,p}(z_b^* + r\hat{u})\big| \le C_2\Big(1 + \operatorname{dist}_{\mathbb{S}^2}\big(\hat{u}, \hat{\mathcal{V}}_b\big)^{\beta - 1}\Big) \qquad \forall\, x = z_b^* + r\hat{u} \in \widetilde{C}_b^* \setminus (\mathcal{R}_{b,T} \cup \mathcal{R}_{b,Y}).
   $$
   Crucially, because the $Y$-edge traces have **zero** singularities away from $\Sigma_T^*$, the singular set $\mathcal{R}_{b,T}$ has **codimension $2$ in $\mathbb{R}^3$** (isolated points $\hat{\mathcal{V}}_b$ on the 2-sphere $\mathbb{S}^2$), and
   $$
   5(1 - \beta) = 5\big(2 - \nu_2\big) \approx 5 \times 0.35573223 = 1.778661 < 2 \qquad \big(\text{and for } \alpha_f = 0.6423,\; 5(1 - \alpha_f) = 1.7885 < 1.789 < 2\big).
   $$
   Integrating over $\widetilde{C}_b^*$ in 3D spherical coordinates $dx = r^2\,dr\,d\mathcal{H}^2(\hat{u})$ gives
   $$
   \int_{\widetilde{C}_b^*} \big|D_x \widetilde{\xi}_{b,p}(x)\big|^5\,dx
   \le \frac{(R_{\max}^{\mathrm{cert}})^3}{3}\, C_3 \int_{\mathbb{S}^2} \Big(1 + \operatorname{dist}_{\mathbb{S}^2}\big(\hat{u}, \hat{\mathcal{V}}_b\big)^{-5(1-\beta)}\Big)\,d\mathcal{H}^2(\hat{u}) < \infty,
   $$
   since in geodesic polar coordinates $\vartheta = \operatorname{dist}_{\mathbb{S}^2}(\hat{u}, \hat{v}^*)$ around each isolated point $\hat{v}^* \in \hat{\mathcal{V}}_b \subset \mathbb{S}^2$, $\int_0^{\vartheta_0} \vartheta^{-5(1-\beta)}\sin\vartheta\,d\vartheta \le \int_0^{\vartheta_0} \vartheta^{1 - 5(1-\beta)}\,d\vartheta < \infty$ ($1 - 5(1 - \beta) \approx -0.7787 > -1$).
4. **Global gluing on $\mathbb{T}^3$ with zero distributional jump:**
   Define $\xi_p : \mathbb{T}^3 \to \mathbb{R}^3$ on each open chamber $\operatorname{int}(C_b^*)$ by $\xi_p(\pi(x)) := \widetilde{\xi}_{b,p}(x)$ ($x \in \operatorname{int}(\widetilde{C}_b^*)$) and on $\Sigma^*$ by $\xi_p := \bar{\xi}_p$. Because every chamber sets $s = 1$ on its boundary $\partial\widetilde{C}_b^*$, the boundary trace of $\xi_p|_{C_b^*}$ on every face $f^* \subset \partial C_b^*$ equals $\bar{\xi}_p|_{f^*}$, matching the adjacent chamber identically across $\Sigma^*$. Hence $\xi_p \in C^{0,\beta}(\mathbb{T}^3; \mathbb{R}^3)$ globally. To verify that the pointwise gradient $D\xi_p \in L^5(\mathbb{T}^3; \mathbb{R}^{3\times 3})$ is the global distributional derivative on $\mathbb{T}^3$ (zero jump measure), fix $\varphi \in C^1(\mathbb{T}^3)$ and excise a $\delta$-tube $T_\delta := \bigcup_{b=0}^7 \pi(I_\delta(\mathcal{R}_{b,T}))$ around the finite union of 1D line segments $\bigcup_b \pi(\mathcal{R}_{b,T})$ ($\mathcal{L}^3(T_\delta) = O(\delta^2)$, $\mathcal{H}^2(\partial T_\delta) = O(\delta)$). On $\mathbb{T}^3 \setminus T_\delta$, $\xi_p$ is piecewise-$C^1$ across the finite union of smooth 2D surfaces $(\Sigma_{\mathrm{reg}}^* \cup \bigcup_b \pi(\mathcal{R}_{b,Y})) \setminus T_\delta$ and continuous everywhere, so the two opposite surface boundary integrals across every internal fan $\pi(\mathcal{R}_{b,Y})$ and across every foam face $f^*$ cancel identically; passing $\delta \to 0^+$ (using $\|\xi_p\|_{L^\infty} \le 1$, $\mathcal{H}^2(\partial T_\delta) = O(\delta) \to 0$, and $D\xi_p \in L^5 \subset L^1$) yields $\int_{\mathbb{T}^3} \xi_p\,\partial_k\varphi\,dx = -\int_{\mathbb{T}^3}(\partial_k\xi_p)\,\varphi\,dx$ for all $k \in \{1, 2, 3\}$. Thus $\xi_p \in C^{0,\beta}(\mathbb{T}^3; \mathbb{R}^3) \cap W^{1,5}(\mathbb{T}^3; \mathbb{R}^3)$ for every $p \in \{0, \dots, 7\}$.

#### Step 5: $W^{1,5}$ Finite-Perimeter Gauss–Green Paired Calibration Inequality

Let $\mathcal{E} = (E_0, \dots, E_7)$ be any finite-perimeter 8-chamber partition of $\mathbb{T}^3$, pick $a \in \mathbb{T}^3$ attaining $D(\mathcal{E}) = \mathrm{d}(\mathcal{E}, \mathcal{E}^* + a)$, and set $\mathcal{E}' = (E_0', \dots, E_7') := \mathcal{E} - a$, so $P(\mathcal{E}'; \mathbb{T}^3) = P(\mathcal{E}; \mathbb{T}^3)$ and $\mathrm{d}(\mathcal{E}', \mathcal{E}^*) = D(\mathcal{E})$.

Let $\{\rho_\varepsilon\}_{\varepsilon > 0} \subset C_c^\infty(B_\varepsilon(0))$ be a standard symmetric mollifier on $\mathbb{T}^3$ and set $\xi_b^\varepsilon := \rho_\varepsilon * \xi_b \in C^\infty(\mathbb{T}^3; \mathbb{R}^3)$. Since $\xi_b \in C^0(\mathbb{T}^3) \cap W^{1,5}(\mathbb{T}^3)$, as $\varepsilon \to 0^+$ we have $\xi_b^\varepsilon \to \xi_b$ uniformly on $\mathbb{T}^3$ (with $\|\xi_b^\varepsilon\|_{C^0} \le \|\xi_b\|_{C^0} \le 1$) and $\operatorname{div}\xi_b^\varepsilon = \rho_\varepsilon * (\operatorname{div}\xi_b) \to \operatorname{div}\xi_b$ strongly in $L^5(\mathbb{T}^3)$. Note that De Giorgi's Gauss–Green theorem on $\mathbb{R}^3$ (`Maggi 2012`, Theorem 15.9) transfers immediately to any $X \in C^1(\mathbb{T}^3; \mathbb{R}^3)$ and finite-perimeter set $E \subset \mathbb{T}^3$ by choosing a smooth cutoff $\chi \in C_c^\infty(\mathbb{R}^3; [0, 1])$ satisfying $\sum_{\ell \in (2\mathbb{Z})^3} \chi(y - \ell) \equiv 1$ on $\mathbb{R}^3$, applying Theorem 15.9 to $\chi\,\widetilde{X} \in C_c^1(\mathbb{R}^3; \mathbb{R}^3)$ on the periodic lift $\widetilde{E} = \pi^{-1}(E)$, and folding over $[0, 2)^3$ (where $\widetilde{X}\cdot\sum_{\ell\in(2\mathbb{Z})^3}\nabla\chi(y - \ell) \equiv 0$ cancels identically). Applying this $\mathbb{T}^3$ Gauss–Green identity to $\xi_b^\varepsilon \in C^\infty(\mathbb{T}^3; \mathbb{R}^3)$ on $E_b'$ and on $C_b^*$, and passing to the limit $\varepsilon \to 0^+$ by dominated convergence with respect to the finite Radon measures $\mathcal{H}^2\llcorner\partial^* E_b'$ and $\mathcal{H}^2\llcorner\partial^* C_b^*$, we obtain for every $b \in \{0, \dots, 7\}$:
$$
\int_{E_b'} \operatorname{div}\xi_b\,dx = \int_{\partial^* E_b'} \xi_b \cdot \nu_{E_b'}\,d\mathcal{H}^2, \qquad\qquad \int_{C_b^*} \operatorname{div}\xi_b\,dx = \int_{\partial^* C_b^*} \xi_b \cdot \nu_{C_b^*}\,d\mathcal{H}^2.
$$
Summing over $b = 0, \dots, 7$ and pairing opposite reduced interfaces via `Maggi (2012)` Theorem 16.3 / Proposition 29.4 ($\nu_{E_b'} = -\nu_{E_c'} =: \nu_{bc}'$ on $\Sigma_{bc}' = \partial^* E_b' \cap \partial^* E_c'$):
- On $\mathcal{E}'$, Property (1) ($|\xi_b - \xi_c|_2 \le 1$ everywhere on $\mathbb{T}^3$) gives
  $$
  \sum_{b=0}^7 \int_{\partial^* E_b'} \xi_b \cdot \nu_{E_b'}\,d\mathcal{H}^2
  = \sum_{0 \le b < c \le 7} \int_{\Sigma_{bc}'} \big(\xi_b(x) - \xi_c(x)\big) \cdot \nu_{bc}'(x)\,d\mathcal{H}^2(x)
  \le \sum_{0 \le b < c \le 7} \mathcal{H}^2(\Sigma_{bc}') = P(\mathcal{E}'; \mathbb{T}^3) = P(\mathcal{E}; \mathbb{T}^3).
  $$
- On $\mathcal{E}^*$, Property (2) ($\xi_b - \xi_c = \nu_{bc}^*$ on $\Sigma_{bc}^*$) gives exact saturation:
  $$
  \sum_{b=0}^7 \int_{\partial^* C_b^*} \xi_b \cdot \nu_{C_b^*}\,d\mathcal{H}^2
  = \sum_{0 \le b < c \le 7} \int_{\Sigma_{bc}^*} \nu_{bc}^*(x) \cdot \nu_{bc}^*(x)\,d\mathcal{H}^2(x)
  = \sum_{0 \le b < c \le 7} \mathcal{H}^2(\Sigma_{bc}^*) = P(\mathcal{E}^*; \mathbb{T}^3).
  $$
Subtracting the two relations and applying Hölder's inequality with dual exponents $(5, 5/4)$ ($\frac{1}{5} + \frac{4}{5} = 1$) followed by discrete Hölder $\sum_{b=0}^7 a_b^{4/5} \le 8^{1/5}\big(\sum_{b=0}^7 a_b\big)^{4/5}$ and $\sum_{b=0}^7 \mathcal{L}^3(E_b' \triangle C_b^*) = 2\,\mathrm{d}(\mathcal{E}', \mathcal{E}^*) = 2 D(\mathcal{E})$ yields
$$
\begin{aligned}
P(\mathcal{E}; \mathbb{T}^3) - P(\mathcal{E}^*; \mathbb{T}^3)
&\ge \sum_{b=0}^7 \int_{\mathbb{T}^3} \big(\mathbf{1}_{E_b'}(x) - \mathbf{1}_{C_b^*}(x)\big)\operatorname{div}\xi_b(x)\,dx \\
&\ge -\sum_{b=0}^7 \|\operatorname{div}\xi_b\|_{L^5(\mathbb{T}^3)}\,\mathcal{L}^3(E_b' \triangle C_b^*)^{4/5} \\
&\ge -\left(\max_{0\le b\le 7}\|\operatorname{div}\xi_b\|_{L^5(\mathbb{T}^3)}\right) 8^{1/5} \big(2\,D(\mathcal{E})\big)^{4/5}
= -C_5\, D(\mathcal{E})^{4/5},
\end{aligned}
$$
with $C_5 = 2^{7/5}\max_{0\le b\le 7}\|\operatorname{div}\xi_b\|_{L^5(\mathbb{T}^3)} < \infty$. $\blacksquare$

---

## 3. `Lemma L2`: Dual-Family Almgren Volume Fixing on $\mathbb{T}^3$ & Uniform $(\Lambda_m, r_m)$-Minimality

We say that a finite-perimeter 8-partition $\mathcal{E} = (E_0, \dots, E_7)$ of $\mathbb{T}^3$ is **$(\Lambda, r_*)$-minimizing on $\mathbb{T}^3$** ($\Lambda \ge 0$, $0 < r_* < 1/2$) if for every $x \in \mathbb{T}^3$, every $r \in (0, r_*)$, and every finite-perimeter 8-partition $\mathcal{F} = (F_0, \dots, F_7)$ of $\mathbb{T}^3$ (not required to satisfy $\mathcal{L}^3(F_b) = 1$) such that $F_b \triangle E_b \Subset B_r(x)$ for all $b \in \{0, \dots, 7\}$,
$$
P\big(\mathcal{E}; B_r(x)\big) \le P\big(\mathcal{F}; B_r(x)\big) + \Lambda\,\mathrm{d}(\mathcal{E}, \mathcal{F}).
$$

> **Lemma L2 (Localized Dual-Family Almgren Volume Fixing & Uniform $(\Lambda_m, r_m)$-Minimality).**
> 1. **Dual-Family Volume Restoration on $\mathbb{T}^3$:** *There exist positive constants $\varepsilon_{\mathrm{vf}} \in (0, 1)$, $\delta_{\mathrm{vol}} > 0$, $r_{\mathrm{vf}} = 2\rho_{\mathrm{vol}} = 0.10$, and $C_{\mathrm{vf},P}, C_{\mathrm{vf},D} > 0$ depending only on $\Sigma^*$ with the following property. Let $a_0 \in \mathbb{T}^3$, let $\mathcal{F} = (F_0, \dots, F_7)$ be any finite-perimeter 8-partition of $\mathbb{T}^3$ satisfying $\mathrm{d}(\mathcal{F}, \mathcal{E}^* + a_0) \le \varepsilon_{\mathrm{vf}}$ and $|\Delta V(\mathcal{F})|_2 \le \delta_{\mathrm{vol}}$ where $\Delta V(\mathcal{F}) := (1 - \mathcal{L}^3(F_b))_{b=1}^7 \in \mathbb{R}^7$, and let $B_r(x) \subset \mathbb{T}^3$ be any ball of radius $r \le r_{\mathrm{vf}}$. Then at least one of the two translated 7-ball families $U^{(a)}(a_0) := \bigcup_{\ell=1}^7 B_{\rho_{\mathrm{vol}}}(x_\ell^{(a)} + a_0)$ ($a \in \{1, 2\}$, certified in `Gate S23-G`) satisfies $\overline{B_r(x)} \cap \overline{U^{(a)}(a_0)} = \emptyset$, and there exists a $C^\infty$ orientation-preserving diffeomorphism $\Phi : \mathbb{T}^3 \to \mathbb{T}^3$ supported strictly inside $U^{(a)}(a_0)$ ($\Phi \equiv \mathrm{Id}$ on $\mathbb{T}^3 \setminus U^{(a)}(a_0)$, hence $\Phi \equiv \mathrm{Id}$ on $B_r(x)$) such that $\widetilde{\mathcal{F}} := \Phi(\mathcal{F}) \in \mathcal{A}_{\mathrm{eq}}(\mathbb{T}^3)$ and*
>    $$
>    P\big(\widetilde{\mathcal{F}}; \mathbb{T}^3\big) - P\big(\mathcal{F}; \mathbb{T}^3\big) \le C_{\mathrm{vf},P}\, P\big(\mathcal{F}; \mathbb{T}^3\big)\,|\Delta V(\mathcal{F})|_2, \qquad
>    \big|D(\widetilde{\mathcal{F}}) - D(\mathcal{F})\big| \le \mathrm{d}(\widetilde{\mathcal{F}}, \mathcal{F}) \le C_{\mathrm{vf},D}\, P\big(\mathcal{F}; \mathbb{T}^3\big)\,|\Delta V(\mathcal{F})|_2.
>    $$
> 2. **Penalized Variational Minimizers & Uniform Rescaled $(\widehat{\Lambda}, 1)$-Minimality:** *Fix $\varepsilon_1 := \frac{1}{2}\varepsilon_{\mathrm{vf}} > 0$ and define $\mathcal{K}_{\varepsilon_1} := \{\mathcal{E} \in \mathcal{A}_{\mathrm{eq}}(\mathbb{T}^3) : D(\mathcal{E}) \le \varepsilon_1\}$. For every $m \ge 1$, the functional*
>    $$
>    \mathcal{F}_m(\mathcal{E}) := P(\mathcal{E}; \mathbb{T}^3) + m\,D(\mathcal{E})
>    $$
>    *attains its minimum on $\mathcal{K}_{\varepsilon_1}$ at some $\mathcal{E}^{(m)} \in \mathcal{K}_{\varepsilon_1}$ satisfying $P(\mathcal{E}^{(m)}; \mathbb{T}^3) \le P(\mathcal{E}^*; \mathbb{T}^3)$ and $D(\mathcal{E}^{(m)}) \le C_5^5 m^{-5}$. Moreover, there exist $m_1 \ge 1$, $c_0 > 0$, $\Lambda_0 > 0$, and $C_{\mathrm{vf}} > 0$ depending only on $\Sigma^*$ such that for all $m \ge m_1$, $D(\mathcal{E}^{(m)}) < \frac{1}{4}\varepsilon_1$ and $\mathcal{E}^{(m)}$ is $(\Lambda_m, r_m)$-minimizing on $\mathbb{T}^3$ with*
>    $$
>    \Lambda_m := \Lambda_0 + m(1 + C_{\mathrm{vf}}), \qquad r_m := \frac{c_0}{m} < \min\!\left(r_{\mathrm{vf}},\, \frac{1}{6}\right).
>    $$
>    *In particular, for every $m \ge m_1$ and every $x \in \mathbb{T}^3$ (lifted locally to $\mathbb{R}^3$), the blown-up partition $\widehat{\mathcal{E}}^{(m)}_x := r_m^{-1}(\mathcal{E}^{(m)} - x)$ is $(\widehat{\Lambda}, 1)$-minimizing on balls of radius $< 1$ with uniform $m$-independent constant $\widehat{\Lambda} := c_0(\Lambda_0 + 1 + C_{\mathrm{vf}}) = O(1)$.*

### Proof of Lemma L2

**(1) Dual-family Almgren volume restoration on $\mathbb{T}^3$ (cf. `Maggi 2012`, Lemmas 17.9, 17.21, 29.13 & Proposition 29.14).**
By `Gate S23-G` (`Check G2`), for each $a \in \{1, 2\}$ we have $7$ pairwise disjoint balls $\{B_{\rho_{\mathrm{vol}}}(x_\ell^{(a)})\}_{\ell=1}^7$ ($\rho_{\mathrm{vol}} = \frac{1}{20} = 0.05$) centered on $7$ smooth interior face points $x_\ell^{(a)} \in f_{\ell,a}^* \subset \Sigma_{\mathrm{reg}}^*$ such that:
- Every ball has certified torus clearance $\delta_{\mathrm{sing}}^{\mathrm{cert}} \ge 0.21123008 > 0.20$ from $\Sigma_Y^* \cup \Sigma_T^*$ and $\delta_{\mathrm{noninc}}^{\mathrm{cert}} \ge 0.20133933 > 0.20$ from all $53$ non-incident closed faces $\overline{g^*}$ ($g \neq f_{\ell,a}$) as well as all $26$ non-zero periodic self-images of $f_{\ell,a}^*$, with intra-family ball gap $\delta_{\mathrm{intra}}^{\mathrm{cert}} \ge 0.51237208 > 0$. Thus $\overline{B_{\rho_{\mathrm{vol}}}(x_\ell^{(a)})}$ intersects exclusively $f_{\ell,a}^*$ and the two chambers $C_{c_{\mathrm{out}}(f_{\ell,a})}^*, C_{c_{\mathrm{in}}(f_{\ell,a})}^*$;
- Each 7-face set $\{f_{1,a}, \dots, f_{7,a}\}$ (`T1 = [5, 10, 23, 34, 38, 45, 49]`, `T2 = [4, 7, 9, 13, 27, 37, 41]`) forms a spanning tree of all $8$ chambers $\{0, \dots, 7\}$ whose reduced $7 \times 7$ incidence matrix $B_{\mathrm{red}}^{(a)}$ (rows $b = 1, \dots, 7$, entries $(B_{\mathrm{red}}^{(a)})_{b,\ell} := \mathbf{1}_{\{b = c_{\mathrm{in}}(f_{\ell,a})\}} - \mathbf{1}_{\{b = c_{\mathrm{out}}(f_{\ell,a})\}}$) is certified via **exact integer Bareiss / `fractions.Fraction` elimination** in `Check G2` to have exact rank $7$, $|\det B_{\mathrm{red}}^{(a)}| = 1$, and exact integer inverse $(B_{\mathrm{red}}^{(a)})^{-1} \in \mathbb{Z}^{7\times 7}$, furnishing the rigorously certified singular-value lower bound $\sigma_{\min}(B_{\mathrm{red}}^{(a)}) = \|(B_{\mathrm{red}}^{(a)})^{-1}\|_{\mathrm{op}}^{-1} \ge \|(B_{\mathrm{red}}^{(a)})^{-1}\|_F^{-1} =: \sigma_*^{(a)} > 0$ (float64 SVD diagnostic `[N]`: $\sigma_{\min} \approx 0.3367, 0.2411$);
- Across all $49$ cross-family pairs $(\ell, m) \in \{1,\dots,7\}^2$ and all $27$ periodic shifts, $\operatorname{dist}_{\mathbb{T}^3}\big(B_{\rho_{\mathrm{vol}}}(x_\ell^{(1)}), B_{\rho_{\mathrm{vol}}}(x_m^{(2)})\big) \ge \delta_{\mathrm{cross}}^{\mathrm{cert}} \ge 0.60710647 > 4\rho_{\mathrm{vol}} = \frac{1}{5} = 0.20$.

Because torus translation by $+a_0 \in \mathbb{T}^3$ is a global metric isometry of $\mathbb{T}^3$, the translated families $U^{(1)}(a_0)$ and $U^{(2)}(a_0)$ inherit the **exact same** separation $> 4\rho_{\mathrm{vol}}$. Hence for any ball $B_r(x) \subset \mathbb{T}^3$ of radius $r \le r_{\mathrm{vf}} = 2\rho_{\mathrm{vol}}$, $\overline{B_r(x)}$ cannot intersect both $\overline{U^{(1)}(a_0)}$ and $\overline{U^{(2)}(a_0)}$ (otherwise there would exist $y_1 \in \overline{U^{(1)}(a_0)} \cap \overline{B_r(x)}$ and $y_2 \in \overline{U^{(2)}(a_0)} \cap \overline{B_r(x)}$, giving $\operatorname{dist}_{\mathbb{T}^3}(U^{(1)}(a_0), U^{(2)}(a_0)) \le d_{\mathbb{T}^3}(y_1, y_2) \le 2r \le 4\rho_{\mathrm{vol}}$, a contradiction). Select $a \in \{1, 2\}$ with $\overline{B_r(x)} \cap \overline{U^{(a)}(a_0)} = \emptyset$.

For each $\ell \in \{1, \dots, 7\}$, fix a smooth non-negative bump $\zeta_\ell^{(a)} \in C_c^\infty(B_{\rho_{\mathrm{vol}}}(x_\ell^{(a)}))$ normalized so that $\int_{f_{\ell,a}^*} \zeta_\ell^{(a)}(\nu_{f_{\ell,a}}^* \cdot \mathbf{n}_{f_{\ell,a}})\,d\mathcal{H}^2 = 1$ (valid since $\nu_{f_{\ell,a}}^*\cdot\mathbf{n}_{f_{\ell,a}} \ge 0.9855 > 0$), and set $X_\ell^{(a)} := \zeta_\ell^{(a)}\mathbf{n}_{f_{\ell,a}} \in C_c^\infty(B_{\rho_{\mathrm{vol}}}(x_\ell^{(a)}); \mathbb{R}^3)$. By Gauss–Green on $C_b^*$ ($b = 1, \dots, 7$), $\int_{C_b^*} \operatorname{div} X_\ell^{(a)}\,dx = \int_{f_{\ell,a}^*} X_\ell^{(a)}\cdot\nu_{C_b^*}\,d\mathcal{H}^2 = -(B_{\mathrm{red}}^{(a)})_{b,\ell}$, so the reference Jacobian $J_*^{(a)} := -B_{\mathrm{red}}^{(a)} \in \mathbb{Z}^{7\times 7}$ is invertible with exact integer inverse and certified operator-norm bound $\|(J_*^{(a)})^{-1}\|_{\mathrm{op}} = \sigma_{\min}(B_{\mathrm{red}}^{(a)})^{-1} \le (\sigma_*^{(a)})^{-1} = \|(B_{\mathrm{red}}^{(a)})^{-1}\|_F < \infty$.

Fix $\tau_0 > 0$ such that $\tau_0 \max_{a,\ell}\|DX_\ell^{(a)}\|_{C^0} \le \frac{1}{4}$. Because the $7$ balls $\{B_{\rho_{\mathrm{vol}}}(x_\ell^{(a)} + a_0)\}_{\ell=1}^7$ are pairwise disjoint, for every $t = (t_1, \dots, t_7) \in [-\tau_0, \tau_0]^7$ at most one vector field in
$$
\Phi_{t,a_0}^{(a)}(y) := y + \sum_{\ell=1}^7 t_\ell\, X_\ell^{(a)}(y - a_0) \qquad (y \in \mathbb{T}^3)
$$
is non-zero at any point $y \in \mathbb{T}^3$, so $\Phi_{t,a_0}^{(a)}$ is an orientation-preserving $C^\infty$ diffeomorphism of $\mathbb{T}^3$ equal to $\mathrm{Id}$ outside $U^{(a)}(a_0)$ with $\det D\Phi_{t,a_0}^{(a)} \ge (1 - 1/4)^3 > 0$. For any 8-partition $\mathcal{F}$ with $\mathrm{d}(\mathcal{F}, \mathcal{E}^* + a_0) \le \varepsilon_{\mathrm{vf}}$, define $\mathcal{V}_{\mathcal{F}}^{(a)} : [-\tau_0, \tau_0]^7 \to \mathbb{R}^7$ by
$$
\big(\mathcal{V}_{\mathcal{F}}^{(a)}(t)\big)_b := \mathcal{L}^3\!\big(\Phi_{t,a_0}^{(a)}(F_b)\big) - \mathcal{L}^3(F_b) = \int_{F_b}\Big(\det D\Phi_{t,a_0}^{(a)}(y) - 1\Big)\,dy \qquad (b = 1, \dots, 7).
$$
Then $\mathcal{V}_{\mathcal{F}}^{(a)}(0) = 0$, $(D\mathcal{V}_{\mathcal{F}}^{(a)}(0))_{b,\ell} = \int_{F_b}\operatorname{div} X_\ell^{(a)}(\cdot - a_0)\,dy$ satisfies
$$
\big\|D\mathcal{V}_{\mathcal{F}}^{(a)}(0) - J_*^{(a)}\big\|_{\mathrm{op}} \le 14\max_{a,\ell}\|\operatorname{div} X_\ell^{(a)}\|_{C^0}\,\mathrm{d}(\mathcal{F}, \mathcal{E}^* + a_0) \le \frac{1}{2}\sigma_*^{(a)} \le \frac{1}{2}\sigma_{\min}(B_{\mathrm{red}}^{(a)})
$$
provided $\varepsilon_{\mathrm{vf}} := \min\!\big(\frac{1}{2},\, \frac{\sigma_*^{(1)}}{28\max\|\operatorname{div} X\|},\, \frac{\sigma_*^{(2)}}{28\max\|\operatorname{div} X\|}\big) > 0$, giving $\|(D\mathcal{V}_{\mathcal{F}}^{(a)}(0))^{-1}\|_{\mathrm{op}} \le 2\max_{a\in\{1,2\}}(\sigma_*^{(a)})^{-1} =: C_J < \infty$, while $\|D_t^2 \mathcal{V}_{\mathcal{F}}^{(a)}(t)\|_{\mathrm{op}} \le C_2$ uniformly for all $\mathcal{F}$ and $t \in [-\tau_0, \tau_0]^7$ (since $\det D\Phi_{t,a_0}^{(a)}(y)$ is a cubic polynomial in $t$ with fixed smooth coefficients). Choosing $\tau_1 := \min(\tau_0, (2 C_J C_2)^{-1})$ and $\delta_{\mathrm{vol}} := \frac{\tau_1}{2 C_J} > 0$, Banach's contraction mapping theorem applied to $T(t) := t - D\mathcal{V}_{\mathcal{F}}^{(a)}(0)^{-1}(\mathcal{V}_{\mathcal{F}}^{(a)}(t) - \Delta V(\mathcal{F}))$ on $\{|t|_2 \le \tau_1\}$ yields for every $|\Delta V(\mathcal{F})|_2 \le \delta_{\mathrm{vol}}$ a unique $t_* \in \mathbb{R}^7$ with $|t_*|_2 \le 2 C_J |\Delta V(\mathcal{F})|_2 \le \tau_1$ such that $\mathcal{L}^3(\Phi_{t_*,a_0}^{(a)}(F_b)) = 1$ for $b = 1, \dots, 7$; since $\Phi_{t_*,a_0}^{(a)}$ is a global diffeomorphism of $\mathbb{T}^3$ ($\mathcal{L}^3(\mathbb{T}^3) = 8$), chamber $0$ automatically satisfies $\mathcal{L}^3(\Phi_{t_*,a_0}^{(a)}(F_0)) = 8 - 7 = 1$, so $\widetilde{\mathcal{F}} := \Phi_{t_*,a_0}^{(a)}(\mathcal{F}) \in \mathcal{A}_{\mathrm{eq}}(\mathbb{T}^3)$.

Finally, since $\Phi := \Phi_{t_*,a_0}^{(a)} = \mathrm{Id}$ outside $U^{(a)}(a_0)$ and $\|\Phi - \mathrm{Id}\|_{C^1(\mathbb{T}^3)} \le C_X |t_*|_2 \le 2 C_X C_J |\Delta V(\mathcal{F})|_2$, the area-formula perimeter estimate for $C^1$ diffeomorphisms (`Maggi 2012`, Proposition 17.1) gives
$$
P(\widetilde{\mathcal{F}}; \mathbb{T}^3) - P(\mathcal{F}; \mathbb{T}^3) = P\big(\Phi(\mathcal{F}); U^{(a)}(a_0)\big) - P\big(\mathcal{F}; U^{(a)}(a_0)\big) \le C_{\mathrm{vf},P}\, P(\mathcal{F}; \mathbb{T}^3)\,|\Delta V(\mathcal{F})|_2,
$$
and the deformation $L^1$-variation lemma (`Maggi 2012`, Lemma 17.9) applied along the linear homotopy $s \in [0, 1] \mapsto \Phi_{s t_*, a_0}^{(a)}$ gives $\mathrm{d}(\widetilde{\mathcal{F}}, \mathcal{F}) = \frac{1}{2}\sum_{b=0}^7 \mathcal{L}^3(\Phi(F_b) \triangle F_b) \le C_{\mathrm{vf},D}\, P(\mathcal{F}; \mathbb{T}^3)\,|\Delta V(\mathcal{F})|_2$.

**(2) Existence, strict interiority, and $(\Lambda_m, r_m)$-minimality of $\mathcal{E}^{(m)}$.**
Since $\mathcal{E}^* \in \mathcal{K}_{\varepsilon_1}$ has $\mathcal{F}_m(\mathcal{E}^*) = P(\mathcal{E}^*; \mathbb{T}^3) < \infty$, any minimizing sequence $\{\mathcal{E}_j\}_{j\ge 1} \subset \mathcal{K}_{\varepsilon_1}$ for $\mathcal{F}_m$ satisfies $\sup_j \sum_{b=0}^7 P(E_{j,b}; \mathbb{T}^3) \le 2 P(\mathcal{E}^*; \mathbb{T}^3) < \infty$. By Rellich–Kondrachov compactness $BV(\mathbb{T}^3) \Subset L^1(\mathbb{T}^3)$ (`Maggi 2012`, Theorem 12.26) and lower semicontinuity of perimeter (`Maggi 2012`, Proposition 12.15), a subsequence converges in $L^1(\mathbb{T}^3)$ to a minimizer $\mathcal{E}^{(m)} \in \mathcal{K}_{\varepsilon_1}$ with $\mathcal{F}_m(\mathcal{E}^{(m)}) \le P(\mathcal{E}^*; \mathbb{T}^3)$. By **Lemma L1**,
$$
m\,D(\mathcal{E}^{(m)}) \le P(\mathcal{E}^*; \mathbb{T}^3) - P(\mathcal{E}^{(m)}; \mathbb{T}^3) \le C_5\,D(\mathcal{E}^{(m)})^{4/5} \implies D(\mathcal{E}^{(m)}) \le C_5^5\, m^{-5}.
$$
Let $a_m \in \mathbb{T}^3$ attain $D(\mathcal{E}^{(m)}) = \mathrm{d}(\mathcal{E}^{(m)}, \mathcal{E}^* + a_m)$. Set $C_{\mathrm{vf}} := 2 C_{\mathrm{vf},D} P(\mathcal{E}^*; \mathbb{T}^3)$, $\Lambda_0 := 2 C_{\mathrm{vf},P} P(\mathcal{E}^*; \mathbb{T}^3)$, choose $c_0 \in (0, \min(r_{\mathrm{vf}}, 1/6))$ small enough that $\frac{16\pi}{3} c_0^3 (1 + C_{\mathrm{vf}}) \le \frac{1}{4}\min(\varepsilon_1, \delta_{\mathrm{vol}})$, and fix $m_1 \ge 2$ such that $C_5^5 m_1^{-5} < \frac{1}{4}\varepsilon_1$ and $r_m := c_0 / m < \min(r_{\mathrm{vf}}, 1/6)$ for all $m \ge m_1$.

Let $m \ge m_1$, $x \in \mathbb{T}^3$, $r \in (0, r_m)$, and let $\mathcal{F} = (F_0, \dots, F_7)$ be any finite-perimeter 8-partition of $\mathbb{T}^3$ with $F_b \triangle E_b^{(m)} \Subset B_r(x)$. We may assume $P(\mathcal{F}; B_r(x)) \le P(\mathcal{E}^{(m)}; B_r(x))$ (otherwise the $(\Lambda_m, r_m)$ inequality holds trivially), so $P(\mathcal{F}; \mathbb{T}^3) \le P(\mathcal{E}^{(m)}; \mathbb{T}^3) \le P(\mathcal{E}^*; \mathbb{T}^3)$. Moreover, $\mathrm{d}(\mathcal{F}, \mathcal{E}^{(m)}) \le 4\cdot\frac{4\pi}{3} r^3 < \frac{16\pi}{3} c_0^3 \le \frac{1}{4}\varepsilon_1$, whence $\mathrm{d}(\mathcal{F}, \mathcal{E}^* + a_m) \le D(\mathcal{E}^{(m)}) + \mathrm{d}(\mathcal{F}, \mathcal{E}^{(m)}) < \frac{1}{2}\varepsilon_1 < \varepsilon_{\mathrm{vf}}$, and
$$
\big|\Delta V(\mathcal{F})\big|_2 \le \sum_{b=1}^7 \big|\mathcal{L}^3(E_b^{(m)}) - \mathcal{L}^3(F_b)\big| \le \sum_{b=1}^7 \mathcal{L}^3(E_b^{(m)} \triangle F_b) \le 2\,\mathrm{d}(\mathcal{E}^{(m)}, \mathcal{F}) < \delta_{\mathrm{vol}}.
$$
Applying Part (1) with $a_0 = a_m$ furnishes $\widetilde{\mathcal{F}} = \Phi(\mathcal{F}) \in \mathcal{A}_{\mathrm{eq}}(\mathbb{T}^3)$ agreeing with $\mathcal{F}$ on $B_r(x)$ and with $\mathcal{E}^{(m)}$ outside $B_r(x) \sqcup U^{(a)}(a_m)$, with $D(\widetilde{\mathcal{F}}) \le D(\mathcal{E}^{(m)}) + \mathrm{d}(\mathcal{F}, \mathcal{E}^{(m)}) + \mathrm{d}(\widetilde{\mathcal{F}}, \mathcal{F}) < \frac{1}{4}\varepsilon_1 + (1 + C_{\mathrm{vf}})\frac{16\pi}{3}c_0^3 \le \frac{1}{2}\varepsilon_1 < \varepsilon_1$, so $\widetilde{\mathcal{F}} \in \mathcal{K}_{\varepsilon_1}$. Testing $\mathcal{F}_m(\mathcal{E}^{(m)}) \le \mathcal{F}_m(\widetilde{\mathcal{F}})$ and cancelling the unchanged perimeter outside $B_r(x) \sqcup U^{(a)}(a_m)$ gives
$$
\begin{aligned}
P\big(\mathcal{E}^{(m)}; B_r(x)\big) - P\big(\mathcal{F}; B_r(x)\big)
&\le \Big(P\big(\widetilde{\mathcal{F}}; U^{(a)}(a_m)\big) - P\big(\mathcal{E}^{(m)}; U^{(a)}(a_m)\big)\Big) + m\big(D(\widetilde{\mathcal{F}}) - D(\mathcal{E}^{(m)})\big) \\
&\le C_{\mathrm{vf},P} P(\mathcal{E}^*; \mathbb{T}^3)\,|\Delta V(\mathcal{F})|_2 + m\Big(\mathrm{d}(\mathcal{E}^{(m)}, \mathcal{F}) + C_{\mathrm{vf},D} P(\mathcal{E}^*; \mathbb{T}^3)\,|\Delta V(\mathcal{F})|_2\Big) \\
&\le \big(\Lambda_0 + m(1 + C_{\mathrm{vf}})\big)\,\mathrm{d}(\mathcal{E}^{(m)}, \mathcal{F}),
\end{aligned}
$$
using $|\Delta V(\mathcal{F})|_2 \le 2\,\mathrm{d}(\mathcal{E}^{(m)}, \mathcal{F})$. Finally, under Euclidean rescaling $\hat{y} = r_m^{-1}(y - x)$ inside any lifted ball $B_{r_m}(x)$ ($r_m < 1/6 < 1/2$), perimeter scales as $r_m^{-2}$ and 3D Lebesgue volume scales as $r_m^{-3}$, so $\widehat{\mathcal{E}}^{(m)}_x = r_m^{-1}(\mathcal{E}^{(m)} - x)$ satisfies $P(\widehat{\mathcal{E}}^{(m)}_x; B_{\hat{r}}(0)) \le P(\widehat{\mathcal{F}}; B_{\hat{r}}(0)) + (\Lambda_m r_m)\,\mathrm{d}(\widehat{\mathcal{E}}^{(m)}_x, \widehat{\mathcal{F}})$ for all $\hat{r} \in (0, 1)$, with $\Lambda_m r_m = \frac{c_0\Lambda_0}{m} + c_0(1 + C_{\mathrm{vf}}) \le \widehat{\Lambda}$. $\blacksquare$

---

## 4. `Lemma L3`: Local Torus Cluster-to-Set Plug & Direct Coarea-Slicing David Excess Bound

For any $(\Lambda, r_*)$-minimizing 8-partition $\mathcal{E} = (E_0, \dots, E_7)$ on $\mathbb{T}^3$ ($0 < r_* < 1/6$), we work with its measure-theoretically normalized representative (`Maggi 2012`, Proposition 12.19 & Eq. (30.1)) in which every $E_b$ satisfies $0 < \mathcal{L}^3(E_b \cap B_\rho(x)) < \mathcal{L}^3(B_\rho(x))$ iff $x \in \partial E_b$; by Almgren's density and infiltration estimates for $(\Lambda, r_*)$-minimizing clusters (`Maggi 2012`, Theorem 30.1 & Lemma 30.2), $\Sigma := \partial\mathcal{E} = \bigcup_{b=0}^7 \partial E_b = \overline{\partial^*\mathcal{E}}$ is closed and satisfies $\mathcal{H}^2(\Sigma \setminus \partial^*\mathcal{E}) = 0$. Recall from `Leonardi–Maggi (2017)` §2.1 (`ICP2_submit.tex`, lines 429–468) that a closed set $X \subset \mathbb{R}^3$ is a **minimal cone** if $X$ is either a plane through $0$ ($\theta_P(0) = \pi$), an isometric copy of the $120^\circ$ triple-half-plane cone $Y$ ($\theta_Y(0) = \frac{3\pi}{2}$), or an isometric copy of the regular tetrahedral cone $T = K_4^0$ ($\theta_T(0) = 3\arccos(-1/3) = 3\theta_0 \approx 5.7319$), and for $x \in \mathbb{R}^3, r > 0$,
$$
d_{x,r}(M_1, M_2) := \max\!\Big\{ \sup_{y \in M_1 \cap B_r(x)} \operatorname{dist}(y, M_2),\; \sup_{y \in M_2 \cap B_r(x)} \operatorname{dist}(y, M_1) \Big\}
$$
(with $\sup\emptyset := 0$).

> **Lemma L3 (Purely Local Torus Lift of `Theorem 2.1` / `Theorem A` & Direct Coarea-Slicing Excess Inequality).**
> 1. **Local Torus Almgren–David Almost-Minimality (`Leonardi–Maggi 2017`, `Theorem 2.1` & `Theorem A`):** *Let $\mathcal{E}$ be a $(\Lambda, r_*)$-minimizing 8-partition of $\mathbb{T}^3$ with $0 < r_* \le \frac{1}{6}$, and let $\widetilde{\Sigma} := \pi^{-1}(\partial\mathcal{E}) \subset \mathbb{R}^3$. Set $\rho_* := \frac{1}{3} r_*$ and $L_* := 36\pi\,\Lambda$. Then for every Lipschitz map $f : \mathbb{R}^3 \to \mathbb{R}^3$ whose non-identity set $W := \{x \in \mathbb{R}^3 : f(x) \neq x\}$ satisfies $\operatorname{diam}(W \cup f(W)) = r < \rho_*$, one has*
>    $$
>    \mathcal{H}^2(\widetilde{\Sigma} \cap W) \le \mathcal{H}^2\big(f(\widetilde{\Sigma} \cap W)\big) + L_*\, r^3.
>    $$
>    *Consequently, `Leonardi–Maggi (2017)` `Theorem A` (`David 2010`, Proposition 3.14, Theorem 12.8 & Corollary 12.25) and `Theorem 1.1` (statement at line 249; proof in §2.3, lines 487–568 of `ICP2_submit.tex`) apply locally to $\widetilde{\Sigma}$ with universal constants $\tilde{\alpha} \in (0, \beta]$, $\varepsilon_0 \in (0, 1)$, $C_0 \ge 1$ (independent of $\Lambda, r_*$), and monotonicity slope $\lambda = \lambda(L_*, \rho_*)$: specifically, applied to the rescaled $(\widehat{\Lambda}, 1)$-minimizer $\widehat{\Sigma}^{(m)}_x = r_m^{-1}(\widetilde{\Sigma}^{(m)} - x)$ of **Lemma L2**, the parameters $(\widehat{L}, \hat{\rho}_0, \hat{\lambda}) = (36\pi\widehat{\Lambda}, 1/3, \hat{\lambda})$ are **completely independent of $m$**, so in physical coordinates on $\mathbb{T}^3$ the function*
>    $$
>    r \in (0, \hat{\rho}_0 r_m) \longmapsto \frac{\mathcal{H}^2(\Sigma^{(m)} \cap B_r(x))}{r^2} + \frac{\hat{\lambda}}{r_m}\, r
>    $$
>    *is non-decreasing for every $x \in \Sigma^{(m)} := \partial\mathcal{E}^{(m)}$, the 2D density $\theta_{\Sigma^{(m)}}(x) := \lim_{r\to 0^+} r^{-2}\mathcal{H}^2(\Sigma^{(m)} \cap B_r(x))$ exists everywhere on $\Sigma^{(m)}$ and takes values exclusively in $\{\pi, \theta_Y(0), \theta_T(0)\}$, and $\Sigma^{(m)} = \Sigma_{\mathrm{reg}}^{(m)} \sqcup \Sigma_Y^{(m)} \sqcup \Sigma_T^{(m)}$ decomposes into the corresponding density strata.*
> 2. **Direct Coarea-Slicing Upper Density Inequality (Zero $(\Lambda, r_0)$-Minimality of $\mathcal{E}^*$):** *Let $\mathcal{E}^{(m)}$ and $a_m \in \mathbb{T}^3$ ($D(\mathcal{E}^{(m)}) = \mathrm{d}(\mathcal{E}^{(m)}, \mathcal{E}^* + a_m) \le C_5^5 m^{-5}$) be as in **Lemma L2**. For every $m \ge m_1$, every $x \in \mathbb{T}^3$, and every radius $\rho \in (0, \frac{1}{4} r_m)$, there exists a slice radius $s_* \in (\rho, 2\rho)$ such that*
>    $$
>    \mathcal{H}^2\big(\Sigma^{(m)} \cap B_\rho(x)\big) \le \mathcal{H}^2\big(\Sigma^{(m)} \cap B_{s_*}(x)\big) \le \mathcal{H}^2\big((\Sigma^* + a_m) \cap B_{s_*}(x)\big) + \frac{C_5^5\, m^{-5}}{\rho} + \Lambda_m\, C_5^5\, m^{-5}.
>    $$
>    *In particular, for every $\tau \in (0, \frac{1}{6})$ and $\rho = \tau r_m = \tau c_0 m^{-1}$, dividing by $s_*^2$ yields*
>    $$
>    \frac{\mathcal{H}^2\big(\Sigma^{(m)} \cap B_\rho(x)\big)}{\rho^2} \le 4\,\frac{\mathcal{H}^2\big((\Sigma^* + a_m) \cap B_{2\rho}(x)\big)}{(2\rho)^2} + O(\tau^{-3} m^{-2}),
>    $$
>    *and more precisely on the good slice $s_* \in (\tau r_m, 2\tau r_m)$ itself:*
>    $$
>    \frac{\mathcal{H}^2\big(\Sigma^{(m)} \cap B_{s_*}(x)\big)}{s_*^2} \le \frac{\mathcal{H}^2\big((\Sigma^* + a_m) \cap B_{s_*}(x)\big)}{s_*^2} + C_{\mathrm{slice}}\,\tau^{-3}\, m^{-2},
>    $$
>    *where $C_{\mathrm{slice}} > 0$ depends only on $\Sigma^*$.*

### Proof of Lemma L3

**(1) Purely local torus verification of `Leonardi–Maggi (2017)` `Theorem 2.1` (Appendix A) and `Theorem A`.**
Let $f : \mathbb{R}^3 \to \mathbb{R}^3$ be Lipschitz with $W = \{f \neq \mathrm{Id}\} \neq \emptyset$ and $\operatorname{diam}(W \cup f(W)) = r < \rho_* = \frac{1}{3} r_* \le \frac{1}{18}$. Pick $x_0 \in W$; then $\overline{W \cup f(W)} \subset \overline{B_r(x_0)} \Subset B_{3r}(x_0)$, and since $3r < r_* \le \frac{1}{6} < \frac{1}{2}$, $\pi|_{B_{1/3}(x_0)} : B_{1/3}(x_0) \to B_{1/3}(\pi(x_0)) \subset \mathbb{T}^3$ is a global metric isometry (Section 1.1(1)).

To apply `Leonardi–Maggi (2017)` `Proposition A.1` (`\label{lemma F}`, lines 1917–1998 of `ICP2_submit.tex`) on $\mathbb{R}^3$ using **finite-mass** integral 3-currents (avoiding infinite-mass periodic lifts), truncate the lifted chambers inside the bounded ball $B_1(x_0) \subset \mathbb{R}^3$: define $\widetilde{E}_h := \pi^{-1}(E_h) \cap B_1(x_0)$ for $h = 0, \dots, 7$ and $\widetilde{E}_8 := \mathbb{R}^3 \setminus B_1(x_0)$. Then $\{\widetilde{E}_h\}_{h=0}^8$ partitions $\mathbb{R}^3$ into sets of locally finite perimeter (finite perimeter for $h = 0, \dots, 7$), so the multiplicity-one 3-currents $T_h := \mathcal{E}^3 \llcorner \widetilde{E}_h$ satisfy $\sum_{h=0}^8 T_h = \mathcal{E}^3$. Because $f$ is proper Lipschitz with $f \equiv \mathrm{Id}$ outside $B_{3r}(x_0) \Subset B_{1/3}(x_0) \Subset B_1(x_0)$, $\operatorname{deg}(f, B_R(x_0), y) = 1$ for a.e. $y \in \mathbb{R}^3$ and large $R$, giving $f_\#\mathcal{E}^3 = \mathcal{E}^3$, and $f_\# T_8 = T_8$ (since $f \equiv \mathrm{Id}$ on a neighborhood of $\widetilde{E}_8$). Thus $\sum_{h=0}^7 f_\# T_h = \mathcal{E}^3 \llcorner B_1(x_0)$.

Setting $F_h^{\mathrm{car}} := \operatorname{car}(f_\# T_h) \subset B_1(x_0)$ for $h = 0, \dots, 7$, `Proposition A.1` of `Leonardi–Maggi (2017)` gives:
- $\mathcal{H}^2 \llcorner \partial^* F_h^{\mathrm{car}} \le \mathcal{H}^2 \llcorner f(\partial^* \widetilde{E}_h)$ on Borel subsets of $\mathbb{R}^3$;
- $|\widetilde{E}_h \triangle F_h^{\mathrm{car}}| = \mathbf{M}((T_h - f_\# T_h)^*)$, and since $\operatorname{spt}(T_h - f_\# T_h) \subset \overline{W \cup f(W)} \subset \overline{B_r(x_0)}$, we have $\widetilde{E}_h \triangle F_h^{\mathrm{car}} \subset \overline{W \cup f(W)} \Subset B_{3r}(x_0)$ and $|\widetilde{E}_h \triangle F_h^{\mathrm{car}}| \le \mathcal{L}^3(B_r(x_0)) = \frac{4\pi}{3} r^3$;
- $\bigcup_{h=0}^7 F_h^{\mathrm{car}}$ covers $B_1(x_0)$ up to an $\mathcal{L}^3$-null set (by subadditivity `\|(\sum_{h=0}^7 f_\# T_h)^*\| \le \sum_{h=0}^7 \|(f_\# T_h)^*\|`, eq. `\eqref{substar}` of `ICP2_submit.tex`).

Disjointify $\{F_h^{\mathrm{car}}\}_{h=0}^7$ inside $B_1(x_0)$ by setting $\widetilde{F}_0 := F_0^{\mathrm{car}}$ and $\widetilde{F}_h := F_h^{\mathrm{car}} \setminus \bigcup_{j=0}^{h-1} F_j^{\mathrm{car}}$ ($1 \le h \le 7$). Because $\{\widetilde{E}_j\}_{j=0}^7$ are pairwise disjoint up to null sets and $\widetilde{E}_j \triangle F_j^{\mathrm{car}} \subset \overline{W \cup f(W)} \subset \overline{B_r(x_0)}$ for all $j$, every $\widetilde{F}_h$ satisfies $\widetilde{E}_h \triangle \widetilde{F}_h \subset \overline{W \cup f(W)} \subset \overline{B_r(x_0)} \Subset B_{3r}(x_0)$; moreover, because every point $y \in \overline{B_r(x_0)}$ belongs to at most two symmetric differences $\widetilde{E}_h \triangle \widetilde{F}_h$ (at most one $h_1$ with $y \in \widetilde{E}_{h_1}$ and at most one $h_2$ with $y \in \widetilde{F}_{h_2}$), we have the sharp geometric bound
$$
\frac{1}{2}\sum_{h=0}^7 \big|\widetilde{E}_h \triangle \widetilde{F}_h\big| \le \mathcal{L}^3\big(\overline{B_r(x_0)}\big) = \frac{4\pi}{3}\, r^3 < 36\pi\, r^3.
$$
Since $3r < r_* \le \frac{1}{6} < \frac{1}{2}$, $\pi|_{B_{3r}(x_0)}$ is an isometric bijection onto $B_{3r}(\pi(x_0)) \subset \mathbb{T}^3$, so pushing $\widetilde{F}_h \cap B_{3r}(x_0)$ down to $\mathbb{T}^3$ (and keeping $E_h$ outside $B_{3r}(\pi(x_0))$) defines an admissible comparison 8-partition $\mathcal{F}$ on $\mathbb{T}^3$ with $F_h \triangle E_h \Subset B_{3r}(\pi(x_0))$ and $\mathrm{d}(\mathcal{E}, \mathcal{F}) \le \frac{4\pi}{3} r^3$. By $(\Lambda, r_*)$-minimality of $\mathcal{E}$ on $B_{3r}(\pi(x_0))$ ($3r < r_*$),
$$
P\big(\widetilde{\mathcal{E}}; B_{3r}(x_0)\big) \le P\big(\widetilde{\mathcal{F}}; B_{3r}(x_0)\big) + \frac{4\pi}{3}\Lambda\, r^3.
$$
Now examine $\partial^*\widetilde{\mathcal{F}} \cap B_{3r}(x_0)$ carefully (avoiding the slight oversight on line 2050 of `ICP2_submit.tex`, where $\widetilde{E}_h \triangle F_h^{\mathrm{car}}$ was written inside $W$ rather than $\overline{W \cup f(W)}$): by `Maggi (2012)` Theorem 16.3 and `Proposition A.1`, up to $\mathcal{H}^2$-null sets,
$$
\partial^*\widetilde{\mathcal{F}} \cap B_{3r}(x_0) \subset \bigcup_{h=0}^7 \big(\partial^* F_h^{\mathrm{car}} \cap B_{3r}(x_0)\big) \subset f\big(\partial^*\widetilde{\mathcal{E}} \cap B_1(x_0)\big) \cap B_{3r}(x_0).
$$
For any $z \in \partial^*\widetilde{\mathcal{E}} \cap B_1(x_0)$ with $f(z) \in B_{3r}(x_0)$: if $z \in W$, then $f(z) \in f(\partial^*\widetilde{\mathcal{E}} \cap W)$; if $z \notin W$, then $f(z) = z \in \partial^*\widetilde{\mathcal{E}} \cap (B_{3r}(x_0) \setminus W)$. Thus
$$
P\big(\widetilde{\mathcal{F}}; B_{3r}(x_0)\big) = \mathcal{H}^2\big(\partial^*\widetilde{\mathcal{F}} \cap B_{3r}(x_0)\big) \le \mathcal{H}^2\big(\partial^*\widetilde{\mathcal{E}} \cap (B_{3r}(x_0) \setminus W)\big) + \mathcal{H}^2\big(f(\partial^*\widetilde{\mathcal{E}} \cap W)\big).
$$
Subtracting $\mathcal{H}^2(\partial^*\widetilde{\mathcal{E}} \cap (B_{3r}(x_0) \setminus W))$ from both sides of $P(\widetilde{\mathcal{E}}; B_{3r}(x_0)) \le P(\widetilde{\mathcal{F}}; B_{3r}(x_0)) + \frac{4\pi}{3}\Lambda r^3$ and using $\mathcal{H}^2(\widetilde{\Sigma} \setminus \partial^*\widetilde{\mathcal{E}}) = 0$ (`Maggi 2012`, Theorem 30.1 & Lemma 30.2) together with the Lipschitz area inequality $\mathcal{H}^2(f(\widetilde{\Sigma} \setminus \partial^*\widetilde{\mathcal{E}})) \le (\operatorname{Lip} f)^2 \mathcal{H}^2(\widetilde{\Sigma} \setminus \partial^*\widetilde{\mathcal{E}}) = 0$ yields
$$
\mathcal{H}^2(\widetilde{\Sigma} \cap W) \le \mathcal{H}^2\big(f(\widetilde{\Sigma} \cap W)\big) + \frac{4\pi}{3}\Lambda\, r^3 \le \mathcal{H}^2\big(f(\widetilde{\Sigma} \cap W)\big) + L_*\, r^3.
$$
Hence `Leonardi–Maggi (2017)` `Theorem A` and `Theorem 1.1` (statement at line 249; proof at lines 487–568 of `ICP2_submit.tex`) apply verbatim inside every isometric Euclidean lift ball $B_{1/3}(x_0)$.

**(2) Direct coarea-slicing upper density inequality.**
Fix $m \ge m_1$, $x \in \mathbb{T}^3$, and $\rho \in (0, \frac{1}{4} r_m)$ (so $2\rho < \frac{1}{2} r_m < \frac{1}{12}$, strictly inside an isometric lift ball). Write $E_{b,m}^* := C_b^* + a_m$ and $\Sigma_m^* := \Sigma^* + a_m$. By the spherical coarea / Fubini identity on $B_{2\rho}(x) \setminus B_\rho(x)$,
$$
\int_\rho^{2\rho} \left(\frac{1}{2}\sum_{b=0}^7 \mathcal{H}^2\Big(\big(E_b^{(m)} \triangle E_{b,m}^*\big) \cap \partial B_s(x)\Big)\right) ds \le \frac{1}{2}\sum_{b=0}^7 \mathcal{L}^3\big(E_b^{(m)} \triangle E_{b,m}^*\big) = D(\mathcal{E}^{(m)}) \le C_5^5\, m^{-5}.
$$
Moreover, for $\mathcal{L}^1$-a.e. $s \in (\rho, 2\rho)$, $\mathcal{H}^2(\Sigma^{(m)} \cap \partial B_s(x)) = \mathcal{H}^2(\Sigma_m^* \cap \partial B_s(x)) = 0$ and the interior/exterior traces of $\mathbf{1}_{E_b^{(m)}}, \mathbf{1}_{E_{b,m}^*}$ across $\partial B_s(x)$ coincide with their spherical restrictions (`Maggi 2012`, Proposition 15.15 & Eq. (15.17)). Consequently, there exists a good slice $s_* \in (\rho, 2\rho)$ satisfying those trace conditions and
$$
\frac{1}{2}\sum_{b=0}^7 \mathcal{H}^2\Big(\big(E_b^{(m)} \triangle E_{b,m}^*\big) \cap \partial B_{s_*}(x)\Big) \le \frac{C_5^5\, m^{-5}}{\rho}.
$$
Define the paste comparison 8-partition $\mathcal{F} = (F_0, \dots, F_7)$ on $\mathbb{T}^3$ by
$$
F_b := \big(E_{b,m}^* \cap B_{s_*}(x)\big) \cup \big(E_b^{(m)} \setminus B_{s_*}(x)\big) \qquad (b = 0, \dots, 7).
$$
Then $F_b \triangle E_b^{(m)} \subset \overline{B_{s_*}(x)} \Subset B_{2\rho}(x) \subset B_{r_m}(x)$ ($2\rho < \frac{1}{2} r_m$), $\mathrm{d}(\mathcal{E}^{(m)}, \mathcal{F}) \le \mathrm{d}(\mathcal{E}^{(m)}, \mathcal{E}^* + a_m) \le C_5^5 m^{-5}$, and on $\partial B_{s_*}(x)$ any point where the inner chamber $b_{\mathrm{in}}$ of $\mathcal{E}^* + a_m$ differs from the outer chamber $b_{\mathrm{out}}$ of $\mathcal{E}^{(m)}$ belongs to $(E_{b_{\mathrm{in}}}^{(m)} \triangle E_{b_{\mathrm{in}},m}^*) \cap (E_{b_{\mathrm{out}}}^{(m)} \triangle E_{b_{\mathrm{out}},m}^*)$ (counted in **both** $b_{\mathrm{in}}$ and $b_{\mathrm{out}}$). Hence `Maggi (2012)` Proposition 15.15 & Theorem 16.3 give
$$
P\big(\mathcal{F}; B_{2\rho}(x)\big) = \mathcal{H}^2\big(\Sigma_m^* \cap B_{s_*}(x)\big) + P\big(\mathcal{E}^{(m)}; B_{2\rho}(x) \setminus \overline{B_{s_*}(x)}\big) + \frac{1}{2}\sum_{b=0}^7 \mathcal{H}^2\Big(\big(E_b^{(m)} \triangle E_{b,m}^*\big) \cap \partial B_{s_*}(x)\Big).
$$
Testing the $(\Lambda_m, r_m)$-minimality of $\mathcal{E}^{(m)}$ on $B_{2\rho}(x)$ against $\mathcal{F}$ and cancelling $P(\mathcal{E}^{(m)}; B_{2\rho}(x) \setminus \overline{B_{s_*}(x)})$ (noting $\mathcal{H}^2(\Sigma^{(m)} \cap \partial B_{s_*}(x)) = 0$) yields
$$
\mathcal{H}^2\big(\Sigma^{(m)} \cap B_\rho(x)\big) \le \mathcal{H}^2\big(\Sigma^{(m)} \cap B_{s_*}(x)\big) \le \mathcal{H}^2\big(\Sigma_m^* \cap B_{s_*}(x)\big) + \frac{C_5^5\, m^{-5}}{\rho} + \Lambda_m\, C_5^5\, m^{-5}.
$$
When $\rho = \tau r_m = \tau c_0 m^{-1}$, $s_* > \tau c_0 m^{-1}$ and $\Lambda_m \le C m$, so $s_*^{-2}\big(\frac{C_5^5 m^{-5}}{\rho} + \Lambda_m C_5^5 m^{-5}\big) \le C_{\mathrm{slice}}\big(\tau^{-3} m^{-2} + \tau^{-2} m^{-2}\big) \le 2 C_{\mathrm{slice}} \tau^{-3} m^{-2}$ for $\tau \in (0, 1/6)$. $\blacksquare$

---

## 5. `Lemma L4`: Shrinking-Scale 4-Region Regularity Covering, Topological Defect Elimination & Global Fixed-Plane/Chord Graph Patching

Throughout this section, let $\mathcal{E}^{(m)}$ and $a_m \in \mathbb{T}^3$ ($m \ge m_1$) be as in **Lemmas L2–L3**, and translate by $-a_m$: set
$$
\mathcal{E}'^{(m)} = (E_0'^{(m)}, \dots, E_7'^{(m)}) := \mathcal{E}^{(m)} - a_m, \qquad \Sigma'^{(m)} := \partial\mathcal{E}'^{(m)} = \Sigma^{(m)} - a_m,
$$
so $\mathrm{d}(\mathcal{E}'^{(m)}, \mathcal{E}^*) = D(\mathcal{E}^{(m)}) \le C_5^5 m^{-5}$ and $\mathcal{E}'^{(m)}$ is $(\Lambda_m, r_m)$-minimizing with $r_m = c_0 m^{-1}$. Let $(\tilde{\alpha}, \varepsilon_0, C_0, \hat{\lambda}, \hat{\rho}_0)$ be the universal $m$-independent constants from **Lemma L3(1)** (with $\hat{\rho}_0 = 1/3$ and $0 < \tilde{\alpha} \le \beta$).

> **Lemma L4 (Shrinking-Scale 4-Region Regularity Covering, Combinatorial Isomorphism & Global $C^{1,\tilde{\alpha}}$ Graph Patching).** *There exist $m_2 \ge m_1$ and constants $C_H, C_{\mathrm{gr}} > 0$ depending only on $\Sigma^*$ such that for every $m \ge m_2$:*
> 1. **Hausdorff Convergence, Chamber Core Purity & Single-Chamber Localization ($\hat{h}_m / r_m \lesssim m^{-2/3} \to 0$):** *Setting $\hat{h}_m := C_H\, m^{-5/3}$,*
>    $$
>    h_m := d_H\big(\Sigma'^{(m)}, \Sigma^*\big) := \max\!\Big\{ \sup_{x\in\Sigma'^{(m)}} \operatorname{dist}_{\mathbb{T}^3}(x, \Sigma^*),\; \sup_{x^*\in\Sigma^*} \operatorname{dist}_{\mathbb{T}^3}(x^*, \Sigma'^{(m)}) \Big\} \le \hat{h}_m,
>    $$
>    *$\{x \in C_b^* : \operatorname{dist}_{\mathbb{T}^3}(x, \Sigma^*) \ge \hat{h}_m\} \subset \operatorname{int}(E_b'^{(m)})$ for every $b \in \{0, \dots, 7\}$ (zero detached droplets or extraneous interfaces outside $I_{\hat{h}_m}(\Sigma^*)$), and $\partial E_c'^{(m)} \subset \overline{E_c'^{(m)}} \subset I_{\hat{h}_m}(C_c^*)$ for every $c \in \{0, \dots, 7\}$ (zero thin slivers of non-incident chambers).*
> 2. **Exact Combinatorial Isomorphism on $\mathbb{T}^3$ (Zero Topology Changes, Handles, or $T_1/T_2$ Flips):** *$\Sigma'^{(m)} = \Sigma_{\mathrm{reg}}'^{(m)} \sqcup \Sigma_Y'^{(m)} \sqcup \Sigma_T'^{(m)}$ has the exact cell-face-edge-vertex incidence graph of $\Sigma^*$: $46$ four-valent $K_4$ vertices $\mathbf{v}_m = (v_m)_{v^*\in\Sigma_T^*}$ satisfying $\max_{v^*\in\Sigma_T^*} d_{\mathbb{T}^3}(v_m, v^*) \le C_V C_H m^{-5/3}$ (with $C_V > 0$ depending only on $\Sigma^*$), $92$ connected open $C^{1,\tilde{\alpha}}$ triple-junction curves $e_m$ connecting $v_{-,m}$ to $v_{+,m}$ and separating the exact three chambers of $e^*$, and $54$ connected open $C^{1,\tilde{\alpha}}$ faces $f_m$ separating $E_{c_{\mathrm{out}}(f)}'^{(m)}$ from $E_{c_{\mathrm{in}}(f)}'^{(m)}$.*
> 3. **Global Fixed-Plane & Fixed-Chord Single-Valued $C^{1,\tilde{\alpha}}$ Graphs:**
>    - *Each closed face $\overline{f_m}$ projects bijectively under $\Pi_{P_f}$ onto a bounded curvilinear polygon $\overline{\Omega_f(\Sigma'^{(m)})} \subset P_f$ as the graph of $u_{f,m} \in C^{1,\tilde{\alpha}}(\overline{\Omega_f(\Sigma'^{(m)})})$ satisfying*
>      $$
>      \|u_{f,m} - u_{f,\mathbf{v}_m}^*\|_{C^0(\overline{\Omega_f(\Sigma'^{(m)})})} \le C_{\mathrm{gr}}\, m^{-5/3}, \qquad [\nabla u_{f,m}]_{C^{0,\tilde{\alpha}}(\overline{\Omega_f(\Sigma'^{(m)})})} \le C_{\mathrm{gr}}\, m^{\tilde{\alpha}}.
>      $$
>    - *Each closed edge $\overline{e_m}$ is a single-valued $C^{1,\tilde{\alpha}}$ graph over its fixed unit chord $\mathbf{u}_e$, and under the scaled reference chord reparameterization $\gamma_{e,m} : [0, L_e^*] \to \overline{e_m}$ connecting $\gamma_{e,m}(0) = v_{-,m}$ to $\gamma_{e,m}(L_e^*) = v_{+,m}$, satisfies*
>      $$
>      \|\gamma_{e,m} - \gamma_e^*\|_{C^0([0, L_e^*])} \le C_{\mathrm{gr}}\, m^{-5/3}, \qquad [\gamma'_{e,m}]_{C^{0,\tilde{\alpha}}([0, L_e^*])} \le C_{\mathrm{gr}}\, m^{\tilde{\alpha}}.
>      $$

### Proof of Lemma L4

#### Step 1: Self-Contained $(\widehat{\Lambda}, 1)$ Infiltration Lemma, Chamber-Core Purity & Single-Chamber Localization (`h_m \le C_H m^{-5/3}`)

- **Self-contained 6-line derivation of the $(\widehat{\Lambda}, 1)$ infiltration lemma at exact radius $r/2$ (cf. `Maggi 2012`, Theorem 30.1 & Lemma 30.2):**
  Fix any $x \in \mathbb{T}^3$, rescale $\widehat{\mathcal{E}} = (\widehat{E}_0, \dots, \widehat{E}_7) := r_m^{-1}(\mathcal{E}'^{(m)} - x)$ onto $B_1(0) \subset \mathbb{R}^3$ ($(\widehat{\Lambda}, 1)$-minimizing by **Lemma L2(2)**), fix any non-empty proper index subset $\mathcal{S} \subsetneq \{0, \dots, 7\}$ ($1 \le \#\mathcal{S} \le 7$), and set $U := \bigcup_{h\in\mathcal{S}} \widehat{E}_h$ and $m(s) := \mathcal{L}^3(U \cap B_s(0))$ for $s \in (0, 1)$.
  1. For $\mathcal{L}^1$-a.e. $s \in (0, 1)$, $m'(s) = \mathcal{H}^2(U \cap \partial B_s(0))$ and $\mathcal{H}^2(\partial^*\widehat{\mathcal{E}} \cap \partial B_s(0)) = 0$ (`Maggi 2012`, Proposition 15.15).
  2. Since $\partial^* U \cap B_s(0) = \bigsqcup_{h\in\mathcal{S},\, q\notin\mathcal{S}}(\partial^*\widehat{E}_h \cap \partial^*\widehat{E}_q \cap B_s(0))$ up to $\mathcal{H}^2$-null sets and $1 \le 8 - \#\mathcal{S} \le 7$, by pigeonhole there exists an outside chamber $h_0 \in \{0, \dots, 7\} \setminus \mathcal{S}$ with $\mathcal{H}^2(\partial^* U \cap \partial^*\widehat{E}_{h_0} \cap B_s(0)) \ge \frac{1}{7} P(U; B_s(0))$.
  3. Absorbing $U \cap B_s(0)$ into $\widehat{E}_{h_0}$ ($\widehat{F}_h := \widehat{E}_h \setminus B_s(0)$ for $h \in \mathcal{S}$, $\widehat{F}_{h_0} := \widehat{E}_{h_0} \cup (U \cap B_s(0))$, $\widehat{F}_q := \widehat{E}_q$ otherwise; $\mathrm{d}(\widehat{\mathcal{E}}, \widehat{\mathcal{F}}) = m(s)$) removes $\partial^* U \cap \partial^*\widehat{E}_{h_0} \cap B_s(0)$ and adds at most $\mathcal{H}^2(U \cap \partial B_s(0)) = m'(s)$ on $\partial B_s(0)$, so $(\widehat{\Lambda}, 1)$-minimality gives $P(U; B_s(0)) \le 7\widehat{\Lambda}\,m(s) + 7 m'(s)$.
  4. Applying the 3D Euclidean isoperimetric inequality (`Maggi 2012`, Theorem 14.1, $c_3 := (36\pi)^{1/3} > 0$) to $U \cap B_s(0)$ yields $c_3\, m(s)^{2/3} \le P(U \cap B_s(0); \mathbb{R}^3) = P(U; B_s(0)) + m'(s) \le 7\widehat{\Lambda}\,m(s) + 8 m'(s)$ for a.e. $s \in (0, 1)$.
  5. Set $\varepsilon_{\mathrm{I}} := \min\!\big((c_3 / (14\widehat{\Lambda}))^3,\, (c_3 / 96)^3\big) > 0$. Whenever $r \in (0, 1)$ satisfies $m(r) < \varepsilon_{\mathrm{I}} r^3$, for all $s \in [r/2, r]$ we have $m(s)^{1/3} \le m(r)^{1/3} < \varepsilon_{\mathrm{I}}^{1/3} r < \frac{c_3}{14\widehat{\Lambda}}$, so $7\widehat{\Lambda}\,m(s) \le \frac{c_3}{2} m(s)^{2/3}$ and hence $8 m'(s) \ge \frac{c_3}{2} m(s)^{2/3}$.
  6. If $m(r/2) > 0$, integrating $\frac{d}{ds}(m(s)^{1/3}) = \frac{1}{3} m(s)^{-2/3} m'(s) \ge \frac{c_3}{48}$ over $[r/2, r]$ would give $m(r)^{1/3} \ge \frac{c_3}{48}\cdot\frac{r}{2} = \frac{c_3}{96} r \ge \varepsilon_{\mathrm{I}}^{1/3} r$, contradicting $m(r) < \varepsilon_{\mathrm{I}} r^3$; hence $m(r/2) = 0$. Scaling back ($\rho = r r_m \in (0, r_m)$), for every $x \in \mathbb{T}^3$, every $\rho \in (0, r_m)$, and every $\emptyset \neq \mathcal{S} \subsetneq \{0, \dots, 7\}$ with $U_{\mathcal{S}} := \bigcup_{h\in\mathcal{S}} E_h'^{(m)}$:
     $$
     \mathcal{L}^3\big(U_{\mathcal{S}} \cap B_\rho(x)\big) < \varepsilon_{\mathrm{I}}\,\rho^3 \implies \mathcal{L}^3\big(U_{\mathcal{S}} \cap B_{\rho/2}(x)\big) = 0.
     $$

- **Step 1(a) (Chamber-Core Purity with Trivial Center $z = x, c_{\mathrm{in}} = 1$ & Hausdorff Upper Bound):**
  Take $\mathcal{S} := \{0, \dots, 7\} \setminus \{b\}$ ($U_{\mathcal{S}} = \mathbb{T}^3 \setminus E_b'^{(m)}$ up to null sets) and define $\bar{h}_m := (4 C_5^5 / \varepsilon_{\mathrm{I}})^{1/3} m^{-5/3}$, choosing $m$ large enough that $\bar{h}_m < \frac{1}{4} r_m$ (note $\bar{h}_m / r_m = O(m^{-2/3}) \to 0$). For any $x \in C_b^*$ with $d := \operatorname{dist}_{\mathbb{T}^3}(x, \Sigma^*) \ge \bar{h}_m$, set $z = x$ and $\rho := \min(d, \frac{1}{2} r_m) \in [\bar{h}_m, \frac{1}{2} r_m] \subset (0, r_m)$ ($c_{\mathrm{in}} = 1$): since $\rho \le d = \operatorname{dist}_{\mathbb{T}^3}(x, \partial C_b^*)$, the ball $B_\rho(x)$ lies trivially inside $\operatorname{int}(C_b^*)$, whence $\mathcal{L}^3(B_\rho(x) \setminus E_b'^{(m)}) \le \mathcal{L}^3(C_b^* \setminus E_b'^{(m)}) \le 2 D(\mathcal{E}^{(m)}) \le 2 C_5^5 m^{-5} = \frac{1}{2}\varepsilon_{\mathrm{I}}\bar{h}_m^3 \le \frac{1}{2}\varepsilon_{\mathrm{I}}\rho^3 < \varepsilon_{\mathrm{I}}\rho^3$. By the infiltration lemma above, $\mathcal{L}^3(B_{\rho/2}(x) \setminus E_b'^{(m)}) = 0$, so $x \in B_{\rho/2}(x) \subset \operatorname{int}(E_b'^{(m)})$. Thus
  $$
  \Sigma'^{(m)} \subset I_{\bar{h}_m}(\Sigma^*) \qquad \text{and} \qquad \big\{ x \in C_b^* : \operatorname{dist}_{\mathbb{T}^3}(x, \Sigma^*) \ge \bar{h}_m \big\} \subset \operatorname{int}\big(E_b'^{(m)}\big) \quad \forall\, b \in \{0, \dots, 7\}.
  $$
  Conversely, every point $x^* \in \Sigma^*$ belongs to the boundary of at least two distinct reference chambers $C_{b_1}^*, C_{b_2}^*$, each of which occupies volume $\ge c_{\mathrm{vol}}\rho^3$ inside $B_\rho(x^*)$ for all $\rho \in (0, r_0]$ ($c_{\mathrm{vol}} > 0$ depending only on $\Sigma^*$). If $\Sigma'^{(m)} \cap B_\rho(x^*) = \emptyset$ ($\rho \le \frac{1}{2} r_m$), then $B_\rho(x^*)$ would be contained in a single chamber $E_{b_0}'^{(m)}$, forcing $2 D(\mathcal{E}^{(m)}) \ge \mathcal{L}^3((C_{b_1}^* \setminus E_{b_1}'^{(m)}) \cap B_\rho(x^*)) + \mathcal{L}^3((C_{b_2}^* \setminus E_{b_2}'^{(m)}) \cap B_\rho(x^*)) \ge c_{\mathrm{vol}}\rho^3$. Hence $\rho \le (2 C_5^5 / c_{\mathrm{vol}})^{1/3} m^{-5/3}$, proving $h_m := d_H(\Sigma'^{(m)}, \Sigma^*) \le C_H m^{-5/3}$ with $C_H := \max\big((4 C_5^5 / \varepsilon_{\mathrm{I}})^{1/3},\, (2 C_5^5 / c_{\mathrm{vol}})^{1/3}\big) \ge \bar{h}_m m^{5/3}$.

- **Step 1(b) (Single-Chamber Lower Density & Individual Boundary Localization $\partial E_c'^{(m)} \subset \overline{E_c'^{(m)}} \subset I_{\bar{h}_m}(C_c^*)$):**
  Take the singleton $\mathcal{S} := \{c\}$ ($c \in \{0, \dots, 7\}$, $U_{\mathcal{S}} = E_c'^{(m)}$). Under our measure-theoretically normalized representative (`Maggi 2012`, Proposition 12.19 & Eq. (30.1)), every point $x \in \overline{E_c'^{(m)}} = \operatorname{int}(E_c'^{(m)}) \cup \partial E_c'^{(m)}$ satisfies $\mathcal{L}^3(E_c'^{(m)} \cap B_{\rho/2}(x)) > 0$ for all $\rho \in (0, r_m)$, so the contrapositive of the infiltration lemma yields the lower volume-density bound $\mathcal{L}^3(E_c'^{(m)} \cap B_\rho(x)) \ge \varepsilon_{\mathrm{I}}\rho^3$ (`Maggi 2012`, Theorem 30.1). If $x \in \overline{E_c'^{(m)}}$ has $d_c := \operatorname{dist}_{\mathbb{T}^3}(x, C_c^*) > 0$, setting $\rho := \min(d_c, \frac{1}{2} r_m) \in (0, r_m)$ gives $B_\rho(x) \cap C_c^* = \emptyset$ and therefore
  $$
  \varepsilon_{\mathrm{I}}\,\rho^3 \le \mathcal{L}^3\big(E_c'^{(m)} \cap B_\rho(x)\big) \le \mathcal{L}^3\big(E_c'^{(m)} \setminus C_c^*\big) \le 2\,D(\mathcal{E}^{(m)}) \le 2 C_5^5\, m^{-5} = \frac{1}{2}\varepsilon_{\mathrm{I}}\,\bar{h}_m^3.
  $$
  Since $\bar{h}_m < \frac{1}{4} r_m < \frac{1}{2} r_m$, this rules out $\rho = \frac{1}{2} r_m$ and forces $d_c = \rho \le 2^{-1/3}\bar{h}_m < \bar{h}_m \le \hat{h}_m := C_H m^{-5/3}$ (noting $\hat{h}_m \ge \max(h_m, \bar{h}_m)$ by Step 1(a)). Hence
  $$
  \partial E_c'^{(m)} \subset \overline{E_c'^{(m)}} \subset I_{\bar{h}_m}(C_c^*) \subset I_{\hat{h}_m}(C_c^*) \qquad \forall\, c \in \{0, \dots, 7\},
  $$
  eliminating any thin sliver or boundary component of a non-incident chamber $E_c'^{(m)}$ outside $I_{\hat{h}_m}(C_c^*)$.

#### Step 2: Scale-Invariant Sub-Ball $C^1$ Factorization & 4-Region Scale-$r_m$ Covering ($P$-Region $\implies$ $Y$-Region $\implies$ $T$-Region)

Tighten the excess threshold to $\eta_* := \min\!\big(\frac{\varepsilon_0}{4},\, (10^4 C_0)^{-1}\big) > 0$ (so $30 C_0\eta_* \le 3\times 10^{-3}$) and define the universal relative sub-ball ratio
$$
\delta_{\mathrm{ch}} := \min\!\Big(\frac{1}{8 C_0},\; \big(10^3 C_0^2\big)^{-1/\tilde{\alpha}}\Big) \in \Big(0,\, \frac{1}{8 C_0}\Big] \qquad \big(C_0 \ge 1,\; C_0^2\,\delta_{\mathrm{ch}}^{\tilde{\alpha}} \le 10^{-3}\big),
$$
together with universal $m$-independent scale ratios (noting explicitly that $\rho_1 = \frac{\delta_{\mathrm{ch}}}{32 C_0^2}\tau_Y < \frac{\tau_Y}{32 C_0}$)
$$
0 < \tau_P \ll \rho_1 := \frac{\delta_{\mathrm{ch}}}{32 C_0^2}\tau_Y < \frac{\tau_Y}{32 C_0} \ll \tau_Y := \frac{\delta_{\mathrm{ch}}}{8 C_0^2}\rho_0 \ll \rho_0 \ll \tau_T := \frac{\delta_{\mathrm{ch}}}{4 C_0^2} R_T \ll R_T \ll \frac{\hat{\rho}_0}{8 C_0} = \frac{1}{24 C_0},
$$
chosen sequentially ($R_T \to \tau_T \to \rho_0 \to \tau_Y \to \rho_1 \to \tau_P$) so that $\hat{\lambda} R_T \le \frac{1}{8}\eta_*$, the $K_4$-cone curvature excess of $\Sigma^*$ on $B_{4 R_T r_m}(v^*)$ is $\le \frac{1}{8}\eta_*$, the $Y$-cone excess of $\Sigma^*$ on $\Sigma_Y^* \setminus I_{\tau_T r_m / 4}(\Sigma_T^*)$ over scales $\le 4\rho_0 r_m$ is $\le \frac{1}{8}\eta_*$, and the flat-plane excess of $\Sigma^*$ on $\Sigma_{\mathrm{reg}}^* \setminus I_{\rho_1 r_m / 2}(\Sigma_Y^* \cup \Sigma_T^*)$ over scales $\le 4\tau_P r_m$ is $\le \frac{1}{8}\eta_*$. Writing $\omega_{\Sigma^*}(\ell) := \max\big\{\sup_{f^*,\,|p^*-q^*|_2\le\ell}|\nu_f^*(p^*) - \nu_f^*(q^*)|_2,\, \sup_{e^*,\,|p^*-q^*|_2\le\ell}|\tau_{e^*}(p^*) - \tau_{e^*}(q^*)|_2\big\} = O(\ell^\beta)$ for the $C^{1,\beta}$ directional modulus of $\Sigma^*$, choose $m_2 \ge m_1$ so that for all $m \ge m_2$ (with $r_{\mathrm{scale}} := r_m$), $4 R_T r_{\mathrm{scale}} < \min(r_0, \frac{1}{4} d_{\min}(\Sigma_T^*))$ (with non-incident strata/chambers of $\Sigma^*$ outside $B_\rho(v^*)$ separated by $\ge c_{\mathrm{ang}}\rho$), $\omega_{\Sigma^*}(4 R_T r_{\mathrm{scale}}) \le 3\times 10^{-3}$, $\hat{h}_m / (\tau_P r_{\mathrm{scale}}) < 10^{-4}\eta_*$, and **Lemma L3(2)**'s coarea-slicing remainder satisfies $2 C_{\mathrm{slice}} \tau_P^{-3} m^{-2} < 10^{-4}\eta_*$.

- **Scale-invariant sub-ball directional control:** Before traversing the three strata, we establish a uniform $C^1$ directional bound valid across every $P$-, $Y$-, and $T$-chart without relying on unscaled $C^{1,\tilde{\alpha}}$ chart seminorms or requiring $D\Phi(0) \approx I_3$. Suppose `David (2010)` Theorem 12.8 & Corollary 12.25 (`Leonardi–Maggi 2017`, `Theorem A(b)`) applies to $\widehat{M} := \widetilde{\Sigma}'^{(m)}$ at a matched-density center $x \in \widehat{M}$ ($\theta_{\widehat{M}}(x) = \theta_{X_0}(0)$) and radius $r_x \in (0, C_0)$ with excess $\varepsilon \le \eta_*$ relative to a reference minimal cone $x + X_0$ ($X_0 := T_{p^*}\Sigma^* - p^* \in \{P, Y, T\}$). By tangent-cone uniqueness and power-law decay (`David 2010`, Theorem 12.8), $\widehat{M}$ has a unique blow-up tangent cone $x + X$ at $x$ ($X = R_x(X_0)$ for an isometry $R_x \in O(3)$ with $d_{0,1}(X, X_0) \le 4 C_0\eta_*$) satisfying $\rho^{-1} d_{x,\rho}(\widehat{M}, x + X) \le C_0(\rho/r_x)^{\tilde{\alpha}}(\eta_* + \hat{\lambda} r_x / r_{\mathrm{scale}}) \to 0$ as $\rho \to 0^+$, together with a $C^{1,\tilde{\alpha}}$ chart $\Phi : B_{0, 2r_*} \to \Phi(B_{0, 2r_*}) \subset \mathbb{R}^3$ at $r_* := r_x / C_0 \in (0, 1)$ (translating the cone apex in domain coordinates to $0$) such that $\Phi(X \cap B_{0, 2r_*}) \cap B_{x, r_*} = \widehat{M} \cap B_{x, r_*}$, $\Phi(\sigma_Y(X) \cap B_{0, 2r_*}) \cap B_{x, r_*} = \sigma_Y(\widehat{M}) \cap B_{x, r_*}$ (where $\sigma_Y(P) = \emptyset$, $\sigma_Y(Y)$ is the $Y$-axis line, and $\sigma_Y(T)$ is the union of the four $K_4$ rays), $\|D\Phi\|_{C^0(B_{0, 2r_*})} \le C_0$, and $\|D(\Phi^{-1})\|_{C^0(B_{x, r_*})} \le C_0$. Because $x$ belongs to the matched stratum ($z_0 := \Phi^{-1}(x)$ equals $0$ when $X = T$, lies on the translation-invariant line $\sigma_Y(Y)$ when $X = Y$, and lies on the plane $P$ when $X = P$, with $|z_0|_2 \le r_*/2$), $X - z_0 = X$ and $\sigma_Y(X) - z_0 = \sigma_Y(X)$, so re-centering $\widetilde{\Phi}(z) := \Phi(z_0 + z)$ on $B_{0, r_*}$ gives $\widetilde{\Phi}(0) = x$. Sending $t \to 0^+$ along $\widetilde{\Phi}(t v) \in \widehat{M} \cap B_{x, C_0 t}$ ($v \in X \cap \mathbb{S}^2$) and conversely extracting blow-up preimages $z_\rho/\rho$ yields exact tangent-cone invariance $D\widetilde{\Phi}(0)(X) = X$ and $D\widetilde{\Phi}(0)(\sigma_Y(X)) = \sigma_Y(X)$. Restricting $\widetilde{\Phi}$ to the relative sub-ball $B_{0, \delta_{\mathrm{ch}} r_*} \subset B_{0, r_*/8}$, convexity of $B_{x, (\delta_{\mathrm{ch}}/C_0) r_*}$ and $\|D(\widetilde{\Phi}^{-1})\|_{C^0} \le C_0$ ensure that $\widetilde{\Phi}(X \cap B_{0, \delta_{\mathrm{ch}} r_*})$ covers the physical ball $\widehat{M} \cap B_{x, (\delta_{\mathrm{ch}}/C_0) r_*} = \widehat{M} \cap B_{x, (\delta_{\mathrm{ch}}/C_0^2) r_x}$. Factoring
  $$
  D\widetilde{\Phi}(z) = \big(I_3 + E(z)\big)\,D\widetilde{\Phi}(0), \qquad E(z) := \big(D\widetilde{\Phi}(z) - D\widetilde{\Phi}(0)\big)\,D\widetilde{\Phi}(0)^{-1},
  $$
  under **either** the unweighted bound $[D\Phi]_{C^{0,\tilde{\alpha}}(B_{0, 2r_*})} \le C_0$ (with $r_* < 1$, so $|z|_2^{\tilde{\alpha}} < \delta_{\mathrm{ch}}^{\tilde{\alpha}}$) **or** the scale-invariant bound $(2r_*)^{\tilde{\alpha}}[D\Phi]_{C^{0,\tilde{\alpha}}(B_{0, 2r_*})} \le C_0$ (so $(2r_*)^{-\tilde{\alpha}}|z|_2^{\tilde{\alpha}} < \delta_{\mathrm{ch}}^{\tilde{\alpha}}$), every $z \in B_{0, \delta_{\mathrm{ch}} r_*}$ satisfies $\|E(z)\|_{\mathrm{op}} \le C_0^2\,\delta_{\mathrm{ch}}^{\tilde{\alpha}} \le 10^{-3}$. Because $D\widetilde{\Phi}(0)$ maps each spine ray $\mathbb{R}_+ u_k \subset \sigma_Y(X)$ onto a spine ray $\mathbb{R}_+ \tilde{u}_k \subset \sigma_Y(X)$ and each planar sector $S_\alpha \subset X$ (unit normal $\nu_\alpha$) onto a planar sector $\widetilde{S}_\alpha \subset X$, the pushed-forward unit tangents and unit normals on $B_{0, \delta_{\mathrm{ch}} r_*}$ take the $D\widetilde{\Phi}(0)$-free forms
  $$
  \tau_{\widehat{M}}\big(\widetilde{\Phi}(t u_k)\big) = \frac{(I_3 + E(t u_k))\tilde{u}_k}{|(I_3 + E(t u_k))\tilde{u}_k|_2}, \qquad \nu_{\widehat{M}}\big(\widetilde{\Phi}(z)\big) = \frac{(I_3 + E(z))^{-\top}\tilde{\nu}_\alpha}{|(I_3 + E(z))^{-\top}\tilde{\nu}_\alpha|_2},
  $$
  cancelling any linear shear, rotation, or anisotropic stretching in $D\widetilde{\Phi}(0)$. Once Step 1(a)–(b) matches each chamber wedge of $X$ at the outer sub-ball scale $\gg \hat{h}_m$ to the corresponding chamber wedge of $X_0$ (eliminating non-trivial sector/ray permutations and ensuring $\|R_x - I_3\|_{\mathrm{op}} \le 30 C_0\eta_* \le 3\times 10^{-3}$), $\|E(z)\|_{\mathrm{op}} \le 10^{-3}$ yields, for every $p \in \widehat{M} \cap B_{x, (\delta_{\mathrm{ch}}/C_0^2) r_x}$ and every reference point $q^* \in \Sigma^*$ on the corresponding stratum within $4 R_T r_{\mathrm{scale}}$ of $p^*$:
  $$
  \max\Big\{\big|\nu_{f_m}(p) - \nu_f^*(q^*)\big|_2,\; \big|\tau_{e_m}(p) - \tau_{e^*}(q^*)\big|_2\Big\} \le 2.1 C_0^2\,\delta_{\mathrm{ch}}^{\tilde{\alpha}} + 30 C_0\,\eta_* + \omega_{\Sigma^*}(4 R_T r_{\mathrm{scale}}) \le 0.0081 < 0.01 < \frac{1}{60}.
  $$

We now ascend the stratum hierarchy $P \to Y \to T$:

1. **Region $P$ (Regular Sheets on $\Sigma'^{(m)} \setminus I_{\rho_1 r_m}(\Sigma_Y^* \cup \Sigma_T^*)$):**
   Let $x \in \Sigma'^{(m)}$ with $\operatorname{dist}_{\mathbb{T}^3}(x, \Sigma_Y^* \cup \Sigma_T^*) \ge \rho_1 r_m$. By Step 1(a), $x$ lies within $\hat{h}_m \ll \tau_P r_m$ of a unique $x^* \in f^*$ (separating $c_1 = c_{\mathrm{out}}(f)$ and $c_2 = c_{\mathrm{in}}(f)$), and **Step 1(b)** ($\overline{E_c'^{(m)}} \subset I_{\hat{h}_m}(C_c^*)$) guarantees $\overline{E_c'^{(m)}} \cap B_{4\tau_P r_m}(x) = \emptyset$ for all $c \notin \{c_1, c_2\}$. Since $\theta_{\Sigma'^{(m)}}(x) \ge \pi = \theta_{T_{x^*} f^*}(0)$ automatically by **Lemma L3(1)**, applying **Lemma L3(2)** around $x^*$ at scale $\rho = \tau_P r_m$ produces $s_* \in (\tau_P r_m, 2\tau_P r_m)$ and $r_x := s_* - |x - x^*|_2 \in (\frac{1}{2}\tau_P r_m, 2\tau_P r_m)$ at which David's excess relative to $T_{x^*} f^*$ is $\le \eta_* \le \frac{\varepsilon_0}{4}$. By `Theorem A(b)` and the uniform sub-ball directional bound above, $\theta_{\Sigma'^{(m)}}(x) = \pi$ (proving $\Sigma_Y'^{(m)} \cup \Sigma_T'^{(m)} \subset I_{\rho_1 r_m}(\Sigma_Y^* \cup \Sigma_T^*)$), and on the sub-ball $B_{(\delta_{\mathrm{ch}}/C_0^2) r_x}(x) \supset B_{4 c_{\mathrm{cov}}' r_m}(x)$ ($c_{\mathrm{cov}}' := \frac{\delta_{\mathrm{ch}}}{8 C_0^2}\tau_P$), $\Sigma'^{(m)}$ is a single embedded $C^{1,\tilde{\alpha}}$ disk separating $E_{c_1}'^{(m)}$ from $E_{c_2}'^{(m)}$ with $|\nu^{(m)}(p) - \nu_f^*(x^*)|_2 < 0.01$ ($\nu^{(m)}\cdot\mathbf{n}_f > 0.975 > 0$). Hence every vertical segment $L_y := \{y + t\mathbf{n}_f : |t - u_f^*(y)| \le 4\hat{h}_m\}$ ($\operatorname{dist}(y, \partial\Omega_f) \ge 2\rho_1 r_m$) starts in $\operatorname{int}(E_{c_1}'^{(m)})$, ends in $\operatorname{int}(E_{c_2}'^{(m)})$, meets no other chamber by **Step 1(b)**, and crosses $\Sigma'^{(m)}$ transversely strictly from $c_1$ to $c_2$ at **one and only one point**.

2. **Region $Y$ (Triple Curves on $I_{\rho_1 r_m}(\Sigma_Y^*) \setminus I_{\tau_T r_m}(\Sigma_T^*)$):**
   Fix any $y^* \in \Sigma_Y^*$ on an edge $e^*$ (separating $\mathcal{C}(e^*) = \{c_1, c_2, c_3\}$) with $\operatorname{dist}_{\mathbb{T}^3}(y^*, \Sigma_T^*) \ge \frac{1}{2}\tau_T r_m$. By **Step 1(b)**, only $\{E_{c_1}'^{(m)}, E_{c_2}'^{(m)}, E_{c_3}'^{(m)}\}$ intersect $B_{4\rho_0 r_m}(y^*)$, so $\Sigma_T'^{(m)} \cap B_{4\rho_0 r_m}(y^*) = \emptyset$.
   - *Existence of a $Y$-point $x_y \in \Sigma_Y'^{(m)} \cap B_{4\rho_1 r_m}(y^*)$ by $\mathbb{Z}_2$ separation (avoiding Sard's theorem on $C^{1,\tilde{\alpha}}$):*
     If $B := B_{4\rho_1 r_m}(y^*) \subset B_{4\rho_0 r_m}(y^*)$ contained no $Y$-points, every connected component $S$ of $\Sigma'^{(m)} \cap B = \Sigma_{\mathrm{reg}}'^{(m)} \cap B$ would be a properly embedded $C^1$ surface in $B$, separating $B$ ($H^1(B; \mathbb{Z}_2) = 0$) and carrying a single chamber pair (`Leonardi–Maggi 2017`, `Theorem 1.1`, statement at line 249, proof Step 1 at line 507 of `ICP2_submit.tex`); yet the circle $\partial D := (y^* + \tau_{e^*}(y^*)^\perp) \cap \partial B_{2\rho_1 r_m}(y^*) \Subset B$ lies strictly in Region $P$ and chamber interiors, crossing $\Sigma'^{(m)}$ transversely at **exactly three points** $p_{12}, p_{23}, p_{31}$ (pairs $\{c_1, c_2\}, \{c_2, c_3\}, \{c_3, c_1\}$), so the component $S \ni p_{12}$ satisfies $S \cap \partial D = \{p_{12}\}$ — an odd ($1$) transverse intersection number with a closed loop in $B$, impossible.
   - *Edge recentering at $y^{**} \in e^*$ and sub-ball $C^{1,\tilde{\alpha}}$ $Y$-chart:* Pick $x_y \in \Sigma_Y'^{(m)} \cap B_{4\rho_1 r_m}(y^*)$, so $x_y \in \partial E_{c_1}'^{(m)} \cap \partial E_{c_2}'^{(m)} \cap \partial E_{c_3}'^{(m)}$ lies within $\hat{h}_m$ of each of $C_{c_1}^*, C_{c_2}^*, C_{c_3}^*$ by **Step 1(b)**. Let $y^{**} \in \overline{e^*}$ be a nearest point to $x_y$: then $|y^{**} - y^*|_2 < 8\rho_1 r_m < \frac{1}{4}\tau_Y r_m \ll \frac{1}{8}\tau_T r_m$, so $y^{**}$ is interior to $e^*$ with $\operatorname{dist}_{\mathbb{T}^3}(y^{**}, \Sigma_T^*) > \frac{1}{4}\tau_T r_m$ and $(x_y - y^{**}) \perp \tau_{e^*}(y^{**})$, where transversality of the three $120^\circ$ wedges ($\max_a\operatorname{dist}(w, W_a) \ge \frac{\sqrt{3}}{2}|w|_2$) minus $O((\tau_T r_m)^{\beta - 1}|x_y - y^{**}|_2^2)$ curvature deviation yields $|x_y - y^{**}|_2 \le 2\hat{h}_m \ll \tau_Y r_m$. Applying **Lemma L3(2)** centered at $y^{**}$ at scale $\rho = \tau_Y r_m$ gives $s_* \in (\tau_Y r_m, 2\tau_Y r_m)$ and $r_{x_y} := s_* - |x_y - y^{**}|_2 \in (\frac{3}{4}\tau_Y r_m, 2\tau_Y r_m)$ verifying `Theorem A(b)` at $(x_y, r_{x_y}, T_{y^{**}}\Sigma^*)$ with excess $\le \eta_*$. Because $\rho_1 = \frac{\delta_{\mathrm{ch}}}{32 C_0^2}\tau_Y < \frac{\tau_Y}{32 C_0}$, the sub-ball radius satisfies
     $$
     \frac{\delta_{\mathrm{ch}}\,r_{x_y}}{C_0^2} > \frac{3\,\delta_{\mathrm{ch}}\,\tau_Y r_m}{4 C_0^2} = 24\,\rho_1 r_m > 6\,\rho_1 r_m > 2\,\rho_1 r_m + |x_y - y^*|_2,
     $$
     so the sub-ball $C^{1,\tilde{\alpha}}$ $Y$-chart covers $B_{2\rho_1 r_m}(y^*)$ with uniform directional bounds $\le 0.0081 < 0.01 < \frac{1}{60}$ on the $Y$-arc and all three sheets.

3. **Region $T$ ($K_4$ Vertex Balls $B_{2\tau_T r_m}(v^*)$ Around All 46 Vertices $v^* \in \Sigma_T^*$):**
   Fix any $v^* \in \Sigma_T^*$ (incident edges $e_1^*, \dots, e_4^*$, chambers $\mathcal{C}(v^*)$). By **Step 1(b)**, only $\{E_c'^{(m)} : c \in \mathcal{C}(v^*)\}$ intersect $B_{4 R_T r_m}(v^*)$. On $\partial B_{\tau_T r_m}(v^*)$, Regions $P$ and $Y$ show $\Sigma_Y'^{(m)} \cap \partial B_{\tau_T r_m}(v^*) = \{q_1, q_2, q_3, q_4\}$ transversely separating the four distinct chamber triples $\mathcal{C}(e_1^*), \dots, \mathcal{C}(e_4^*)$. By `Theorem 1.1` Steps 3–4 (`ICP2_submit.tex`, lines 528–559), the maximal connected $Y$-curve $\gamma_1'$ through $q_1$ carries the constant triple $\mathcal{C}(e_1^*)$ along $\operatorname{int}(\gamma_1')$ and satisfies $\partial\gamma_1' \subset \Sigma_T'^{(m)}$, so $\gamma_1' \cap \overline{B_{\tau_T r_m}(v^*)}$ cannot exit at $q_2, q_3, q_4$ or re-exit at $q_1$; by compact 1-manifold boundary parity, its other endpoint is an interior vertex $x_v \in \Sigma_T'^{(m)} \cap B_{\tau_T r_m}(v^*)$ ($\theta_{\Sigma'^{(m)}}(x_v) = \theta_T(0)$) satisfying $|x_v - v^*|_2 \le C_V\hat{h}_m \ll \tau_T r_m$ by **Step 1(b)**. Applying **Lemma L3(2)** at $(v^*, R_T r_m)$ gives $r_{x_v} > \frac{3}{4} R_T r_m$; since $\tau_T = \frac{\delta_{\mathrm{ch}}}{4 C_0^2} R_T$, the sub-ball radius satisfies $\frac{\delta_{\mathrm{ch}}\,r_{x_v}}{C_0^2} > \frac{3\delta_{\mathrm{ch}}}{4 C_0^2} R_T r_m = 3\tau_T r_m > 2\tau_T r_m + |x_v - v^*|_2$, so the sub-ball $C^{1,\tilde{\alpha}}$ $K_4$-chart covers $B_{2\tau_T r_m}(v^*)$, contains the **unique** $K_4$ vertex $v_m := x_v$ in $B_{2\tau_T r_m}(v^*)$ (as $\widetilde{\Phi}_v^{-1}(\Sigma_T'^{(m)} \cap B_{2\tau_T r_m}(v^*)) = \{0\}$, eliminating all $T_1/T_2$ splittings), and enforces the uniform directional bound $\le 0.0081 < 0.01 < \frac{1}{60}$ across all four $Y$-arcs and six face sectors.

#### Step 3: Intrinsic Chamber-Core Gluing, Short-Fibre McShane Capture & Global Jordan-Disk Homeomorphisms

Across all $T$-, $Y$-, and $P$-sub-ball charts and their overlaps, **Step 1(a)–(b)** identifies every regular sheet intrinsically as $\Sigma_{\mathrm{reg}}'^{(m)} \cap \partial E_{c_1}'^{(m)} \cap \partial E_{c_2}'^{(m)}$ (oriented from $E_{c_1}'^{(m)}$ to $E_{c_2}'^{(m)}$) and every triple arc intrinsically as $\Sigma_Y'^{(m)} \cap \bigcap_{\ell=1}^3 \partial E_{c_\ell}'^{(m)}$, eliminating any branch mismatch:
1. **Unique `46` $K_4$ vertices & global single-valued fixed-chord edge graphs:** Because Regions $P$ and $Y$ contain zero $T$-points and each of the $46$ balls $B_{2\tau_T r_m}(v^*)$ contains a unique $v_m \in \Sigma_T'^{(m)}$, $\#\Sigma_T'^{(m)} = 46$ with $\max_{v^*} d_{\mathbb{T}^3}(v_m, v^*) \le C_V\hat{h}_m$. Along each reference edge $e^*$ ($v_-^* \to v_+^*$, triple $\mathcal{C}(e^*)$), the uniform sub-ball $C^1$ directional bound ($< 0.01$) and `Gate S22-B2` ($\inf_{x^*\in\overline{e^*}}\tau_{e^*}(x^*)\cdot\mathbf{u}_e \ge c_{\mathrm{edge}} \ge 0.936023$), we have
   $$
   \tau_{e_m}(p) \cdot \mathbf{u}_e \ge 0.936023 - 0.01 = 0.926023 > 0.92 > 0 \qquad \forall\, p \in \overline{e_m} := \Sigma'^{(m)} \cap I_{2\rho_1 r_m}(e^*) \cap \bigcap_{c\in\mathcal{C}(e^*)}\partial E_c'^{(m)}.
   $$
   Strict monotonicity of $(p - v_{-,m})\cdot\mathbf{u}_e$ rules out closed $S^1$ loops in $\overline{e_m}$, and unique ray incidence in the endpoint $T$-charts forces $\overline{e_m}$ to be a single connected $C^{1,\tilde{\alpha}}$ arc from $v_{-,m}$ to $v_{+,m}$, represented globally as a single-valued $C^{1,\tilde{\alpha}}$ chord graph $\Gamma_{e,m} : [0, L_{e,\mathrm{chord},m}] \to \overline{e_m}$ ($\|\Gamma_{e,m}'\|_{C^0} \le 1/0.92 < 1.1$). Patching chart pairs at cutoff $c_{\mathrm{cov}} := \frac{1}{2}\rho_1 = \frac{\delta_{\mathrm{ch}}}{64 C_0^2}\tau_Y$ ($\le C_1 r_m^{-\tilde{\alpha}} |\sigma_1 - \sigma_2|^{\tilde{\alpha}}$ within a single $T$- or $Y$-sub-ball of radius $\ge 2\rho_1 r_m$, and $\le 2.2(c_{\mathrm{cov}} r_m)^{-\tilde{\alpha}} |\sigma_1 - \sigma_2|^{\tilde{\alpha}}$ beyond) and reparameterizing via $\gamma_{e,m}(s) := \Gamma_{e,m}\!\big((L_{e,\mathrm{chord},m}/L_{e,\mathrm{chord}}^*)\sigma_e^*(s)\big)$ ($\sigma_e^*(s) := (\gamma_e^*(s) - v_-^*)\cdot\mathbf{u}_e \in C^{1,\beta}([0, L_e^*])$, $\beta \ge \tilde{\alpha}$) yields $\|\gamma_{e,m} - \gamma_e^*\|_{C^0([0, L_e^*])} \le C_{\mathrm{gr}} m^{-5/3}$ and $[\gamma_{e,m}']_{C^{0,\tilde{\alpha}}([0, L_e^*])} \le C_{\mathrm{gr}} m^{\tilde{\alpha}}$.
2. **Short-fibre McShane capture & global Jordan-disk face homeomorphisms $u_{f,m}$ on $\overline{D_{f,m}} := \overline{\Omega_f(\Sigma'^{(m)})} \subset P_f$:**
   For each reference face $f^*$ ($c_1 = c_{\mathrm{out}}(f)$, $c_2 = c_{\mathrm{in}}(f)$, $k_f \in \{5, 6\}$ cyclic boundary edges), define $f_m := \{p \in \Sigma_{\mathrm{reg}}'^{(m)} \cap \partial E_{c_1}'^{(m)} \cap \partial E_{c_2}'^{(m)} : \operatorname{dist}_{\mathbb{T}^3}(p, f^*) < \frac{1}{4} d_{\mathrm{vf,noninc}}\}$. In the $Y$-charts along $\partial f^*$ and $T$-charts at $\mathcal{V}(f)$, $\overline{f_m}$ occupies the unique $\{c_1, c_2\}$ sector, so its topological boundary $\partial\overline{f_m} := \overline{f_m}\setminus f_m = \bigcup_{e^*\subset\partial f^*}\overline{e_m}$ is **a single simple closed curve** isomorphic to $\mathbb{S}^1$ (concatenating the $k_f$ arcs $\overline{e_m}$ at the $k_f$ distinct vertices $\{v_m\}_{v^*\in\mathcal{V}(f)}$). Lifting $\overline{f^*}$ and $\overline{f_m}$ to $\mathbb{R}^3$, quasiconvexity of the $C^{1,\beta}$ polygon $\overline{\Omega}_f \subset P_f$ and $\|\nabla u_f^*\|_{L^\infty(\overline{\Omega}_f)} \le 0.17159106$ make $u_f^*$ globally $L_f$-Lipschitz on $\overline{\Omega}_f$; let $\widetilde{u}_f^* : P_f \to \mathbb{R}$ be its McShane $L_f$-Lipschitz extension ($\widetilde{u}_f^*|_{\overline{\Omega}_f} \equiv u_f^*$). By **Step 1(b)**, every $p = y + z\mathbf{n}_f \in \overline{f_m} \subset \partial E_{c_1}'^{(m)} \cap \partial E_{c_2}'^{(m)}$ ($y = \Pi_{P_f}(p)$) lies within $\hat{h}_m$ of both closed reference chambers $\overline{C_{c_1}^*}$ and $\overline{C_{c_2}^*}$ and within $\frac{1}{4} d_{\mathrm{vf,noninc}}$ of their common face $f^*$. By transversality of the reference chambers ($K = 1$ at a plane $P$, $K = 2/\sqrt{3}$ at a $120^\circ$ triple line $Y$, and $K = \sqrt{3/2}$ at a tetrahedral vertex $T$, so $K \le \sqrt{3/2}\,(1 + o(1)) < 2$ for all large $m$), $p$ lies within $2\hat{h}_m$ of some $p^* = y^* + u_f^*(y^*)\mathbf{n}_f \in \overline{f^*}$, whence $|z - \widetilde{u}_f^*(y)| \le |z - u_f^*(y^*)| + L_f|y^* - y|_2 \le 2(1 + L_f)\hat{h}_m$. Consequently, any $p, q \in \overline{f_m}$ with $\Pi_{P_f}(p) = \Pi_{P_f}(q) = y$ satisfy $q - p = ((q - p)\cdot\mathbf{n}_f)\mathbf{n}_f$ and the short-fibre bound
   $$
   |q - p|_2 \le 4(1 + L_f)\,\hat{h}_m \ll c_{\mathrm{cov}}'\, r_m \ll 24\,\rho_1 r_m,
   $$
   capturing both $p = \widetilde{\Phi}(z_p)$ and $q = \widetilde{\Phi}(z_q)$ inside **one** sub-ball chart ($P$, $Y$, or $T$, including the $24\,\rho_1 r_m$ $Y$-sub-ball) and, by identical $\{c_1, c_2\}$ chamber label, inside **one** closed planar $\{c_1, c_2\}$ sheet region $\overline{S_{c_1 c_2}} \subset X$ of the model cone, which is convex in all three chart types (the whole plane for $P$, a closed half-plane for $Y$, and a closed planar sector of opening $\arccos(-1/3) \approx 109.47^\circ < \pi$ for $T$). Along the sector-contained curve $\alpha(t) := \widetilde{\Phi}((1 - t)z_p + t z_q) \subset \overline{f_m}$ ($t \in [0, 1]$), $\|E\|_{\mathrm{op}} \le 10^{-3}$ gives $|\alpha'(t)|_2 < 1.01|q - p|_2$, while $\alpha'(t) \perp \nu_{f_m}(\alpha(t))$ and $\nu_{f_m}\cdot\mathbf{n}_f > 0.9855 - 0.01 = 0.9755$ ($|\mathbf{n}_f - (\nu_{f_m}\cdot\mathbf{n}_f)\nu_{f_m}|_2 < 0.223$) yield $|(q - p)\cdot\mathbf{n}_f| \le 0.23|q - p|_2$, forcing $p = q$. Thus $\Pi_{P_f}$ is injective on compact $\overline{f_m}$ (a topological embedding), mapping $\partial\overline{f_m} \cong \mathbb{S}^1$ homeomorphically onto a simple closed curve $\partial D_{f,m} \subset P_f$ bounding a unique bounded Jordan disk $D_{f,m} \subset P_f$. Because $\Pi_{P_f}(f_m)$ is open in $P_f$ ($\nu_{f_m}\cdot\mathbf{n}_f > 0.975$), disjoint from $\partial D_{f,m}$ (by injectivity), relatively closed in $P_f \setminus \partial D_{f,m}$ (by compactness of $\overline{f_m}$), bounded, and hits interior core points $y_{\mathrm{int}} \in D_{f,m}$ by Region $P$, connectedness of $D_{f,m}$ gives $\Pi_{P_f}(f_m) = D_{f,m}$ (ruling out annuli and handles). Therefore $\Pi_{P_f} : \overline{f_m} \to \overline{D_{f,m}} =: \overline{\Omega_f(\Sigma'^{(m)})}$ is a global homeomorphism representing $\overline{f_m}$ as the graph of $u_{f,m} \in C^{1,\tilde{\alpha}}(\overline{D_{f,m}})$ ($\|\nabla u_{f,m}\|_{C^0} \le 0.25$), and comparing against $u_{f,\mathbf{v}_m}^*$ across the cutoff $c_{\mathrm{cov}}' r_m = \frac{\delta_{\mathrm{ch}}}{8 C_0^2}\tau_P r_m$ yields $\|u_{f,m} - u_{f,\mathbf{v}_m}^*\|_{C^0} \le C_{\mathrm{gr}} m^{-5/3}$ and $[\nabla u_{f,m}]_{C^{0,\tilde{\alpha}}} \le C_{\mathrm{gr}} m^{\tilde{\alpha}}$. $\blacksquare$

---

## 6. `Lemma L5`: Uniform Interior-Cone $C^{1,\alpha_*}$ Interpolation & Finite-Slope Linear Floor

> **Lemma L5 (Uniform Interior-Cone $C^{1,\alpha_*}$ Interpolation & Linear-Slope Dichotomy Floor).**
> 1. **Uniform Entry into $\mathcal{C}_{\delta_0, \alpha_*}(\Sigma^*)$:** *With $\alpha_* = \min(\tilde{\alpha}/6, 1/2) = \tilde{\alpha}/6 \in (0, \alpha_{\max})$ and $\mathcal{E}'^{(m)} = \mathcal{E}^{(m)} - a_m$ as in **Lemma L4**, there exists $C_{\mathrm{int}} > 0$ depending only on $\Sigma^*$ such that for all $m \ge m_2$:*
>    $$
>    \max_{f\in\{1,\dots,54\}} \|u_{f,m} - u_{f,\mathbf{v}_m}^*\|_{C^{1,\alpha_*}(\overline{\Omega_f(\Sigma'^{(m)})})} + \max_{e\in\{1,\dots,92\}} \|\gamma_{e,m} - \gamma_e^*\|_{C^{1,\alpha_*}([0, L_e^*])} \le C_{\mathrm{int}}\, m^{\frac{\tilde{\alpha}(3\tilde{\alpha} - 7)}{18(1 + \tilde{\alpha})}} \longrightarrow 0 \quad (m \to \infty).
>    $$
>    *Consequently, $\mathcal{E}'^{(m)} \in \mathcal{C}_{\delta_0, \alpha_*}(\Sigma^*)$ for all sufficiently large $m$.*
> 2. **Finite-Slope Linear Perimeter Floor on $\{D(\mathcal{E}) \le \varepsilon_1\}$:** *With $\varepsilon_1 > 0$ as in **Lemma L2(2)**, there exists a finite integer $m_* \ge m_2$ depending only on $\Sigma^*$ such that*
>    $$
>    P(\mathcal{E}; \mathbb{T}^3) \ge P(\mathcal{E}^*; \mathbb{T}^3) - m_*\, D(\mathcal{E}) \qquad \forall\, \mathcal{E} \in \mathcal{A}_{\mathrm{eq}}(\mathbb{T}^3) \text{ with } D(\mathcal{E}) \le \varepsilon_1.
>    $$

### Proof of Lemma L5

**(1) Uniform $m$-independent macro interior-cone property (two-face Plateau cross-product projected tangent rotation) and $C^0 \cap C^{1,\tilde{\alpha}} \hookrightarrow C^{1,\alpha_*}$ interpolation.**
We first prove explicitly that for all $m \ge m_2$ (enlarging $m_2$ once so $\max_{v^*}|y_{v_m} - y_{v^*}|_2 + \max_e d_H(\overline{e_m}, \overline{e^*}) < 10^{-4} r_0$, whence $d_H(\Pi_{P_f}(\overline{e_m}), \Pi_{P_f}(\overline{e^*})) < 10^{-4} r_0$), the closed Jordan domains $D_{f,m} := \overline{\Omega_f(\Sigma'^{(m)})} \subset P_f$ satisfy a **uniform $m$-independent macro interior-cone condition** with **full opening angle** $\theta_{\mathrm{cone}} = \frac{\pi}{3}$ (half-angle $\frac{\pi}{6} = 30^\circ$, so the bounding unit rays $\mathbf{e}_1(z), \mathbf{e}_2(z) \in \mathbb{S}^1$ satisfy $|\det[\mathbf{e}_1(z), \mathbf{e}_2(z)]| = \sin(\pi/3) = \frac{\sqrt{3}}{2} > \frac{1}{2}$) and fixed macro height $\rho_{\mathrm{cone}} := \frac{1}{4} r_0 = 0.00375$ ($r_0 = 0.015$, where $4 r_0 = 0.060$ is tiny compared with the certified minimum edge length $\ge 0.293$ and planar non-incident corner-to-edge clearance $d_{\mathrm{ve,noninc}} \ge 0.31854160$, `Gate S22-B3`):
- Set $c_\Pi := (1 + 0.17159106^2)^{-1/2} > 0.9855$. Because $\|\nabla u_f^*\|_{L^\infty(\overline{\Omega}_f)} \le 0.17159106$ (`Gate S22-B4`) implies $|\Pi_{P_f}(\tau_{e^*})|_2 \ge c_\Pi > 0.9855$, for every $p \in \overline{e_m}$ and nearest $p^* \in \overline{e^*}$ ($|p - p^*|_2 < 10^{-4} r_0$), **Lemma L4** Step 2 ($|\tau_{e_m}(p) - \tau_{e^*}(p^*)|_2 \le 0.0081 < 0.01$) bounds the angle between the unit planar tangent $\hat{t}_{e,m}(p)$ of $\Pi_{P_f}(\overline{e_m})$ and $\hat{t}_{e^*}(p^*)$ of $\Pi_{P_f}(\overline{e^*})$ by $\le \arcsin(0.01 / c_\Pi) < 0.011\text{ rad}$ ($< 0.6^\circ$, with $|\hat{t}_{e,m}(p) - \hat{t}_{e^*}(p^*)|_2 < 0.021\text{ rad} < 1.3^\circ$).
- Along any unit-speed reference triple curve $\gamma_{e^*} : [0, L_{e^*}] \to \overline{e^*} = \overline{f_1^*}\cap\overline{f_2^*}$ ($f_1 = f$ and $f_2$ a second incident face), exact $120^\circ$ Plateau balance gives $\tau_{e^*}(s) = \pm\frac{2}{\sqrt{3}}\big(\nu_{f_1}^*(\gamma_{e^*}(s)) \times \nu_{f_2}^*(\gamma_{e^*}(s))\big)$. Writing $y_j(s) := \Pi_{P_{f_j}}(\gamma_{e^*}(s))$, because the graph-normal map $G(p) := (\mathbf{n}_{f_j} - p)(1 + |p|_2^2)^{-1/2}$ satisfies $|DG(p)[\delta p]|_2 \le (1 + |p|_2^2)^{-1/2}|\delta p|_2 \le |\delta p|_2$ and $|y_j'(s)|_2 = |\Pi_{P_{f_j}}(\tau_{e^*}(s))|_2 \le 1$, we have $|\partial_s\nu_{f_j}^*(s)|_2 \le \|D^2 u_{f_j}^*(y_j(s))\|_F$ (with $D^2 u_{F_3}^* \equiv 0$ on planar faces), so
  $$
  \big|\tau_{e^*}'(s)\big|_2 \le \frac{2}{\sqrt{3}}\Big(\|D^2 u_{f_1}^*(y_1(s))\|_F + \|D^2 u_{f_2}^*(y_2(s))\|_F\Big), \qquad \big|\hat{t}_{e^*}'(s)\big|_2 \le \frac{|\tau_{e^*}'(s)|_2}{|\Pi_{P_f}(\tau_{e^*}(s))|_2} \le \frac{|\tau_{e^*}'(s)|_2}{c_\Pi}.
  $$
  Along $\gamma_{e^*} : [0, L_{e^*}] \to \overline{e^*} \subset \overline{f_j^*}$, for every $0 \le s_1 \le s_2 \le L_{e^*}$, $\tau_{e^*}\cdot\mathbf{u}_e \ge c_{\mathrm{edge}} \ge 0.93602386$ (`Gate S22-B2`) gives $|\gamma_{e^*}(s_2) - \gamma_{e^*}(s_1)|_2 \ge c_{\mathrm{edge}}(s_2 - s_1)$, while integrating along $y_j([s_1, s_2]) \subset \overline{\Omega_{f_j}}$ ($u_{f_j}^* \in C^1(\overline{\Omega_{f_j}})$, $\|\nabla u_{f_j}^*\|_{L^\infty(\overline{\Omega_{f_j}})} \le M_{\mathrm{slope}} := 0.17159106$, $|y_j'(s)|_2 \le 1$) gives $|u_{f_j}^*(y_j(s_2)) - u_{f_j}^*(y_j(s_1))| = \big|\int_{s_1}^{s_2}\nabla u_{f_j}^*(y_j(s))\cdot y_j'(s)\,ds\big| \le M_{\mathrm{slope}}(s_2 - s_1)$. By the orthogonal decomposition $\gamma_{e^*}(s_2) - \gamma_{e^*}(s_1) = (y_j(s_2) - y_j(s_1)) + (u_{f_j}^*(y_j(s_2)) - u_{f_j}^*(y_j(s_1)))\mathbf{n}_{f_j}$, every $s_1, s_2 \in [0, L_{e^*}]$ unconditionally satisfies
  $$
  |y_j(s_2) - y_j(s_1)|_2 \ge c_{\mathrm{proj}}|s_2 - s_1|, \qquad c_{\mathrm{proj}} := \sqrt{c_{\mathrm{edge}}^2 - M_{\mathrm{slope}}^2} > 0.9201,
  $$
  and hence $r_{2\mathrm{D},j}(s) \ge c_{\mathrm{proj}}\min(s, L_{e^*} - s)$. Since $r_{2\mathrm{D}}^{0.36}\|D^2 u_{f_j}^*\|_F \le M_{0.36}^* \le 0.26997055$ on $\{r_{2\mathrm{D}} \le R_0\}$ ($R_0 = 0.14$, `S21` Theorem 20A) and $\|D^2 u_{f_j}^*\|_F < 0.46 < M_{0.36}^*\,R_0^{-0.36}$ on $\{r_{2\mathrm{D}} \ge R_0\}$ (with non-incident corners at planar distance $\ge 0.31854160 > R_0$), we have $\|D^2 u_{f_j}^*(y_j(s))\|_F \le M_{0.36}^*\min(c_{\mathrm{proj}}\min(s, L_{e^*} - s), R_0)^{-0.36}$ everywhere on $[0, L_{e^*}]$. Decreasing rearrangement over any arclength sub-interval $[s_1, s_2] \subset [0, L_{e^*}]$ of length $s_2 - s_1 \le \Delta s_{\max} := c_{\mathrm{proj}}^{-1}(1.2502\,r_0) < 0.0204 < \min(R_0, L_{e^*}/2)$ (so $c_{\mathrm{proj}}\Delta s_{\max} = 1.2502\,r_0 < R_0$) bounds the rotation of $\hat{t}_{e^*}$ by
  $$
  \int_{s_1}^{s_2}\big|\hat{t}_{e^*}'(s)\big|_2\,ds \le \frac{4 M_{0.36}^*}{\sqrt{3}\,c_\Pi}\int_0^{\Delta s_{\max}}(c_{\mathrm{proj}}\,s)^{-0.36}\,ds = \frac{4 M_{0.36}^*\,(\Delta s_{\max})^{0.64}}{0.64\sqrt{3}\,c_\Pi\,c_{\mathrm{proj}}^{0.36}} < 0.085\text{ rad} < 4.9^\circ.
  $$
- Three planar cases cover every $z \in D_{f,m}$:
  1. *Corner neighborhood ($z \in D_{f,m} \cap B_{P_f}(y_{v_m}, \frac{3}{4}r_0)$):* Since $2r_0 \ll \min(0.293, 0.31854160)$, $B_{P_f}(y_{v_m}, \frac{5}{4}r_0)$ meets $\partial D_{f,m}$ exclusively in the two arcs incident to $y_{v_m}$, and any paired reference point $p^* = \gamma_{e^*}(s)$ satisfies $|\Pi_{P_f}(p^*) - y_{v^*}|_2 < 1.2502\,r_0$, whence $s \le \Delta s_{\max}$. In orthonormal coordinates $(u_1, u_2)$ centered at $y_{v_m}$ with $+u_1$ along the inward angle bisector $\mathbf{b}_v$ of the reference corner $y_{v^*}$ (where $\omega_{f,v^*} \in [108.68^\circ, 109.61^\circ]$ by `Gate S22-B1`, so $\frac{1}{2}\omega_{f,v^*} \in [54.34^\circ, 54.81^\circ]$), both arcs deviate by $< 4.9^\circ + 1.3^\circ = 6.2^\circ$ from their reference corner rays (forming angles in $(48.1^\circ, 61.1^\circ) \subset (30^\circ, 90^\circ)$ with $+u_1$), so $D_{f,m} \cap B_{P_f}(y_{v_m}, \frac{5}{4}r_0) = \{u_1 \ge 0,\, \eta_-(u_1) \le u_2 \le \eta_+(u_1)\}$ with $\eta_\pm(0) = 0$ and $\pm\eta_\pm'(u_1) \ge \tan(48.1^\circ) > 1.11 > 1 > \tan(\pi/6) = 1/\sqrt{3}$. Hence the closed sector at $z$ with axis $+\mathbf{b}_v$, full opening $\frac{\pi}{3}$ (half-angle $\frac{\pi}{6}$), and radius $\rho_{\mathrm{cone}} = r_0/4$ stays inside $B_{P_f}(y_{v_m}, r_0) \cap D_{f,m}$ (with lateral clearance $> \sin(18.1^\circ)\,t > 0.31\,t > 0$).
  2. *Edge collar away from corners ($\operatorname{dist}(z, \partial D_{f,m}) < r_0/4$ and $\min_v|z - y_{v_m}|_2 \ge \frac{3}{4}r_0$):* Let $q \in \partial D_{f,m}$ be a nearest boundary point to $z$ ($|z - q|_2 < r_0/4$, $\min_v|q - y_{v_m}|_2 > r_0/2$). Any two points of $\overline{e_m}$ projecting into $B_{P_f}(q, r_0/2)$ have paired reference points satisfying $|\Pi_{P_f}(p_1^*) - \Pi_{P_f}(p_2^*)|_2 < 1.0002\,r_0$, hence $|s_1 - s_2| < c_{\mathrm{proj}}^{-1}(1.0002\,r_0) < \Delta s_{\max}$. In orthonormal coordinates $(v_1, v_2)$ at $q$ with $+v_2$ along the inward normal $\mathbf{n}_{\mathrm{in}}^*(q^*)$ at a nearest $q^* \in \Pi_{P_f}(e^*)$, $D_{f,m} \cap B_{P_f}(q, r_0/2) = \{v_2 \ge \eta(v_1)\} \cap B_{P_f}(q, r_0/2)$ with $|\eta'(v_1)| \le \tan(6.2^\circ) < 0.11 < 1/\sqrt{3} = \tan(\pi/6)$, so the sector at $z$ with axis $+\mathbf{n}_{\mathrm{in}}^*(q^*)$, full opening $\frac{\pi}{3}$, and radius $\rho_{\mathrm{cone}} = r_0/4$ lies entirely inside $D_{f,m} \cap B_{P_f}(q, r_0/2)$.
  3. *Interior ($\operatorname{dist}(z, \partial D_{f,m}) \ge r_0/4$):* The full closed disk $\overline{B_{P_f}(z, r_0/4)}$ lies inside $D_{f,m}$.
  In all three cases, $[z, z + \rho_{\mathrm{cone}}\mathbf{e}_i(z)] \subset D_{f,m}$ ($i = 1, 2$) with $|\det[\mathbf{e}_1(z), \mathbf{e}_2(z)]| = \frac{\sqrt{3}}{2} > \frac{1}{2}$.

Now set $w_{f,m} := u_{f,m} - u_{f,\mathbf{v}_m}^* \in C^{1,\tilde{\alpha}}(D_{f,m})$ (recall from `S22` §2 that $u_{f,\mathbf{v}_m}^* \in C^{1,\beta}(P_f)$ has uniformly bounded norm $\|u_{f,\mathbf{v}_m}^*\|_{C^{1,\beta}(P_f)} \le C_*$ independent of $m$ for $\max_{v^*}|v_m - v^*|_2 \le r_0/4$, and $\tilde{\alpha} \le \beta$, so $[\nabla u_{f,\mathbf{v}_m}^*]_{C^{0,\tilde{\alpha}}(D_{f,m})} \le C_*'$). By **Lemma L4(3)**,
$$
M_{0,m} := \|w_{f,m}\|_{C^0(D_{f,m})} \le C_{\mathrm{gr}}\, m^{-5/3}, \qquad K_m := [\nabla w_{f,m}]_{C^{0,\tilde{\alpha}}(D_{f,m})} \le C_{\mathrm{gr}}\, m^{\tilde{\alpha}} + C_*' \le C_1\, m^{\tilde{\alpha}}.
$$
- *Step 1a ($C^0 \cap C^{1,\tilde{\alpha}} \to C^1$ via the uniform interior cone):* For any $z \in D_{f,m}$, $i \in \{1, 2\}$, and $\ell \in (0, \rho_{\mathrm{cone}}]$, the Fundamental Theorem of Calculus along $[z, z + \ell\mathbf{e}_i(z)] \subset D_{f,m}$ gives
  $$
  w_{f,m}(z + \ell\mathbf{e}_i(z)) - w_{f,m}(z) = \ell\,\nabla w_{f,m}(z)\cdot\mathbf{e}_i(z) + \int_0^\ell \Big(\nabla w_{f,m}(z + t\mathbf{e}_i(z)) - \nabla w_{f,m}(z)\Big)\cdot\mathbf{e}_i(z)\,dt,
  $$
  whence $|\nabla w_{f,m}(z)\cdot\mathbf{e}_i(z)| \le \frac{2 M_{0,m}}{\ell} + \frac{K_m}{1 + \tilde{\alpha}}\ell^{\tilde{\alpha}}$. Inverting the basis $\{\mathbf{e}_1(z), \mathbf{e}_2(z)\}$ ($|\det| \ge \frac{1}{2} \implies \|[\mathbf{e}_1, \mathbf{e}_2]^{-1}\|_{\mathrm{op}} \le 2\sqrt{2} \le 3$) yields $\|\nabla w_{f,m}\|_{C^0(D_{f,m})} \le 6\big(\frac{M_{0,m}}{\ell} + K_m\ell^{\tilde{\alpha}}\big)$ for all $\ell \in (0, \rho_{\mathrm{cone}}]$. Choosing $\ell_m := \min\!\big(\rho_{\mathrm{cone}},\, (m^{-5/3} / m^{\tilde{\alpha}})^{\frac{1}{1+\tilde{\alpha}}}\big)$ — which equals $m^{-\frac{5 + 3\tilde{\alpha}}{3(1+\tilde{\alpha})}} \le \rho_{\mathrm{cone}}$ for all $m \ge m_3 \ge m_2$ — gives
  $$
  \|\nabla w_{f,m}\|_{C^0(D_{f,m})} \le C_2\,\big(m^{-5/3}\big)^{\frac{\tilde{\alpha}}{1+\tilde{\alpha}}}\big(m^{\tilde{\alpha}}\big)^{\frac{1}{1+\tilde{\alpha}}} = C_2\, m^{\frac{-\frac{5}{3}\tilde{\alpha} + \tilde{\alpha}}{1 + \tilde{\alpha}}} = C_2\, m^{-\frac{2\tilde{\alpha}}{3(1 + \tilde{\alpha})}}.
  $$
- *Step 1b ($C^1 \cap C^{1,\tilde{\alpha}} \to C^{1,\alpha_*}$ seminorm log-convexity):* Since $\alpha_* = \frac{\tilde{\alpha}}{6}$ ($\frac{\alpha_*}{\tilde{\alpha}} = \frac{1}{6}$), for every pair $z_1 \neq z_2 \in D_{f,m}$,
  $$
  \begin{aligned}
  \frac{|\nabla w_{f,m}(z_1) - \nabla w_{f,m}(z_2)|_2}{|z_1 - z_2|_2^{\alpha_*}}
  &= \big|\nabla w_{f,m}(z_1) - \nabla w_{f,m}(z_2)\big|_2^{5/6} \left(\frac{|\nabla w_{f,m}(z_1) - \nabla w_{f,m}(z_2)|_2}{|z_1 - z_2|_2^{\tilde{\alpha}}}\right)^{\!1/6} \\
  &\le \big(2 C_2\, m^{-\frac{2\tilde{\alpha}}{3(1+\tilde{\alpha})}}\big)^{5/6} \big(C_1\, m^{\tilde{\alpha}}\big)^{1/6}
  = C_3\, m^{\frac{-10\tilde{\alpha} + 3\tilde{\alpha}(1 + \tilde{\alpha})}{18(1 + \tilde{\alpha})}}
  = C_3\, m^{\frac{\tilde{\alpha}(3\tilde{\alpha} - 7)}{18(1 + \tilde{\alpha})}}.
  \end{aligned}
  $$
  Because $0 < \tilde{\alpha} \le \beta < 1$, we have $3\tilde{\alpha} - 7 < -4 < 0$, so the exponent $\frac{\tilde{\alpha}(3\tilde{\alpha} - 7)}{18(1 + \tilde{\alpha})} < -\frac{\tilde{\alpha}}{9} < 0$ is strictly negative! Identical 1D interpolation on the fixed interval $[0, L_e^*]$ applied to $\gamma_{e,m} - \gamma_e^*$ (using $\|\gamma_{e,m} - \gamma_e^*\|_{C^0} \le C_{\mathrm{gr}} m^{-5/3}$ and $[\gamma'_{e,m} - (\gamma_e^*)']_{C^{0,\tilde{\alpha}}} \le C_{\mathrm{gr}}' m^{\tilde{\alpha}}$) gives $\|\gamma_{e,m} - \gamma_e^*\|_{C^{1,\alpha_*}([0, L_e^*])} \le C_3' m^{\frac{\tilde{\alpha}(3\tilde{\alpha}-7)}{18(1+\tilde{\alpha})}} \to 0$. Together with $\max_{v^*}|v_m - v^*|_2 \le C_H m^{-5/3} \to 0$, **Lemma L4(2)**, and $\mathcal{L}^3(E_b'^{(m)}) = 1$, all four conditions of `S22` Definition 2.1 hold with $\delta = \delta_0$ for all $m \ge m_* \ge m_3$, i.e. $\mathcal{E}'^{(m)} \in \mathcal{C}_{\delta_0, \alpha_*}(\Sigma^*)$.

**(2) Proof of the finite-slope linear floor via frozen `Theorem S22.1`.**
Fix $m_* \ge m_3$ such that $\mathcal{E}'^{(m_*)} = \mathcal{E}^{(m_*)} - a_{m_*} \in \mathcal{C}_{\delta_0, \alpha_*}(\Sigma^*)$. By frozen **Theorem S22.1** (`docs/proofs/S22_stage1_nonlinear_local_minimality_proof.md`, §10), every cluster in $\mathcal{C}_{\delta_0, \alpha_*}(\Sigma^*)$ satisfies $P(\mathcal{E}'^{(m_*)}; \mathbb{T}^3) \ge P(\mathcal{E}^*; \mathbb{T}^3)$ (with strict inequality unless $D(\mathcal{E}^{(m_*)}) = 0$). Since $\mathcal{E}^{(m_*)}$ is the **global minimizer** of $\mathcal{F}_{m_*}(\mathcal{E}) = P(\mathcal{E}; \mathbb{T}^3) + m_* D(\mathcal{E})$ over $\mathcal{K}_{\varepsilon_1}$ (**Lemma L2(2)**), for **every** $\mathcal{E} \in \mathcal{K}_{\varepsilon_1}$ we have
$$
P(\mathcal{E}; \mathbb{T}^3) + m_*\, D(\mathcal{E}) = \mathcal{F}_{m_*}(\mathcal{E}) \ge \mathcal{F}_{m_*}\big(\mathcal{E}^{(m_*)}\big) = P\big(\mathcal{E}'^{(m_*)}; \mathbb{T}^3\big) + m_*\, D\big(\mathcal{E}^{(m_*)}\big) \ge P(\mathcal{E}^*; \mathbb{T}^3) + 0 = P(\mathcal{E}^*; \mathbb{T}^3)
$$
*(equivalently, if $\inf_{\mathcal{K}_{\varepsilon_1}}(P(\mathcal{E}) + m D(\mathcal{E})) < P(\mathcal{E}^*)$ occurred for arbitrarily large $m$, then for $m = m_*$ we would have $D(\mathcal{E}^{(m_*)}) > 0$ and $P(\mathcal{E}'^{(m_*)}) < P(\mathcal{E}^*)$, contradicting `Theorem S22.1`!)*. Rearranging gives $P(\mathcal{E}; \mathbb{T}^3) \ge P(\mathcal{E}^*; \mathbb{T}^3) - m_* D(\mathcal{E})$ for all $\mathcal{E} \in \mathcal{K}_{\varepsilon_1}$. $\blacksquare$

---

## 7. `Lemma L6` & Proof of `Theorem S23.1`: Selection with a Lipschitz Distance Penalty & Fixed-Scale Quantitative Upgrade

In the cluster metric $\mathrm{d}$, the triangle inequality makes $D$ and $|D-d_k|$ 1-Lipschitz. The weighted penalty $M|D-d_k|$ is $M$-Lipschitz. No Lipschitz estimate is asserted for the full functional including perimeter.

> **Lemma L6 (Selection with a Lipschitz Distance Penalty & Fixed-Macro-Scale Regularity Entry).** *Let $\varepsilon_1 > 0$ and $m_* < \infty$ be as in **Lemma L5**, set $M := 2 m_* + 1$, and suppose for contradiction that for some $\gamma \in (0, c_{L^1})$ there exists a sequence $\{\mathcal{F}_k\}_{k\ge 1} \subset \mathcal{A}_{\mathrm{eq}}(\mathbb{T}^3)$ such that*
> $$
> d_k := D(\mathcal{F}_k) \longrightarrow 0^+ \quad (d_k > 0), \qquad P(\mathcal{F}_k; \mathbb{T}^3) \le P(\mathcal{E}^*; \mathbb{T}^3) + \gamma\, d_k^2.
> $$
> *Then for every $k$ large enough that $d_k < \frac{1}{4}\varepsilon_1$ and $\gamma d_k < \frac{1}{2}$, the selection functional*
> $$
> \mathcal{J}_k(\mathcal{E}) := P(\mathcal{E}; \mathbb{T}^3) + M\,\big|D(\mathcal{E}) - d_k\big|
> $$
> *attains its minimum over $\mathcal{K}_{\varepsilon_1} = \{\mathcal{E} \in \mathcal{A}_{\mathrm{eq}}(\mathbb{T}^3) : D(\mathcal{E}) \le \varepsilon_1\}$ at a cluster $\mathcal{E}_k \in \mathcal{K}_{\varepsilon_1}$ satisfying:*
> 1. **Strict Two-Sided Localization:** *$\frac{1}{2}\, d_k \le D(\mathcal{E}_k) \le 3\, d_k < \varepsilon_1$;*
> 2. **$k$-Independent Fixed-Macro-Scale $(\Lambda_{\mathrm{macro}}, r_{\mathrm{macro}})$-Minimality:** *$\mathcal{E}_k$ is $(\Lambda_{\mathrm{macro}}, r_{\mathrm{macro}})$-minimizing on $\mathbb{T}^3$ with **fixed constants** $\Lambda_{\mathrm{macro}} := \Lambda_0 + M(1 + C_{\mathrm{vf}})$ and $r_{\mathrm{macro}} > 0$ completely independent of $k$;*
> 3. **Fixed-Scale Entry into $\mathcal{C}_{\delta_0, \alpha_*}(\Sigma^*)$:** *Choosing $a_k \in \mathbb{T}^3$ with $D(\mathcal{E}_k) = \mathrm{d}(\mathcal{E}_k, \mathcal{E}^* + a_k)$, one has $\mathcal{E}_k - a_k \in \mathcal{C}_{\delta_0, \alpha_*}(\Sigma^*)$ for all sufficiently large $k$.*

### Proof of Lemma L6

**(1) Existence and two-sided distance localization.**
For $d_k < \frac{1}{4}\varepsilon_1$, $\mathcal{F}_k \in \mathcal{K}_{\varepsilon_1}$ has $\mathcal{J}_k(\mathcal{F}_k) = P(\mathcal{F}_k; \mathbb{T}^3) \le P(\mathcal{E}^*; \mathbb{T}^3) + \gamma d_k^2 < \infty$. Since $\mathcal{E} \mapsto M|D(\mathcal{E}) - d_k|$ is continuous with respect to $L^1(\mathbb{T}^3)$ convergence and $P(\cdot; \mathbb{T}^3)$ is $L^1$-lower semicontinuous, $BV(\mathbb{T}^3) \Subset L^1(\mathbb{T}^3)$ compactness (`Maggi 2012`, Theorem 12.26) produces a minimizer $\mathcal{E}_k \in \mathcal{K}_{\varepsilon_1}$ satisfying
$$
P(\mathcal{E}_k; \mathbb{T}^3) + (2 m_* + 1)\big|D(\mathcal{E}_k) - d_k\big| = \mathcal{J}_k(\mathcal{E}_k) \le \mathcal{J}_k(\mathcal{F}_k) \le P(\mathcal{E}^*; \mathbb{T}^3) + \gamma\, d_k^2.
$$
By **Lemma L5(2)**, $P(\mathcal{E}_k; \mathbb{T}^3) - P(\mathcal{E}^*; \mathbb{T}^3) \ge -m_* D(\mathcal{E}_k)$ on $\mathcal{K}_{\varepsilon_1}$. Combining the two inequalities yields
$$
-m_*\, D(\mathcal{E}_k) + (2 m_* + 1)\big|D(\mathcal{E}_k) - d_k\big| \le \gamma\, d_k^2.
$$
- *Lower bound $D(\mathcal{E}_k) \ge \frac{1}{2} d_k$:* If $D(\mathcal{E}_k) < \frac{1}{2} d_k$, then $|D(\mathcal{E}_k) - d_k| = d_k - D(\mathcal{E}_k) > \frac{1}{2} d_k$ and $-m_* D(\mathcal{E}_k) > -\frac{1}{2} m_* d_k$, so the left-hand side exceeds $-\frac{1}{2} m_* d_k + \frac{1}{2}(2 m_* + 1) d_k = \frac{1}{2}(m_* + 1) d_k \ge \frac{1}{2} d_k$, contradicting $\le \gamma d_k^2$ since $\gamma d_k < \frac{1}{2}$.
- *Upper bound $D(\mathcal{E}_k) \le 3 d_k$:* If $D(\mathcal{E}_k) > 3 d_k$, then $|D(\mathcal{E}_k) - d_k| = D(\mathcal{E}_k) - d_k$, so the left-hand side equals $(m_* + 1) D(\mathcal{E}_k) - (2 m_* + 1) d_k > 3(m_* + 1) d_k - (2 m_* + 1) d_k = (m_* + 2) d_k \ge 2 d_k$, again contradicting $\le \gamma d_k^2$ since $\gamma d_k < \frac{1}{2} < 2$.

Thus $\frac{1}{2} d_k \le D(\mathcal{E}_k) \le 3 d_k < \frac{3}{4}\varepsilon_1 < \varepsilon_1$, and for $k$ large we have $D(\mathcal{E}_k) \le 3 d_k < \frac{1}{4}\varepsilon_1$ and $P(\mathcal{E}_k; \mathbb{T}^3) \le P(\mathcal{E}^*; \mathbb{T}^3) + 1 =: P_{\max}$.

**(2) Fixed-macro-scale $(\Lambda_{\mathrm{macro}}, r_{\mathrm{macro}})$-minimality.**
Notice that the penalty term $\mathcal{P}_k(\mathcal{E}) := M|D(\mathcal{E}) - d_k|$ is globally **$M$-Lipschitz** with respect to $\mathrm{d}$: by the reverse triangle inequality on $\mathbb{R}$ and Section 1.1(1),
$$
\big|\mathcal{P}_k(\widetilde{\mathcal{F}}) - \mathcal{P}_k(\mathcal{E}_k)\big| \le M\,\big|D(\widetilde{\mathcal{F}}) - D(\mathcal{E}_k)\big| \le M\,\mathrm{d}(\widetilde{\mathcal{F}}, \mathcal{E}_k).
$$
Set $\Lambda_0' := 2 C_{\mathrm{vf},P} P_{\max}$, $C_{\mathrm{vf}}' := 2 C_{\mathrm{vf},D} P_{\max}$, $\Lambda_{\mathrm{macro}} := \Lambda_0' + M(1 + C_{\mathrm{vf}}')$, and fix a **single $k$-independent macro radius** $r_{\mathrm{macro}} \in (0, \min(r_{\mathrm{vf}}, 1/6))$ small enough that $\frac{16\pi}{3} r_{\mathrm{macro}}^3 (1 + C_{\mathrm{vf}}') \le \frac{1}{4}\min(\varepsilon_1, \delta_{\mathrm{vol}})$. For any $x \in \mathbb{T}^3$, any $r \in (0, r_{\mathrm{macro}})$, and any finite-perimeter 8-partition $\mathcal{F}$ with $F_b \triangle E_{k,b} \Subset B_r(x)$ and $P(\mathcal{F}; B_r(x)) \le P(\mathcal{E}_k; B_r(x))$ (so $P(\mathcal{F}; \mathbb{T}^3) \le P_{\max}$), applying **Lemma L2(1)** inside the untouched translated family $U^{(a)}(a_k)$ produces $\widetilde{\mathcal{F}} = \Phi(\mathcal{F}) \in \mathcal{K}_{\varepsilon_1}$ agreeing with $\mathcal{F}$ on $B_r(x)$. Testing $\mathcal{J}_k(\mathcal{E}_k) \le \mathcal{J}_k(\widetilde{\mathcal{F}})$ and substituting $|\mathcal{P}_k(\widetilde{\mathcal{F}}) - \mathcal{P}_k(\mathcal{E}_k)| \le M\,\mathrm{d}(\widetilde{\mathcal{F}}, \mathcal{E}_k) \le M(1 + C_{\mathrm{vf}}')\,\mathrm{d}(\mathcal{E}_k, \mathcal{F})$ yields
$$
P\big(\mathcal{E}_k; B_r(x)\big) \le P\big(\mathcal{F}; B_r(x)\big) + \Lambda_{\mathrm{macro}}\,\mathrm{d}(\mathcal{E}_k, \mathcal{F}) \qquad \forall\, r \in (0, r_{\mathrm{macro}}).
$$

**(3) Fixed-scale upgrade to $\mathcal{C}_{\delta_0, \alpha_*}(\Sigma^*)$.**
First shrink the $k$-independent macro radius $r_{\mathrm{macro}} > 0$ from Part (2) once if needed (which preserves $(\Lambda_{\mathrm{macro}}, r_{\mathrm{macro}})$-minimality and yields rescaled $(\widehat{\Lambda}_{\mathrm{macro}}, 1)$-minimality of $r_{\mathrm{macro}}^{-1}(\mathcal{E}_k - x)$ with $\widehat{\Lambda}_{\mathrm{macro}} := \Lambda_{\mathrm{macro}} r_{\mathrm{macro}}$ and fixed monotonicity constant $\hat{\lambda}_{\mathrm{macro}}$) so that, with the tightened threshold $\eta_* = \min(\varepsilon_0/4, (10^4 C_0)^{-1})$, sub-ball ratio $\delta_{\mathrm{ch}}$, and universal scale ratios $0 < \tau_P \ll \rho_1 = \frac{\delta_{\mathrm{ch}}}{32 C_0^2}\tau_Y < \frac{\tau_Y}{32 C_0} \ll \tau_Y = \frac{\delta_{\mathrm{ch}}}{8 C_0^2}\rho_0 \ll \rho_0 \ll \tau_T = \frac{\delta_{\mathrm{ch}}}{4 C_0^2} R_T \ll R_T \ll \frac{1}{24 C_0}$ of **Lemma L4** Step 2, the fixed-scale geometric smallness conditions hold: $4 R_T r_{\mathrm{macro}} < \min(r_0, \frac{1}{4} d_{\min}(\Sigma_T^*))$, $\omega_{\Sigma^*}(4 R_T r_{\mathrm{macro}}) \le 3\times 10^{-3}$, rescaled $\widehat{\Lambda}_{\mathrm{macro}} R_T \le \frac{1}{8}\eta_*$ and $\hat{\lambda}_{\mathrm{macro}} R_T \le \frac{1}{8}\eta_*$, and the reference $K_4$-, $Y$-, and $P$-cone curvature excesses of $\Sigma^*$ at scales $\le 4 R_T r_{\mathrm{macro}}$, $4\rho_0 r_{\mathrm{macro}}$, and $4\tau_P r_{\mathrm{macro}}$ are each $\le \frac{1}{8}\eta_*$. Because $(\Lambda_{\mathrm{macro}}, r_{\mathrm{macro}})$ are now **fixed constants independent of $k$** while $D(\mathcal{E}_k) \le 3 d_k \to 0$ as $k \to \infty$, we repeat **Lemmas L3–L5** verbatim with the fixed scale $r_{\mathrm{macro}}$ in place of $r_m = c_0 m^{-1}$ (using the scale-invariant sub-ball factorization, intrinsic chamber-core labelling, McShane short-fibre capture $\hat{h}_k \ll c_{\mathrm{cov}}' r_{\mathrm{macro}}$, and three-case macro interior-cone condition $\theta_{\mathrm{cone}} = \pi/3$, $\rho_{\mathrm{cone}} = r_0/4 = 0.00375$):
- By **Lemma L3(1)** and **Lemma L4** Step 1 (infiltration and single-chamber localization at fixed scale $r_{\mathrm{macro}}$), setting $\hat{h}_k := C_H'' d_k^{1/3} \to 0$ (which dominates both the Hausdorff distance $h_k := d_H(\partial\mathcal{E}_k - a_k, \Sigma^*)$ and the infiltration radius $\bar{h}_k$), for all sufficiently large $k$ we have $\hat{h}_k < \frac{1}{4} r_{\mathrm{macro}}$ and $\hat{h}_k / (\tau_P r_{\mathrm{macro}}) < 10^{-4}\eta_*$ (with $\partial(E_{k,c} - a_k) \subset \overline{E_{k,c} - a_k} \subset I_{\hat{h}_k}(C_c^*)$ for every $c \in \{0, \dots, 7\}$).
- By **Lemma L3(2)** on slices $s_* \in (\tau r_{\mathrm{macro}}, 2\tau r_{\mathrm{macro}})$ ($\tau \in \{\tau_P, \tau_Y, R_T\}$ fixed), the coarea-slicing remainder is $\frac{3 d_k}{\tau r_{\mathrm{macro}}} (\tau r_{\mathrm{macro}})^{-2} + \Lambda_{\mathrm{macro}}(3 d_k)(\tau r_{\mathrm{macro}})^{-2} = O(d_k) < 10^{-4}\eta_*$ for all sufficiently large $k$.
- By **Lemma L4** Steps 2–3 at fixed scale $r_{\mathrm{macro}}$, for all sufficiently large $k$, $\mathcal{E}_k - a_k$ is combinatorially isomorphic to $\Sigma^*$ with $\max_{v^*}|v_k - v^*|_2 \le C d_k^{1/3}$, $\|u_{f,k} - u_{f,\mathbf{v}_k}^*\|_{C^0} \le C d_k^{1/3}$, $\|\gamma_{e,k} - \gamma_e^*\|_{C^0} \le C d_k^{1/3}$, and **$O(1)$-bounded** $C^{1,\tilde{\alpha}}$ seminorms $[\nabla u_{f,k}]_{C^{0,\tilde{\alpha}}} \le C r_{\mathrm{macro}}^{-\tilde{\alpha}} = O(1)$ and $[\gamma'_{e,k}]_{C^{0,\tilde{\alpha}}} \le O(1)$!
- By **Lemma L5(1)** ($C^0 \cap C^{1,\tilde{\alpha}} \hookrightarrow C^{1,\alpha_*}$ interpolation with $M_{0,k} = O(d_k^{1/3})$ and $K_k = O(1)$),
  $$
  \max_f \|u_{f,k} - u_{f,\mathbf{v}_k}^*\|_{C^{1,\alpha_*}(\overline{\Omega_f(\Sigma_k - a_k)})} + \max_e \|\gamma_{e,k} - \gamma_e^*\|_{C^{1,\alpha_*}([0, L_e^*])} \le C'\, d_k^{\frac{5\tilde{\alpha}}{18(1 + \tilde{\alpha})}} \longrightarrow 0 \quad (k \to \infty).
  $$
  Hence $\mathcal{E}_k - a_k \in \mathcal{C}_{\delta_0, \alpha_*}(\Sigma^*)$ for all sufficiently large $k$. $\blacksquare$

---

### Proof of `Theorem S23.1`

1. **Quantitative quadratic stability for every $c_* \in (0, c_{L^1})$:**
   Suppose for contradiction that for some $c_* =: \gamma \in (0, c_{L^1})$ there is no $\varepsilon_{L^1} > 0$ satisfying the inequality of Theorem S23.1. Then there exists a sequence $\{\mathcal{F}_k\}_{k\ge 1} \subset \mathcal{A}_{\mathrm{eq}}(\mathbb{T}^3)$ with $d_k := D(\mathcal{F}_k) \to 0^+$ ($d_k > 0$, since whenever $D(\mathcal{E}) = 0$, $\mathcal{E} = \mathcal{E}^* + a$ a.e. has $P(\mathcal{E}; \mathbb{T}^3) - P(\mathcal{E}^*; \mathbb{T}^3) = 0 = \gamma D(\mathcal{E})^2$) and
   $$
   P(\mathcal{F}_k; \mathbb{T}^3) - P(\mathcal{E}^*; \mathbb{T}^3) < \gamma\, d_k^2.
   $$
   Let $\mathcal{E}_k \in \mathcal{K}_{\varepsilon_1}$ be the selection minimizer given by **Lemma L6**. By **Lemma L6(3)**, for all sufficiently large $k$ we have $\mathcal{E}_k - a_k \in \mathcal{C}_{\delta_0, \alpha_*}(\Sigma^*)$. Applying frozen **Corollary S22.2** (`docs/proofs/S22_stage1_nonlinear_local_minimality_proof.md`, §10) to $\mathcal{E}_k - a_k$ (and using translation invariance of $P(\cdot; \mathbb{T}^3)$ and $D(\cdot)$) gives
   $$
   P(\mathcal{E}_k; \mathbb{T}^3) - P(\mathcal{E}^*; \mathbb{T}^3) \ge c_{L^1}\, D(\mathcal{E}_k)^2.
   $$
   Substituting this lower bound into $\mathcal{J}_k(\mathcal{E}_k) \le \mathcal{J}_k(\mathcal{F}_k) < P(\mathcal{E}^*; \mathbb{T}^3) + \gamma d_k^2$ yields
   $$
   c_{L^1}\, D(\mathcal{E}_k)^2 + M\,\big|D(\mathcal{E}_k) - d_k\big| < \gamma\, d_k^2.
   $$
   From $M|D(\mathcal{E}_k) - d_k| < \gamma d_k^2$ we obtain $D(\mathcal{E}_k) \ge d_k - \frac{\gamma}{M} d_k^2 = d_k\big(1 - \frac{\gamma}{M} d_k\big)$, which is positive for $k$ large. Substituting this into $c_{L^1} D(\mathcal{E}_k)^2 < \gamma d_k^2$ and dividing by $d_k^2 > 0$ gives
   $$
   c_{L^1}\!\left(1 - \frac{\gamma}{M}\, d_k\right)^{\!2} < \gamma.
   $$
   Letting $k \to \infty$ ($d_k \to 0^+$) yields $c_{L^1} \le \gamma < c_{L^1}$, a contradiction! Thus for every $c_* \in (0, c_{L^1})$, there exists $\varepsilon_{L^1}(c_*) > 0$ such that $P(\mathcal{E}; \mathbb{T}^3) - P(\mathcal{E}^*; \mathbb{T}^3) \ge c_* D(\mathcal{E})^2$ whenever $\mathcal{E} \in \mathcal{A}_{\mathrm{eq}}(\mathbb{T}^3)$ satisfies $D(\mathcal{E}) < \varepsilon_{L^1}(c_*)$.

2. **Characterization of equality:**
   Fix $c_* \in (0, c_{L^1})$ and $\varepsilon_{L^1} = \varepsilon_{L^1}(c_*) > 0$. If $\mathcal{E} = \mathcal{E}^* + a$ up to $\mathcal{L}^3$-null sets for some $a \in \mathbb{T}^3$, then $D(\mathcal{E}) = 0 < \varepsilon_{L^1}$ and $P(\mathcal{E}; \mathbb{T}^3) = P(\mathcal{E}^* + a; \mathbb{T}^3) = P(\mathcal{E}^*; \mathbb{T}^3)$. Conversely, if $\mathcal{E} \in \mathcal{A}_{\mathrm{eq}}(\mathbb{T}^3)$ satisfies $D(\mathcal{E}) < \varepsilon_{L^1}$ and $P(\mathcal{E}; \mathbb{T}^3) \le P(\mathcal{E}^*; \mathbb{T}^3)$, then $0 \ge P(\mathcal{E}; \mathbb{T}^3) - P(\mathcal{E}^*; \mathbb{T}^3) \ge c_* D(\mathcal{E})^2 \ge 0$, forcing $D(\mathcal{E}) = 0$; by Section 1.1(2)–(3), $D(\mathcal{E}) = \mathrm{d}(\mathcal{E}, \mathcal{E}^* + a_{\mathcal{E}}) = 0$ for some $a_{\mathcal{E}} \in \mathbb{T}^3$, so $\mathcal{L}^3(E_b \triangle (C_b^* + a_{\mathcal{E}})) = 0$ for all $b \in \{0, \dots, 7\}$. This completes the proof of **Theorem S23.1**. $\blacksquare$

---

## 8. Adversarial Obstruction Matrix & Primary-Source Literature Audit

| Potential Obstruction / Referee Check | Naive Failure Mode | Exact Stage 2–3 Resolution (`Spec S23`) | Where Proved / Certified |
| :--- | :--- | :--- | :--- |
| **1. `LM2017` Remark 1.2 closed-face $C^{2,1}$ failure on `A15`** | Invoking `LM2017` Thm. 1.3 / Lemmas 4.6–4.8 / §5 is invalid because $|A_{f^*}| \asymp d_T^{\nu_2-2} \notin L^\infty$ on the four active sheets at each `24k` and `6d` vertex | Zero use of `LM2017` Thm. 1.3, Remark 1.2, Lemmas 4.6–4.8, or §5; global fixed-plane/chord $C^{1,\tilde{\alpha}}$ graphs + uniform interior-cone $C^{1,\alpha_*}$ interpolation against `S22`'s $u_{f,\mathbf{v}_m}^*$ | §1.3, Lemma L3, Lemma L4, Lemma L5 |
| **2. Circular $(\Lambda, r_0)$-minimality assumption on $\mathcal{E}^*$** | Standard improved-convergence theorems assume the limit $\mathcal{E}^*$ is already $(\Lambda, r_0)$-minimizing | Proved without a priori $(\Lambda, r_0)$-minimality or topological restrictions (computer-assisted): global $C^{0,\beta} \cap W^{1,5}$ paired calibration gives $-C_5 D(\mathcal{E})^{4/5}$ floor across all finite-perimeter 8-partitions (`L1`), and spherical coarea slicing bounds David excess directly from $D(\mathcal{E}^{(m)}) \le C_5^5 m^{-5}$ (`L3`) | §1.2, Lemma L1, Lemma L3(2) |
| **3. Edge/face calibration monodromy or 28-pair violation** | Arbitrary vertex tetrahedron labeling can have global monodromy on $\mathbb{T}^3$, or face extension can break $|\xi_p - \xi_q| \le 1$ or create codim-1 edge ray singularities $\notin W^{1,5}$ | Purely analytic intrinsic normal formula $\bar{\xi}_c(v^*) = \frac{1}{4}\sum_{d\neq c}\nu_{cd}^*(v^*)$, Kronecker-delta edge shift covering $i_- = i_+$ & $i_- \neq i_+$, and 2D harmonic extension in $\{\nu_{12}^*, e_1, e_2\}$ (`F_{pq}` subharmonic, singularities isolated at codim-2 corner rays with $5(1-\beta) \approx 1.7787 < 2$; `Check G3` `[N]` is non-certifying float64 diagnostic corroboration) | Lemma L1 Steps 1–4 (`Check G3` `[N]` diagnostic) |
| **4. Frame $C^{0,\beta}$ vs $C^{1,\beta}$ corner boundary data** | $\{\nu_{12}^*, e_1, e_2\}$ has $\|D e_a\| = O(d_T^{\beta - 1})$ at corners, so $\bar{\xi}_p \cdot e_a|_{\partial\Omega_f}$ is $C^{0,\beta}$ with no general $C^{1,\beta}$ guarantee at corners | Constant-subtracted superharmonic barrier $B_\beta = r^\beta\cos(\gamma_\beta(\theta-\omega/2))$ (valid since $\beta \approx 0.6443 < 1.6423 \le \pi/\omega$) + dyadic divergence-form Schauder scaling gives $H_p \in C^{0,\beta}$ and $\|\nabla H_p\| \lesssim d_T^{\beta - 1}$ directly | Lemma L1 Step 3(3) |
| **5. $C_2'$-antisymmetry on $F_2^*$ & true-vs-surrogate shifts** | Checking only $F_2^+$ ($v \ge 0$) misses $h_2(u,-v) = -h_2(u,v)$ reaching $+0.02239$ on $F_2^-$ | Full 169-bit `mpmath.iv` certification across $F_1$, $F_2^+$, $F_2^-$, $F_3$ + full `S20v4`/`S21` $\Delta X_{\mathrm{true}}, \Delta\nu_{\mathrm{true}}$ transfers across all 8 chambers | `Gate S23-G` (`Check G1`) |
| **6. Volume-fixing ball collision or translation drift $a_{\mathcal{E}}$** | Single ball family can intersect $B_r(x)$; unshifted balls fail when $\mathcal{E} \approx \mathcal{E}^* + a_{\mathcal{E}}$ ($a_{\mathcal{E}} \neq 0$) | Two edge-disjoint 7-ball spanning-tree families (`|det B_red| = 1` certified in exact integer Bareiss arithmetic) separated by $\ge 0.60710647 > 4\rho_{\mathrm{vol}} = 0.20$ across all 27 torus shifts in pure `mpmath.iv`, translated isometrically by $+a_{\mathcal{E}}$ | `Gate S23-G` (`Check G2`), Lemma L2(1) |
| **7. Missing $\theta_{X'}(0) \le \theta_{\Sigma^{(m)}}(x)$ check, non-incident chamber slivers, or Sard on $C^{1,\tilde{\alpha}}$** | Applying `Theorem A(b)` needs density $\ge \theta_{X'}(0)$, Sard fails on $C^{1,\tilde{\alpha}}$, and $x_y$ recentering requires $\operatorname{dist}(x_y, e^*) \lesssim h_m$ | Self-contained 6-line infiltration ODI gives single-chamber localization $\partial E_c' \subset \overline{E_c'} \subset I_{h_m}(C_c^*)$ (Step 1(b)); scale-invariant sub-ball factorization ($D\widetilde{\Phi}(z) = (I_3 + E(z))D\widetilde{\Phi}(0)$, $\delta_{\mathrm{ch}}$) gives uniform directional bound $\le 0.0081$; $\mathbb{Z}_2$ separation ($H^1(B; \mathbb{Z}_2) = 0$) on $\partial D$ proves $\exists x_y \in \Sigma_Y'^{(m)}$ without Sard; excess recentered at nearest $y^{**} \in e^*$ ($|x_y - y^{**}| \le 2\hat{h}_m$) with $\rho_1 = \delta_{\mathrm{ch}}\tau_Y / (32 C_0^2) < \tau_Y / (32 C_0)$ & $c_{\mathrm{cov}} = \rho_1 / 2$; McShane short-fibre capture ($24\rho_1 r_m$) & 1-manifold parity prove global Jordan-disk homeomorphisms & $\exists! x_v \in \Sigma_T'^{(m)}$ | Lemma L4 Steps 1–3 |
| **8. Torus wrap-around vs metric isometry** | $\operatorname{diam}(\widetilde{C}_b^*) \approx 1.45 \in (1, 2)$ is injective under $\pi$ on $\overline{\widetilde{C}_b^*}$ but NOT globally distance-preserving | All local currents, blowups, and David charts use balls of radius $< 1/2$ (exact metric isometry); radial chamber extension uses only certified injectivity $R_{\max}^{\mathrm{cert}} \le 0.72504415 < 1.0$ | §1.1, §1.3, Lemma L1 Step 4, Lemma L3(1) |
| **9. Computer-assisted Trusted Computing Base (TCB) & C99/JSON reproducibility** | Implicit reliance on upstream certificates or host-dependent `-march=native` flags obscures conditionality | Explicit Conditionality (TCB) statement under `Theorem S23.1`; portable `clang -O3 -ffp-contract=off` (zero `-march=native`), load-time `FE_TONEAREST` self-test in 106-bit `dd_iv_core.h`, 169-bit `mpmath.iv`, and 15 SHA-256-pinned JSON/Markdown/C99 source inputs recorded in `S23_stage2_3_certificate.json` | §1.2, `Gate S23-G` (`s23_stage2_3_verify.py`) |

### Primary References Cited

- **David, G. (2010)**, *$C^{1+\alpha}$-regularity for two-dimensional almost-minimal sets in $\mathbb{R}^n$*, *J. Geom. Anal.* **20**(4), 837–954 (`[David2]` in `Leonardi–Maggi 2017`: Definition 1.10, eq. (1.13), eq. (3.13), Proposition 3.14, Theorem 12.8, Corollary 12.25).
- **Gilbarg, D. & Trudinger, N. S. (2001)**, *Elliptic Partial Differential Equations of Second Order*, Classics in Mathematics, Springer (§2.8 Perron's method; §8.11 divergence-form $C^{1,\alpha}$ boundary Schauder estimates).
- **Kinderlehrer, D., Nirenberg, L. & Spruck, J. (1978)**, *Regularity in elliptic free boundary problems I*, *J. Analyse Math.* **34**, 86–119 (real-analyticity and higher Schauder estimates along $120^\circ$ triple junctions).
- **Lawlor, G. & Morgan, F. (1994)**, *Paired calibrations applied to soap films, immiscible fluids, and surfaces or networks minimizing other norms*, *Pacific J. Math.* **166**(1), 55–83 (paired calibration framework on flat cones).
- **Leonardi, G. P. & Maggi, F. (2017)**, *Improved convergence theorems for bubble clusters. II. The three-dimensional case*, *Indiana Univ. Math. J.* **66**(2), 559–608 (`arXiv:1505.06709`, `ICP2_submit.tex`: exclusively Theorem 1.1 [statement at line 249; proof in §2.3, lines 487–568], Theorem A [lines 431–468], Theorem 2.1 [lines 476–483], and Appendix A Proposition A.1 [lines 1917–2078]).
- **Maggi, F. (2012)**, *Sets of Finite Perimeter and Geometric Variational Problems: An Introduction to Geometric Measure Theory*, Cambridge Studies in Advanced Mathematics **135**, Cambridge Univ. Press (Proposition 12.15, Proposition 12.19, Theorem 12.26, Theorem 15.9, Proposition 15.15, Theorem 16.3, Proposition 17.1, Lemma 17.9, Lemma 17.21, Proposition 29.4, Lemma 29.13, Proposition 29.14, Theorem 30.1, Lemma 30.2).
- **Taylor, J. E. (1976)**, *The structure of singularities in soap-bubble-like and soap-film-like minimal surfaces*, *Ann. of Math.* **103**(3), 489–539.
