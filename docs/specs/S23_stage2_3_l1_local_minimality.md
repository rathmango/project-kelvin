> **R3 EXPORT COPY (privacy projection) — neither the pre-registered source file nor its complete E1 reading copy.** This file is distributed in the verification archive at the path of the pre-registered specification `docs/specs/S23_stage2_3_l1_local_minimality.md`. It is the E1 reading copy described by the second header below, in which 1 span(s) of non-scientific local metadata were replaced by the marker `[masked in the public export]`: line 5 of the original (absolute workspace path). No other byte of the reading copy was changed: no scientific text, no number and no historical SHA-256 pin. This projection is defined in `docs/specs/S20v2_A1_R3_shifted_ray_enclosures.md` (check 5) and is separate from erratum E1. The masked bytes are not distributed, and the public files contain no encoding from which they could be recomputed: their only public trace is the SHA-256 digest of the unmasked forms. The statement of the second header, that removing it and restoring the digits reproduces the original bit for bit, therefore applies to the unmasked E1 reading copy (SHA-256 `a18213b2449745da9b31fc7499073e4776af4a882fc68ece63ff7f134059fb93`), which is held together with the pre-registered original in the project repository, and not to this export copy. With the original at hand, `paper3/scripts/build_release_packages.py` verifies that putting the held bytes back into this file reproduces that reading copy; without it, the script verifies this file against its pinned SHA-256 (listed in `paper3/supplement/REPRODUCIBILITY.md`). Line numbers of the original are shifted by 8 in this file.

<!-- END OF R3 EXPORT-PROJECTION HEADER -->

> **E1 READING COPY — not the pre-registered source file.** This file is distributed in the verification archive at the path of the pre-registered specification `docs/specs/S23_stage2_3_l1_local_minimality.md`, whose original bytes have SHA-256 `47083866d206005b37e16b57cf260c35be8403c32d9882f9a64c3edc20c5b794` and are preserved unmodified in the project repository. Following erratum E1 and the "E1 implementation decision" of `docs/specs/S20v2_A1_amendment_log.md`, the interval-precision label was corrected at 6 place(s) in the body below: only the three digits immediately before the "-bit" suffix were replaced (new value 169, the significand precision `mp.iv.prec` given by `mp.iv.dps = 50`; the superseded value is the one quoted in erratum E1 of that log). Every other byte of the body, including every historical SHA-256 pin, is unchanged, so line numbers of the original are shifted by four here. Deleting this header (four lines, through the blank line after the end marker) and restoring the superseded digits at those 6 place(s) reproduces the original file bit for bit; `paper3/scripts/build_release_packages.py --check-e1` verifies this.

<!-- END OF E1 READING-COPY HEADER -->

# Sealed Pre-Registration Specification S23 — Stage 2–3 Quantitative $L^1(\mathbb{T}^3)$ Local Minimality of the Curved Weaire–Phelan (`A15`) Foam Without A Priori $(\Lambda, r_0)$-Minimality or Topological Restrictions (Computer-Assisted)

- **Status:** SEALED BEFORE EXECUTION (`assay` Protocol)
- **Date:** 2026-12-09
- **Workspace / Branch:** `[masked in the public export]` (`research/cycle6`)
- **Upstream Frozen Dependencies (MUST NOT BE MODIFIED):**
  - Stage 0 (`Spec S21`, commit `0c9f43f`): existence, local uniqueness, $C^{1,\beta}$ regularity ($\beta = \nu_2 - 1 \approx 0.6443$), $K_4$/$Y$-junction geometry, certified area enclosure, analytic second-variation identity (`S3`), coupled-$H^1$ coercivity (`S8`: $c_0 \ge 0.0286906998$).
  - Stage 1 (`Spec S22`, commits `83037a1` & `9a76aa8`): strict nonlinear local minimality (`Theorem S22.1`) and quantitative $H^1$/$L^1$ stability modulo translations (`Corollary S22.2`) on the stratified piecewise-$C^{1,\alpha}$ competitor neighborhood $\mathcal{C}_{\delta_0,\alpha}(\Sigma^*)$ for **every** $\alpha \in (0, \alpha_{\max})$, $\alpha_{\max} \ge 0.64231577$, together with certified fixed-plane/chord transversality ($\nu_{f^*}\cdot\mathbf{n}_f \ge 0.9855$, $\tau_{e^*}\cdot\mathbf{u}_e \ge 0.9360$) and global non-incident separations.
- **Explicit Out-of-Scope Boundaries:**
  - Variable-period / supercell stability ($N > 8$ or variable lattice metrics).
  - Global optimality of Weaire–Phelan in the 3D Kelvin problem.
  - Lean 4 formalization (held per user directive).

---

## 1. Target Mathematical Theorem (`Theorem S23.1`)

Let $\mathcal{E}^* = (C_0^*, \dots, C_7^*)$ be the certified curved equal-volume Weaire–Phelan (`A15`) 8-cluster on the flat 3-torus $\mathbb{T}^3 = (\mathbb{R}/2\mathbb{Z})^3$ with reduced interface $\Sigma^* = \partial\mathcal{E}^*$ and exact individual cell volumes $\mathcal{L}^3(C_b^*) = 1$ ($b = 0, \dots, 7$). For any finite-perimeter (Caccioppoli) 8-cluster $\mathcal{E} = (E_0, \dots, E_7)$ partitioning $\mathbb{T}^3$ (i.e., pairwise disjoint finite-perimeter sets covering $\mathbb{T}^3$ up to $\mathcal{L}^3$-null sets), define the translation-invariant $L^1$ cluster distance
$$
D(\mathcal{E}) := \inf_{a \in \mathbb{T}^3} \mathrm{d}(\mathcal{E}, \mathcal{E}^* + a), \qquad \mathrm{d}(\mathcal{E}, \mathcal{F}) := \frac{1}{2} \sum_{b=0}^7 \mathcal{L}^3(E_b \triangle F_b).
$$

> **Theorem S23.1 (Quantitative $L^1(\mathbb{T}^3)$ Local Minimality of Curved Weaire–Phelan Without A Priori $(\Lambda, r_0)$-Minimality or Topological Restrictions — Computer-Assisted).**
> *There exist $\varepsilon_0 > 0$ and $c_* > 0$ depending only on $\mathcal{E}^*$ such that for **every** finite-perimeter 8-cluster $\mathcal{E} = (E_0, \dots, E_7)$ of $\mathbb{T}^3$ (with NO symmetry restriction, NO regularity assumption beyond finite perimeter, NO a priori $(\Lambda, r_0)$-minimality assumption on $\mathcal{E}^*$, and NO topological restriction — allowing $T_1$/$T_2$ transitions, junction reorganizations, handles, and detached droplets) satisfying*
> $$
> \mathcal{L}^3(E_b) = 1 \quad (b = 0, \dots, 7) \qquad \text{and} \qquad D(\mathcal{E}) \le \varepsilon_0,
> $$
> *one has the quantitative area-deficit inequality*
> $$
> P(\mathcal{E}; \mathbb{T}^3) - P(\mathcal{E}^*; \mathbb{T}^3) \ge c_* \, D(\mathcal{E})^2.
> $$
> *In particular, $\mathcal{E}^*$ is a **strict $L^1(\mathbb{T}^3)$ local minimizer modulo translations** of the fixed-period equal-volume 8-cluster perimeter problem: $P(\mathcal{E}; \mathbb{T}^3) = P(\mathcal{E}^*; \mathbb{T}^3)$ with $D(\mathcal{E}) \le \varepsilon_0$ if and only if $\mathcal{E} = \mathcal{E}^* + a$ (up to $\mathcal{L}^3$-null sets) for some $a \in \mathbb{T}^3$. Moreover, for any $\gamma \in (0, c_{L^1})$ (where $c_{L^1}$ is the Stage 1 quantitative stability constant of `Corollary S22.2`), $\varepsilon_0 = \varepsilon_0(\gamma)$ can be chosen so that $c_* = \gamma$.*

**Conditionality (Computer-Assisted Trusted Computing Base).** `Theorem S23.1` is a computer-assisted mathematical theorem conditional on the frozen Stage 0 (`Spec S21`: `Theorem 20A` existence/regularity/bridge enclosure and `Gate 20B` coupled-$H^1$ coercivity $c_0 \ge 0.0286906998$), Stage 1 (`Spec S22`: `Theorem S22.1` and `Corollary S22.2`, §10), and Stage 2–3 (`Gate S23-G`: `experiments/results/S23_stage2_3_certificate.json`) interval certificates, together with their Trusted Computing Base (TCB): `CPython`, 169-bit `mpmath.iv` (`dps = 50`), `clang` compiled with portable flags `-O3 -ffp-contract=off -shared -fPIC -lm -lpthread` (without `-march=native`), IEEE-754 `FE_TONEAREST` hardware floating-point semantics verified at runtime by 106-bit `dd_iv_core.h`, `NumPy` (used solely for array marshaling to C99 and non-certifying diagnostics), and the 15 SHA-256-pinned JSON, Markdown, and C99 source inputs (`dd_iv_core.h`, `s20v2_t2d_tm.h`, `s20v2_gate20a2a_iv_core.c`, `s20v2_coons_fem_iv.c`).

---

## 2. Sealed Proof Architecture & Mandatory Lemmas (`Lemma L1`–`Lemma L7`)

Every external theorem invoked MUST be verified against its exact hypotheses in primary sources (`Almgren 1976`, `Taylor 1976`, `David 2009/2010`, `Maggi 2012`, `Leonardi–Maggi 2017` `Theorem A` & `Theorem 2.1`). **FORBIDDEN SHORTCUTS:**
- NEVER invoke `Leonardi–Maggi (2017)` `Theorem 1.3`, `Remark 1.2`, `Lemmas 4.6–4.8`, or `Section 5` (which require $C^{2,1}$ closed faces).
- NEVER assume a priori that $\mathcal{E}^*$ is $(\Lambda, r_0)$-minimizing.
- NEVER assume $\operatorname{diam}(\widetilde{C}_b^*) < 2$ implies global metric isometry onto $\mathbb{T}^3$ (use strictly local isometric lifting on balls $B_r(x)$, $r < 1/2$, and certified chamber-to-torus injectivity).
- NEVER claim star-shapedness of chambers without 169-bit interval-arithmetic certification.

### Required Lemmas & Computational Gate

1. **`Gate S23-G` (169-Bit Interval Certification of Chamber Star-Shapedness & Geometric Separation, `experiments/scripts/s23_stage2_3_verify.py`):**
   - Certify via 169-bit `mpmath.iv` (reusing exact frozen `S20v2`/`S21`/`S22` certificates without modifying them, and checking all 27 periodic shifts where torus distances appear) that:
     - Both $Pm\bar{3}n$-representative lifted chambers $\widetilde{Z}_{12}^*$ (centered at $z_{12}^* = (0,0,0)$) and $\widetilde{Z}_{14}^*$ (centered at $z_{14}^* = (\frac{1}{2}, 0, 1)$) are **strictly star-shaped** with explicit positive radial-support margin:
       $$
       \inf_{b \in \{Z_{12}, Z_{14}\}} \inf_{y \in \partial\widetilde{C}_b^*} (y - z_b^*) \cdot \nu_{\partial\widetilde{C}_b^*}(y) \ge \sigma_{\mathrm{star}}^{\mathrm{cert}} > 0,
       $$
       where $\nu_{\partial\widetilde{C}_b^*}$ is the outward unit normal to $\widetilde{C}_b^*$ (checked rigorously on all 3 face orbits `F1`, `F2`, `F3` with full $C_2$-antisymmetric `F2` enclosure and full $S20v4/S21$ true-vs-surrogate normal and position error transfers!).
     - Certify explicit radius enclosure $0 < R_{\min}^{\mathrm{cert}} \le |y - z_b^*| \le R_{\max}^{\mathrm{cert}} < 1.0$ (strictly below the torus half-period $1$, giving clean single-valued radial lifting of each chamber!).
     - Certify the existence of **two mutually disjoint 14-ball spanning-tree Almgren volume-fixing families** $\{\mathcal{B}^{(1)}_\ell\}_{\ell=1}^7$ and $\{\mathcal{B}^{(2)}_\ell\}_{\ell=1}^7$ centered on $\Sigma_{\mathrm{reg}}^*$ with explicit certified positive clearance from $\Sigma_Y^* \cup \Sigma_T^*$ and mutual separation $> 4\rho_{\mathrm{vol}} > 0$ (and connected adjacency graph spanning all 8 chambers).
     - Output sealed JSON certificate `experiments/results/S23_stage2_3_certificate.json` with SHA-256 chain to all 15 frozen `S20`/`S21`/`S22` certificates and runtime-compiled C99 TCB sources (`dd_iv_core.h`, `s20v2_t2d_tm.h`, `s20v2_gate20a2a_iv_core.c`, `s20v2_coons_fem_iv.c`), plus full compiler/platform/runtime TCB metadata.

2. **`Lemma L1` (Global $C^{0,\beta}(\mathbb{T}^3) \cap W^{1,5}(\mathbb{T}^3)$ Paired Calibration & Supercritical Perimeter Floor):**
   - Construct explicit globally continuous periodic vector fields $\xi_0, \dots, \xi_7 \in C^{0,\beta}(\mathbb{T}^3; \mathbb{R}^3) \cap W^{1,5}(\mathbb{T}^3; \mathbb{R}^3)$ satisfying:
     - $|\xi_p(x) - \xi_q(x)| \le 1$ for all $0 \le p < q \le 7$ and all $x \in \mathbb{T}^3$;
     - $\xi_i(x) - \xi_j(x) = \nu_{ij}^*(x)$ on every reference interface $\Sigma_{ij}^* = \partial^* C_i^* \cap \partial^* C_j^*$;
     - Zero singular jump in $\operatorname{div}\xi_b$ (since $\xi_b \in W^{1,5}(\mathbb{T}^3; \mathbb{R}^3)$ globally);
     - Explicit proof of trace continuity across all 46 $K_4$ vertices, 92 $Y$-edges, and 54 faces, exact preservation of all 28 pairwise bounds on faces via **2D planar harmonic extension in the Gram–Schmidt orthonormal frame $\{e_1(y), e_2(y)\}$ of $\nu_{12}^*(y)^\perp$** ($\Delta_{P_f} c_{12} = 0$, $\Delta_{P_f} \eta_c = 0$, so $|\eta_c|^2 \le 3/4$ and $|\eta_p - \eta_q|^2 \le 1$ hold on $\overline{\Omega}_f$ by the Maximum Principle while keeping $\bar{\xi}_b \in C^\infty(f^*)$ with singularities **strictly isolated at the $K_4$ corners** $|\nabla_{\Sigma^*}\bar{\xi}_b| \lesssim d_T^{\alpha_f - 1}$, $\alpha_f \ge 0.6423$, avoiding any codimension-1 ray singularity!), and joint chamber-wise radial extension $\xi_p(z_b^* + s(y - z_b^*)) = s\,\bar{\xi}_p(y)$ (proving zero $1/r$ singularity at $z_b^*$ and codimension-2 ray integrability $5(1 - \alpha_f) \le 1.789 < 2$).
   - Deduce by the $W^{1,5}$ Gauss–Green theorem for finite-perimeter sets (`Maggi 2012`) the global supercritical floor:
     $$
     P(\mathcal{E}; \mathbb{T}^3) - P(\mathcal{E}^*; \mathbb{T}^3) \ge -C_5 \, D(\mathcal{E})^{4/5} \qquad \forall \text{ finite-perimeter 8-clusters } \mathcal{E} \text{ on } \mathbb{T}^3.
     $$

3. **`Lemma L2` (Dual-Family Almgren Volume Fixing & Uniform $(\Lambda_m, r_m)$-Minimality):**
   - Using the two disjoint spanning-tree volume-fixing families from `Gate S23-G` and `Maggi (2012)` Proposition 29.14 (localized to $\mathbb{T}^3$), prove that for every $\mathcal{E}$ with $D(\mathcal{E}) \le \varepsilon_{\mathrm{vf}}$ and any ball $B_r(x)$ ($r \le r_{\mathrm{vf}}$), exact unit-volume restoration inside the untouched family shifts perimeter and $L^1$ distance by at most $C_{\mathrm{vf}} |\Delta V|$.
   - Deduce that any minimizer $\mathcal{E}^{(m)}$ of $P(\mathcal{E}) + m D(\mathcal{E})$ on $\{\mathcal{L}^3(E_b) = 1, D(\mathcal{E}) \le \varepsilon_1\}$ with $D(\mathcal{E}^{(m)}) < \varepsilon_1$ is $(\Lambda_m, r_m)$-minimizing with $\Lambda_m \le \Lambda_0 + m(1 + C_{\mathrm{vf}})$ and $r_m = c_0 m^{-1}$, so every blown-up cluster $\widehat{\mathcal{E}}^{(m)}_x := r_m^{-1}(\mathcal{E}^{(m)} - x)$ is **uniformly $(\widehat{\Lambda}, 1)$-minimizing** with $\widehat{\Lambda} = O(1)$ independent of $m$.

4. **`Lemma L3` (Local Torus Cluster-to-Set Plug & Direct Coarea-Slicing David Excess Bound):**
   - Verify rigorously that `Leonardi–Maggi (2017)` `Theorem 2.1` (`thm david plug`, Appendix A) applies locally inside any Euclidean lift $B_{3r}(x_0)$ ($3r < 1/2$) of a periodic $(\Lambda, r_0)$-minimizing 8-cluster on $\mathbb{T}^3$, supplying uniform Almgren–David parameters $(L, \rho_0)$ and hence `Theorem A` (`David 2010` Thm. 12.8 / Cor. 12.25) with universal constants $(\tilde\alpha, \varepsilon_0, C_0, \lambda)$ independent of $m$.
   - Prove the coarea-slicing upper density inequality on $\partial B_{s r_m}(x)$ ($s \in (r_x, 2r_x)$) showing that for any sequence $\mathcal{E}^{(m)}$ satisfying $D(\mathcal{E}^{(m)}) \le C m^{-5}$ and $(\Lambda_m, r_m)$-minimality, the full David excess hypothesis `(447)` holds strictly ($\le \varepsilon_0/2$) at every $x \in \Sigma^{(m)}$ for all sufficiently large $m$ (without assuming $(\Lambda, r_0)$-minimality of $\mathcal{E}^*$).

5. **`Lemma L4` (Shrinking-Scale 4-Region Regularity Covering, Topological Defect Elimination & Global Fixed-Plane/Chord Graph Patching):**
   - Prove the 4-region covering at scale $r_m = c_0 m^{-1}$ ($T$-balls $B_{r_m/2}(\Sigma_T^*)$, $Y$-balls $B_{\rho_0 r_m/2}$, $P$-balls $B_{\rho_1 r_m/4}$, interior infiltration $B_{\rho_2 r_m/2}$) with universal constants $\rho_2 \ll \rho_1 \ll \rho_0 \ll 1/4$:
     - Uniform $(\widehat{\Lambda}, 1)$ infiltration (`Maggi` Lemma 30.2) eliminates all detached droplets, handles, and extraneous interfaces outside $B_{\rho_2 r_m}(\Sigma^*)$, and uniform lower density yields $h_m := d_H(\Sigma^{(m)}, \Sigma^* + a_m) \le C m^{-5/3}$ (so $h_m / r_m \lesssim m^{-2/3} \to 0$).
     - Establish exact 1-to-1 labeled correspondence of all 46 $K_4$ vertices, 92 $Y$-edges, 54 faces, and 8 chambers (eliminating all $T_1$/$T_2$ flips and topological changes).
     - Using certified transversality ($\nu_{f^*}\cdot\mathbf{n}_f \ge 0.9855$, $\tau_{e^*}\cdot\mathbf{u}_e \ge 0.9360$) and global non-incident separations (`Gate S22-B3`), patch local David $C^{1,\tilde\alpha}$ charts into global single-valued $C^{1,\tilde\alpha}$ edge curves $\gamma_{e,m}$ over fixed chords $\mathbf{u}_e$ and global single-valued $C^{1,\tilde\alpha}$ face graphs $u_{f,m}$ over bounded Jordan polygons $\overline{\Omega_f(\Sigma_m)} \subset P_f$, with global physical seminorm $[\nabla u_{f,m}]_{C^{0,\tilde\alpha}(\overline{\Omega_f(\Sigma_m)})} \le C m^{\tilde\alpha}$ and $[\gamma'_{e,m}]_{C^{0,\tilde\alpha}} \le C m^{\tilde\alpha}$.

6. **`Lemma L5` (Uniform Interior-Cone $C^{1,\alpha}$ Interpolation & Linear-Slope Dichotomy Floor):**
   - Prove uniform interior-cone $C^0 \cap C^{1,\tilde\alpha} \hookrightarrow C^{1,\alpha}$ interpolation on the $m$-varying domains $\overline{\Omega_f(\Sigma_m)}$ (and on $[0, L_e^*]$ for edges) for $\alpha := \min(\tilde\alpha / 6, 0.5) \in (0, \alpha_{\max})$ against the `S22` Whitney-extended vertex-shifted reference graphs $u_{f,\mathbf{v}_m}^*$, obtaining
     $$
     \|u_{f,m} - u_{f,\mathbf{v}_m}^*\|_{C^{1,\alpha}(\overline{\Omega_f(\Sigma_m)})} \le C m^{\frac{\tilde\alpha(3\tilde\alpha - 7)}{18(1+\tilde\alpha)}} \longrightarrow 0 \qquad (m \to \infty)
     $$
     (and likewise for edge parameterizations $\gamma_{e,m}$ and vertex displacements $|v_m - v^*| \le C m^{-5/3}$), hence $\mathcal{E}^{(m)} - a_m \in \mathcal{C}_{\delta_0,\alpha}(\Sigma^*)$ for all large $m$.
   - Invoke `Theorem S22.1` to obtain $P(\mathcal{E}^{(m)}) > P(\mathcal{E}^*)$, contradicting $P(\mathcal{E}^{(m)}) + m D(\mathcal{E}^{(m)}) < P(\mathcal{E}^*)$, and conclude the **finite-slope linear floor**: there exist $\varepsilon_1 > 0$ and $m_* < \infty$ such that
     $$
     P(\mathcal{E}; \mathbb{T}^3) \ge P(\mathcal{E}^*; \mathbb{T}^3) - m_* D(\mathcal{E}) \qquad \forall \text{ unit-volume } \mathcal{E} \text{ with } D(\mathcal{E}) \le \varepsilon_1.
     $$

7. **`Lemma L6` & `Proof of Theorem S23.1` (Exact $1$-Lipschitz Selection Principle & Fixed-Scale Quantitative Upgrade):**
   - Given any putative violating sequence $\mathcal{F}_k$ with $d_k = D(\mathcal{F}_k) \to 0^+$ and $P(\mathcal{F}_k) - P(\mathcal{E}^*) \le \gamma d_k^2$ ($\gamma \in (0, c_{L^1})$), minimize the exact $1$-Lipschitz functional $\mathcal{J}_k(\mathcal{E}) := P(\mathcal{E}; \mathbb{T}^3) + M |D(\mathcal{E}) - d_k|$ ($M := 2 m_* + 1$) over unit-volume clusters in $\{D(\mathcal{E}) \le \varepsilon_1\}$.
   - Prove existence of a minimizer $\mathcal{E}_k$ by $BV(\mathbb{T}^3)$ compactness, strict interiority $\frac{1}{2} d_k \le D(\mathcal{E}_k) \le 3 d_k < \varepsilon_1$ via `Lemma L5`, and uniform fixed-macro-scale $(\Lambda, r_0)$-minimality (independent of $k$).
   - Apply the fixed-scale version of `Lemmas L3–L5` (now even simpler since $r_0$ is fixed and $K_k = O(1)$!) to deduce $\mathcal{E}_k - a_k \in \mathcal{C}_{\delta_0',\alpha}(\Sigma^*)$ for all large $k$.
   - Apply `Corollary S22.2` to obtain $c_{L^1} D(\mathcal{E}_k)^2 + M |D(\mathcal{E}_k) - d_k| \le \gamma d_k^2$, forcing $D(\mathcal{E}_k) = d_k + O(d_k^2)$ and hence $c_{L^1} d_k^2 - O(d_k^3) \le \gamma d_k^2$, contradiction!

---

## 3. Pass / Kill Criteria & Verification Plan

- **PASS Criteria (ALL Mandatory):**
  1. `Gate S23-G` (`experiments/scripts/s23_stage2_3_verify.py`) exits `0` with `PASS`, 169-bit `mpmath.iv` certified strict chamber star-shapedness ($\sigma_{\mathrm{star}}^{\mathrm{cert}} > 0$), $0 < R_{\min}^{\mathrm{cert}} \le R_{\max}^{\mathrm{cert}} < 1.0$, and dual disjoint 14-ball volume-fixing families, with SHA-256 pins matching frozen `S21`/`S22`.
  2. Complete, self-contained analytic proof document `docs/proofs/S23_stage2_3_l1_local_minimality_proof.md` closing `Lemmas L1–L6` and `Theorem S23.1` with zero gaps, zero `C^{2,1}` leaks, zero circularity, and verified exact citations to primary sources.
  3. **Independent Cold `L3` Audit (`Claude Opus xhigh`, fallback `Codex gpt-6.2-sol xhigh`, 100% air-gapped from `docs/debates/` and `scratch/`):** returns explicit **`PASS` (`0 P0 / 0 P1`)** after independently auditing every lemma and re-executing `s23_stage2_3_verify.py`.
- **KILL / HALT Trigger:**
  - If 169-bit interval arithmetic fails to certify strict star-shapedness of $\widetilde{Z}_{12}^*$ or $\widetilde{Z}_{14}^*$, OR if any lemma (`L1`–`L6`) encounters an unfixable analytic obstruction (e.g., an edge/face pairing jump or a missing hypothesis in `David 2010` / `Leonardi–Maggi 2017` `Theorem 2.1`), **STOP IMMEDIATELY**, report `[U]` honestly, and trigger a fresh blind abduction round rather than papering over the gap.
