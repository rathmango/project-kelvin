# Frozen Interface Specification: Goal A $\to$ Goal B $\parallel$ Goal C

**Date:** 2026-12-20  
**Branch:** `research/wp-existence-reboot-20261216`  
**Scope:** Parallel execution contract for **Goal B** (Unrestricted Second-Variation Coercivity modulo 3D translations) and **Goal C** (Quantitative $L^1(\mathbb{T}^3)$ Local Minimality against arbitrary finite-perimeter competitors), built exclusively on the verified **Goal A** existence certificate (`commit 8094433`, `research_v2/cert/goal_a_master_cert.json`) with **ZERO** dependence on v1.0.0's invalid `S21_gate20a2c_theorem20a_certificate.json`.

---

## 1. Upstream Output Frozen from Goal A (`[V]`)

Every downstream theorem and verifier in Track B and Track C may assume **only** the following certified properties of the equilibrium foam $\Sigma^* \subset \mathbb{T}^3 = (\mathbb{R}/2\mathbb{Z})^3$ (from `research_v2/cert/goal_a_master_cert.json`, `c1_curves_cert.json`, `c1_charts_cert.json`, `c1_bulk_cert.json`, `verify_p4b_guards_and_L.py`, and `l3*_audit*.md`):

1. **Combinatorics & Exact Symmetry:**
   - Exact $Pm\bar{3}n$-equivariant A15 8-cell cluster $\mathcal{E}^* = (C_0^*, \dots, C_7^*)$ on fixed $\mathbb{T}^3 = (\mathbb{R}/2\mathbb{Z})^3$ ($|\mathbb{T}^3| = 8$):
     - **8 cells:** $2$ dodecahedral $Z_{12}$ cells, $6$ tetrakaidecahedral $Z_{14}$ cells, equal volumes $\mathcal{L}^3(C_b^*) = 1$ for all $b \in \{0,\dots,7\}$.
     - **54 faces:** $24$ curved pentagonal $F_1^*$ ($H_{F_1^*} = -\Delta p^*$, constant), $24$ curved pentagonal $F_2^*$ ($H_{F_2^*} = 0$), $6$ flat hexagonal $F_3^*$ ($H_{F_3^*} = 0$, $A_{F_3^*} \equiv 0$).
     - **92 edges:** `e12` (12, mirror), `e24` (24, mirror), `e48` (48, free interior triple junction), `e8` (8, 3-fold rotational axis), exact $120^\circ$ dihedral angles everywhere on $\Sigma_Y^*$, exact mirror/axial/triple-junction incidence.
     - **46 vertices:** `24k` (24), `6d` (6), `16i` (16), Euler characteristic $46 - 92 + 54 - 8 = 0$, exact tetrahedral Maraldi ($109.4712^\circ$, $\theta_0 = \arccos(-1/3)$) tangent cones at every vertex.
2. **Exact Smooth Welded Center & Perturbation Radius:**
   - $\Sigma^*$ corresponds to an exact zero $u^* = \tilde u + \delta u \in \mathcal{X}$ of $\mathcal{F}(u^*) = 0$ with
     $$\|\delta u\|_{\mathcal{X}} \;\le\; r_{\mathrm{exist}} \;\le\; 4.502612 \times 10^{-8} \;<\; 10^{-7} \;<\; 10^{-6}.$$
   - The smooth welded center $\tilde u$ (`research_v2/exact_smooth_center.py`) is built directly from the frozen `S20v2` surrogate $\bar\Sigma$ (`structures/certificates/s20v2_a15_rect48_y3reg_surrogate.json` + `s20v2_a15_rect48_y3reg_ltps.json` + `S20v2_gate20a2a_surrogate_certificate.json`) plus the certified boundary weld (`c1_charts_cert.json`: real weld partial bounds $\le 4.573\times 10^{-15}, 1.389\times 10^{-12}, 2.744\times 10^{-7}$ in orders 1–3; incidence exact).
   - **Material norm definition on $\delta u$:**
     $$\|\delta u\|_{\mathcal{X}}^2 = \sum_{f\in\{F_1,F_2\}} \int_{\Omega_f}\Big(d^{-5}|\delta u_{\mathrm{rem}}|^2 + d^{-3}|D\delta u_{\mathrm{rem}}|^2 + d^{-1}|D^2\delta u|^2 + d\,|D^3\delta u|^2\Big) dA + \|\text{affine jets}\|^2 + (\delta p)^2,$$
     with $d(y) = \min(0.14, \mathrm{dist}(y, \mathcal{V}))$ and binomial symmetric tensor multiplicities $\binom{k}{j}$.
   - **Immediate $W^{1,1}$ consequence on second derivatives $g := D^2(\delta u)$:**
     $\|d^{-1/2} g\|_{L^2(\Omega_f)} \le r_{\mathrm{exist}}$ and $\|d^{1/2} Dg\|_{L^2(\Omega_f)} \le r_{\mathrm{exist}}$ imply $|g|^2 \in W^{1,1}(\Omega_f)$ with $\||g|^2\|_{W^{1,1}(\Omega_f)} = O(r_{\mathrm{exist}}^2)$, hence:
     $$\|D^2\delta u\|_{L^4(\Omega_f)} \le C_4\, r_{\mathrm{exist}}, \qquad \|D^2\delta u\|_{L^2(\partial\Omega_f)} \le C_{\mathrm{tr}}\, r_{\mathrm{exist}}.$$
3. **Regularity, Embeddedness & Area Comparison:**
   - Open faces and open triple edges are $C^\infty$ (real-analytic via Kinderlehrer–Nirenberg–Spruck once hypotheses are explicitly verified — Track C will audit/close the exact regularity bootstrap!). Up to the 46 vertices, faces are $C^{1,\beta}$ with $\beta := \pi/\arccos(-1/3) - 1 \approx 0.64426777$ (Track B & Track C must verify whether $|A_{f^*}| \le C_A d_T^{\beta - 1}$ and dyadic $|D^3 u_f^*| \le C_3 d_T^{\beta - 2}$ hold rigorously from Goal A's $\mathcal{F}(u^*) = 0$ bootstrap!).
   - **Global embeddedness:** $\deg(\Psi) = 1$ on all of $B(10^{-6}) \supset \overline{B}(r_{\mathrm{exist}})$ (`c1_bulk_cert.json`).
   - **Curved Kelvin area beat:** $S_K - S_{\mathrm{cell}}^* \ge 0.01793566 > 0$.
   - **Note on Goal A full-ball uniqueness:** currently `[CONDITIONAL on ker DF(u_tilde) = 0]`; Track B's $Pm\bar{3}n$-symmetric block coercivity + Green's identity is expected to close $\ker D\mathcal{F}(u^*) = \{0\}$ (and by perturbation $\ker D\mathcal{F}(\tilde u) = \{0\}$) unconditionally!

---

## 2. Frozen Output Contract: Goal B $\to$ Goal C

Track C treats the constants $(\alpha_G, C_G, M_Q, \mu_{\mathrm{cert}}, c_0)$ below as **symbolic strictly positive / finite constants** while auditing and building §§4–8 in parallel with Track B. Track B must prove and certify ALL five items below on the exact Goal A equilibrium $\Sigma^*$:

1. **Coupled Hilbert Space & Norm:**
   $$\mathcal{H}_{\mathrm{coup}}(\Sigma^*) := \Big\{v = (v_f)_{f=1}^{54} \in \prod_{f=1}^{54} H^1(f^*) : \sum_{i=1}^3 \sigma_{f_i,e}\, v_{f_i} = 0 \text{ in } H^{1/2}(e^*)\ \forall e^* \subset \Sigma_Y^*\Big\},$$
   $$\|v\|_{H^1(\Sigma^*)}^2 := \sum_{f=1}^{54}\bigl(\|\nabla_{f^*} v_f\|_{L^2(f^*)}^2 + \|v_f\|_{L^2(f^*)}^2\bigr), \qquad \|v\|_{L^2(\Sigma^*)}^2 := \sum_{f=1}^{54}\|v_f\|_{L^2(f^*)}^2.$$
   Volume-preserving subspace $\mathcal{V}_0(\Sigma^*) := \{v \in \mathcal{H}_{\mathrm{coup}}(\Sigma^*) : \sum_f \sigma_{b,f}\int_{f^*} v_f\,d\mathcal{H}^2 = 0\ \forall b=0,\dots,7\}$ (7 independent linear constraints). Translation subspace $T_{1u}(\Sigma^*) := \operatorname{span}\{e_k \cdot \nu^* : k=1,2,3\} \subset \mathcal{V}_0(\Sigma^*)$.
2. **Stationarity & Uncut Second-Variation Identity:**
   - Non-symmetric Lipschitz stationarity $\delta\mathcal{L}(\Sigma^*)[\psi] = 0$ for all $\psi \in W^{1,\infty}(\mathbb{T}^3; \mathbb{R}^3)$.
   - Uncut second-variation identity $\delta^2\mathcal{L}(\Sigma^*)[\psi, \psi] = Q_{\Sigma^*}(\varphi_\psi, \varphi_\psi)$ for all $\psi \in C^2(\mathbb{T}^3; \mathbb{R}^3)$, with $\varphi_\psi = (\psi\cdot\nu_f^*)_{f=1}^{54} \in \mathcal{H}_{\mathrm{coup}}(\Sigma^*)$ and
     $$Q_{\Sigma^*}(u, v) := \sum_{f=1}^{54}\int_{f^*}\bigl(\nabla_{f^*} u_f \cdot \nabla_{f^*} v_f - |A_{f^*}|^2 u_f v_f\bigr)\,d\mathcal{H}^2 + \sum_{e^*\subset\Sigma_Y^*}\sum_{i=1}^3\int_{e^*} q_{e,i}^*\, u_{f_i} v_{f_i}\,d\mathcal{H}^1,$$
     where $q_{e,i}^* = \frac{\sigma_e}{\sqrt{3}}(\kappa_{e,i+1}^* - \kappa_{e,i-1}^*)$ (equivalently $-q_{e,i}^{\mathrm{HMRR}}$).
   - Weak bilinear translation Ward identity $Q_{\Sigma^*}(u^{(a)}, v) = 0$ for all $a \in \mathbb{R}^3$, $v \in \mathcal{H}_{\mathrm{coup}}(\Sigma^*)$.
3. **Global Gårding & Symmetric Continuity Bounds:**
   $$\alpha_G\|\nabla_{\Sigma^*} v\|_{L^2(\Sigma^*)}^2 - C_G\|v\|_{L^2(\Sigma^*)}^2 \;\le\; Q_{\Sigma^*}(v, v) \;\le\; M_Q\|v\|_{H^1(\Sigma^*)}^2 \qquad \forall v \in \mathcal{H}_{\mathrm{coup}}(\Sigma^*),$$
   with certified explicit constants $\alpha_G > 0$, $C_G < \infty$, $M_Q < \infty$.
4. **Continuum Spectral Gap & Coupled-$H^1$ Coercivity:**
   $$\lambda_4(\Sigma^*, \mathbb{T}^3) \ge \mu_{\mathrm{cert}} > 0, \qquad Q_{\Sigma^*}(v, v) \;\ge\; c_0\|v\|_{H^1(\Sigma^*)}^2 \quad \forall v \in \mathcal{V}_0(\Sigma^*) \cap T_{1u}(\Sigma^*)^{\perp_{L^2(\Sigma^*)}},$$
   with certified explicit $c_0 = \frac{\alpha_G \mu_{\mathrm{cert}}}{\mu_{\mathrm{cert}} + C_G + \alpha_G} > 0$.
5. **Bonus Closure of Goal A Full-Ball Uniqueness:**
   - Proof via Green's identity on $\Sigma^*$ that $Q_{\Sigma^*}(v,v) \ge c_0\|v\|_{H^1}^2$ on the $Pm\bar{3}n$-symmetric subspace of $\mathcal{V}_0(\Sigma^*)$ implies $\ker D\mathcal{F}(u^*) = \{0\}$ (and by perturbation $\ker D\mathcal{F}(\tilde u) = \{0\}$), promoting Goal A's full-ball uniqueness in $B(10^{-7})$ from `[CONDITIONAL]` to `[PROVED]`.

---

## 3. Frozen Deliverable Scope for Goal C

Track C must deliver a completely self-contained, L3-ready proof + 224-bit Arb computational verification (zero dependence on `S21_gate20a2c`!) of:
1. **A Posteriori Regularity Closure on Goal A's $\Sigma^*$:** rigorous proof of $C^\infty$/real-analyticity on open faces & open triple edges (explicitly verifying Kinderlehrer–Nirenberg–Spruck hypotheses!), $C^{1,\beta}$ ($\beta = \pi/\arccos(-1/3) - 1$) corner asymptotics, $|A_{f^*}| \le C_A d_T^{\beta - 1}$, and dyadic $|D^3 u_f^*| \le C_3 d_T^{\beta - 2}$ directly from Goal A's $\mathcal{F}(u^*) = 0$ and $u^* \in \mathcal{X}$.
2. **Stratified $C^{1,\alpha}$ Nonlinear Local Minimality (Theorem 1.3):** complete audit, repair (including `lem:harmonic_corner(i)` global boundary-data bound and any hidden gaps in §§4–6), and 224-bit Arb re-certification of the geometric gates (`S22-B`: corner angles $< 120^\circ$, edge tangents, $K_4$ annular Gram $\lambda_{\min}(G_{v^*}(r)) > 1$, $\|\nabla u_f^*\|_\infty$, $M_{T_{1u}}$, and 7-function face-interior volume-flux basis) on Goal A's true $\Sigma^*$.
3. **Unrestricted Quantitative $L^1(\mathbb{T}^3)$ Local Minimality (Theorem 1.1(ii) & Theorem 1.4):** complete audit and repair of §§7–8 (global $W^{1,5}$ paired calibration, dual-family Almgren volume fixing, cluster-to-set plug, coarea-slicing David excess, shrinking-scale covering/patching, interior-cone interpolation, and Lipschitz distance selection) plus 224-bit Arb re-certification of chamber star-shapedness (`G1`) and dual disjoint spanning-tree Almgren balls (`G2`) directly on Goal A's true $\Sigma^*$.

---

## 4. Non-Negotiable Constraints
- Do **NOT** modify `paper3/main.tex` or any frozen Goal A SHA-pinned file (`research_v2/cert/goal_a_master_cert.json` pins).
- Do **NOT** touch Zenodo, GitHub releases, Hexagon, ORCID, or prior branches.
- Write all new Goal B / Goal C proof docs, audit reports, and verifiers under `research_v2/goal_b/` and `research_v2/goal_c/` (disposable scratch only in `scratch/`).
- ZERO absolute home paths (`/Users/...`, `/home/...`) and ZERO internal dispatch/session IDs in any file under `research_v2/`.
- Strictly separate `[PROVED]`, `[CONDITIONAL]`, `[MEASURED]`, and `[OPEN]`.
