# Sealed Pre-Registration Specification — S2 (C1-1): Metric-Free Periodic Laguerre-to-Evolver Engine, FK Metric Audit & Sadoc–Mosseri Intergrowth Screening

- **Spec ID:** `S2` (Cycle 1, Campaign `C1-1` from Debate `D1`)
- **Hypotheses Tested:** **H2** (Metric-locking & Footnote 7 audit) and **H5** (Dilute-$Z_{15}$ periodic A15–H–Z / A15–$\sigma$ intergrowth screening)
- **Author:** Lead Researcher (Gemini 4 Neon XHigh)
- **Independent Auditor:** Claude Code Opus (`xhigh`, Dispatch `ctx_6f3e054ab1a2`, `L3`)
- **Date (UTC):** 2026-12-02

---

## 1. Scientific Questions

1. **Oracle & Engine Certification:** Does our custom 3D periodic equal-volume Laguerre (power diagram) solver + Surface Evolver `.fe` exporter reproduce our Opus-V1-locked flat and curved `BCC` and `A15` baselines to `< 1e-7`? Is `A15` strictly stable against volume-preserving lattice shears $P \in SL_3(\mathbb{R})$?
2. **H2 (Metric-Locking & Reddy Footnote 7 Audit):** In Reddy et al. (2018) `arXiv:1806.01726`, non-cubic Frank–Kasper phases (`sigma`, `H`, `Z`, `C14`) were evaluated with lattice ratios frozen at intermetallic XRD values, and Footnote 7 contradicts Figs. 9–10 on `sigma` vs. `H`. What are the true audited equal-volume `M 1` and high-order quadrature continuum areas of `sigma`, `H`, `Z`, `C14`, and `C15` under **both** alloy-XRD metrics AND **unlocked full lattice tensor $P \in SL_3(\mathbb{R})$ optimization**?
3. **H5 (Dilute-$Z_{15}$ Modulated Intergrowths):** For the exact Sadoc–Mosseri (`arXiv:1609.01624` Appendix B) infinite family of periodic layered square-triangle phases `s^k t` ($k = 0 \to \text{Z}$, $k = 1 \to \text{H}$, $k = 2, 3, 4 \to$ dilute-$Z_{15}$ A15–H–Z intergrowths with $N = 8k + 7$ cells per primitive cell and $Z_{15}$ fraction $x_{15} = \frac{2}{8k+7} \to 0^+$, plus `A15`–`sigma` commensurate intergrowths if constructed), what is the exact sign and magnitude of the defect insertion slope $\left.\frac{\partial S_{\text{cell}}}{\partial x_{15}}\right|_{x_{15} \to 0^+}$ after full metric ($a, b, c$) + equal-volume Surface Evolver relaxation?

---

## 2. Exact Algorithms & Numerical Standards

1. **Exact 3D Periodic Equal-Volume Laguerre (Power Diagram) Solver (`experiments/scripts/laguerre_periodic.py`):**
   - Given periodic lattice matrix $P \in \mathbb{R}^{3 \times 3}$ (rows = lattice vectors, $|\det P| = N$), $N$ seed sites $\mathbf{x}_i \in \mathbb{R}^3$, and weights $w_i \in \mathbb{R}$ (with gauge $\sum w_i = 0$):
   - Each cell $C_i = \{\mathbf{y} \in \mathbb{R}^3 : \|\mathbf{y} - \mathbf{x}_i\|^2 - w_i \le \|\mathbf{y} - (\mathbf{x}_j + \mathbf{n}P)\|^2 - w_j \;\forall (j,\mathbf{n}) \neq (i,\mathbf{0})\}$ is constructed by exact 3D half-space polygon clipping (starting from a bounding parallelepiped/cube safely containing the covering radius, clipping sequentially against nearest periodic neighbors sorted by power distance).
   - **Semi-discrete optimal transport Newton solver:** The volume Jacobian $J_{ij} = \frac{\partial V_i}{\partial w_j} = -\frac{A_{ij}}{2 d_{ij}}$ ($i \neq j$), $J_{ii} = \sum_{j \neq i} \frac{A_{ij}}{2 d_{ij}}$ (exact geometric formula!) is symmetric positive semidefinite (kernel = $\mathbf{1}$). Damped Newton iterations solve $V_i(\mathbf{w}) = 1.0$ for all $i=1..N$ to $\max_i |V_i - 1| < 10^{-12}$!
   - Computes exact flat Laguerre area $S_{\text{Lag}} = \frac{1}{N} \sum_{i=1}^N A_i$, cell face histograms, and exports a clean, verified `TORUS_FILLED` Surface Evolver `.fe` file with exact wrapped edges, oriented faces, and body face lists!
2. **Surface Evolver Relaxation & High-Order Verification Protocol (Honoring Opus V1 Guardrails):**
   - All `.fe` exports are first verified at `M 1 r0` by `verify_mesh_geometry.py` (0 holonomy, 0 open edges, $\chi=2$, $\sum V_i = V_{\text{torus}}$, doubling factor $= 2.000000000000$).
   - Relaxation uses the Opus-audited safe normal-Newton protocol (`hessian_normal on; conj_grad on;`) across `M 1` refinement levels (`r0, r1, r2` for rapid screening; `r3` + Lagrange `p=3,4` with `integral_order_2d := 14` and `20` quadrature check for every headline/winning structure — **never relying on default-quadrature `M 2` as a bound**!).
   - Lattice optimization (`SL_3(R)` / orthorhombic aspect ratios $a:b:c$): optimize $(a, b, c)$ directly on both exact equal-volume $S_{\text{Lag}}$ AND relaxed Surface Evolver $S_{\text{cell}}$ (using Nelder–Mead / Powell / coordinate-descent with fixed $|\det P| = N$).

---

## 3. Pre-Registered PASS / KILL Gates

| Gate | Criterion | Threshold |
| :--- | :--- | :--- |
| **G2.0 Engine Certification** | Flat & SE-relaxed `BCC` and `A15` exported from `laguerre_periodic.py` match Opus-V1 locked baselines (`flat BCC: 5.31473970`, `flat A15: 5.29695042`, `curved BCC: 5.30627602`, `curved A15: 5.28833899`) | Flat parity $< 10^{-10}$; curved parity $< 10^{-6}$; `verify_mesh_geometry.py` `all_ok=True` |
| **G2.1 H2 (Metric-Locking) PASS / KILL** | Re-optimize `sigma`, `H`, `Z`, `C14`, `C15` with unlocked lattice ratios (and `A15` shear check) | **H2 PASS** if metric unlocking lowers `sigma`/`H`/`Z` equal-volume $S_{\text{cell}}$ by $\ge 5\times 10^{-4}$ or approaches WP within `0.002`; **H2 KILL** if all metric-unlock shifts are $< 10^{-4}$ with unchanged rankings vs. Reddy et al. (also resolves Footnote 7 regardless) |
| **G2.2 H5 (Dilute-$Z_{15}$ Intergrowth) PASS / KILL** | Evaluate Sadoc–Mosseri periodic `s^k t` intergrowths ($k = 0, 1, 2, 3, 4$, i.e., `Z`, `H`, `s2t` ($N=23$), `s3t` ($N=31$), `s4t` ($N=39$), $x_{15} = 2/(8k+7)$) under unlocked orthorhombic metrics + SE relaxation | **H5 PASS** if $\left.\partial S_{\text{cell}}/\partial x_{15}\right|_{0^+} \le 0$ or any intergrowth achieves $S_{\text{cell}} < 5.28833898$; **H5 KILL** if $S_{\text{cell}}(x_{15})$ increases monotonically with positive excess slope $> +0.01\,x_{15}$ across all metric-relaxed `s^k t` superlattices |
| **G2.3 Level 2/3 Record Gate** | Any genuinely novel structure (`s2t`, `s3t`, `s4t`, or metric-unlocked candidate) achieving $S_{\text{cell}} < 5.306276$ (beats Kelvin) or $< 5.28833898$ (beats WP) | Must pass `verify_mesh_geometry.py` (`all_ok=True`) AND independent **Claude Code Opus L3 audit** (including periodic self-intersection + high-order quadrature check) before claiming Level 2 or Level 3 |

---

## 4. Exposure & Waivers
- **Declared waivers:** None.
- **Target outputs:** `experiments/scripts/laguerre_periodic.py`, `experiments/scripts/run_s2_fk_intergrowths.py`, `experiments/results/S2_fk_intergrowths_results.json`, reproducible `.fe` and unwrapped cell JSONs in `structures/candidates/`, dashboard update, and Opus L3 audit for any Level 2/3 claim.
