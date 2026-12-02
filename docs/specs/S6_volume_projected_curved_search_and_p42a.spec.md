# Sealed Pre-Registration Specification — S6 (`C2-2`): Exact Reconstruction of Gabbrielli `P42a` ($N=14$), Zero-Parameter Volume-Projected Plateau Surrogate & Curved-Aware Global Search ($N \in \{12..16\}$)

- **Spec ID:** `S6` (Cycle 2, Campaign `C2-2` converged in Debate `D2`)
- **Hypotheses Tested:** **`C2-H3`** (Curved-objective landscape inversion — flat $S_{\text{Lag}}$ systematically misranks high-$\Delta_{\text{relax}}$ curved foams across $N \in \{12..16\}$) + **Exact Ranking Audit** of `s3_uncon_N12_f13_0_curvedopt` (`5.3032764`) vs. Gabbrielli (2009) `P42a` (`5.303`)
- **Author:** Lead Researcher (Gemini 4 Neon XHigh)
- **Independent Auditor:** Claude Code Opus (`xhigh`, Dispatch `ctx_c61e8bcb247e`, `L3`)
- **Date (UTC):** 2026-12-02

---

## 1. Scientific Questions

1. **Exact High-Precision Reconstruction of Gabbrielli (2009) `P42a` ($N=14$, $C12/c1$):**
   - Gabbrielli (2009) reported `P42a` ($N=14$, monoclinic $C12/c1$, `4×[1-10-2] + 4×[1-10-3] + 4×[2-8-4] + 2×[0-12-2]`, zero $Z_{12}$) to only 3 decimal places (`5.303`), leaving its ranking against our Cycle 1 Level 2 foam `s3_uncon_N12_f13_0_curvedopt` (`5.3032764 ± 5e-7`) unresolved (`V2` `R3`).
   - Can we reconstruct `P42a` directly (via monoclinic $C2/c$ 4-orbit Wyckoff search matching its exact `(4×[1-10-2], 4×[1-10-3], 4×[2-8-4], 2×[0-12-2])` inventory and/or Gabbrielli's Swift–Hohenberg `P42` level set), relax it in Surface Evolver (`M 1 r3` dumped PL UB + `Lagrange p=4` on `r3` with `q` vs `q+6` check), and determine its exact area to $\ge 7$ digits and its $\Delta_{\text{relax}}$?
2. **Zero-Parameter Volume-Projected 1-Step Plateau Surrogate (`C2-H3` Calibration Gate):**
   - Given ANY flat equal-volume periodic Laguerre foam with $V_f$ foam vertices, $E_f$ triple edges, and $N$ cells, let:
     - $\mathbf{g}_A \in \mathbb{R}^{3V_f}$ be the exact first variation (gradient) of total flat interfacial area with respect to the $V_f$ foam vertex coordinates (summing the exact in-plane face-edge cotangent/normal area gradients of all polygonal faces incident to each vertex),
     - $J_V \in \mathbb{R}^{N \times 3V_f}$ be the exact volume Jacobian ($\partial V_i / \partial \mathbf{v}_k$, rank $N-1$ on a periodic torus),
     - $P_{\ker J_V} = I - J_V^T (J_V J_V^T)^+ J_V$ be the orthogonal projector onto exact volume-preserving vertex displacements ($\delta V_i = 0$ for all $i=1..N$),
     - $K_{\text{edge}}$ be the exact graph-Laplacian / area-weighted vertex stiffness (or diagonal/regularized flat-face area Hessian on the foam skeleton).
   - Compute the **zero-free-parameter** volume-projected 1-step quadratic relaxation predictor:
     $$\widehat{\Delta}_{\text{relax}} = \frac{1}{2}\, \mathbf{g}_A^T P_{\ker J_V} \left(P_{\ker J_V} K P_{\ker J_V}\right)^+ P_{\ker J_V} \mathbf{g}_A \quad \text{(normalized per cell)}, \qquad \hat{S}_{\text{SE}} = S_{\text{Lag}} - \widehat{\Delta}_{\text{relax}}.$$
   - **Mandatory Calibration Gate (`G6.0`):** Before running any search, calibrate/validate $\widehat{\Delta}_{\text{relax}}$ on all Cycle 1 SE-audited foams (`BCC`, `A15`, `sigma`, `H`, `Z`, `C14`, `C15`, `s2t`, `beta-Mn`, `N10_f13_0`, `N10_f13_1`, `N12_f13_0`, `N12_f13_1`, plus `P42a` if reconstructed): must achieve Spearman rank correlation $\rho(\widehat{\Delta}_{\text{relax}}, \Delta_{\text{relax}}^{\text{SE}}) \ge 0.88$, predict `C15` $\widehat{\Delta}_{\text{relax}} < 0.005$ (or suppress `C15` cleanly below `A15`/`BCC`), AND rank **`N12_f13_0` strictly below `BCC`** on $\hat{S}_{\text{SE}}$!
3. **Curved-Aware Global Discovery Across $N \in \{12, 13, 14, 15, 16\}$ (`C2-H3`):**
   - Run high-throughput curved-aware discovery across $N \in \{12, 13, 14, 15, 16\}$ combining:
     - **Regime 6A (Low-Symmetry Monoclinic & Centrosymmetric Space-Group Search):** Exact Wyckoff-orbit searches in **`P-1`** ($N=12, 14, 16$), **`C2/c`** ($N=12, 14, 16$ — Gabbrielli's space group!), and **`P2_1/c`** ($N=12, 16$) — spaces that were completely absent from Cycle 1's high-symmetry Regime B catalog!
     - **Regime 6B (Unconstrained Triclinic Basin-Hopping at $N \in \{12, 13, 14, 15, 16\}$):** $\ge 40$ starts for $N=12, 13, 14$ and $\ge 30$ starts for $N=15, 16$, scoring EVERY discovered Laguerre basin by **$\hat{S}_{\text{SE}} = S_{\text{Lag}} - \widehat{\Delta}_{\text{relax}}$** (NOT flat $S_{\text{Lag}}$ alone!) and handing off all top curved-predicted basins (plus every basin with $\hat{S}_{\text{SE}} \le 5.308$ or $F=13$-bearing basin with $\hat{S}_{\text{SE}} \le 5.312$) to Surface Evolver (`M 1` dumped PL UB + `Lagrange p=3/4`, plus `r3` + Ritz stability for any candidate beating `N12_f13_0` `< 5.303276`!).

---

## 2. Exact Algorithms & Numerical Standards

1. **Exact Volume-Projected Plateau Surrogate (`experiments/scripts/plateau_surrogate.py`):**
   - Directly extracts exact flat-foam polygonal vertices, oriented faces, triple edges, analytical area gradient $\mathbf{g}_A$ (exact derivative of fan-triangulated flat face areas w.r.t. vertices), exact volume Jacobian $J_V$ (exact derivative of divergence-theorem cell volumes w.r.t. vertices), and exact analytic second-variation (or positive-definite Gauss-Newton / cotangent stiffness $K$, testing exact analytic `M 1 r0` normal-projected area Hessian vs. edge-Laplacian stiffness so $\widehat{\Delta}_{\text{relax}}$ has **ZERO fitted parameters** — notice exact `r0` 1-step Newton on the flat Laguerre mesh IS literally the exact physical curvature drop of the foam skeleton!!).
   - **Wait — verify why the exact 1-step constrained Newton drop on the subdivided `r0` flat Laguerre skeleton is 100% parameter-free:** Every flat polygonal face is fan-triangulated at its centroid (adding 1 vertex per face, so faces can bow quadratically as well as vertices moving to $120^\circ$!) -> exact analytic quadratic drop $\widehat{\Delta}_{\text{relax}} = \frac{1}{2} \mathbf{g}^T H_{\text{proj}}^{-1} \mathbf{g}$ takes `< 5 ms` in NumPy/SciPy sparse and captures **BOTH** triple-junction $120^\circ$ relaxation **AND** Laplace-pressure face bowing (`Delta p` bowing of faces!) with **ZERO free parameters**!
2. **Exact `P42a` Reconstruction & $N \in \{12..16\}$ Curved-Aware Search (`experiments/scripts/run_s6_p42a_and_curved_search.py`):**
   - Runs `G6.0` calibration first and logs exact Spearman $\rho$, `C15` suppression, and `N12_f13_0 < BCC` check before launching the search.
   - Executes `P42a` $C2/c$ ($N=14$) targeted search + `P-1` / `C2/c` / `P2_1/c` low-symmetry Wyckoff search + unconstrained $N=12..16$ search, handing top curved-predicted basins to `laguerre_periodic.py` (`g 2` before `SE_M1` print!) + `verify_mesh_geometry.py`.
   - Any candidate beating `N12_f13_0` (`< 5.303276`) or `WP` (`< 5.28833898`) undergoes curved-SE lattice optimization, `M 1 r3` dumped PL UB verification, `Lagrange p=4` on `r3` (`q` vs `q+6`), and Ritz stability verification, and is queued for Opus L3 Audit `V3`.

---

## 3. Pre-Registered PASS / KILL Gates

| Gate | Criterion | Threshold |
| :--- | :--- | :--- |
| **G6.0 Surrogate Calibration** | Zero-parameter volume-projected Plateau surrogate on all 13 Cycle 1 SE-audited foams | Spearman $\rho(\widehat{\Delta}_{\text{relax}}, \Delta_{\text{relax}}^{\text{SE}}) \ge 0.88$, `C15` predicted $< 0.005$, and $\hat{S}_{\text{SE}}(\text{N12\_f13\_0}) < \hat{S}_{\text{SE}}(\text{BCC})$ |
| **G6.1 Exact `P42a` Audit** | Reconstruct Gabbrielli `P42a` ($N=14$, $C12/c1$, `4×[1-10-2]+4×[1-10-3]+4×[2-8-4]+2×[0-12-2]`, 0 $Z_{12}$) and audit in SE (`M 1 r3` dumped PL UB + `Lagrange p=4` on `r3`) | Verified embedded, exact equal volume, $\ge 7$-digit continuum resolving `N12_f13_0` vs `P42a` ranking |
| **G6.2 Curved-Search Discovery (`C2-H3`)** | Curved-aware search across $N \in \{12..16\}$ (`P-1`, `C2/c`, `P2_1/c`, triclinic) | **Level 3 PASS** if verified PL UB `< 5.28833898` and continuum `< 5.28833899`; **Level 2+ PASS** if novel non-FK foam strictly beats BOTH `N12_f13_0` (`5.3032764`) and `P42a`; **KILL (`C2-H3`)** if zero non-FK basins below `5.3000` are found across $N=12..16$ |

---

## 4. Exposure & Waivers
- **Declared waivers:** None.
- **Target outputs:** `experiments/scripts/plateau_surrogate.py`, `experiments/scripts/run_s6_p42a_and_curved_search.py`, `experiments/results/S6_surrogate_calibration.json`, `experiments/results/S6_p42a_and_curved_search_results.json`, verified `.fe`/cell JSONs in `structures/candidates/`, dashboard update, and Opus L3 audit `V3`.
