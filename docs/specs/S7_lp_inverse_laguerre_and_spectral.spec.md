# Sealed Pre-Registration Specification — S7 (`C2-3`): Exact LP Inverse-Laguerre Realizability Gate & Conditional Two-Scale Spectral Foams

- **Spec ID:** `S7` (Cycle 2, Campaign `C2-3` converged in Debate `D2`)
- **Hypotheses Tested:** **`C2-H5`** (Do competitive curved equal-volume foams — specifically `P42a`, post-SE `N12_f13_0`, and top `T1-B` / S6 discoveries — lie strictly outside the periodic Laguerre power-diagram subspace, justifying two-scale `Z12`-preserving spectral/PDE initialization?)
- **Author:** Lead Researcher (Gemini 4 Neon XHigh)
- **Independent Auditor:** Claude Code Opus (`xhigh`, Dispatch `ctx_c61e8bcb247e`, `L3`)
- **Date (UTC):** 2026-12-02

---

## 1. Scientific Questions

1. **Exact LP Power-Diagram (Inverse-Laguerre) Realizability Theorem Test:**
   - Given the exact combinatorial cell-adjacency graph and face-incidence topology of a relaxed curved periodic foam (specifically: post-SE `s3_uncon_N12_f13_0_curvedopt`, reconstructed Gabbrielli `P42a`, and any top surviving `S5`/`S6` foams below `5.305`):
   - **Check 1 (Seed-vs-Relaxed Combinatorial Isomorphism):** Did Surface Evolver relaxation of `N12_f13_0` preserve the exact initial Laguerre face-adjacency graph without any hidden T1 transition?
   - **Check 2 (Exact Linear Feasibility / Aurenhammer Dual-Orthogonality LP):** A convex periodic polyhedral tessellation with fixed face planes (or fixed cell centroids $\mathbf{c}_i$) is a Laguerre power diagram if and only if there exist sites $\mathbf{x}_i \in \mathbb{R}^3$ and weights $w_i \in \mathbb{R}$ such that for every shared face $f = (i, j, \mathbf{s})$ with vertices $\mathbf{v} \in f$,
     $$2(\mathbf{x}_j + \mathbf{s}P - \mathbf{x}_i)\cdot \mathbf{v} + (w_j - w_i) - (\|\mathbf{x}_j + \mathbf{s}P\|^2 - \|\mathbf{x}_i\|^2) = 0$$
     and strictly negative on every non-incident vertex $\mathbf{v}' \notin f$ of cell $i$ (equivalently, via lifting $h_i(\mathbf{v}) = \mathbf{a}_i \cdot \mathbf{v} + b_i$ with $\mathbf{a}_i = 2\mathbf{x}_i$, a **PURE LINEAR PROGRAM** in $(\mathbf{a}_i, b_i)$ testing whether the exact combinatorial vertex-face incidence is realizable as a periodic Laguerre power diagram!!).
   - **Check 3 (Equal-Volume Laguerre Realizability):** If the combinatorial topology is Laguerre-realizable (LP feasible), run damped Newton volume equalization to test whether the exact topology is realizable **at equal volume $V_i = 1$**!
2. **Conditional Two-Scale `Z12`-Preserving Spectral / PDE Initialization:**
   - **STRICT GATE:** Run two-scale `A15`-harmonic ($Z_{12}$-preserving) + subharmonic spectral density initialization ($N \in \{14, 16\}$, 50 distinct spectral seeds -> local maxima / level-set foam relaxation) **ONLY IF** Check 2/3 reveals at least one competitive foam ($S_{\text{SE}} < 5.305$) that is **strictly non-Laguerre**! If `P42a`, `N12_f13_0`, and all low-area `S5`/`S6` foams are LP-realizable inside the equal-volume Laguerre subspace, execute the **Fast-Exit KILL** on `C2-H5` cleanly and avoid wasting compute on PDE meshing.

---

## 2. Exact Algorithms & Numerical Standards

1. **Exact LP Power-Diagram Realizability Checker (`experiments/scripts/run_s7_inverse_laguerre_gate.py`):**
   - For each target foam dump (`M 1 r2`/`r3`), extract exact foam vertices (average junction coordinates of valence-4 vertices), exact cell-to-face-to-vertex incidences with exact torus shifts, and formulate the exact Aurenhammer lifting LP (`scipy.optimize.linprog` with HiGHS):
     - Unknowns: $\mathbf{a}_i \in \mathbb{R}^3$, $b_i \in \mathbb{R}$ for $i=1..N$, plus margin $\varepsilon \ge 0$ (maximize $\varepsilon$ subject to strict separation $h_i(\mathbf{v}) \ge h_j(\mathbf{v}) + \varepsilon$ on interior/non-shared vertices and exact equality on shared vertices, with scale normalization $\|\mathbf{a}_i\| \le 10$ and gauge $\mathbf{a}_0 = \mathbf{0}, b_0 = 0$).
   - **Self-Certification:** Verify the LP solver returns `FEASIBLE` with exact margin $\varepsilon > 0$ on `BCC`, `A15`, and `sigma` (and `INFEASIBLE` on a deliberately corrupted non-convex combinatorial graph control!).
   - For LP-feasible topologies, verify exact equal-volume Laguerre convergence via `solve_equal_volume_laguerre` (`max_vol_rel_err < 1e-12`) and check exact graph isomorphism between the resulting flat Laguerre diagram and the target curved foam!
2. **Conditional Spectral Extension (Only if LP Gate Triggers):**
   - Generate 50 two-scale Fourier fields $\phi(\mathbf{r}) = \phi_{\text{A15}}(\mathbf{r}) + \alpha \phi_{\text{sub}}(\mathbf{r})$ ($N=14, 16$), extract nodal/maxima Voronoi & equal-volume Laguerre seeds, relax in Surface Evolver (`M 1 r2` + `Lagrange p=3`), and check whether any non-Laguerre basin reaches $S_{\text{SE}} < 5.2950$.

---

## 3. Pre-Registered PASS / KILL Gates

| Gate | Criterion | Threshold |
| :--- | :--- | :--- |
| **G7.0 LP Gate Self-Certification** | Exact Aurenhammer lifting LP on `BCC`, `A15`, `sigma` (positive controls) + non-convex control (negative control) | `FEASIBLE` ($\varepsilon > 10^{-4}$) on all 3 positive controls, `INFEASIBLE` on negative control |
| **G7.1 `C2-H5` Inverse-Laguerre Gate** | Exact LP + equal-volume Laguerre realizability on `P42a`, post-SE `N12_f13_0`, and top `S5`/`S6` foams ($< 5.305$) | **Fast-Exit KILL (`C2-H5`)** if `P42a`, `N12_f13_0`, and all low-area `S5`/`S6` foams are realizable as equal-volume periodic Laguerre diagrams; **Gate OPEN** if $\ge 1$ foam $< 5.305$ is proven non-Laguerre |
| **G7.2 Conditional Spectral Search** | If `G7.1` opens: 50 two-scale `A15`-preserving spectral seeds ($N=14, 16$) | **PASS** if $\ge 1$ verified non-Laguerre foam achieves $S_{\text{SE}} < 5.2950$; **Spectral KILL** otherwise |

---

## 4. Exposure & Waivers
- **Declared waivers:** None.
- **Target outputs:** `experiments/scripts/run_s7_inverse_laguerre_gate.py`, `experiments/results/S7_inverse_laguerre_results.json`, and Opus L3 audit `V3`.
