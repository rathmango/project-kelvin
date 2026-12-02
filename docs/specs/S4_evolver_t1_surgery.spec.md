# Sealed Pre-Registration Specification — S4 (C1-3): Direct Surface Evolver T1 Topological Surgery on `A15` (Testing Non-Laguerre $F=13$ Bridges & H6)

- **Spec ID:** `S4` (Cycle 1, Campaign `C1-3` from Debate `D1`)
- **Hypotheses Tested:** **Non-Laguerre H4** ($F=13$ sparse-quadrilateral $f_4=1, f_5=10, f_6=2$ cells created directly via curved T1 surgery without Laguerre power-diagram constraints) and **H6** (Non-Laguerre / pressure-balanced equilibrium existence)
- **Author:** Lead Researcher (Gemini 4 Neon XHigh)
- **Independent Auditor:** Claude Code Opus (`xhigh`, Dispatch `ctx_6f3e054ab1a2`, `L3`)
- **Date (UTC):** 2026-12-02

---

## 1. Scientific Questions

1. **Direct T1 Surgery on `A15` ($N=8$ and $2\times 1\times 1$ $N=16$ supercell):** `A15` (`phelanc.fe`, $Pm\bar{3}n$) has exactly **3 symmetry-distinct triple-edge classes** (out of 92 edges in the $N=8$ cell):
   - **Class E1 (`12-14-14`, 24 edges):** Shared by one $Z_{12}$ dodecahedron and two $Z_{14}$ barrels (a pentagonal edge on $Z_{12}$ and a pentagonal-pentagonal edge between $Z_{14}$ cells).
   - **Class E2 (`14-14-14` hex-pent, 48 edges):** Shared by three $Z_{14}$ barrels along a hexagonal face edge (between one hexagon and two pentagons).
   - **Class E3 (`14-14-14` pent-pent, 20 or 12+8 edges? Exact orbit counts verified programmatically on `phelanc.fe`):** Shared by three $Z_{14}$ barrels along non-hexagonal edges.
   - Wait: what happens when we perform a **T1 edge-to-triangle** (`pop_edge_to_tri` / `t1_edgeswap`) or **triangle-to-edge** transition directly on each symmetry-distinct edge class of `A15` (and on a $2\times 1\times 1$ $N=16$ supercell to isolate a single defect from its periodic image), followed by equal-volume Surface Evolver relaxation (with and without lattice-period relaxation)?
2. **Nucleation of $Z_{13}$ ($f_4=1, f_5=10, f_6=2$) Cells & Stability:** When a T1 flip creates a quadrilateral ($f_4$) or triangular ($f_3$) face and shifts neighboring $Z_{12}/Z_{14}$ cells into **$Z_{13}$** cells:
   - Does the T1-perturbed foam stay in a **strictly locally stable** Plateau equilibrium (all Hessian eigenvalues $>0$), or does the newly created short face immediately shrink and reverse back to `A15`?
   - If stable, what is its equal-volume area $S_{\text{SE}}$ relative to Weaire–Phelan (`5.28833899`) and Kelvin (`5.30627602`), and what is its pressure spread $\Delta p = \max p_i - \min p_i$?
3. **Inverse-Laguerre Realizability Check (Carbon High Stage 2 Guardrail 4):** For every stable non-`A15` T1 equilibrium discovered, can its exact combinatorics (cell adjacency graph & face-count histogram) be realized as a flat equal-volume periodic Laguerre diagram, or is it a **genuinely non-Laguerre** equilibrium foam (supporting H6)?

---

## 2. Exact Algorithms & Numerical Standards

1. **Programmatic Symmetry-Orbit Classification of `A15` Edges & Faces (`experiments/scripts/run_s4_evolver_t1.py`):**
   - Load our certified `A15` `.fe` (8-cell unit cell AND $2\times 1\times 1$ 16-cell supercell built by exact torus doubling from `laguerre_periodic.py`).
   - Classify every topological foam edge (connecting two degree-4 foam vertices, shared by 3 bodies) by its incident body triplet `(Z_a, Z_b, Z_c)` and incident face-gon triplet `(g_1, g_2, g_3)` and exact edge length.
2. **Controlled T1 Edge-to-Triangle & Pairwise-T1 Surgery in Surface Evolver:**
   - **Protocol T1-A (Single edge flip on $N=8$ and $N=16$):** For each distinct edge class, smoothly shrink the target foam edge (or apply SE `pop_edge_to_tri` after collapsing the target edge via `delete edge` at `r=0` coarse polygonal representation, preserving exact `TORUS_FILLED` body orientation and volume $V_i = 1.0$) to insert a new triangular face (a classic 3D T1 `edge -> triangle` transition), then check whether a second adjacent T1 (`edge -> tri` turning the triangle into a quadrilateral!) yields a $Z_{13}$ ($f_4=1, f_5=10, f_6=2$) cell!
   - **Protocol T1-B (Exact Topological Edge-Flip / Face-Flip Surgery on the Dual Tetrahedral Delaunay Complex):** Perform exact **2–3 and 3–2 Pachner (bistellar) flips** on the periodic tetrahedral dual triangulation of `A15` (and $2\times 1\times 1$ `A15`) — note that a 2–3 Pachner flip in the dual is **exact combinatorial 3D T1 surgery (`triangle <-> edge`)** in the foam! Build the resulting deformed periodic foam mesh directly, verify `verify_mesh_geometry.py` (`all_ok=True`), and relax in Surface Evolver (`M 1` `r0..r2` + `Lagrange p=3` quadrature-checked) with `torus_periods` unlocked via outer Nelder–Mead lattice optimization!
   - Wait: Notice why **Protocol T1-B** (direct geometric construction of the post-T1 polyhedral foam cell complex + SE relaxation, OR SE `delete edge` + `pop_edge_to_tri` at coarse `r=0`) is 100% clean, watertight, and avoids SE mesh-popping corruption! We verify every post-surgery mesh with `verify_mesh_geometry.py` (`all_ok=True`, 0 open edges, $\chi=2$, doubling $= 2.0$) BEFORE accepting any energy!
3. **Stability, Reversibility, & Inverse-Laguerre Audit:**
   - Monitor the minimum face area $\min_f A_f$ and minimum edge length $\min_e L_e$ during `M 1` evolution (`g 200` + `r` + `hessian_seek`): if the new face shrinks toward zero ($\min A_f < 10^{-4}$), classify as **UNSTABLE (reverts to A15)**.
   - For any **STABLE** post-T1 equilibrium ($\min A_f \ge 10^{-3}$, `geom_all_ok=True`, positive-definite normal Hessian), record:
     - `S_M1_r2`, `S_Lag_p3` (with `q=14` vs `q=20` check), `Z_p` histogram, `face_gon_hist`, pressure spread $\Delta p$, and `F_rms`.
     - Run a multi-start Laguerre-realizability search trying to reproduce its exact face-count / adjacency signature using `fast_laguerre.c` (testing whether it lives inside or outside the Laguerre subspace).

---

## 3. Pre-Registered PASS / KILL Gates

| Gate | Criterion | Threshold |
| :--- | :--- | :--- |
| **G4.0 T1 Surgery Integrity** | Every post-T1 `.fe` mesh passes exact topological verification (`verify_mesh_geometry.py`) | `all_ok = True` (0 open edges, $\chi=2$, $\sum V_i = V_{\text{torus}}$, doubling $= 2.0$) |
| **G4.1 Non-Laguerre H4 PASS / KILL** | Stability and area of T1-generated $Z_{13}$ / sparse-4-gon equilibria on `A15` ($N=8$ & $N=16$) | **Non-Laguerre H4 PASS** if $\ge 1$ stable $Z_{13}$-bearing post-T1 equilibrium achieves $S_{\text{SE}} < 5.28833898$ (beats WP) OR beats Kelvin (`< 5.306276`) while proving non-Laguerre; **Non-Laguerre H4 KILL (on A15-adjacent T1 basin)** if all single/paired T1 surgeries either collapse back to `A15` or stabilize strictly above WP with positive defect creation energy $\Delta E_{\text{T1}} > 0$ |
| **G4.2 Level 2/3 Record Gate** | Any novel stable post-T1 foam beating Kelvin or WP | Must pass `verify_mesh_geometry.py` + high-order quadrature check + independent **Opus L3 audit (`V2`)** |

---

## 4. Exposure & Waivers
- **Declared waivers:** None.
- **Target outputs:** `experiments/scripts/run_s4_evolver_t1.py`, `experiments/results/S4_evolver_t1_results.json`, stable post-T1 `.fe` and cell JSONs in `structures/candidates/`, dashboard refresh, and Opus L3 audit (`V2`).
