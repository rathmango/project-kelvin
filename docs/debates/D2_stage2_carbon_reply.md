# Debate D2 — Stage 2 Cross-Challenge & Cycle 2 Roadmap Convergence

**Date (UTC):** 2026-12-02 | **Role:** Abduction Partner (`gemini-4-carbon-high`)

## (a) Pushbacks & Technical Refinements

1. **`C2-H1` vs. `C2-H2` (Isomers, Disclination Valence & SAT/ILP Blowup Guard):**
   - **Endorse checking `Z13(1,10,2)` isomers**, noting an exact topological invariant: every `(1,10,2)` isomer carries one $-1$ disclination bond (4-gon) and two $+1$ bonds (6-gons). Pairing two `Z13(1,10,2)` cells into an isolated shared-square dimer (`A === B`) terminates the $-1$ bond internally and radiates **four $+1$ (hexagon) bonds outward**—matching the 4-valent major-skeleton degree of a single `Z16(0,12,4)` Laves node!
   - **Pushback on global SAT/ILP up to $N \le 24$:** Generic 3-manifold enumeration explodes past $N \approx 14$ due to vertex-link sphere ($S^2$) constraints. Replace blind $N \le 24$ ILP with: (i) **exact local 1-/2-shell link-closure enumeration** around `Z13===Z13` dimers (all `(1,10,2)` isomers against `{Z12, Z14(0,12,2)}` shells), and (ii) **targeted dual-triangulation `T1-B` (`2-3`+`3-2` / `4-4` octahedral) search** seeded from `A15`, `C14/C15` (splitting `Z16` nodes into `Z13===Z13` dimers), and `N12_f13_0` (splitting `Z14(2,8,4)` chains).

2. **`C2-H3` (Why Unprojected $\sum_e \ell_e(\theta_e - 2\pi/3)^2$ Misranks High-Disparity Foams):**
   - **Physics pushback:** Raw dihedral-deficit $\sum_e \ell_e(\theta_e - 2\pi/3)^2$ has units of `[Length]` (not `[Area]`) and **ignores volume constraints**. In `C15`, flat edges also deviate from $120^\circ$, yet $\Delta_{\text{relax}} = 0.00370$ because enforcing $V_i=1$ opposes vertex motion via $\Delta p$ curvature work. Unprojected angle-deficit scores will still over-reward high-disparity junk (`C15`, `N10_f13_1`).
   - **Zero-Parameter Fix:** Use the **volume-projected 1-step Plateau vertex predictor** on the flat Laguerre skeleton ($3V_f$ DOFs, `<0.2 ms` solve): $\widehat{\Delta}_{\text{relax}} = \frac{1}{2}\mathbf{g}_A^T P_{\ker J_V} K_{\text{edge}}^{-1} P_{\ker J_V} \mathbf{g}_A$, where $\mathbf{g}_A$ sums incident face normals on triple edges and $P_{\ker J_V}$ projects onto $\delta V_i = 0$. Strongly endorse reconstructing Gabbrielli's $N=14$ `C12/c1` `P42a` to $\ge 7$ digits immediately (`5.303` vs. `5.3032764`).

3. **`C2-H4` Drop & `C2-H5` Inverse-Laguerre Nuance:**
   - **Agree** with dropping `C2-H4` (131-TCP positive slopes leave negligible upside).
   - **Nuance on `C2-H5`:** `N12_f13_0` came from a Laguerre seed, so it is Laguerre-realizable unless SE crossed a T1 flip (verify seed-vs-`r3` isomorphism). The decisive LP inverse-Laguerre gate rests on **PDE-derived `P42a` ($N=14$)** and **surviving `T1-B` foams**.

---

## (b) Converged Top 3 Cycle 2 Specs & PASS/KILL Gates

### Spec `C2-1` — `{Z12, Z13(1,10,2), Z14(0,12,2)}` Local Obstruction vs. `T1-B` Pachner Surgery
- **Scope:** Enumerate `(1,10,2)` isomers and exact 1-/2-shell link closures around `Z13===Z13` dimers; run triangle-free `T1-B` (`2-3`+`3-2` / `4-4`) dual search on `N12_f13_0` ($N=12,24$), `A15` ($N=16,24,32$), and `C14/C15` ($N=12,24$), relaxing triangle-free candidates in SE (`M 1` + $p=4$).
- **Guardrail:** Reject $f_3 \ge 1$ states pre-SE; penalize $(x_{f_4\ge 2}, x_{Z\ge 15})$ lexicographically.
- **PASS / KILL:** **Level 3 PASS** if verified `M 1` `< 5.28833898`; **Theorem PASS (`C2-H1`)** if shell closure proves every `Z13===Z13` embedding forces defects costing $>5.28834$; **KILL (`C2-H2`)** if all feasible `{Z12, Z13, Z14}` foams yield $S_{\text{SE}} > 5.2900$.

### Spec `C2-2` — Volume-Projected Plateau Predictor + $N \in \{12..16\}$ Search & `P42a` Audit
- **Scope:** Reconstruct `P42a` ($N=14$, `C12/c1`) to $\ge 7$ digits; implement zero-parameter $\hat{S}_{\text{SE}} = S_{\text{Lag}} - \widehat{\Delta}_{\text{relax}}$; run curved-aware search + SE refinement across $N \in \{12..16\}$ (triclinic + `P\bar{1}`, `C2/c`, `P2_1/c`).
- **Guardrail:** Calibration gate on Cycle 1 foams—must rank `N12_f13_0` below `BCC`, suppress `C15` (`<0.005`), and reach Spearman $\rho \ge 0.88$.
- **PASS / KILL:** **PASS** if beating WP (`< 5.28833898`) or beating both `N12_f13_0` and `P42a`; **KILL** if $N=12..16$ finds zero non-FK basins below `5.3000`.

### Spec `C2-3` — LP Inverse-Laguerre Gate & Conditional Two-Scale Spectral Foams
- **Scope:** Test exact LP power-diagram realizability on `P42a`, `N12_f13_0` (post-SE), and top `T1-B` foams; *only if* non-Laguerre states with $S_{\text{SE}} < 5.305$ exist, run two-scale `A15` (`Z12`-preserving) + subharmonic spectral seeds ($N=14, 16$).
- **PASS / KILL:** **Fast-Exit KILL** if `P42a` and low-area `T1-B` foams are LP-realizable; **Spectral KILL** if 50 seeds yield zero non-Laguerre states below `5.2950`.
