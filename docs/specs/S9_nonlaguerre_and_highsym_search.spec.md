# Spec S9 — Audited $N=12\dots 16$ Rerun (`V3 R7/R8`), Non-Laguerre Flip-Annealing & High-Symmetry $N=16\dots 64$ Sweep

**Status:** SEALED PRE-REGISTRATION (Cycle 3A & 3B — prior to execution)  
**Branch:** `research/cycle3`  
**Origin:** Converged in Debates `D3` and `D4` (`docs/debates/D4_decision_summary.md`), hardened with `S9-L1`, `S9-L2`, `S9-L3`, and the three-tier non-regularity distinction.  
**Independent Auditor:** Persistent Claude Code Opus (`xhigh`, `V4A` for `S9-A`, `V4B` for `S9-B`).

---

## 1. Split Structure (`Cycle 3A` Provenance Fix vs. `Cycle 3B` Open Discovery)

### Part A (`S9-A`, Cycle 3A — Closing `V3 R7` & `R8` Permanently)
1. **Nullspace-Only Regularized Surrogate (`S9-L3`):**
   - Upgrade `experiments/scripts/plateau_surrogate.py` to regularize **ONLY the volume-nullspace reduced Hessian $Z^T H Z$** ($\lambda = \max(0, -\lambda_{\min}(Z^T H Z) + \tau_{\text{floor}})$) plus a trust-region step cap $\|dx\| \le \Delta_{\max}$, leaving every calibrated `Z^T H Z \succ 0` prediction bit-identical while eliminating indefinite-Hessian blowups (`P21c_b01`: error `0.0256` reduced to `< 0.004`).
   - Re-verify `G6.0` calibration metrics and dual handoff gate (`top surrogate rank` UNION `S_Lag <= 5.330`).
2. **Auditable, Disk-Persisted $N = 12\dots 16$ Laguerre Campaign (`closing V3 R7`):**
   - Execute the upgraded $N = 12\dots 16$ multi-start `L-BFGS-B + basin-hopping` campaign with **atomic disk persistence** of ALL local minima, cell-type histograms, `S_Lag`, `S_hat_SE`, and full SE top-set relaxations to `experiments/results/S9A_persisted_N12_to_16_basins.json` **before** SE polishing (zero overwritten JSONs, zero hard-coded literals!).

### Part B (`S9-B`, Cycle 3B — Breaking `S7` Tautology & High-Symmetry $N=16\dots 64$ Sweep)
1. **Primal 4D Parabolic Lifting LP & Three-Tier Regularity Classification (`S9-L1` + `D4` Stage 2):**
   - Implement the **primal 4D parabolic lifting LP** on periodic triangulations $\mathcal{T}$ with fixed coordinates $(\mathbf{x}, P)$: across every interior bistellar ridge $(i,j,k)$ shared by tetrahedra $(i,j,k,\ell)$ and $(i,j,k,m)$, enforce strict 4D convexity $\det_{4\times 4}(i,j,k,\ell; m) \ge \varepsilon > 0$ in scalar weights $\psi_i \in \mathbb{R}$.
   - **Pre-flight calibration gate:** Verify $\varepsilon_{\max} > 0$ on `BCC`, `A15`, `N12_f13_0`, `P42a`, AND strictly $\varepsilon_{\max} < -10^{-4}$ on an explicit $\det(\tau) > 0$, $\sum\operatorname{vol}(\tau) = |\det P|$ twisted non-regular periodic triangulation (Schönhardt-twisted complex, closing `V3 R10`!).
   - **Mandatory Three-Tier Regularity Distinction:** Every report MUST explicitly distinguish:
     - *Tier 1 (Fixed-Coordinate Primal Non-Regularity):* Primal 4D LP infeasible ($\varepsilon_{\max} < 0$) at given $(\mathbf{x}, P)$.
     - *Tier 2 (Fixed-Geometry Dual Non-Laguerre):* `S7` dual LP infeasible on planar-face exports (never applied to non-coplanar barycentric duals!).
     - *Tier 3 (Abstract Combinatorial Non-Laguerre Realizability):* Global $\forall (\mathbf{x}', P')$ non-existence (an $\exists\mathbb{R}$ problem; tested empirically via multi-start equal-volume Laguerre inverse-search on any surviving SE minimum `< 5.305`, never claimed as `[P]` without an oriented-matroid obstruction).
2. **Guarded Non-Regular Periodic Simplicial Dual Flip-Annealing ($N \in \{8\dots 16\}$):**
   - Perform Pachner `2-3`, `3-2`, `4-4` flips on periodic triangulations $\mathcal{T}$ of $\mathbb{T}^3$, guarded by:
     - Log-barrier positive orientation $\min_\tau \det(\tau) > \delta > 0$,
     - **Exact degree-1 volume conservation (`S9-L2`):** $\sum_{\tau \in \mathcal{T}} \operatorname{vol}(\tau) = |\det P|$ (excluding multi-sheeted branched covers!),
     - Primal 4D LP non-regularity filter ($\varepsilon_{\max} < 0$),
     - `r0.5` face-centroid star-triangulated dualization + 0 improper intersections across certified shifts + nullspace-PSD `r0.5` KKT energy scoring,
     - SE `M 1` relaxation + `t 1e-4; o;` topological unzip verification on top candidates.
3. **High-Symmetry Multi-Orbit Wyckoff Sweep ($N = 16\dots 64$) + Independent Kim `N56` Audit:**
   - Systematically sweep 2–5 Wyckoff orbit cubic, tetragonal, hexagonal, and rhombohedral space groups (`4–12` DOFs) across $N \in \{16\dots 64\}$, probing ordered sparse-quad non-TCP crystals and 3D TCP phases.
   - Independently construct and audit Kim's (Nov 2026) `N56` (`5.294032` `[S]`) in SE `M 1 r3` + `Lagrange p=4`.

---

## 2. Pre-Registered Pass / Kill Gates

- **`G9-A` PASS (`Cycle 3A`):** Nullspace-damped `plateau_surrogate.py` preserves `Spearman(delta) >= 0.92`, eliminates `P21c_b01` blowup (`err < 0.005`), and persists complete auditable raw basin JSON across $N=12\dots 16$ (`V3 R7/R8` closed to `[V]`).
- **`G9-B` Gates (`Cycle 3B`):**
  - **Level 3 PASS:** Any verified embedded equal-volume candidate achieves `M 1` PL UB `< 5.28833898`.
  - **Level 2 Non-TCP Record PASS:** Any verified novel stable non-TCP foam achieves continuum `< 5.30320`.
  - **KILL:** $\ge 40$ SE-relaxed Tier-1 non-regular duals unzip or remain `>= 5.30325` AND $\ge 120$ high-symmetry $N=16\dots 64$ Wyckoff families yield zero non-TCP `< 5.3020` and zero standalone non-`s^k t` TCP `< 5.2935`.
