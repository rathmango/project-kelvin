# Debate D1 — Cycle 1 Two-Stage Unanchored Abduction Summary & Convergence Decision

- **Date (UTC):** 2026-12-02
- **Lead Researcher:** Gemini 4 Neon (`xhigh`)
- **Unanchored Abduction Partner:** Gemini 4 Carbon (`high`, Dispatch `ctx_fedb9cd8b8ea` / `ctx_50f6ee675ce0`)
- **Stage 1 Raw-Facts-Only Input:** `docs/debates/D1_stage1_raw_facts.md` (zero Lead hypotheses or candidate lists)
- **Stage 1 Partner Output (Uncontaminated):** `docs/debates/D1_stage1_carbon_raw.md`
- **Stage 2 Partner Output (Cross-Challenge):** `docs/debates/D1_stage2_carbon_reply.md`

---

## 1. Clear Attribution of Origins (`AGENTS.md` Rule 1 Honest Reporting)

### A. Raw Verified Facts Sent in Stage 1 (`D1_stage1_raw_facts.md`)
- Opus-L3-audited Level 1 baselines (`V1_baselines_audit.md`): Kelvin `5.30627602 ± 1e-8` (PL UB `5.306285973371`), Weaire–Phelan `5.28833899 ± 1e-8` (PL UB `5.288347313140`), per-cell areas (`Z12: 5.256158`, `Z14: 5.299066`), pressure gap `p12 - p14 = +0.166202`, M2 default-quadrature 1.3% trap, record-claim gate `< 5.28833898`.
- Primary-source literature status: Reddy et al. (2018) 11 FK phases (including unequal-vol CVP C15 `1.093382` vs equal-vol `1.100958` and Footnote 7 $\sigma$/H inconsistency), Cox et al. (2017) `DQ-A/B1/B2` and empirical fit $S_{\text{cell}} \approx 5.274 + 0.02 F_{\text{rms}}$, Gabbrielli (2009) `[S]`, Dutour Sikirić et al. (2010) `[S]`, Cesaroni & Novaga (2023–2026), Domokos et al. (2025).

### B. Partner-Originated Unanchored Stage 1 Hypotheses (`D1_stage1_carbon_raw.md`)
Carbon High independently identified three diagnostic tensions (99.2% flat-seed dominance, CVP-to-equal-volume inversion, and the Euler $F=13$ fullerene gap forbidding $f_6=1$) and formulated six competing hypotheses:
- **H1 (Null / Pareto-Minimax Optimality of WP):** WP sits at the discrete Pareto minimum between $Z_{\ge 15}$ volume-equalization pressurization work and $f_4\ge 1$ vertex-angle strain.
- **H2 (Metric-Locking & Quadrature Artifact):** Prior FK surveys froze non-cubic lattice metrics at metallic-alloy XRD ratios and relied on unaudited SE defaults (consistent with Reddy Footnote 7).
- **H3 (Unscreened Space-Fullerene Volume-Homogeneity):** Only ~12 of Dutour Sikirić et al.'s 84 FK space-fullerenes were tested at equal volume; minimizing $\text{Var}(V_{\text{Vor}})$ may uncover winners.
- **H4 ($F=13$ Sparse-Quadrilateral Topological Bridges):** Introducing a single 4-gon ($f_4=1, f_5=10, f_6=2$) unlocks $F=13$, collapsing $F_{\text{rms}}$ from `0.873` to `0.489` and reducing $\Delta p$.
- **H5 (Dilute-$Z_{15}$ Modulated Intergrowth Screening):** Periodic `A15`–`sigma`/`H` intergrowths as $x_{15} \to 0^+$ may screen dilute $Z_{15}$ strain without finite-cluster boundary penalties.
- **H6 (Non-Laguerre / Curvature-Balanced Multi-Field Partitions):** Non-Laguerre / saddle-dominated partitions with $\Delta p \approx 0$ could avoid both convex-Laguerre restrictions and WP's pressure-bulge cost.

### C. Lead-Originated Stage 2 Critiques & Sponsor Seeds
- Introduced sponsor background avenues (`docs/PROJECT_BRIEF.md` §4: crystalline TCP/FK, evolutionary/generative Laguerre+SE search, aperiodic/quasicrystalline).
- Challenged H1 on untested $\Delta_{\text{relax}}$ uniformity; highlighted alloy-XRD lattice locking in H2 (`sigma`, `H`, `Z`); proposed unifying H2/H3/H4 via a fast 3D periodic equal-volume Laguerre optimizer exporting to SE; noted exact Sadoc–Mosseri (`arXiv:1609.01624`) layered square-triangle tilings enable exact periodic `s^k t` A15–H–Z intergrowths for H5; proposed deferring heavy PDE meshing (H6) to Cycle 2 while testing direct SE T1 flips in Cycle 1.

### D. Partner-Originated Stage 2 Pushbacks (`D1_stage2_carbon_reply.md`)
Carbon High accepted the unified architecture with **four crucial guardrails**:
1. **Wide SE handoff gate ($S_{\text{Lag}} \le 5.3065$, plus $F=13$ basins up to `5.312`):** Do not assume uniform $\Delta_{\text{relax}} \approx 0.0086$ from cubic `BCC`/`A15`.
2. **Anti-glass split:** Unconstrained Laguerre basin-hopping ONLY for $N \in \{3..10, 12\}$; Wyckoff-orbit / symmetric seeding for $N \ge 12$ to avoid Kraynik-glass traps.
3. **Full $SL_3(\mathbb{R})$ lattice metric relaxation on every intergrowth** to prevent artificial epitaxial $c/a$ penalties.
4. **Direct Surface Evolver T1 surgery (`C1-3`)** with inverse-Laguerre check so non-Laguerre $F=13$ topologies are not missed.

---

## 2. Converged Cycle 1 Execution Plan (Ordered by Fastest Falsification & Discovery Leverage)

1. **Spec S2 (`C1-1`) — Metric-Free Periodic Laguerre-to-Evolver Engine + FK & Sadoc–Mosseri Intergrowth Audit *(Tests H2, H5)***
   - Build exact 3D periodic equal-volume Laguerre (power diagram) solver + exact `.fe` exporter to Surface Evolver (`M 1` embedded PL upper bound + high-order Lagrange/quadrature continuum estimate + full $SL_3(\mathbb{R})$ lattice optimization).
   - Certify engine on `BCC` and `A15` (and check `A15` shear stability); audit `sigma`, `H`, `Z`, `C14`, `C15` with unlocked lattice tensors (resolving Reddy Footnote 7); sweep Sadoc–Mosseri periodic `s^k t` (`A15`–`H`–`Z`) and `A15`–`sigma` intergrowths as $x_{15} \to 0^+$ to measure $\partial S_{\text{cell}}/\partial x_{15}|_{0^+}$.
2. **Spec S3 (`C1-2`) — Anti-Glass Periodic Laguerre Global Discovery *(Tests H3, Laguerre-H4, Level 2/3 Discovery)***
   - Unconstrained basin-hopping over $(\mathbf{x}_i, P \in SL_3(\mathbb{R}))$ at $V_i=1$ for $N \in \{3, 4, 5, 6, 7, 8, 9, 10, 12\}$ + space-group / Wyckoff-orbit discovery for $N \in \{12, 14, 16, 20, 24\}$, handing all distinct topologies with $S_{\text{Lag}} \le 5.3065$ (and top $F=13$ basins up to `5.312`) to Surface Evolver (`M 1` + high-order quadrature) and Opus L3 audit for any novel / Kelvin-beating / WP-threatening discovery.
3. **Spec S4 (`C1-3`) — Direct Surface Evolver T1 Surgery on `A15` *(Tests Non-Laguerre H4, Probes H6)***
   - Execute symmetry-distinct T1 edge/face transitions directly on relaxed `A15` to nucleate $Z_{13}$ ($f_4=1, f_5=10, f_6=2$) cells and measure defect energy & inverse-Laguerre realizability.

All three specs follow sealed pre-registration (`assay` I4), Opus L3 independent verification of any milestone or record claim (`AGENTS.md` Rule 2), and live 3D dashboard integration (`dashboard/`).
