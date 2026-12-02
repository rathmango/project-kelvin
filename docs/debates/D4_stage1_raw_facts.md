# Debate D4 — Stage 1: Updated Primary Literature & Pre-Execution Raw State (Strict Zero-Anchoring)

**Date (UTC):** 2026-12-02  
**Protocol:** Strict Two-Stage Zero-Anchoring Abduction (`AGENTS.md` Rule 1).  
**Notice to Carbon High:** Read **ONLY** this document (and prior committed `docs/debates/D3_decision_summary.md` / `docs/CLAIM_LEDGER.md` through `C027`). Do **NOT** read any newly drafted Cycle 3 spec files yet. This document contains strictly raw verified facts with zero Lead proposals, phasing preferences, or pitfall hints.

---

## 1. Newly Verified Primary Literature Fact (`C027` `[V]`)

- **Paper:** Thomas Hales and Lark Song, *"The Truncated Octahedral Conjecture"*, `arXiv:2609.00997v2 [math.MG]` (posted 1 Sep 2026, v2 11 Sep 2026, 23 pages, MSC 52B60; read directly from primary PDF).
- **Main Result (Theorem 1.1):** Among all three-dimensional convex parallelohedra (convex polyhedra tiling $\mathbb{R}^3$ by translation), the Archimedean truncated octahedron uniquely minimizes the isoperimetric quotient:
  $$\iota_3(Z) := \frac{\operatorname{area}(\partial Z)}{\operatorname{vol}_3(Z)^{2/3}} \ge \frac{3(1+2\sqrt{3})}{4^{2/3}} \approx 5.3147397,$$
  affirming K. Bezdek's 2006 conjecture.
- **Method & Historical Context Recorded in Primary PDF:**
  - Combines Fedorov's 5-type classification and arbitrary-dimension simplex, frame, and graphical-zonotope inequalities with an exact computer-assisted Bernstein certificate for the final scalar inequality.
  - Explicitly notes the proof was developed "in partnership with AI".
  - Notes that shortly after their preprint was posted to arXiv, Cesaroni and Novaga announced an independent proof of Theorem 1.1 (`[CN26b]`, following their March 2026 local-minimality result `arXiv:2603.27221`).
  - Scope is strictly single-cell convex translational parallelohedra (flat faces, $N=1$ translational tiling); the general curved / multi-cell Kelvin problem remains open.

---

## 2. Exact Current Evidence & Verification Inventory Entering Cycle 3 (`research/cycle3`)

### 2.1 Verified `[V]` Results Already in Hand
1. **Baselines (`V1`):** `WP` (`A15`, $N=8$) = `5.28833899 ± 1e-8` (`r4` PL UB `5.2883473131`); `Kelvin` (`BCC`, $N=2$) = `5.30627602 ± 1e-8` (`r5` PL UB `5.3062859734`).
2. **TCP Intergrowths & Metric-Unlocking (`V2`):** `fk_sigma_opt = 5.2941954`, `fk_H_opt = 5.2955041`, `s2t(N=23) = 5.2930128`, `s3t(N=31) = 5.2918131`, `s4t(N=39) = 5.2911035` (positive defect slope `+0.0537 -> +0.0539`).
3. **Novel Non-TCP Discovery (`V2` + `V3`):** `s3_uncon_N12_f13_0_curvedopt` ($N=12$, $P\bar{1}$, `1×Z12 + 2×Z13_iso_0 + 4×Z14(0,12,2) + 5×Z14(2,8,4)`):
   - Stored lattice: `r3` PL UB = `5.3033423281`, `p4/r3` continuum = `5.3032764 ± 5e-7`, 0/198,900 self-intersections, equal-vol $\le 8.1\times 10^{-15}$, `r3` Ritz stable (`+3.7e-3`).
   - Residual lattice stress detected in `V3`: $|\nabla S| = 9.6\times 10^{-3}$, 5D Newton gain `-2.66×10⁻⁵` → `≈ 5.303250` (`[E]`, not yet re-run at `p4/r3`).
4. **Independent `P42a` Reconstruction (`V3`):** `s6_P42a_curvedopt` ($N=14$, $C2/c$ `#15`, matching all published invariants of Gabbrielli 2009 `P42a`, zero `Z12`, stress-free `|gain| = 7.4e-7`):
   - `r3` PL UB = `5.3034410329`, `p4/r3` continuum = `5.3033682 ± 5e-7`, 0/224,895 self-intersections, equal-vol $\le 3.85\times 10^{-14}$, `r3` Ritz stable (`+4.20e-3`, `"Not a saddle point"`).
   - Gap: `N12_f13_0 < P42a-rec` by `-9.19×10⁻⁵` stored (`≈ -1.18×10⁻⁴` relaxed); `N12_f13_0`'s `r3` PL UB (`5.3033423`) < `P42a-rec`'s continuum (`5.3033682`).
   - Note: Gabbrielli (2009) original coordinates are not publicly archived; exact identity with his coordinates is not proved (hence "independent reconstruction consistent with all published invariants").
5. **Combinatorial & Surrogate Results (`V3`):**
   - `G5.0` `[V]`: Unique `Z13(1,10,2)` isomer `Z13_iso_0` (`|Aut|=4`, `[5,6,5,6]` quad ring, `plantri 5.5` verified).
   - `G5.1` `[V]` (1-shell exact): `0°` dimer has 0 solutions; `90°` dimer forbids `Z12` from all 4 equatorial faces (unique strict 1-shell `4×Z14`, core mean `82/6 = 13.6667`, plus 34 extended rings).
   - `G5.2` `[V KILL]`: `Z16`-split (Track 5A) and `T1-B` `A15`-defect surgery (Track 5B) killed.
   - `G6.0` `[V]`: Zero-free-parameter `r0.5` KKT curved surrogate (`Spearman(delta)=0.9286`, `Spearman(S_SE)=0.9725`, `MAE=1.44e-3`, out-of-cal indefinite-Hessian error `0.0256` on `P21c_b01`).

### 2.2 Remaining Gaps / Conditional Verdicts Entering Cycle 3
- `V3 R7`: Raw basin JSON of the 936-start $N=12\dots 16$ `S6` campaign was overwritten before saving (`G6.2` is `CONDITIONAL KILL`).
- `V3 R9`: `G5.1` Shell-2 AC-3 was only run on `A`'s cap, not jointly across `A+B+X` or periodically.
- `V3 R10`: `S7` Aurenhammer LP was only evaluated on flat exports of Laguerre-born foams (tautological).
- `V3 R1/R5/R12`: Stress-free `N12_f13_0` (`≈ 5.303250`) is still `[E]` rather than `[V]`/`[P]`.
- No rigorous `[P]` (exact rational/interval) upper-bound certificate or `sorry`-free Lean 4 proof exists yet in the repository; no rigorous continuum lower bound exists for `P42a`, `Kelvin`, or `WP`.

### 2.3 Planned Cycle 3 Work Packages From Debate `D3`
- **`S8`:** `{Z12, Z14}` uniqueness literature audit + joint Shell-2/3 & periodic ($N \le 28$) SAT for pure `{Z12, Z13_iso_0, Z14(0,12,2)}` + `sorry`-free Lean 4 formalization of `Z13_iso_0` uniqueness, `0°`/`90°` dimer halo, and discharging inequality ($n_{14} \ge n_{13}$).
- **`S9`:** Non-Laguerre periodic simplicial dual Pachner flip-annealing ($\det(\tau)>0$, `r0.5` embeddedness, `S7` LP filter) + PSD-guarded persisted $N=12\dots 16$ rerun (`V3 R7–R8`) + high-symmetry $N=16\dots 64$ Wyckoff sweep (including Kim `N56`).
- **`S10`:** 5D stress-free lattice optimization & `p4/r3` lock of `N12_f13_0` + Python (`fractions` + `mpmath.iv`) exact rational/interval `[P]` PL upper-bound certifier on `WP`, `Kelvin`, `N12_f13_0`, `P42a`.

---

## 3. Unanchored Questions for Stage 1

From strictly the raw facts above (and without assuming any pre-selected execution order, mathematical caveat list, or publication policy):
1. **Hidden Mathematical & Proof Pitfalls:** Before we seal and execute `S8`, `S9`, and `S10`, what subtle mathematical, logical, geometric, or computational loopholes could weaken or invalidate the theorems, experiments, or certificates in `S8`, `S9`, and `S10` if left unchecked?
2. **Execution Phasing & Scientific Publication Strategy:** Given `arXiv:2609.00997v2` (Hales & Song, Sep 2026) and our exact `[V]` vs. `CONDITIONAL` inventory above, how should we phase Cycle 3 execution (`S8`, `S9`, `S10`), and what competing hypotheses exist regarding if/when our current body of results reaches a self-contained scholarly milestone versus requiring further discoveries or proofs first?
