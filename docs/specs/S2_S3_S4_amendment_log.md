# Sealed Pre-Registration Amendment & Deviation Log — Cycle 1 Specs S2, S3, S4

- **Applies to:**
  - `docs/specs/S2_metric_free_fk_intergrowths.spec.md` (sealed in commit `d318f2e`)
  - `docs/specs/S3_laguerre_global_discovery.spec.md` (sealed in commit `694f2da`)
  - `docs/specs/S4_evolver_t1_surgery.spec.md` (sealed in commit `694f2da`)
- **Triggered by:** Independent L3 Adversarial Audit `docs/verifications/V2_cycle1_experiments_audit.md` (Claude Code Opus `xhigh`, item `R7` plus `R1`, `R2`, `R8`).
- **Date (UTC):** 2026-12-02

Per `assay` sealed-spec discipline (I4), sealed specs are immutable after commit; every execution deviation discovered during implementation or audit is recorded transparently here with its exact impact on PASS/KILL gates.

---

## 1. Spec S2 (`C1-1`) Deviations

1. **Flat-only metric optimization in `run_s2_fk_intergrowths.py` (`R7`, `C-H2c`):**
   - *Sealed spec (§2.2):* Stated optimizing lattice ratios on both $S_{\text{Lag}}$ and relaxed Surface Evolver $S_{\text{cell}}$.
   - *Actual execution:* `optimize_metric_laguerre()` minimized flat equal-volume $S_{\text{Lag}}$ only, then relaxed the resulting lattice in Surface Evolver (`M 1 r2` + `Lagrange p=3`).
   - *Impact:* Leaves a tiny curved-lattice gain (~`2.5e-5` on `Z`, matching Kim Nov-2026 `Z = 5.306703` vs our `5.306728`) unrealized; does **not** alter `G2.1` (`H` drop `-1.172e-3`), `G2.2` (`H5` KILL, slope `+0.0539`), or `σ < H` ranking.
2. **A15–$\sigma$ commensurate intergrowths (`R7`):**
   - *Sealed spec (§1.3):* Mentioned "plus `A15`–`sigma` commensurate intergrowths if constructed".
   - *Actual execution:* Not constructed in Cycle 1; only the Sadoc–Mosseri `s^k t` ($k=0..4$) series was executed. (Opus V2 independently confirmed positive defect slopes across other TCP intergrowths from the Nov-2026 catalogue: `sigma` `+0.044`, `K` `+0.047`, `F` `+0.049`, `N56` `+0.054`, `J` `+0.059`.)
3. **Surface Evolver relaxation solver & PL-UB provenance (`R2`, `R13`):**
   - *Actual execution:* Initial `run_s2_fk_intergrowths.py` run hit SE translation-null-mode divergence under unguarded raw `hessian` (`check_increase off`); fixed cleanly by switching `relax_fe_in_evolver()` to line-search-only `hessian_seek` + `g 15` in Lagrange mode (`R13`). Subsequent `g 2` polish before `dump` caused printed M1 areas to differ from dumped-mesh PL UBs by $\sim 10^{-8}$; fixed in `laguerre_periodic.py` (`g 2` now precedes the printed `SE_M1` line), and all locked Cycle 1 PL UBs cite the exact **dumped-mesh** values audited in `V2`.

---

## 2. Spec S3 (`C1-2`) Deviations

1. **Unconstrained restart budget (`R7`):**
   - *Sealed spec (§2.2):* Specified $\ge 40$ restarts per $N$ in Regime A.
   - *Actual execution:* Initial run crashed on macOS `multiprocessing.spawn` lambda pickling at the start of Phase 1B after completing 48/36/28 restarts in Phase 1A (`1,461` local minima, `193` distinct topologies). The fixed re-run used `36` ($N\le 8$), `24` ($N=9,10$), and `18` ($N=12$) restarts (`790` local minima, `143` distinct topologies) to complete cleanly within wall-clock budget.
   - *Impact:* Both runs rediscovered `BCC`, `Z`, `A15` (`G3.1 PASS`), and the exact same headline $N=12$ `F=13` foam `s3_uncon_N12_f13_0` (`S_Lag = 5.317621`). Expanding $N \ge 12$ restarts is a Cycle 2 opportunity.
2. **Regime B (`beta-Mn`) ledger inclusion (`R7`):**
   - *Actual execution:* `s3_wyck_betaMn_N20` (`P4_132`, $N=20$, `S_Lag = 5.332527 -> S_SE = 5.321865`, $\Delta_{\text{relax}} = 0.010662$) was evaluated in Surface Evolver in a separate command outside `S3_global_discovery_results.json`'s `se_evaluated_candidates` list, though its `.fe`, `.dmp`, `_cells.json`, and `_geom_audit.json` are stored on disk and independently verified in `V2`.
3. **Lagrange mislabeling bug in `polish_s3_n12_discoveries.py` (`R1`):**
   - *Bug caught by Opus V2:* `S_Lag_p3_r2` and `S_Lag_p4_r3` in the initial `S3_n12_f13_curvedopt_results.json` both stored the `p=4` on `r=2` value (`5.303277326`).
   - *Fix applied:* Script patched (`S_Lag_p4_r2` and `S_M1_r3_pl_upper_bound_dumped` explicitly labeled), and the locked Cycle 1 continuum estimate of `s3_uncon_N12_f13_0_curvedopt` updated to Opus V2's independently verified `p=4` on `r=3` value **`5.3032764 ± 5e-7`** (`dRelax = 0.0143445`, dumped PL UB **`5.3033423281`**).

---

## 3. Spec S4 (`C1-3`) Deviations

1. **Protocol `T1-B` skipped & lattice relaxation scope (`R7`, `R8`):**
   - *Sealed spec (§2.2):* Included Protocol `T1-B` (exact 2–3 / 3–2 Pachner flip sequences on the dual Delaunay complex with outer lattice optimization).
   - *Actual execution:* Only SE `pop_edge_to_tri` (`Protocol T1-A`) at `r=0` + two fixed tetragonal stretches (`±15%`) were executed.
   - *Impact & Honest Scoping (`G4.1 CONDITIONAL`):* Single `pop_edge_to_tri` creates triangle-bearing $Z_{13}(f_3=1, f_4=0, f_5=9, f_6=3)$ cells rather than target quadrilateral $Z_{13}(f_4=1, f_5=10, f_6=2)$ cells, and the paired pop (`E0 + adj E2`) left two triangles (`3:2`) instead of a clean triangle-free 4-gon. Therefore, the S4 **KILL** applies strictly to the **executed A15-adjacent single/paired `edge -> triangle` T1 basin** (`0/14` stable; independently verified at `r=1` in V2), NOT to triangle-free `Z13(1,10,2)` or general non-Laguerre foams.
2. **Labeling fixes in `S4_evolver_t1_results.json` (`R8`):**
   - `has_f13` conflated triangle-bearing $Z_{13}(1,0,9,3)$ with quadrilateral $Z_{13}(0,1,10,2)$, and SE's `pop_edge_to_tri_count` resets per command (recording only the last pop). Recorded transparently here; any Cycle 2 T1 surgery will track exact `(f3,f4,f5,f6)` cell types and execute triangle-free Pachner sequences (`T1-B`).
