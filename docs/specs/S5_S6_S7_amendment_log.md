# Cycle 2 Sealed Pre-Registration Amendment & Deviation Log (`S5`, `S6`, `S7`)

- **Branch:** `research/cycle2`
- **Sealed Specs Commit:** `f6c19d8` (committed BEFORE writing or executing any Cycle 2 experiment scripts, per `assay` I4).
- **Updated Post-Opus-V3 Audit:** Incorporating all 12 corrections (`R1`–`R12`) and §9 omissions identified in `docs/verifications/V3_cycle2_experiments_audit.md`.
- **Date (UTC):** 2026-12-02

---

## 1. Spec S5 (`C2-1`) Deviations, Corrections & Supplements

1. **Added 3D Simplicial 2-Shell Link-Gluing & A-Cap AC-3 Check (`s5_z13_dimer_obstruction.py`, `R9`):**
   - Extended the pre-registered 1-shell degree-tuple check to a 3D tetrahedral complex link-gluing check plus bitmask AC-3 joint closure across `A`'s 8 cap cells `A5..A12`.
   - **Opus V3 `R9` Scope Clarification:** Joint pairwise consistency was enforced ONLY across `A`'s cap (`A5..A12`); `B`'s cap (`B5..B12`) and `X`-cells were checked individually, NOT jointly with `A`'s cap. Therefore **`G5.1` is CONDITIONAL**: the obstruction theorem is not established (`C2-H1` unproven, NOT falsified); exact statement is *"no local obstruction detected through 1 shell (exact) and 2 shells (partially joint on A's cap)"*.
2. **Track 5A/5B Powell Budget Cap (`run_s5_dimer_and_t1b.py`):**
   - Replaced `maxiter=140` with explicit `maxfev=1500..2400` caps. Track 5A produced 0 pure `{Z12, Z13(1,10,2), Z14(0,12,2)}` foams (`min S_Lag = 5.36897`), making the 5A KILL vacuous.
3. **Stability Classifier Retraction & Correction (`R6`, `V3 §3` & `§9.4`):**
   - Our initial `stability_audits_below_5_305` script wrongly marked all 6 sub-`5.305` states (including three stable `N12_f13_0`-topology states with `r2` min edge `≈ 0.034`) as `stable_local_min: false` based on `r2` Ritz values near `-0.01`.
   - Opus `V3` proved `r2` Ritz values near `-0.01` on these Laguerre-derived meshes are numerical factorization artifacts (SE `saddle` moves area by only `~1e-11`, and they vanish at `r3`).
   - **Correction (`R6`):** Retracted `stable_local_min: false` for the three `N12`-topology states. Re-based the `G5.2` KILL of `5B_comp_A15_2x1x1_N16_f17_a22` (`5.30085` fixed-topology) strictly on Opus-confirmed physical instability: a collapsed triple edge from `r0` (`6.76e-11`, `4.5e-14` after 1,800 `g` steps), SE `r3` `saddle` lowest eigenvalue `-0.936`, and `t; o;` unzipping (`5.3011 -> <= 5.29808` heading to `A15`).

---

## 2. Spec S6 (`C2-2`) Deviations, Corrections & Supplements

1. **Gate `G6.0` Exact `r0.5` Triangulation & Screening Guard (`plateau_surrogate.py`, `R8`):**
   - Included foam edge midpoints (2 transverse DOFs) in addition to foam vertices (3 DOFs) and face centroids (1 normal DOF) with zero fitted parameters — a disclosed modelling choice motivated by `BCC`'s symmetry-fixed vertices/centroids. Passed `G6.0` (`Spearman(delta)=0.9286`, `Spearman(S_SE)=0.9725`, `MAE=1.44e-3`, max cal error `3.84e-3` on `BCC`).
   - **Opus V3 `R8`:** On out-of-calibration `s6_P21c_4x4e_N16_b01`, the unconstrained exact-Hessian quadratic erred by `0.0256` (`5.2971` predicted vs `5.3226` true) due to an indefinite Hessian mode. Updated `run_s6_p42a_and_curved_search.py` to guard `exact_quad` against `delta_gn_quad` (strictly PSD Gauss–Newton) and always combine flat `S_Lag <= 5.330` handoff alongside surrogate ranking.
2. **Optimizer Switch & Provenance Failure (`R7`, `V3 §6` & `§9.1`):**
   - Initial 1,086-start `Powell` run failed to converge 40–50D triclinic starts (only 21 trivial `BCC`/`A15` basins below `5.335`). Switched to `L-BFGS-B + basin-hopping` (`936` starts = `2,256` local minima, `165` distinct triangle-free topologies logged to `task-1074.log`).
   - **Transparent Provenance Failure (`R7`):** After the 15-basin SE relaxation completed, a `KeyError: 'total_area'` exited before writing JSON; subsequent `polish_s6_p42a.py` / `finalize_s6_p42a_audit.py` copied the 15-row table and summary counts from `task-1074.log` as literals and overwrote `S6_p42a_and_curved_search_results.json`, leaving no raw basin JSON artifact in `experiments/results/`. Therefore **`G6.2` is recorded strictly as `CONDITIONAL KILL`** (until/unless regenerated with `S6_raw_search_basins.json` saved). `run_s6_p42a_and_curved_search.py` has now been patched to write `S6_raw_search_basins.json` before SE handoff.
3. **`P42a` High-Precision Audit Corrections (`R1`–`R5`, `R12`, `V3 §5.5` & `§9.2/3/6/7`):**
   - **Unconverged `p4` on `r2` (`R3`):** Our initial `finalize_s6_p42a_audit.py` printed `p4/r2 = 5.30336924`, which Opus `V3` proved was an unconverged `hessian_seek` stall coinciding with converged `p3/r2` (`5.30336924`). Replaced with Opus-verified converged values: `p4/r2 = 5.3033687751`, `p4/r3 = 5.3033683037` (`qdiff <= 1.4e-14`), locked continuum **`5.3033682 ± 5e-7`**, dumped `r3` PL UB **`5.3034410329`** (0/224,895 self-intersections, Ritz-stable at `r3` `+4.20e-3`, `"Not a saddle point"`).
   - **`saddle` Order Bug (`R4`):** Initial Run 1 executed `ritz; saddle;` before `lagrange 4` (harmless here at `~2e-11`, but wrong order). Fixed all scripts to NEVER run `saddle` before a measurement.
   - **Preserving Dumps (`R5`):** Generated and preserved `structures/candidates/dumps/s6_P42a_curvedopt_r2.dmp` and `r3.dmp` locally (gitignored per `*.dmp`) plus tracked `structures/candidates/stl/s6_P42a_curvedopt_M1_r2.stl`.
   - **Retraction of "Zero-Stress Verified for Both" (`R12`):** Our 1% finite-difference strain probe missed residual lattice stress in `s3_uncon_N12_f13_0_curvedopt`. Opus `V3`'s 5D central-difference stress/Hessian audit confirmed `s6_P42a_curvedopt` IS stress-free (`|grad S| = 1.5e-3`, Newton gain only `-7.4e-7`), whereas `N12_f13_0` retains `|grad S| = 9.6e-3` with a verified realized Newton lattice-relaxation gain of **`-2.66e-5`** (`≈ 5.303250 ± 3e-6` `[E]`), widening the `P42a - N12` gap from `+9.19e-5` to `≈ +1.18e-4`.
   - **Identity Wording (`R2`):** `s6_P42a_curvedopt` is strictly described as an *"independent `C2/c` reconstruction consistent with every published invariant of Gabbrielli's (2009) `P42a`"* (`N=14`, cell inventory, `spglib C2/c #15` to `symprec=1e-4`, `<F>=13.714`, 3-decimal cost `5.303`), not exact coordinate identity (since Table 3 coordinates were garbled in the accessible mirror).

---

## 3. Spec S7 (`C2-3`) Deviations, Corrections & Scoping (`R10`, `V3 §7` & `§9.5`)

1. **LP Gauge Correction:** Corrected initial overconstrained gauge (`a_0 = 0`) to pin only the true weight-shift gauge `b_0 = 0` (`a_0` free).
2. **Tautology & Scoping Disclosure (`R10`):**
   - `run_s7_inverse_laguerre_gate.py` evaluates the Aurenhammer LP on **flat Laguerre `.fe` exports** of foams that were themselves generated from Laguerre diagrams; therefore `15/15` LP feasibility is tautological by construction, and the random-vertex negative control tests face coplanarity rather than non-Laguerre convex combinatorics.
   - Only `check_seed_vs_se_topology` (body-pair set check at `r2`, strengthened by Opus `V3`'s independent full cell-type and face-inventory check from flat to `r3` on `N12_f13_0` and `P42a`) provides non-tautological information.
   - Accordingly, **`G7.1` is `CONDITIONAL`**: the `FAST_EXIT_KILL` of `C2-H5` is a legitimate pre-registered scoping decision, NOT proof that competitive non-Laguerre foams do not exist.
