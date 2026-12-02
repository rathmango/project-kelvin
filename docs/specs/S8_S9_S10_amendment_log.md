# Pre-Registration Amendment Log — Cycle 3A (`S8-A`, `S9-A`, `S10`)

**Date (UTC):** 2026-12-02  
**Branch:** `research/cycle3`  
**Audit Reference:** Independent Adversarial L3 Audit `V4A` (`docs/verifications/V4A_cycle3a_audit.md`, Corrections `C1–C15`).

---

## 1. Spec `S10` Amendments (`C1–C6`, `C14–C15`)

1. **`C1` — Converged `Lagrange p=4` on `s10_N12_f13_0_stressfree` (Recurring `V3 R3`):**
   - Entering `lagrange 4` straight from the `M 1` mesh with `g 10` + 5 `hessian_seek` passed the literal `seek3` vs `seek5 < 1e-8` check (`2.6e-10`) while stalling at a non-minimum (`5.3032513250` at `r2`, `5.3032500859` at `r3`).
   - **Amendment:** Replaced stalled values in `S10_part1_stressfree_n12_results.json` with Opus `V4A` converged values obtained via `p3 -> p4` ladder and repeated `g 100 + 3 hessian_seek` rounds until consecutive rounds change $S$ by `< 1e-9`: converged `p4/r2 = 5.3032498977`, converged `p4/r3 = 5.3032498972`, **locked continuum = `5.3032499 ± 1e-7`** (gap to `s6_P42a_curvedopt` = **`-1.183×10⁻⁴ ± 6×10⁻⁷`**). Future SE scripts must require consecutive `g 100 + 3 hessian_seek` round convergence `< 1e-9` (not just `seek3` vs `seek5`).
2. **`C2` — `G10.1` Lattice Gradient Threshold (`|\nabla S| < 1e-4`):**
   - Measured 5D stress gradient is `5.68e-4` (Lead `p2/r1`) and `1.71e-4` (Opus `V4A` `r2` PL), while remaining available strain gain is **`9.0×10⁻⁹`** (Opus `V4A`, positive-definite strain Hessian eigenvalues `1.49–1.80`, ~1,700× smaller than the `P42a` gap).
   - **Amendment:** The `|\nabla S| < 1e-4` sub-criterion sits at the PL/`r2` discretization floor of strain finite differences; `G10.1` is explicitly reported as **"strain-gain criterion met (`9.0e-9 << 1e-6`), gradient sub-criterion not met (`1.71e-4` vs `1e-4`)"**.
3. **`C3` — Richardson Extrapolation & `P-1` Symmetry Tolerance:**
   - The `r2 -> r3` Richardson estimate (`5.303250141`) is downgraded strictly to `[E]` because the `r2` PL dump was unconverged by `2.29e-5` (drift-converged `r2` gives `5.3032578`). Symmetry is reported explicitly as **`P-1 (#2)` within `3×10⁻⁵`** (`r3` inversion residual `2.66e-5`).
4. **`C4`–`C6` — `G10.2` Pure-Rational Certifier (`[P]` PASS):**
   - **`C4`:** Spec `S10` §1 named Kelvin `r3/r5` while `G10.2` wrote `r3/r4 < 5.30638`; Kelvin `r3` (`5.3064336634`) does **not** meet `< 5.30638` (met at **`kelvin_r5` = `5.3062859734` `[P]`**). Recorded explicitly in `S10_part2_rational_certificates.json`.
   - **`C5`:** Clarified that the `[P]` upper bound is proved strictly by the library-free exact rational ceiling witness sum (`4 r_t^2 >= ||e1 x e2||^2` in `fractions.Fraction`), with `mpmath.iv` serving as an independent 50-digit cross-check; added explicit `all_verts_distinct_mod_Z3` assertion and per-benchmark threshold comparison to `certify_rational_pl_foam.py` and `S10_part2_rational_certificates.json`.
   - **`C6`:** Added exact cell-inventory extraction directly inside `certify_rational_pl_foam.py` (matching Opus `V4A` §3.5 across all four benchmark topologies) so the Proposition I cell inventory is certified directly from the exact rational bundles.
5. **`C14`–`C15` — Durable Evidence & `eigenprobe` Exclusion:**
   - `*.dmp` remains `.gitignore`d; the git-tracked self-contained exact-rational witness bundles in `structures/certificates/*.json.gz` serve as the permanent durable `r3`/`r4`/`r5` geometry evidence. `eigenprobe` inertia counts are never cited as stability evidence (known off-by-one torus constraint artifact).

---

## 2. Spec `S8-A` Amendments (`C7`)

- **Post-`V4A` Bridge Upgrade (`Z13Halo.lean`):** Added `pentNbr` fields to `PureCellSimpleFoam` and proved **`z13_cell_z12_pents_le_8`** and **`foam_z13_halo_pent_cap_derived : F.totalZ13toZ12Pents ≤ 8 * F.countZ13`** (`0 sorry`, axioms `[propext, Quot.sound]`), deriving the per-cell and global `≤ 8` pentagon cap directly from `foam_z13_dimer_twisted_and_forbids_z12` rather than assuming it!
- **Exact Scoped Claim Language (`C7`):**
  - *Theorem 1 (`Z13Unique.lean`):* Kernel-checked exhaustive run of the 4-wheel disk-peeling enumerator with zero fuel exhaustion (`Option` sentinel); enumerator completeness is argued informally and cross-validated `[V]` against `plantri 5.5` for `n = 11..16` (`0, 0, 1, 1, 3, 5`).
  - *Theorems 2 & 3 (`Z13Halo.lean`):* Formalized relative to the incidence interface `PureCellSimpleFoam` (`eqNbr_no_66`, `eqNbr_has_hex`, `pentNbr_eq0/1`) and face-accounting conservation sums (`PureFoamFaceAccounting`), scoped strictly to the pure cell alphabet `{Z12(0,12,0), Z13_iso_0, Z14(0,12,2)}` (does NOT apply to foams containing `Z14(2,8,4)` or `Z14(1,10,3)` such as `N12_f13_0` or `P42a`).

---

## 3. Spec `S9-A` Amendments (`C8–C13`)

1. **`C8` — Persisted Basin Scope:** `S9A_persisted_N12_to_16_basins.json` persists all `153` deduplicated triangle-free topologies with `S_Lag <= 5.342` (full coordinates, periods, and surrogate scores, bit-reproducible in `V4A`), rather than all `2,281` unfiltered raw hops (amended from `"ALL local minima"` to `"all 153 deduplicated triangle-free topologies <= 5.342"`).
2. **`C9` — Direct `P21c_b01` Test Completed:** Regenerated exact `s6_P21c_4x4e_N16_b01` (`seed=202622511, hop=2`, `S_Lag=5.337698`, true SE `5.322626`, `hz_min_eig=-0.013043`): old unguarded `exact_quad` predicted `5.297077` (error `-0.02555`, false sub-5.300 positive); `ns_psd_quad` predicts `5.333729` (error `+0.01110`, 2.3× reduction, eliminating the sub-5.300 blowup completely) and `gn_quad` predicts `5.328688` (error `+0.00606`). Explicitly disclosed that while the catastrophic sub-5.300 blowup is eliminated, `P21c_b01`'s error (`0.0111`) does not meet the `< 0.005` pre-registered target.
3. **`C10` — Regularization Formula:** Implemented modified-Newton negative-eigenvalue clamping (`max(|λ|, 0.1)` for `λ < 1e-4`, trust-region cap `Δ_max = 0.08`) on `Z^T H Z` rather than a uniform shift, preserving bit-identical predictions on all 12 PSD calibration foams (`Spearman(delta) = 0.9286`).
4. **`C11` — Dual SE Handoff:** Code relaxed `P42a[:2] ∪ top-18 by S_hat_ns_psd ∪ up to 15 basins with S_Lag <= 5.325` (`22` basins total, leaving `15` basins in `(5.325, 5.330]` with `S_hat_ns_psd >= 5.3150` unrelaxed; docstring fixed to match code). Per `V4A` §5.7, the `0 non-FK < 5.3000` KILL holds `[V]` (scoped to the 936-start Laguerre campaign).
5. **`C12` — Calibration Metrics Recorded:** Added `ns_psd_quad` (`Spearman = 0.9286`, PASS) and `ns_psd_nl` (`0.9066`, FAIL `< 0.92`) to `S6_surrogate_calibration.json`.
6. **`C13` — Superseding `C025`:** `CLAIM_LEDGER.md` supersedes `C025`'s irreproducible `2,256 / 165` `S6` log figures with `S9A`'s bit-reproducible `2,281 minima / 153 distinct triangle-free topologies` and upgrades `C2-H3` to `VERIFIED KILL [V]` (scoped to the 936-start $N=12..16$ Laguerre campaign).

---

## 4. Cycle 3B Amendments (`S8-B`, `S9-B` — Independent Codex `gpt-6.2-sol` `xhigh` Audit `V4B`, `B1–B8`)

**Audit Reference:** `docs/verifications/V4B_cycle3b_audit.md` (`dispatch:ctx_7b65f1fbf70c`, `codex` / `gpt-6.2-sol` / `xhigh`, Quota Fallback 2 after Claude Code Opus hit its weekly limit).

1. **`B1`–`B2` — `S8-B` Local-Ball SAT Scope (`G8-B` Universal No-Go NOT Claimed):**
   - Archived DIMACS CNFs and RUP proofs (`1B`: 148 vars, 1,138 clauses, 100 RUP adds + 81 dels; `1C`: 120 vars, 656 clauses, 71 RUP adds + 58 dels; zero non-RUP RAT steps) are independently verified **`[P]` UNSAT for the deposited distinct-Shell-2-label local-ball formulas**.
   - **Amendment:** Withdrew the unconditional universal cell-simple No-Go wording for `1B`/`1C` because `288/496` Shell-2 pairs do not share a common core neighbor (while `V4B` verified all `288` single-pair mergers individually give `190` empty-domain + `98` UNSAT, simultaneous multi-mergers and non-fixed 1-shell identifications were not exhaustively enumerated). Sub-case `1A` (94 interior cells: `80×Z12 + 2×Z13_iso_0 + 12×Z14`, `634` tets, `54` boundary vertices) was independently verified by elementary free-face collapses to be a **PL 3-ball `[P/V]`**, refuting any purely combinatorial 3-shell local obstruction for unrestricted `{Z12, Z13_iso_0, Z14(0,12,2)}`. Sub-cases `1D`/`1E` are reported strictly as projected SAT (no glued witness exported).
2. **`B3`–`B4` — `S8-B` Periodic Zipper Search (`G8-B` Bounded $N \le 28$ No-Go NOT Claimed):**
   - `V4B` independently proved the `A15 (2,0,6)` positive control has exact integer Smith Normal Form $H_1 = \mathbb{Z}^3$ (zero torsion) and an explicit rank-3 $\mathbb{Z}^3$ cocycle (`d_2^T K = 0` exact), and re-exhausted 8 `Sweep 2A` tuples (`N=2..12`) with both original DFS and an alternate un-pruned traversal (`0` `b1 >= 3` leaves).
   - **Amendment:** Scoped **exhaustive UNSAT (`[V]`) strictly to `Sweep 2A` $N \in [2, 12]$ (`161/161` uncapped tuples with positive even $n_{13}$, `0` `b1 >= 3` gluings)**; all capped tuples in `Sweep 2A` (`N=13..14`: `26/91` capped), `Sweep 2B` (`157/196` capped), and `Sweep 2C` (`1,094/1,256` capped) are reported strictly as bounded-node searches with `0` witnesses found (neither bounded $N \le 28$ No-Go PASS nor constructive KILL is claimed). Patched `fast_foam_zipper.c` to reject queue overflow (`MAX_D * 2`) and handle unanchored same-type first pairings cleanly.
3. **`B5`–`B6` — `S9-B` Parts 1–2 Primal 4D LP (`G9B-0 PASS`) & Flip-Annealing Scope:**
   - `V4B` independently re-verified `G9B-0` with **exact rational Farkas certificates** over $\mathbb{Q}$ for the `N=12` 2–3 flip negative control (`12` positive rational multipliers, exact zero weight residual, height margin `-0.059872987716`, literal determinant margin `-0.063832666`, volume error `0`) and all three spot-checked candidates (`nr_004`, `nr_014`, `nr_020`).
   - **Amendment:** Clarified LP margin convention (height margin vs. literal `det` margin), fixed `P42a_N16 -> P42a_N14` naming (`P42a` has `14` primitive cells), preserved strict Tier-1 vs. Tier-2 vs. Tier-3 separation (`V3 R10` Tier-1 primal tautology broken; dual Tier-2 and global Tier-3 cautions remain), and disclosed protocol deviations (determinant floor + native barycentric resolution + face-size penalty instead of `r0.5` face-centroid KKT, `9` unevaluated signatures out of `61`). Among the `52` executed SE runs across `N in {8, 10, 12, 13, 14, 15, 16}`, `51` were flagged unzip/collapse (`nr_004` at `5.292186` confirmed collapsed with `min_edge = 3.45e-9`) and `1` (`s9b_nr_014`, `N=12`) was independently verified embedded with `0` improper intersections at **`5.312525834529`** (`> 5.30325`).
4. **`B7` — `S9-B` Part 3A Kim `N56` Audit Locked (`[V]`):**
   - `V4B` confirmed byte-for-byte SHA-256 identity of `N56.cgd` against Dutour Sikirić et al. (2010) Zenodo archive (`9111700b...`), matched **all 512 directed periodic contacts with 0 symmetric difference**, and independently reproduced `M 1 r2 = 5.29411965` (`0/156,540` intersections), **`M 1 r3 = 5.29403453`** (`0/565,860` intersections), **`p4/r1 = 5.2940064723`**, **`p4/r2 = 5.2940064677`** (agreeing within `5e-9`).
   - **Amendment:** Fixed `half_face_gon_hist -> physical_face_gon_hist` label (`228` pentagons + `28` hexagons are physical interfaces), distinguished Kim's two estimates (`5.294032` catalog vs. `5.294000` SE extrapolation), and disclosed measurable residual tetragonal stress at the archived `c/a = 9.45328` (`h = -0.001` drops `p4/r1` to `5.29400192`, quadratic estimate `≈ 5.29399996 [E]`, confirming `s^2 t < N56 < sigma`).
5. **`B8` — `S9-B` Part 3B Wyckoff Sweep Recount (`G9-B` Combined Sealed KILL NOT Claimed):**
   - `V4B` verified 13/16 space-group Hall settings and identified 3 crystallographic defects in `run_s9b_highsym_wyckoff_and_n56.py` (`P6_3/mmc` #194 missing `+c/2` on swap, `P4_2/mmc` #131 `4k` at `z=1/4` instead of `1/2`, `I4_132` #214 `24g`/`24h` swapped), plus `76/171` attempted families having `< 4` DOFs (leaving only `95` nominal attempts — `76` usable after excluding buggy `#194` & `#131 4k` — meeting the sealed `4–12` DOF floor, below the required `120`, with only `16` relaxed in SE and `6` geometry-flagged).
   - **Amendment:** Patched all 3 crystallographic defects, enforced `4 <= n_dof <= 12`, switched to 27-shift minimum-image distance and deterministic `sha256` seeding in `run_s9b_highsym_wyckoff_and_n56.py` for future prospective reruns. Withdrew any combined sealed `G9-B` KILL claim; recorded the executed exploratory Wyckoff counts honestly (`0` non-TCP `< 5.3020`, `0` standalone non-`s^k t` TCP `< 5.2935` among the `16` SE-relaxed families, `sigma` positive control independently replayed at `M 1 r2 = 5.2943053`, best non-TCP `I4_1/amd 16f+16f+16h+4b+8e` at `5.3416468`).
