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
