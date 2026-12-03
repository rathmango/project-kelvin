# Cycle 5 Execution Amendment Log (`S14`, `S15`, `S16`)

**Date:** 2026-12-03 UTC  
**Branch:** `research/cycle5`  
**Sealed Pre-Registration Baseline:** `docs/specs/S14_S15_S16_cycle5_specs.md` (commit `483e604`, unchanged)  
**Independent Verification Report:** `docs/verifications/V6_cycle5_audit.md` (Audits `V6A` & `V6B`, Codex `gpt-6.2-sol xhigh`)

This post-seal amendment log records every typographical correction, implementation change, and scope qualification identified during Cycle 5 execution and independent adversarial audit (`V6A-1..V6A-7`, `V6B-1..V6B-4`), leaving the original sealed specification at `483e604` untouched for full auditability.

---

## 1. Spec S14 Amendments (`V6A-1`, `V6A-2`)

1. **Rooted Universal-Cover Phase Alignment (`V6A-1`):**
   - The sealed prose spoke of anchoring `a15Inf`'s canonical root dart at an *arbitrary* hex dart of $M$. As independently proved in `V6A`, `a15Inf`'s fixed canonical root `120` has `Z12` across $\sigma\tau$ while adjacent hex dart `121` has `Z14`, so a fixed source root requires matching phase (`A15PhaseOK M a15RootDart m0`).
   - `KelvinFoam/A15UniversalCoverTheorem.lean` proves BOTH:
     - Pointed aligned-root existence, uniqueness, local cell bijection, and reachability surjection (`a15Inf_universal_covering_unique`, `..._local_cell_bij`, `..._surj`), AND
     - Unpointed global covering existence for EVERY nonempty dart-connected `CellCompleteFoam` satisfying `IsolatedZ12` and `MeridionalHexWaist` (`every_nonempty_connected_model_covered_by_a15Inf`), together with `CellCompleteFoam.unconditional_finite_a15_stoichiometry` (`n14 = 3 * n12 ∧ N = 4 * n12`, discharging `V5A-1`).
   - Scope retained explicitly: combinatorial oriented dart maps under `MeridionalHexWaist` (Euclidean metric realization and distinct-neighbor cell simplicity remain outside the Lean type).
2. **Belt 0 Sampling & Bieberbach Group Annotations (`V6A-2`):**
   - Corrected inline Conway–Rossetti Table 6 comment in `experiments/scripts/run_s14_g0_universal_and_bieberbach.py` (`G2` dicosm $H_1 = \mathbb{Z} \oplus (\mathbb{Z}/2)^2$; `G3` tricosm $H_1 = \mathbb{Z} \oplus \mathbb{Z}/3$ compatible with cubic threefold body-diagonal rotations; only `G5` hexacosm incompatible with cubic `Pm-3n`).
   - Sampled Belt 0 closed leaves total **266** Python leaves (`8` $\mathcal{G}_1$, `98` $\mathcal{G}_2$, `32` $\mathcal{G}_3$, `56` $\mathcal{G}_4$, `72` $\mathcal{G}_6$) plus **1** separate C leaf (`16`-cell Hantzsche–Wendt $\mathcal{G}_6$ quotient of $2\times 2\times 2$ `A15`), all `267/267` covered by geometric `A15`. Noted explicitly that `G0-14` fresh-cell 3-ball search omits non-forced identifications between already developed cells and did not enumerate 1,000 C leaves.
   - `S14 Part B` re-ran all **22** inherited capped $N=13, 14$ tuples (`9` restricted, `13` unrestricted) at uniform `3,000,000` nodes (`0` $b_1 \ge 3$ hits; exact all-tuple uncapped horizon remains $N^* = 12$ in both modes).

---

## 2. Spec S15 Part A Amendments (`V6A-3`, `V6A-4`)

1. **Exact Cubic Monotonicity Sign (`V6A-3`):**
   - The sealed prose wrote $p_3'(\Delta w) > 0$ for $p_3(\Delta w) = V_{12}(\Delta w) - 1$, whereas $V_{12}(\Delta w) = 4(5/8 - \Delta w/2)^3$ is strictly **decreasing** in $\Delta w$ ($p_3'(\Delta w) = -6(5/8 - \Delta w/2)^2 < 0$ for $\Delta w < 5/4$). Both `run_s15_partA_a15_level5_opt.py` and `verify_s15_rational_ldl.py` implement the exact decreasing cubic ($p_3(\underline{\Delta w}) > 0 > p_3(\overline{\Delta w})$) and certify $\Delta w^* = 5/4 - 2^{1/3}$ to width $4.158\times 10^{-112}$.
2. **Self-Contained Rational Certificate Backfill (`V6A-3` CLOSED in `V6B`):**
   - Updated `experiments/results/S15_partA_a15_level5_cert.json` (SHA-256 `61eeaadb023ed84988365d507f353cce52e...`, `889 KB`) and pure-stdlib `experiments/scripts/verify_s15_rational_ldl.py` to persist and verify full entrywise rational radius matrices `R_q`, exact unit-lower-triangular `L_pos_q`, `D_pos_q`, all `194` `off_block_row_bounds_q`, and explicit intensive (`2A/N`) vs 8-cell (`×8`) vs 64-cell (`×64`) eigenvalue normalizations. Independently verified `[P/V]` in `V6B`.
3. **Curved SE `A15` Relaxation & Zero-Shift Inertia Scope (`V6A-4`):**
   - Linear `M1/r2` and `M1/r3` dumps were regenerated via clean `M 1; u; V; conj_grad` BEFORE post-dump `hessian_normal` Ritz spectroscopy so both pass strict `0`-intersection simple-$K_4$ checks (`vol_err <= 3.0e-15`).
   - Added `zero_shift_inertia_audit_V6A4` recording `eigenprobe` counts at `0, 1e-4, 1e-3` on `M1/r2`, `M1/r3`, fresh `p4/r2` (`0` negative eigenvalues at shift `0` on all three), and reloaded `p4/r2` (`3` modes shifted to `-6.78e-6`, `0` below `-1e-4`). Explicit eigenvector overlap attribution and certified curved-facet intersection checks remain open (`[E/U]`).

---

## 3. Spec S15 Part B Amendments (`V6B-1`, `V6B-2`, `V6B-3`, `V6B-4`)

1. **`fast_laguerre.c` Capacity Extension (`V6B-1`):**
   - Extended `experiments/scripts/fast_laguerre.c` from `MAX_N = 96` to `MAX_N = 256` with thread-safe heap allocation (`malloc`/`free`) for dense Newton matrices `J, J_try, A` (updated SHA-256: `42842de6be072e8072d337c121a35e7f4658188a64dab792964c99ae91c24e33`) to support $3\times 3\times 3$ supercells ($N=215, 216, 217$). Independently validated under ASan/UBSan on $N \in \{215, 216, 217, 256\}$ and rejection at $N=257$ in `V6B`.
2. **$3\times 3\times 3$ Laguerre Optimization Scope (`V6B-1`, `V6B-4`):**
   - Executed 2-stage local defect-core (`16` nearest sites + `5D` metric) followed by second-shell (`32` nearest sites + `5D` metric) Laguerre relaxation before SE `M1/r2` + 5D analytic PL stress relaxation (`||G_S||_F = 2.63e-6` on $N=215$, `9.47e-7` on $N=217$). Full-215/217-site Laguerre polish was omitted for runtime; `V6B` independently verified both raw and final PL meshes and confirmed $\Delta E_{\text{PL}}(215) = +0.73021974$ and $\Delta E_{\text{PL}}(217) = +0.70936991$ against matched `A15 N=216` (`5.28845338`). Reported strictly as finite-size matched-PL endpoints (`N=215, 217`), keeping uncontrolled $\Delta E_\infty$ open (`[C/U]`).
3. **Checkpoint Reuse & `p4` Schedule (`V6B-2`, `V6B-3`):**
   - Removed `hessian_normal on` and enabled `conj_grad on; check_increase on;` in `run_matched_p4` so all 40 `p4` rounds converged cleanly (independently reproduced to 15 decimal places in `V6B`).
   - Final execution used `--reuse-converged-sf` for the 6 `S12` basins and `s3t` already converged below `||G_S||_F < 1e-5` on disk, while continuing `Vac-Z14-6c N31 b0` from `1.057e-5` to `8.661e-6`; hence `theta5` in JSON reflects incremental strain relative to the reused checkpoint rather than raw-to-final total strain (`5.98e-4..5.18e-3`, independently reconstructed from $P_{\text{source}}^{-1} P_{\text{final}}$ in `V6B`).
   - No curved `p4` meshes were persisted (`V6B-3`); `V5B-1` and `V5B-6` (for PL pairs) are discharged, while curved equilibrium certification and `V5B-3` historical S12 outer-exit backfill remain open.

---

## 4. Spec S16 Amendments (`V6A-5`, `V6A-6`, `V6A-7`)

1. **Soft-Sphere Potential & `G0-16` Scope (`V6A-5`):**
   - `experiments/scripts/fast_softsphere.c` (SHA-256 `d4fcbffcaf38e63b6f0baba6fc9755b5fa4906ac1fb8c6a9ca548938efcacffc`) evaluates the $C^2$-smooth all-images-within-$r_c$ sum plus $N$-weighted half-space self-images (eliminating tied-shortest-image cusps; shift clip `L_k <= 6` is exact across the entire S16 catalog aspect-ratio range, though not for arbitrarily sheared oblique lattices).
   - `P4_2/mnm::2a+4f+8i+8i+8j` (`sigma`, $N=30$) has **8 DOFs** (`1+2+2+2` site DOFs + `c/a`), not 6 as stated in the sealed prose. Blind 128-start recovery passed bit-for-bit for `sigma` (`5.30133585 -> 5.29430539`) and `C14` (`5.32789932 -> 5.32428258`); `A15` (`Pm-3n::2a+6c`, 0 site DOFs) passed at `5.29695042`, while a separate free-DOF perturbed `A15` sensitivity test was not run (no lower-symmetry cubic/tetragonal subgroup in the 16-group library hosts `A15` with free site DOFs).
2. **SE Finalist Fallback & Closure Qualification (`V6A-6`, `V6A-7`):**
   - All `7/7` saved SE `M1/r2` finalist `.fe`/`.dmp` pairs pass independent `0`-intersection, `vol_err <= 2.9e-14`, and exact reduced simple-$K_4$ multigraph checks, with `0` structures crossing `5.2920` (TCP) or `5.3020` (non-TCP), and all absolute `/Users/` paths sanitized (`0` leaks verified across 54 artifacts in `V6B`).
   - Because the 5 non-TCP finalists used symmetry-breaking site jitter (`1e-3..2e-3`) and `r0`-only CG-driven T1 pops (`0.04..0.22`) beyond the sealed `1e-4` fallback, and because chamber logs store aggregate stage-1 counts and final winning coordinates rather than every per-start trajectory and stage-2b/kick SciPy exit, **unqualified permanent `G9-B` closure and full `V5A-8` discharge remain open at sealed scope (`[V/C/U]`)**; `S16` is recorded honestly as strong blind-`sigma`-calibrated finite-sample negative evidence (`148/178` generic feasible families, `522` verified zero-site-drop chambers, `0` non-`sigma` TCP or sub-`5.3020` non-TCP hits).
