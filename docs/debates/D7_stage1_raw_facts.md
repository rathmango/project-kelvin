# Debate D7 — Stage 1: Raw Verified Facts Only (Strict Zero-Anchoring)

**Date:** 2026-12-03 UTC  
**Branch:** `research/cycle5`  
**Audit Basis:** `docs/verifications/V6_cycle5_audit.md` (Audits `V6A` & `V6B`, Codex `gpt-6.2-sol xhigh`), `docs/CLAIM_LEDGER.md` (`C001–C045`).

> **Zero-Anchoring Notice:** This file contains ONLY raw verified facts, independent audit verdicts (`[P]`, `[V]`, `[E]`, `[C]`, `[U]`), exact mathematical/geometric constraints, and previously killed dead-ends through Cycle 5. It deliberately omits any Lead Researcher hypotheses, candidate mechanisms, or Cycle 6 proposals.

---

## 1. Locked Baselines & Historical Records (`C001–C041`, Audited `V1–V5`)

- **Normalization:** Intensive equal-volume per-cell surface area $S = (2A/N)(N/|\det P|)^{2/3}$ (each shared interface counted once in $A$, unit cell volumes $V_i = 1$).
- **Weaire–Phelan `A15` (`Pm-3n`, $N=8$, `2 Z12 + 6 Z14`):** Continuum `[V]` `5.28833899 ± 1e-8`; pure-rational `[P]` PL upper bound `5.28834731315` (`M1/r4`); exact flat equal-volume Laguerre `[P]` `5.296950417263704482241...`.
- **Kelvin (`Im-3m`, $N=2$, `2 Z14(6q, 8h)`):** Continuum `[V]` `5.30627602 ± 1e-8`; pure-rational `[P]` PL upper bound `5.30628597341` (`M1/r5`).
- **Lowest verified standalone periodic non-TCP foam (undiluted, $N=12$, $P\bar{1}$):** `s10_N12_f13_0_stressfree` (`1 Z12 + 2 Z13 + 9 Z14`, quad-bearing) with `[P]` PL upper bound `5.30331576963` and continuum `[V]` `5.3032499 ± 1e-7` (below Gabbrielli 2009 `P42a` `5.3033682 ± 5e-7`, `[P]` PL UB `5.30344103297`).
- **Sadoc–Mosseri `s^k t` intergrowths (`I4/mmm`):** `s^2 t` (`N=23`, `5.29300`), `s^3 t` (`N=31`, `5.29181173`, excess wall energy $\Delta E_{\text{wall}} = +0.107655$), `s^4 t` (`N=39`, `5.2911035`). All approach `A15` from above as $+0.1077/N$.
- **Previously killed / resolved dead-ends (Cycles 1–4):**
  - `Z13` cell geometry uniqueness (`Z13Unique.lean` `[P]`) and `Z13` 1-shell halo non-existence (`Z13Halo.lean` `[P]`): zero quad-free simple foams contain a `Z13` cell.
  - `Z14` unique `{5,6}` prototype (`Z14Unique.lean` `[P]`).
  - `S5A` `Z16` cell splitting, `S5B` ad-hoc $\Delta N = 0$ T1 flips in `A15`, `S9-A` unconstrained $N=7..16$ Laguerre annealing (`153` topologies, none beating `A15`), `S13A` topology-locked SE on `20` Tier-1 non-regular triangulations (`0` non-Laguerre survivors `< 5.305`; `s9b_nr_014` proved exact Tier-3 regular over $\mathbb{Q}$ in `V5A`).
  - `S11C` flat Laguerre twin/stacking-fault probes on `(100)`, `(110)`, `(210)` slabs (`19/19` non-degenerate faulted point sets yield quads; `4` degenerate).

---

## 2. Raw Verified Results of Cycle 5 (`V6A` & `V6B`, `C042–C045`)

### 2.1 Spec S14 — Lean 4 Universal-Cover Rigidity of `A15`, Belt 0 Bieberbach Classification, & `3M` Zipper
- **Lean 4.36 Kernel Proofs (`[P]`, zero `sorry`/`admit`/`native_decide`, standard axioms `[propext, Classical.choice, Quot.sound]` only):**
  - `KelvinFoam/A15UniversalCoverData.lean`, `KelvinFoam/A15UniversalCover.lean`, `KelvinFoam/A15UniversalCoverTheorem.lean` build with `0` errors and `0` warnings.
  - **`CellCompleteFoam.unconditional_finite_a15_stoichiometry` (`[P]`):** For every finite `CellCompleteFoam (Fin N)` satisfying `IsolatedZ12` (no `Z12`–`Z12` face) and `MeridionalHexWaist` (no equatorial pent–pent waist dart on any `Z14` hex edge), `n14 = 3 * n12 ∧ N = 4 * n12`. Directly derives the `20` `Z12`-facing darts per `Z14` (discharging `V5A-1`).
  - **Universal Covering Theorems (`[P]`):** Constructs `a15Inf` (dart space $\mathbb{Z}^3 \times \mathrm{Fin}\,552$, independently verified in `V6A` to match all `552` darts and lattice gains of geometric Weaire–Phelan `A15`) and proves:
    - Pointed aligned-root existence, uniqueness, type preservation, local cell chart bijection, and reachability surjection (`a15Inf_universal_covering_unique`, `..._local_cell_bij`, `..._surj`) whenever `A15PhaseOK M a15RootDart m0` holds. (Note `V6A-1`: anchoring fixed canonical dart `120` at an *arbitrary* hex dart is false because adjacent hex darts `120`/`121` have distinct $\sigma\tau$ neighbor types `Z12` vs `Z14`.)
    - Unpointed global theorem **`every_nonempty_connected_model_covered_by_a15Inf`**: every nonempty dart-connected `CellCompleteFoam` satisfying `IsolatedZ12` and `MeridionalHexWaist` admits a global type-preserving local-cell-bijective covering surjection from `a15Inf`.
  - **Scope limitations explicitly logged (`V6A-1`):** `CellCompleteFoam` models combinatorial oriented dart maps; `MeridionalHexWaist` is an explicit incidence hypothesis (its Euclidean necessity for equal-volume flat/curved foams is NOT proved in Lean; recall the closed 8-cell non-meridional Löbell-type quotient with $H_1 = \mathbb{Z}$ and doubled cell-pair contacts from `S11`), and distinct-neighbor cell simplicity / Euclidean metric realization are outside the Lean type.
- **Belt 0 Bieberbach Quotients (`[P/V]`, `V6A-2`):**
  - The 16-cell `Belt 0` first C leaf ($V,E,F,N = 92,184,108,16$, $H_1 = \mathbb{Z}/4\oplus\mathbb{Z}/4$) is independently verified to be the exact 4-fold **Hantzsche–Wendt ($\mathcal{G}_6$, $P2_12_12_1$)** quotient of $2\times 2\times 2$ `A15` (`4416` source darts, Klein-four free screw lifts `(I, (0,0,0))`, `(diag(-1,-1,1), (0,1,1))`, `(diag(-1,1,-1), (1,1,0))`, `(diag(1,-1,-1), (1,0,1))` mod $2\mathbb{Z}^3$).
  - All **`266/266`** sampled Python Belt 0 closed leaves (`8` $\mathcal{G}_1$ torocosm $\mathbb{Z}^3$, `98` $\mathcal{G}_2$ dicosm $\mathbb{Z}\oplus(\mathbb{Z}/2)^2$, `32` $\mathcal{G}_3$ tricosm $\mathbb{Z}\oplus\mathbb{Z}/3$, `56` $\mathcal{G}_4$ tetracosm $\mathbb{Z}\oplus\mathbb{Z}/2$, `72` $\mathcal{G}_6$ Hantzsche–Wendt $(\mathbb{Z}/4)^2$) plus the `1` C leaf admit finite geometric `A15` covers (`267/267`).
  - `G0-14` fresh-cell 3-ball search gave `3` solutions at shell 1 (unfixed root), `1` solution with `0` branches at shells 2 and 3 (`216` cells = `52 Z12 + 164 Z14`, isomorphic to `A15`); `V6A-2` notes fresh-only search does not test non-forced identifications between already developed cells.
- **Uniform `3M` $N=13, 14$ `{Z12, Z14}` Periodic Zipper (`[V]`):**
  - Re-ran all `22` inherited capped $N=13, 14$ tuples (`9` restricted `no-Z12-Z12`, `13` unrestricted) at `3,000,000` nodes: `0` new $b_1 \ge 3$ manifolds.
  - At $N=13$ in `no-Z12-Z12`, all mixed tuples `(1,12), (2,11), (3,10)` exhausted cleanly (`0` manifolds); only pure-`Z14` `(0,13)` caps. In unrestricted $N=13$, `(0,13)` and `(1,12)` cap. At $N=14$, `(0,14), (1,13), (2,12)` cap in both modes.
  - Verified all-tuple uncapped search horizon remains **$N^* = 12$** in both modes (`A15` is the unique `{Z12, Z14}` $b_1 \ge 3$ manifold for $N \le 12$, even without forbidding `Z12`–`Z12` contacts).

### 2.2 Spec S15 Part A — Certified Local Optimality of `A15` in Laguerre Space & Curved Elastic Moduli
- **Exact Equal-Volume Weight & Stationarity (`[P]`):**
  - At $P_0 = 2 I_3$ ($|\det P_0| = 8$), $V_{12}(\Delta w) = 4(5/8 - \Delta w/2)^3$ (strictly decreasing in $\Delta w$ for $\Delta w < 5/4$, correcting the sign typo in the sealed prose), giving exact root $\Delta w^* = 5/4 - 2^{1/3} = -0.009921049894873164767\dots$ enclosed in exact `Fraction` to width `4.158e-112`.
  - Exact `Pm-3n` (order `48`) Reynolds projector proves invariant tangent dimension `= 0` over $\mathbb{Q}$ (both 26-DOF unit cell and 194-DOF $2\times 2\times 2$ supercell).
  - Certified open fixed-combinatorics Laguerre chamber: `46` vertices, `54` faces, strict periodic power-gap lower bound `>= 0.4801579002102537` across exhaustive periodic shifts (`[-2,3]^3` plus rigorous outer-box exclusion).
- **Self-Contained Exact Rational $L D L^\top$ Certificates (`[P]`, `V6A-3` CLOSED in `V6B`):**
  - `S15_partA_a15_level5_cert.json` (`889 KB`, persisting full exact `H_mid_q`, entrywise interval radius matrices `R_q`, exact unit-lower-triangular `L_pos_q`, `D_pos_q`, and all `194` `off_block_row_bounds_q`), verified by zero-dependency stdlib `verify_s15_rational_ldl.py` AND independently re-derived/re-checked in `V6A/V6B` via 82-digit direct volume-constrained FD (`4.4e-32` agreement) and fresh outward-rounded interval Neumann inverse:
    - **`N=8` (`26×26`):** `H_Lag^(N=8) > 0`, physical orthonormal $\lambda_{\min} \ge 0.351171566$ (`rho = 4.519e-24`).
    - **`N=64` (`194×194`, $2\times 2\times 2$ supercell, all `8` $\mathbb{Z}_2^3$-Hadamard Bloch sectors, off-block bound `3e-30`):**
      - $\Gamma$ (`26×26`): $\lambda_{\min} \ge 0.043896437$ (`×8` A15-unit `= 0.351171496`)
      - **$X_x, X_y, X_z$ (`24×24` × 3 — softest phonon mode of `A15`):** $\lambda_{\min} \ge 0.017768659$ (`×8` A15-unit `= 0.142149272`; `×64` total $2A$ `= 1.137194176`)
      - $M_{xy}, M_{xz}, M_{yz}$ (`24×24` × 3): $\lambda_{\min} \ge 0.044397562$ (`×8 = 0.355180496`)
      - $R$ (`24×24`): $\lambda_{\min} \ge 0.066721191$ (`×8 = 0.533769528`)
  - Proves strict isolated local optimality of `A15` in the 26-DOF and 194-DOF equal-volume Laguerre spaces (does NOT address arbitrary supercell wavelengths $k \notin \{0, \pi\}^3$, global optimality across distinct Laguerre chambers, or curved foams).
- **Curved SE `A15` Stability & Cubic Elastic Shear Moduli (`[V/E]`, `V6A-4`):**
  - Linear `M1/r2` (`5.2884609641`) and `M1/r3` (`5.2883692937`) pass `0`-intersection, `vol_err <= 3.0e-15`, `46` reduced simple-$K_4$ links.
  - Zero-shift `eigenprobe 0` under `hessian_normal on` gives `0` negative eigenvalues on `M1/r2` (`2393 >`), `M1/r3` (`9201 >`), and fresh `p4/r2` (`5.2883389963`, `36065 >`), with `3` near-zero modes inside `(-1e-4, +1e-4)` and a spectral gap up to `0.03418` (`M1/r2`), `0.00893` (`M1/r3`), and `0.002326` (`p4/r2`). Reloading the ASCII `p4/r2` dump shifts the triplet to `-6.78e-6` (`0` below `-1e-4`). Explicit eigenvector projections and certified curved-facet intersection checks remain open (`[U]`).
  - **5×5 Volume-Preserving Strain Hessian (`2A/N` units; physical shear modulus $= H/4$):**
    - Flat Laguerre (sites relaxed via Schur complement): $H_{E_g} = 2.502667$, $H_{T_{2g}} = 3.074855$, Zener ratio $C_{44}/C' = 1.228632$.
    - Curved SE `p4/r2` (`eps = 2e-3, 5e-3`, independently confirmed in `V6A`): $H_{E_g} = 1.7805$, $H_{T_{2g}} = 1.7076$, Zener ratio $C_{44}/C' = 0.95907$ (film curvature softens $C'$ by `28.9%`, $C_{44}$ by `44.5%`, and flips anisotropy across $1.0$ to near-isotropy).

### 2.3 Spec S15 Part B — Corrected `G0-2-v2`, Stress-Free Matched-`p4` `S12` Closure, & $3\times 3\times 3$ Supercells
- **Calibration Gate `G0-2-v2` (`[V]`, `V5B-1` DISCHARGED):**
  - `A15` $N=32$ `p4/r2 = 5.2883389946` (`err = 4.63e-9 < 2e-8`), `A15` $N=64$ `p4/r1 = 5.2883389968` (`err = 6.81e-9 < 2e-8`), stress-free `s3t` $N=31$ `||G_S||_F = 9.03e-6 < 1e-5`, `p4/r2 = 5.2918117324` (`err = 3.38e-7 < 5e-7`), $\Delta E_{\text{wall}} = +0.1076550$ (`err = 1.04e-5 < 1.5e-5`).
- **All `13/13` Saved PL `.fe`/`.dmp` Pairs Audited (`[P/V]`, PL `V5B-6` DISCHARGED):**
  - Exact rational volume errors `<= 1.55e-13 < 1e-12`, `0` improper intersections, `0` `>3`-sheet edges, `100%` exact reduced simple-$K_4$ multigraph links, and all `40/40` `p4` readouts independently reproduced to 15 decimal places.
- **7 Competing Stress-Free `S12` Basins (`||G_S||_F = 2.28e-6..8.66e-6 < 1e-5`):**
  - `Vac-Z14-6c N31 b0` (`p4/r2`): `S = 5.31060904`, $\Delta E = +0.69037$, `12` quad half-faces, `N_core = 29`
  - `Int-V2-6d N33 b0` (`p4/r2`): `S = 5.30958560`, $\Delta E = +0.70114$, `16` quad half-faces, `N_core = 28`
  - `Vac-Z12-2a N63 b1` (`p4/r1`): `S = 5.30195813`, $\Delta E = +0.85801$, `8` quad half-faces, `N_core = 40`
  - `Vac-Z14-6c N63 b0` (`p4/r1`): `S = 5.29991639`, $\Delta E = +0.72938$, `18` quad half-faces, `N_core = 53`
  - `Int-V1b-24k N65 b0` (`p4/r1`): `S = 5.30034921`, $\Delta E = +0.78066$, `10` quad half-faces, `N_core = 41`
  - `Int-V1b-24k N65 b1` (`p4/r1`): `S = 5.30025295`, $\Delta E = +0.77441$, `16` quad half-faces, `N_core = 50` (beats `b0` by `9.63e-5` at matched `p4/r1`)
  - `Int-V2-6d N65 b0` (`p4/r1`): `S = 5.29918159`, $\Delta E = +0.70477$, `16` quad half-faces, `N_core = 49`
- **$3\times 3\times 3$ Supercell Defects (`N=215, 217` vs matched `A15 N=216` `S_PL = 5.28845338`):**
  - `Vac-Z14-6c N=215`: `S_PL = 5.29184975`, `||G_S||_F = 2.63e-6`, `18` quad half-faces, `N_core = 64`, matched $\Delta E_{\text{PL}} = +0.73021974$ (matched-PL series across $N=31, 63, 215$: `0.6927 -> 0.7328 -> 0.7302`).
  - `Int-V2-6d N=217`: `S_PL = 5.29172236`, `||G_S||_F = 9.47e-7`, `16` quad half-faces, `N_core = 61`, matched $\Delta E_{\text{PL}} = +0.70936991$ (matched-PL series across $N=33, 65, 217$: `0.7037 -> 0.7074 -> 0.7094`).
  - Qualifications (`V6B-1..V6B-4`): `N=215/217` used 16+32-site local Laguerre optimization (not full-cell Laguerre polish), curved `p4` meshes were not persisted, and an analytic bound on $\Delta E_\infty$ remains open (`[C/U]`).

### 2.4 Spec S16 — Blind-`sigma`-Calibrated `128`-Start Soft-Sphere Wyckoff Sweep (`178` Families, `4–9` DOFs, $N=16..60$)
- **Blind Unseeded Sensitivity Controls (`G0-16`, `[V]`):**
  - C99 $C^2$ bounded-core soft-sphere pre-packer (`fast_softsphere.c`, $r_c = 1.18 \to 1.42$, zero template coordinates, `128` SHA-256 starts) blindly recovered `sigma` (`P4_2/mnm::2a+4f+8i+8i+8j`, $N=30$, `8` DOFs) to `S_Lag = 5.30133585 -> S_r2 = 5.29430539` (`10 Z12 + 16 Z14 + 4 Z15`, `0` quads) and `C14` (`P6_3/mmc::4f+2a+6h`, $N=12$, `3` DOFs) to `S_Lag = 5.32789932 -> S_r2 = 5.32428258` (`8 Z12 + 4 Z16`, `0` quads); both bit-for-bit reproduced in `V6A`. Fixed-site `A15` (`Pm-3n::2a+6c`) gave `5.29695042`; separate perturbed `A15` control omitted (`V6A-5`).
- **Full `178`-Family Sweep & `7/7` SE `M1/r2` Finalists (`[V/C/U]`):**
  - `148/178` families returned valid generic Laguerre endpoints across `522` accepted chambers (`0` site-drop conflations, `d_min >= 0.0522`, `0` false final penalty successes; `140` families had status-0 stage-2a exits).
  - Only `1` sweep family yielded a TCP structure (`sigma` itself, re-recovered independently on sweep seeds).
  - All `7/7` saved SE `M1/r2` finalist `.fe`/`.dmp` pairs (`2` controls + top `5` generic non-TCP) passed independent `0`-intersection, `vol_err <= 2.9e-14`, exact reduced simple-$K_4$ multigraph checks; lowest generic non-TCP was `I4_1/amd::16h+16h+16h` (`N=24`, `5.30690013`, `24×Z14(6q,8h)`), followed by `Pm-3n::12f+16i+24k` (`N=52`, `5.32687080`), `P6_3/mmc::2d+4f+6h+12k` (`N=24`, `5.32777936`), `I4_1/amd::16h+16h+4b+8e` (`N=22`, `5.33743037`), and `R-3m::18g+18h+18h+3b` (`N=19`, `5.33945457`).
  - `0` structures crossed `5.2920` (TCP) or `5.3020` (non-TCP).
  - Qualifications (`V6A-5..V6A-7`): non-uniform jitter (`1e-3..2e-3`) / `r0`-T1 (`0.04..0.22`) fallback schedules on the 5 non-TCP finalists, omitted perturbed `A15` control, and incomplete per-start / stage-2b / kick logs leave unqualified permanent `G9-B` closure and complete `V5A-8` discharge open at sealed scope.

---

## 3. Open Questions for Unanchored Stage 1 Abduction

Without any pre-selected tracks or hints from the Lead Researcher, please analyze the raw verified facts above from first principles:
1. What structural, geometric, variational, or topological laws explain the full Cycle 1–5 verified corpus (including the softest $X$-point phonon mode of `A15`, the curvature-induced Zener anisotropy flip $1.229 \to 0.959$, the universal-cover rigidity boundary around `MeridionalHexWaist`, the plateauing $+0.730 / +0.709$ 0D point-defect energies at $N=215, 217$, and the complete absence of non-`sigma` TCP or sub-`5.302` non-TCP hits across `178` blind-`sigma`-calibrated `4–9` DOF Wyckoff families)?
2. Generate competing explanatory hypotheses (explicitly including null, skepticism/artifact, mathematical-obstruction, and genuinely uncharted structural hypotheses) for what remains open on the Project Kelvin success ladder (Level 3 discovery, Level 5 global/broader-family optimality, and Level 6).
3. Propose and rank concrete, fail-fast, auditable Cycle 6 directions from scratch (including what should be explicitly killed or stopped).
