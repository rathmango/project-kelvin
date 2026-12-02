# Debate D2 — Post-Cycle-1 Two-Stage Unanchored Abduction Summary & Cycle 2 Roadmap

- **Date (UTC):** 2026-12-02
- **Lead Researcher:** Gemini 4 Neon (`xhigh`)
- **Unanchored Abduction Partner:** Gemini 4 Carbon (`high`, Dispatches `ctx_9cabea81d1dc` Stage 1 / `ctx_5c945f18663d` Stage 2)
- **Stage 1 Raw-Facts-Only Input:** `docs/debates/D2_stage1_raw_facts.md` (strictly raw verified Cycle 1 results from S2, S3, S4, and Opus V2; zero Lead hypotheses or candidate tracks)
- **Stage 1 Partner Output (Uncontaminated):** `docs/debates/D2_stage1_carbon_raw.md`
- **Stage 2 Partner Output (Cross-Challenge):** `docs/debates/D2_stage2_carbon_reply.md`

---

## 1. Clear Attribution of Origins (`AGENTS.md` Rule 1 Honest Reporting)

### A. Raw Verified Cycle 1 Facts Sent in Stage 1 (`D2_stage1_raw_facts.md`)
- Locked V1 baselines (`WP: 5.28833899`, `Kelvin: 5.30627602`) and Opus V2 verified Cycle 1 results (`docs/verifications/V2_cycle1_experiments_audit.md`):
  - **S2 (`H2` & `H5`):** `A15` strictly shear/stretch-stable; `H` drops `-1.172e-3` upon unlocking alloy-XRD `b/a: 3.88 -> 3.728` (`5.2955041`, matching Kim Nov-2026 `Phys25 = 5.295503`); `sigma_opt = 5.2941954` still beats `H`; Sadoc–Mosseri `s^k t` ($k=0..4$) verified embedded (`s4t = 5.2911035`) with constant positive defect slope `+0.0537 -> +0.0539 x_15` (**H5 KILLED**).
  - **S3 (`N12_f13_0` & $\Delta_{\text{relax}}$):** Unconstrained triclinic Laguerre rediscovered `BCC`, `Z`, `A15`, and discovered primitive centrosymmetric ($P\bar{1}$ to `9e-6`) **`s3_uncon_N12_f13_0_curvedopt`** (`1×Z12 + 2×Z13(1,10,2) + 4×Z14(0,12,2) + 5×Z14(2,8,4)`, verified PL UB `5.3033423281`, continuum `5.3032764 ± 5e-7`, `-0.00300` below Kelvin, `Delta_relax = 0.0143445`, Opus V2 **Level 2 PASS-conditional**). Individual `Z13(1,10,2)` cells achieve `5.2887–5.2914` (below WP's `Z14` `5.2991`), while `Delta_relax` spans 3.9× (`0.00370` on `C15` to `0.01434` on `N12_f13_0`; `beta-Mn` = `0.01066`). Updated Gabbrielli (2009) `P42a` (`N=14`, `C12/c1`, `5.303`, zero $Z_{12}$).
  - **S4 (`pop_edge_to_tri`):** `14/14` single/paired `edge -> triangle` pops on `A15` collapsed to zero area (creating triangle-bearing $Z_{13}(1,0,9,3)$ rather than target quad $Z_{13}(0,1,10,2)$; Protocol `T1-B` not yet executed).

### B. Partner-Originated Unanchored Stage 1 Hypotheses (`D2_stage1_carbon_raw.md`)
Carbon High audited `H1`–`H6`, highlighted three structural tensions (3.9× $\Delta_{\text{relax}}$ inversion causing flat-Laguerre misranking; `Z13(1,10,2)` cell area vs. `Z14(2,8,4)` proliferation pushing $\langle F \rangle > 13.50$; why single `2-3` pops collapse while pentagonal-bipyramid flips spawn $f_4=2$ chains), and independently proposed five competing Cycle 2 directions:
- **`C2-H1` (Null / Disclination-Rod Optimality & Obstruction Proof):** Bending 6-fold disclination lines through `Z13(1,10,2)` may topologically force $Z_{12}$ loss or $f_4\ge 2 / Z_{\ge 15}$ defects upon periodic closure.
- **`C2-H2` (Triangle-Free Compound Pachner `T1-B` / Isolated `Z13===Z13` Dimers):** Pure `{Z12, Z13(1,10,2), Z14(0,12,2)}` foams with isolated shared-square `Z13===Z13` dimers ($\langle F \rangle \in [13.25, 13.45]$) require triangle-free compound Pachner moves (`2-3`+`3-2` / `4-4` octahedral chord splits).
- **`C2-H3` (Curved-Objective Surrogate / Direct-SE Search across $N \in \{12..16\}$):** Flat $S_{\text{Lag}}$ systematically misranks high-$\Delta_{\text{relax}}$ curved basins; optimizing a curved-aware objective in $N=12..16$ (`P-1`, `C2/c`, `P2_1/c`) targets the `N12`/`P42a` neighborhood.
- **`C2-H4` (3D Isotropic A15-Host $Z_{15}$ Point-Defect Quadrupoles):** Dilute 0D cubic $Z_{15}$ clusters in `A15`.
- **`C2-H5` (Non-Laguerre Two-Scale `Z12`-Preserving Spectral/PDE Foams):** Superposing `A15` harmonics with subharmonic modulations beyond single-scale Swift–Hohenberg.

### C. Lead-Originated Stage 2 Critiques & Partner Pushbacks (`D2_stage2_carbon_reply.md`)
- **Lead critiques:** Highlighted `(1,10,2)` combinatorial isomers and geometric-vs-combinatorial gap in `C2-H1`/`C2-H2`; warned against regression overfitting in `C2-H3` (proposing a zero-parameter physics surrogate + exact `P42a` reconstruction); proposed deprioritizing `C2-H4` given Kim's 131-TCP positive slopes and gating `C2-H5` on an exact LP inverse-Laguerre test.
- **Carbon High's decisive technical pushbacks (adopted verbatim):**
  1. **Exact Disclination-Valence Insight:** An isolated shared-square `Z13(1,10,2) === Z13(1,10,2)` dimer terminates its $-1$ (4-gon) bond internally and radiates **four $+1$ (6-gon) bonds outward**, matching the exact 4-valent major-skeleton degree of a single **`Z16(0,12,4)` Laves node** — motivating splitting `Z16` nodes in `C14`/`C15` via `T1-B` into `Z13===Z13` dimers!
  2. **Avoid blind $N \le 24$ SAT/ILP blowup:** Replace global 3-manifold SAT with exact **1-/2-shell link-closure enumeration** around `Z13===Z13` dimers across all `(1,10,2)` isomers.
  3. **Volume-Projected 1-Step Plateau Surrogate (Zero Free Parameters):** Reject unprojected dihedral deficit $\sum \ell_e(\theta_e - 2\pi/3)^2$ (wrong units & ignores volume constraints, which over-rewards `C15`); use $\widehat{\Delta}_{\text{relax}} = \frac{1}{2}\mathbf{g}_A^T P_{\ker J_V} K_{\text{edge}}^{-1} P_{\ker J_V} \mathbf{g}_A$ calibrated against Cycle 1 foams (must rank `N12_f13_0 < BCC`, suppress `C15 < 0.005`, Spearman $\rho \ge 0.88$).

---

## 2. Converged Cycle 2 Roadmap (To Be Sealed Before Execution)

1. **Spec `C2-1` — `{Z12, Z13(1,10,2), Z14(0,12,2)}` Local Dimer Obstruction vs. Triangle-Free `T1-B` Pachner Surgery *(Decides `C2-H1` vs. `C2-H2` — Potential Level 3 or Obstruction Theorem)***
   - Enumerate all `(1,10,2)` isomers and exact 1-/2-shell link closures around isolated 4-valent `Z13===Z13` dimers; run triangle-free `T1-B` (`2-3`+`3-2` / `4-4`) dual surgery seeded from `N12_f13_0`, `A15`, and **`C14`/`C15` (`Z16` $\to$ `Z13===Z13` node splitting!)**, relaxing surviving triangle-free foams in SE (`M 1` + $p=4$).
2. **Spec `C2-2` — Zero-Parameter Volume-Projected Plateau Predictor + $N \in \{12..16\}$ Curved Search & Exact `P42a` Reconstruction *(Tests `C2-H3` & resolves `N12_f13_0` vs. `P42a` tie)***
   - Reconstruct Gabbrielli (2009) `P42a` ($N=14$, $C12/c1$) to $\ge 7$ digits; implement & calibrate $\widehat{\Delta}_{\text{relax}}$ (Spearman $\rho \ge 0.88$, `N12_f13_0 < BCC`, `C15 < 0.005`); search $N \in \{12..16\}$ (triclinic + `P-1`, `C2/c`, `P2_1/c`).
3. **Spec `C2-3` — Exact LP Inverse-Laguerre Realizability Gate & Conditional Two-Scale Spectral Foams *(Tests `C2-H5`)***
   - Test exact LP power-diagram realizability of `P42a`, post-SE `N12_f13_0`, and top `T1-B` foams; proceed to two-scale `A15`-harmonic spectral initialization ($N=14, 16$) only if non-Laguerre low-area equilibria ($< 5.305$) survive the LP gate.
