# Cycle 5 Sealed Pre-Registration Specifications — S14, S15, and S16

**Date Sealed:** 2026-12-03 UTC  
**Branch:** `research/cycle5` (branched from `research/cycle4` commit `a695925`)  
**Provenance:** Unanimously converged in Two-Stage Zero-Anchoring Debate `D6` (`docs/debates/D6_decision_summary.md`), incorporating all mandatory corrections `V5A-1..V5A-9` and `V5B-1..V5B-6` from Independent Adversarial Audit `V5` (`docs/verifications/V5_cycle4_audit.md`).  
**Discipline:** `assay` pre-registration (`I4`): every fail-fast gate, primary endpoint, exact tolerance, stopping rule, persistence schema, and `PASS`/`KILL`/`INCONCLUSIVE` criterion below is sealed in git BEFORE writing or executing any Cycle 5 script or Lean module. Any post-seal operational refinement MUST be logged transparently in `docs/specs/S14_S15_S16_amendment_log.md` and may NEVER loosen a sealed gate or tolerance (`I4.b`, `I4.d`).

---

## 0. Anchored Input Hashes & Prospective Verification Standards

### 0.1 Anchored Baseline & Dependency Hashes (SHA-256 at Branch Creation)
- `experiments/scripts/fast_foam_zipper.c`: `959ad1ce02b18939784fda46cf309166e600e88fb2b3b1f763ea9a17236fcdb6`
- `experiments/scripts/fast_laguerre.c`: `d28942cfc75426896d1a8feca05184d29e8461bf1a6c46771236543ec8c22bc1`
- `experiments/scripts/audit_periodic_mesh.py`: `b231d780a74d47d522dd302fd431daa76adb97677a27f7e4ba519c1fc0b83fa3`
- `KelvinFoam/Z14Unique.lean`: `80b5cee1276753be8a078407d236f6ed1a5ed07a20c3b0377307e06258cf4314`
- `KelvinFoam/A15NoZ12Z12Rigidity.lean`: `8ca0ca0ed1f470d7792ad03d63917e3e0819ab4922fdc2f42840b7ed320b1298`
- `experiments/results/S11_arm1_local_rigidity.json`: `41cd4b4a427ad0480021dc68ef6ae422aac9dc648adb5d075c73b4afd89c7174`
- `experiments/results/S11_arm2_periodic_zipper_results.json`: `60bb6cc9d9054a9fbf638fd2a3462495ffd47cc64f4a0321c12c7bd637905717`
- `experiments/results/S12_a15_point_defects_results.json`: `4d6f217699f44646c476801248f20e2e22ff1f70f101bce609f0955af5c5626f`
- `experiments/results/S13_s9b_closure_results.json`: `eda40ec257b28cfdb1faf559288a46dbf0993575d348ee13afa0462f87161b66`

### 0.2 Invariant Standards (Enforcing `V5A-1..V5A-9`, `V5B-1..V5B-6`, and `assay I1–I7`)
1. **Shared-Face Normalization & Baselines:**
   $$S_{\text{cell}} = \frac{2 A_{\text{interfaces}}}{N} \cdot \left(\frac{N}{|\det P|}\right)^{2/3},$$
   counting each physical interface once with two oppositely signed body incidences. Baselines (`V1` `[V]`): $S_{\text{WP}} = 5.28833899 \pm 10^{-8}$, $S_{\text{Kelvin}} = 5.30627602 \pm 10^{-8}$; lowest known compact bulk non-TCP periodic foam (`V4A` `[P]`/`[V]`): `s10_N12_f13_0_stressfree` continuum $5.3032499 \pm 10^{-7}$ (`[P]` PL UB `5.30331576963`).
2. **Strict Embedded Simple-Plateau Mesh Gate (`V5A-7`, `V5B-6`):** Every reported Surface Evolver (SE) equilibrium MUST persist its `.fe` and `.dmp` files and pass ALL FOUR checks in `audit_periodic_mesh.py`:
   - `max_vol_err < 1e-12` (independently recomputed signed torus volume),
   - `improper_intersections == 0` (exact fractional-span periodic triangle–triangle test),
   - `n_gt3_sheet_edges == 0` (zero refined edges incident to $>3$ interface sheets), and
   - `n_non_k4_junction_verts == 0` (exact reduced simple-$K_4$ vertex-link graph verification at every physical junction, NOT a degree-count proxy).
   If ALL candidates for a system fail this predicate, report **no qualifying basin** (never silently fall back to an invalid mesh).
3. **Lean 4 Deductive Standards (`V5A-1`, `assay I5.b`):** Any new Lean 4 module (`v4.36.0`, `module` header, zero external dependencies) MUST compile cleanly via explicit `lake build +KelvinFoam.<Module>` with `0` `sorry`, `0` `admit`, `0` `native_decide`, and axioms restricted to `[propext, Quot.sound, Classical.choice]` (preferring constructive `[propext, Quot.sound]` only). Existing `Challenge.lean` placeholders stay completely untouched. Prose MUST match exact checked types and hypotheses without over-claiming.
4. **Exact Rational & Interval Certification Standards:** Any `[P]` positivity or eigenvalue claim in `S15` MUST serialize exact `fractions.Fraction` witnesses (polynomial coefficients, interval midpoint matrix $H_{\text{mid}}$, rigorous entrywise radius matrix $R$, exact perturbation margin $\rho \ge \max_i \sum_j R_{ij}$, and exact rational $L, D$ factors verifying $L D L^\top = H_{\text{mid}} - \rho I$ with every $D_{ii} > 0$) so Independent Verification (`V6`) can verify positivity using pure Python standard-library `fractions.Fraction` without trusting floating point.
5. **Deterministic Seeding & Sanitization (`assay I7.d`):** All random seeds MUST derive from SHA-256 (independent of `PYTHONHASHSEED`). Research artifacts MUST contain zero home directory paths, emails, tokens, or publication-stream (`paper/`) references.

---

## 1. Spec S14: Universal-Cover Rigidity of Weaire–Phelan (`A15UniversalCover.lean`), `Belt 0` Bieberbach Classification & Uniform `3M` $N \le 14$ `{Z12, Z14}` Horizon

### 1.1 Competing Hypotheses
- **`H6-Top-1` (Universal-Cover Rigidity & Bieberbach Classification):** Under `IsolatedZ12` (no `Z12–Z12` face contacts) and `MeridionalHexWaist` (no equatorial `Z14` waist pent–pent edges along any `Z14` hexagonal rim) on a complete simple cell-complex foam with $K_4$ vertex links and at least one cell, every connected model $M$ receives a unique root-preserving covering surjection $\Phi: \mathrm{A15}_\infty \twoheadrightarrow M$ from the infinite periodic `A15` universal cover $\mathrm{A15}_\infty$. Consequently:
  1. Every finite connected model $M$ satisfies $n_{14} = 3\,n_{12}$ **unconditionally** (closing `V5A-1`, with no assumed `20 n_14` dart hypothesis), and
  2. All closed flat finite quotients in `Belt 0` (including the 16-cell $H_1 = \mathbb{Z}/4 \oplus \mathbb{Z}/4$ C leaf flagged in `V5A`) are finite Bieberbach or sublattice quotients of `A15`, specifically the Hantzsche–Wendt manifold $\mathcal{G}_6$ ($P2_1 2_1 2_1$, index-4 quotient of $2\times 2\times 2$ `A15`).
- **`H6-Top-Null` (Branching / Exotic Cover Obstruction):** Universal-cover development under `IsolatedZ12 + MeridionalHexWaist` branches in the 3-ball (so $\mathrm{A15}_\infty$ is NOT the unique universal cover), OR `Belt 0`'s 16-cell $H_1 = \mathbb{Z}/4 \oplus \mathbb{Z}/4$ leaf is NOT covered by `A15`.

*(Explicitly KILLED in Debate D6 and excluded here: $N = 15..28$ $\mathbb{F}_p$-nullity periodic zipper.)*

### 1.2 Mandatory Fail-Fast Gate `G0-14` (Executed BEFORE Writing Any Lean 4 Code)
1. **Pointed Universal-Cover 3-Ball Determinism Check:** Implement a fresh Python pointed universal-cover builder (`no quotient identifications`, fresh cells at every exterior face, tracking exact oriented darts and $K_4$ vertex links) starting from a single `Z14–Z14` hex pair under `IsolatedZ12 + MeridionalHexWaist`:
   - Propagate outward through at least 3 complete cell shells around the root pair, verifying exact **`1`-way deterministic extension (`0` valid branching alternatives at every step)** and verifying exact dart isomorphism of the grown 3-ball to the corresponding ball in Euclidean $\mathrm{A15}_\infty$ over $\mathbb{Z}^3$.
   - **HARD STOP:** If ANY valid non-isomorphic local branching exists in the 3-ball under `IsolatedZ12 + MeridionalHexWaist`, **KILL** the Lean 4 universal-cover theorem branch immediately and record the branching witness.
2. **`Belt 0` Bieberbach Classification & 4-Fold Cover Isomorphism:**
   - Capture the 16-cell $H_1 = \mathbb{Z}/4 \oplus \mathbb{Z}/4$ leaf (and the first 1,000 closed leaves of `Belt 0` under `fast_arm1_local.c`), compute exact integral $H_1(M; \mathbb{Z})$ via Smith Normal Form of the dual 2-complex presentation, and explicitly construct the universal-cover deck group / finite abelian cover of the 16-cell $H_1 = \mathbb{Z}/4 \oplus \mathbb{Z}/4$ leaf:
   - Lift it to its 4-fold translation cover ($N = 64$ cells) and verify **exact rooted dart isomorphism** (commuting with `next`, `twin`, `mate`) to $2\times 2\times 2$ geometric `A15` (`64` cells, $H_1 = \mathbb{Z}^3$), explicitly identifying the 4 deck transformations as the $\mathcal{G}_6$ Hantzsche–Wendt screw motions (and classifying all $H_1$ groups occurring across the sampled `Belt 0` leaves against the six orientable flat Bieberbach groups $\mathcal{G}_1..\mathcal{G}_6$).

### 1.3 Main Execution
1. **Part A — Lean 4 Universal-Cover Rigidity (`KelvinFoam/A15UniversalCover.lean`):**
   - Construct the explicit infinite `A15` universal cover `A15Inf` on `Int × Int × Int × Fin 8` (2 `Z12` cells + 6 `Z14` cells per unit cell, with exact dart maps `next`, `twin`, `mate` over `Int × Int × Int` and exact `Z12`/`Z14` local prototype charts).
   - Prove `A15Inf` satisfies complete simple foam axioms (`next`/`twin`/`mate` involutions, exact 3-cycles, `K_4` vertex links, `IsolatedZ12`, `MeridionalHexWaist`, connectedness).
   - Define the abstract finite/infinite `CompleteSimpleFoam` interface (carrying cell IDs, complete `Z12`/`Z14` prototype chart bijection per cell, exact face-opposing `mate` involution, exact 3-cycles, $K_4$ vertex-link closure, `IsolatedZ12`, and `MeridionalHexWaist`).
   - Prove **Exact Local-Step Uniqueness & Universal-Cover Covering Theorem:** for any `CompleteSimpleFoam` $M$ and any rooted `Z14` hex dart $d_0 \in M$, there exists a unique dart-preserving homomorphism $\Phi: \mathrm{A15}_\infty \to M$ sending the canonical root dart of $\mathrm{A15}_\infty$ to $d_0$, which is a **local bijection on every cell's dart star** (and surjective onto the connected component of $d_0$).
   - Prove **Unconditional Exact Stoichiometry Theorem (`unconditional_a15_stoichiometry`):** for any finite connected non-empty `CompleteSimpleFoam` $M$ satisfying `IsolatedZ12 + MeridionalHexWaist`, $n_{14}(M) = 3\,n_{12}(M)$ — with **ZERO** assumed `20 * n_14` dart hypothesis (closing `V5A-1` completely!). Also prove directly that every `Z14` cell in $M$ has exactly 4 `Z12` pentagonal neighbors and every `Z12` cell has 12 `Z14` neighbors, derived from the covering morphism (or exact local forcing).
   - Build via `lake build +KelvinFoam.A15UniversalCover` and print `#print axioms` for every theorem.
2. **Part B — Uniform `3,000,000`-Node Horizon Cleanup at $N = 13, 14$ (`V5A-4`):**
   - Re-run ONLY the `4` restricted (`no-Z12-Z12`) + `6` unrestricted tuples at $N = 13, 14$ that Cycle 4 capped at `500,000` nodes, using the audited `fast_foam_zipper.c` at uniform `3,000,000`-node budget (with full `sigma`, `mates`, `d_2`, SNF diagonal, `gains`, and geometric `A15`-cover isomorphism check for every $b_1 \ge 3$ witness!).
   - Persist complete merged uncapped horizon table across $N = 1..14$ and explicitly record the exact uncapped horizon $N^* \in \{12, 13, 14\}$ in both modes.

### 1.4 Sealed Decision Criteria (`S14`)
- **Deductive `PASS` (`H6-Top-1`):** `G0-14` passes (exact `1`-way 3-ball determinism AND exact dart isomorphism of the 4-fold cover of `Belt 0`'s 16-cell $H_1 = \mathbb{Z}/4 \oplus \mathbb{Z}/4$ leaf to $2\times 2\times 2$ `A15`), `KelvinFoam/A15UniversalCover.lean` compiles with `0` `sorry`/`admit`/`native_decide` and allowed axioms proving unconditional `n_14 = 3 * n_12`, and the $N=13, 14$ uniform-`3M` sweep completes with exact serialization.
- **`KILL` Lean Branch (`H6-Top-Null`):** `G0-14` detects valid local universal-cover branching under `IsolatedZ12 + MeridionalHexWaist`.
- **Discovery Escalation:** Any non-`A15` torsion-free $b_1 \ge 3$ witness found at $N = 13, 14$ escalates immediately to Laguerre/SE relaxation and `V6` audit.

---

## 2. Spec S15: Level 5 Certified Local Optimality of Weaire–Phelan `A15` (`L2.1`) & Stress-Free Asymptotic `S12` Closure (`3a`)

### 2.1 Competing Hypotheses
- **`H6-Opt-1` (Level 5 Strict Local Optimality of `A15`):** Weaire–Phelan (`Pm-3n::2a+6c`, $N=8$) is a **strict isolated local minimum** of equal-volume periodic Laguerre surface area over BOTH:
  1. the full 26-DOF unit-cell manifold $\mathcal{M}_{\text{Lag}}(8)$ ($21$ translation-free site coordinates + $5$ unimodular symmetric log-strain parameters), and
  2. the full 194-DOF $2\times 2\times 2$ supercell manifold $\mathcal{M}_{\text{Lag}}(64)$ ($189$ translation-free site coordinates + $5$ unimodular strain parameters, ruling out all zone-boundary $\mathbf{k} \in \{X, M, R\}$ soft modes / cell-doubling instabilities!),
  with certified positive-definite reduced Hessians $H_{\text{Lag}}^{(N=8)} \succ 0$ and $H_{\text{Lag}}^{(N=64)} \succ 0$ proved in rigorous interval + exact rational `fractions.Fraction` $L D L^\top$ arithmetic (`[P]`), corroborated by strictly positive curved SE `A15` Ritz & 5D strain Hessian eigenvalues (`[V]`).
- **`H6-Geom-1` (Isolated 3D Point-Defect Stability Closure):** Under corrected `G0-2` calibration, fully relaxed 5D stress-free metrics (`||grad_strain||_F < 1e-5`), matched `p4` comparison across competing basins, and $3\times 3\times 3$ ($N=215, 217$) dilution, every canonical $\Delta N = \pm 1$ `A15` point defect retains $\Delta E_{\text{def}} > +0.60 > 0$ (`H-Geom-1` **KILLED**, `H-Null-1` & `H-Art-2` **PASSED**).

### 2.2 Mandatory Fail-Fast Gate `G0-15` (Executed BEFORE Full Interval / $N=64$ Certification)
1. **Exact Rational Cubic & Symmetry Stationarity Check:**
   - At `A15` cubic sites (`2a`: $(0,0,0), (1/2,1/2,1/2)$; `6c`: $(1/4,0,1/2), (3/4,0,1/2), (1/2,1/4,0), (1/2,3/4,0), (0,1/2,1/4), (0,1/2,3/4)$ in box $P = 2 I_3$, $|\det P| = 8$), construct the exact symbolic Laguerre dual vertices of the `Z12` cell at $(0,0,0)$ as exact affine functions of the scalar weight difference $\Delta w = w_{14} - w_{12}$, and derive the exact univariate rational cubic polynomial:
     $$p_3(\Delta w) = V_{12}(\Delta w) - 1 = 0.$$
   - Enclose the unique physical root $\Delta w^*$ in an exact rational interval $[\underline{\Delta w}, \overline{\Delta w}]$ of width $< 10^{-100}$ verified by opposite signs of exact `Fraction` evaluations $p_3(\underline{\Delta w}) \cdot p_3(\overline{\Delta w}) < 0$ and $p_3' > 0$ on the interval.
   - Verify exact stationarity $\nabla_{X, S} S_{\text{Lag}}(X_{\text{A15}}, 2 I_3, \Delta w^*) = \mathbf{0}$ both by exact `Pm-3n` group representation invariance (0-dimensional invariant subspace of translation-free displacements & traceless symmetric strain) and direct interval gradient evaluation containing `0`.
   - Verify in `float64` that the 26-DOF reduced Hessian $H_{\text{Lag}}^{(N=8)}$ has all 26 eigenvalues strictly positive ($\lambda_{\min} > 10^{-3}$). **HARD STOP** if any non-translation mode has $\lambda \le 0$.

### 2.3 Part A — Level 5 Certified Local Optimality of `A15` (`[P]` Laguerre + `[V]` Curved SE)
1. **Exact Analytic Implicit Hessian Formulation:**
   - For any small perturbation $\theta = (\delta X, s)$ around `A15` (keeping Laguerre dual combinatorics fixed within a certified positive-power-gap neighborhood of $\theta = 0$), every Laguerre vertex $v_k(\theta, w)$ satisfies the linear system $2(x_a - x_b)^\top v_k = \|x_a\|^2 - \|x_b\|^2 - (w_a - w_b)$ in the strained metric $G(s) = P^\top e^{2S(s)} P$ (or equivalently deformed coordinates $e^{S(s)} x_a$).
   - Enforce equal cell volumes $V_i(\theta, w(\theta)) = 1$ ($i = 1, \dots, N-1$, gauge $w_0 = 0$) via exact implicit differentiation of the Lagrange multiplier / reduced objective:
     $$\mathcal{L}(\theta, w, \lambda) = S_{\text{Lag}}(\theta, w) - \sum_{i=1}^{N-1} \lambda_i (V_i(\theta, w) - 1),$$
     yielding at the stationary point ($\nabla_\theta \mathcal{L} = 0$, $\nabla_w \mathcal{L} = 0$):
     $$H_{\text{red}} = \nabla_{\theta\theta}^2 \mathcal{L} - (\nabla_{\theta w}^2 \mathcal{L}) (\nabla_{ww}^2 \mathcal{L})^{-1} (\nabla_{w\theta}^2 \mathcal{L})$$
     Wait: since $V_i = 1$ fixes $w(\theta)$ uniquely ($J_{Vw} = \partial V / \partial w$ is strictly invertible on the $N-1$ weight space!), the exact second derivative of the constrained objective $\tilde{S}(\theta) = S_{\text{Lag}}(\theta, w(\theta))$ is given by the standard exact implicit-function Hessian:
     $$H_{\text{red}} = \mathcal{L}_{\theta\theta} - \mathcal{L}_{\theta w} J_{Vw}^{-1} J_{V\theta} - J_{V\theta}^\top J_{Vw}^{-\top} \mathcal{L}_{w\theta} + J_{V\theta}^\top J_{Vw}^{-\top} \mathcal{L}_{ww} J_{Vw}^{-1} J_{V\theta},$$
     where $\lambda^\top = (\nabla_w S_{\text{Lag}})^\top J_{Vw}^{-1}$ at $\theta = 0$ (and by symmetry on `A15`, $\lambda_i$ takes only TWO values: $\lambda_{12}$ on `2a` and $\lambda_{14}$ on `6c`!). Verify this exact closed-form second-derivative formula independently against high-precision complex-step / centered finite differences to $< 10^{-25}$ in `mpmath` (50-digit precision) BEFORE certifying!
2. **Rigorous Interval + Exact `Fraction` $L D L^\top$ Proof (`[P]`):**
   - Evaluate $J_{V\theta}, J_{Vw}, \mathcal{L}_{\theta\theta}, \mathcal{L}_{\theta w}, \mathcal{L}_{ww}$, and $H_{\text{red}}$ in rigorous `mpmath.iv` interval arithmetic (`dps >= 60`) over the certified exact rational bracket $[\underline{\Delta w}, \overline{\Delta w}]$ for:
     - **$N = 8$ (`26 × 26` unit-cell Hessian $H_{\text{Lag}}^{(N=8)}$):** Extract exact rational midpoint $H_{\text{mid}}^{(8)} \in \mathbb{Q}^{26\times 26}$ and exact rational upper bound $\rho_8 \ge \max_i \sum_j \mathrm{rad}(H_{ij}^{(8)})$ (rigorous Gershgorin / spectral norm bound $\|H - H_{\text{mid}}\|_2 \le \|H - H_{\text{mid}}\|_\infty \le \rho_8$), and compute an **exact `fractions.Fraction` $L D L^\top$ factorization** of $H_{\text{mid}}^{(8)} - \rho_8 I$ certifying every $D_{ii} > 0$, plus an exact rational lower bound $\underline{\lambda}_{\min}^{(8)} > 0$!
     - **$N = 64$ (`194 × 194` $2\times 2\times 2$ supercell phonon Hessian $H_{\text{Lag}}^{(N=64)}$):** Explicitly assemble the full $194 \times 194$ interval Hessian AND apply the exact rational orthogonal $\mathbb{Z}_2^3$-Hadamard block transform $U \in \{\pm 1/\sqrt{8}\}$ (`8 U^\top U = 8 I`, purely integer up to scalar $1/8$!) decomposing $H_{\text{Lag}}^{(N=64)}$ into exact symmetry blocks ($\Gamma$ `26×26` + seven zone-boundary blocks $X_x, X_y, X_z, M_{xy}, M_{yz}, M_{xz}, R$ of size `24×24` each, explicitly enclosing any off-block residual radius into $\rho_{64}$!). Certify EVERY single block via exact `fractions.Fraction` $L D L^\top$ with strictly positive diagonal $D_{ii} > 0$, proving $H_{\text{Lag}}^{(N=64)} \succ 0$ (`[P]`) and obtaining exact certified lower bounds on the lowest $\Gamma$, $X$, $M$, and $R$ phonon & shear eigenvalues!
   - Also certify the **combinatorial stability radius** (positive power-gap margin across all periodic neighbor images at `A15`) so the fixed-combinatorics Laguerre neighborhood around `A15` is genuinely open in $\mathbb{R}^{26}$ and $\mathbb{R}^{194}$!
3. **Curved Plateau Stability of `A15` in Surface Evolver (`[V]`):**
   - Measure `A15` (`phelanc.fe` / unit cell `N=8` at `M1/r2`, `M1/r3`, `p4/r2`) lowest non-translation Ritz Hessian eigenvalue (confirming zero negative/soft mesh modes) AND compute the full **5×5 curved volume-preserving strain Hessian** of `A15` at `p4/r2` via centered finite differences ($\epsilon \in \{2\times 10^{-3}, 5\times 10^{-3}\}$) along the orthonormal 5D traceless symmetric log-strain basis $E_1..E_5$ (extracting the cubic elastic shear moduli $C'$ [tetragonal] and $C_{44}$ [rhombohedral] of curved Weaire–Phelan foam!).

### 2.4 Part B — Lightweight `S12` Stress-Free & $3\times 3\times 3$ Asymptotic Closure (`V5B-1..V5B-6`)
1. **Corrected Fail-Fast Calibration Gate (`G0-2-v2`, closing `V5B-1`):**
   - Reproduce `A15` $2\times 2\times 1$ ($N=32$) and $2\times 2\times 2$ ($N=64$) to $|S_{\text{p4}} - 5.28833899| < 2\times 10^{-8}$, AND `s3t` ($1\times 1\times 4$, $N=31$) at `p4/r2` to $|S_{\text{p4/r2}} - 5.29181207| < 5\times 10^{-7}$ and $|\Delta E_{\text{wall}} - 0.1076654| < 1.5\times 10^{-5}$, all passing strict simple-$K_4$ & `0` intersections & `max_vol_err < 1e-12`.
2. **5D Stress-Free Metric Relaxation & Matched `p4` on Competing `S12` Basins (`V5B-4..V5B-6`):**
   - Take the headline and competing embedded `S12` basins from Cycle 4 (`Vac-Z14 N31 b0`, `Int-V2 N33 b0`, `Vac-Z12 N63 b1`, `Vac-Z14 N63 b0`, `Int-V1b N65 b0`, **`Int-V1b N65 b1`**, `Int-V2 N65 b0`).
   - Drive the exact 5D analytic PL stress gradient $G_S = -\frac{2}{N}\sum_t A_t(n_t n_t^\top - I/3)$ via BFGS / quasi-Newton outer steps coupled with SE `M1/r2` vertex relaxation until $\|G_S\|_F < 10^{-5}$ (closing `V5B-4`!), then run **matched `p4/r1`** (for $N=63, 65$) and **`p4/r2`** (for $N=31, 33$) with 4 finishing `g 75; hessian_seek; hessian_seek` rounds, auditing every persisted `.fe`/`.dmp` with strict simple-$K_4$ + `0` `>3`-sheet edges + `0` intersections + `max_vol_err < 1e-12`, and computing exact sealed 1-neighbor `N_core` and `Delta_e_core` (`V5B-5`, `V5B-6`).
3. **$3\times 3\times 3$ Supercell Asymptotic Isolation Check ($N = 215, 217$):**
   - Construct pristine $3\times 3\times 3$ `A15` ($N = 216$), create `Vac-Z14` ($N = 215$, deleting occupied `6c` site `(1/4, 0, 1/2)`) and `Int-V2-6d` ($N = 217$, inserting at empty `6d` site `(0, 1/4, 1/2)` — using `V5B-2` crystallographic labels!).
   - Relax via `fast_laguerre` (`L-BFGS-B` on local defect core + full-cell polish + 5D metric) $\to$ export `.fe` $\to$ relax in SE `M1/r2` (with stress-free metric check) $\to$ audit `max_vol_err < 1e-12`, `0` intersections, `0` `>3`-sheet edges, `100%` simple-$K_4$ links, and report $\Delta E(215), \Delta E(217)$ alongside $N=31/33$ and $N=63/65$ to isolate the asymptotic $\Delta E_\infty$ trend!

### 2.5 Sealed Decision Criteria (`S15`)
- **Level 5 `PASS` (`H6-Opt-1`):** Exact rational $L D L^\top$ certificates verify $H_{\text{Lag}}^{(N=8)} \succ 0$ and $H_{\text{Lag}}^{(N=64)} \succ 0$ (`[P]`) with certified open power-gap neighborhood, AND curved SE `A15` Ritz & 5D strain Hessians are strictly positive (`[V]`).
- **`S12` Closure `PASS` (`H-Null-1` & `H-Art-2` PASSED, `H-Geom-1` KILLED):** Corrected `G0-2-v2` passes all tolerances, all stress-free `S12` basins achieve $\|G_S\|_F < 10^{-5}$ with matched `p4` readouts and strict simple-$K_4$ embeddedness, and both $N=215, 217$ $3\times 3\times 3$ defects confirm $\Delta E_{\text{def}} > +0.60$ with surviving quads ($f_4 > 0$). (If any embedded simple-$K_4$ defect ever crossed $\Delta E < -10^{-5}$, escalate immediately!)

---

## 3. Spec S16: Blind-`sigma`-Calibrated `128`-Start Bounded-Core Soft-Sphere Wyckoff Sweep ($N = 16..60$) & Permanent `G9-B` Closure

### 3.1 Competing Hypotheses
- **`H6-Art-1` (Optimizer Blind Spot in `4–9` DOF Wyckoff Space):** Once mirror-plane collision barriers are removed via a bounded-core soft-sphere pre-packer calibrated to recover `sigma` blindly, at least one strictly generic `4–9` DOF Wyckoff family ($N = 16..60$) yields a verified embedded simple-$K_4$ foam beating `5.2920` (standalone non-`s^k t` TCP) or `5.3020` (undiluted bulk non-TCP).
- **`H6-Null-1` (True Emptiness of `4–9` DOF Wyckoff Space Below Thresholds):** Even under a blind-`sigma`-calibrated `128`-start bounded-core pre-packer enforcing exact generic multiplicities, zero standalone `4–9` DOF families in the audited 16 space groups ($N = 16..60$) cross `5.2920` (TCP) or `5.3020` (bulk non-TCP) $\implies$ permanently discharging `V5A-8` and closing sealed `G9-B`.

### 3.2 Mandatory Fail-Fast Sensitivity Gate `G0-16` (HARD STOP BEFORE FULL SWEEP)
- Implement a fast C/vectorized two-stage **bounded-core soft-sphere pre-packer**:
  $$U_{\text{soft}}(\theta; r_c) = \sum_{i < j,\, d_{ij}(\theta) < r_c} \left(1 - \frac{d_{ij}(\theta)^2}{r_c^2}\right)^3,$$
  evaluated over all true shortest periodic images of the exact generic Wyckoff orbits (where $U_{\text{soft}}$ is $C^2$ and **finite at $d_{ij} = 0$**, allowing mirror-plane orbits to pass freely through one another during early exploration before stiffening $r_c$ in Stage 1b!).
- **Strict Generic-Multiplicity Enforcement (`V5A-8`):** Every candidate parameter vector MUST expand to exact nominal site count $N_{\text{prim}}$ (strictly matching every orbit's generic multiplicity with minimum inter-site separation $d_{\min} > 0.05\,\bar{d}$, zero silent site drops!).
- **Blind Unseeded Calibration Test (`128` SHA-256 random starts $\to$ top-`4` distinct generic chambers $\to$ C `fast_laguerre` `L-BFGS-B` + basin-hop polish, ZERO seeded coordinates!):**
  1. `P4_2/mnm::2a+4f+8i+8i+8j` (`sigma`, $N = 30$, 5 DOFs + $c/a$ = 6 DOFs): MUST blindly recover $S_{\text{Lag}} \le 5.3015$ with exact `10 Z12 + 16 Z14 + 4 Z15` (`0` quads).
  2. `P6_3/mmc::4f+2a+6h` (`C14`, $N = 12$, 3 DOFs): MUST blindly recover $S_{\text{Lag}} \le 5.3280$ with exact `8 Z12 + 4 Z16` (`0` quads).
  3. `Pm-3n::2a+6c` (`A15`, $N = 8$, fixed sites / 0 site DOFs, 1 scale control + perturbed generic test `Pm-3n::2a+6c` / `I-43m`): MUST recover $S_{\text{Lag}} \le 5.2970$ with exact `2 Z12 + 6 Z14` (`0` quads).
- **HARD STOP RULE:** If blind `sigma` recovery fails under `G0-16`, **HALT `S16` immediately** — log the exact diagnostic failure and do NOT launch the 178-family sweep or claim `G9-B` closure!

### 3.3 Main Execution (Conditional on `G0-16` PASS)
1. **Full `178`-Family `4–9` DOF Sweep ($N = 16..60$, audited 16 space groups):**
   - Run the exact `G0-16`-calibrated pipeline (`128` SHA-256 soft-sphere starts $\to$ strict generic-multiplicity filter $\to$ deduplicate top-`4` distinct chambers $\to$ full C `fast_laguerre` `L-BFGS-B` + stage-2 polish/kick) across ALL `178` catalogued `4–9` DOF families.
   - **Full Persistence (`V5A-8`):** Explicitly ban flat-penalty `"success"` flags (any evaluation hitting a penalty wall MUST return `penalty_rejected = True` and `converged = False`). Persist for EVERY family and EVERY one of its top-4 chambers: stage-1 soft-sphere energies & generic counts, stage-2 `L-BFGS-B` exit status / iterations / objective / true $d_{\min}$ / exact site count $N$ / face-vector inventory, kick exits, and full parameter vectors for all qualifying endpoints.
2. **Deterministic SE `M1/r2` Finalist Verification (`V5A-7`, `V5A-8`):**
   - Automatically hand off to SE `M1/r2` (including `1e-4` symmetry-breaking jitter + controlled `t 1e-4; o;` resolution for any `>3`-sheet edges):
     - EVERY strictly generic converged basin with $\hat{S}_{\text{Lag}} < 5.2950$ (TCP not already `A15`/`sigma`/`C14`/`C15`),
     - EVERY strictly generic converged basin with $\hat{S}_{\text{Lag}} < 5.3050$ (non-TCP),
     - PLUS the top `5` lowest-area strictly generic non-TCP families overall (deterministic rule, no ad-hoc additions!) and the blind-recovered `sigma` & `C14` positive controls.
   - Audit EVERY `.fe`/`.dmp` with strict `max_vol_err < 1e-12`, `0` improper intersections, `0` `>3`-sheet edges, and `100%` exact reduced simple-$K_4$ links.

### 3.4 Sealed Decision Criteria (`S16`)
- **Permanent `G9-B` Closure (`KILL` of `H6-Art-1`, `H6-Null-1` Confirmed):** `G0-16` passes blind `sigma`/`C14`/`A15` recovery, $\ge 120$ strictly generic-multiplicity `4–9` DOF families complete cleanly with full stage-1/stage-2/kick logging (`0` site-drop conflations, `0` flat-penalty false successes), AND `0` standalone non-`A15`-intergrowth families cross `5.2920` (TCP) or `5.3020` (bulk non-TCP) in strict simple-$K_4$ SE `M1/r2` $\implies$ combine with `V5A-6` exact rational A2 Farkas certificates to **permanently close sealed `G9-B` and discharge `V5A-8`**.
- **Discovery Escalation (`PASS` of `H6-Art-1`):** Any verified embedded simple-$K_4$ structure achieving $S < 5.28834$ (or standalone non-`s^k t` TCP $< 5.2920$ or undiluted bulk non-TCP $< 5.30325$) immediately escalates to `p4/r2` + 5D stress relaxation + exact $\mathbb{Q}$ PL upper-bound certification!

---

## 4. Execution & Independent Audit Plan (`V6`)

1. Commit this sealed specification on `research/cycle5` BEFORE writing any Cycle 5 code or Lean files.
2. Execute **`S14`** (`G0-14` $\to$ `KelvinFoam/A15UniversalCover.lean` $\to$ uniform `3M` $N=13, 14$ zipper cleanup).
3. Execute **`S15`** (`G0-15` $\to$ Level 5 `A15` $N=8$ & $N=64$ interval + exact `Fraction` $L D L^\top$ proofs + curved SE stability $\to$ `S12` stress-free & $3\times 3\times 3$ closure).
4. Execute **`S16`** (`G0-16` blind `sigma`/`C14`/`A15` hard gate $\to$ `128`-start soft-sphere `178`-family sweep $\to$ strict simple-$K_4$ SE `M1/r2` finals).
5. Dispatch ALL raw Cycle 5 scripts, Lean modules, rational $L D L^\top$ certificates, JSON archives, and `.fe`/`.dmp` meshes to our active Independent Adversarial Verifier (`Codex gpt-6.2-sol xhigh`) for **`V6` audit** (`docs/verifications/V6_cycle5_audit.md`).
6. Apply any `V6` corrections, update `docs/CLAIM_LEDGER.md`, `docs/RESEARCH_PROTOCOL.md`, and 3D `dashboard/`, and conduct Two-Stage Zero-Anchoring Debate **`D7`** with persistent Carbon High.
