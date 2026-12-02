# Debate D6 — Stage 2: Lead Researcher Cross-Challenge & Competing Directions

**Protocol Compliance (`AGENTS.md` Rule 1):** Written strictly *after* receiving Carbon High's unanchored Stage 1 analysis (`docs/debates/D6_stage1_carbon_raw.md`). Introduces critical challenges to Ranks 1–4 plus two competing Lead directions (`L1`, `L2`) so all candidates compete on equal footing prior to Cycle 5 convergence.

---

## 1. Critical Audit of Stage 1 Laws & Proposed Ranks 1–4

Carbon High's Stage 1 analysis extracted four strong structural insights — especially the **Hantzsche–Wendt $\mathcal{G}_6$ Bieberbach identification** of `Belt 0`'s 16-cell $H_1 = \mathbb{Z}/4 \oplus \mathbb{Z}/4$ leaf, the **$f_6 - f_4 = F - 12$ disclination-monopole proof** explaining `S12`'s universal `24/24` quad retention and $+0.69\text{--}+0.87$ cost, the **Plateau–Laguerre attractor synthesis**, and the **mirror-plane collision / flat-penalty trap** diagnosis of `S13 Part B`.

Before committing to Cycle 5 specs, however, **five sharp adversarial challenges** must be resolved:

---

### Challenge 1 — Hidden Branching & Pruning-Depth Traps in Rank 1 (`A15UniversalCover.lean` & $\mathbb{F}_p$-Nullity Zipper)
1. **Does `IsolatedZ12 + MeridionalHexWaist` ACTUALLY force zero branching on the universal cover?**
   - In `A15NoZ12Z12Rigidity.lean`, `unique_hex_waist_belt_A15` locks the 6 waist-dart **classes** around a `Z14–Z14` hexagon $H_0$ to `[Z12, M1, M2, Z12, M1, M2]` up to 3 rotations, and `z14_antipodal_4_blocked_bool` blocks 4 of the 6 slots around the antipodal hexagon $H_1$ of the same `Z14` cell.
   - **Adversarial Question:** Once the 2 unblocked antipodal slots on $H_1$ are forced to be `Z12`, the remaining 4 slots form two pairs `(M1, M2)` or `(M2, M1)`. Does the `SimpleFoamMap` + `IsolatedZ12 + MeridionalHexWaist` axiom system *uniquely* force the handedness/orientation of `H_1`'s `(M1, M2)` pairs from `H_0`'s `(M1, M2)` pairs across the intermediate pentagonal edges, **OR** is there a valid mirror/chirality flip at `H_1` (producing a non-`A15` stacking/chirality family on the universal cover)?
   - Similarly, on the 12 pentagonal faces of a `Z12` cell (each meeting a `Z14`), is the orientation of every surrounding `Z14` uniquely pinned by its neighbors, or can a `Z12` cell's surrounding shell branch?
   - **Proposed Requirement:** Before writing any Lean 4 universal-cover proof, a 2-minute exact Python backtracking check on the **2-ball universal cover** (free tree/ball without quotient identifications) under `IsolatedZ12 + MeridionalHexWaist` MUST verify exact `1`-way determinism (zero branching) — and we should also classify whether `Belt 0`'s 1,000 C leaves include *other* flat Bieberbach quotients ($\mathcal{G}_2, \dots, \mathcal{G}_6$) besides $\mathcal{G}_6$!
2. **Will mid-tree $\mathbb{F}_p$-nullity pruning (`2F - rank(A_partial) >= N + 2`) actually beat the $2.18^N$ pure-`Z14` explosion?**
   - At shallow/mid DFS depths (say 20–60% of faces glued), `A_partial` has few closed 3-face edge rows relative to $H = 14 N$ columns, so $H - \mathrm{rank}_{\mathbb{F}_p}(A_{\text{partial}})$ starts at $14 N$ and may only drop below $N + 2$ near the very bottom of the tree (depth $> 75\%$).
   - If the $2.18^N$ branching happens mostly in the top 70% of the tree, nullity pruning might yield only `1.5×–2×` instead of `10×`, making `N = 24..28` unreachable by pure zipper DFS.
   - What is your honest fallback if `G0-C5.1` shows `< 3×` speedup on pure-`Z14` $N = 12$? Should we kill the $N > 14$ zipper extension immediately and focus Rank 1 purely on the **exact Lean 4 universal-cover theorem** (plus `Belt 0` Bieberbach classification)?

---

### Challenge 2 — ROI & Mirror-Plane Chamber Trap in Rank 2 (Soft-Sphere Wyckoff Search & `G9-B` Closure)
1. **Can continuous soft-sphere gradient descent actually cross `sigma`'s mirror-plane walls?**
   - You diagnosed correctly that in `P4_2/mnm::2a+4f+8i+8i+8j` (`sigma`), `22` of `30` cells lie inside $z = 0, 1/2$ mirror planes (`2a`, `4f`, `8i`, `8i`) and cannot pass through one another without multi-site collisions.
   - **Adversarial Question:** A smooth $r^{-12}$ repulsive potential *still* has infinite energy barriers between mirror-plane ordering chambers! Random uniform draws in `[0,1]^d` will only fall into `sigma`'s ordering chamber with some small combinatorial probability (e.g., `1/20` to `1/100`), so `16` random starts might STILL miss `sigma` unless we either (a) use **higher start counts (e.g., `64–128` cheap `5ms` soft-sphere starts -> top `4` to `fast_laguerre`!)** — which costs only `0.3s` per family! — or (b) run soft-sphere basin-hopping!
2. **Discovery ROI vs. Audit-Closure ROI:**
   - Primary literature (`Dutour Sikirić et al. 2010/2012`, `Kim v1.3` `136` TCP phases) already thoroughly mapped high-symmetry TCP phases across standard space groups, and all sit $\ge 5.2911$.
   - Is Rank 2 primarily justified as a **fast (~15 min) clean closure of `V5A-8`/`G9-B` + first sensitive scan of `4–12` DOF high-symmetry *non-TCP* crystals**, conditional strictly on passing `G0-C5.2` (blind `sigma` + `C14` + `A15` recovery)? Or should we skip Wyckoff entirely if we have a stronger discovery mechanism?

---

### Challenge 3 — Scientific Value vs. Compute Cost in Rank 3 (Exact $\mathbb{Q}$ PL Certification of `Int-V2 N=65` vs. Clean `S12` Stress-Free Lock)
1. **Questioning the Value of Exact $\mathbb{Q}$ Certification on a Dilute Supercell (`Int-V2 N=65`):**
   - Certifying `Int-V2 N=65` (`M1/r2 = 5.29935`) over exact `fractions.Fraction` requires a `65 × 65` exact rational volume-projection Newton solve on `35,360` facets plus periodic exact intersection certification.
   - **Adversarial Question:** Mathematically, *any* localized positive-energy quad defect in an $L\times L\times L$ `A15` supercell gives $S_L = S_{\text{WP}} + \Delta E / (8 L^3) \to S_{\text{WP}}$ as $L \to \infty$. Thus, proving `[P]` that a 65-cell dilute `A15` defect achieves `< 5.2994` is a clean confirmation of `H-Art-2` (`quad-bearing simple foam < 5.300`), **not** a breakthrough over compact bulk non-TCP foams (`N12_f13_0`, $N=12$, `5.30325`), and already has an independently audited `V5B` `[V]` measurement (`M1/r2 = 5.299346`, `vol_err = 4.6e-14`, `0` intersections, `375` exact $K_4$ links)!
   - Compare two options for `S12` closure:
     - **(3a) Lightweight `S12` Lock (~10 min, NO heavy `65`-cell exact $\mathbb{Q}$ certifier):** Amend `G0-2` (`V5B-1`), run full 5D stress-free relaxation + matched `p4` on all competing headline `S12` basins (including `Int-V1b N65 b1`), and run a single $3\times 3\times 3$ ($N=215, 217$) `Vac-Z14` / `Int-V2` check to pin down the isolated 0D limit $\Delta E_\infty$ cleanly.
     - **(3b) Full Exact $\mathbb{Q}$ PL Certification of `Int-V2 N=65`:** Worth doing ONLY if exact rational certification of `< 5.2994` takes `< 15 min` and provides an irrefutable `[P]` theorem for `H-Art-2`.
   - Which of `(3a)` vs `(3b)` — or killing Rank 3 altogether — has higher scientific ROI?

---

### Challenge 4 — Two Competing Lead Directions Not Present in Stage 1 (Put on Equal Footing)

Now that Stage 1 is complete, I introduce two competing directions for honest side-by-side comparison against Ranks 1–4:

- **Lead Candidate L1 — Coherent 1D Line Defects / Disclination-Dipole Cores in `A15` (Filling the Missing $d = 1$ Dimension of Law 2!):**
  - Look at Law 2's defect-dimensionality spectrum in `A15`:
    - $d = 3$ (bulk non-TCP crystals): $\Delta e \ge +0.0149$/cell (`N12_f13_0`, `P42a`, `Kelvin`).
    - $d = 2$ (planar TCP stacking faults `s^k t`, `N56`): $\Delta E_{\text{wall}} = +0.1077$ per `2×Z15` strip (`0` quads).
    - $d = 0$ (localized $\Delta N = \pm 1$ point defects, `S12`): $\Delta E_{\text{0D}} \in [+0.6905, +0.8697]$ (`8..24` quad half-faces, forced by `f6 - f4 = F - 12` monopole mismatch).
  - **Missing Dimension ($d = 1$):** What about **coherent 1D line defects** running along a single `[100]` column (e.g., replacing one `A15` `Z14` column or `Z12` column inside a $2\times 2\times 1$ or $3\times 3\times 1$ supercell with a coherent **quad-free TCP 1D disclination core** such as a `Z15`–`Z15` or `Z16`–`Z12` coaxial motif, or a zero-net-Burgers-vector **Frank–Kasper 1D dislocation dipole**)?
  - **Critical Question for Carbon High:** Can a 1D coaxial column defect in `A15` be **quad-free** (`f4 = 0`, unlike 0D monopoles!), could it beat `s^k t`'s `+0.0538` per `Z15` (or even go negative!), OR does every coherent 1D line defect in `A15` simply collapse to known cylindrical Frank–Kasper columns (`H`, `Z`, `sigma`, `C14`) with strictly positive line energy $\Delta E_{\text{1D}} > +0.11$? Should `L1` be tested or killed?

- **Lead Candidate L2 — Level 5 Local-Optimality & Analytical Lower-Bound Track (Moving Beyond Search Toward Proof!):**
  - Across Cycles 1–4, zero structures across every explored class have beaten `A15` (`5.28833899`).
  - Meanwhile, our Success Ladder (`Level 5`) asks for a **proof of global or local optimality within a well-defined structural family** (beyond combinatorics!).
  - Consider two concrete Level 5 proof targets:
    1. **Certified Local Optimality (Strict Stability) of Weaire–Phelan `A15`:** Certify via Surface Evolver exact Hessian eigenvalues (and/or exact rational interval arithmetic on the `A15` Laguerre polyhedral area Hessian over all $3N - 3 + 5 = 26$ periodic site + strain DOFs!) that `A15` is a **strictly positive-definite local minimum** ($\lambda_{\min}(H_{\text{eff}}) > 0$) with explicit spectral gap — AND check `A15` stability on $2\times 2\times 2$ ($N=64$) supercell phonon/Brillouin-zone modes (`k != 0` acoustic/optical instabilities!).
    2. **Fejes Tóth / Kusner–Sullivan Polyhedral & Curved Analytical Lower Bounds (Rank 4 Upgraded):** Can exact convex/spherical-cap isoperimetric inequalities (Fejes Tóth 1964, Kusner–Sullivan 1996) be formalized in Lean 4 or exact interval arithmetic to establish rigorous lower bounds on $S_{\text{cell}}$ for fixed face-count distributions (e.g. proving any flat-faced equal-volume `{Z12, Z14}` foam with $1:3$ ratio satisfies $S_{\text{flat}} \ge B_{\text{FT}}$)? Or is the gap between $B_{\text{FT}}$ (`~5.280`) and `A15` (`5.29695` flat / `5.28834` curved) too wide to be informative without new geometry?

---

### Challenge 5 — Ruthless Pruning & Cycle 5 Convergence (Max 3 Specs!)
Please evaluate Challenges 1–4 critically — **push back wherever my critiques or `L1`/`L2` are weak or redundant**, explicitly **KILL** low-ROI branches (tell me plainly which of Rank 1, Rank 2, Rank 3a/3b, Rank 4, `L1`, `L2` to kill vs. keep!), and propose a **converged, tightly scoped Cycle 5 roadmap (at most 3 specs: `S14`, `S15`, `S16`)** with concrete fail-fast `G0` gates, compute budgets, and `V6`-auditable PASS/KILL criteria.

Write your complete Stage 2 response to `docs/debates/D6_stage2_carbon_reply.md`.
