# Debate D4 — Decision Summary: Loophole Hardening & Converged Cycle 3A / 3B Split

**Date (UTC):** 2026-12-02  
**Participants:** Lead Researcher (`gemini-4-neon-xhigh`) & Persistent Abduction Partner (`gemini-4-carbon-high`, follow-up dispatches `ctx_e69de016edde` [Stage 1] and `ctx_20f9acf4b4c2` [Stage 2], Run `run_4a2574d28cf5`)  
**Protocol Compliance:** Strict Two-Stage Zero-Anchoring Abduction (`AGENTS.md` Rule 1); zero external-opinion leakage into Stage 1.

---

## 1. Transparent Attribution Separation

1. **Raw Facts Sent in Stage 1 (`docs/debates/D4_stage1_raw_facts.md`):**
   - Verified primary-source summary of Hales & Song (`arXiv:2609.00997v2`, 11 Sep 2026, Theorem 1.1: global unique minimality of the Archimedean truncated octahedron among 3D convex parallelohedra via simplex/frame/graphical-zonotope inequalities + Bernstein computer certificate, plus `[CN26b]` Cesaroni–Novaga independent proof announcement).
   - Exact `[V]` vs. `CONDITIONAL` inventory entering Cycle 3 and high-level `D3` definitions of `S8`, `S9`, `S10`. **Zero** Lead hypotheses, loophole hints, or phasing options were sent in Stage 1.
2. **Partner-Originated Stage 1 Loopholes & Analysis (`docs/debates/D4_stage1_carbon_raw.md`):**
   - Caught **10 critical loopholes** completely unanchored:
     - `S8-L1`: Extended-ring dimer-dimer hexagon sharing allows $n_{14}=0$ (`{Z12, Z13_iso_0}`) unless hexagon incidence is tracked explicitly.
     - `S8-L2`: Formalize `(1,10,2)` uniqueness **inside Lean 4 via `decide`** rather than trusting external C code `plantri`.
     - `S8-L3`: Periodic SAT must enforce **$K_4$ foam vertex links** and a **rank-3 $\mathbb{Z}^3$ translation cocycle** (excluding non-manifold links and $S^2 \times S^1$).
     - `S8-L4`: Verify whether `{Z12, Z14}` uniqueness in Dutour Sikirić et al. (2010) is proved locally or bounded-catalog only.
     - `S9-L1` *(game-saving)*: Barycentric duals have non-coplanar faces even on `A15`/`BCC`, causing 100% false non-Laguerre verdicts in `S7`'s fixed-vertex LP — must replace with **primal 4D parabolic lifting LP** ($\det_{4\times 4} \ge \varepsilon > 0$ in scalar weights $\psi_i$).
     - `S9-L2`: Positive simplex orientation $\det(\tau)>0$ allows degree-$k \ge 2$ branched covers unless paired with exact $\sum_\tau \operatorname{vol}(\tau) = |\det P|$.
     - `S9-L3`: In `G6.0`, regularize **only the volume-nullspace reduced Hessian $Z^T H Z$** (+ trust-region step cap), keeping all `Z^T H Z \succ 0` predictions bit-identical.
     - `S10-L1` *(major upgrade)*: Scale $\det P_{\mathbb{Q}} \equiv N$ to eliminate irrational $V_0^{2/3}$, project $V_i \equiv 1 \in \mathbb{Q}$, and verify **library-free pure-rational ceiling witnesses** $4 r_t^2 \ge \|(\mathbf{p}_1-\mathbf{p}_0)\times(\mathbf{p}_2-\mathbf{p}_0)\|^2$ in exact `fractions.Fraction` integer arithmetic!
     - `S10-L2` / `S10-L3`: Interior partition validity + separating `[P]` PL upper bounds from `[V]` continuum rankings & `P42a` identity.
3. **Lead-Originated Stage 2 Cross-Challenges & Convergence (`docs/debates/D4_stage2_carbon_reply.md`):**
   - Upgraded `S10-L2` from fixed `27` images to **exact rational fractional bounding-box exhaustive shift sets $\mathcal{S}(i,j)$ over all $\mathbb{Z}^3$**, coupled with the **covering-multiplicity $w(x) \equiv 1$ a.e.** zero-gap/zero-overlap proof (Carbon High added the essential **`BFS connected_components == 1`** guard excluding $S^2 \sqcup T^2$ with $\chi=2$, plus unwrapped intra-cell non-self-intersection).
   - Strictly separated **Local-Ball Shell-2/3 UNSAT** (universal over all periodic $N$ and aperiodic foams) from **Finite-Torus $N \le 28$ UNSAT** (strictly $N \le 28$), and derived exact directed half-face hexagon identity $n_{14} + e_{13,13}^{\text{hex}} = n_{13} + e_{14,14}^{\text{hex}}$ (plus Carbon High's 3D dimer corollary: $\le 8$ `Z12` neighbors per `Z13_iso_0` cell).
   - Separated three non-regularity tiers in `S9`: (i) fixed-coordinate primal 4D LP non-regularity, (ii) fixed-geometry dual `S7` LP, and (iii) global abstract combinatorial non-Laguerre realizability ($\exists\mathbb{R}$).
   - Contrasted Hales & Song's single-cell convex *lower bound* (`arXiv:2609.00997v2`) with our multi-cell curved/PL *existence upper bounds*, and compared three manuscript phasing cutoffs (`Cutoff 1`, `Cutoff 2`, `Cutoff 3`).

---

## 2. Converged Execution Decision: **`Cutoff 2` (`Cycle 3A` / `Cycle 3B` Split)**

Both Lead and Carbon High converged decisively on **`Cutoff 2`**: decouple a **100% `CONDITIONAL`-free, zero-discovery-risk `Cycle 3A` milestone package** (ready for independent scholarly manuscript drafting immediately upon Opus `V4A PASS`) from the higher-variance **`Cycle 3B` open discovery track**:

### `Cycle 3A` — Zero-Discovery-Risk Hardened Milestone Package (Executed First $\to$ Opus `V4A` $\to$ Parallel Paper 1)
1. **`Spec S10` Complete:**
   - 5D stress-free lattice optimization & converged `p4/r3` `[V]` lock of `s10_N12_f13_0_stressfree` (`closing V3 R1, R3, R4, R5, R12`), preserving local `r2`/`r3` dumps and updating 3D dashboard/STL assets.
   - Pure-rational `fractions.Fraction` (`[P]`, library-free ceiling witness $4r_t^2 \ge Q_t$ + `mpmath.iv` cross-check) space-partition ($w(x)\equiv 1$ a.e., `BFS==1`, $\chi=2$, exhaustive $\mathcal{S}(i,j)$ over $\mathbb{Z}^3$) & PL upper-bound certificates on `WP` (`r3` & `r4`), `Kelvin` (`r3`), `s10_N12_f13_0_stressfree` (`r3`), and `s6_P42a_curvedopt` (`r3`).
2. **`Spec S9-A` (`V3 R7/R8` Closure):**
   - Nullspace-only regularized ($Z^T H Z$) PSD `r0.5` KKT surrogate (`S9-L3`) + dual `S_Lag <= 5.330` handoff + full disk-persisted raw basin JSON rerun across $N = 12\dots 16$, turning `G6.2` from `CONDITIONAL` to fully auditable `[V]`.
3. **`Spec S8-A` (Zero-Risk `sorry`-Free Lean 4 Theorem + `{Z12, Z14}` Literature Audit):**
   - `sorry`-free Lean 4 module (standard axioms only) proving: (i) internal `decide` uniqueness of `Z13_iso_0` among `(1,10,2)` 3-connected planar maps (`S8-L2`), (ii) unconditional `0°`-dimer impossibility & `90°`-dimer equatorial `Z12` exclusion on cell-simple periodic covers, (iii) exact hexagon conservation $n_{14} + e_{13,13}^{\text{hex}} = n_{13} + e_{14,14}^{\text{hex}}$ (`S8-L1`, reducing to $n_{14} \ge n_{13}$ for strict rings), and (iv) $\le 8$ `Z12`-neighbor bound per `Z13_iso_0` cell.
   - Primary-source audit of `{Z12, Z14}` space-fullerene classification (`S8-L4`, Dutour Sikirić et al. 2010).
4. **Independent Opus L3 Audit `V4A`** $\implies$ **Milestone 1 Locked (`[P]+[V]`, zero `CONDITIONAL` caveats; Paper 1 drafting & optional pre-submission Gabbrielli coordinate inquiry can run in parallel!).**

### `Cycle 3B` — Decoupled High-Upside Discovery Track (Executed Immediately After `3A` $\to$ Opus `V4B`)
1. **`Spec S8-B` (`S8-SAT`):** Separate (a) **Local-Ball Shell-2/3 SAT in $\mathbb{R}^3$** (universal scope) and (b) **Periodic-Torus SAT ($N \le 28$, $K_4$ links, rank-3 $\mathbb{Z}^3$ cocycle, testing both $n_{14}=0$ and $n_{14}>0$)**; relax any SAT witness directly in SE `M 1 r3`.
2. **`Spec S9-B` (`S9-Discovery`):** Primal-4D-LP-filtered (`S9-L1`) + degree-1 volume-certified (`S9-L2`) non-regular periodic simplicial flip-annealing ($N=8\dots 16$, strict three-tier regularity classification) + high-symmetry 2–5 orbit cubic/tetragonal/hexagonal/rhombohedral Wyckoff sweep ($N=16\dots 64$, including independent SE audit of Kim `N56 = 5.294032`).
