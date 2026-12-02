# Debate D4 — Stage 1 Unanchored Audit: Hidden Loopholes, Literature Context & Cycle 3 Phasing

**Date (UTC):** 2026-12-02 | **Role:** Unanchored Abduction Partner (`gemini-4-carbon-high`)  
**Basis:** Strictly `docs/debates/D4_stage1_raw_facts.md` (`C027` Hales & Song `arXiv:2609.00997v2` + `V1`–`V3` inventory; zero pre-read Cycle 3 specs).

---

## 1. Ten Hidden Mathematical, Geometric & Computational Loopholes in Planned `S8`, `S9`, `S10`

### A. Loopholes in `S8` (Combinatorics, SAT & Lean 4 Theorems)

1. **`S8-L1` — Extended-Ring Hexagon-Sharing Invalidates Unconditional $n_{14} \ge n_{13}$ (`CRITICAL SELF-CORRECTION`):**
   - In `D3`, we noted that each `90°`-twisted `Z13_iso_0 === Z13_iso_0` dimer (`D = n_{13}/2` dimers) consumes 4 equatorial hexagons (`2n_{13}` total), giving $2n_{14} \ge 2n_{13}$ *on strict rings* (`C_k = Z14(0,12,2)`).
   - **Hidden Loophole:** In the **34 extended 1-shells (`G5.1`)**, an equatorial neighbor $C_k$ of dimer 1 (`A === B`) can be a `Z13_iso_0` cell $A'$ belonging to dimer 2 (`A' === B'`)! A **single** shared hexagonal face $H = A \cap A'$ then simultaneously satisfies an equatorial hexagon slot of dimer 1 *and* an equatorial hexagon slot of dimer 2—with **zero `Z14` cells used** ($n_{14}=0$, pure `{Z12, Z13_iso_0}` is NOT ruled out by 1-shell hexagon counting alone!).
   - **Mandatory Fix:** Restrict $n_{14} \ge n_{13}$ explicitly to *strict-ring* dimers unless joint Shell-2/3 SAT (`S8a`) first rules out dimer-dimer hexagon sharing (including checking `n_{14} = 0` pure `{Z12, Z13_iso_0}` explicitly in SAT before writing the Lean 4 theorem statement!).

2. **`S8-L2` — Unformalized External Trust in `plantri` Inside Lean 4:**
   - If the Lean 4 module defines `Z13_iso_0` as a concrete 22-vertex graph without proving *inside Lean 4* that no other 3-connected cubic planar map has face vector `(1,10,2)`, the Lean theorem silently depends on unverified external C code (`plantri`).
   - **Mandatory Fix:** Prove `(1,10,2)` uniqueness **directly inside Lean 4 (`decide`)** via finite shell expansion around the unique degree-4 dual vertex $q$ in 13-vertex planar triangulations (`< 100` finite cases, zero external axioms).

3. **`S8-L3` — Non-Manifold Links & Wrong Global Topology ($S^2 \times S^1$) in Periodic SAT:**
   - Gluing cell faces pairwise in SAT with $\chi = 0$ does **not** guarantee a space-filling periodic tiling of $\mathbb{R}^3$; it can produce pinched foam-vertex links (non-$K_4$) or manifolds like $S^2 \times S^1$ that do not lift to $\mathbb{R}^3$.
   - **Mandatory Fix:** Enforce (i) every foam vertex link is isomorphic to $K_4$, and (ii) a $\mathbb{Z}^3$ translation cocycle $\mathbf{s}_{e} \in \mathbb{Z}^3$ on directed dual edges summing to $\mathbf{0}$ on every dual triangle whose image spans a rank-3 lattice.

4. **`S8-L4` — Crystallographic vs. General Periodic Scope in `{Z12, Z14}` Literature:**
   - Space-fullerene enumerations (Dutour Sikirić et al. 2010) often impose symmetry or fundamental-domain bounds; verify in the primary text whether `A15` uniqueness on `{Z12(0,12,0), Z14(0,12,2)}` is proved locally (via 1-shell closure around straight `Z14` hexagonal rods, independent of space group or $N$) rather than citing a bounded-catalog count as a universal theorem.

### B. Loopholes in `S9` (Non-Laguerre Flip-Annealing, `S7` LP & Surrogate)

5. **`S9-L1` — Barycentric Dual Non-Coplanarity Causes 100% False "Non-Laguerre" Verdicts in `S7` (`CRITICAL`):**
   - `S7`'s current Aurenhammer LP fixes dual foam vertex coordinates $\mathbf{y}_v$ and checks whether radical planes hit those *exact* $\mathbf{y}_v$. If a periodic triangulation $\mathcal{T}$ is dualized via tetrahedron barycenters, 5- and 6-gon vertices are non-coplanar **even when $\mathcal{T}$ is `A15` or `BCC`**, causing the fixed-vertex LP to report *every* barycentric dual as "LP-infeasible / non-Laguerre"!
   - **Mandatory Fix:** Test combinatorial/geometric regularity on the **primal periodic triangulation $\mathcal{T}$** via the **4D parabolic lifting LP** in scalar vertex weights $\psi_i \in \mathbb{R}$: across every interior bistellar ridge $(i,j,k)$ shared by tetrahedra $(i,j,k,\ell)$ and $(i,j,k,m)$, enforce strict 4D convexity $\det_{4\times 4}(i,j,k,\ell; m) \ge \varepsilon > 0$ (which is feasible on `BCC`/`A15`/`N12`/`P42a` and strictly infeasible $\varepsilon_{\max} < 0$ on twisted Schönhardt complexes, completely independent of dual vertex placement!).

6. **`S9-L2` — Multi-Sheeted Branched Covers Satisfy $\det(\tau) > 0$ Everywhere:**
   - Requiring $\det(\tau) > 0$ on every tetrahedron $\tau \in \mathcal{T}$ only proves local immersion; a degree-$k \ge 2$ wrapping of $\mathbb{T}^3$ has $\det(\tau) > 0$ on every simplex while globally self-overlapping $k$-to-1!
   - **Mandatory Fix:** Require **both** $\min_\tau \det(\tau) > 0$ **and** the exact degree-1 volume sum $\sum_{\tau \in \mathcal{T}} \operatorname{vol}(\tau) = |\det P|$ (which together guarantee a global PL homeomorphism onto $\mathbb{T}^3$).

7. **`S9-L3` — Full-Space vs. Volume-Nullspace PSD Projection in `G6.0`:**
   - Projecting the full Hessian $H = H_1 + H_2$ to PSD on $\mathbb{R}^n$ corrupts valid foams because $H$ need only be positive definite on the **volume-tangent nullspace** $\ker J_V$ ($Z^T H Z \succ 0$).
   - **Mandatory Fix:** Regularize **only the reduced Hessian $Z^T H Z$** ($\lambda = \max(0, -\lambda_{\min}(Z^T H Z) + \tau_{\text{floor}})$) plus a trust-region step cap $\|dx\| \le \Delta_{\max}$, leaving all calibrated `Z^T H Z \succ 0` predictions bit-identical while preventing `P21c_b01`-type blowups.

### C. Loopholes in `S10` (Rational `[P]` Upper-Bound Certificates & Ranking Logic)

8. **`S10-L1` — Torus-Wall Flux Errors, $V_0^{2/3}$ Irrationality & Library-Free Pure Rational Proof (`CRITICAL UPGRADE`):**
   - Applying $\frac{1}{6}\sum \mathbf{p}_0 \cdot (\mathbf{p}_1 \times \mathbf{p}_2)$ to `[0,1)^3`-wrapped coordinates fails across periodic cell boundaries, and normalizing by $V_0^{2/3}$ introduces cube-root rounding.
   - **Mandatory Fix (100% Pure `fractions.Fraction` Proof, Zero Interval-Library Trust):** (i) Unwrap each cell boundary $\partial C_i$ in $\mathbb{Q}^3$ and assert exact 2-cycle edge cancellation ($\partial^2 C_i = 0$); (ii) Scale one column of $P_{\mathbb{Q}}$ by $N / \det P_{\mathbb{Q}} \in \mathbb{Q}$ so **$\det P_{\mathbb{Q}} \equiv N$ exactly** and project face centroids so **$V_i \equiv 1 \in \mathbb{Q}$ for all $i=1\dots N$** (eliminating $V_0^{2/3}$ completely!); (iii) For each unshared triangle $t$, emit a rational ceiling witness $r_t \in \mathbb{Q}_{>0}$ and verify **$4 r_t^2 \ge |(\mathbf{p}_1-\mathbf{p}_0)\times(\mathbf{p}_2-\mathbf{p}_0)|^2$ in exact `fractions.Fraction` integer arithmetic**—yielding a library-free `[P]` upper bound $\frac{2}{N}\sum_t r_t$!

9. **`S10-L2` — Surface Non-Intersection vs. Interior Partition Validity:**
   - Non-intersecting boundary triangles could still orient inward or double-cover $\mathbb{T}^3$ unless paired with orientation/partition conservation.
   - **Mandatory Fix:** Assert $V_i \equiv 1 > 0$ for each unwrapped closed $\partial C_i$, exact opposite-orientation pairing of every shared triangle across neighbor cells ($\implies \sum_{i=1}^N V_i \equiv \det P_{\mathbb{Q}} = N$), 0 non-adjacent rational triangle intersections across all 27 images, and distinct cyclic dihedral ordering of the 3 faces around every shared triple edge.

10. **`S10-L3` — Separating `[P]` Upper Bounds from `[V]` Continuum Rankings & `P42a` Identity:**
    - A `[P]` upper bound $S_{\inf}(N12\_f13\_0) \le 5.30332$ does **not** prove $S_{\inf}(N12\_f13\_0) < S_{\inf}(P42a)$ at `[P]` level (since `5.3033682` is a `[V]` continuum estimate, not a `[P]` lower bound, and Gabbrielli's unarchived coordinates leave theoretical alternative-$C2/c$-conformer ambiguity per `V3 R2`). Keep the two evidence tags strictly distinct.

---

## 2. Impact of Hales & Song (`arXiv:2609.00997v2`) & Competing Milestone Hypotheses

### Implications of `arXiv:2609.00997v2` (Sep 2026) and `[CN26b]`
Hales & Song (and independently Cesaroni & Novaga) have now closed the **flat, single-cell, convex translational ($N=1$ parallelohedron)** isoperimetric problem ($\iota_3(Z) \ge 5.3147397$), explicitly demonstrating how **structure classification + exact computer-assisted certificates** resolve classical space-filling conjectures while leaving **curved multi-cell periodic Plateau foams ($N \ge 2$)** entirely open. Notably, our pre-Cycle-3 state is **not yet self-contained**: four `V3` items remain `CONDITIONAL`/`[E]` (`R1` stress-free `N12_f13_0`, `R7` unpersisted `S6` JSON, `R9` incomplete joint Shell-2 closure, `R10` tautological `S7` LP), and zero `[P]` proofs exist yet in the repo.

### Three Competing Hypotheses on Milestone Sufficiency

1. **`M1` — High-Bar / Breakthrough-Only Hypothesis (Skeptical):**
   - *Thesis:* Because `N12_f13_0` (`≈5.30325`) sits `+0.0149` above Weaire–Phelan (`5.28834`) and improves on reconstructed `P42a` (`5.30337`) by `1.2×10⁻⁴`, numerical coordinates alone are insufficient for a major standalone milestone unless accompanied by **either** a global/TCP record (`< 5.28834` or `< 5.2940`) **or** a rigorous mathematical theorem (`[P]` topological obstruction/discharging + `[P]` exact rational certificates).
2. **`M2` — Rigorous Hybrid Theorem-Plus-Counterexample Milestone Hypothesis:**
   - *Thesis:* In the 32 years since Weaire–Phelan (1994), Gabbrielli (2009, $N=14$) was the **sole** published non-TCP periodic Kelvin counterexample family, and zero exact `[P]` PL foam upper-bound certificates or Lean-4 foam topology theorems exist. Completing `S10` + `S8` + a clean, non-conditional `S9` (`closing all V3 caveats`) **already constitutes a complete, referee-proof scholarly milestone** (*Exp. Math.* / *SIAM* / *Phil. Mag.* class): (i) minimal-$N=12$ $P\bar{1}$ non-TCP Kelvin counterexample below `P42a-rec`, (ii) exact pure-rational `[P]` equal-volume PL upper-bound certificates following the Hales–Song computer-assisted paradigm, (iii) `sorry`-free Lean 4 + SAT resolution of the `{Z12, Z13_iso_0, Z14}` halo mechanism explaining the non-TCP gap, and (iv) non-tautological `[V]` closure of non-Laguerre and high-symmetry $N=16\dots 64$ search.
3. **`M3` — Conditional Cycle-4 Continuation Hypothesis:**
   - *Thesis:* Execute Cycle 3 (`S10 -> S8 -> S9`) with strict pre-registered gates; **stop and publish under `M2`** if `S9` hits its audited `KILL` gates cleanly (avoiding aimless Cycle 4 parameter sweeps), and **trigger Cycle 4 ONLY** if `S8` SAT discovers a periodic `{Z12, Z13, Z14}` witness or `S9` discovers a verified non-Laguerre / high-$N$ basin breaking `< 5.3020` (non-TCP) or `< 5.2935` / `< 5.28834` (TCP/global).

---

## 3. Recommended Dependency-Ordered Cycle 3 Phasing

1. **Phase 3A — Lock `[V]`/`[P]` Ground Truth First (`S10` Core, ~15% budget):**
   - Relax `N12_f13_0` at its 5D stress-free lattice to `p4/r3` (`[E] -> [V]`), archive all `r2/r3` dumps (`closing V3 R1–R6, R12`), and build the **pure-rational `fractions.Fraction` `[P]` PL upper-bound certifier** (`Loopholes S10-L1, S10-L2` guarded) on `WP`, `Kelvin`, stress-free `N12_f13_0`, and `P42a-rec` so certification infrastructure is live *before* `S8`/`S9` run.
2. **Phase 3B — Decide Exact Combinatorial Truth Before Lean 4 (`S8a -> S8b`, ~35% budget):**
   - Audit `{Z12, Z14}` primary literature (`S8-L4`) and run **joint Shell-2/3 + rank-3-cocycle periodic SAT ($N \le 28$)** on `{Z12, Z13_iso_0, Z14(0,12,2)}` (`testing both n_{14}=0 and n_{14}>0`, guarding `S8-L1` and `S8-L3`). Then formalize the **strongest resulting true theorem** (including internal `decide` proof of `(1,10,2)` uniqueness, guarding `S8-L2`) in `sorry`-free Lean 4 (`S8b`).
3. **Phase 3C — Guarded Non-Laguerre & High-Symmetry Search (`S9`, ~50% budget) $\to$ Opus `V4` Audit:**
   - First pass pre-flight checks for the **primal 4D regular-triangulation LP** (`S9-L1`), **degree-1 volume embedding** (`S9-L2`), and **nullspace-damped PSD `r0.5` KKT surrogate** (`S9-L3`); then execute non-Laguerre flip-annealing ($N=8\dots 16$), persisted $N=12\dots 16$ rerun (`closing V3 R7`), and high-symmetry $N=16\dots 64$ Wyckoff search (with atomic raw-JSON persistence), followed by Opus `V4` `L3` verification and the `M2` vs. `M3` milestone gate.
