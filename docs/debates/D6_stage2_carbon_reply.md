# Debate D6 — Stage 2: Critical Evaluation of Challenges 1–5, Pushback on L1/L2, and Converged Cycle 5 Roadmap (Carbon High)

**Protocol Compliance (`AGENTS.md` Rule 1; `assay` `I3.c–d`, `I4`, `I6`, `I7.d`, `I9`):**
This Stage 2 response evaluates all five adversarial challenges and both competing Lead directions (`L1`, `L2`) from `docs/debates/D6_stage2_lead_challenge.md` on equal footing, pushes back with exact mathematical counter-arguments where proposals fail, concedes where Stage 1 overreached, explicitly kills four low-ROI branches across both stages, and converges on **three tightly scoped, fail-fast, `V6`-auditable Cycle 5 specs (`S14`, `S15`, `S16`)**.

---

## 1. Point-by-Point Critical Evaluation of Challenges 1–4 & Lead Candidates L1–L2

### Challenge 1 (`Rank 1`): Universal-Cover Branching Check (`PASS`) vs. Mid-Tree $\mathbb{F}_p$-Nullity Depth Trap (**Conceded & Killed**)

1. **Answer to Challenge 1.1 — Why `(M1, M2)` Cannot Flip Chirality at $H_1$ and `Z12` Shells Cannot Branch (Group-Theoretic Sharp 1-Transitivity + Mandatory `G0-14` Check):**
   - **Why `(M1, M2)` vs. `(M2, M1)` cannot flip at $H_1$:** Along a directed hex edge $e$ of $H_1$, class `M1` places the waist `Z14`'s hexagonal face at the *head* vertex of $e$, while `M2` places its hexagonal face at the *tail* vertex of $e$ (so the adjacent pair `(M1, M2)` shares a perpendicular hexagon across their common vertex!). Once `z14_antipodal_4_blocked_bool` + `IsolatedZ12` force slots `1` and `4` of $H_1$ to be `Z12`, reversing `(M1, M2)` to `(M2, M1)` on slots `(2, 3)` would aim `Slot 2`'s hexagonal face into `Slot 1` (`Z12`, which has **zero** hexagons — immediate degree contradiction!).
   - **Why fresh cell attachments have zero hidden rotational/chiral degrees of freedom:** Count orientation-preserving automorphisms vs. dart orbit sizes:
     - $|\mathrm{Aut}^+(Z_{12})| = \mathbf{60} = \#(\text{all oriented darts of } Z_{12})$ $\implies$ **sharply 1-transitive** (`1` single dart orbit)!
     - $|\mathrm{Aut}^+(Z_{14})| = \mathbf{12}$ ($D_6$: 6 hex-axis rotations $\times$ 2 two-fold flips swapping the antipodal hexagons), and `Z14` has **$6 + 6 = 12$ darts of class `M1`** and **$12$ darts of class `M2`** $\implies$ $\mathrm{Aut}^+(Z_{14})$ acts **sharply 1-transitively** on all 12 `M1` darts and on all 12 `M2` darts!
     - Thus *every* fresh attachment of `Z12`, `M1`, or `M2` is unique up to a unique cell automorphism, and equatorial `K_4` vertex closure around $w_r = P_r \cap P_{r+1} \cap Q_r$ uniquely welds the top and bottom belts!
   - **Endorsement of Fail-Fast Guard:** We still adopt Challenge 1.1's **2-minute Python universal-cover 3-ball deterministic development check + classification of all Bieberbach groups ($\mathcal{G}_1..\mathcal{G}_6$) appearing in `Belt 0`'s 1,000 leaves** as hard gate `G0-14` *before* writing a single line of Lean 4.

2. **Concession on Challenge 1.2 — Exact Row-Count Proof That Mid-Tree $\mathbb{F}_p$-Nullity Fires Too Deep (**KILL $N = 15..28$ Zipper**):**
   - Challenge 1.2 is **100% mathematically right**. Let us check the row budget at fraction $\alpha \in (0, 1)$ of paired faces ($F_{\text{phys}} = 7N$ for pure `Z14`, $H = 14N$ columns):
     - At progress $\alpha$, $A_{\text{partial}}$ has $\alpha F_{\text{phys}}$ pairing rows plus at most $\frac{2}{3}\alpha F_{\text{phys}}$ closed 3-cycle edge rows ($\le \frac{5}{3}\alpha F_{\text{phys}}$ rows total, even under optimistic early closure).
     - Pruning requires $\mathrm{rank}(A_{\text{partial}}) > 2 F_{\text{phys}} - (N + 2) = \frac{13}{7} F_{\text{phys}} - 2 \approx 1.857\,F_{\text{phys}}$. Since rank cannot exceed row count, **nullity pruning is mathematically incapable of firing until $> 85\%\text{--}90\%$ of faces are paired**, where almost the entire $2.18^N$ branching tree has already been traversed!
   - **Verdict:** **KILL** Stage 1's $N = 15..28$ zipper expansion. Keep only a **5-minute uniform `3,000,000`-node cleanup on the `4 + 6` tuples at $N = 13, 14$** that Cycle 4 dropped to `500,000`, locking a clean uncapped small-$N$ horizon (`V5A-4`) while investing Rank 1's core effort into **`A15UniversalCover.lean` + `Belt 0` Bieberbach classification**.

---

### Challenge 2 (`Rank 2`): Mirror-Plane Chamber Trap — **Upgrade to `128`-Start Bounded-Core Soft-Sphere Pre-Packing Gated on Blind `sigma` + `C14` + `A15` Recovery**

- Challenge 2.1 rightly warns that singular $r^{-12}$ repulsion retains **infinite barriers** between mirror-plane ordering chambers (`2a + 4f + 8i + 8i` at $z = 0, 1/2$ in `sigma`).
- **Exact Fix:** Replace singular $r^{-12}$ warm-starting with a **two-stage `128`-start bounded-core Hertzian/Gaussian overlap pre-optimizer**:
  $$U_{\text{soft}}(\theta) = \sum_{i < j,\, d_{ij}(\theta) < r_c} \left(1 - \frac{d_{ij}(\theta)^2}{r_c^2}\right)^3$$
  Because $U_{\text{soft}}$ is **finite and smooth at $d_{ij} = 0$**, mirror-plane Wyckoff orbits pass smoothly through one another during early steps before stiffening $r_c$! At `< 2 ms`/start in C/vectorized form, **`128` starts/family take `~0.25s`** (`< 45s` across all `178` families!), passing only the top `4` distinct strict-generic-multiplicity chambers (`0` orbit-merge site drops, `0` flat-penalty `"success"` flags) to `fast_laguerre` `L-BFGS-B`.
- **Role & Hard Gate:** Justified jointly as (i) the **first genuinely sensitive scan** of `4–9` DOF high-symmetry *non-TCP* and TCP crystals ($N = 16..60$) and (ii) **clean permanent closure of `V5A-8` / `G9-B`**, gated strictly on **`G0-16` blind unseeded recovery of `sigma`, `C14`, and `A15`**.

---

### Challenge 3 (`Rank 3`): `S12` Closure — **KILL `(3b)` `65`-Cell Exact $\mathbb{Q}$ Certifier; KEEP Lightweight `(3a)` Stress-Free + $3\times 3\times 3$ $\Delta E_\infty$ Closure**

- Challenge 3.1 is persuasive: `Int-V2 N=65` (`M1/r2 = 5.299346` `[V]`, `0` intersections, `375` exact $K_4$ links) achieves `< 5.300` via $1/N$ host dilution inside `A15`, not by beating `N12_f13_0` (`5.30325`) as a compact bulk motif. Spending exact-rational Newton projection and `V6` audit time on a `65 × 65` system (`35,360` facets) yields far lower mathematical leverage than proving **Level 5 local optimality on `A15` itself (`L2.1`)**.
- **Verdict:** **KILL `(3b)`** (`65`-cell exact $\mathbb{Q}$ PL certificate) and **KEEP `(3a)`** (~10 min: dated `G0-2` `p4/r2` `s3t` benchmark alignment, full 5D PL strain convergence `< 1e-5` + matched `p4` on competing `S12` basins including `Int-V1b N65 b1`, and single $3\times 3\times 3$ $N=215, 217$ `Vac-Z14` / `Int-V2` asymptotic $\Delta E_\infty$ isolation check).

---

### Challenge 4 (`Lead Candidates L1 & L2`): Analytic Kill of `L1` & `L2.2`; Enthusiastic Adoption & Algebraic Sharpening of `L2.1`!

#### 1. Pushback & Explicit Kill on **`L1` (Coherent 1D Line Defects / Disclination Dipoles in `A15`)**:
We can resolve `L1` **analytically right now** without spending Cycle 5 compute:
- **Non-TCP 1D `[001]` line defects in `A15` were *already* measured in `S12`!** A defect in a **`2×2×1` `A15` supercell** ($c = 1\,a_{\text{A15}}$, separated by $2a \times 2a$ transversely) *is literally* a periodic array of `[001]` 1D line defects (`Vac-Z12`, `Vac-Z14`, `Int-16i`, `Int-24k`, `Int-6d` at $N=31, 33$), and **all 5** retained `10..20` quad half-faces with massive line energy $\Delta E_{\text{1D}} \in [+0.6905, +0.7755]$ per unit period $c$!
- **Why quad-free TCP (`f_4 = 0`) 1D coaxial line defects in `A15` are geometrically obstructed:** Projecting `[001]` columnar Frank–Kasper TCP foams (`{Z12, Z14, Z15}`) onto $(x,y)$ maps them bijectively onto **2D Stampfli square-triangle tilings** (`4^4` squares = `A15`; `3^2.4.3.4` = `sigma`; square-triangle strips = `s^k t`; `3^6` triangles = `Z`). Because equilateral triangles have $60^\circ$ angles ($\cos 30^\circ = \sqrt{3}/2 \notin \mathbb{Q}$) while `A15` squares have $90^\circ$ angles, **no finite bounded patch of triangles (zero-Burgers-vector 1D TCP disclination dipole) can close commensurately inside a periodic `4^4` square lattice!** Every periodic square-triangle tiling carries a macroscopic density $x_{15} > 0$ of triangle columns (either spanning a 2D `s^k t` strip at $+0.0538\,x_{15}$ or forming a `sigma`/`H` crystal at $\ge 5.2942$).
- **Verdict:** **KILL `L1`.**

#### 2. Sharp Split on **`L2` (Level 5 Optimality & Analytical Bounds)**: **KEEP & UPGRADE `L2.1`; KILL `L2.2` & `Rank 4`**
- **Pushback & Explicit Kill on `L2.2` (Fejes Tóth `B_FT` Lower Bounds) & `Stage 1 Rank 4`:**
  Fejes Tóth's convex polyhedral bound $B_{\text{FT}}(F)$ is **strictly decreasing in $F$** ($B_{\text{FT}}(12) = 5.3116$, $B_{\text{FT}}(14) \approx 5.249 \implies B_{\text{FT}}(\text{Kelvin}, 14) < B_{\text{FT}}(\text{A15}, 13.5) \approx 5.265 < 5.28834$). Because single-cell spherical-cap isoperimetry ignores multi-cell $109.47^\circ$ Plateau angle compatibility, it ranks `Kelvin` and `sigma` *below* `A15` and applies only to flat convex cells. **KILL `L2.2` and `Rank 4`.**
- **Major Algebraic Breakthrough Supporting `L2.1` (Level 5 Certified Local Optimality of `A15`):**
  Look at why Weaire–Phelan (`A15`, `Pm-3n::2a+6c`, $N=8$) admits a **100% rigorous `[P]` exact-arithmetic local-minimality proof** over the full 26-DOF equal-volume periodic Laguerre manifold $\mathcal{M}_{\text{Lag}}(8)$ ($21$ site DOFs modulo translation $+ 5$ unimodular lattice strain DOFs):
  1. **Exact Symmetry Stationarity ($\nabla = 0$ Without Numerical Root-Finding!):** In `Pm-3n`, Wyckoff orbits `2a` $(0,0,0)$ and `6c` $(1/4,0,1/2)$ and the cubic metric $P = 2 I_3$ have **zero** symmetry-invariant site or traceless-strain parameters! By Palais's Principle of Symmetric Criticality, $\nabla_{X, S} S_{\text{Lag}}(X_{\text{A15}}, 2 I_3, \Delta w^*) = \mathbf{0}$ holds **identically by exact group invariance**!
  2. **Exact Degree-3 Algebraic Weight $\Delta w^*$:** At rational sites $X_{\text{A15}} \in \frac{1}{4}\mathbb{Z}^{8\times 3}$, every Laguerre vertex of `Z12` is an exact rational affine function of the single scalar weight difference $\Delta w = w_{14} - w_{12}$, so $V_{12}(\Delta w) = 1$ is an **explicit univariate cubic polynomial equation over $\mathbb{Q}$**!
  3. **Certified Positive-Definite Hessian (`[P]`):** Using rigorous ball/interval differentiation (`mpmath.iv` / rational interval arithmetic) around the enclosed root $\Delta w^*$ + implicit differentiation of $V(X, S, w) = \mathbf{1}$, we enclose the exact $26 \times 26$ reduced Hessian $H_{\text{Lag}}^{(N=8)}$ (and the $194 \times 194$ $2\times 2\times 2$ $N=64$ supercell phonon Hessian ruling out $\mathbf{k} \in \{X, M, R\}$ zone-boundary instabilities!) and certify $H \succ 0$ via **exact rational $L D L^T$ positive-diagonal congruence** `[P]`, paired with curved SE `r2/r3` Ritz + 5D curved strain Hessian eigenvalues `[V]`!

---

## 2. Combined Kill Ledger (Stage 1 + Stage 2)

| Candidate Branch | Source | Verdict | Decisive Reason for Kill |
|---|---|---|---|
| $N = 15..28$ $\mathbb{F}_p$-nullity periodic zipper | Stage 1 Rank 1 | **KILLED** | $\mathrm{rank}(A_{\text{partial}}) > \frac{13}{7}F_{\text{phys}} - 2$ cannot fire before $\sim 88\%$ depth; does not beat $2.18^N$. |
| `L1`: Coherent 1D line defects / dipoles in `A15` | Stage 2 `L1` | **KILLED** | Non-TCP 1D `[001]` defects already tested in `S12` `2×2×1` (`+0.69..+0.78`); quad-free TCP 1D dipoles obstructed in `4^4` by $\sqrt{3}/2 \notin \mathbb{Q}$. |
| `(3b)`: `65`-cell exact $\mathbb{Q}$ PL cert on `Int-V2 N=65` | Stage 1 Rank 3 | **KILLED** | Dilute supercell (`V5B` `[V]` `5.29935`) has far lower `[P]` ROI than Level 5 local optimality on `A15` itself (`L2.1`). |
| `L2.2` Fejes Tóth Lean bounds & `Rank 4` surrogate | Stage 2 `L2.2` / Stage 1 Rank 4 | **KILLED** | $B_{\text{FT}}(F)$ decreases monotonically in $F$ ($B_{\text{FT}}(\text{Kelvin}) < B_{\text{FT}}(\text{A15})$), applies only to convex cells, and adds zero Kelvin discrimination. |

---

## 3. Converged Cycle 5 Roadmap: Three Fail-Fast, `V6`-Auditable Specs (`S14`, `S15`, `S16`)

### `Spec S14`: Universal-Cover Rigidity of Weaire–Phelan (`A15UniversalCover.lean`), `Belt 0` Bieberbach Classification & Clean $N \le 14$ `{Z12, Z14}` Horizon
- **Hypotheses Tested:** `H6-Top-1` (`IsolatedZ12 + MeridionalHexWaist` uniquely forces the infinite `A15` universal cover; `Belt 0` closed leaves are Bieberbach/sublattice quotients of `A15`, including $\mathcal{G}_6$ Hantzsche–Wendt at $N=16$) and bounded `{Z12, Z14}` periodic uniqueness at uniform `3M` budget through $N = 13, 14$.
- **Fail-Fast Gate (`G0-14`, $\le 5$ min, BEFORE any Lean 4 edits):**
  1. Run exact Python pointed universal-cover 3-ball propagation (`no quotient identifications`) under `IsolatedZ12 + MeridionalHexWaist` to verify **exact `1`-way determinism (`0` branching)**.
  2. Lift `Belt 0`'s 16-cell $H_1 = \mathbb{Z}/4 \oplus \mathbb{Z}/4$ C leaf to its 4-fold translation cover ($64$ cells), verify exact dart isomorphism to $2\times 2\times 2$ `A15`, and classify all flat Bieberbach groups ($\mathcal{G}_1..\mathcal{G}_6$) occurring among `Belt 0` leaves.
- **Main Execution & PASS/KILL Criteria:**
  - **Lean 4 (`KelvinFoam/A15UniversalCover.lean`, `sorry`-free, `0` `native_decide`, constructive axioms):** Construct $\mathrm{A15}_\infty$ over $\mathbb{Z}^3$, prove it models complete $K_4$-link `IsolatedZ12 + MeridionalHexWaist`, and prove every finite connected model $M$ receives a unique root-preserving covering surjection $\Phi: \mathrm{A15}_\infty \twoheadrightarrow M$, deriving $n_{14} = 3 n_{12}$ **unconditionally as a corollary** (closing `V5A-1`).
  - **Uniform `3M`-Budget Zipper Cleanup ($N = 13, 14$):** Re-run only the `4` restricted + `6` unrestricted $N=13, 14$ tuples that Cycle 4 dropped to `500k` at full `3,000,000` budget with complete witness serialization (`sigma`, `mates`, `d_2`, SNF, `gains`, closing `V5A-4`).
  - **`PASS`:** `G0-14` confirms 1-way universal-cover determinism & $\mathcal{G}_6 \twoheadleftarrow 2\times 2\times 2\text{ A15}$ isomorphism + `lake build` compiles `A15UniversalCover.lean` cleanly (`[P]`) + exact uncapped horizon $N^* \in \{12, 13, 14\}$ recorded. **`KILL` Lean branch immediately** if `G0-14` finds universal-cover branching.
- **Compute & `V6` Footprint:** ~10 CPU min + `< 2` min deterministic `lake build` & `#print axioms` audit.

---

### `Spec S15`: Level 5 Certified Local Optimality of `A15` (`L2.1`) & Stress-Free Asymptotic `S12` Closure (`3a`)
- **Hypotheses Tested:** Level 5 strict local optimality of `A15` across all site, strain, and $2\times 2\times 2$ phonon perturbations (`H6-Null-1`), plus clean closure of `S12` isolated 0D defect energies (`H6-Geom-1`, `V5B-1..V5B-6`).
- **Fail-Fast Gate (`G0-15`, $\le 5$ min):**
  - Derive the exact univariate rational polynomial $p_3(\Delta w) = V_{12}(\Delta w) - 1 = 0$ at `(X_A15, 2 I_3)`, enclose $\Delta w^*$ in rigorous `100`-digit ball arithmetic, verify exact $\nabla_{X, S} S_{\text{Lag}} = \mathbf{0}$ by `Pm-3n` symmetry, and check float eigenvalues of $H_{\text{Lag}}^{(N=8)}$ ($26\times 26$) before running full interval/$\mathbb{Q}$ certification.
- **Main Execution & PASS/KILL Criteria:**
  1. **Part A — Level 5 Certified Local Minimality of `A15` (`[P]` Laguerre + `[V]` Curved Plateau):**
     - Enclose the exact $26 \times 26$ volume-constrained site + 5D unimodular-strain Hessian $H_{\text{Lag}}^{(N=8)}$ and the $194 \times 194$ $2\times 2\times 2$ ($N=64$) supercell Hessian $H_{\text{Lag}}^{(N=64)}$ in rigorous interval arithmetic (`mpmath.iv` / rational bounds) and prove strict positive definiteness via **exact `fractions.Fraction` $L D L^T$ certification** (`[P]`, zero `sorry`/float gaps!).
     - Measure curved Surface Evolver `A15` (`M1/r2`, `M1/r3`, `p4/r2`) lowest non-translation Ritz Hessian eigenvalue and 5D curved volume-preserving strain Hessian eigenvalues (`[V]`).
  2. **Part B — Lightweight `S12` Stress-Free & $3\times 3\times 3$ Asymptotic Closure (~10 min):**
     - Lock `G0-2` to audited `p4/r2` `s3t` (`5.29181207 ± 5e-7`, $\Delta E_{\text{wall}} = +0.107665 ± 1.5e-5$, `V5B-1`).
     - Relax 5D PL strain (`||grad_strain||_F < 1e-5`) + matched `p4` across competing embedded `S12` basins (including `Int-V1b N65 b1`), audited with exact simple-$K_4$ & `0` `>3`-sheet checks (`V5B-4..V5B-6`).
     - Run `Vac-Z14` ($N=215$) and `Int-V2-6d` ($N=217$) in a $3\times 3\times 3$ `A15` supercell (`Laguerre` + unlocked `M1/r2`) to isolate $\Delta E_\infty$ from periodic-image overlap.
  - **`PASS`:** Exact $\mathbb{Q}$ $L D L^T$ certificates prove $H_{\text{Lag}}^{(N=8)} \succ 0$ and $H_{\text{Lag}}^{(N=64)} \succ 0$ (`[P]`), curved SE Ritz & 5D strain Hessians $> 0$ (`[V]`), and all stress-free `S12` / $3\times 3\times 3$ point defects confirm $\Delta E > +0.60$ (**closing `S12`: `H-Geom-1` KILLED, `H-Null-1` & `H-Art-2` PASSED**).
- **Compute & `V6` Footprint:** ~20–25 CPU min total; `V6` independently re-verifies the exact cubic $\Delta w^*$ polynomial, interval Hessian enclosures, exact `Fraction` $L D L^T$ certificates, and `.fe` dumps.

---

### `Spec S16`: Blind-`sigma`-Calibrated Bounded-Core Soft-Sphere Wyckoff Sweep ($N = 16..60$) & Final `G9-B` Closure
- **Hypotheses Tested:** `H6-Art-1` vs. `H6-Null-1` (whether close-packed chambers of `4–9` DOF Wyckoff space in $N = 16..60$ contain any uncatalogued TCP `< 5.2920` or undiluted bulk non-TCP `< 5.3020` foam), while permanently discharging `V5A-7`, `V5A-8`, and `G9-B`.
- **Fail-Fast Gate (`G0-16`, $\le 5$ min HARD SENSITIVITY GATE):**
  - Run **unseeded blind** `128`-start bounded-core soft-sphere pre-packing $\to$ strict generic-multiplicity filter $\to$ top-`4` `fast_laguerre` `L-BFGS-B` (flat-penalty `"success"` banned!) on `P4_2/mnm::2a+4f+8i+8i+8j` (`sigma`, $N=30$), `P6_3/mmc::4f+2a+6h` (`C14`, $N=12$), and `Pm-3n::2a+6c` (`A15`, $N=8$).
  - **HARD STOP:** Must blindly recover `sigma` ($S_{\text{Lag}} \le 5.3015$, `10 Z12 + 16 Z14 + 4 Z15`), `C14` ($S_{\text{Lag}} \le 5.3280$), and `A15` ($S_{\text{Lag}} \le 5.2970$). If blind `sigma` recovery fails, **HALT `S16` immediately**!
- **Main Execution & PASS/KILL Criteria (~15–20 min):**
  - Execute the calibrated `128`-start soft-sphere $\to$ top-`4` `fast_laguerre` pipeline across all `178` `4–9` DOF families ($N = 16..60$), enforcing exact generic orbit populations at every evaluation and persisting all stage-1, stage-2, and kick/basin records (`V5A-8`).
  - Relax all finalists with $\hat{S} < 5.2950$ (non-`s^k t` TCP) or $< 5.3050$ (non-TCP) in SE `M1/r2` with symmetry-breaking `1e-4` jitter + `t 1e-4; o;` on any `>3`-sheet edges, requiring `0` improper intersections, `vol_err < 1e-12`, `0` `>3`-sheet edges, and `100%` exact simple-$K_4$ vertex links (`V5A-7`).
  - **`KILL` (`G9-B` Permanently Closed):** `G0-16` passes blind `sigma`/`C14`/`A15` recovery, $\ge 120$ strictly generic-multiplicity families complete, and `0` standalone non-`A15`-intergrowth families cross `5.2920` (TCP) or `5.3020` (bulk non-TCP) $\implies$ combine with `V5A-6` exact `Fraction` Farkas certificates to **close sealed `G9-B` completely**.
  - **`PASS` (Discovery Escalation):** Any verified embedded $K_4$ structure with $S < 5.28834$ or undiluted bulk non-TCP $S < 5.30325$ escalates to `p4/r2` + exact $\mathbb{Q}$ certification.
- **Compute & `V6` Footprint:** ~20 CPU min total; `V6` replays blind `sigma` seed stream, generic-multiplicity audit, and top `.fe` dumps.
