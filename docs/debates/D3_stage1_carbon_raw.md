# Debate D3 — Stage 1 Unanchored Abduction Synthesis (Post-Cycle-2)

**Date (UTC):** 2026-12-02 | **Role:** Unanchored Abduction Partner (`gemini-4-carbon-high`)  
**Basis:** Strictly `docs/debates/D3_stage1_raw_facts.md` and `docs/verifications/V3_cycle2_experiments_audit.md` (`V1`–`V3` audited facts; zero Lead-seeded tracks).

---

## 1. Structural Diagnosis of the Full Cycle 1 + Cycle 2 Evidence

Across Cycles 1 and 2, the equal-volume 3D foam landscape exhibits a **three-tier hierarchy** with two sharp gaps:
1. **Tier 1 — Isolated Global Leader:** Weaire–Phelan (`A15`, $N=8$, $Pm\bar{3}n$, `5.28833899 ± 5e-8` `[V]`).
2. **Tier 2 — Pure `{5,6}` TCP/FK Band (`5.2898` to `5.302`):** Asymptotic 1D intergrowths `s^k t` approach `A15` strictly from above with positive domain-wall energy (`k[S(s^k t) - S(A15)] = +0.0537 -> +0.0539`), while standalone TCP phases (`N56 = 5.29403` `[S]`, $\sigma = 5.29420\text{--}5.29431$ `[V]`, `H = 5.29550\text{--}5.29577` `[V]`, `Z = 5.29771\text{--}5.30673`) sit `0.0057+` above `A15` and `0.009+` below all known non-TCP foams.
3. **Tier 3 — Non-TCP Quadrilateral-Bearing Floor (`5.30325` to `5.30628`):** Despite massive curved Plateau relaxations ($\Delta_{\text{relax}} = 0.01434$ on `N12_f13_0` and `0.01276` on reconstructed `P42a`, vs. `0.00861` on `A15`), both known sub-Kelvin non-TCP basins stall ~`+0.0149` above `A15`:
   - `s3_uncon_N12_f13_0_curvedopt` ($N=12$, $P\bar{1}$): continuum `5.3032764 ± 5e-7` `[V]` (`r3` PL UB `5.3033423`), lattice-relaxed `≈ 5.303250` `[E]`;
   - `s6_P42a_curvedopt` ($N=14$, $C2/c$, matching all published invariants of Gabbrielli 2009 `P42a`): continuum `5.3033682 ± 5e-7` `[V]` (`r3` PL UB `5.3034410`), trailing `N12_f13_0` by a robust `+9.19×10⁻⁵` (`≈ +1.18×10⁻⁴` stress-free).

**The Central Mathematical Clue (`G5.0` + `G5.1`):** Why did `N12_f13_0` (`x_12 = 1/12`, $\langle F\rangle = 13.667$) and `P42a` (`x_12 = 0`, $\langle F\rangle = 13.714$) both lose `Z12(0,12,0)` (`S_i ≈ 5.2562`) and converge to virtually the same `5.3033` floor? `G5.0` (`[V]` via `plantri`) proved `Z13(1,10,2)` has **a unique isomer `Z13_iso_0`** whose single 4-gon is ringed by `[5,6,5,6]`. `G5.1` (`[V]`) then proved that in any `90°`-twisted shared-quad dimer `Z13_iso_0 === Z13_iso_0`, every one of the 4 equatorial cells receives a hexagon from `A` or `B`, **strictly forbidding `Z12(0,12,0)` from all 4 equatorial positions**! Remarkably, the unique strict 1-shell (`2×Z13_iso_0 + 4×Z14(0,12,2)`, zero `Z12`) has core mean face count $(2\cdot 13 + 4\cdot 14)/6 = 82/6 = \mathbf{13.6667}$—identical to `N12_f13_0`! Every `Z13_iso_0` quad carves out a mandatory **`Z12`-exclusion halo**.

---

## 2. Six Competing Explanatory Hypotheses (`E1`–`E6`)

### `E1` — Skeptical / Global Optimality Hypothesis: Straight Disclination Rods Make `A15` Unbeatable (`[C]`)
- **Mechanism:** Regular `Z12` dodecahedra ($116.565^\circ < 120^\circ$) cannot tile $\mathbb{R}^3$ without $+1$ disclination lines (hexagons). `A15` uniquely threads $+1$ disclinations along **straight, non-intersecting, non-branching cubic rods** of `Z14(0,12,2)` while packing `25%` `Z12`. Branching $+1$ lines (`Z15`/`Z16` in TCPs) creates irreducible volume dispersion and positive junction/wall tension ($\ge +0.044\,x_{15}$), while introducing $-1$ disclinations (4-gons) bends $+1$ lines and triggers `Z12`-exclusion halos (`G5.1`). Under `E1`, Weaire–Phelan (`5.28833899`) is the true global periodic (and space-filling) minimizer.

### `E2` — Topological / Combinatorial Obstruction Hypothesis: Multi-Shell Closure Forbids Defect-Free `{Z12, Z13_iso_0, Z14(0,12,2)}` Foams (`[C]`)
- **Mechanism:** Although `G5.1` found 1 strict 1-shell (`4×Z14` around `90°` `Z13===Z13`) and solved `A`'s cap alone (`V3 R9`), joint closure across `A-cap + B-cap + X-belt` in $\mathbb{T}^3$ was never solved. In the strict 1-shell, `A`'s two `Z14` neighbors send antipodal $+1$ disclination lines along $x$ while `B`'s two `Z14` neighbors send $+1$ lines along $y$ across an `S_4`-twisted saddle; closing these offset rods periodically without `(6,6)` contacts either **topologically forces `f4 >= 2` (`Z14(2,8,4)`) or `Z15+` cells**, or enforces a discharging bound $x_{12} \le x_{12}^{\max} \ll 0.25$ that traps total area above `5.295–5.303`.

### `E3` — Physical / Energetic Jamming Hypothesis: Dilute 4-Gon Defects Unzip in Stiff Hosts (`[C]`)
- **Mechanism:** Plateau equilibria exist only inside open chambers where all edge lengths $\ell_e > 0$. In `Track 5B`, the best `A15` compound-surgery state (`5B_comp_A15_2x1x1_N16_f17_a22`, fixed-topology `5.30085`) collapsed a triple edge to `4.5×10⁻¹⁴` (`r3` `saddle` `-0.936`) and unzipped back toward `A15` under `t; o;`. Isolated 4-gons/dimers inside `{5,6}` hosts suffer tensile collapse from surrounding pentagonal rings; mechanical stability ($\ell_{\min} > 0.2$) requires a **percolating/cooperative quadrilateral density** ($F_4/N \ge 0.5$, as in `N12_f13_0` `6/12` and `P42a` `8/14`), whose cumulative angle strain sets the `~5.303` non-TCP floor.

### `E4` — Methodological / Representation-Bias Hypothesis: Laguerre-Only Tautology, Surrogate Indefiniteness & Symmetry-Horizon Blind Spots (`[C]`)
- **Mechanism:** Opus `V3` exposed three genuine blind spots in Cycles 1–2:
  1. **Laguerre-only selection bias (`V3 R10`):** Every audited foam—including `s6_P42a_curvedopt`—was generated by `fast_laguerre`, making `S7`'s 15/15 LP pass tautological. Topologies stabilized *only* by curved saddle bending (no equal-volume flat power diagram, or flat precursor across a T1 wall) were never generated.
  2. **Indefinite-Hessian screening error (`V3 R7–R8`):** `G6.0`'s unguarded exact Hessian $H_1 + H_2$ mispredicted `s6_P21c_4x4e_N16_b01` by `0.0256` (`8.5×` the Kelvin–`N12` gap), and `S6`'s overwritten raw JSON prevented full basin audit.
  3. **Dimensionality-symmetry mismatch:** Search focused on high-DOF monoclinic/triclinic spaces at $N \le 16$ (~44D) while leaving low-DOF (4–12 parameter) **high-symmetry cubic/tetragonal/hexagonal/rhombohedral multi-orbit space** at $N \in \{16\dots 64\}$ largely unexplored.

### `E5` — Structural / Geometric Rod-Weaving & Non-Layered TCP Hypothesis (`[C]`)
- **Mechanism:** Pure `{5,6}` TCP foams (`5.2898–5.2958`) systematically beat all quad-bearing foams (`>= 5.30325`) by avoiding acute 4-gon vertex strain. Yet two geometric questions inside `{5,6}` tilings remain unverified: (i) whether `A15` is provably the *unique* periodic `{Z12(0,12,0), Z14(0,12,2)}` space-fullerene (or whether chiral/cubic rod packings such as `Ia\bar{3}d` / `I4_132` / `P4_132` weave non-intersecting `Z14` rods differently), and (ii) why high-$N$ 3D TCPs like Kim's `N56` (`5.294032`) beat $\sigma$ (`5.29420`).

### `E6` — Analytical / Variational Coupling Hypothesis: Single-Cell Bounds Cap Below `5.256`, Requiring Multi-Cell Discharging & Exact Rational Certificates (`[C]`)
- **Mechanism:** In `A15`, `Z12` already achieves $S_{12} = 5.256158 < 5.288339$ (near Coxeter's `5.254` ideal cell). Thus **no purely single-cell local inequality can ever prove a lower bound above `5.256`**! Any nontrivial rigorous bound above `5.256` must couple single-cell area lower bounds $S_{\min}(f_4, f_5, f_6)$ with **global topological conservation laws** (Euler + `G5.1` discharging). Meanwhile, on the upper-bound side, `WP`, `N12_f13_0`, and `P42a` remain IEEE-754 `[V]` numbers rather than exact rational/interval `[P]` theorems.

---

## 3. Competing Cycle 3 Research Directions, Predictions & Kill Gates

### Direction `D3-R1` — Exact Joint SAT / Discharging Theorems on `{Z12, Z13_iso_0, Z14}` & `{Z12, Z14}` Uniqueness (`Lean 4 + Combinatorics`)
- **Tests:** `E1`, `E2`, `E6`.
- **Execution:** (1) Solve the **complete joint Shell-2/Shell-3 + periodic-torus SAT/exact-cover problem** ($N \le 28$) for pure `{Z12(0,12,0), Z13_iso_0, Z14(0,12,2)}` foams (and separately test `{Z12, Z14(0,12,2)}` uniqueness of `A15`); (2) Prove an analytical **Discharging Theorem** from `G5.0`+`G5.1`'s `[5,6,5,6]` halo bounding $x_{12}$ and $\langle F\rangle$ in terms of quad/dimer density, formalizing `G5.0` + `G5.1` 1-shell `Z12`-exclusion + discharging in `sorry`-free **Lean 4**.
- **Falsifiable Prediction:** Joint multi-shell/periodic closure of pure `{Z12, Z13_iso_0, Z14(0,12,2)}` without `(6,6)` contacts is either **UNSAT** (rigorous No-Go Theorem!) or yields an explicit periodic 3-manifold witness testable directly in Surface Evolver without Laguerre seeding.
- **Discriminating Test & Kill Gate:** Run joint Shell-2/3 SAT (`< 15 min` CPU). **Kill constructive `{Z12, Z13, Z14}` discovery permanently** if UNSAT (publishing the `[P]` obstruction theorem); **kill `E2` obstruction** immediately if a periodic witness exists and relax it in SE (`M 1` `r3`).

### Direction `D3-R2` — True Non-Laguerre Multi-Phase MBO / Allen–Cahn Discovery (`Breaking the S7 Tautology`)
- **Tests:** `E4(1)` vs. `E1`/`E3`.
- **Execution:** (1) Certify `S7`'s Aurenhammer LP against a **genuinely non-Laguerre convex/curved 3D periodic cell complex** (`fixing V3 R10`); (2) Implement a fast periodic **volume-conserving multi-phase Merriman–Bence–Osher (MBO) threshold-dynamics / spectral Swift–Hohenberg generator** on $\mathbb{T}^3$ ($N \in \{6, 8, 10, 12, 14, 16\}$) with multi-material marching-tetrahedra export into SE (`M 1` + `t; o;`), seeded with random band-limited modes and two-scale `A15`+subharmonic fields.
- **Falsifiable Prediction:** Under `E4(1)`, non-Voronoi PDE evolution accesses saddle-stabilized Plateau equilibria that are combinatorially non-Laguerre or break `5.30325`.
- **Discriminating Test & Kill Gate:** Benchmark recovery of `BCC`, `A15`, and `P42a`-class foams first. **Kill `E4(1)`** if $\ge 120$ MBO/spectral runs ($N=6\dots 16$) produce zero stable non-Laguerre foams below `5.306` and zero foams beating `N12_f13_0` (`5.30325`).

### Direction `D3-R3` — High-Symmetry Multi-Orbit Crystal Sweep ($N = 16\dots 64$) + PSD-Guarded Surrogate Audit (`Fixing V3 R7–R8`)
- **Tests:** `E4(2–3)` and `E5` vs. `E1`/`E3`.
- **Execution:** (1) Fix `G6.0` by enforcing a **PSD-projected Gauss–Newton Hessian** + dual `S_Lag <= 5.330` handoff (`fixing V3 R8`) and re-run an auditable, disk-persisted $N=12\dots 16$ check (`fixing V3 R7`); (2) Systematically search **cubic, tetragonal, hexagonal, and rhombohedral space groups** (2–5 Wyckoff orbits, 4–12 DOFs) across $N \in \{16\dots 64\}$, simultaneously probing ordered sparse-quad crystals, chiral/cubic `{Z12, Z14}` rod packings, and independently auditing Kim's `N56` (`5.294032`).
- **Falsifiable Prediction:** Low-DOF high-symmetry multi-orbit space at $N=16\dots 64$ harbors ordered equilibria missed by 44D triclinic search.
- **Discriminating Test & Kill Gate:** **Kill `E4(2–3)` & `E5`** if $\ge 150$ multi-orbit space-group families ($N=16\dots 64$) plus the persisted $N=12\dots 16$ audit yield zero non-TCP foams below `5.3020` and zero standalone non-`s^k t` TCP foams below `5.2935`.

### Direction `D3-R4` — Rigorous Rational/Interval `[P]` Upper-Bound Certificates & Complete `V3` Hardening
- **Tests / Delivers:** `E6` (certified upper bounds) + full `V3 R1–R12` closure.
- **Execution:** (1) Relax `N12_f13_0` at its 5D stress-free lattice to `p4/r3` (`locking ≈ 5.303250` as `[V]`), archive all `P42a` and `N12_f13_0` `r2/r3` dumps, and fix `r2` Ritz/`saddle` scripts (`R1–R12`); (2) Build an **exact rational (`\mathbb{Q}`) volume-exact projection + rigorous interval-arithmetic (`mpmath.iv` / Lean 4) area & embeddedness verifier** on `r3`/`r4` PL meshes for `A15`, `Kelvin`, `N12_f13_0`, and `s6_P42a_curvedopt`.
- **Falsifiable Prediction & Gate:** Upgrading `r3`/`r4` dumps to exact rational $V_i \equiv 1$ (`\mathbb{Q}`) with certified interval norms proves **`[P]` mathematical theorems**: $S_{\inf} \le S_{\text{PL}}(A15) < 5.28841$ and $S_{\text{PL}}(N12\_f13\_0) < 5.303345 < S_{\text{continuum}}(P42a\text{-rec}) < S(\text{Kelvin})$ with zero floating-point trust gap.
- **Kill Gate:** Must pass independent Opus `L3` bit-exact / rational check with `0` self-intersections; Lean 4 formalization branch killed if rational square-root interval arithmetic exceeds compile budget (keeping Python/GMP rational+interval certificate `[P]`).

### Direction `D3-R5` — Topology-Conditional Cell-Energy + Discharging Lower Bounds (`Testing E1, E3, E6`)
- **Tests:** `E1`, `E3`, `E6` (lower-bound & jamming mechanics).
- **Execution:** Combine polyhedral/Kusner spherical-cone single-cell lower bounds $b(f_4, f_5, f_6)$ (or exact flat-Laguerre cell bounds) with `D3-R1`'s global discharging constraints across the 165+ cataloged topologies, and test `E3`'s percolation hypothesis ($\ell_{\min}$ vs. $F_4/N$).
- **Falsifiable Prediction & Kill Gate:** **Fast-kill unconstrained GMT lower-bound attempts** if single-cell bounds sit below `5.256` without cross-cell constraints; retain **only** if coupling with `G5.1` discharging proves a strict restricted-class theorem (e.g., bounding flat-Laguerre or `{Z12, Z13, Z14}` subclasses strictly above `4.836` / `Kusner`).
