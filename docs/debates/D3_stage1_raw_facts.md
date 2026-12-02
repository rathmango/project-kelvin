# Debate D3 — Stage 1: Raw Verified Cycle 1 + Cycle 2 Facts (Strict Zero-Anchoring)

**Date:** 2026-12-02  
**Protocol:** Two-Stage Zero-Anchoring Abduction (`AGENTS.md` Rule 1).  
**Notice to Carbon High:** This document contains **ONLY** raw verified facts, Opus-audited measurements (`V1`, `V2`, `V3`), verified primary-source literature status, and executed experimental outcomes (including kills, conditional verdicts, and methodological limitations). The Lead Researcher has intentionally withheld all hypotheses, candidate directions, and mechanism proposals.

---

## 1. Verified Reference Baselines & Literature Status

All area values below are reported as dimensionless interfacial area per unit-volume cell,
$$S_{\text{cell}} = \frac{2 A_{\text{unshared}}}{N V_{\text{cell}}^{2/3}}$$
(with shared faces counted once in $A_{\text{unshared}}$; factor of 2 converts to total boundary area per unit-volume cell; verified exact equivalence with the Brakke / Weaire–Phelan convention).

1. **Weaire–Phelan (`A15`, $N=8$, $Pm\bar{3}n$, `2×Z12(0,12,0) + 6×Z14(0,12,2)`):** `[V]` (Opus `V1`)
   - Continuum: **`5.28833899 ± 5×10⁻⁸`** (`r4` PL UB `5.2884049`, `r3` PL UB `5.2886031`).
2. **Kelvin (`BCC`, $N=2$, $Im\bar{3}m$, `2×Z14(6,0,8)`):** `[V]` (Opus `V1`)
   - Continuum: **`5.30627602 ± 5×10⁻⁸`**.
3. **Analytic / Isoperimetric Context (Primary Literature):** `[P]`
   - Single-cell isoperimetric bound (sphere): $(36\pi)^{1/3} = 4.8359758620\dots$.
   - Equal-volume soap-bubble / foam lower bounds (Kusner 1992, Sullivan 1998, Cox–Graner–Vaz 2013, Milman–Neeman 2022–2024, Cesaroni–Novaga 2023–2026): no proof of global optimality of Weaire–Phelan in $\mathbb{R}^3$, and no general proof that global minimizers of equal-volume space-filling perimeter in $\mathbb{R}^3$ must be periodic or have bounded cell diameter; existing rigorous lower bounds remain far below `5.288339`.
4. **Frank–Kasper / Tetrahedrally Close-Packed (TCP) Foams:**
   - **Cycle 1 Opus-Verified (`V2`) TCP Baselines:** `[V]`
     - `C15` (`N=24`): `5.324204`
     - `C14` (`N=12`): `5.324204`
     - `Z` (`N=7`): `5.306728`
     - `H` (`N=15` primitive): `5.2955041 ± 1e-6`
     - `sigma` (`N=30`): `5.2941954 ± 1e-6`
     - `s2t` (`N=23`, $x_{15}=2/23$): `5.2930128 ± 1e-6`
     - `s3t` (`N=31`, $x_{15}=2/31$): `5.2918131 ± 1e-6`
     - `s4t` (`N=39`, $x_{15}=2/39$): `5.2911035 ± 1e-6`
     - Empirical excess over `A15` along `s^k t` (`k=2,3,4`): $(S(s^k t) - S(A15)) / x_{15}$ rises slowly from `+0.0537` to `+0.0539` (strictly positive, non-decreasing $Z_{15}$ defect slope as $x_{15} \to 0^+$).
   - **Unrefereed TCP Catalogue (Kim, Nov 2026, GitHub `HyukdongKim/tcp-foam-catalog`):** `[S]`
     - Lists numerous TCP foams between `5.294` and `5.302`: `N56 = 5.294032`, `σ = 5.2942`, `K = 5.2952`, `H = 5.2955`, `F = 5.2958`, `E11 = 5.2982`, `J = 5.2990`, `ν = 5.3014`, `N53 = 5.3015`, `N54 = 5.3018`. None reported below Weaire–Phelan (`5.288339`).
   - **Disclination / Cox (2017) `DQ-A` / Aperiodic-TCP Notes:** Literature has also studied quasicrystal/approximant foams and non-cubic TCP tilings; no verified equal-volume structure beats `5.288339`.
5. **Published Non-TCP Kelvin-Beaters (Literature searched to 2026-12-02):** `[P]` / `[V]` (`V2`, `V3`)
   - Gabbrielli (2009, *Phil. Mag. Lett.* 89:483–491) reported 15 periodic equal-volume foams beating Kelvin constructed via Swift–Hohenberg (`P42`), with reported costs `5.303–5.306` (3 decimals). The lowest reported is `P42a` ($N=14$, $C2/c$, `4×Z13(1,10,2) + 4×Z14(1,10,3) + 4×Z14(2,8,4) + 2×Z14(0,12,2)`, zero `Z12`, $\langle F \rangle = 13.714$, reported `5.303`).
   - No other published non-TCP equal-volume foam below `5.3033` was located in primary or extended literature searches through 2026-12-02.

---

## 2. Verified Non-TCP Structures from Cycles 1 & 2 (Opus `V2` & `V3` Locked)

| Structure | $N$ | Space Group | Cell Inventory | $\langle F \rangle$ | Flat Laguerre $S_{\text{Lag}}$ | Curved Relaxation $\Delta_{\text{relax}}$ | `r3` PL Upper Bound `[V]` | Locked Continuum (`p4/r3`) `[V]` | Residual Lattice Stress | Stability (`r3` Ritz + `saddle`) & Embedding |
|---|---:|---|---|---:|---:|---:|---:|---:|---|---|
| **`s3_uncon_N12_f13_0_curvedopt`** | 12 | $P\bar{1}$ (#2) | `1×Z12(0,12,0) + 2×Z13(1,10,2) + 4×Z14(0,12,2) + 5×Z14(2,8,4)` | 13.6667 | `5.31762` | `0.01434` | **`5.3033423281`** | **`5.3032764 ± 5e-7`** (stored P) | `\|∇S\| = 9.6e-3`; verified 5D Newton gain `-2.66e-5` → `≈ 5.303250` `[E]` | Stable (`+3.7e-3` above 3 translations), 0 self-intersections |
| **`s6_P42a_curvedopt`** *(reconstruction consistent with all published invariants of Gabbrielli 2009 `P42a`)* | 14 | $C2/c$ (#15, orbits `[2,4,4,4]`, Wyckoff `2×4e + 12×8f`) | `4×Z13(1,10,2) + 4×Z14(1,10,3) + 4×Z14(2,8,4) + 2×Z14(0,12,2)` (ZERO `Z12`) | 13.7143 | `5.31613` | `0.01276` | **`5.3034410329`** | **`5.3033682 ± 5e-7`** | Stress-free (5D Newton gain `-7.4e-7`) | Stable (`+4.20e-3` above 3 translations; `"Not a saddle point"`), 0/224,895 self-intersections |

- **Robustness of Ranking (`V3`):**
  - `N12_f13_0 < P42a` by **`-9.19×10⁻⁵`** at stored lattices (and **`≈ -1.18×10⁻⁴`** when both lattices are relaxed), i.e., ~100–200× the combined numerical uncertainty.
  - Moreover, `N12_f13_0`'s rigorous `r3` piecewise-linear upper bound (`5.3033423`) is strictly below `P42a`'s continuum (`5.3033682`).
  - Both foams lie ~`+0.0149` above Weaire–Phelan (`5.288339`) and above numerous TCP structures (`5.294–5.302`).

---

## 3. Raw Experimental Outcomes from Cycle 2 (`S5`, `S6`, `S7`) & Opus `V3` Audit Findings

### 3.1 Spec `S5` — `Z13(1,10,2)` Enumeration, Dimer Closure, and `Z16`-Split / `T1-B` Surgery
1. **`G5.0` — `Z13(f4=1, f5=10, f6=2)` Census `[V PASS]`:**
   - Exhaustive planar triangulation enumeration (independently verified by Opus via `plantri 5.5` across all 525 min-degree-4 13-vertex planar triangulations): there exists **exactly 1** non-isomorphic simple 3-connected planar tridecahedron with face vector `(f4=1, f5=10, f6=2)`, denoted **`Z13_iso_0`**.
   - Properties of `Z13_iso_0`: achiral, $|\operatorname{Aut}| = 4$, single quadrilateral surrounded cyclically by `[5, 6, 5, 6]`, the two hexagons are opposite at dual distance 2 (never adjacent).
   - Every `Z13(1,10,2)` cell observed in `N12_f13_0` (2 cells), `N12_f13_1` (2 cells), and `s6_P42a_curvedopt` (4 cells) is isomorphic to `Z13_iso_0`.
2. **`G5.1` — Combinatorial Closure Around a Quad-Sharing `Z13_iso_0 === Z13_iso_0` Dimer `[V/C CONDITIONAL]`:**
   - Cell alphabet: `{Z12(0,12,0), Z13_iso_0, Z14(0,12,2)}` (no cells with `f4 >= 2`, no `Z15+`, no adjacent `(6,6)` contacts).
   - Exact 1-shell around the dimer (`A` and `B` sharing their unique quad):
     - **`0°` aligned** (hexagons aligned across quad): **0 solutions** (forces `(6,6)` adjacent hexagons).
     - **`90°` twisted** (hexagons orthogonal across quad): **0 `Z12` cells** can sit in the 4-cell ring around the quad; there is a **unique strict 1-shell** consisting of `4 × Z14(0,12,2)` (each meeting the dimer across two pentagons, so the 4 equatorial faces of the ring are `[5,5,5,5]`), plus `34` extended patterns if `Z13_iso_0` cells are allowed in the ring (creating open quads pointing outward).
   - Shell-2 AC-3 constraint propagation was solved ONLY across one cap (`A5..A12`, where an all-`Z12` witness exists), and **NOT** jointly across `A-cap + B-cap + X-cells`.
   - Status: **Obstruction theorem NOT established**; no local obstruction was detected through 1 shell (exact) or 2 shells (partially joint on A's cap), and no periodic realization of a pure `{Z12, Z13_iso_0, Z14(0,12,2)}` foam has been found either.
3. **`G5.2` — `Z16`-Split Networks & `T1-B` / Compound Surgeries `[V KILL]`:**
   - **Track 5A (13 diamond `I4_1/amd`, `C14`, `C15` `Z16`-splitting / bridged networks, 27 states):** **0** pure `{Z12, Z13, Z14}` foams produced; minimum flat Laguerre area `S_Lag = 5.36897`.
   - **Track 5B (`T1-B` `4-4` and compound `2-3`+`3-2` surgeries on `N12_f13_0`, `N12_f13_1`, `A15 2×1×1`, `C14`; 89 attempted states):**
     - `N12_f13_1` and `N12_f13_0` are separated by one exact `4-4` flip.
     - Best fixed-topology `A15`-defect foam (`5B_comp_A15_2x1x1_N16_f17_a22`, fixed-topology `5.300854`) is an **unstable degenerate saddle**: a triple edge collapses to `6.76×10⁻¹¹` already at `r0` (`4.5×10⁻¹⁴` after `1800 g`), `r3` `saddle` has lowest eigenvalue `-0.936`, and `t; o;` topological unzipping drops area to `<= 5.29808` heading back toward `A15`.
   - **Methodological Observation (`V3 §5.3`):** On Laguerre-derived `M 1` meshes, Surface Evolver `ritz(-0.01, 8)` at `r2` produces spurious negative eigenvalues around `-0.01` (factorization breakdown; `saddle` changes area by only `~10⁻¹¹`), which disappear cleanly at `r3`. True topological instability is instead reliably diagnosed by collapsing edge lengths (`<= 10⁻⁵`), `r3` `saddle`, and `t; o;` unzipping.

### 3.2 Spec `S6` — Zero-Parameter Curved Surrogate & $N=12\dots 16$ Laguerre Search
1. **`G6.0` — Zero-Free-Parameter `r0.5` Triangulated KKT Surrogate `[V PASS with caveats]`:**
   - Exact analytical area gradient + 9×9 Hessian ($H_1 + H_2$) + exact divergence-theorem volume Jacobian on the `r0.5` mesh (3D vertices, 2D transverse edge midpoints, 1D normal face centroids).
   - Calibration (14 structures): `Spearman(delta_relax) = 0.9286` (LOO min `0.909`), `Spearman(S_SE) = 0.9725`, `MAE = 1.44×10⁻³`, max calibration error `3.84×10⁻³` (`BCC`), `C15` error `0.00306`, correctly ranks `N12_f13_0 < BCC` (`-0.00522`).
   - Out-of-calibration failure observed on `s6_P21c_4x4e_N16_b01`: error `0.0256` due to indefinite exact Hessian (surrogate predicted `5.2971`, true SE `5.3226`).
2. **`G6.2` — $N=12\dots 16$ Multi-Start `L-BFGS-B + Basin-Hopping` Laguerre Campaign `[C CONDITIONAL KILL]`:**
   - 936 starts across triclinic and crystallographic subgroups (`Tri`, `P-1`, `P2_1/c`, `C2/c`, `C2/m`, `P2_12_12_1`), `2,256` local minima harvested, `830` triangle-free below `5.335`, `165` distinct triangle-free topologies scored; top 15 surrogate-ranked relaxed in SE.
   - *(Provenance caveat `V3 R7`: raw basin JSON was overwritten after a post-SE crash before saving; the 15-row SE table comes from the live execution log, hence CONDITIONAL.)*
   - Zero non-FK basins below `5.3000` in the relaxed top-15 set; the only non-FK Kelvin-beaters found were `N12_f13_0` (rediscovered) and `P42a` (rediscovered from random `Tri_N14`). A pure FK `N=14` basin (`6×Z12 + 6×Z14 + 2×Z16`) also emerged.
   - Computational observation: derivative-free `Powell` stalls in 40–50D Laguerre space, whereas analytical/FD `L-BFGS-B + basin-hopping` reaches deep basins (`5.315` in 44D `Tri_N14`) in ~12 seconds per hop.

### 3.3 Spec `S7` — Periodic Aurenhammer Lifting LP Gate
1. **`G7.0` / `G7.1` `[V/C SCOPING]`:**
   - Periodic affine-lifting LP (`b_0 = 0` gauge, `a_0` free; exact equality on face vertices and strict $\varepsilon$-separation on non-face vertices) verified algebraically correct by Opus `V3`.
   - 15/15 audited foams — including `N12_f13_0` (`ε = 0.3995`) and zero-stress `s6_P42a_curvedopt` (`ε = 0.1256`) — are feasible on their flat polygonal exports, and Opus independently verified full cell-type and face-inventory preservation from flat Laguerre export to `r3` curved Plateau equilibrium for both `N12_f13_0` and `P42a`.
   - **Critical Limitation (`V3 R10`):** Every candidate tested by `S7` was generated by our Laguerre pipeline, so LP feasibility on its flat export is **tautological by construction**. Furthermore, our negative control only perturbed vertex positions (breaking coplanarity, not testing combinatorially non-Laguerre convex tilings). Consequently, our current computational evidence tells us **nothing** about whether competitive periodic foams exist whose topology is NOT Laguerre-realizable (or only realizable after large curved deformation / T1 cascades).

---

## 4. Open Question for Stage 1 (Unanchored Abduction)

Given **ONLY** the raw verified Cycle 1 + Cycle 2 facts above (and without assuming any particular next step):
1. What competing **explanatory hypotheses** (structural/geometric, physical/energetic, topological/combinatorial, analytical, methodological/bias, and skeptical/null hypotheses) best account for the full set of observations from Cycles 1 and 2 — in particular:
   - why Weaire–Phelan (`5.288339`) remains unbeaten across all TCP catalogues (`5.294–5.302`) and `s^k t` sequences (`+0.0537` slope),
   - why the non-TCP floor currently sits at `5.30325–5.30337` (`N12_f13_0`, `P42a`), roughly `0.015` above Weaire–Phelan and `0.003` below Kelvin, despite `N12_f13_0` and `P42a` having huge curved relaxations (`0.013–0.014`) and sharing the unique `Z13_iso_0` cell,
   - why `Z16`-splitting and `T1-B` `A15` defects collapsed or failed, while `G5.1` found no 1-shell obstruction for `Z13_iso_0` dimers yet no pure `{Z12, Z13_iso_0, Z14(0,12,2)}` periodic foam has appeared,
   - and what blind spots or biases might exist in the experimental and analytical evidence summarized above?
2. From scratch, what **competing research directions** should be weighed for **Cycle 3** (considering both rigorous mathematical progress on the Kelvin problem and computational/geometric discovery)?
3. What **falsifiable predictions, kill gates, or crucial discriminating tests** separate those hypotheses?
