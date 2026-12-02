# Sealed Pre-Registration Specification — S5 (`C2-1`): `{Z12, Z13(1,10,2), Z14(0,12,2)}` Local Dimer Obstruction & Triangle-Free `T1-B` Pachner / Laves `Z16`-Split Surgery

- **Spec ID:** `S5` (Cycle 2, Campaign `C2-1` converged in Debate `D2`)
- **Hypotheses Tested:** **`C2-H1`** (Disclination-rod optimality / combinatorial link-closure obstruction around `Z13(1,10,2)===Z13(1,10,2)` dimers) vs. **`C2-H2`** (Triangle-free compound `T1-B` Pachner & Laves `Z16 -> Z13===Z13` dimer surgery reaching pure `{Z12, Z13(1,10,2), Z14(0,12,2)}` foams at $\langle F \rangle \in [13.25, 13.45]$)
- **Author:** Lead Researcher (Gemini 4 Neon XHigh)
- **Independent Auditor:** Claude Code Opus (`xhigh`, Dispatch `ctx_c61e8bcb247e`, `L3`)
- **Date (UTC):** 2026-12-02

---

## 1. Scientific Questions

1. **Exact Combinatorial Isomer Census of `Z13(f4=1, f5=10, f6=2)` & Local Shell Link-Closure (`C2-H1`):**
   - How many non-isomorphic 3-connected planar cubic polyhedra (simple tridecahedra, $V=22, E=33, F=13$) exist with face vector `(f4=1, f5=10, f6=2)`?
   - Which exact isomer(s) appear in Cycle 1's `s3_uncon_N12_f13_0` (`S_i = 5.2914`), `s3_uncon_N12_f13_1` (`S_i = 5.2887`), and Gabbrielli's `P42a`?
   - **Exact 4-Valent Dimer Link-Closure Test:** When two `Z13(1,10,2)` cells share their unique 4-gon (`A === B`, forming an isolated dimer whose $-1$ disclination bond terminates internally and whose four $+1$ 6-gon bonds radiate outward, matching the 4-valent major-skeleton degree of a Laves `Z16(0,12,4)` node!), can the surrounding 1st shell of cells around the shared 4-gon and its 4 incident vertices be closed using **ONLY** `{Z12(0,12,0), Z13(1,10,2), Z14(0,12,2)}` cells (zero triangles $f_3=0$, zero heptagons $f_{\ge 7}=0$, zero $f_4 \ge 2$ cells such as `Z14(2,8,4)`, zero $Z_{\ge 15}$ cells)?
   - Specifically: every edge of the shared 4-gon `(e_1, e_2, e_3, e_4)` touches one external cell `C_k` (`k=1..4`) in addition to `A` and `B`, and each vertex of the shared 4-gon is shared by `A, B, C_k, C_{k+1}`. Check exact combinatorial face-degree compatibility on `C_1..C_4` (using the exact dual tetrahedral edge-degree / disclination link constraints!) across ALL `(1,10,2)` isomers and relative twist angles (`0°, 90°, 180°, 270°`) between `A` and `B`!
2. **Constructive Laves `Z16 -> Z13===Z13` Node-Splitting & Triangle-Free `T1-B` Surgery (`C2-H2`):**
   - **Laves `Z16`-to-`Z13===Z13` Dimer Split (`C15` & `C14`):** In cubic Laves `C15` ($Fd\bar{3}m$, $N=24$: `8 Z16 + 16 Z12`) and hexagonal Laves `C14` ($P6_3/mmc$, $N=12$: `4 Z16 + 8 Z12`), each `Z16(0,12,4)` sits on a diamond/lonsdaleite tetrahedral site with 4 hexagonal bonds and natural Voronoi volume `1.16` (causing the huge equal-volume penalty `5.3242`). Replacing each `Z16` seed by a **split dumbbell pair** along one of the $C_2$ or $C_3$ axes (turning `C14` $N=12 \to N=16$ with `8 Z12 + 8 Z13`, and `C15` $N=24 \to N=32$ with `16 Z12 + 16 Z13` — **$\langle F \rangle = 12.50$**, or splitting half the `Z16`s, OR inserting `Z14` spacer layers between split `Z16` nodes to reach $\langle F \rangle \in [13.25, 13.45]$!) directly tests whether splitting a 4-valent `Z16` into a `Z13===Z13` shared-square dimer creates a low-area, triangle-free equal-volume foam!
   - **Triangle-Free Compound `T1-B` (`4-4` Octahedral / `2-3`+`3-2` Chord-Split) Dual Surgery:** Seeded from `N12_f13_0` (targeting the 3-cycle and 4-cell chain of `Z14(2,8,4)` cells to split $f_4=2$ into $f_4=1$ or $f_4=0$!), `A15` ($N=16, 24$), and split-`C14`/`C15`, execute exact combinatorial **4-4 flips** (switching the diagonal of a 4-tetrahedron octahedron in the periodic dual triangulation — which is **exact triangle-free 3D `4-gon <-> 4-gon` surgery!**) and paired `2-3`+`3-2` flips, rejecting any intermediate or final state with $f_3 \ge 1$ pre-SE, and relaxing every surviving triangle-free topology in Surface Evolver (`M 1` + high-order Lagrange with quadrature check `q` vs `q+6`, and `g 2` BEFORE `SE_M1` print so printed and dumped PL UBs are identical!).

---

## 2. Exact Algorithms & Numerical Standards

1. **Exact Isomer Enumeration & Local Shell Obstruction Prover (`experiments/scripts/s5_z13_dimer_obstruction.py`):**
   - Exhaustively enumerate all non-isomorphic simple 3-regular planar graphs on $F=13$ faces with `(f4=1, f5=10, f6=2)` via exact graph generation (or dual triangulation on 13 vertices with degree sequence `(4^1, 5^{10}, 6^2)`), certifying canonical isomorphism classes and classifying exact `6-gon` adjacency / distance from the `4-gon` for every isomer.
   - Compute the **exact dual-triangulation edge-degree ring** around the shared 4-gon edge $e_{AB}$ (degree 4 in the dual triangulation, surrounded by 4 external dual vertices $C_1, C_2, C_3, C_4$ forming a 4-cycle!) for EVERY isomer pair `(iso_A, iso_B)` and every rotational alignment $\phi \in \{0, 1, 2, 3\}$:
     - Determine the exact forced `(f4, f5, f6)` constraints on $C_1..C_4$ and their 2nd-shell neighbors when no $f_3$, $f_{\ge 7}$, $f_4 \ge 2$, or $Z_{\ge 15}$ cells are allowed.
     - If an exact local obstruction holds (every alignment forces a forbidden face or defect cell), emit a machine-checkable proof certificate (JSON + verifiable finite-case check script). If feasible local closures exist, list every exact feasible `(iso_A, iso_B, phi)` signature!
2. **Constructive Laves `Z16 -> Z13===Z13` Split & Triangle-Free `T1-B` Dual-Triangulation Surgery (`experiments/scripts/run_s5_dimer_and_t1b.py`):**
   - **Track 5A (Laves `Z16` Dimer Splitting in `C14` $N=16$, `C15` $N=32$, and `A15`-bridged `Z13` cells):** Split each `Z16` site $\mathbf{x} \mapsto \mathbf{x} \pm \delta \mathbf{d}$ along symmetry axes $\mathbf{d}$ (testing cubic/tetragonal/hexagonal/orthorhombic alignments and all $SL_3(\mathbb{R})$ lattice relaxations + `fast_laguerre.c` equal-volume optimization), inspecting exact `(Z, f3, f4, f5, f6, f7)` cell types and relaxing all triangle-free low-area states in Surface Evolver (`M 1 r2` + `Lagrange p=3/4`, plus `r3` + Ritz stability for any candidate $< 5.3033$).
   - **Track 5B (Exact Dual-Triangulation `T1-B` `4-4` & `2-3`+`3-2` Surgery):** Extract the exact periodic dual tetrahedral complex of `N12_f13_0` ($N=12$), `A15` ($N=16$ $2\times 1\times 1$), and `C14`/`C15`; execute all symmetry-distinct triangle-free `4-4` octahedral switches and paired `2-3`+`3-2` moves; filter strictly for $f_3 = 0$, lexicographically minimizing $(x_{f_4\ge 2}, x_{Z\ge 15}, S_{\text{Lag}})$; build exact equal-volume meshes and relax in Surface Evolver (`M 1` + `Lagrange p=3/4` with `q` vs `q+6` check, never raw `hessian` in Lagrange mode per Opus V2 `R13`).

---

## 3. Pre-Registered PASS / KILL Gates

| Gate | Criterion | Threshold |
| :--- | :--- | :--- |
| **G5.0 Isomer & Graph Certification** | Complete canonical enumeration of `(f4=1, f5=10, f6=2)` simple polyhedra + exact identification of isomers in `N12_f13_0` and `N12_f13_1` | 100% Euler-verified ($V=22, E=33, F=13$, 3-connected planar), independent Opus L3 check |
| **G5.1 Local Obstruction Theorem (`C2-H1`)** | Exact 1-/2-shell link-closure proof around isolated 4-valent `Z13===Z13` dimers over all `(1,10,2)` isomers and alignments | **Theorem PASS (`C2-H1`)** if exact finite-case proof shows EVERY periodic closure forces forbidden cells (`Z14(2,8,4)`, $Z_{\ge 15}$, $f_3\ge 1$, or $f_{\ge 7}\ge 1$) with defect lower bound $> 5.28834$; otherwise enumerate all surviving feasible closure signatures |
| **G5.2 Constructive Dimer / `T1-B` (`C2-H2`)** | Triangle-free `Z16`-split (`C14`/`C15`) and `T1-B` (`N12`/`A15`) foams relaxed in SE (`M 1` dumped PL UB + high-quad Lagrange) | **Level 3 PASS** if verified embedded equal-volume PL UB `< 5.28833898` AND continuum `< 5.28833899`; **Level 2+ PASS** if novel triangle-free dimer foam beats `N12_f13_0` (`< 5.303276`); **KILL (`C2-H2`)** if all feasible triangle-free `{Z12, Z13, Z14}` foams yield $S_{\text{SE}} > 5.2900$ (or all `T1-B` moves remain $> 5.3033$) |

---

## 4. Exposure & Waivers
- **Declared waivers:** None. All PL upper bounds will be computed strictly from dumped verified meshes (`V2` `R2`); all stability checks will use Ritz + SE `saddle` (`V2` `R9`); Lagrange relaxation will use `hessian_seek` only (`V2` `R13`).
- **Target outputs:** `experiments/scripts/s5_z13_dimer_obstruction.py`, `experiments/scripts/run_s5_dimer_and_t1b.py`, `experiments/results/S5_dimer_obstruction_results.json`, `experiments/results/S5_t1b_surgery_results.json`, verified `.fe`/cell JSONs for any winning foam, and Opus L3 audit `V3`.
