# Debate D5 — Stage 1: Raw Verified Facts Only (Post-Cycle 3B)

**Protocol Notice (Strict Zero-Anchoring Stage 1):**
This message contains **ONLY** raw verified experimental measurements, exact mathematical/proof outcomes, independently audited verification findings (`V4A` and `V4B`), and exact open/unresolved gates accumulated through Cycle 3A and Cycle 3B. No Lead hypotheses, candidate track menus, or proposed next steps are included.

Please independently analyze these facts from scratch and generate competing explanatory hypotheses (including null, obstruction, artifact, geometric, combinatorial, and analytical hypotheses) and your unanchored assessment of what the deepest open scientific questions and highest-leverage next investigations are.

---

## 1. Locked Benchmarks & Context Through Cycle 2 (Audited `[V]` / `[P]`)

All area figures use normalized unit-cell-volume boundary area $S_{\text{cell}} = 2 A_{\text{interfaces}} / N$ (exact sphere constant $S_{\text{sphere}} = (36\pi)^{1/3} \approx 4.835975862049408$).

1. **Weaire–Phelan (`A15`, $Pm\bar{3}n$, $N=8$, $2\times Z_{12} + 6\times Z_{14}$, $\langle F \rangle = 13.500$):**
   - Continuum estimate `[V]`: $S_{\text{cell}} = 5.28833899 \pm 10^{-8}$.
   - Pure-rational exact unit-volume embedded PL upper bound (`r4`, 70,656 facets) `[P]`: $\le 5.288347313148799$.
   - No rigorous mathematical lower bound exists for the Kelvin problem (`arXiv:2302.07112`, `2407.07534`, `2603.27221`, `2609.00997v2`).
2. **Sadoc–Mosseri Dilute-$Z_{15}$ Intergrowths (`s^k t`, $N = 8k+7$, $x_{15} = 2/(8k+7)$) `[V]`:**
   - `s2t` ($N=23$): $5.2930128 \pm 10^{-6}$ (PL UB $5.2931324$).
   - `s3t` ($N=31$): $5.2918131 \pm 10^{-6}$ (PL UB $5.2919342$).
   - `s4t` ($N=39$): $5.2911035 \pm 10^{-6}$ (PL UB $5.2912261$).
   - Positive defect slope $+0.0537 \to +0.0539\,x_{15}$ as $x_{15}\to 0^+$ (monotone approach to `A15` from above).
3. **Other Verified Frank–Kasper / TCP Foams `[V]`:**
   - `sigma` ($P4_2/mnm$, $N=30$, $10\times Z_{12} + 16\times Z_{14} + 4\times Z_{15}$): metric-unlocked continuum $5.2941954 \pm 10^{-6}$ (dumped `r2` PL $5.2943113$).
   - `H` ($N=30$): metric-unlocked continuum $5.2955041 \pm 10^{-6}$.
4. **Kelvin (`BCC`, $Im\bar{3}m$, $N=2$, $2\times Z_{14}(6,0,8)$, $\langle F \rangle = 14.000$):**
   - Continuum estimate `[V]`: $S_{\text{cell}} = 5.30627602 \pm 10^{-8}$.
   - Pure-rational exact unit-volume embedded PL upper bound (`r5`, 73,728 facets) `[P]`: $\le 5.306285973407985$.
5. **Recent Analytical Result (`C027`, `[V]`):**
   - Hales & Song (Sep 2026, `arXiv:2609.00997v2`) proved K. Bezdek's 2006 Truncated Octahedral Conjecture globally: among all 3D convex translational parallelohedra, the Archimedean truncated octahedron uniquely minimizes isoperimetric area at $3(1+2\sqrt{3})/4^{2/3} \approx 5.3147397$. Scoped strictly to single-cell convex translational parallelohedra.

---

## 2. Cycle 3A Verified Outcomes (Independently Audited in `V4A`)

### 2.1 Stress-Free `N12_f13_0` & Pure-Rational PL Certificates (`Spec S10`, `C028–C029`)
- **Geometry & Equilibrium (`[V]`):** 5D lattice strain optimization of `s3_uncon_N12_f13_0_curvedopt` ($N=12$, $P\bar{1}$, `1×Z12(0,12,0) + 2×Z13_iso_0(1,10,2) + 4×Z14(0,12,2) + 5×Z14(2,8,4)`, $\langle F \rangle = 13.6667$) reaches a strict strain-space local minimum (positive-definite strain Hessian eigenvalues `1.49–1.80`, remaining strain gain `9.0e-9`). Converged Lagrange `p=4` continuum: **`5.3032499 ± 1e-7`** (`-2.65e-5` below Cycle 2 stored lattice). Strictly locally stable at `r3` (Ritz lowest non-translation eigenvalue `+3.724e-3`; SE `"Not a saddle point"`; unchanged topology flat $\to$ `r3` and over 4,000-step drift).
- **Comparison with `C2/c` Reconstruction of Gabbrielli `P42a` (`[V]`):** `s6_P42a_curvedopt` ($N=14$, $C2/c$, `4×Z13_iso_0 + 4×Z14(1,10,3) + 4×Z14(2,8,4) + 2×Z14(0,12,2)`, zero $Z_{12}$) has locked continuum `5.3033682 ± 5e-7`. Stress-free `N12_f13_0` is lower by `-1.183e-4 ± 6e-7` (`~200 sigma`), and `N12_f13_0`'s rational PL upper bound (`5.30331577`) is strictly below `P42a`'s continuum estimate (`5.3033682`).
- **Exact Rational Certificates (`[P]`):** Independently re-verified from scratch in exact $\mathbb{Q}$ arithmetic (`fractions.Fraction`, 0 shared code, 5/5 negative controls rejected): exact unit-volume ($V_i \equiv 1 \in \mathbb{Q}$), covering multiplicity $w(x) \equiv 1$ a.e., zero improper rational intersections across exhaustively certified $\mathbb{Z}^3$ shift boxes, yielding certified PL upper bounds:
  - `WP (r4)` $\le 5.288347313148799$
  - `s10_N12_f13_0_stressfree (r3)` $\le 5.303315769628412$
  - `s6_P42a_curvedopt (r3)` $\le 5.303441032970862$
  - `Kelvin (r5)` $\le 5.306285973407985$

### 2.2 Lean 4 Pure-Alphabet Halo Package & `{Z12, Z14}` Catalog Scan (`Spec S8-A`, `C030–C031`)
- **Lean 4 (`sorry`-free, constructive axioms only, `[P]` / `[V]`):**
  - `Z13Unique.lean`: kernel-checked exhaustive enumeration confirms unique isomorphism class `Z13_iso_0` for `(f4=1, f5=10, f6=2)` (and `0` for `(1,10,1)` and `(1,10,0)`), cross-validated against `plantri 5.5` for `n=11..16`.
  - `Z13Halo.lean`: strictly over the **pure alphabet `{Z12(0,12,0), Z13_iso_0, Z14(0,12,2)}`**, proves forced `90°`-twisted quad-to-quad dimerization, equatorial `Z12` exclusion, derived pentagon halo cap `totalZ13toZ12Pents <= 8 * countZ13`, exact hexagon balance `n14 + e13_13_hex = n13 + e14_14_hex`, strict-ring `n13 <= n14`, and global `Z12` discharging bounds.
- **`{Z12, Z14}` Catalog Scan (`[V]`):** In the 136-entry TCP catalog (incorporating all 84 Dutour Sikirić et al. 2010 space fullerenes with $\le 20$ cells per reduced fundamental domain), `A15` is the unique pure `{Z12, Z14}` topology. Universal arbitrary-$N$ uniqueness remains open `[U]`.

### 2.3 Bit-Reproducible Laguerre Landscape in $N=12..16$ (`Spec S9-A`, `C025`)
- Across 936 `L-BFGS-B + basin-hopping` Laguerre starts in $N=12..16$, `2,281` local minima and `153` deduplicated triangle-free topologies ($\le 5.342$, all coordinates/periods persisted, 3/3 seeds bit-reproduced in `V4A`) were collected; `22` dual-screened basins were SE-relaxed.
- **Result (`[V]`):** **Zero** non-FK basins below `5.3000` (best non-FK remains `N12_f13_0` at `5.30328`; 15 unrelaxed basins in `(5.325, 5.330]` have nullspace-PSD predicted `S_hat >= 5.3150`).

---

## 3. Cycle 3B Verified Outcomes (Independently Audited in `V4B` by Codex `gpt-6.2-sol` `xhigh`)

### 3.1 `Spec S8-B` — Pure Alphabet `{Z12, Z13_iso_0, Z14(0,12,2)}`: Local-Ball SAT & Periodic-Torus Zipper (`C032–C033`)

#### Part 1: Local-Ball 3-Shell SAT in $\mathbb{R}^3$
Around the forced `90°`-twisted 6-cell dimer core (`2×Z13_iso_0 + 4×Z14(0,12,2)`):
- **`1A` Unrestricted `{Z12, Z13_iso_0, Z14}` (`[P/V]`):** **SAT through Shell 3.** Independently verified in `V4B` by rebuilding simplicial incidences and running elementary free-face collapses to a point: the complex is a **genuine compact orientable PL 3-ball** with `94` complete interior cells (`80×Z12 + 2×Z13_iso_0 + 12×Z14`, `634` oriented tetrahedra, `54` boundary vertices forming a single 2-sphere). Notice the overwhelmingly `Z12`-heavy shell (`80/94 = 85.1%` `Z12`, with massive `Z12–Z12` contact proliferation). This **refutes** any purely combinatorial 3-shell local obstruction in the unrestricted alphabet without forbidding `Z12–Z12` contacts or imposing global $\mathbb{T}^3$ flatness.
- **`1B` Strict Belt + `Z12/Z14` Shell-2 Pool + Forbid `Z12–Z12` (`[P]` scoped):** Deposited CNF (`148` vars, `1,138` clauses) independently verified UNSAT via exact zero-RAT RUP replay (`100` adds, `81` dels). The unsat mechanism uses the sound exact-alphabet next-shell filter excluding adjacent `(6,6)` and `(4,4)` dual-triangle pairs.
- **`1C` Strict Belt + All-`Z14` Shell 2 (`[P]` scoped):** Deposited CNF (`120` vars, `656` clauses) independently verified UNSAT via exact zero-RAT RUP replay (`71` adds, `58` dels), even with the next-shell filter disabled.
- **`1D` Full Pool (`Z12/Z13/Z14` in Shell 2) + Forbid `Z12–Z12` & `1E` Pure `{Z12, Z13}` (`n14=0`) (`[V]`):** Projected SAT (`1D` SAT, `1E` `7/119` projected survivors); neither exports a globally glued witness in the runner.
- **Audit Scope Caveat (`V4B` `B1` — `[U]`):** `1B` and `1C` assume all 32 Shell-2 labels are pairwise distinct (`208/496` pairs are forced distinct by a shared core cell; `288/496` pairs lack that single-core witness). `V4B` independently tested all `288` single-pair non-conflicting Shell-2 identifications one at a time (`190` empty + `98` UNSAT in both `1B` and `1C`), but simultaneous multi-mergers and non-fixed 1-shell identifications remain untested, and `1B` excludes `Z13` from Shell 2. Thus unconditional universal cell-simple `G8-B` PASS is **not** claimed.

#### Part 2: Periodic-Torus Exact 3-Cycle Face-Gluing Zipper Search ($N \le 28$)
- **Positive Control `A15 (2, 0, 6)` (`[P/V]`):** Rediscovered in `0.19s` (`4,500` nodes, `no-Z12-Z12`) / `0.60s` (full). `V4B` independently computed the exact integer Smith Normal Form of the 92×47 non-tree edge–face matrix and confirmed torsion-free $H_1 = \mathbb{Z}^3$ (`44` unit invariants + `3` zero columns) with an explicit integral rank-3 cocycle (`d_2^T K = 0` exact).
- **Sweep `2A` Unrestricted (allowing multi-contacts and arbitrary `Z12–Z12` contacts, positive even $n_{13}$):**
  - **$N \in [2, 12]$ (all odd & even $N$): `161/161` uncapped EXHAUSTIVE UNSAT (`FOUND_b3 = 0`) `[V]`.** (`8` tuples independently re-exhausted in `V4B`, including un-pruned traversals.) Zero closed orientable 3-manifold face-gluings with $K_4$ vertex links and $b_1 \ge 3$ exist in `{Z12, Z13_iso_0, Z14(0,12,2)}` with $n_{13} > 0$ for ANY $N \le 12$.
  - **$N \in \{13, 14\}$:** `65/91` exhaustive UNSAT, `26/91` node-capped (`FOUND_b3 = 0`). No unrestricted `2A` run for $N = 15..28$.
- **Sweep `2B` (`n12 = 0`, $N \le 28$):** `39/196` exhaustive, `157/196` capped (`FOUND_b3 = 0`).
- **Sweep `2C` (`no-Z12-Z12`, $N \le 28$):** `162/1,256` exhaustive, `1,094/1,256` capped (`FOUND_b3 = 0`).
- **Audit Scope Caveat (`V4B` `B3–B4` — `[U]`):** Bounded $N \le 28$ No-Go PASS is **not** claimed because of node caps above $N=12$ (`2A`) and across `2B`/`2C`. Note also that $b_1 \ge 3$ / $H_1 = \mathbb{Z}^3$ is a necessary torus guard (not sufficient without $\mathbb{T}^3$ recognition).

### 3.2 `Spec S9-B` Parts 1–2 — Fixed-Coordinate Non-Regular Primal Triangulations & Flip-Annealing (`C034–C035`)
- **Primal 4D Parabolic Lifting LP Calibration (`G9B-0 PASS`, `[P/V]`):**
  - Independently verified in `V4B` with unbounded gauge-free LP and exact rational Farkas certificates over $\mathbb{Q}$:
    - Positive controls strictly regular: `BCC` (`+0.79370`), `A15` (`+0.37500`), `N12_f13_0` (`+0.43457`), `P42a` (`N=14`, `+0.27563`).
    - Negative control (`N=12`, volume-conserving 2–3 flip, `min_det = 0.18416`, `vol_err = 0`): strictly **Tier-1 non-regular** with height margin **`-0.059872987716`** (literal `det M` margin `-0.063832666`), certified in `V4B` by **12 exact positive rational Farkas multipliers** with exact zero weight residual.
  - Breaks the Laguerre-only generation tautology (`V3 R10`) for Tier-1 fixed-coordinate primal triangulations; Tier-2 planar dual non-realizability and Tier-3 global topological non-realizability remain separate.
- **Flip-Annealing Campaign (`[V]` scoped):**
  - Across `96` LP checks (`61` distinct signatures), `52` Farkas-certified Tier-1 non-regular periodic triangulations across $N \in \{8(8), 10(6), 12(12), 13(6), 14(8), 15(6), 16(6)\}$ were converted to exact embedded barycentric duals and relaxed in Surface Evolver with `t 1e-3; o;` topological unzip surgery (`9` signature-passing attempts unevaluated).
  - **`51/52` were flagged unzip/collapse** (`s9b_nr_004` at `5.292186` independently confirmed collapsed in `V4B` with `min_edge = 3.45e-9`, altered body-pair incidences, and improper triangle intersections; `s9b_nr_020` at `5.318714` collapsed with `min_edge = 9.5e-12`).
  - **`1/52` survived embedded (`s9b_nr_014`, $N=12$, height margin `-0.36917`):** independently verified in `V4B` with identical pre/post vertex/edge/facet counts (`292/1,120/840`), identical labeled body-pair multiplicities, `0` improper intersections, `vol_err = 1.91e-14`, `min_edge = 1.39e-3`, at **`S = 5.312525834529`** (`> 5.30325` and `> 5.30628`).
  - **Zero** verified non-regular survivors `< 5.305` (no Tier-3 inverse-Laguerre test triggered). Note per `V4B B6`: executed with determinant-floor + native barycentric resolution + face-size penalty rather than sealed `r0.5` KKT / face-centroid dual.

### 3.3 `Spec S9-B` Part 3 — Independent `N56` Audit & High-Symmetry Wyckoff Sweep ($N=16..64$) (`C036`)
- **Independent Verification of `N56` (`I4_1/amd` #141 origin 2, `38` primitive / `76` conv cells, `12×Z12 + 22×Z14 + 4×Z15`, `228` pent + `28` hex physical interfaces, $\langle F \rangle = 13.4737$, $c/a \approx 9.45$) `[V]`:**
  - `N56.cgd` matches Dutour Sikirić et al. (2010) Zenodo archive byte-for-byte (`SHA-256 9111700b...`).
  - Reconstructed `.fe` matches **all 512 directed periodic contacts with 0 symmetric difference** against the CGD graph.
  - Independent `V4B` SE replays at archived `c/a = 9.45328`:
    - `M1/r2` PL: `5.29411965` (`0/156,540` improper intersections, `vol_err = 2.25e-12`).
    - `M1/r3` PL: **`5.29403453`** (`0/565,860` improper intersections, `vol_err = 9.95e-14`).
    - Higher-order `p4/r1 = 5.2940064723`, **`p4/r2 = 5.2940064677`** (agreeing to `5e-9`; note SE Hessian warnings occurred during higher-order relaxation, so stability is not formally certified).
  - **Residual Tetragonal Stress (`[V/E]`):** Volume-preserving tetragonal strain $h = -0.001$ drops `p4/r1` by `-4.55e-6` to **`5.2940019240`** (quadratic minimum near $h = -0.00222$ at **`≈ 5.29399996 [E]`**, consistent with Kim's separate SE extrapolation `5.294000`).
  - **Confirmed Ordering `[V]`:** `s^2 t (5.2930128) < N56 (5.29400) < sigma (5.294196)`. Note `N56` uses **8 Wyckoff orbits** and extreme anisotropy **$c/a \approx 9.45$**.
- **High-Symmetry Wyckoff Sweep (`N = 16..60`, 16 space groups) `[V]` + `[U]`:**
  - `171` nominal family rows (`2–5` Wyckoff orbits, $c/a \le 4.5$), `152` Laguerre converged, `16` SE-relaxed (`r2`):
    - `sigma` control (`P4_2/mnm 2a+4f+8i+8i+8j`, $N=30$) independently replayed at `M1/r2 = 5.2943053` (`0` intersections).
    - Best non-TCP (`I4_1/amd 16f+16f+16h+4b+8e`, $N=30$, $8\times Z_{12} + 18\times Z_{14} + 4\times Z_{16}$, `22` quads + `8` heptagons) independently replayed at `M1/r2 = 5.3416468` (`0` intersections).
    - `6/16` SE-relaxed families failed `verify_mesh_geometry` checks (`all_ok=False`).
    - Zero non-TCP `< 5.3020` and zero standalone non-`s^k t` TCP `< 5.2935` among the 16 relaxed families.
  - **Audit Findings (`V4B` `B8` — `[V/U]`):**
    - Three crystallographic table errors were detected in the executed sweep (`P6_3/mmc` #194 missing `+c/2` on swap affecting 10 runs; `P4_2/mmc` #131 `4k` at `z=1/4` instead of `1/2` affecting 5 runs; `I4_132` #214 `24g`/`24h` labels swapped) — all three have now been fixed in code, not yet re-run.
    - Of 171 nominal attempts, **only 95** met the `4–12` DOF floor (87 converged; 76 valid usable after dropping buggy `#194`/`#131 4k` rows), below the 120-family threshold; furthermore `136/152` converged Laguerre families were never SE-relaxed and Nelder–Mead used 3 starts / 110 iters. Therefore **the combined `G9-B` KILL is NOT supported**.

---

## 4. Open Questions for Stage 1 Unanchored Abduction

Given ONLY the verified facts and honest unresolved gaps above:
1. What competing hypotheses explain the empirical structure of the Kelvin landscape we have now mapped across (a) pure-alphabet `{Z12, Z13_iso_0, Z14}` local balls vs. $\mathbb{T}^3$ periodicity, (b) Laguerre vs. Tier-1 non-regular flip-annealing, (c) high-symmetry low-DOF Wyckoff spaces vs. 8-orbit anisotropic `N56`, and (d) the persistent `0.28%` gap between the best non-TCP foam (`N12_f13_0`, `5.30325`) and Weaire–Phelan (`5.28834`)?
2. Which apparent dead-ends are genuinely structural vs. potentially methodological artifacts?
3. What distinct, concrete scientific directions (analytical/rigorous, combinatorial/topological, or computational/geometric) emerge from these raw facts — and which hypotheses should be critically tested or killed next?
