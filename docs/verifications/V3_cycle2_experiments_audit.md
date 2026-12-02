# V3 — Independent Adversarial L3 Audit of Cycle 2 Experiments (Specs S5, S6, S7)

- **Audit ID:** `V3`
- **Branch / sealed specs:** `research/cycle2`, specs sealed at `f6c19d8`. Amendment log: `docs/specs/S5_S6_S7_amendment_log.md`.
- **Auditor:** Claude Code Opus 5.5 (`xhigh`), independent verifier. Orca task `task_caa6b008a1ac`, dispatch `ctx_878fc1194a3c`.
- **Independence:** `L3`.
  - Every number marked *independent* below comes from my own code, my own Surface Evolver protocol, or an external standard tool (plantri, spglib).
  - The Lead's code was executed only to bit-reproduce its outputs, in scratch directories.
  - No Lead script, result JSON, `.fe` file or ledger file was modified. Only this report was written.
- **Date (UTC):** 2026-12-02

---

## 0. Executive Verdicts

| Gate | Pre-registered criterion (abridged) | Independent finding | Verdict |
| :--- | :--- | :--- | :---: |
| **G5.0** Isomer census | Complete canonical enumeration of $(f_4,f_5,f_6)=(1,10,2)$ simple polyhedra, plus identification in Cycle-1 foams | **plantri** (exhaustive generator of 3-connected triangulations, independent of the Lead's disk-peeling code): exactly **1** isomer among all 525 minimum-degree-4 triangulations on 13 vertices. Achiral, $\lvert\mathrm{Aut}\rvert=4$ (2 orientation-preserving), quad ring [5,6,5,6], hex–hex dual distance 2, $V/E/F=22/33/13$. It occurs in N12_f13_0 (2 cells), N12_f13_1 (2) and s6_P42a_curvedopt (4). | **PASS** |
| **G5.1** Local obstruction theorem (C2-H1) | Finite proof that every 1-/2-shell closure of a Z13≡Z13 dimer is forced into forbidden cells | **1-shell (independent link-degree enumeration):** 0° aligned → 0 solutions (forced (6,6)); 90° twisted → exactly 1 strict solution (4×Z14, ring faces [5,5,5,5]) and 34 extended patterns, Z12 never in the ring. All match the Lead. **2-shell:** code-reviewed, not re-derived. The all-Z12 witness is a joint solution only for **A's** cap; B's cap and the X-cells are checked cell-by-cell. | **CONDITIONAL.** The theorem is **not established**, so C2-H1 is unproven. The "no obstruction through shell 2" result is a no-obstruction-found statement, not a constructive closure. |
| **G5.2** Constructive dimer / T1-B (C2-H2) | KILL if all triangle-free {Z12,Z13,Z14} foams > 5.29 or all T1-B > 5.3033 | **Track 5A:** 27 states, min $S_{\text{Lag}}=5.36897$, 0 pure {Z12,Z13,Z14} foams. **Track 5B:** best fixed-topology state `5B_comp_A15_2x1x1_N16_f17_a22` (5.30085) has a **collapsed triple edge from r0 onward** (6.8e-11 at r0; 4.5e-14 after long relaxation), SE `saddle` lowest eigenvalue −0.936 at r3, and **unzips** under T1 pops (5.3011 → ≤ 5.29808 and still falling, toward A15). | **KILL confirmed.** C2-H2 shows no stable foam beating N12, but the Lead's evidence for "unstable" is partly invalid (R6). |
| **G6.0** Surrogate calibration | Spearman($\Delta$) ≥ 0.88; C15 < 0.005; N12 < BCC | Reproduced exactly: Spearman($\Delta$) 0.9286, Spearman($S_{\text{SE}}$) 0.9725, C15 0.00306, N12 − BCC = −0.00522. Leave-one-out minimum 0.909. Mathematics re-derived and correct; no data leakage. | **PASS.** Caveats C-S1–C-S3 (§4). |
| **G6.1** Exact P42a audit | Reconstruct C2/c P42a; ≥ 7-digit continuum resolving the N12 vs P42a ranking | **Inventory** (my parser, 4 meshes): 4×Z13(1,10,2) + 4×Z14(1,10,3) + 4×Z14(2,8,4) + 2×Z14(0,12,2), **0 Z12**; 96 faces = 8×4 + 68×5 + 20×6. **Space group** (spglib): **C2/c (#15)** for symprec 1e-1 … 1e-4, 4 ops per primitive cell, Wyckoff 2×4e + 12×8f, orbits [2,4,4,4]. **Continuum** (independent): **5.3033683037** (p4/r3; q-diff 1.4e-14). Verified r3 PL UB 5.3034410329 (Lead, bit-reproduced) / 5.3034426380 (mine). **Stable:** r3 Ritz gives 3 translations then +0.0042; SE `saddle` says "Not a saddle point". | **PASS.** Ranking **N12 < P42a by 9.2×10⁻⁵ is robust** (§5). Corrections R1–R5. |
| **G6.2** Curved search (C2-H3) | KILL if 0 non-FK basins < 5.3000 in N = 12..16 | Every SE-relaxed entry in the reported 15-row table is ≥ 5.30328 (N12 rediscovered as `s6_Tri_N12_b02`). **However:** (i) campaign counts and table are **hard-coded literals** in `polish_s6_p42a.py` and `finalize_s6_p42a_audit.py`, and the raw search output was overwritten; (ii) the screening surrogate mis-predicted `s6_P21c_4x4e_N16_b01` by **0.0256**, 7× its worst calibration error. | **CONDITIONAL KILL.** The conclusion is plausible but not auditable from artifacts (R7, R8). |
| **G7.0** LP self-certification | FEASIBLE ε > 1e-4 on BCC/A15/σ; INFEASIBLE on non-convex control | LP algebra re-derived and **correct**. Controls are **weak.** The positive controls are flat Laguerre exports, so they are tautologically feasible. The "corrupted" control perturbs vertices off their face planes, so it only tests coplanarity, not convexity or non-Laguerre combinatorics. | **PASS (formal), weak controls** |
| **G7.1** C2-H5 inverse-Laguerre gate | FAST-EXIT KILL if all competitive foams are equal-volume Laguerre-realizable | The LP is solved on the **flat `.fe` exports** (`extract_periodic_cells_from_fe`), never on relaxed foams. Every target was born from a Laguerre diagram, so LP feasibility is guaranteed. Only the topology-preservation check carries information; it compares cell-pair **sets** at r2. My geometry checks independently confirm the full face-inventory preservation for N12 and P42a (flat → r3). | **CONDITIONAL.** 15/15 is correct but **tautological** (selection bias). The FAST-EXIT is a scoping decision; it is not evidence that competitive non-Laguerre foams do not exist (R10). |

**Locked numbers I verified** (all $S_{\text{cell}}$; details in §5 and §8):

| Structure | Verified r3 PL UB (dumped, embedded, equal-volume) | Continuum (Lagrange p = 4, r3) | Lattice-relaxed continuum (Newton strain, [E]) |
| :--- | :--- | :--- | :--- |
| **N12_f13_0** (N = 12, $P\bar1$) | 5.3033423281 | **5.3032764 ± 5×10⁻⁷** | **≈ 5.303250 ± 3×10⁻⁶** (residual-stress gain −2.66×10⁻⁵) |
| **P42a reconstruction** `s6_P42a_curvedopt` (N = 14, C2/c) | 5.3034410329 | **5.3033682 ± 5×10⁻⁷** | ≈ 5.3033675 (gain only −7.4×10⁻⁷; already stress-free) |
| **Gap P42a − N12** | +9.87×10⁻⁵ | **+9.19×10⁻⁵** | **≈ +1.18×10⁻⁴** |

---

## 1. Methods (auditor side)

1. **Combinatorics.**
   - plantri 5.5 (Brinkmann–McKay) was compiled from the official source tarball (SHA-256 `911cdf5b…`) in an isolated directory. I ran `plantri -m4 -a n` for n = 12, 13, 14, plus `-o` for oriented classes, and filtered by degree multiset.
   - Automorphisms were computed with my own rotation-system flag-propagation code.
   - The dimer 1-shell was enumerated with my own link-triangulation code. Each ring cell $C_k$ must contain an edge A–B with endpoint degrees $(a_k,b_k)$, and apex degrees must agree around the ring. Mirror embeddings were allowed, which gives a superset.
2. **Geometry.** I used my V1/V2 torus-dump parser, extended for cell inventories, unique faces, minimum foam-face area, minimum triple-line segment and volume centroids, with periodic self-intersection on all 27 images.
3. **Space groups.** spglib (via `uv`) on relaxed cell volume-centroids labelled by cell type, at symprec 1e-1 … 1e-5.
4. **Surface Evolver.**
   - My protocol: pure `r`, no `u`/`V`. At each level `g 50; hessian_seek×3; g 30; hessian_seek×2`, from r0 to r3.
   - Lagrange p = 3/4 with `hessian_seek` only (`g 10` + 5 seeks); convergence was checked between seek 3 and seek 5, and $q$ against $q+6$.
   - Stability: `eigenprobe` at several shifts, `ritz(-0.01,10)`, `saddle`, and a 4 000-step `g` drift test with topology re-check.
5. **Lattice-stress audit.**
   - Starting meshes: drift-saturated r2 meshes.
   - Strains: exact volume-preserving $F=\exp(\varepsilon E)$ applied to vertices and periods, for the 5 traceless symmetric basis strains (ε = 0.004). That is 10 axial and 10 mixed cases plus a base, each re-relaxed with `g 1500; hessian_seek×3`.
   - Fit: central-difference stress gradient and full 5×5 strain Hessian, then the Newton prediction, which I **verified by actually applying** the Newton strain.
6. **Bit-reproduction of Lead outputs.** I re-ran `finalize_s6_p42a_audit.py`'s exact SE command streams (Run 1 and Run 2).

---

## 2. Spec S5 Part 1 — Z13(1,10,2) census and dimer link closure

### 2.1 Isomer census (G5.0) — PASS

| Face vector | Vertices of dual triangulation | All 3-connected triangulations with min degree ≥ 4 (plantri) | Matching degree multiset | Oriented classes |
| :--- | ---: | ---: | ---: | ---: |
| Z12 $(0,12,0)$ | 12 | 130 | **1** | — |
| **Z13 $(1,10,2)$** | 13 | 525 | **1** | **1** (achiral) |
| Z14 $(0,12,2)$ | 14 | 2 472 | **1** | — |

- **Z13_iso_0 invariants** (independent): quad-adjacent face degrees in cyclic order [6,5,6,5] ≅ [5,6,5,6], so both hexagons touch the 4-gon on opposite edges. Hexagons are not adjacent (dual distance 2). $\lvert\mathrm{Aut}\rvert = 4$, of which 2 are orientation-preserving ($C_{2v}$-type, achiral).
- **Adjacent hexagons:** none of Z12, Z13_iso_0 or Z14(0,12,2) has a pair of adjacent hexagons. This is the basis of the 0° obstruction below.
- **Identification in foams.** Because the isomer is unique, every (1,10,2) cell is Z13_iso_0. My parser finds exactly 2 such cells in N12_f13_0, 2 in N12_f13_1 and 4 in s6_P42a_curvedopt, which confirms the Lead's identification.

### 2.2 Dimer 1-shell (G5.1, independent)

The shared quad of A≡B has its four edges each in a third cell $C_k$, with $(a_k,b_k)$ = (face A∩C_k, face B∩C_k).

| Alignment | $(a_k,b_k)$ pairs | Strict ring {Z12, Z14} | Extended ring {Z12, Z13, Z14} | Lead |
| :--- | :--- | :---: | :---: | :---: |
| 0° (aligned) | (5,5),(6,6),(5,5),(6,6) | **0** (forced (6,6)) | **0** | 0 / 0 ✓ |
| 90° (twisted) | (5,6),(6,5),(5,6),(6,5) | **1**: 4×Z14, ring faces [5,5,5,5] | **34** (16 with faces [5,5,5,5], 16 with a single 4, 2 with two 4s); **no Z12** in any | 1 / 34 ✓ |

### 2.3 2-shell closure — code-reviewed, not re-derived

`check_dimer_2shell_strict_and_extended`:
- checks **each** of the 32 shell-2 cells individually against the allowed library;
- solves **jointly** (pairwise-compatible backtracking) only for A's 8 cap cells A5–A12.

The all-Z12 witness is therefore a joint assignment for A's cap alone. B5–B12 and the X-cells are only individually feasible, and A-cap/B-cap/X consistency is not jointly enforced. The 322 glued 1-shell complexes and the "10/34 extended patterns surviving cap closure" were **not** independently reproduced.

**Verdict:**
- The obstruction theorem required by G5.1 is **not established**, which is the correct scientific outcome; C2-H1 is unproven.
- Calling C2-H1 "falsified through Shell 2" overstates the evidence. Say "no local obstruction detected through 1 shell (exact) and 2 shells (partially joint)".

---

## 3. Spec S5 Part 2 — Track 5A/5B (G5.2)

- **Track 5A** (`track_5a_summary`, 27 states):
  - Min $S_{\text{Lag}}$ = 5.3689723 (`5A_c15_prim_split_N8_111_opt`).
  - **0** states composed solely of {Z12, Z13(1,10,2), Z14(0,12,2)}; every split introduces Z15–Z26, Z10/Z11, or other 13/14-hedra.
  - The KILL is therefore **vacuous** for 5A: no candidate of the target class was ever produced.
- **Track 5B, f17 independent test** (my protocol, from `structures/candidates/5B_comp_A15_2x1x1_N16_f17_a22.fe`):
  - Minimum triple-edge length is **6.76e-11 at r0**, 4.17e-10 at r1, 3.04e-7 at r2, and **4.5e-14** after 1 800 more `g` steps, where SE stalls with step scale 0.
  - At r2, my parser gives minimum triple segment 3.4e-5 and minimum foam face 1.6e-3.
  - The fixed-topology optimum is a **degenerate partition** with two tetrahedral junctions merged. It is not a Plateau equilibrium of the stated topology.
  - At r3: Ritz values are negative; SE `saddle` gives "Lowest eigenvalue −0.936".
  - Unzip (`t 0.001; o` interleaved with `g 200`): $S$ goes 5.30112 → 5.30092 → 5.29845 → **5.29808** after 1 600 steps and is still decreasing, heading into the A15 basin (A15 at r2 ≈ 5.2885).
  - **Conclusion:** the KILL of C2-H2 (no stable foam beating N12) is confirmed.
- **But the Lead's stability classifier is invalid (R6).** `stability_audits_below_5_305` labels **all six** sub-5.305 states `stable_local_min: false`, based on r2 Ritz values ≈ −0.01. That includes three states with **exactly N12_f13_0's inventory** (`5B_44_…f13_1_q1_d13_a16`, `…q2_d13_a16`, `5B_comp_…f13_1_f8_a22`; r2 minimum edge ≈ 0.034).
  - I show in §5.3 that r2 Ritz values near −0.01 are a numerical artifact: SE's `saddle` move along them changes $A$ by about 1e-11, and they vanish at r3.
  - The same criterion would wrongly classify N12 and P42a as unstable.
  - The meaningful discriminant is the **collapsing triple edge**: about 1e-5 or less for f11/f12/f17, against 0.034 for the N12-type states.

---

## 4. Spec S6 Gate G6.0 — Zero-parameter KKT surrogate

**Mathematics (re-derived independently):**
- **Area derivatives.** With $n=(p_1-p_0)\times(p_2-p_0)$, the derivative blocks $D=[\mathrm{skew}(p_2-p_1)\mid \mathrm{skew}(p_0-p_2)\mid \mathrm{skew}(p_1-p_0)]$ are correct, and so is $g=\tfrac12 D^T\hat n$. The Hessian $H = \frac{1}{2L}D^T(I-\hat n\hat n^T)D + H_2$ is correct, where $\tfrac12 dp^T H_2\, dp = \tfrac12\hat n\cdot(de_1\times de_2)$. I checked all six $H_2$ block signs. The Lead's finite-difference self-test errors (1.7e-10 / 1.3e-10) are consistent.
- **Volume Jacobian.** $\partial V/\partial p = \tfrac13 \vec A_{\text{tri}}$ per incident triangle is exact (swept tetrahedron).
- **KKT drop.** $\Delta = -\tfrac12 g^T dx$ is the exact constrained-quadratic decrease, since $J\,dx=0 \Rightarrow dx^T H dx=-g^T dx$.
- **Fitted parameters.** None. The DOF basis (3D vertices, 2D transverse edge midpoints, 1D normal face centroids, one vertex pinned) is a modelling choice. It was adopted after observing that BCC needs edge bowing (amendment §2.1), a disclosed researcher degree of freedom.

**Numbers (recomputed from `S6_surrogate_calibration.json` with my own Spearman):**
- Spearman($\Delta$) **0.9286** and Spearman($S_{\text{SE}}$) **0.9725**.
- Leave-one-out minimum Spearman($\Delta$) 0.909.
- C15 $\hat\Delta$ = 0.00306.
- $\hat S$(N12) − $\hat S$(BCC) = −0.00522.
- **G6.0 PASS.** No leakage: the predictor uses only the flat diagram, and SE values enter only the correlation.

**Caveats:**
- **C-S1 — modest gain.** Flat $S_{\text{Lag}}$ alone already ranks $S_{\text{SE}}$ at Spearman 0.912.
- **C-S2 — error size.** Absolute errors are large relative to the questions of interest: MAE($\hat S$) = 1.44e-3, maximum 3.84e-3 (BCC, $\hat\Delta$ = 0.00463 vs 0.00846). The surrogate cannot rank anything inside ~4e-3, so it must never be used for the N12/P42a-scale comparisons (9e-5).
- **C-S3 — out of calibration.** On `s6_P21c_4x4e_N16_b01` it predicted $\hat S$ = 5.29708 against a true 5.32263, an error of **0.0256**. This is consistent with the exact Hessian becoming indefinite; the `exact_nl` estimator gives −0.033 on N12_f13_1. Using the exact-Hessian quadratic as a screen without a definiteness check is unsafe (R8).

---

## 5. Spec S6 G6.1 — P42a reconstruction and the head-to-head ranking

### 5.1 Identity

| Property | Gabbrielli (2009) P42a (full text via third-party mirror; `[S+]`, see V2) | `s6_P42a_curvedopt` (independent) |
| :--- | :--- | :--- |
| Cells per primitive cell | 14 | 14 ($\lvert\det P\rvert$ = 14.000000000) |
| Inventory | 4×[1-10-2] + 4×[1-10-3] + 4×[2-8-4] + 2×[0-12-2], no [0-12-0] | **identical** (flat, r2, r3 and long-relaxed meshes) |
| Space group | C12/c1 (Table 2) | **C2/c #15** (spglib; holds down to symprec 1e-4, P-1 at 1e-5) |
| ⟨F⟩ | 13.71 | 192/14 = 13.714 |
| Cost | 5.303 (3 decimals) | **5.3033682** |

**Conclusion:** the reconstruction matches **every published invariant** of P42a. Exact topological identity (adjacency graph and coordinates) cannot be certified without Gabbrielli's Table 3 coordinates, which are garbled in the only text available. State it as "consistent with all published invariants" (R2).

### 5.2 Independent numerics

| Estimate | P42a | N12_f13_0 (V2 + this audit) |
| :--- | :--- | :--- |
| Flat $S_{\text{Lag}}$ (at the given lattice) | 5.3161302177 | 5.3176208882 |
| M1 r0 / r1 / r2 / r3 (my protocol) | 5.30769078 / 5.30454098 / 5.30366314 / 5.3034426380 | — / — / 5.30354362 / 5.3033436259 |
| **Verified dumped r3 PL UB** (Lead's Run 2, bit-reproduced, re-parsed) | **5.3034410329** (embedded 0/224 895; $\lvert V_i-1\rvert\le3.3\times10^{-14}$; $\chi$=2) | **5.3033423281** |
| Lagrange p3 / p4 on r2 | 5.3033692388 / 5.3033687751 | 5.3032771393 / 5.3032767694 |
| Lagrange p3 / p4 on r3 ($\lvert q-(q+6)\rvert\le1.4\times10^{-14}$) | 5.3033683570 / **5.3033683037** | 5.3032764160 / **5.3032763733** (Lead mesh: 5.3032763770) |
| Long-relaxed r2 PL (4 000 `g`, topology unchanged, embedded) | 5.3036427171 | 5.3035157266 |
| Residual lattice stress $\lvert\nabla_\varepsilon S\rvert$ (per unit strain) | 1.5×10⁻³ | **9.6×10⁻³** |
| Strain-Hessian eigenvalues | 1.31, 1.61, 1.73, 1.75, 1.87 (positive definite) | 1.54, 1.58, 1.72, 1.78, 1.79 (positive definite) |
| Newton lattice gain, predicted / **realized** | −7.2×10⁻⁷ / **−7.4×10⁻⁷** | −2.66×10⁻⁵ / **−2.66×10⁻⁵** |

### 5.3 Stability (resolves the Lead's open question)

- **P42a r3 (my mesh):** converged Ritz (eigenvalue changes 6.7e-9) gives 1.40e-5, 1.68e-5, 2.33e-5 (translations), then **+4.20e-3**. SE `saddle`: "Lowest eigenvalue 1.633e-05. **Not a saddle point.**"
- **P42a r2** (my mesh, and the Lead's mesh bit-reproduced): Ritz lists 6–8 values near −0.01. These are **artifacts**, for three reasons:
  1. `eigenprobe` returns impossible negative inertia counts (−1, −3), which means the factorization broke down.
  2. Ritz did not converge (1.1e-6 change after 1 000 iterations).
  3. SE `saddle` along the reported "lowest eigenvalue −0.0100" changes the area by only **−5.9×10⁻¹²** (Lead's mesh: −2.1×10⁻¹¹). A true negative mode would produce real descent.
  The same artifact appears in N12-topology r2 meshes (§3). The Lead's `se_not_a_saddle: false` and `ritz_eigs_r2` reflect this artifact, not an instability.
- **Long drift.** 4 000 `g` steps from P42a r2 saturate at $\Delta A_{\text{int}}=-1.430\times10^{-4}$, the same scale as N12's $-1.42\times10^{-4}$. A single mesh sliver triangle degenerates (minimum mesh edge 1e-9), but the foam is unchanged: same inventory, minimum foam face 0.079, minimum triple segment 0.238, 0 self-intersections.
- **Verdict:** both N12 and P42a are stable Plateau equilibria (normal Hessian positive definite modulo 3 translations at r3).

### 5.4 Adversarial ranking challenge — result

| Attack | Outcome |
| :--- | :--- |
| Deeper SE relaxation | Both drop by the same ~1.4e-4 (r2 PL); gap preserved (1.27e-4 at long-relaxed r2) |
| Higher-order Lagrange / finer mesh | P42a p3→p4 at r3: −5.3e-8; r2→r3 at p4: −4.7e-7. The continuum moves by at most ~5e-7, about 0.5 % of the gap. |
| Lattice optimization (full 5D, verified) | P42a: −7.4e-7 (already stress-free). **N12: −2.66e-5** (residual stress), which **widens** the gap to ≈ 1.18e-4. |
| Symmetrization / alternative conformer | P42a is C2/c to ~1e-5 and inversion-symmetric to < 1e-5. A symmetric-constrained optimum cannot lie below the unconstrained relaxed state of the same lattice and topology by more than discretization noise (~1e-6). No second conformer was found; the pre-lattice-opt state `s6_P42a_b00` (5.30403) is the same topology at a non-optimal lattice. |
| Instability of P42a (descent along a negative mode) | None at r3; the r2 "negative modes" are numerical (§5.3) |

**Conclusion:** N12_f13_0 < P42a by **9.2×10⁻⁵** (continuum, as given) or **≈ 1.2×10⁻⁴** (both lattice-relaxed). That is ~100–200× the combined numerical uncertainty. **The ranking is robust.**

### 5.5 Problems found in the Lead's P42a pipeline

- **(a) Unconverged "p4 on r2".** The reported "p4 on r2" value (5.3033692388) is an **unconverged** p = 4 state. In the bit-reproduced Run 1, `g 15` lowers the area, and the four `hessian_seek` calls then stall at step scale 1e-8 to 1e-11. The value coincides with the converged **p = 3** value (mine 5.3033692388, difference 3e-11). The converged p = 4 on r2 is 5.3033687751. The amendment log's "three estimators agree < 1e-6" is therefore partly an artifact (R3).
- **(b) `saddle` before Lagrange.** Run 1 executes `ritz; saddle;` before `lagrange 4`. SE `saddle` modifies the surface. Here the move was ~2e-11, so this was harmless, but the order must be fixed (R4).
- **(c) Dumps not preserved.** The P42a r2/r3 dumps were written to a temporary directory and are not in the repo. I regenerated the r3 dump bit-exactly; it should be saved (R5).

---

## 6. Spec S6 G6.2 — Curved-aware search (C2-H3)

- **Consistency of the reported table:** in the 15-row SE table (`s6_15_se_relaxed_table`), every non-FK state is ≥ 5.3032800 (`s6_Tri_N12_b02` = N12 rediscovered, p3 5.30327997). The P42a precursor `b00` is at 5.30403. No entry is below 5.3000, so the KILL claim is **consistent with the table**.
- **Provenance failure (R7).**
  - `campaign_summary` (936 starts, 2 256 minima, 830, 165 topologies, 1 P42a match) and all 15 table rows are **literal constants** in `polish_s6_p42a.py` (lines 280–303) and `finalize_s6_p42a_audit.py` (≈ line 249).
  - `run_s6_p42a_and_curved_search.py` wrote its results to the same JSON path, and that file was later **overwritten**.
  - No raw basin list exists in `experiments/results/`, so the 936/2 256/165 figures and the "zero non-FK basins below 5.3000" statement cannot be audited.
- **Screening risk (R8).** The handoff relied on surrogate ranking, and the surrogate's out-of-calibration error on b01 (0.0256) shows it can be badly wrong. A basin with true $S<5.300$ could be missed if the surrogate erred in the opposite direction.
- **Verdict: CONDITIONAL KILL.**

---

## 7. Spec S7 — LP inverse-Laguerre gate

- **LP algebra (verified).** For sites $x_i$ and weights $w_i$, the affine lift $h_i(y)=2x_i\cdot y-\lvert x_i\rvert^2+w_i$ and its periodic image give $h_{j,s}(y)=a_j\cdot(y-sP)+b_j+2(sP)\cdot y-\lVert sP\rVert^2$ with $a=2x$ and $b=w-\lvert x\rvert^2$. This matches the code. Fixing only $b_0=0$ is the correct gauge (amendment §3.1 is right). Equalities on face vertices and strict $\varepsilon$-separation on non-face vertices of each cell are the correct conditions.
- **What it is applied to (R10).**
  - `extract_periodic_cells_from_fe()` reads the **flat polygonal `.fe` export** of each target. Every target was generated as a Laguerre power diagram, so the LP is feasible **by construction**. The relaxed curved foams have non-planar faces, for which exact equality is impossible, and were never fed to the LP.
  - The negative control randomly perturbs vertices, which breaks face planarity. It tests coplanarity detection only, not non-Laguerre combinatorics.
  - The only informative component is `check_seed_vs_se_topology`, which compares the **set** of contacting body pairs before and after r2 relaxation.
  - My independent parser confirms the full cell-type and face inventories are preserved from flat to r3 for N12 and P42a (stronger than the pair-set check).
- **Verdict.** G7.1's "15/15 realizable" is true but tautological, because all candidates are Laguerre-born. The FAST-EXIT KILL of C2-H5 is legitimate as a pre-registered scoping rule. However, it provides **no evidence** about competitive foams whose topology is **not** Laguerre-realizable, since the pipeline cannot generate such foams.

---

## 8. Literature / Claim-Language Check

**Searches** (2026-12-02; standard + extended web search, plus the sources already in V2):
- No non-FK (non-TCP) periodic equal-volume foam below 5.3032764 was found.
- The only published non-TCP Kelvin-beaters remain Gabbrielli's (2009) 15 partitions from P42. Their costs are 5.303–5.306, and P42a is the lowest; our reconstruction gives 5.3033682.
- Many **TCP/FK** structures lie below N12:
  - Weaire–Phelan;
  - our $s^kt$;
  - from the unrefereed TCP catalogue (Kim, Nov 2026, `[S]`): N56 5.294032, σ 5.2942, K 5.2952, H 5.2955, F 5.2958, E11 5.2982, J 5.2990, ν 5.3014, N53 5.3015, N54 5.3018.

**Airtight claim language** (recommended for `CLAIM_LEDGER.md`):

> `s3_uncon_N12_f13_0_curvedopt` (N = 12, $P\bar1$, 1×Z12 + 2×Z13(1,10,2) + 4×Z14(0,12,2) + 5×Z14(2,8,4)) is, **to our knowledge (literature searched to 2026-12-02)**, the **lowest-area known periodic equal-volume foam that is not a Frank–Kasper/TCP (dual of a tetrahedrally close-packed) structure** and that is a verified stable Plateau equilibrium.
> - Verified r3 PL upper bound: 5.3033423281.
> - Continuum: 5.3032764 ± 5×10⁻⁷ at the stored lattice; ≈ 5.303250 after removing residual lattice stress [E].
> - It lies below our C2/c reconstruction of Gabbrielli's (2009) P42a, which matches all published invariants (continuum 5.3033682 ± 5×10⁻⁷), by 9.2×10⁻⁵.
> - It does **not** beat Weaire–Phelan or numerous TCP structures.

Do **not** write "first", "best non-FK" without "to our knowledge", or "beats Gabbrielli's P42a" without "our reconstruction of".

---

## 9. Amendment-Log Audit

The log is honest about what it lists: the r0.5 scheme, the optimizer switch, the key typo, the timeout workaround, and the LP gauge fix. It **omits**:
1. **Hard-coded campaign numbers** and the overwritten raw S6 output (§6).
2. **The unconverged P42a "p4 on r2"** presented as an independent estimator (§5.5a).
3. **`saddle` before Lagrange** in Run 1, and `se_not_a_saddle: false` left unexplained (§5.5b).
4. **The r2-Ritz stability classifier** marking N12-topology states as unstable (§3).
5. **The S7 tautology**: LP on flat exports, a coplanarity-only negative control, and pair-set topology checks (§7).
6. **"Zero-stress verified for both"** is false for N12: residual stress 9.6e-3, worth −2.66e-5 (§5.2).
7. **Dumps for the headline P42a values were not preserved** (§5.5c).

---

## 10. Required Corrections (R1 … R12)

- **R1 — Lock the numbers in §0.**
  - P42a continuum **5.3033682 ± 5×10⁻⁷**, from my p4/r3 value 5.3033683037; the Lead's 5.3033683 ± 1e-6 is consistent.
  - N12 continuum **5.3032764 ± 5×10⁻⁷**, at the stored lattice.
  - Gap **+9.2×10⁻⁵**.
  - Report the N12 lattice-relaxed estimate ≈ 5.303250 as `[E]` until re-run at the Newton-optimized lattice with p4/r3.
- **R2 — P42a identity wording.** Use "independent reconstruction consistent with every published invariant of Gabbrielli's P42a (N, inventory, C2/c, ⟨F⟩, 3-decimal cost)". Do not claim exact identity without his coordinates.
- **R3 — Unconverged p4/r2 estimator.**
  - Replace the Lead's "p4 on r2 = 5.30336924" with converged values: p4/r2 = 5.3033687751, and p4/r3 = 5.3033683037.
  - Use `g` + ≥ 5 `hessian_seek`, with a convergence check between seek 3 and seek 5.
  - Remove the "three estimators agree" claim or recompute it.
- **R4 — Never run `saddle` before a measurement.** Run it on a copy, or after the measurement, because it modifies the surface.
- **R5 — Preserve evidence.** Save the P42a r2/r3 dumps (bit-reproducible with the Lead's command streams) and the N12 lattice-relaxed dump in `structures/candidates/dumps/`.
- **R6 — S5 stability audit.** Retract `stable_local_min: false` for the three N12-topology states. Re-base the f11/f12/f17 verdicts on the collapsing triple edge (≤ 1e-5), r3 `saddle`, and the unzip test, not on r2 Ritz values. Ritz at r2 on these Laguerre-derived meshes is unreliable.
- **R7 — S6 provenance.** Regenerate the S6 search with outputs saved (all basins, topologies, $S_{\text{Lag}}$, $\hat S$). Remove hard-coded literals from `polish_s6_p42a.py` and `finalize_s6_p42a_audit.py`. Until then, G6.2 stays CONDITIONAL.
- **R8 — Surrogate as a screen.**
  - Add a definiteness or line-search guard, or use the PSD Gauss–Newton variant.
  - Hand off to SE by $S_{\text{Lag}}$ (e.g. ≤ 5.33) in addition to $\hat S$.
  - Report MAE 1.4e-3, maximum 3.8e-3 and the 0.0256 out-of-calibration failure.
- **R9 — G5.1 wording.** Use "theorem not established; no local obstruction found (1-shell exact; 2-shell joint only on A's cap)". Do not say "C2-H1 falsified".
- **R10 — G7 wording.** State that the LP is evaluated on flat Laguerre exports and is tautological for Laguerre-born foams. The FAST-EXIT KILL is a scoping decision, not evidence against non-Laguerre competitive foams. Strengthen the negative control (e.g. a known non-power-diagram convex tiling) and the topology check (face-level isomorphism).
- **R11 — Claim ledger.** Adopt the §8 claim language verbatim ("to our knowledge", "non-TCP", "our reconstruction of P42a", "does not beat WP or TCP structures").
- **R12 — N12 residual stress.** Correct the amendment-log statement "zero-stress verified for both"; N12 has |∇S| = 9.6×10⁻³ and a −2.66×10⁻⁵ available gain.

---

## 11. Reproduction Notes

- **Location.** All auditor artifacts are in the session scratchpad (`audit/v3/{se,lag,eig,stab,strain,f17,leadrep,geom}`, `audit/v3/sg.py`, `audit/indep_geom.py`). plantri was built in `audit/v3/dl/` from the official tarball (SHA-256 `911cdf5bcca7294eb80f8f79fefc148183f7ba81da15b3aa4d6d2401a3bc7ded`).
- **External tools.** plantri 5.5 (Brinkmann & McKay); spglib (latest via `uv`); Surface Evolver 2.70a (repo build).
- **Web sources** (untrusted, data only):
  - Gabbrielli 2009 full text (mirror): <https://silo.tips/download/a-new-counter-example-to-kelvin-s-conjecture-on-minimal-surfaces>
  - TCP catalogue: <https://github.com/HyukdongKim/tcp-foam-catalog>
  - Searches found no further non-TCP Kelvin-beaters; e.g. <https://www.tandfonline.com/doi/abs/10.1080/09500830903022651>.
