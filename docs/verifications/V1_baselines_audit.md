# V1 — Independent Adversarial Audit of Spec S1 (Kelvin & Weaire–Phelan Baseline Reproduction)

- **Audit ID:** `V1`
- **Spec audited:** `docs/specs/S1_baseline_reproduction.spec.md` (sealed at commit `0699b17`)
- **Auditor:** Claude Code Opus 5.5 (`xhigh`), independent verifier (quota fallback), Orca task `task_5ee62e7d76d6` / dispatch `ctx_6f3e054ab1a2`
- **Independence level:** `L3` (different model family from the Lead; the Lead's parser `verify_mesh_geometry.py` was **not** used or imported; it was read only after all independent numbers below had been produced, for comparison)
- **Date (UTC):** 2026-12-02
- **Artifacts audited (working tree, uncommitted at audit time):** `experiments/scripts/reproduce_baselines.py`, `experiments/scripts/build_evolver.sh`, `experiments/results/S1_baselines_results.json`, `experiments/results/logs/S1_{kelvin,weaire_phelan}_M{1,2}.log`, `structures/baselines/dumps/{kelvin,weaire_phelan}_M1_r{2,3}.dmp`, `docs/LITERATURE_REVIEW.md`, `docs/CLAIM_LEDGER.md`, primary sources in `papers_local/`.

---

## 0. Verdict Summary

| Gate | Criterion (Spec S1 §5) | Independent result | Verdict |
| :--- | :--- | :--- | :---: |
| **G1.1** Volume equality | $\max_i \lvert V_i - V_0\rvert / V_0 < 10^{-11}$ on every level | SE-reported max $\le 3.4\times10^{-14}$ (all 20 levels); independently recomputed $\le 1.3\times10^{-15}$ on all 6 audited M1 meshes | **PASS** |
| **G1.2** Monotone convergence & M1/M2 limit agreement | M1 strictly decreasing; $\lvert S_{\infty,M1}-S_{\infty,M2}\rvert < 10^{-6}$ | Strictly decreasing for both. Differences between the limits: $3.4\times10^{-8}$ (Kelvin), $5.8\times10^{-8}$ (WP). Caveats C1–C3 below. | **PASS** (with caveats) |
| **G1.3** Independent geometry check (M1, r=3) | Volume/area parity $<10^{-11}$, 0 open edges, $\chi=2$ per cell, doubling factor 2 | Parity $\le 3.6\times10^{-15}$ (area), $\le 1.1\times10^{-15}$ (volume); 0 open edges; 0 holonomy defects; $\chi=2$ for all 10 cells; doubling factor $2.0$; correct face topology; 0 self-intersections (positive control passed). Also extended to r2, Kelvin r5, WP r4. | **PASS** |
| **G1.4** Literature parity | $\lvert\mathcal{A}_{\text{ours}}-\mathcal{A}_{\text{Reddy}}\rvert < 2\times10^{-5}$ | Kelvin $-6.9\times10^{-7}$, WP $+2.3\times10^{-7}$ (values re-read from primary Figs. 7–8) | **PASS** |
| **G1.5** Independent Opus audit | Explicit verdict logged here | This document | **PASS — conditional** on the documentation corrections R1–R8 (§7). None of them changes a gate outcome or the headline values beyond $\sim 4\times10^{-9}$. |

**Overall Level 1 verdict: PASS.** The pipeline reproduces the Kelvin and Weaire–Phelan baselines to better than $10^{-8}$ in $S_{\text{cell}}$. Bracket semantics must be corrected before the numbers are locked (§6, §7).

---

## 1. Input & Build Integrity (G1.x prerequisite)

| Check | Result |
| :--- | :--- |
| SHA-256 `structures/baselines/twointor.fe` | `47c50c68889eeb344f84a710c1691d7dcfb38e20c3d2f51f06f598293fd518fd` — matches Spec S1 §2, `vendor/fe/twointor.fe`, **and** a fresh extraction of `fe/twointor.fe` from `vendor/evolver-2.70.tar.gz` |
| SHA-256 `structures/baselines/phelanc.fe` | `37ea6f5d180f6597214907530ead65407d1cc691fdb5910dc350f5d5c0b25b0e` — same three-way match |
| Tarball | `evolver-2.70.tar.gz` SHA-256 `be7d60d9eb690f1fb124e2ecc12237a7a35be1935bfa5e92be3fe912207a3b6b` |
| Binary | `vendor/src/evolver` reports "Surface Evolver Version 2.70a, August 27, 2013, 64-bit"; built with `clang -O3`, `-DGENERIC`, headless `nulgraph.o` + 1-line `set_graphics_title` stub (no numerics touched) |
| **Bit-for-bit reproducibility** | I regenerated the Lead's exact SE command streams by importing `build_ladder_commands()` from `reproduce_baselines.py` without running `main()`, then ran them through the same binary in a scratch directory. **All `LEVEL_METRICS` and `BODY_INFO` lines of all four ladders are bit-identical** to the committed logs. |

---

## 2. Independent Geometry Verification (G1.1, G1.3)

### 2.1 Method (written from scratch; no Lead code)

A standalone Python/numpy parser reads Surface Evolver `.dmp` torus dumps: `PERIODS`, vertices, edges with wrap symbols `* + -`, facets as signed edge loops, and bodies as signed facet lists with continuation lines. For each facet it builds the unwrapped vertex chain and checks:

1. Loop closure.
2. That every chained point is a lattice image of its stored vertex.

**Cell assembly.** Each cell is assembled as a closed surface in $\mathbb{R}^3$ by breadth-first search over facet-side occurrences $(f,\pm)$. Adjacency across a mesh edge is decided geometrically: the facets around each edge are sorted by angle about the edge axis, and the two facet sides bounding each angular wedge are paired. Each pairing must name the same body (*wedge–body consistency*), and the relative translation must be a lattice vector. Reaching an already-placed occurrence by a second path must give the same translation (*holonomy check*).

**Per-cell quantities.**
- **Volume:** divergence theorem $\tfrac16\sum (p_0\cdot(p_1\times p_2))$, re-evaluated with a shifted origin to confirm closure-independence.
- **Area.**
- **Closure:** every directed edge is matched by exactly one reversed edge.
- **Euler characteristic** $\chi = V-E+F$.
- **Foam-face decomposition:** connected components across valence-2 edges.
- **Polygon side count** per face: number of tetrahedral corners on its boundary.

**Global quantities.**
- Facet-occurrence accounting.
- Edge valence histogram.
- Plateau $120^\circ$ residual at valence-3 edges.
- Fold detection (minimum normal dot product across interior edges).
- Periodic triangle–triangle self-intersection test: segment-vs-triangle on all candidate pairs within bounding radii over all periodic images; shared-vertex pairs are handled by excluding incident segments.

**Positive control.** The self-intersection test was validated by displacing one face-centre vertex of the Kelvin r3 mesh by $1.0$ along the face normal. This was detected: 12 intersections, a fold (min normal-dot $0.034$), and a volume error. A $0.6$ push, which stays inside the cell, correctly reported 0 intersections.

### 2.2 Results

| Mesh | Facets | $A_{\text{int}}$ (independent) | $\lvert A_{\text{int}}-A_{\text{SE}}\rvert$ | max $\lvert V_i-V_0\rvert/V_0$ | $\sum V_i - V_{\text{torus}}$ | $\chi$ per cell | Faces per cell | Holonomy max | Open edges | Self-int. | Min angle | Max Plateau dev. |
| :--- | ---: | :--- | ---: | ---: | ---: | :---: | :--- | ---: | :---: | :---: | ---: | ---: |
| Kelvin M1 r2 | 1 152 | 3.343139061862181 | 0 | 4.4e-16 | 0 | 2, 2 | 6×4 + 8×6 | 2.4e-16 | 0 | 0 | 41.4° | 4.22° |
| Kelvin M1 r3 | 4 608 | 3.342843736181469 | 0 | 1.1e-16 | 0 | 2, 2 | 6×4 + 8×6 | 2.8e-16 | 0 | 0 | 39.6° | 2.60° |
| Kelvin M1 r5 † | 73 728 | 3.3427506973063084 | 0 | 3.3e-16 | 0 | 2, 2 | 6×4 + 8×6 | 5.6e-16 | 0 | 0 | 39.5° | 1.10° |
| WP M1 r2 | 4 416 | 21.153880084908682 | 3.6e-15 | 2.1e-15 | 1.8e-15 | 2 (×8) | Z12: 12×5; Z14: 12×5 + 2×6 | 1.1e-15 | 0 | 0 | 27.8° | 2.29° |
| WP M1 r3 | 17 664 | 21.153488351977032 | 3.6e-15 | 1.3e-15 | 1.8e-15 | 2 (×8) | Z12: 12×5; Z14: 12×5 + 2×6 | 1.8e-15 | 0 | 0 | 27.8° | 1.43° |
| WP M1 r4 † | 70 656 | 21.153389252559776 | 0 | 1.2e-15 | −1.8e-15 | 2 (×8) | Z12: 12×5; Z14: 12×5 + 2×6 | 2.9e-15 | 0 | 0 | 27.7° | 0.91° |

† The official run did not dump these finest "upper-bound" meshes. I obtained them from the bit-identical re-run (§1) with a `dump` inserted at the same point in the command stream. These are the meshes behind the JSON field `best_linear_upper_bound_S_cell`.

Further observations:
- **Per-cell values vs. SE `BODY_INFO`:** volumes agree to $\le 1.1\times10^{-15}$; per-cell areas to $\le 2.2\times10^{-14}$.
- **Doubling factor:** $\sum_i A_{\text{cell},i} / A_{\text{int}} = 2.000000000000$ for every mesh (WP r4 gives $1.9999999999999996$, last-ulp rounding).
- **Facet accounting:** every facet has exactly two occurrences with opposite orientation, so there are 0 violations. For Kelvin, **all square-face facets have the same body on both sides** (1 536 of 4 608 at r3): a cell is adjacent to its own periodic translate across its 6 squares. "Exactly two bodies" is therefore false as literally stated for Kelvin. The correct invariant is "exactly two opposite-oriented cell occurrences". The Lead's JSON flag `shared_face_exact_2body_opposite_orient: true` should be renamed accordingly (R7).
- **Edge valence:** only 2 and 3 occur, with no valence-$\ge4$ edges. Tetrahedral corners per cell: 24 (Kelvin), 20 (Z12), 24 (Z14). The polyhedral Euler check corners − triple segments + faces equals 2 for all cells.
- **Normalisations recomputed exactly.** Kelvin: $S_{\text{cell}} = 2^{2/3}A_{\text{int}}$. WP: $S_{\text{cell}} = A_{\text{int}}/4$. In both, $S_{\text{int}} = S_{\text{cell}}/2$, $\mathcal{A} = S_{\text{cell}}/(36\pi)^{1/3}$, and $Q = 36\pi/S_{\text{cell}}^3$. The Lead's `compute_metrics()` agrees with these to the last digit. The float64 sphere constant used, `4.835975862049408`, differs from the 40-digit value by $9.2\times10^{-16}$.

### 2.3 Second-order stability (Hessian index)

On the Lead's r3 meshes with `hessian_normal on`, SE `eigenprobe 0` gives the following.

| Mesh | Eigenvalues < 0 | Near-zero modes | Next eigenvalue | Normal Hessian |
| :--- | :---: | :--- | :--- | :--- |
| Kelvin M1 r3 | **0** (count `0 <, 0 ==, 2401 >`) | 3 at $3.94\times10^{-5}$ (translations) | $1.92\times10^{-2}$ | positive definite modulo translations |
| WP M1 r3 | **0** (count `0 <, 0 ==, 9201 >`) | 3 at $7.4\times10^{-6}$ (translations) | $9.14\times10^{-3}$ | positive definite modulo translations |

No `Hessian not positive definite` warning appears in any of the Lead's four logs.

With `hessian_normal off` (tangential vertex motion included), Kelvin r3 has 96 eigenvalues below $-10^{-4}$ and 318 below $-10^{-6}$. The meshes are therefore **not** stationary in the tangential degrees of freedom (§3.1, C1). This does not affect admissibility or upper-bound validity.

---

## 3. Convergence, Precision & Extrapolation Audit (G1.2)

### 3.1 C1 — The "|ΔA| < 1e-13" convergence claim is not what the script measures

- The logged `dA` and JSON `last_dA` equal the change produced by **one final `hessian` step taken with `hessian_normal on`**. That is a Newton step restricted to normal motion. It reaches ~0 by construction once the normal Newton iteration has converged. It says nothing about tangential vertex redistribution, which conjugate-gradient `g` steps continue to exploit.
- **Evidence.** Appending `g 1000` to the Lead's own command stream after the finest level still lowers the area:

| Ladder (finest level) | Lead $S_{\text{cell}}$ | After extra `g 1000` | Change |
| :--- | :--- | :--- | ---: |
| Kelvin M1 r5 | 5.306285973371 | 5.306285678579 | $-2.95\times10^{-7}$ |
| Kelvin M2 r4 | 5.306276028210 | 5.306276020811 | $-7.4\times10^{-9}$ |
| WP M1 r4 | 5.288347313140 | 5.288346967221 | $-3.46\times10^{-7}$ |
| WP M2 r3 | 5.288338998916 | 5.288338994369 | $-4.5\times10^{-9}$ |

  On the dumped Kelvin r3 mesh, `g 2500` lowers $A_{\text{int}}$ by $2.9\times10^{-6}$ ($S_{\text{cell}}$ by $4.6\times10^{-6}$).
- **Iteration cap hit.** The polish loop (`while |ΔA|>1e-13 and iter_k<8`) reached its 8-iteration cap without meeting the criterion at 4 levels: Kelvin M2 r1, WP M1 r0, WP M1 r1, WP M2 r0. The area was still falling at the cap, e.g. Kelvin M2 r1 by ~5e-9 per iteration. None of these levels enters the final Richardson pairs.
- **Full tangential relaxation is not a usable alternative.** I tried long conjugate-gradient relaxation at every level as an independent ladder. In WP M1 the coarse r0 mesh degenerated: the Hessian went indefinite (index up to 138), then `ERROR 3005: Constraint adjustment matrix singular`. A second attempt that skipped long relaxation below r2 diverged numerically at r3 ($A \sim 10^{63}$). In Kelvin M2, long relaxation produced meshes that **exploit the default 12-point quadrature**: Kelvin M2 r1 reports $A_{\text{int}} = 3.34273878$ at the default `integral_order_2d` = 6, while the true area of the same quadratic surface is $3.38647683$ at order 30 (**+1.3 %**). The reported value lies below the continuum minimum.
- **Consequences.**
  1. The Lead's normal-Newton protocol is the numerically safe choice, but it defines a protocol-dependent discretisation family rather than discrete minimisers.
  2. **M2 areas are not bounds of either sign** (quadrature-based and non-conforming to the exact area functional).
  3. The convergence statement in the spec, logs and JSON must be reworded (R1).
- **Lead's M2 meshes are not contaminated by quadrature.** I recomputed every M2 level of a re-run of the Lead's ladder at orders 12 and 30. The quadrature error at the levels used for extrapolation is $\le 1.3\times10^{-13}$ in $A_{\text{int}}$ (Kelvin r3/r4, WP r2/r3). It is $1.2\times10^{-9}$ at Kelvin r1 and up to $3.7\times10^{-7}$ at the r0 levels.

### 3.2 C2 — Observed convergence orders

Ratios of successive level differences, with observed order $p_{\text{obs}} = \log_2$(ratio):

| Ladder | Ratios | $p_{\text{obs}}$ | Richardson (assumed $p$) | 3-level Aitken |
| :--- | :--- | :--- | :--- | :--- |
| Kelvin M1 | 3.262, 3.922, 3.975, 3.965 | 1.71, 1.97, 1.99, 1.99 | 5.306276057951 ($p=2$) | 5.306275940885 |
| Kelvin M2 | 33.05, **2.402**, 12.43 | 5.05, **1.26**, 3.64 | 5.306276023990 ($p=4$) | 5.306276022673 |
| WP M1 | 4.214, 3.991, 3.953 | 2.08, 2.00, 1.98 | 5.288339054855 ($p=2$) | 5.288338923214 |
| WP M2 | 15.24, 15.33 | 3.93, 3.94 | 5.288338996602 ($p=4$) | 5.288338996494 |

Reading of the table:
- **M1 is $O(h^2)$** to within $p_{\text{obs}} \approx 1.98$–$1.99$. The residual drift makes the M1 limit uncertain by about $\pm1.3\times10^{-7}$: Richardson with $p=2$ and the Aitken estimate bracket the high-order values (spread $1.17\times10^{-7}$ for Kelvin, $1.32\times10^{-7}$ for WP).
- **WP M2 is cleanly $O(h^4)$.**
- **Kelvin M2 is not in an asymptotic $O(h^4)$ regime.** The ratio of 2.40 at r1→r2 reproduces exactly on re-run, so it is systematic, not noise. It is most likely a pre-asymptotic effect of the coarse face-centre-fan triangulation combined with the protocol-dependent tangential state (C1). Its Richardson value happens to agree with the high-order results below to $4\times10^{-9}$, but the $O(h^4)$ assumption is not validated for Kelvin.
- **G1.2 outcome:** $\lvert S_{\infty,M1}-S_{\infty,M2}\rvert = 3.4\times10^{-8}$ (Kelvin) and $5.8\times10^{-8}$ (WP). Both are below $10^{-6}$ under every extrapolation variant above (max spread $1.3\times10^{-7}$). M1 is strictly decreasing for both structures. **G1.2 PASS.**

### 3.3 C3 — Independent high-order cross-check (SE Lagrange elements) and the singularity question

As an extrapolation-free cross-check, I converted the Lead's dumped M1 meshes (fixed triangulation) to SE Lagrange elements of order $p = 2$–$6$, with `integral_order_2d` $=\max(12, 2p+8)$ and then $+6$ more. At each order I ran 7 normal-Newton `hessian` steps. The quadrature difference between the two orders is $\le 4\times10^{-14}$ in $A_{\text{int}}$. Volume errors are $\le 2.3\times10^{-14}$. Results in $S_{\text{cell}}$:

| Mesh | $p=2$ | $p=3$ | $p=4$ | $p=5$ | $p=6$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Kelvin r2 | 5.306280511673 | 5.306276225874 | 5.306276054201 | 5.306276028618 | 5.306276022815 |
| Kelvin r3 | 5.306276417701 | 5.306276035876 | 5.306276022652 | 5.306276020709 | **5.306276020266** |
| WP r2 | 5.288339380698 | 5.288339015058 | 5.288338996768 | 5.288338994019 | 5.288338993388 |
| WP r3 | 5.288339032846 | 5.288338995239 | 5.288338993449 | **5.288338993177** | not run to completion (aborted after 12 CPU-min; not needed for the bracket) |

- **The $p$-convergence is algebraic, not exponential.** Difference ratios fall 28.9 → 6.8 → 4.4 on Kelvin r3. That is the expected signature of reduced regularity at the triple lines and especially the tetrahedral (Taylor-type) junctions. **Answer to the singularity question:** junction singularities limit high-order convergence and are the likely reason Kelvin M2 is pre-asymptotic. They do **not** move the continuum values by more than a few $10^{-9}$: Lagrange, M2 Richardson, fully converged WP M2 r3 ($5.288338994395$; $5.288338994403$ at order-12 quadrature) and the extra-relaxed M2 values all agree to $\le 4\times10^{-9}$.
- **The Lead's M2 Richardson limits are slightly high.** Each Lagrange value is the area of an admissible equal-volume surface. Under local minimality (§2.3) it is therefore an upper estimate of the continuum minimum. The Lead's values exceed the best Lagrange values by $3.7\times10^{-9}$ (Kelvin: 5.3062760240 vs 5.3062760203) and $3.4\times10^{-9}$ (WP: 5.2883389966 vs 5.2883389932). This is immaterial for all gates. The precision quoted in the JSON (13 digits) overstates the accuracy (R2).

### 3.4 Upper-bound status of M1 r5 (Kelvin) and r4 (WP)

**What holds.** Both meshes are independently verified (§2.2): embedded (0 intersections), closed, equal-volume to $\le1.2\times10^{-15}$ relative, with the correct topology. Their exactly computed PL areas therefore define valid equal-volume $N$-cell partitions of the respective tori:
- $S^{\text{PL}}(\text{Kelvin}) = 5.306285973371$
- $S^{\text{PL}}(\text{WP}) = 5.288347313140$

**Scope of the upper-bound claim:**
1. **Rigorous in exact arithmetic**, modulo floating-point (`%.15g` coordinates, volumes equal only to ~1e-15): they bound the **infimum over all equal-volume $N$-cell partitions of that torus**. A certified statement would need interval arithmetic plus an explicit volume-restoration bound. The correction is $O(\lvert p\rvert\,\delta V) \sim 10^{-16}$, negligible but unproven.
2. **Not proven:** that they are upper bounds on the area of **the** Kelvin or Weaire–Phelan continuum foam. That requires each foam to be a local minimiser whose basin contains the PL surface. The positive-definite normal Hessians support this numerically (`[E]`), but it is not proven.
3. **M2 values are not bounds** (C1).
4. **No rigorous lower bound exists for either baseline.** Any "lower" entry in a bracket is numerical only.

---

## 4. Literature Constants (G1.4) — recomputed at 40–50 digits (mpmath 1.x)

| Quantity | Exact expression | High-precision value | Status of repo value |
| :--- | :--- | :--- | :--- |
| Sphere | $(36\pi)^{1/3}$ | 4.835975862049408922150900539920 | OK |
| Flat BCC Voronoi (truncated octahedron) | $3(1+2\sqrt3)/4^{2/3}$ | 5.314739699971957485214216820 | OK in §1 table and C003. Also confirmed by direct truncated-octahedron geometry ($V=8\sqrt2a^3$, $S=(6+12\sqrt3)a^2$; difference exactly 0) and by the Kelvin M1 r0 readout ($A_{\text{int}}=3.3480762113533156$, unrelaxed by symmetry). **Stale wrong values remain in LITERATURE_REVIEW §2.3** (5.31473807, $\mathcal{A}\approx1.09900012$) (R5). |
| Flat BCC: $\mathcal{A}$ | | 1.0990004606267112623 | OK |
| Flat BCC: $Q$ | $\mathcal{A}^{-3}$ | **0.75336662516615688** | **Repo table says 0.75336598 — wrong in the 7th digit** (R5) |
| Flat equal-volume WP (Kusner–Sullivan via Reddy et al. Eq. A14, $c=2^{1/3}$) | $\tfrac32+\tfrac{3\sqrt6}{2}+\tfrac18(6\sqrt5-4\sqrt6-3)c^2$ | 5.296950417263704482241053484 ($\mathcal{A}=1.09532193054$) | OK (C004). The formula was transcribed correctly from `1806.01726.txt` (Eq. A14, normalisation "mean cell area", $V_0=1$, cube side 2); $c=2^{1/3}$ gives $V_{Z12}=V_{Z14}=1$. |
| Reddy BCC $\mathcal{A}=1.097251$ | $\times(36\pi)^{1/3}$ | $S=5.306279351$; 6-digit rounding interval $[5.306276933, 5.306281769]$ | Value re-read from Fig. 7 (`1806_page-23.png`, "Equal / Minimal Area") |
| Reddy A15 $\mathcal{A}=1.093541$ | | $S=5.288337880$; interval $[5.288335462, 5.288340298]$ | Value re-read from Fig. 8 (same page) |

**G1.4 parity, using my recommended continuum values:**
- Kelvin: $\mathcal{A}_{\text{ours}}=1.0972503113$, difference $-6.9\times10^{-7}$.
- WP: $\mathcal{A}_{\text{ours}}=1.0935412301$, difference $+2.3\times10^{-7}$.

Both are far inside $2\times10^{-5}$. **PASS.** Note: our Kelvin value lies $\sim2\times10^{-7}$ (in $\mathcal{A}$) **below** the rounding interval of Reddy's 1.097251. That is consistent with Reddy et al.'s stated stopping rule ($\Delta\mathcal{A}<10^{-6}$ across refinements), which leaves a finite-mesh value slightly above the limit. It is not a defect of S1.

Other literature observations:
- **Ledger C005 (σ = 1.094759, H = 1.095271)** faithfully matches Reddy et al. Figs. 10 and 9. However, Reddy's own footnote 7 (`1806_page-22.png`) attributes these same two numbers to Phelan (ref. [21]) and writes "$\mathcal{A}(\sigma)=1.094759 > \mathcal{A}(H)=1.095271$", which is numerically false. The primary source is internally inconsistent on σ/H, so the C005 note should say so (R5). This does not affect S1.
- **LITERATURE_REVIEW §2.3** says Kusner & Sullivan gave "a rigorous analytic proof independent of Surface Evolver numerics". The only first-hand support in `papers_local/` is Brakke's page ("proved analytically that the polyhedral Weaire–Phelan foam beats any foam with the Kelvin topology"). The Forma paper itself was not read. Tag the "beats any Kelvin-topology foam" part `[S]` until the primary paper is checked (R5).
- **Repo-wide relative WP-vs-Kelvin reduction:** $0.338034\%$ with my recommended values. Reddy-rounded values give $0.338118\%$.

---

## 5. Spec-Protocol Deviations (sealed spec, "Declared waivers: None")

1. **§4 relaxation recipe.** The spec says "`g 50; hessian_seek; hessian; hessian; hessian;` repeated until $\lvert\Delta A\rvert<10^{-13}$". The script uses `g 40/30/20` (by level), `hessian_seek`, 2× `hessian`, a capped 8-iteration polish loop of `g 10; hessian_seek; hessian`, and 1 final `hessian`. The criterion was not met at 4 levels (C1). `hessian_normal on` and `check_increase off` are added without mention.
2. **§4 M2 protocol.** The script inserts `g 10; M 2;` at r0 before the ladder. This is benign, but it is undeclared.
3. **§4 "export .dmp … for r=3".** Done (r2, r3). The meshes that carry the "best linear upper bound" claim (Kelvin r5, WP r4) were **not** exported. I verified them via the bit-identical re-run (R6).

These deviations do not change any gate outcome, but they should be logged as amendments or waivers rather than left silent (`assay` sealed-spec discipline).

---

## 6. Recommended Locked Baseline Brackets (for all subsequent cycles)

Units: $S_{\text{cell}}$ (shared-face convention, unit-volume cells). Evidence tags follow the ledger convention.

| Baseline | **Verified PL upper bound** (admissible, embedded, equal-volume; exact PL area independently recomputed) | **Best admissible high-order value** (Lagrange $p$, quadrature-converged) | **Continuum estimate** (recommended lock) | **Numerical lower bracket** (not rigorous) |
| :--- | :--- | :--- | :--- | :--- |
| **Kelvin** (`twointor.fe`, N=2) | **5.306285973371** (M1 r5, $\mathcal{A}=1.09725236948$) `[V]` | 5.306276020266 (r3, $p=6$) `[E]` | **5.30627602 ± 1e-8** (central 5.306276020; $\mathcal{A}=1.0972503113$; $Q=0.7569773097$) `[V]` numerical | 5.30627601 `[E]` |
| **Weaire–Phelan** (`phelanc.fe`, N=8) | **5.288347313140** (M1 r4, $\mathcal{A}=1.09354295058$) `[V]` | 5.288338993177 (r3, $p=5$) `[E]` | **5.28833899 ± 1e-8** (central 5.288338993; $\mathcal{A}=1.0935412301$; $Q=0.7647060285$) `[V]` numerical | 5.28833898 `[E]` |

Notes:
- **Uncertainty budget.** The $\pm10^{-8}$ covers every independent estimate I produced: M2 Richardson, extra-relaxed M2, fully converged WP M2 r3, and Lagrange $p\to6$, which span $\le4\times10^{-9}$. It also leaves margin for the unquantified $h$-dependence at fixed high $p$ (Kelvin r2 vs r3 at $p=6$: $2.5\times10^{-9}$). M1-only extrapolation is good to only $\sim1.3\times10^{-7}$ and should not be used for locks at the $10^{-8}$ level.
- **Do not use the Lead's 13-digit values as is.** Kelvin 5.3062760239900 and WP 5.2883389966020 are within the bracket but $\sim3.5\times10^{-9}$ above admissible high-order values.
- **Record-claim rule implied by this audit** (AGENTS.md §5). No rigorous lower bound on the WP area exists. A future "beats Weaire–Phelan" claim should therefore require:
  1. the candidate's **independently verified PL upper bound** to lie below the WP continuum estimate **minus** its uncertainty, i.e. $< 5.28833898$; and
  2. a like-for-like continuum comparison (candidate continuum estimate vs 5.28833899), using the same normalisation and the doubling convention verified here.

  Comparing the candidate's continuum estimate against WP's PL upper bound (5.2883473) would be invalid: it would credit the candidate with a free $8\times10^{-6}$.

---

## 7. Required Corrections (conditions attached to the G1.5 PASS)

- **R1 — Convergence wording.** Replace "relaxed until $\lvert\Delta A\rvert<10^{-13}$" with an accurate description: normal-direction Newton convergence, with no full discrete minimisation. Rename or redefine `last_dA` in the JSON. Record the 4 cap-hit levels.
- **R2 — Precision.** Report continuum values with explicit uncertainty ($\pm10^{-8}$) and adopt the §6 locks. Do not quote 13 significant digits for extrapolated values.
- **R3 — Bound semantics.** Label the M1 values as verified admissible-partition upper bounds, with the float caveat and the `[E]` local-minimality caveat for "upper bound on the Kelvin/WP foam". Label M2 values as non-bounds. State explicitly that no rigorous lower bound exists.
- **R4 — Extrapolation caveat.** Kelvin M2 is pre-asymptotic ($p_{\text{obs}}$ 5.05 / 1.26 / 3.64), so do not present $O(h^4)$ as validated for Kelvin. M1 limits are uncertain to ~1e-7.
- **R5 — Literature docs.**
  - Fix LITERATURE_REVIEW §2.3: flat BCC is $5.31473970$ / $\mathcal{A}\approx1.09900046$.
  - Fix the §1 table: flat BCC $Q = 0.75336663$.
  - Annotate C005 (σ/H) with the footnote-7 inconsistency in the primary source.
  - Downgrade the "rigorous proof independent of SE numerics / beats any Kelvin-topology foam" sub-claim to `[S]` (Brakke page) until Kusner & Sullivan (1996) is read.
  - Update C012 to `[V]` with the §6 values.
- **R6 — Artifacts.** Export the dumps of the meshes behind `best_linear_upper_bound_S_cell` (Kelvin M1 r5, WP M1 r4) in the official pipeline. Their size, roughly 10–13 MB each, can stay gitignored. Record their SHA-256 values in the results JSON.
- **R7 — Naming.** Rename the Lead's check `shared_face_exact_2body_opposite_orient` to reflect "exactly two opposite-oriented cell occurrences". Kelvin's square faces separate a cell from its own periodic image.
- **R8 — Spec deviations.** Record §5 items 1–3 as a post-hoc amendment or waiver note attached to S1.

---

## 8. Reproduction Notes (auditor-side)

- **Location.** All auditor scripts and outputs live outside git, in the session scratchpad (`audit/indep_geom.py`, `audit/consts.py`, `audit/final_nums.py`, `audit/se/*.cmd|*.log`), as instructed. No file under version control was modified except this report.
- **Bit-identical reproduction.** The Lead's ladders were reproduced by importing `build_ladder_commands()` and replacing the trailing `q` with diagnostic commands. Everything up to the last level is unchanged, which is why the log lines are bit-identical.
- **Commands used:**
  - Stability: `eigenprobe`/`ritz` (§2.3).
  - Lagrange cross-check: `lagrange p; integral_order_2d := q; hessian ×7` (§3.3).
  - Quadrature audit: `integral_order_2d := 12|30; recalc` (§3.1).
- **Python environment.** `/opt/homebrew/bin/python3.12` with numpy 2.1.3. On this macOS/Accelerate build, numpy emits spurious `matmul` floating-point warnings; I suppressed them (`-W ignore`) and cross-checked the affected quantities with explicit `einsum`/`solve` code paths. High-precision constants were computed with `uv run --with mpmath` (dps 40–50).
