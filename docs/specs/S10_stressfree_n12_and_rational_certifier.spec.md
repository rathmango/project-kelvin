# Spec S10 — Stress-Free `N12_f13_0` Equilibrium & Exact Rational/Interval `[P]` PL Partition Certifier

**Status:** SEALED PRE-REGISTRATION (Cycle 3A — prior to execution)  
**Branch:** `research/cycle3`  
**Origin:** Converged in Debate `D3` (`docs/debates/D3_decision_summary.md`), hardened with three explicit geometric/logical certification requirements (`S10-A`, `S10-B`, `S10-C`).  
**Independent Auditor:** Persistent Claude Code Opus (`xhigh`, Run `run_4a2574d28cf5`, `V4A`).

---

## 1. Scientific Objectives

1. **Part 1 (`G10.1`) — Stress-Free 5D Lattice Optimization & Converged `p4/r3` Lock of `s3_uncon_N12_f13_0_curvedopt`:**
   - Eliminate the residual lattice stress (`|\nabla S| = 9.6×10⁻³`, estimated `-2.66×10⁻⁵` gain `[E]` identified in Opus `V3` §5.2 / `R12`) via full 5D unimodular strain optimization coupled directly to curved Surface Evolver relaxation.
   - Lock the resulting stress-free equilibrium `s10_N12_f13_0_stressfree` to converged `Lagrange p=4` on `r3` (explicit `g` + $\ge 5$ `hessian_seek` with seek-3 vs. seek-5 convergence check per `V3` `R3`; NO `saddle` before measurement per `V3` `R4`), verify `r3` Ritz stability (3 translation zeros + strictly positive gap; SE `"Not a saddle point"`), verify residual 5D lattice stress $|\nabla S| < 10^{-4}$ (available strain gain $< 10^{-6}$), preserve reproducible `.fe` and local `r2`/`r3` dumps (`V3` `R5`), and export interactive 3D mesh & STL assets.

2. **Part 2 (`G10.2`) — Exact Rational & Interval-Arithmetic `[P]` Periodic PL Partition Certifier:**
   - Build an independent, auditable Python verifier (`fractions.Fraction` + `mpmath.iv`) that converts dumped `M 1` piecewise-linear meshes into **exact rational ($\mathbb{Q}$) periodic PL partitions of $\mathbb{R}^3$** and proves rigorous `[P]` mathematical upper-bound theorems for four headline structures:
     1. **Weaire–Phelan (`A15`, $N=8$)** — `r3` / `r4` PL mesh
     2. **Kelvin (`BCC`, $N=2$)** — `r3` / `r5` PL mesh
     3. **`s10_N12_f13_0_stressfree` ($N=12$, $P\bar{1}$)** — `r3` PL mesh
     4. **`s6_P42a_curvedopt` ($N=14$, $C2/c$)** — `r3` PL mesh

---

## 2. Mandatory Mathematical Certification Requirements (`S10-A`, `S10-B`, `S10-C`)

Every `[P]` certificate produced by `S10` MUST satisfy ALL THREE non-negotiable conditions:

### `S10-A` — Certified Exhaustive Periodic Shift Radius Over All $\mathbb{Z}^3$ (No Assumed 27-Image Cutoff)
- Do **NOT** hard-code $\{-1,0,1\}^3$ (27 images) as an unproved assumption.
- Given exact rational Minkowski-reduced lattice matrix $P \in \mathbb{Q}^{3\times 3}$, compute the exact rational fractional coordinate bounding box $B_i = [a_{i,1}, b_{i,1}] \times [a_{i,2}, b_{i,2}] \times [a_{i,3}, b_{i,3}] \subset \mathbb{Q}^3$ of every unwrapped cell $C_i$ ($i=1\dots N$).
- For every pair $(i, j)$, prove by exact rational interval arithmetic that $C_i \cap (C_j + sP) = \emptyset$ whenever any coordinate $k \in \{1,2,3\}$ satisfies $s_k < \lfloor a_{i,k} - b_{j,k} \rfloor$ or $s_k > \lceil b_{i,k} - a_{j,k} \rceil$.
- Check exact rational triangle-triangle intersection over the **complete certified shift box** $\mathcal{S}(i,j) \subset \mathbb{Z}^3$ (including all shifts beyond $\{-1,0,1\}^3$ if any bounding box spans $\ge 1$ lattice unit). This makes embeddedness **provably exhaustive over all of $\mathbb{Z}^3$**.

### `S10-B` — Complete Gap-Free, Overlap-Free Space-Partition Certificate (Topological Degree $k \equiv 1$ a.e.)
Checking $V(C_i) = 1$ alone does NOT prove space-filling without gaps or overlaps! The certifier MUST prove all five conditions in exact rational arithmetic (`fractions.Fraction`):
1. **Exact Rational Torus Volume:** Exact rational lattice $P \in \mathbb{Q}^{3\times 3}$ satisfies $\det(P) = N \in \mathbb{Q}$ identically (exact integer $N$, zero rounding error).
2. **Closed Oriented Embedded Jordan Cells:** Every unwrapped cell $C_i$ ($i=1\dots N$) is a closed, connected, oriented PL 2-manifold ($\chi(C_i) = 2$, zero open/non-manifold edges, zero self-intersections, strictly positive exact rational signed volume).
3. **Exact Rational Unit Volumes:** After exact-rational normal projection of strictly interior face vertices (moving no triple-junction vertices and preserving embeddedness), every cell satisfies the exact rational divergence-theorem identity
   $$V(C_i) = \frac{1}{6} \sum_{T=(v_0,v_1,v_2)\in C_i} \det(v_0, v_1, v_2) \equiv 1 \in \mathbb{Q} \quad \forall i \in \{1,\dots,N\}.$$
4. **Exact Opposite-Orientation 2-Incidence (Zero Boundary Chain in $\mathbb{T}^3$):** Every periodic triangle occurs in exact two cell boundaries with opposite orientations ($\partial \sum_{i=1}^N [C_i] = 0$ identically as a 2-chain in $\mathbb{T}^3$).
5. **Pairwise Disjointness Across Certified $\mathbb{Z}^3$ Shifts:** Zero improper triangle-triangle intersections between distinct cells across the exhaustive certified shift set $\mathcal{S}(i,j)$ (only shared vertices/edges/faces of incident triangles are allowed).

**Rigorous Space-Partition Deduction (`[P]`):** Because each $C_i$ is an embedded positively-oriented Jordan polyhedron in $\mathbb{R}^3$, its indicator $\mathbf{1}_{C_i} \in \{0,1\}$ is nonnegative a.e. Since $\partial\sum_{i}[C_i] = 0$ in $\mathbb{T}^3$ and boundaries are disjoint outside shared faces, the periodic covering multiplicity $w(x) = \sum_{i=1}^N \sum_{s\in\mathbb{Z}^3} \mathbf{1}_{C_i+sP}(x)$ has zero jump across every face and is therefore **constant** $w(x) \equiv k \in \mathbb{Z}_{\ge 0}$ on $\mathbb{T}^3 \setminus \Sigma$. Integrating over $\mathbb{T}^3$ yields
$$k \cdot \det(P) = \int_{\mathbb{T}^3} w(x)\,dx = \sum_{i=1}^N V(C_i) = N = \det(P) \implies k \equiv 1 \text{ a.e.}$$
Thus $\{C_i + sP\}_{i=1\dots N,\,s\in\mathbb{Z}^3}$ is a **provably gap-free, overlap-free, exact unit-volume partition of $\mathbb{R}^3$**.

### `S10-C` — Strict Separation of `[P]` PL Upper Bounds vs. `[V]` Continuum / Stability / Ranking Propositions
Every report, JSON certificate, and manuscript table MUST separate three distinct logical propositions:
1. **Proposition I (`[P]` Rigorous Mathematical Theorem):** *Existence of an exact unit-volume, gap-free, overlap-free periodic PL partition of $\mathbb{R}^3$ with certified cell inventory and total area per cell strictly $\le S_{\text{PL}}^{\text{hi}} \in \mathbb{Q}$* (summing $\sqrt{\|e_1 \times e_2\|^2}/2$ in `mpmath.iv` guaranteed outward-rounded interval arithmetic over exact rational vertices).
2. **Proposition II (`[V]` High-Precision Numerical Equilibrium & Local Stability):** Converged `Lagrange p=4` on `r3` continuum limit, zero-stress lattice stationarity ($|\nabla S| < 10^{-4}$), and `r3` Ritz positive-definiteness modulo 3 translations.
3. **Proposition III (`[V]` Comparative Ranking):** Because no rigorous continuum *lower bound* exists for `P42a` or Weaire–Phelan, comparative rankings (`N12_f13_0 < P42a-rec`) are reported strictly as `[V]` (~200$\sigma$ numerical separation), NEVER conflated with a `[P]` proof of superiority.

---

## 3. Pre-Registered Pass / Kill Gates

- **`G10.1` PASS:** `s10_N12_f13_0_stressfree` achieves residual 5D lattice stress $|\nabla S| < 10^{-4}$ (remaining strain gain $< 10^{-6}$), converged `Lagrange p=4` on `r3` (`seek3` vs `seek5` diff $< 10^{-8}$, `qdiff < 10^{-12}`), `r3` Ritz stability (`> 10^{-3}` above 3 translations), unchanged cell inventory (`1×Z12 + 2×Z13_iso_0 + 4×Z14(0,12,2) + 5×Z14(2,8,4)`), and `S_continuum < 5.303260`.
- **`G10.2` PASS:** All four benchmark partitions (`WP`, `Kelvin`, `s10_N12_f13_0_stressfree`, `s6_P42a_curvedopt`) pass `S10-A`, `S10-B`, and `S10-C` with exact rational $V(C_i) \equiv 1$, $\det(P) \equiv N$, zero improper rational intersections over the certified $\mathbb{Z}^3$ shift box, and verified `mpmath.iv` `[P]` upper bounds strictly below:
  - `WP` (`r3`/`r4`): `< 5.28865` (`r3`) / `< 5.28842` (`r4`)
  - `s10_N12_f13_0_stressfree` (`r3`): `< 5.303325`
  - `s6_P42a_curvedopt` (`r3`): `< 5.303450`
  - `Kelvin` (`r3`/`r4`): `< 5.30638`
- **`G10.3` Independent Verification Gate:** Persistent Claude Code Opus (`xhigh`) independently re-verifies the exact rational certificate files (without sharing Lead code) and issues `V4A PASS`.
- **Kill / Abort Condition:** If rational volume projection causes any improper triangle-triangle intersection or loses embeddedness, refine projection step (e.g., distributed normal shift across interior face vertices) rather than relaxing exactness; NEVER accept floating-point tolerances inside a `[P]` certificate.
