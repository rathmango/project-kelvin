# Cycle 4 Sealed Pre-Registration Specifications — S11, S12, and S13

**Date Sealed:** 2026-12-03 UTC  
**Branch:** `research/cycle4`  
**Provenance:** Converged in Two-Stage Zero-Anchoring Debate `D5` (`docs/debates/D5_decision_summary.md`), incorporating all mandatory corrections `B1–B8` from Independent Adversarial Audit `V4B` (`docs/verifications/V4B_cycle3b_audit.md`).  
**Discipline:** `assay` pre-registration (`I4`): every gate, primary endpoint, stopping rule, persistence format, and `PASS`/`KILL`/`INCONCLUSIVE` criterion below is sealed in git BEFORE writing or executing Cycle 4 scripts. Any post-seal operational refinement MUST be logged transparently in `docs/specs/S11_S12_S13_amendment_log.md`.

---

## 0. Prospective Verification & Artifact Standards (Enforcing `V4B B1–B8`)

All three Cycle 4 specifications MUST obey the following invariant standards so Independent Adversarial Verification (`V5`) can audit every claim from persisted raw artifacts without ambiguity:

1. **Normalization & Shared-Face Convention:** All areas report mean cell surface area at unit mean cell volume:
   $$S_{\text{cell}} = \frac{2 A_{\text{interfaces}}}{N} \cdot \left(\frac{N}{V_{\text{box}}}\right)^{2/3},$$
   where every physical interface separating two cells (including periodic self-contacts) is counted once in $A_{\text{interfaces}}$ and carries two oppositely signed body incidences. Baselines (`V1` `[V]`): $S_{\text{WP}} = 5.28833899 \pm 10^{-8}$, $S_{\text{Kelvin}} = 5.30627602 \pm 10^{-8}$; lowest known periodic non-TCP foam (`V4A` `[P]`/`[V]`): `s10_N12_f13_0_stressfree` continuum $5.3032499 \pm 10^{-7}$ (`[P]` PL UB `5.30331576963`).
2. **Mandatory Periodic Embeddedness & Volume Checks (`B6`/`B8`):** Every reported Surface Evolver (SE) equilibrium MUST persist its `.fe` / dumped mesh and pass:
   - exact recomputed max cell volume error $< 10^{-12}$,
   - explicit periodic triangle–triangle intersection test (unwrapped signed torus triangles, exact fractional-span AABB shift bounds, checking both plane-section and coplanar improper intersections) with **`0` improper intersections**, and
   - exact face-level topology matching (vertex/edge/facet counts and labeled body-pair face-size histograms) whenever topology preservation is claimed.
3. **Complete Combinatorial & SAT Serialization (`B1`–`B4`):**
   - Local SAT runs MUST persist DIMACS CNF, canonical variable/label/option maps, exact RUP proof (if UNSAT), and explicitly account for non-conflicting shell/cap cell-identification equivalence classes (`B1`).
   - Periodic zipper runs MUST use the audited unanchored-root and asserted-queue C solver (`fast_foam_zipper.c`), log per-tuple status (exhaustive vs. capped, node count, wall time), and for EVERY $b_1 \ge 3$ witness export full directed-dart involutions $\sigma$, signed boundary matrix $d_2$, exact integer Smith Normal Form (SNF) certificate, lattice gain cocycle, and explicit $\mathbb{T}^3$ / geometric realization check (`B3`, `B4`).
4. **LP Nomenclature & Deterministic Seeding (`B5`, `B8`):**
   - Regularity LP margins MUST explicitly state whether they use the unbounded gauge-free height-margin convention ($\max \epsilon$ s.t. $w_{i_4} - \sum_{a=0}^3 \lambda_a w_{i_a} + \epsilon \le \|q_4\|^2 - \sum_{a=0}^3 \lambda_a \|q_a\|^2$, $w_0=0$) and serialize exact rational Farkas multipliers and sorted ridge-key support for every certified non-regular triangulation.
   - All Python/C random seeds MUST derive deterministically via SHA-256 (never `hash(str)`), minimum inter-site separation MUST use true shortest periodic lattice images (not wrapped fractional components), and all optimizer exit codes and rejected starts MUST be persisted.

---

## 1. Spec S11 (`C4-1`): Pure `{Z12(0,12,0), Z14(0,12,2)}` Space-Fullerene Rigidity & Twin Probe

### 1.1 Competing Hypotheses
- **`H-Obs-2` (Combinatorial Rigidity):** Under the isolated-$Z_{12}$ (`no-Z12-Z12`) Frank–Kasper constraint, `A15` (Weaire–Phelan) is the **unique** space-filling 3D simple foam composed strictly of $\{Z_{12}(0,12,0), Z_{14}(0,12,2)\}$ for arbitrary $N$ (both periodic and aperiodic); furthermore, even *without* `no-Z12-Z12`, `A15` (and its finite covers) is the unique periodic $\mathbb{T}^3$ foam in $\{Z_{12}, Z_{14}\}$ up to an uncapped horizon $N^* \ge 28$.
- **`H-Comb-Alt` (Zero-Quad, Zero-$Z_{15}$ Polytype / Twin Discovery):** There exists a non-`A15` torsion-free periodic $\mathbb{T}^3$ foam composed purely of $\{Z_{12}(0,12,0), Z_{14}(0,12,2)\}$ ($f_4 = 0$, $x_{15} = 0$, $x_{16} = 0$), potentially via `Z12–Z12` twin/glide/anti-phase boundaries or larger-$N$ polytypes ($N \le 36$), whose Plateau area may compete directly with `A15` (`5.288339`).

*(Killed in Debate D5: unrestricted local 3-ball SAT for `{Z12, Z14}` is explicitly excluded because a `6×Z12` belt around a `Z14–Z14` hex pair embeds locally in a positively curved $\{5,3,3\}$-like $S^3$ complex.)*

### 1.2 Mandatory Fail-Fast Gate `G0-1` (Executed BEFORE Any Lean 4 Coding)
1. **`G0-1a` (Primary Literature Prior-Art Verification):**
   - Inspect primary sources (Delgado-Friedrichs & O'Keeffe on `MEP`/clathrate/zeolite nets and tilings; Deza, Dutour Sikirić & Shtogrin on space fullerenes and Frank–Kasper polyhedra; Sadoc/Mosseri/Sullivan on TCP foams and `A15` disclination structures) to determine `[V]` whether:
     - (i) arbitrary-$N$ uniqueness of `A15` in `{Z12, Z14}` under `no-Z12-Z12` is already proved in primary literature, or
     - (ii) an unrestricted non-`A15` `{Z12, Z14}` periodic $\mathbb{T}^3$ tiling (`MEP` polytype / twin) is already published!
   - **Rule:** If (i) is already proved in a primary source, record the `[V]` citation and **KILL** the Lean 4 branch immediately (do not re-prove known literature unless needed for a new discovery). If (ii) publishes a concrete non-`A15` `{Z12, Z14}` witness, immediately construct and relax it in SE (`M1/r2 -> p4/r2`)!
2. **`G0-1b` (10-Minute Computational SAT & Periodic Zipper Probe):**
   - **Arm 1 (`no-Z12-Z12` Local Rigidity Probe):**
     - Seed a `Z14(0,12,2)–Z14(0,12,2)` pair glued across a shared hexagon $H_{AB}$ (necessary in every `{Z12, Z14}` foam containing at least one `Z14`; also prove separately that pure `Z12` under `no-Z12-Z12` is impossible and even unrestricted pure `Z12` cannot close in $\mathbb{T}^3$ / check local growth).
     - Around $H_{AB}$ under `no-Z12-Z12`, enumerate ALL valid 6-cell waist belts $(C_0, \dots, C_5)$ (both distinct and with all combinatorially admissible non-conflicting cell identifications per `V4B B1`!) and test 2-shell / 3-shell local propagation via SAT / exhaustive backtracking.
     - Explicitly verify whether the forced `Z14` column and orthogonal `Z14` column structure uniquely forces every adjacent cell type and orientation (giving a finite deductive local-rigidity certificate of the `A15` universal cover in $\mathbb{R}^3$ without any global distinct-label loophole!).
   - **Arm 2 (Unrestricted Periodic `{Z12, Z14}` Zipper & Explicit Twin-Slab Probe):**
     - Using the `B4`-fixed C solver (`fast_foam_zipper.c` with unanchored first-unused root fix + dynamic/asserted propagation queue), run:
       - **Sweep 11A (Complete Unrestricted Composition Sweep):** All pairs $(n_{12}, n_{14})$ with $N = n_{12} + n_{14} \in [2, 28]$ (budget `5e6` nodes / tuple, `min_b1 = 3`, `Z12–Z12` allowed; verify `A15` $(2, 6)$ and its $2\times$ cover $(4, 12)$ are found as positive controls!).
       - **Sweep 11B (Targeted Larger-$N$ Stoichiometric & Near-Stoichiometric Sweep):** $(n_{12}, n_{14})$ with $N \in [29, 36]$ along $n_{14}/n_{12} \in [2.0, 4.0]$ plus pure `Z14` $(0, N)$ for $N \le 24$ (budget `5e6` nodes / tuple).
       - **Sweep 11C (Explicit `A15` Twin / Glide / Anti-Phase Slab Constructions):** Programmatically construct `(100)`, `(110)`, and `(210)` mirror/glide/anti-phase slabs of `A15` ($N = 12, 16, 20, 24, 32$) and test whether the interface closes into a valid `{Z12, Z14}` $K_4$ periodic complex (with or without `Z12–Z12` contacts).
     - Every $b_1 \ge 3$ witness undergoes exact integer SNF cocycle verification (`B3`), graph-isomorphism deduplication against finite covers of `A15` (checked via universal cover / `Z14` column adjacency graph!), and for any non-`A15` witness, Laguerre/primal embedding + SE relaxation (`M1/r2 -> p4/r2`, full metric unlock).

### 1.3 Sealed Decision Criteria (`S11`)
- **Deductive `PASS` (`H-Obs-2`):** `G0-1a` confirms novelty of the arbitrary-$N$ isolated-$Z_{12}$ rigidity theorem (or Lean formalization fills a verified gap), AND Arm 1 proves local unique forcing of the `A15` universal cover (closing `B1` cell-identification loopholes rigorously) $\implies$ formalize a zero-dependency, `sorry`-free Lean 4 (`v4.36.0`, `module` header, standard axioms only) theorem suite in **new** files `KelvinFoam/Z14Unique.lean` and `KelvinFoam/A15NoZ12Z12Rigidity.lean` (keeping `Challenge.lean` untouched) + report exact uncapped unrestricted $\mathbb{T}^3$ uniqueness horizon $N^*$.
- **Discovery `PASS` (`H-Comb-Alt`):** Any genuine non-`A15` torsion-free $\mathbb{T}^3$ `{Z12, Z14}` witness is discovered (in literature or Arm 2) $\implies$ relax in SE (`M1/r2 -> p4/r2`), verify `0` improper intersections & `vol_err < 1e-12`, and compare against `S_WP = 5.28833899`. (If $S < S_{\text{WP}}$, escalate immediately to exact rational $\mathbb{Q}$ PL upper-bound certification!)
- **`KILL` / `INCONCLUSIVE`:** `KILL` Lean 4 branch if `G0-1a` finds the arbitrary-$N$ `no-Z12-Z12` rigidity theorem already proved cleanly in primary literature OR if Arm 1 exhibits an infinite branching family of valid `no-Z12-Z12` local extensions; report exact uncapped horizon $N^*$ (`INCONCLUSIVE` above $N^*$ where tuples hit node caps).

---

## 2. Spec S12 (`C4-2`): Topologically Protected 3D `A15` 0D Point-Defect Spectroscopy ($N \in \{31, 33, 63, 65\}$)

### 2.1 Competing Hypotheses
- **`H-Geom-1` (3D Point-Defect Instability of `A15`):** At least one topologically protected 0D point vacancy or interstitial in a 3D `A15` supercell ($N \in \{31, 33, 63, 65\}$) relaxes to an embedded equal-volume periodic foam with **negative net defect formation energy** $\Delta E_{\text{def}}(N) = N(S_N - S_{\text{A15}}) < -10^{-5}$ (i.e., strictly beating Weaire–Phelan!).
- **`H-Null-1` (3D Point-Defect Thermodynamic Stability of `A15`):** Every canonical $\Delta N = \pm 1$ 0D point defect in `A15` has strictly positive formation energy $\Delta E_{\text{def}}(N) > 0$.
- **Secondary Sub-Hypotheses (Conditional on `H-Null-1`):**
  - **`H-Art-2` (Dilute Non-TCP Survival):** At least one embedded $\Delta N = \pm 1$ equilibrium retains quadrilateral faces ($f_4 > 0$, non-TCP) with $\Delta E_{\text{def}} > 0$ and global $S_{\text{cell}}(N) \in (5.28834, 5.30325)$ — proving mathematically that the apparent `5.30325` non-TCP floor observed at $N \le 16$ was a finite-$N$ concentration cutoff rather than a universal spectral gap, while rigorously attributing the lower $S_{\text{cell}}(N)$ to `A15` matrix dilution (`\Delta E_def > 0`).
  - **`H4.1` (Active Topological Quad Expulsion):** All 4 canonical $\Delta N = \pm 1$ defects reconstruct under Plateau relaxation into 100% quad-free TCP shells (`f_4 = 0`, cells strictly in `{Z12, Z14, Z15, Z16}`).

### 2.2 Mandatory Fail-Fast Calibration Gate `G0-2`
Before relaxing any defect cell, the exact `S12` pipeline (`L-BFGS-B` equal-volume Laguerre $\to$ `.fe` export $\to$ metric-unlocked SE `M1/r2 -> p4/r2` $\to$ periodic intersection & volume audit) MUST:
1. Reproduce pure `A15` in $2\times 2\times 1$ ($N = 32$) and $2\times 2\times 2$ ($N = 64$) to $|S - 5.28833899| < 10^{-7}$ with `0` improper intersections and `max_vol_err < 1e-12`.
2. Reproduce the 2D planar-defect benchmark `s3t` ($1\times 1\times 4$ `A15` rod with 1-cell removal, $N = 31$) to $S = 5.2918131 \pm 10^{-6}$ ($\Delta E_{\text{wall}} = 31(S_{s3t} - S_{\text{A15}}) = +0.10770 \pm 3\times 10^{-5}$) with `0` improper intersections and `max_vol_err < 1e-12`.

### 2.3 Canonical Parameter-Free Defect Matrix (`4` Defects $\times$ `2` Supercells = `8` Systems)
Construct pristine `A15` ($Pm\bar{3}n$, `2a` $Z_{12}$ at `(0,0,0), (1/2,1/2,1/2)`; `6d` $Z_{14}$ at `(1/4,1/2,0)` etc.) in two periodic supercells:
- **Supercell A ($2\times 2\times 1$, base $N = 32$):** Initial lattice $2a \times 2a \times a$ (1D-coupled periodic defect columns, $N \in \{31, 33\}$).
- **Supercell B ($2\times 2\times 2$, base $N = 64$):** Initial lattice $2a \times 2a \times 2a$ (3D-isolated 0D point defects, periodic image distance $2a \approx 4.0$, $N \in \{63, 65\}$).

Four symmetry-canonical $\Delta N = \pm 1$ perturbations (no ad-hoc $\Delta N = 0$ T1 moves):
1. **`Vac-Z12` ($N = 31, 63$):** Delete one `2a` $Z_{12}$ site at `(0, 0, 0)`.
2. **`Vac-Z14` ($N = 31, 63$):** Delete one `6d` $Z_{14}$ site at `(1/4, 1/2, 0)`.
3. **`Int-V1` ($N = 33, 65$):** Insert one site at the canonical `Z12–3×Z14` dual tetrahedral vertex `(1/4, 1/4, 1/4)` (exact Voronoi vertex of `A15`: distance $\sqrt{3}/4$ from `(0,0,0)` and `(1/4,1/2,0)`? Wait — verify exact Voronoi vertex coordinates directly from the `A15` dual triangulation in code: `A15` has two symmetry-distinct tetrahedral vertex orbits: Type V1 = `1×Z12 + 3×Z14` (Wyckoff `16i` `(x,x,x)` with $x \approx 0.1875$) and Type V2 = `4×Z14` (Wyckoff `24k` or `6c`/`8e` — read exact centroids of the two tetrahedron orbits directly from the pristine `A15` Delaunay/Laguerre dual!).
4. **`Int-V2` ($N = 33, 65$):** Insert one site at the canonical `4×Z14` dual tetrahedral vertex (exact centroid of the `4×Z14` tetrahedron orbit of pristine `A15`).

*(Note: reading exact V1/V2 coordinates directly from pristine `A15`'s dual vertices guarantees 100% crystallographic precision without hand-guessed coordinates!)*

### 2.4 Optimization, SE Relaxation & Dilution Accounting Protocol
1. **Multi-Start Laguerre Basin Discovery:** For each of the 8 defect systems, run **20 deterministic perturbed starts** (`SHA-256`-seeded local core displacements $\sigma \in \{0.02, 0.06, 0.12\}$ around the defect + free 6-DOF triclinic/orthorhombic metric relaxation) using C `L-BFGS-B` (`fast_laguerre.c`) to optimize equal-volume Laguerre area $S_{\text{Lag}}$.
2. **Topology Deduplication & Metric-Unlocked SE Relaxation:**
   - Deduplicate converged Laguerre basins by exact cell face-vector inventory $(f_3, f_4, f_5, f_6, f_7, \dots)$ and rounded $S_{\text{Lag}}$.
   - Select the **top 2 distinct lowest-$S_{\text{Lag}}$ basins** per defect system (plus the lowest-area **non-TCP** basin if distinct and within $+0.003$ of best, ensuring fair test of `H-Art-2` vs. `H4.1`), export exact equal-volume `.fe` meshes, and relax in Surface Evolver with **full metric unlock (`torus_periods` free via quadratic/Hessian or 6-DOF strain optimization)**:
     - Stage 1: `M1/r2` (including controlled `t`/`o` T1 allowance to let unstable quads expel naturally if energetically favorable!).
     - Stage 2: For the best embedded equilibrium of every one of the 8 defect systems (and best non-TCP survivor if distinct), run **`M1/r3`** AND **`p4/r1 -> p4/r2`** (full strain relaxation, checking residual stress).
3. **Mandatory Dilution Accounting Table:** Every reported defect equilibrium MUST log:
   - $N$, defect class, space-group/point symmetry,
   - $S_{\text{Lag}}$, $S_{\text{M1/r2}}$, $S_{\text{p4/r2}}$,
   - **Net defect formation energy:** $\Delta E_{\text{def}}(N) = N \cdot (S_{\text{p4/r2}} - S_{\text{A15}})$,
   - **Core cell count $N_{\text{core}}$** (cells whose face vector differs from pristine `A15` or that neighbor a non-`A15` cell) and **excess area per core cell** $\Delta e_{\text{core}} = \Delta E_{\text{def}} / N_{\text{core}}$,
   - Full cell face-vector spectrum (`Z12`, `Z14`, `Z15`, `Z16`, and all quad-bearing cells with exact `(f_4, f_5, f_6, ...)` counts),
   - `max_vol_err`, `improper_intersections`, and residual lattice strain.

### 2.5 Sealed Decision Criteria (`S12`)
- **Record `PASS` (`H-Geom-1`):** Any embedded equilibrium (`0` improper intersections, `vol_err < 1e-12`) achieves $\Delta E_{\text{def}}(N) < -10^{-5}$ ($S_{\text{p4/r2}} < 5.288338$) $\implies$ immediately escalate to `V5` + exact rational $\mathbb{Q}$ PL certification (`certify_rational_pl_foam.py`).
- **Stability & Landscape `PASS` (`H-Null-1`):** All 8 canonical cells satisfy $\Delta E_{\text{def}}(N) > 0$ (`H-Geom-1` **KILLED**); cleanly decide **`H-Art-2`** (at least one embedded non-TCP equilibrium with $f_4 > 0$, $\Delta E_{\text{def}} > 0$, and $S < 5.30325$) vs. **`H4.1`** (all equilibria relax to 100% quad-free TCP shells $f_4 = 0$).

---

## 3. Spec S13 (`C4-3`): Clean Audit Closure of `S9-B` (Co-Adapted Non-Regular Diagnostic + Bug-Fixed Wyckoff `G9-B` Completion)

### 3.1 Competing Hypotheses
- **`H-Null-2` (Laguerre-Cone Enclosure):** Low-area periodic dry foams ($S < 5.305$) lie strictly inside the regular (Laguerre) cone; genuine non-regular dual nerves either collapse onto zero-length edges (`T1` unzip) even under coordinate co-adaptation and topology-locked SE, or equilibrate strictly above `5.305` (and/or prove regular at Tier-3 when sites are allowed to move).
- **`H-Art-1` (Fixed-Site / `t;o` Collapse Artifact):** `S9-B`'s `51/52` non-regular collapse was caused by fixed-site barycentric dual distortion and aggressive `t 1e-3; o;` surgery; co-adapting primal coordinates + Laplacian smoothing + topology-locked SE (`NO t; NO o;`) stabilizes competitive (`< 5.305`) **Tier-3** non-regular foams.
- **`H-Art-3` (Wyckoff Coordinate-Bug Blind Spot):** The `V4B B8` coordinate bugs in `#194 P6_3/mmc`, `#131 P4_2/mmc` (`4k`), and `#214 I4_132` (`24g/24h`) plus the under-count (`76/120` valid `>= 4`-DOF families) concealed a standalone TCP basin `< 5.2920` or non-TCP basin `< 5.3020`.

### 3.2 Part A — Co-Adapted Topology-Locked Non-Regular Diagnostic (~15 min)
1. **Fail-Fast Gate `G0-3A` (`s9b_nr_014` Tier-3 Audit):**
   - Load `s9b_nr_014` (`N=12`, `S = 5.3125258`, sole `S9-B` survivor).
   - Compute exact cell volume centroids $c_1, \dots, c_{12}$ of `s9b_nr_014`'s SE-relaxed mesh, test the primal combinatorial triangulation $\mathcal{T}_{014}$ at those centroids via unbounded gauge-free lifting LP (`B5`), AND run 50-start `L-BFGS-B` + Nelder–Mead optimization over ALL periodic site coordinates $y \in (\mathbb{T}^3)^{12}$ (and lattice strain) maximizing $\mu_{\text{LP}}(\mathcal{T}_{014}, y)$ subject to $\min\det(\mathcal{T}_{014}, y) > 10^{-3}$!
   - If ANY coordinate placement $y^*$ yields $\mu_{\text{LP}}(\mathcal{T}_{014}, y^*) > 10^{-6}$ (verified by exact rational LP!), then `s9b_nr_014`'s abstract topology $\mathcal{T}_{014}$ is **Tier-3 REGULAR** (not intrinsically non-Laguerre — only Tier-1 non-regular at its original flipped coordinates!). Log exact $(y^*, w^*)$ witness or negative search ceiling.
2. **Control Experiment A1 (Topology-Locked SE on 10 Collapsed `S9-B` Topologies):**
   - Select `s9b_nr_004` ($N=8$), `s9b_nr_020` ($N=14$), plus 8 stratified collapsed `S9-B` topologies across $N \in \{8, 10, 12, 13, 14, 15, 16\}$ (10 total).
   - Build exact barycentric dual `.fe` meshes, apply `20` iterations of periodic tangential Laplacian smoothing (preserving manifold incidence and checking `0` improper intersections before SE!), and relax in **strictly topology-locked SE (`NO t; NO o; NO u;` topological changes — pure `g`, `V`, `hessian` / conjugate gradient with volume constraints)** for 300 steps (tracking $\min_e L_e$, `S_cell`, `max_vol_err`, and periodic improper intersections).
   - Classify each run rigorously: `pinched` ($\min_e L_e < 10^{-4}$ or self-intersecting) vs. `positive_edge_survivor` ($\min_e L_e \ge 10^{-4}$, `vol_err < 1e-12`, `0` improper intersections, exact face-level topology preserved).
3. **Experiment A2 (Coordinate Co-Adapted Non-Regular Generation — Zero Voxels):**
   - Take 10 distinct exact-rational Farkas-certified non-regular periodic triangulations across $N \in \{12, 14, 16\}$.
   - **Co-adapt primal site coordinates** $x \in (\mathbb{T}^3)^N$ via constrained optimization maximizing $\min_{T \in \mathcal{T}} \det(T, x)$ **subject to maintaining strict LP non-regularity** $\mu_{\text{LP}}(\mathcal{T}, x) \le -0.05$ (re-certifying exact rational Farkas multipliers at the co-adapted coordinates!).
   - Export Laplacian-smoothed manifold dual `.fe` meshes, run strictly topology-locked SE (`NO t; NO o;`), audit $\min_e L_e$, `vol_err`, face-level preservation, and `0` periodic improper intersections.
   - For EVERY `positive_edge_survivor` from A1 or A2, run the **Tier-3 variable-site lifting search** $\max_{y} \mu_{\text{LP}}(\mathcal{T}, y)$ to distinguish true Tier-3 non-Laguerre survivors from Tier-1-only coordinate artifacts!

### 3.3 Part B — Bug-Fixed Wyckoff `G9-B` Closure (~15 min)
1. **Fail-Fast Gate `G0-3B` (Unit Tests of Repaired Crystallography — `V4B B8`):**
   - Verify exact operator-set equality against ITA / Spglib Hall settings for all 16 space groups, specifically verifying:
     - **`#194 P6_3/mmc` (Hall 488):** `2a, 2b, 2c, 2d, 4e, 4f, 6g, 6h, 12i, 12j, 12k` exact multiplicities AND exact **Laves `C14` ($MgZn_2$, $N=12$: `4f + 6h + 2a`, $c/a \approx 1.633$)** recovery with `S_Lag` and SE `M1/r2` matching verified `C14` (`5.2974`)!
     - **`#131 P4_2/mmc` (Hall 412):** `4k = (x, 1/2, 1/2)` gives exact multiplicity `4` (not `8`).
     - **`#214 I4_132` (Hall 510):** `24g` and `24h` match ITA standard formulas and multiplicities (`12` primitive).
   - Verify true minimum-image periodic distance helper on oblique hexagonal (`#194`) and rhombohedral (`#166`) metrics (unit test proving discrepancy against naive wrapped-fractional norm is eliminated) and SHA-256 deterministic seeding (independent of `PYTHONHASHSEED`).
2. **Bug-Fixed Compliant Sweep (`>= 120` Valid `4–12` DOF Families):**
   - Generate a prospectively compliant catalog of **`>= 125` distinct valid Wyckoff families** strictly satisfying:
     - `4 <= n_dof <= 12` (every family meets the sealed `4`-DOF floor!),
     - $2 \le n_{\text{orbits}} \le 5$, $c/a \le 4.5$, $12 \le N_{\text{prim}} \le 60$,
     - explicitly including all repaired `#194 P6_3/mmc` (with `C14` control!), `#131 P4_2/mmc` (`4k`), and `#214 I4_132` (`24g/24h`) families, plus $\ge 45$ additional clean `4–12` DOF families across the audited 16 space groups so **purely bug-free compliant families exceed `120` independently of Cycle 3B** (zero reliance on Cycle 3B's noisy rows!).
   - Optimize EVERY family with **C `L-BFGS-B + multi-start basin-hopping`** (`fast_laguerre.c`, 8 deterministic starts per family, persisting ALL optimizer exit codes, iteration counts, rejected starts, true minimum-image separations, and face-vector TCP/non-TCP classifications!).
   - **Strict SE `M1/r2` Gate:** Relax in Surface Evolver `M1/r2` (with repaired `verify_mesh_geometry` + explicit periodic triangle intersection test!) EVERY converged basin passing:
     - $\hat{S}_{\text{Lag}} < 5.305$ (non-TCP, i.e., $f_4 > 0$ or $f_{\ge 7} > 0$), OR
     - $\hat{S}_{\text{Lag}} < 5.295$ (TCP not already on the known `A15`/`C15`/`sigma`/`s^k t` series),
     - PLUS mandatory positive-control SE check on recovered `C14` (`#194`) and the top 3 lowest-area non-TCP families regardless of threshold (ensuring direct SE visibility even if none cross `5.305`).

### 3.4 Sealed Decision Criteria (`S13`)
- **Clean `G9-B` `KILL` (`H-Null-2` Confirmed, `H-Art-3` Closed):**
  - Part A produces **zero** verified embedded (`0` improper intersections, `vol_err < 1e-12`, $\min_e L_e \ge 10^{-4}$) **Tier-3** non-Laguerre survivors with $S < 5.305$, **AND**
  - Part B achieves **`>= 120` strictly compliant (`DOF >= 4`, audited Hall settings, exact minimum-image, persisted exit codes)** bug-free Wyckoff families with **zero** standalone basins $< 5.2920$ (TCP) and **zero** non-TCP basins $< 5.3020$ $\implies$ permanently retire `V4B B6` and `B8` (`G9-B` cleanly closed!).
- **Escalation `PASS`:** Any verified zero-intersection Tier-3 non-Laguerre survivor with $S < 5.30325$, OR any Wyckoff basin with $S < 5.2920$ (standalone TCP) or $S < 5.3020$ (non-TCP), immediately escalates to `p4/r2` + full metric unlock + `V5` certification.

---

## 4. Execution Order & Verification Plan

1. Commit this sealed specification on `research/cycle4` BEFORE writing Cycle 4 experiment scripts.
2. Execute **`S11`** (`G0-1a` primary literature check $\to$ `G0-1b` SAT + periodic zipper $\to$ conditional Lean 4 or SE witness).
3. Execute **`S12`** (`G0-2` calibration $\to$ 8 canonical $\Delta N = \pm 1$ `A15` defect systems $\to$ dilution-accounted spectroscopy).
4. Execute **`S13`** (`G0-3A` + Part A co-adapted non-regular $\to$ `G0-3B` + Part B $\ge 120$-family bug-fixed Wyckoff closure).
5. Dispatch ALL raw Cycle 4 results, persisted `.fe` files, CNF/RUP certificates, SNF cocycles, Farkas supports, and unit-test logs to Independent Adversarial Verifier (`Codex gpt-6.2-sol xhigh`, `dispatch:ctx_7b65f1fbf70c`) for **`V5` audit** (`docs/verifications/V5_cycle4_audit.md`).
6. Apply any `V5` corrections, update `CLAIM_LEDGER.md` and 3D `dashboard/`, and conduct Two-Stage Zero-Anchoring Debate **`D6`** with Carbon High (`dispatch:ctx_58b41c4484cc`).
