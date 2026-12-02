# V4A — Independent Adversarial L3 Audit of Cycle 3A (S10 Part 1, S10 Part 2, S8-A, S9-A)

- **Auditor:** Persistent Independent Adversarial Verifier (Claude Code Opus). Role Scope Guard respected: no subagents or Orca workers were spawned.
- **Date:** 2026-12-02.
- **Audited state:** branch `research/cycle3`, HEAD `087bcdc`, plus the uncommitted Cycle 3A working tree. That tree includes the modified `plateau_surrogate.py` and `S6_surrogate_calibration.json`; the new S8A/S9A/S10 results, scripts and certificates; and `lean/`.
- **Mode:** read-only audit of the Lead's artifacts. No Lead script or result JSON was modified. All of my scratch work lives outside git, in the session scratchpad. The only repository write is this report.
- **Evidence tags** follow `docs/RESEARCH_PROTOCOL.md`:
  - `[P]` — proof, or an exact-arithmetic certificate.
  - `[V]` — independently re-verified numerics.
  - `[E]` — estimate.

---

## 0. Executive Verdicts

| Gate | Pre-registered criterion (abridged) | Independent finding | Verdict |
| :--- | :--- | :--- | :---: |
| **G10.1** Stress-free N12 lock | \|∇S\| < 1e-4 **and** gain < 1e-6; converged p4/r3 (seek3 vs seek5 < 1e-8, qdiff < 1e-12); Ritz > 1e-3 above 3 translations; inventory unchanged; S_cont < 5.303260 | **Met:** inventory, which I checked independently flat → r2 → r3 and after a 4,000-step drift; P-1 symmetry; Ritz (bit-identical to the Lead: 3 translations ≈ 1.6e-5, then **3.72e-3**); "Not a saddle point"; strain gain (mine **9.0e-9**, Lead 6.8e-8; strain Hessian positive definite); S_cont < 5.303260. **Not met as written:** (i) \|∇S\| < 1e-4. The Lead measured 5.68e-4 and I measured 1.71e-4. (ii) **The p4 values are stalled.** The seek3/seek5 test passes (2.6e-10), but extra `g`+`hessian_seek` rounds lower p4/r2 by **1.43e-6** and p4/r3 by **≥ 1.7e-7** (§2.4). This is V3 R3 recurring. | **CONDITIONAL** (C1–C3) |
| **G10.2** Rational `[P]` certifier | WP r3/r4, Kelvin, N12 r3 and P42a r3 pass S10-A/B/C; exact V ≡ 1 and det P ≡ N; 0 improper intersections; UBs below thresholds | My **from-scratch verifier**, which shares no code with the Lead, re-proves all six bundles: exact det P = N; every V(C_i) = 1 exactly; closed, connected, χ = 2; geometric opposite 2-incidence; witnesses 4r² ≥ ‖c‖²; rational UB equal to the bundle; **0 improper intersections** over an independently derived Z³ shift box. Negative controls fail as they should (5/5). The cell inventories I extracted *from the certificates themselves* match the claims. All thresholds are met except **Kelvin r3**: 5.3064337 is not below 5.30638. Kelvin passes at r5 (5.3062860); the spec named r3/r4 (§3.6). | **PASS** (C4–C6 are disclosure fixes) |
| **G10.3** Independent re-verification | Opus re-verifies the exact certificate files without Lead code | Done (§3.2–3.5). | **V4A PASS** |
| **S10-C** Proposition separation | `[P]` PL UB kept distinct from `[V]` continuum/stability/ranking | Present in the JSON note and correct. One caveat: Proposition II's numbers must be corrected per C1–C2. | **PASS** (with C1–C2) |
| **G8-A** Lean 4 | `lake build`, 0 `sorry`, standard axioms only, plus an Opus audit of statements and proofs | `lake clean && lake build` is clean. There is no `sorry`, `native_decide`, `admit`, `axiom`, `implemented_by` or `unsafe`. Axioms are ⊆ {`propext`, `Quot.sound`}. **Statement audit:** Theorem 1 is a kernel-checked statement about the *output of an unverified enumerator*. A faithful port matches plantri 5.5 exactly for n = 11…16 (0, 0, 1, 1, 3, 5), so the statement is true, but completeness is not formalized. Theorems 2 and 3 are proved *relative to assumed interface fields*: `eqNbr_no_66`, `eqNbr_has_hex`, the half-face sums and `z13_halo_pent_cap`. No bridge connects the two structures. | **CONDITIONAL** (mechanics PASS; claim language C7) |
| **S8-L4** {Z12, Z14} catalog | Determine the scope of A15 uniqueness | I independently re-scanned the 136-entry TCP CSV: 2 rows, both A15. The scope caveat ("bounded-domain catalog, not a universal proof") is correct. | **PASS** (scoped) |
| **G9-A** Nullspace surrogate + persisted N12–16 | Spearman ≥ 0.92 preserved; P21c_b01 err < 0.005; persist ALL local minima | **Met:** Spearman(Δ) = **0.9286**, identical to before, and bit-identical on all 12 PSD benchmarks. No NaN/Inf. The persisted basins are **bit-reproducible** (3/3 seeds re-run exactly). **Not met or unverifiable:** P21c_b01 is absent from every artifact, so the 0.0256 → < 0.005 claim is untested. Only 153 deduplicated triangle-free topologies were persisted out of 2,281 minima. The regularization formula and the S_Lag handoff (5.325 with a cap of 15, against the spec's 5.330) deviate from the spec. | **CONDITIONAL** (C8–C13) |
| **C2-H3 KILL** (S9A upgrade of G6.2) | 0 non-FK basins < 5.3000 in N = 12…16 | Confirmed. The best non-FK basin is the N12_f13_0 inventory at SE p3/r2 5.30328, matched by my SE run within 2.5e-7. My 3 SE spot checks agree within 2.5e-7, and the topologies are preserved. Skipped basins have Ŝ ≥ 5.3150, far above any plausible reach of 5.3000. | **KILL confirmed `[V]`**, scoped to the 936-start Laguerre campaign |
| **V3 R-closure** (R1–R8, R11, R12) | — | **Closed:** R1, R2, R4, R6, R11, R12. **Closed with caveat:** R5 (`*.dmp` is git-ignored) and R7 (S6 literals irreproducible). **Partially closed:** R8. **Recurring:** R3. | see §6 |

### Locked numbers (this audit)

| Quantity | Value | Tag |
| :--- | :--- | :---: |
| `s10_N12_f13_0_stressfree` r3 PL interface cost, Lead dump (float) | 5.3033157696 | `[V]` |
| Same, exact rational UB `1325828942407103/250000000000000` | **5.303315769628412** | `[P]` |
| Continuum, Lagrange p4 on r3 / r2 (converged; §2.4) | **5.3032499 ± 1×10⁻⁷**. Converged p4/r3 is 5.3032498972 and p4/r2 is 5.3032498977. The Lead's 5.3032500859 is stalled at least 1.7e-7 high. | `[V]` |
| Residual lattice stress (r2 PL, 5D central differences) | \|∇S\| = 1.71e-4, Newton gain 9.0e-9, strain Hessian eigenvalues 1.49–1.80 | `[V]` |
| Gap to the P42a reconstruction (5.3033682 ± 5e-7) | **−1.183×10⁻⁴ ± 6×10⁻⁷** | `[V]` |
| Gap of the exact PL UBs, N12 − P42a (both r3) | −1.253×10⁻⁴ (difference of two upper bounds, not a ranking proof) | `[V]` |
| WP r4 / Kelvin r5 exact UB | 5.288347313148799 / 5.306285973407985 | `[P]` |

---

## 1. Methods (auditor side)

1. **Surface Evolver 2.70a** (`vendor/src/evolver`). I ran it directly on the Lead's preserved dumps and on my own SE ladder from the committed-to-be `.fe`.
   - Lagrange p3/p4 runs used three paths, plus quadrature checks (q vs q+6):
     - The Lead's exact path: `g 10` + 3 + 2 `hessian_seek`.
     - My p3 → p4 ladder.
     - Extended rounds of `g 100` + 3 `hessian_seek`.
   - Stability checks: `ritz(-0.01,10)`, `eigenprobe`, and `saddle` on a separate process.
   - A 4,000-step `g` drift with a topology re-check.
   - 21 strained copies (5D traceless basis, ε = 0.004, `expm`), each relaxed with `g 1500` + 3 `hessian_seek`.
2. **Independent geometry parser** (`indep_geom.py`, from my V1–V3 audits). It checks:
   - Inventory, polygon histogram and exact face 2-incidence.
   - Divergence-theorem volumes.
   - Minimum triple-segment length and foam face area.
   - Exhaustive triangle–triangle self-intersection.
3. **spglib** on cell volume centroids at symprec 1e-1 … 1e-6, plus an explicit inversion-residual search.
4. **Independent exact-rational certificate verifier** (`my_cert_verify.py`, 227 lines). Every predicate runs in `fractions.Fraction` arithmetic. Floats appear only in a conservatively inflated candidate prefilter. The verifier shares no code with `certify_rational_pl_foam.py`; details are in §3.2. There is also a separate inventory extractor that works from the certificate bundles alone.
5. **Lean:** `lake clean && lake build`, `#print axioms`, and a grep for escape hatches. I wrote a faithful Python port of `enumerateDeg4Codes` with canonical-class counting and compared it against **plantri 5.5** (`-m4 -a`) for n = 11…16.
6. **S9-A:**
   - Code review of the uncommitted `plateau_surrogate.py` diff.
   - Spearman/Pearson/MAE recomputed with scipy from the JSON.
   - Exact re-runs of 3 seeds through the Lead's `worker_optimize_start`.
   - `.fe` regeneration from the persisted `frac_sites`/`periods`.
   - My own SE r0 → r2 + p3 protocol, with topology re-checks.

---

## 2. Target 1 — S10 Part 1 (G10.1): `s10_N12_f13_0_stressfree`

### 2.1 Identity, inventory, topology preservation — PASS `[V]`

My parser finds the same inventory on all five meshes:
- my `s10A_flat.dmp`, built from `structures/candidates/s10_N12_f13_0_stressfree.fe`;
- the Lead's r2 and r3 dumps;
- my own independent r3 (`s10B_r3.dmp`);
- the 4,000-step drifted r2.

The inventory on every mesh:
- **1×Z12(0,12,0) + 2×Z13(1,10,2) + 4×Z14(0,12,2) + 5×Z14(2,8,4).**
- 82 foam faces = 6 quadrilaterals + 60 pentagons + 16 hexagons. Σ F_i = 164 = 2 × 82.
- Both Z13 cells are `Z13_iso_0`.

Geometry of the Lead's r3 dump:
- Volumes: max relative error 7.2e-15. Σ V = det P = 12.
- All 26,880 facets occur exactly twice with opposite orientation.
- **0 self-intersections** over 187,118 candidate pairs.
- Min triple segment 0.319; min foam face area 0.139.
- Plateau 120° deviation: max 4.0°, rms 1.24°, which is PL discretization.

The `.fe` lattice equals `periods_opt` (det = 12).

### 2.2 Symmetry — PASS (approximate P-1) `[V]`

spglib on the r3 cell centroids:
- **P-1 (#2) for symprec 1e-1 … 1e-4**, and P1 at 1e-5.
- Best inversion residual: r2 1.24e-4 → r3 **2.66e-5** (Lead 2.05e-5).

The residual shrinks under refinement, which fits a centrosymmetric structure carrying non-symmetric mesh noise. "P-1" should therefore be quoted with its tolerance: "P-1 within 3e-5".

### 2.3 PL upper bound — PASS `[V]`, `[P]` via §3

- **r3:** my parser gives 5.303315769626175 on the Lead dump. The Lead reported 5.303315769626151 and the exact certificate gives 5.303315769628412.
- **My independent r3 relaxation:** different protocol, 5.3033171929, so 1.4e-6 higher. Only the Lead dump is certified.
- **r2:** the Lead dump gives 5.3035126542. This value is **not PL-converged**. The 4,000-step drift lowers it to 5.3034898015 (ΔS = −2.29e-5) with the inventory unchanged.

### 2.4 Lagrange p4 continuum — **stalled values; V3 R3 recurring** `[V]`

I reproduced the Lead's command stream bit-for-bit, then kept iterating.

| Mesh / path | seek3 | seek5 | +1 round (`g 100`+3 seeks) | +2 | +3 | +4 | +5 | +6 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| r2, Lead path (M1 → p4 directly) | 5.3032513251820 | 5.3032513250282 | 5.3032499429 | 5.3032499081 | 5.3032499010 | 5.3032498988 | 5.3032498980 | **5.3032498977** |
| r2, my path (p3 → p4) | — | 5.3032503007 | 5.3032499266 | 5.3032499064 | 5.3032499006 | 5.3032498986 | 5.3032498979 | **5.3032498976** |
| r3, Lead path | 5.3032500861934 | 5.3032500859294 | **5.3032499184** | (stopped; not needed) | | | | |
| r3, my path (p3 → p4) | 5.3032498989 | 5.3032498989 (Δ 3e-16) | **5.3032498972** | | | | | |

At r3, both seek3 and seek5 are bit-identical to the Lead's values. Quadrature: q22 − q16 ≤ 3e-15 on every path, so qdiff passes.

At the Lead's stalled r3 state, SE's `hessian_seek` reports "Hessian not positive definite. Index: 60" with negative step scales. The stalled state is not a local minimum of the p4 energy.

- **Finding F1 — the seek3-vs-seek5 criterion is necessary but not sufficient.**
  - `hessian_seek` stalls when it is entered straight from the M1 mesh: Δ is about 1e-10 between seeks while the true minimum lies **1.43e-6** lower at r2 and **≥ 1.68e-7** lower at r3. One extra round alone gives 1.68e-7, and the value is still falling toward ≈ 5.30324990.
  - The G10.1 condition "seek3 vs seek5 < 1e-8" is therefore met literally, but the reported p4 values are not converged. This is the same failure mode V3 R3 documented for P42a.
  - The two independent paths converge to the same value at r2: 5.3032498977 vs 5.3032498976 after 6 rounds, with geometrically shrinking steps (7e-10, then 3e-10). The r3 value from the p3 → p4 ladder (5.3032498989) agrees with converged r2 to ≈ 1.3e-9. Lagrange p4 is therefore already mesh-converged at r2/r3.
  - Locked continuum: **5.3032499 ± 1×10⁻⁷**. Both the Lead's value and mine satisfy S_cont < 5.303260.
- **Finding F2 — the Richardson estimate is unreliable.**
  - The r2 → r3 Richardson value 5.303250141 agrees with p4 only by coincidence: it uses the unconverged r2 dump.
  - With the drift-converged r2 (5.3034898), the same formula gives 5.3032578. That is 8e-6 away.
  - Report it as `[E]` only. Do not present it as an agreeing third estimator, per V3 R3.

### 2.5 Residual 5D lattice stress — gain criterion PASS, gradient criterion NOT MET `[V]`

**Method.** I applied F = exp(εE) to the drift-relaxed r2, using an orthonormal traceless basis (2 diagonal + 3 shear) with ε = 0.004. I built ±ε cases and five cases plus all ten pairwise ++ cases (21 runs), each relaxed with `g 1500` + 3 `hessian_seek`. From these I took central-difference gradients and a full 5×5 Hessian. Volume constraint error is at most 9e-12.

| | Lead (smooth p2/r1 model) | Mine (r2 PL, 5D central differences) |
| :--- | :--- | :--- |
| \|∇_ε S\| | 5.68e-4 | **1.71e-4** |
| Strain Hessian eigenvalues | — | 1.49, 1.54, 1.68, 1.72, 1.80 (positive definite) |
| Newton step \|ε*\| | — | 1.05e-4 |
| Available gain −½ gᵀH⁻¹g | ≤ 6.81e-8 | **9.0e-9** |

- The lattice is a strict local minimum in strain space, and the remaining gain (≤ 7e-8) is negligible: about 1,700× below the gap to P42a.
- However, **G10.1 states \|∇S\| < 1e-4 as a separate condition, and neither measurement meets it.** The Lead's JSON reports 5.68e-4 next to the gate without comment.
- The 1e-4 threshold sits at the discretization floor of PL/r2 strain derivatives. It is therefore a spec-design issue rather than a physical defect. It still has to be disclosed or amended (C2); it must not be silently passed.

### 2.6 Stability — PASS `[V]`

- **Ritz.** `ritz(-0.01,10)` on the Lead r3 dump gives 1.578e-5, 1.608e-5, 1.714e-5 (3 translations), then **3.724e-3**, 4.177e-3, 4.555e-3, 4.580e-3, 6.103e-3, …. These are bit-identical to the Lead's values, and the gap of 3.72e-3 exceeds 1e-3.
- **Saddle.** `saddle` in a separate process reports "Lowest eigenvalue 1.5965e-05. Not a saddle point" with ΔA = 0.
- **Ordering.** The Lead ran `saddle` only in a separate process after the measurement (`finalize_s10_part1.py` step 4), so V3 R4 is respected.
- **Eigenprobe artifact.** `eigenprobe 0` and `eigenprobe −1e-5` report "1 <", which contradicts both Ritz and `saddle`. `eigenprobe −1e-4` reports 0, and `eigenprobe +1e-4` reports 4, where Ritz finds 3. This is the known unreliable-inertia behavior from V2/V3: the count is off by one, probably because the 12 volume constraints are linearly dependent in the torus.
  - **Eigenprobe counts must not be cited as stability evidence.** The Lead did not cite them.
- **Drift test.** The 4,000-step `g` drift on r2 leaves the foam topology unchanged (min triple segment 0.3187) with 0 self-intersections. Mesh triangles degenerate (min angle 5e-5°) because no equiangulation was used, which is a mesh artifact and not a T1.

### 2.7 G10.1 verdict — **CONDITIONAL**

Every physical claim holds:
- inventory and topology preservation;
- P-1;
- the r3 PL value;
- stability;
- negligible residual strain gain;
- S_cont < 5.303260 and the −1.18e-4 margin to P42a.

The verdict is conditional because two stated sub-criteria are not genuinely met:
- **\|∇S\| < 1e-4** (both measurements 1.7–5.7e-4);
- **converged p4**, which passes the literal seek test but is stalled by at least 1.7e-7 at r3.

The locked continuum must be corrected to 5.3032499 ± 1e-7.

---

## 3. Target 2 — S10 Part 2 (G10.2): exact rational certificates

### 3.1 Line-by-line review of `certify_rational_pl_foam.py` (1,082 lines) — sound

- **Quantization.** Vertices are rounded to the rational grid 1/10⁹ in fractional (u) coordinates, and P_Q is rational with det P_Q = N exactly. Exact volume equality is reached by moving one strictly interior face vertex per spanning-tree edge along that face's normal, using a rational solve. The recorded projections have |dV| ~ 1e-11 and shifts of 1e-8 to 9e-8. Triple-junction vertices are not moved.
- **Topology.** The certifier checks BFS connectivity, χ = 2, zero open or non-manifold edges, and two opposite occurrences per shared triangle.
- **S10-A (shift box).** The box is **computed, not hard-coded** (lines 767–768, 818–819): `ceil(a−b) … floor(b−a)` over exact rational bounding boxes. Grid hashing uses exact integer floor/ceil (lines 836–843), with no float AABBs inside the `[P]` path. The result for all six bundles is {−1,0,1}³, which is consistent with my independent derivation.
- **Intersections.** `tri_tri_improper_intersect_exact` (lines 171–340) works in exact rational orientation predicates. Pairs that share a vertex or an edge are handled by coplanar and planar-slice interval logic.
- **Area bound.** The ceiling witness (lines 343–361) uses `isqrt` and asserts 4r² ≥ Q in exact arithmetic. S_PL ≤ (2/N)Σr_t is exact.
- **`mpmath.iv`.** It is only a 50-digit **cross-check**. The `[P]` bound is the rational witness sum, which is stronger. The JSON and claims should say this, because the spec names `mpmath.iv` as the bound mechanism.
- **Minor gap.** The Lead never checks that distinct vertex IDs are distinct points mod the lattice. A coincident pair would probably be caught as an improper contact anyway. I added the check to my verifier, and it passes on all bundles.
- **Space-partition argument.** The S10-B deduction (zero boundary chain + embeddedness + Σ V = det P ⇒ covering multiplicity k ≡ 1) is mathematically correct, given conditions 1–5.

### 3.2 Independent verifier design (`my_cert_verify.py`)

The verifier reads **only the `.json.gz` bundle**: `P_Q`, `u_verts_Q`, `cell_tris_unwrapped`, `unshared_fids`, `area_witnesses_num` and `witness_scale`. It checks, all in `Fraction` arithmetic:

1. det P = N.
2. Vertex distinctness mod Z³.
3. For each cell: directed-edge closure, edge-adjacency BFS connectivity, and χ = 2.
4. Exact divergence-theorem volume in u-space × det P, equal to 1.
5. **Geometric** opposite 2-incidence: reversed cyclic vertex order and one constant lattice offset.
6. Unshared-set coverage.
7. Non-degenerate triangles.
8. 4r_t² ≥ ‖c_t‖² in Cartesian coordinates, and the UB equal to the bundle's rational UB.
9. Improper intersections over **all** pairs of unique triangles, including self-pairs within a cell, across every shift s ≥ 0 (lexicographic) inside a shift box derived from the global u-extent.
   - Candidates are prefiltered by float AABB inflated by 1e-9, a safe margin since the coordinate round-off is ~1e-16.
   - Exact predicates:
     - shared edge: a coplanarity / opposite-side test;
     - shared vertex: a cone test with exact determinants;
     - otherwise: 6 closed segment–triangle tests in exact arithmetic.
   - A predicate self-test passes.

### 3.3 Results — all six bundles PASS `[P]` (re-proved)

| Bundle | det P | Σ V | Rational UB (float view) | Lead pairs / mine | Improper | Threshold | Gate |
| :--- | :---: | :---: | :--- | :--- | :---: | :--- | :---: |
| kelvin_r3 | 2 | 2 | 5.306433663382056 | 31,046 / 31,221 | 0 | < 5.30638 | **not met** (see §3.6) |
| kelvin_r5 | 2 | 2 | 5.306285973407985 | 461,787 / 464,021 | 0 | < 5.30638 | ✓ |
| weaire_phelan_r3 | 8 | 8 | 5.288372087996470 | 118,207 / 118,296 | 0 | < 5.28865 | ✓ |
| weaire_phelan_r4 | 8 | 8 | 5.288347313148799 | 452,225 / 452,298 | 0 | < 5.28842 | ✓ |
| s10_N12_f13_0_stressfree_r3 | 12 | 12 | 5.303315769628412 | 178,467 / 178,914 | 0 | < 5.303325 | ✓ |
| s6_P42a_curvedopt_r3 | 14 | 14 | 5.303441032970862 | 209,252 / 212,353 | 0 | < 5.303450 | ✓ |

- Pair counts differ only because the prefilters differ.
- Every rational UB I computed equals the bundle's fraction exactly, for example N12 `1325828942407103/250000000000000` and P42a `37124087230796033/7000000000000000`.
- Rational UB minus float PL area: 2×10⁻¹² to 4×10⁻¹¹ (Kelvin r5 has the largest; projection plus witness rounding).

### 3.4 Negative controls — the verifier rejects corruption

All runs use the kelvin_r3 bundle.

| Corruption | Detected by | Result |
| :--- | :--- | :---: |
| (a) one vertex +¼ in u_x | volume ≠ 1, witness inequality | FAIL ✓ |
| (b) one area witness −1 % | witness inequality, UB mismatch | FAIL ✓ |
| (c) one triangle orientation flipped | closure / χ, 2-incidence | FAIL ✓ |
| (d) one vertex +(⅗,⅗,⅗) in u | volume, witness, **24 improper intersections** | FAIL ✓ |
| (e) another vertex +(⅖,⅖,⅖) in u | **volumes still exactly 1** (the volume is linear in a single vertex and the gradient happens to be ⊥ to the move); caught by **12 improper intersections** and the witness | FAIL ✓ |

Control (e) shows that the intersection test carries independent information beyond the volume test.

### 3.5 Inventory extracted from the certificates themselves `[P]`

From the bundle alone, I computed:
- faces per cell, as distinct (neighbor cell, lattice offset) classes;
- polygon sides, as distinct adjacent face classes along each face's boundary.

| Bundle | Inventory (F; f4, f5, f6) |
| :--- | :--- |
| N12 r3 | 1×(12;0,12,0) + 2×(13;1,10,2) + 4×(14;0,12,2) + 5×(14;2,8,4) |
| P42a r3 | 4×(13;1,10,2) + 2×(14;0,12,2) + 4×(14;1,10,3) + 4×(14;2,8,4) |
| WP r3 | 2×(12;0,12,0) + 6×(14;0,12,2) |
| Kelvin r3 | 2×(14;6,0,8) |

The "certified cell inventory" clause of Proposition I is therefore backed by the certificate data. The Lead's certifier does not extract it itself (C6).

### 3.6 Gate thresholds — one disclosure item

- The G10.2 gate reads "`Kelvin` (r3/r4): < 5.30638".
- Kelvin r3 (5.3064337) **does not** meet it.
- The Lead certified r5 rather than r4. Spec §1 says "r3 / r5", so the spec contradicts itself.
- Kelvin passes at r5. Kelvin is a calibration benchmark and not a headline claim, so the verdict stays PASS. The discrepancy must still be logged (C4).

### 3.7 S10-C — PASS

The JSON note separates:
- **Proposition I** `[P]`: an exact unit-volume, gap-free, overlap-free periodic PL partition with S ≤ the rational UB;
- **Proposition II** `[V]`: the p4/r3 continuum and Ritz stability;
- **Proposition III** `[V]`: rankings.

This is correct. Two caveats:
- Proposition II must carry the corrected numbers: continuum 5.3032499 ± 1e-7, and gradient 1.7e-4 with gain ≤ 7e-8.
- The ranking N12 < P42a rests on two `[V]` continuum values that are ~200σ apart, not on the `[P]` upper bounds. A UB-vs-UB difference is not a proof of ranking.

---

## 4. Target 3 — S8-A (G8-A): Lean 4

### 4.1 Build and axioms — PASS

- Lean 4.33.1, no Mathlib. `lake clean && lake build`: "Build completed successfully (5 jobs)", with 0 errors and 0 warnings.
- `grep` finds no `sorry`, `admit`, `native_decide`, `axiom`, `implemented_by`, `@[extern]` or `unsafe` outside comments.
- `#print axioms`:
  - `z13_iso_0_quad_ring`: none.
  - `z13_iso_0_valid`, `z13_iso_0_aut_order`, `z13_disk_peeling_unique`, `no_12v_41_510_61`, `no_11v_41_510`, `z13_quad_glues_to_z13`: `[propext]`.
  - `foam_z13_dimer_twisted_and_forbids_z12`, `z13_quad_bordering_pents_avoid_z12`, `exact_hexagon_balance`, `strict_ring_n14_ge_n13`, both `global_z12_pentagon_discharging_*`, `strict_ring_zero_z12_mean_faces`: `[propext, Quot.sound]`.
- Not even `Classical.choice` is used. The `Option` fuel sentinel (`solve 40 …` returns `none` on fuel exhaustion) makes `= some [...]` a genuine no-fuel-exhaustion proof.

### 4.2 `enumerateDeg4Codes`: semantics vs. ground truth — computationally correct, completeness not formalized

- **What Lean proves.** `z13_disk_peeling_unique : enumerateDeg4Codes 13 2 = some [canonCodeAtQuad Z13_iso_0 0]`, plus the two empty cases. This is a kernel-checked statement about **the program's output**.
- **What is missing.** Lean has no definition of "3-connected triangulation with degree sequence 4¹5¹⁰6ᵏ" and no lemma saying the disk-peeling search visits every such triangulation. The spec wording ("prove inside Lean 4 … there exists a unique 3-connected cubic planar map") is therefore not what the kernel certifies.
- **Audit.** My faithful Python port, which uses the same peeling order, the same fuel and the same dedup, gives distinct canonical classes (mirror-merged) for n = 11…16 of **0, 0, 1, 1, 3, 5**. **plantri 5.5** (`-m4 -a`, filtered by degree sequence) gives **0, 0, 1, 1, 3, 5** over 34 / 130 / 525 / 2,472 / 12,400 / 65,619 triangulations. They match exactly. The theorem's *content* is therefore true `[V]`, and the enumerator behaves as complete on this family, including n > 13, where it was not tuned.
- **Latent restriction.** The search's handling of separating triangles is a latent restriction. It is harmless here, as the plantri match shows, but it is not proved harmless in general.

### 4.3 `Z13Halo.lean`: what is proved vs. assumed

- **Proved outright** by `decide` or `omega` over concrete data:
  - Theorems 2A/2B (`alphabet_no_adjacent_hexagons`, `alphabet_valid_triangulations`).
  - The `dimerEdgePair` parity lemmas: an aligned twist forces (6,6) on some equatorial edge, and a twisted one puts a hexagon on every edge.
  - I re-derived the encoding independently. With the quad ring [5,6,5,6], A's side face at edge k and B's side face at the mapped edge share the triple edge with the third cell X. Both maps k ↦ k+rot and k ↦ rot−k flip parity exactly when rot is odd, so the reflection convention does not matter.
- **Assumed as structure fields** in `PureCellSimpleFoam`, the interface whose fields stand in for the geometric premises:
  - `quadPartner_*`;
  - `eqNbr_no_66`, i.e. "if the pair is (6,6), the equatorial neighbor has adjacent hexagons";
  - `eqNbr_has_hex`.
  - These are the geometric heart of Theorem 2. They are true in a real Plateau foam, but the Lean proof of 2D/2E reduces to combining these fields with finite facts. Nothing constructs a `PureCellSimpleFoam` from a foam.
- **Assumed in `PureFoamFaceAccounting`:**
  - the five half-face sums;
  - **`z13_halo_pent_cap : e12_13_pent ≤ 8·n13`**, which is the 3D dimer pentagon cap itself.
  - **No lemma derives this field from Theorem 2E**, and no bridge connects `PureCellSimpleFoam N` to `PureFoamFaceAccounting`.
  - Theorems 3A–3D and `strict_ring_zero_z12_mean_faces` are then linear-arithmetic consequences (`omega`) of assumed fields. They are correct but thin.
- **Alphabet scope.** `CellType` contains only Z12(0,12,0), Z13_iso_0 and **Z14(0,12,2)**. `has_quad_eq_z13` is true only in this alphabet. None of these theorems applies to N12_f13_0, P42a or any foam that contains Z14(2,8,4) or Z14(1,10,3).

### 4.4 {Z12, Z14} catalog audit (S8-L4) — PASS (scoped)

- My scan of `tcp_foam_catalog.csv` finds 136 TCP entries and exactly **2** pure {Z12(0,12,0), Z14(0,12,2)} rows. Both are A15 (Pm-3n, 2×Z12 + 6×Z14), with the Cr₃Si alloy duplicate.
- The JSON's scope caveat is correct: catalog-bounded, ≤ 20 cells per reduced fundamental domain, with no universal uniqueness claimed.

### 4.5 G8-A verdict — **CONDITIONAL**

The mechanical criteria are met:
- 0 `sorry`;
- standard axioms only (even a strict subset of them);
- a clean build.

The statement audit finds:
- Theorem 1 is a verified *computation* whose meaning rests on an unformalized completeness argument. It is validated `[V]` against plantri.
- Theorems 2 and 3 are proved *modulo hypotheses carried as structure fields*, and the key cap is assumed rather than derived.

The claim ledger must state exactly this (C7). A completeness lemma or a bridge lemma would upgrade the verdict to PASS.

---

## 5. Target 4 — S9-A (G9-A)

### 5.1 S9-L3 regularization: code review of the uncommitted `plateau_surrogate.py` diff

- **Nullspace and floor.** The volume-constraint nullspace Z comes from QR, and `eigh(ZᵀHZ)` is then floored: `evals_reg = where(evals ≥ τ_floor, evals, max(|evals|, 0.1))`. The trust-region cap is `delta_max = 0.08`.
  - **This deviates from the spec formula** λ = max(0, −λ_min + τ_floor), which is a uniform shift. It is eigenvalue *flipping/clamping* with a 0.1 floor. It is still a valid PSD modification, but it must be logged as an amendment (C10).
- **Numerics.** I found no NaN or Inf across the calibration set or the 153 persisted rows. `hz_min_eig` and `is_hz_indefinite` are recorded, and 48/153 rows are indefinite.

### 5.2 Calibration preservation — PASS `[V]`

- On the 12 PSD benchmarks, `delta_ns_psd_quad` equals `delta_exact_quad` **bit for bit**. Only N12_f13_1 (indefinite, `hz_min_eig = −0.0161`) changes.
- Recomputed with scipy:

| Variant | Spearman(Δ) |
| :--- | :---: |
| ns_psd_quad | **0.9286** |
| exact_quad | 0.9286 |
| gn_quad | 0.9231 |
| ns_psd_nl | **0.9066 (< 0.92)** |
| exact_nl | 0.5440 |

  - ns_psd_quad: Spearman(S_SE) 0.9725, MAE 1.44e-3, max 3.84e-3.
- **ns_psd_quad (the variant S9A uses) passes.** The nonlinear ns_psd variant would fail the 0.92 bar.
- The JSON `metrics` block contains **no ns_psd entries**; it is byte-identical to HEAD. The gate evidence for the new surrogate is not recorded anywhere in the artifacts (C12).

### 5.3 P21c_b01 (err 0.0256 → < 0.005) — **UNVERIFIED**

`s6_P21c_4x4e_N16_b01` is absent from:
- the calibration set;
- the persisted S9A basins;
- the S9A SE table.

No artifact applies the new surrogate to it. The closest analogues are the three indefinite cases in the S9A SE set:

| Case | ns_psd error | exact-surrogate error | Effect |
| :--- | :---: | :---: | :--- |
| P42a | 0.00349 | 0.00440 | better |
| Tri_N12 (r6) | 0.00246 | 0.00189 | worse |
| C2c_4e_4a_2x8f_N12 | 0.00220 | 0.00011 | worse |

All three are below 0.005, but this is not the pre-registered test (C9).

### 5.4 Persistence and provenance — reproducible, but not "ALL local minima" `[V]`

- **Determinism.** I re-ran 3 seeds through the Lead's own `worker_optimize_start`. They reproduce the persisted basins **bit-exactly**: S_Lag equal to 1e-15, `frac_sites` max difference 0.
  - Tri_N12 seed 202622777, hop 1.
  - P21c_2a_3x4e_N14 seed 202622254, hop 0.
  - Pm1_8p_N16 seed 202622722, hop 1.
- **Coverage.** Only `distinct_topologies` (153) is persisted. It is filtered to f3 = 0 and S_Lag ≤ 5.342, deduplicated by a rounded key, and keeps one hop per key; the other 2,128 minima are gone.
  - G9-A says "persist ALL local minima", and the run script's docstring says "ALL distinct triangle-free topologies". These differ, and the spec's version is not met (C8).
- **Count discrepancy.** S9A reports 2,281 minima and 153 topologies for the "exact 936-start S6 seed space". The S6 ledger entry C025 says 2,256 and 165. The S6 literals cannot be reproduced and must be superseded (C13).
- **Literals.** The S6 table literals have been removed from `polish_s6_p42a.py` and `finalize_s6_p42a_audit.py`. Only comparison constants remain (5.3032764 and 5.30627602).

### 5.5 Dual SE handoff — deviates from spec

- **What the code does** (`run_s9a_persisted_n12_to_16.py:189–197`): it relaxes P42a[:2] ∪ the top 18 non-trivial basins by Ŝ ∪ basins with **S_Lag ≤ 5.325, capped at 15**. That is 22 relaxed.
- **What the spec requires:** S_Lag ≤ **5.330**, with no cap. The docstring says top-15, which also disagrees.
- **Impact:** 36 non-trivial basins have S_Lag ≤ 5.330, and **15 of them were never relaxed**. Their Ŝ_ns_psd ranges from 5.3150 to 5.3255.

### 5.6 SE spot checks — PASS `[V]`

I regenerated the `.fe` from the persisted `frac_sites`/`periods` with the Lead's `solve_equal_volume_laguerre`/`export_to_fe`, then ran my own protocol: r0 → r2 with `g`+`hessian_seek`, no `u`/`V`, then p3 q14 with `g 10`+5 seeks and one extra round, plus a q20 check.

| Basin | Inventory (mine, r2) | My M1 r2 | Lead M1 r2 | My p3 (5 seeks / +1 round) | Lead p3 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Tri_N12 (rank 1) | 1 Z12 + 2 Z13(1,10,2) + 4 Z14(0,12,2) + 5 Z14(2,8,4) | 5.3035466976 | 5.3035425599 | 5.3032804877 / **5.3032797266** | 5.3032799765 |
| P21c_2a_3x4e_N14 (rank 4, FK) | 6 Z12 + 4 Z14 + 4 Z15 | 5.3068243478 | 5.3068261306 | 5.3067231385 / **5.3067229077** | 5.3067230977 |
| Pm1_8p_N16 (rank 7, max error) | 2 Z13(1,10,2) + 6 Z13(3,6,4) + 2 Z14(0,12,2) + 2 Z14(2,8,4) + 4 Z15(1,10,4) | 5.3172762128 | 5.3172693374 | 5.3168972594 / **5.3168971811** | 5.3168972553 |

- The SE values agree within ≤ 2.5e-7 at p3.
- The topologies are preserved and match the persisted `cell_type_hist`.
- The same seek-stall signature appears at p3 (Δ between seek3 and seek5 ~1e-11, then a further drop of ~1e-7). That is irrelevant at screening tolerance.

### 5.7 KILL robustness

- The best non-FK basin is the N12_f13_0 inventory at 5.30328. Rank 2/3 basins with the same inventory sit at 5.30333 and 5.30355.
- The largest SE-set over-prediction (Ŝ − SE) is 0.0036.
- A skipped basin with Ŝ ≥ 5.3150 would therefore need an error above 0.015 to reach 5.3000. That is about 4× the largest over-prediction seen, and the out-of-calibration worst case from V3 (0.0256) was an *under*-prediction on an indefinite case.
- **The "0 non-FK < 5.3000" KILL holds `[V]`**, scoped to this Laguerre-seeded campaign. Per V3 R10, it is not evidence against non-Laguerre foams.

### 5.8 G9-A verdict — **CONDITIONAL**

| Criterion | Status |
| :--- | :--- |
| Spearman ≥ 0.92 preserved | ✓ |
| Numerics clean | ✓ |
| Reproducible persistence | ✓ |
| P21c_b01 criterion | unverified ✗ |
| "ALL local minima" | not persisted ✗ |
| Spec-conformant regularization and handoff | ✗ |

---

## 6. V3 R1–R12 closure (R9 and R10 deferred to Cycle 3B)

| Item | Status | Evidence |
| :--- | :---: | :--- |
| R1 Lock numbers | **Closed** (superseded) | The amendment log line 33 carries P42a 5.3033682 ± 5e-7 and UB 5.3034410329. N12 was re-run at the Newton lattice in S10. Its new continuum needs the C1 correction. |
| R2 P42a identity wording | **Closed** | C023 "Independent C2/c Reconstruction Consistent with…"; D4 raw facts. |
| R3 Unconverged p4 | **Recurring** | The procedure was adopted, but the stall recurs in S10 (§2.4). The seek3/5 test must be supplemented (C1). |
| R4 No `saddle` before measurement | **Closed** | `finalize_s10_part1.py` steps 2–4. The p4 values are bit-reproducible without `saddle`. |
| R5 Preserve evidence | **Closed locally; caveat** | P42a r2/r3 and s10 r2/r3 dumps exist and are bit-reproducible. I reproduced both of the Lead's p4 command streams exactly. But `.gitignore` has `*.dmp`, so the dumps are **not in git**. The exact r3 geometry does survive in the (untracked, not ignored) certificate bundles (C14). |
| R6 S5 stability retraction | **Closed** | `S5_t1b_surgery_results.json`: the three N12-topology states are `stable_local_min: null`. f11/f12/f17 are re-based in amendment log §1.3. |
| R7 S6 provenance | **Closed with caveat** | S9A persisted and bit-reproducible; table literals removed. The S6 counts (2,256 / 165) cannot be reproduced (C13), and "all basins" is only partly persisted (C8). |
| R8 Surrogate as a screen | **Partially closed** | PSD guard added; S_Lag handoff added (but 5.325 with a cap of 15, C11); MAE and the 0.0256 case disclosed in the amendment log. The P21c_b01 fix is unverified (C9). |
| R11 Claim ledger | **Closed** | C024 uses "to our knowledge", "non-TCP" and "does not beat WP or TCP". |
| R12 N12 residual stress | **Closed** | Amendment log line 36 retracts "zero-stress verified for both". S10 now supplies a lattice with gain ≤ 7e-8. |

---

## 7. Required Corrections

### G10.1 / S10 Part 1

- **C1 — Replace the stalled p4 values.**
  - **What to replace:** `S_Lag_p4_r2_seek5 = 5.3032513250` with 5.3032498977 (converged; §2.4), and `S_Lag_p4_r3_seek5 = 5.3032500859` with the converged r3 value (§2.4).
  - **What to lock:** the continuum at **5.3032499 ± 1×10⁻⁷**, and the gap to P42a at −1.183e-4 ± 6e-7.
  - **How to declare convergence:** add extra `g 100` + 3×`hessian_seek` rounds (or a p3 → p4 ladder) until two consecutive rounds change S by < 1e-9. A seek3-vs-seek5 difference alone does not prove convergence.
- **C2 — Disclose or amend the gradient sub-criterion.** G10.1 requires \|∇S\| < 1e-4, but the measured values are 5.68e-4 (Lead) and 1.71e-4 (V4A). Do one of the following:
  - report "gain criterion met (≤ 7e-8), gradient criterion not met"; or
  - amend the gate in the amendment log with the reason (the PL/r2 discretization floor).
  
  Do not state "\|∇S\| < 1e-4".
- **C3 — Downgrade the Richardson value.** The r2 → r3 Richardson value 5.303250141 is `[E]`, because the r2 PL dump is unconverged by 2.3e-5. Do not cite it as corroboration. Also quote P-1 with its tolerance (≈ 3e-5).

### G10.2 / S10-C

- **C4 — Log the Kelvin gate deviation.** Kelvin r3 (5.3064337) does not meet < 5.30638. The gate is met by **r5** (5.3062860), not r4. Record the r3/r4 → r3/r5 deviation in the amendment log, and do not list Kelvin r3 as passing.
- **C5 — Clarify the bound mechanism and record gates.**
  - State that the `[P]` bound is the exact rational witness sum, and that `mpmath.iv` is a cross-check.
  - Add an explicit check that vertices are distinct mod the lattice.
  - Record each benchmark's threshold comparison in the JSON.
- **C6 — Extract the inventory inside the certifier.** Add the cell-inventory extraction from the certificate data to the certifier (§3.5 shows that it is easy and that it matches), so that the Proposition I "certified cell inventory" is part of the `[P]` artifact.

### G8-A

- **C7 — Rewrite the claim language for the Lean results.**
  - Theorem 1: "kernel-checked exhaustive run of the disk-peeling enumerator; enumerator completeness argued informally and cross-validated against plantri 5.5 for n = 11…16 `[V]`", not "proved inside Lean that the map is unique".
  - Theorems 2 and 3: "formalized relative to the incidence interface `PureCellSimpleFoam` (fields `eqNbr_no_66`, `eqNbr_has_hex`) and the accounting interface `PureFoamFaceAccounting` (half-face sums and `z13_halo_pent_cap` assumed)". Either add a bridge lemma that derives the cap from Theorem 2E, or keep the cap as an explicit hypothesis.
  - State the alphabet restriction: Z14 = Z14(0,12,2) only.

### G9-A

- **C8 — Persist every raw local minimum, or amend the spec.** Persist every raw local minimum with its hop and f3, including f3 > 0 and S_Lag > 5.342. Otherwise amend G9-A to "all deduplicated triangle-free topologies ≤ 5.342".
- **C9 — Run the pre-registered P21c_b01 test, or mark it unverified.** Regenerate `s6_P21c_4x4e_N16_b01` from its seed and evaluate `delta_ns_psd_quad` against its SE value. Until then, mark the P21c_b01 criterion "unverified".
- **C10 — Log the regularization deviation.** Record the deviation from the spec formula (eigenvalue clamp `max(|λ|, 0.1)` instead of a uniform shift; Δ_max = 0.08) in the amendment log.
- **C11 — Fix or disclose the handoff.** Use S_Lag ≤ 5.330 with no cap, as the spec says, or disclose the 15 unrelaxed basins (Ŝ ≥ 5.3150). Fix the docstring (top-15 vs the top-18 the code relaxes).
- **C12 — Record the new surrogate's metrics.** Add `ns_psd_quad` (Spearman 0.9286) and `ns_psd_nl` (0.9066, which fails 0.92) to the `metrics` block of `S6_surrogate_calibration.json`.
- **C13 — Supersede C025.** Supersede C025's "2,256 minima / 165 topologies" with S9A's reproducible "2,281 / 153". Note that the S6 literals were not reproducible. Upgrade C2-H3 to "KILL `[V]` (Laguerre-seeded N = 12…16, 936 starts)".

### General

- **C14 — Make the dumps durable.** `*.dmp` is git-ignored, so the "preserved" dumps exist only on one disk. Either commit them compressed (for example `.dmp.gz`, which the ignore rule does not match), or state that the committed certificate bundles are the durable evidence for r3. The bundles do not contain the r2 dumps.
- **C15 — Never cite `eigenprobe` inertia counts as stability evidence.** On this mesh they contradict both Ritz and `saddle` by one (§2.6).

---

## 8. Reproduction Notes

All scratch work is under the session scratchpad, at `…/scratchpad/audit/v4/`. None of it is in git.

| Directory / file | Contents |
| :--- | :--- |
| `my_cert_verify.py` | Independent exact verifier. `python3 -I my_cert_verify.py <bundle.json.gz>` prints the predicate self-test and a JSON verdict. |
| `cert_inventory.py` | Inventory extraction from the certificate bundles. |
| `negctl/` | Corrupted bundles (a)–(e). |
| `conv/` | Lead-path and my-path p4 command streams and logs, at r2 and r3. |
| `lag/` | p3/p4 ladders on the Lead dumps (`p34.cmd`). |
| `strain/` | `make_strains.py` (5D basis, ε = 0.004), 21 relaxations and logs. Fit: S = 2A/N, central gradient, mixed-pair Hessian. |
| `eig/` | Ritz/eigenprobe and separate `saddle` on the Lead r3 dump. |
| `stab/` | 4,000-step drift. |
| `geom/` | Geometry JSONs. |
| `sg4.py` | spglib and inversion residual. |
| `se/` | My SE ladder from the `.fe` (flat, r2, r3). |
| `s9a/` | `mkfe.py` (.fe from the persisted basins), `rerun_seeds.py` (determinism), SE logs and geometry JSONs. |
| `lean/port_enum.py` | Python port of `enumerateDeg4Codes`. |

plantri ground truth: `plantri -m4 -a n`, filtered by degree sequence (4¹, 5¹⁰, 6ⁿ⁻¹¹).
